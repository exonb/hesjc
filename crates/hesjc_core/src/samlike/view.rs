//! `view`: the stored patterns as BED12, or their number of reads.
use super::types::{Area, Chrom, Shown};
use super::{primary, PIECES};
use crate::indexer::sjc::{flags, strand_of, Level, LibType, ReadPolicy, RefRegions, Sjc};
use crate::sql::types::Sample;
use anyhow::Result;
use std::io::Write;

impl Shown {
    fn policy(&self) -> ReadPolicy {
        let p = primary();
        let more = if self.all { flags::SECONDARY | flags::SUPPL } else { 0 };
        let less = if self.multi == Some(false) { flags::MULTI } else { 0 };
        ReadPolicy { level: if self.mates { Level::Mate } else { Level::Fragment }, allow: (p.allow | more) & !less, ..p }
    }
    fn takes(&self, flag: u8, introns: usize) -> bool {
        introns >= self.min_introns && (self.multi != Some(true) || flag & flags::MULTI != 0)
    }
}

/// The shown patterns whose span, introns included, overlaps `reg`: `f` takes the reference, the aligned blocks, the strand and the count.
fn patterns<A: Send>(s: &Sjc, lib: Option<LibType>, reg: &RefRegions, x: &Shown, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &[(i64, i64)], u8, u32) + Sync) -> Vec<A> {
    let pol = x.policy();
    let mut v = pol.par_fold_splice_in(s, reg, parts, &init, |a, k, c, _| {
        if x.takes(k.flags, k.j.len()) && reg.hits(k.ref_id, k.start0(), k.end0()) {
            f(a, &k.blocks(), strand_of(k.xs, k.ori, lib), c);
        }
    });
    if x.min_introns == 0 {
        v.extend(pol.par_fold_exon_in(s, reg, parts, &init, |a, k, c, _| {
            if x.takes(k.flags, 0) && reg.hits(k.ref_id, k.start0 as i64, k.end0()) {
                f(a, &[(k.start0 as i64, k.end0())], strand_of(0, k.ori, lib), c);
            }
        }));
    }
    v
}

/// The places asked for as regions of sample `i`
pub fn windows(s: &Sjc, i: usize, chroms: &[Chrom]) -> RefRegions {
    RefRegions::new(s.refs.len(), chroms.iter().filter_map(|c| c.refs[i].map(|r| (r, c))).flat_map(|(r, c)| c.win.iter().map(move |w| (r, w.0, w.1))))
}

/// The reads of every sample in the area.
pub fn count(samples: &[Sample], area: &Area, x: &Shown) -> Vec<u64> {
    let n: Vec<usize> = (0..samples.len()).collect();
    he_par::map(&n, |&i| {
        let s = &samples[i];
        patterns(&s.sjc, s.lib, &windows(&s.sjc, i, &area.chroms), x, he_par::width(), || 0u64, |a, _, _, c| *a += c as u64).iter().sum()
    })
}

/// A pattern written in the text of its part
struct Line {
    start: u32,
    end: u32,
    part: u32,
    at: u32,
    len: u32,
}

/// The patterns of sample `i` in genome order (start, then end). The text of a few references is held at a time.
pub fn bed(samples: &[Sample], i: usize, area: &Area, x: &Shown, w: &mut dyn Write) -> Result<()> {
    let s = &samples[i];
    for group in area.chroms.chunks(he_par::width().div_ceil(PIECES)) {
        let got = he_par::map(group, |c| {
            let reg = windows(&s.sjc, i, std::slice::from_ref(c));
            let parts = patterns(&s.sjc, s.lib, &reg, x, PIECES, || (String::new(), Vec::new()), |(t, v): &mut (String, Vec<Line>), blocks, strand, n| {
                let at = t.len();
                line(t, &c.name, blocks, strand, n);
                v.push(Line { start: blocks[0].0 as u32, end: blocks[blocks.len() - 1].1 as u32, part: 0, at: at as u32, len: (t.len() - at) as u32 });
            });
            let (text, lines): (Vec<String>, Vec<Vec<Line>>) = parts.into_iter().unzip();
            let mut order: Vec<Line> = lines.into_iter().enumerate().flat_map(|(p, v)| v.into_iter().map(move |l| Line { part: p as u32, ..l })).collect();
            // equal places stay in the order of the tables
            order.sort_by_key(|l| (l.start, l.end));
            (text, order)
        });
        for (text, order) in &got {
            order.iter().try_for_each(|l| w.write_all(&text[l.part as usize].as_bytes()[l.at as usize..(l.at + l.len) as usize]))?;
        }
    }
    Ok(())
}

/// BED12: the reads as the name, at most 1000 of them as the score
fn line(t: &mut String, chrom: &str, blocks: &[(i64, i64)], strand: u8, n: u32) {
    use std::fmt::Write as _;
    let (s, e) = (blocks[0].0, blocks[blocks.len() - 1].1);
    let _ = write!(t, "{chrom}\t{s}\t{e}\t{n}\t{}\t{}\t{s}\t{e}\t0\t{}\t", n.min(1000), strand as char, blocks.len());
    blocks.iter().for_each(|b| _ = write!(t, "{},", b.1 - b.0));
    t.push('\t');
    blocks.iter().for_each(|b| _ = write!(t, "{},", b.0 - s));
    t.push('\n');
}
