//! `.sjc` without a BAM from recount3 (or any source that publishes per-sample junction counts and base coverage).
//!
//! recount3 gives, per project, a junction count matrix (`*.MM.gz`, MatrixMarket: rows = junctions of `*.RR.gz`,
//! columns = samples of `*.ID.gz`) and, per run, a bigWig of base coverage. `split_junctions` cuts the matrix into one
//! small file per sample once; `sample__sjc` turns one sample (one or more runs: coverage and junction counts are summed)
//! into a `.sjc`:
//! * every junction count becomes a splice pattern with one junction and the anchors l = read_len / 2, r = read_len - l
//!   (the source has no read positions). recount3 counts a fragment once per junction, so with
//!   `JunctionLevel::Fragment` the count goes into the fragment table and, flagged `MERGED`, into the mate table: views
//!   reading fragments and views reading mates both see it once;
//! * the coverage minus what the junction reads cover with their anchors becomes exon reads of at most read_len bases
//!   that rebuild it exactly (`hesjc_core::indexer::sjc::import::runs__reads`); negative residuals are set to 0 and
//!   reported;
//! * with a chain file (e.g. mm10 -> mm39) coverage moves block by block and a junction is kept when its first and last
//!   intron bases map into blocks of the same chromosome;
//! * UCSC chromosome names become Ensembl names (chr1 -> 1, chrM -> MT); other sequences are dropped.
//! * without bigWigs (recount3 publishes none for some projects) the file holds junction reads only: chromosomes come
//!   from the junction files, their lengths from a sizes table (`<Ensembl name> <length>`, e.g. STAR chrNameLength.txt)
//!   or the chain; the exon table is empty, so coverage-based views (intron retention, exon coverage, gene counts) see
//!   nothing in these samples.
//! No orientation is known: use an unstranded library type for these files.
#![allow(non_snake_case)] // `a__b` = "a to b", the naming of the workspace
pub mod bigwig;
pub mod bigwig_write;

use anyhow::{anyhow, bail, Context, Result};
use hesjc_core::indexer::sjc::{flags, outcome, ExKey, Sjc, SpKey, MERGED_CLIP};
use hesjc_core::indexer::sjc::import::runs__reads;
use hesjc_core::util::cache::Fp;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

/// Where junction counts go (see the crate doc).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JunctionLevel {
    /// mate table only (the count is taken as reads)
    Mate,
    /// fragment table + mate table flagged MERGED (the count is taken as fragments)
    Fragment,
}

impl JunctionLevel {
    pub fn parse(s: &str) -> Option<JunctionLevel> {
        match s {
            "mate" => Some(JunctionLevel::Mate),
            "fragment" => Some(JunctionLevel::Fragment),
            _ => None,
        }
    }
}

/// Ensembl name of a primary UCSC chromosome (chr1..chrN, chrX, chrY, chrM); None for other sequences.
pub fn ensembl_name(ucsc: &str) -> Option<String> {
    let s = ucsc.strip_prefix("chr")?;
    if s == "M" {
        return Some("MT".into());
    }
    if s == "X" || s == "Y" || (!s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())) {
        return Some(s.to_string());
    }
    None
}

fn open_text(p: &Path) -> Result<Box<dyn BufRead>> {
    Ok(Box::new(he_zip::open(p).with_context(|| format!("open {}", p.display()))?))
}

// ------------------------------------------------------------------------------------------- chain (liftover)

/// '+' chains to the same chromosome: per source chromosome its aligned blocks (source start, target start, size),
/// sorted by source start; target chromosome lengths.
#[derive(Default)]
pub struct Chain {
    blocks: HashMap<String, Vec<(u32, u32, u32)>>,
    target_len: HashMap<String, u32>,
}

impl Chain {
    pub fn load(path: &Path) -> Result<Chain> {
        let mut c = Chain::default();
        let mut cur: Option<String> = None;
        let (mut tp, mut qp) = (0u32, 0u32);
        for line in open_text(path)?.lines() {
            let line = line?;
            let t: Vec<&str> = line.split_whitespace().collect();
            if t.is_empty() {
                continue;
            }
            if t[0] == "chain" {
                if t.len() < 12 {
                    bail!("{}: bad chain line {}", path.display(), line);
                }
                c.target_len.insert(t[7].to_string(), t[8].parse()?);
                cur = (t[4] == "+" && t[9] == "+" && t[2] == t[7]).then(|| t[2].to_string());
                tp = t[5].parse()?;
                qp = t[10].parse()?;
                continue;
            }
            let Some(chrom) = &cur else { continue };
            let size: u32 = t[0].parse()?;
            c.blocks.entry(chrom.clone()).or_default().push((tp, qp, size));
            if t.len() >= 3 {
                tp += size + t[1].parse::<u32>()?;
                qp += size + t[2].parse::<u32>()?;
            }
        }
        for v in c.blocks.values_mut() {
            v.sort_unstable();
        }
        Ok(c)
    }

    pub fn target_len(&self, chrom: &str) -> Option<u32> {
        self.target_len.get(chrom).copied()
    }

    /// Target position of source position x (0-based), None when x is in no block.
    pub fn map(&self, chrom: &str, x: u32) -> Option<u32> {
        let b = self.blocks.get(chrom)?;
        let i = b.partition_point(|blk| blk.0 <= x).checked_sub(1)?;
        let (s, q, n) = b[i];
        (x < s + n).then(|| q + (x - s))
    }

    /// Move runs [s, e) x depth onto the target, cut at block edges (unsorted; `sum_runs` sorts and merges).
    pub fn lift_runs(&self, chrom: &str, runs: &[(u32, u32, u32)], out: &mut Vec<(u32, u32, u32)>) {
        let Some(b) = self.blocks.get(chrom) else { return };
        for &(s, e, d) in runs {
            let mut i = b.partition_point(|blk| blk.0 + blk.2 <= s);
            while i < b.len() && b[i].0 < e {
                let (bs, bq, bn) = b[i];
                let a = s.max(bs);
                let z = e.min(bs + bn);
                if a < z {
                    out.push((bq + (a - bs), bq + (z - bs), d));
                }
                i += 1;
            }
        }
    }
}

// ------------------------------------------------------------------------------------------- tracks

/// Sum of tracks given as (start, end, depth) pieces in any order, possibly overlapping: sorted, non-overlapping
/// runs of constant depth > 0.
pub fn sum_runs(pieces: &[(u32, u32, u32)]) -> Vec<(u32, u32, u32)> {
    let mut ev: Vec<(u32, i64)> = Vec::with_capacity(pieces.len() * 2);
    for &(s, e, d) in pieces {
        if e > s && d > 0 {
            ev.push((s, d as i64));
            ev.push((e, -(d as i64)));
        }
    }
    ev.sort_unstable_by_key(|x| x.0);
    let mut out: Vec<(u32, u32, u32)> = Vec::new();
    let mut depth: i64 = 0;
    let mut i = 0;
    let mut last = 0u32;
    while i < ev.len() {
        let x = ev[i].0;
        if depth > 0 && x > last {
            match out.last_mut() {
                Some(r) if r.1 == last && r.2 == depth as u32 => r.1 = x,
                _ => out.push((last, x, depth as u32)),
            }
        }
        while i < ev.len() && ev[i].0 == x {
            depth += ev[i].1;
            i += 1;
        }
        last = x;
    }
    out
}

/// Coverage runs minus the anchor coverage of the junction reads; negative values are cut to 0.
/// Returns the residual runs and the number of bases x depth that were cut.
pub fn subtract(cov: &[(u32, u32, u32)], anchors: &[(u32, u32, u32)]) -> (Vec<(u32, u32, u32)>, u64) {
    let mut ev: Vec<(u32, i64)> = Vec::with_capacity((cov.len() + anchors.len()) * 2);
    for &(s, e, d) in cov {
        ev.push((s, d as i64));
        ev.push((e, -(d as i64)));
    }
    for &(s, e, d) in anchors {
        if e > s {
            ev.push((s, -(d as i64)));
            ev.push((e, d as i64));
        }
    }
    ev.sort_unstable_by_key(|x| x.0);
    let mut out: Vec<(u32, u32, u32)> = Vec::new();
    let (mut depth, mut cut, mut last, mut i) = (0i64, 0u64, 0u32, 0usize);
    while i < ev.len() {
        let x = ev[i].0;
        if x > last && depth != 0 {
            if depth > 0 {
                match out.last_mut() {
                    Some(r) if r.1 == last && r.2 == depth as u32 => r.1 = x,
                    _ => out.push((last, x, depth as u32)),
                }
            } else {
                cut += (-depth) as u64 * (x - last) as u64;
            }
        }
        while i < ev.len() && ev[i].0 == x {
            depth += ev[i].1;
            i += 1;
        }
        last = x;
    }
    (out, cut)
}

// ------------------------------------------------------------------------------------------- junctions

/// One junction count of a sample: source chromosome, intron [js, je) 0-based, strand byte (+, -, else none), count.
pub type Junction = (String, u32, u32, u8, u32);

/// Cut the project matrix into `<out>/<sample id>.jx.gz` (tab separated: chromosome, js0, je0, strand, count).
/// RR is 1-based inclusive; MM rows are RR rows, columns are the ID rows (1-based). Returns the number of files.
pub fn split_junctions(mm: &Path, rr: &Path, id: &Path, out: &Path) -> Result<usize> {
    let ids: Vec<String> = open_text(id)?.lines().skip(1).map(|l| l.map(|x| x.trim().to_string())).collect::<std::io::Result<_>>()?;
    let mut juncs: Vec<(String, u32, u32, u8)> = Vec::new();
    for (k, line) in open_text(rr)?.lines().enumerate() {
        let line = line?;
        if k == 0 {
            continue;
        }
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() < 5 {
            bail!("{}:{}: bad row", rr.display(), k + 1);
        }
        let s: u32 = t[1].parse()?;
        juncs.push((t[0].to_string(), s - 1, t[2].parse()?, t[4].bytes().next().unwrap_or(b'?')));
    }
    let mut per: Vec<Vec<(u32, u32)>> = vec![Vec::new(); ids.len()];
    let mut dims = false;
    for line in open_text(mm)?.lines() {
        let line = line?;
        if line.starts_with('%') {
            continue;
        }
        if !dims {
            dims = true;
            continue;
        }
        let mut it = line.split_whitespace();
        let (i, j, v): (usize, usize, u32) = (
            it.next().ok_or_else(|| anyhow!("bad MM line"))?.parse()?,
            it.next().ok_or_else(|| anyhow!("bad MM line"))?.parse()?,
            it.next().ok_or_else(|| anyhow!("bad MM line"))?.parse()?,
        );
        if i == 0 || j == 0 || i > juncs.len() || j > ids.len() {
            bail!("{}: entry ({i}, {j}) outside the matrix", mm.display());
        }
        per[j - 1].push(((i - 1) as u32, v));
    }
    std::fs::create_dir_all(out)?;
    he_par::map_range(per.len(), |j| -> Result<()> {
        let (v, sid) = (&per[j], &ids[j]);
        let p = out.join(format!("{sid}.jx.gz"));
        let part = out.join(format!(".{sid}.jx.gz.part"));
        let mut w = he_zip::writer_with(std::fs::File::create(&part)?, he_zip::Level::Fast);
        for &(i, c) in v {
            let (ch, s, e, st) = &juncs[i as usize];
            writeln!(w, "{ch}\t{s}\t{e}\t{}\t{c}", *st as char)?;
        }
        w.finish()?;
        std::fs::rename(&part, &p)?;
        Ok(())
    })
    .into_iter()
    .collect::<Result<()>>()?;
    Ok(ids.len())
}

fn read_jx(p: &Path, out: &mut Vec<Junction>) -> Result<()> {
    for line in open_text(p)?.lines() {
        let line = line?;
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() < 5 {
            bail!("{}: bad line {line}", p.display());
        }
        out.push((t[0].to_string(), t[1].parse()?, t[2].parse()?, t[3].bytes().next().unwrap_or(b'?'), t[4].parse()?));
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------- one sample

pub struct SampleIn<'a> {
    pub name: String,
    /// one bigWig per run (coverage is summed); empty = junction reads only
    pub bigwigs: Vec<PathBuf>,
    /// chromosome lengths by Ensembl name, needed without bigWigs and without a chain
    pub sizes: Option<HashMap<String, u32>>,
    /// one `.jx.gz` per run (counts are summed)
    pub junctions: Vec<PathBuf>,
    pub read_len: u32,
    pub paired: bool,
    pub chain: Option<&'a Chain>,
    pub level: JunctionLevel,
}

#[derive(Default, Debug, Clone)]
pub struct Report {
    pub junction_reads: u64,
    pub junction_reads_lost: u64,
    pub exon_reads: u64,
    pub coverage: u64,
    pub cut: u64,
}

impl Report {
    pub fn line(&self) -> String {
        format!(
            "junction reads {} (lost in liftover {}), exon reads {}, coverage cut to 0 {:.2}%",
            self.junction_reads,
            self.junction_reads_lost,
            self.exon_reads,
            100.0 * self.cut as f64 / self.coverage.max(1) as f64
        )
    }
}

/// Coverage runs of one chromosome of one bigWig (depth rounded; values <= 0 skipped).
fn bw_runs(path: &Path, chrom: &str, len: u32) -> Result<Vec<(u32, u32, u32)>> {
    let mut bw = bigwig::BigWig::open(path)?;
    let mut v = Vec::new();
    for x in bw.values(chrom, 0, len)? {
        let d = x.value.round();
        if d >= 1.0 && x.end > x.start {
            v.push((x.start, x.end, d as u32));
        }
    }
    Ok(v)
}

/// Chromosome lengths `<name> <length>` per line (STAR chrNameLength.txt, a .fai); UCSC names are turned into Ensembl names.
pub fn read_sizes(p: &Path) -> Result<HashMap<String, u32>> {
    let mut m = HashMap::new();
    for l in open_text(p)?.lines() {
        let l = l?;
        let mut f = l.split_whitespace();
        let (Some(n), Some(len)) = (f.next(), f.next()) else { continue };
        let len: u32 = len.parse().with_context(|| format!("{}: bad length in {l:?}", p.display()))?;
        m.insert(ensembl_name(n).unwrap_or_else(|| n.to_string()), len);
    }
    Ok(m)
}

/// Build the `.sjc` of one sample (see the crate doc).
pub fn sample__sjc(inp: &SampleIn) -> Result<(Sjc, Report)> {
    if inp.bigwigs.is_empty() && inp.sizes.is_none() && inp.chain.is_none() {
        bail!("{}: no bigWig: give chromosome sizes (or a chain) for a junction-only file", inp.name);
    }
    let rl = inp.read_len;
    let (l, r) = (rl / 2, rl - rl / 2);
    // chromosomes: those of the first bigWig that have an Ensembl name (and a target length with a chain)
    let mut jx: Vec<Junction> = Vec::new();
    for p in &inp.junctions {
        read_jx(p, &mut jx)?;
    }
    let mut chroms: Vec<(String, u32, u32, String)> = Vec::new(); // source name, source length, target length, Ensembl name
    if let Some(b0) = inp.bigwigs.first() {
        let info = bigwig::BigWig::open(b0)?;
        for c in info.chroms() {
            let Some(e) = ensembl_name(&c.name) else { continue };
            let tl = match inp.chain {
                Some(ch) => match ch.target_len(&c.name) {
                    Some(x) => x,
                    None => continue,
                },
                None => c.length,
            };
            chroms.push((c.name.clone(), c.length, tl, e));
        }
    } else {
        // junction-only: the chromosomes of the junction files, in a stable order
        let mut names: Vec<&str> = jx.iter().map(|j| j.0.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        for n in names {
            let Some(e) = ensembl_name(n) else { continue };
            let tl = match (inp.chain, &inp.sizes) {
                (Some(ch), _) => ch.target_len(n),
                (None, Some(sz)) => sz.get(&e).copied(),
                (None, None) => None,
            };
            let Some(tl) = tl else { continue };
            chroms.push((n.to_string(), tl, tl, e));
        }
    }
    let mut jby: HashMap<&str, Vec<(u32, u32, u8, u32)>> = HashMap::new();
    for (c, s, e, st, n) in &jx {
        jby.entry(c.as_str()).or_default().push((*s, *e, *st, *n));
    }
    type ChromOut = (Vec<(SpKey, u32)>, Vec<(ExKey, u32)>, Report);
    let per: Vec<ChromOut> = he_par::map_range(chroms.len(), |rid| -> Result<ChromOut> {
            let (src, slen, tlen, _) = &chroms[rid];
            let mut rep = Report::default();
            // coverage on the target
            let mut pieces = Vec::new();
            for bw in &inp.bigwigs {
                let runs = bw_runs(bw, src, *slen)?;
                match inp.chain {
                    Some(ch) => ch.lift_runs(src, &runs, &mut pieces),
                    None => pieces.extend(runs),
                }
            }
            let cov = sum_runs(&pieces);
            drop(pieces);
            rep.coverage = cov.iter().map(|x| (x.1 - x.0) as u64 * x.2 as u64).sum();
            // junctions on the target, summed over runs
            let mut jsum: HashMap<(u32, u32, u8), u32> = HashMap::new();
            for &(s, e, st, n) in jby.get(src.as_str()).map(|v| v.as_slice()).unwrap_or(&[]) {
                let (s2, e2) = match inp.chain {
                    Some(ch) => match (ch.map(src, s), ch.map(src, e - 1)) {
                        (Some(a), Some(b)) if b + 1 > a => (a, b + 1),
                        _ => {
                            rep.junction_reads_lost += n as u64;
                            continue;
                        }
                    },
                    None => (s, e),
                };
                if s2 < l || e2 + r > *tlen {
                    continue;
                }
                *jsum.entry((s2, e2, st)).or_insert(0) += n;
            }
            let mut sp: Vec<(SpKey, u32)> = Vec::with_capacity(jsum.len() * 2);
            let mut anchors: Vec<(u32, u32, u32)> = Vec::with_capacity(jsum.len() * 2);
            for (&(s, e, st), &n) in &jsum {
                let xs = match st {
                    b'+' => 1,
                    b'-' => 2,
                    _ => 0,
                };
                let key = |flags: u8, clip: u16| SpKey { ref_id: rid as u32, ori: 0, xs, flags, pair: 0, qual: 0, clip, lclip: 0, tail: 0, l, r, j: vec![(s, e)].into(), bc: 0, ind: None };
                match inp.level {
                    JunctionLevel::Mate => sp.push((key(0, 0), n)),
                    JunctionLevel::Fragment => {
                        sp.push((key(flags::MERGED, 0), n));
                        sp.push((key(0, MERGED_CLIP), n)); // fragment table entry, split off below
                    }
                }
                anchors.push((s - l, s, n));
                anchors.push((e, e + r, n));
                rep.junction_reads += n as u64;
            }
            let (res, cut) = subtract(&cov, &anchors);
            rep.cut = if inp.bigwigs.is_empty() { 0 } else { cut };
            let mut ex: Vec<(ExKey, u32)> = Vec::new();
            for (st, len, n) in runs__reads(&res, rl) {
                ex.push((ExKey { ref_id: rid as u32, ori: 0, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: st, alen: len, bc: 0, net: 0 }, n));
                rep.exon_reads += n as u64;
            }
            // runs__reads may give the same (start, length) twice (a cohort cut and a new one): merge
            ex.sort_unstable_by(|a, b| (a.0.start0, a.0.alen).cmp(&(b.0.start0, b.0.alen)));
            ex.dedup_by(|b, a| {
                if a.0.start0 == b.0.start0 && a.0.alen == b.0.alen {
                    a.1 = a.1.saturating_add(b.1);
                    true
                } else {
                    false
                }
            });
            Ok((sp, ex, rep))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let mut s = Sjc {
        sample: inp.name.clone(),
        paired: inp.paired,
        build: hesjc_core::build_info::build(),
        bam_fp: if inp.bigwigs.is_empty() {
            inp.junctions.iter().fold(Fp::new("recount3-jx"), |f, p| f.file(p)).0
        } else {
            inp.bigwigs.iter().fold(Fp::new("recount3"), |f, p| f.file(p)).0
        },
        refs: chroms.iter().map(|c| (c.3.clone(), c.2)).collect(),
        ..Default::default()
    };
    let (mut sp, mut fsp, mut ex) = (Vec::new(), Vec::new(), Vec::new());
    let mut rep = Report::default();
    for (a, b, r) in per {
        for (k, n) in a {
            if k.clip == MERGED_CLIP {
                fsp.push((k, n));
            } else {
                sp.push((k, n));
            }
        }
        ex.extend(b);
        rep.junction_reads += r.junction_reads;
        rep.junction_reads_lost += r.junction_reads_lost;
        rep.exon_reads += r.exon_reads;
        rep.coverage += r.coverage;
        rep.cut += r.cut;
    }
    let n = rep.junction_reads + rep.exon_reads;
    s.stats.n_records = n;
    if s.paired {
        s.stats.n_paired = n;
    }
    s.stats.outcomes[outcome::USED] = n;
    s.set_tables(sp, ex, fsp, Vec::new());
    Ok((s, rep))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ucsc_names_become_ensembl_names() {
        assert_eq!(ensembl_name("chr1").as_deref(), Some("1"));
        assert_eq!(ensembl_name("chrX").as_deref(), Some("X"));
        assert_eq!(ensembl_name("chrM").as_deref(), Some("MT"));
        assert_eq!(ensembl_name("chr1_KI270706v1_random"), None);
        assert_eq!(ensembl_name("chrUn_GL000195v1"), None);
    }

    #[test]
    fn tracks_sum_and_subtract() {
        let s = sum_runs(&[(0, 10, 2), (5, 15, 3), (20, 25, 1)]);
        assert_eq!(s, vec![(0, 5, 2), (5, 10, 5), (10, 15, 3), (20, 25, 1)]);
        let (r, cut) = subtract(&s, &[(8, 12, 4)]);
        // 8..10: 5-4 = 1; 10..12: 3-4 = -1 -> cut 2 bases x 1
        assert_eq!(r, vec![(0, 5, 2), (5, 8, 5), (8, 10, 1), (12, 15, 3), (20, 25, 1)]);
        assert_eq!(cut, 2);
    }

    #[test]
    fn chain_moves_positions_and_runs() {
        let mut c = Chain::default();
        c.blocks.insert("chr1".into(), vec![(100, 1000, 50), (200, 1100, 50)]);
        assert_eq!(c.map("chr1", 120), Some(1020));
        assert_eq!(c.map("chr1", 160), None);
        let mut out = Vec::new();
        c.lift_runs("chr1", &[(140, 210, 7)], &mut out);
        assert_eq!(out, vec![(1040, 1050, 7), (1100, 1110, 7)]);
    }
}
