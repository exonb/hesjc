//! The everyday questions of samtools answered from `.sjc` files: `counts` (flagstat, idxstats), `cover` (coverage, depth), `view`
//! (the patterns as BED12), `verify` (quickcheck), `merge`, and `bam` (a BAM file made from the patterns). What is common to them is here: the places asked for (`area`) and
//! the fold over the reads near them (`near`). No result depends on the number of threads.
pub mod allelecmp;
pub mod bam;
pub mod counts;
pub mod cover;
pub mod merge;
pub mod types;
pub mod verify;
pub mod view;

use crate::feat::cov::Mask;
use crate::indexer::sjc::{flags, qual, Level, ReadPolicy, RefRegions, Sjc};
use crate::query::{bare, parse, Locus};
use crate::sql::types::Sample;
use anyhow::{ensure, Context, Result};
use std::collections::{HashMap, HashSet};
use types::{Area, Chrom, Rule};
pub use view::windows;

impl Rule {
    pub fn policy(self) -> ReadPolicy {
        match self {
            Rule::Fragments => ReadPolicy::coverage(),
            Rule::Mates => ReadPolicy { allow: primary().allow | flags::SUPPL, qual_deny: qual::DUP | qual::QCFAIL, ..primary() },
        }
    }
}

/// Every primary alignment once, whatever its marks.
fn primary() -> ReadPolicy {
    ReadPolicy { level: Level::Mate, allow: flags::INDEL | flags::CLIPPED | flags::NONPROPER | flags::MULTI, ..ReadPolicy::coverage() }
}

/// A region as samtools reads it, 1-based inclusive: `chr1`, `chr1:100-200`, `chr1:100` and `chr1:100-` (to the end), `chr1:-200`.
fn region(t: &str, refs: &[(String, u32)]) -> Result<Locus> {
    let named = |c: &str| refs.iter().find(|r| r.0 == c).or_else(|| refs.iter().find(|r| bare(&r.0) == bare(c)));
    if let Some((n, l)) = named(t) {
        return Ok(Locus { id: t.to_string(), chrom: n.clone(), s: 0, e: *l as i64 });
    }
    let (c, p) = t.rsplit_once(':').unwrap_or((t, ""));
    let (n, l) = named(c).with_context(|| format!("{t}: no reference {c} in the files"))?;
    let (a, b) = p.split_once('-').unwrap_or((p, ""));
    let or = |x: &str, d: String| if x.is_empty() { d } else { x.to_string() };
    let x = parse(&format!("{n}:{}-{}", or(a, "1".into()), or(b, l.to_string())))?;
    ensure!(x.s < *l as i64, "{t}: {n} ends at {l}");
    Ok(Locus { id: t.to_string(), e: x.e.min(*l as i64), ..x })
}

/// The references of the samples: those of the first file, then what others have beside them.
fn references(samples: &[Sample]) -> Vec<(String, u32)> {
    let (mut seen, mut out): (HashSet<&str>, Vec<(String, u32)>) = Default::default();
    for r in samples.iter().flat_map(|s| &s.sjc.refs) {
        if seen.insert(bare(&r.0)) {
            out.push(r.clone());
        }
    }
    out
}

/// The places asked for: `regions` (samtools notation) and `bed`, or every reference when both are absent. The notes name the
/// references of the BED places that no file has.
pub fn area(samples: &[Sample], regions: &[String], bed: Option<Vec<Locus>>) -> Result<(Area, Vec<String>)> {
    let refs = references(samples);
    let whole = regions.is_empty() && bed.is_none();
    let mut loci: Vec<Locus> = regions.iter().map(|t| region(t, &refs)).collect::<Result<_>>()?;
    loci.extend(bed.into_iter().flatten());
    if whole {
        loci = refs.iter().map(|(n, l)| Locus { id: n.clone(), chrom: n.clone(), s: 0, e: *l as i64 }).collect();
    }
    let mut by: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    loci.iter().for_each(|l| by.entry(bare(&l.chrom)).or_default().push((l.s, l.e)));
    let ids: Vec<HashMap<&str, u32>> = samples.iter().map(|s| s.sjc.refs.iter().enumerate().map(|(i, r)| (bare(&r.0), i as u32)).collect()).collect();
    let chroms: Vec<Chrom> = refs
        .iter()
        .filter_map(|(n, _)| by.remove(bare(n)).map(|w| Chrom { name: n.clone(), refs: ids.iter().map(|m| m.get(bare(n)).copied()).collect(), win: Mask::new(w).intervals().to_vec() }))
        .collect();
    let mut lost: Vec<&str> = by.into_keys().collect();
    lost.sort_unstable();
    let notes = lost.iter().map(|c| format!("no reference {c} in the files")).collect();
    Ok((Area { loci, chroms }, notes))
}

/// Pieces a table of one reference is cut into: few enough that a piece is longer than what is read ahead of it
const PIECES: usize = 4;

/// The accepted reads of the blocks that overlap the windows `win` of reference `r`, spliced ones first, each table in its order: `f`
/// takes the aligned blocks and the count. The reads of a block all come, those outside the windows too.
fn near<A: Send>(s: &Sjc, r: u32, win: &[(i64, i64)], pol: &ReadPolicy, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &[(i64, i64)], u32) + Sync) -> Vec<A> {
    let reg = RefRegions::new(s.refs.len(), win.iter().map(|w| (r, w.0, w.1)));
    let mut v = pol.par_fold_splice_in(s, &reg, PIECES, &init, |a, k, c, _| f(a, &k.blocks(), c));
    v.extend(pol.par_fold_exon_in(s, &reg, PIECES, &init, |a, k, c, _| f(a, &[(k.start0 as i64, k.end0())], c)));
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn regions_as_in_samtools() {
        let refs = [("chr1".to_string(), 1000), ("HLA:01".to_string(), 50)];
        let of = |t| region(t, &refs).map(|l| (l.chrom, l.s, l.e)).ok();
        let one = |s, e| Some(("chr1".to_string(), s, e));
        assert_eq!([of("1"), of("chr1:101-200"), of("1:1,000"), of("chr1:5-"), of("chr1:-7"), of("chr1:990-2000")], [one(0, 1000), one(100, 200), one(999, 1000), one(4, 1000), one(0, 7), one(989, 1000)]);
        assert_eq!(of("HLA:01"), Some(("HLA:01".to_string(), 0, 50)));
        assert!(of("chr2").is_none() && of("chr1:9-5").is_none() && of("chr1:1001-1002").is_none() && of("chr1:x").is_none());
    }
}
