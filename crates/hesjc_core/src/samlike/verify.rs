//! `quickcheck`: is a file complete and readable. The format has no checksums; what it has instead is tested: the magic at both ends,
//! the index inside the file, every block decoded to its last byte, its records in canonical order and with the span the index gives,
//! and the primary alignments and merged pairs of the tables against the scan's counts in the header.
use super::counts::{tally, unusable};
use crate::indexer::sjc::{outcome, Canon, Rec, Sjc, SjcFile, Tab, DIRECT, VERSION};
use anyhow::{anyhow, bail, ensure, Context, Result};
use std::cmp::Ordering;
use std::fs::File;
use std::path::Path;

pub fn quickcheck(path: &Path) -> Result<()> {
    let f = File::open(path).context("cannot be opened")?;
    match Sjc::version(path) {
        None => bail!("not an .sjc file: no magic at its start"),
        Some(v) if v < DIRECT => bail!("format v{v}, not checked: bring it to v{VERSION} first (hesjc file upgrade)"),
        Some(v) if v > VERSION => bail!("format v{v}, newer than this program reads (v{VERSION})"),
        Some(_) => {}
    }
    // the innermost reason: the outer one speaks of versions, which are known by now
    SjcFile::open(f).map_err(|e| anyhow!("incomplete or damaged: {}", e.root_cause()))?;
    let s = Sjc::open(path)?;
    let n = s.refs.len();
    table("spliced reads", &s.splice, n, canon)?;
    table("unspliced reads", &s.exon, n, canon)?;
    let merged = table("spliced fragments", &s.fsplice, n, canon)? + table("unspliced fragments", &s.fexon, n, canon)?;
    table("spliced pairs", s.try_fpair()?, n, canon)?;
    table("unspliced pairs", &s.fpair_ex, n, canon)?;
    if let Some((_, t)) = &s.alleles {
        table("alleles", t, n, |a, b| a.pos.cmp(&b.pos))?;
    }
    if let Some(t) = &s.links {
        // several bases and patterns at one position
        table("allele links", t, n, |a, b| a.pos.cmp(&b.pos).then(Ordering::Less))?;
    }
    if let Some(t) = &s.cell_alleles {
        table("alleles by cell", t, n, canon)?;
    }
    if let Some(m) = &s.bc {
        table("barcodes", &m.barcodes.tab, 1, Ord::cmp)?;
    }
    counted(&s, merged)
}

fn canon<K: Canon>(a: &K, b: &K) -> Ordering {
    a.canon(b)
}

/// Every block of a table, giving the sum of its counts; `order`: of two records that follow each other the first is Less
fn table<K: Rec>(what: &str, t: &Tab<K>, n_refs: usize, order: impl Fn(&K, &K) -> Ordering + Sync) -> Result<u64> {
    let ends = he_par::map_range(t.nblocks(), |b| -> Result<(K, K, u64)> {
        let k = &t.blocks()[b];
        ensure!((1..=K::BLOCK).contains(&k.n) && (k.ref_id as usize) < n_refs, "its index entry is wrong");
        let v = t.try_block(b)?;
        ensure!(v.len() == k.n, "{} records, the index says {}", v.len(), k.n);
        ensure!(v.windows(2).all(|w| order(&w[0].0, &w[1].0) == Ordering::Less), "records out of order");
        let (lo, hi) = v.iter().map(|x| x.0.span()).fold((i64::MAX, i64::MIN), |m, s| (m.0.min(s.0), m.1.max(s.1)));
        ensure!((lo, hi) == (k.lo, k.hi), "records at {lo}-{hi}, the index says {}-{}", k.lo, k.hi);
        Ok((v[0].0.clone(), v[v.len() - 1].0.clone(), v.iter().map(|x| x.1 as u64).sum()))
    })
    .into_iter()
    .enumerate()
    .map(|(b, r)| r.with_context(|| format!("{what}, block {} of {}", b + 1, t.nblocks())))
    .collect::<Result<Vec<_>>>()?;
    for (b, w) in ends.windows(2).enumerate() {
        let (r, q) = (t.blocks()[b].ref_id, t.blocks()[b + 1].ref_id);
        ensure!(r < q || r == q && order(&w[0].1, &w[1].0) == Ordering::Less, "{what}: blocks {} and {} out of order", b + 1, b + 2);
    }
    Ok(ends.iter().map(|e| e.2).sum())
}

/// The primary alignments and the merged pairs of the tables are those the scan counted (not for barcoded files, whose UMI duplicates are not stored, nor
/// for files without mate information: imports, scans of old versions).
fn counted(s: &Sjc, merged: u64) -> Result<()> {
    if s.bc.is_some() || !s.pair_info {
        return Ok(());
    }
    let o = &s.stats.outcomes;
    let have: u64 = tally(s).iter().map(|t| t.primary).sum();
    let gone = o[outcome::UNMAPPED] + o[outcome::SECONDARY] + o[outcome::SUPPL] + unusable(s);
    // an alignment both secondary and supplementary is in two of the counts
    let both = o[outcome::SECONDARY].min(o[outcome::SUPPL]);
    let want = s.stats.n_records.saturating_sub(gone);
    ensure!((want..=want + both).contains(&have), "{have} primary alignments in the tables, {want} by the header");
    ensure!(merged == o[outcome::MATE_MERGED], "{merged} merged pairs in the tables, {} by the header", o[outcome::MATE_MERGED]);
    Ok(())
}
