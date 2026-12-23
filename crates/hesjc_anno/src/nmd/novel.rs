//! Novel exons and junctions of the samples, placed in the genes they lie in.
use super::Extra;
use hesjc_core::feat::nsjc::{merged__candidates, Merged, MergedJunc};
use hesjc_core::feat::FeatParams;
use hesjc_core::indexer::jcdb::JcDb;
use std::collections::{HashMap, HashSet};

/// Stage: merged evidence -> novel structures per gene, with the numbers of junctions and exons placed. A junction counts when seen in
/// `min_samples` samples with `min_reads` reads; an exon when both of its junctions do.
pub fn merged__extra(m: &Merged, db: &JcDb, p: &FeatParams, min_samples: u32, min_reads: u64) -> (HashMap<usize, Extra>, usize, usize) {
    let mut extra: HashMap<usize, Extra> = HashMap::new();
    let cands = merged__candidates(m, db, p);
    let (mut nj, mut ne) = (0usize, 0usize);
    let ok = |j: &MergedJunc| j.n_samples >= min_samples && j.reads >= min_reads;
    // junctions passing the filter, by chromosome name and (js, je)
    let mut pass: HashSet<(String, i64, i64)> = HashSet::new();
    for c in &m.chroms {
        let Some(cid) = db.chrom_id(&c.chrom) else { continue };
        for j in c.juncs.iter().filter(|j| ok(j)) {
            pass.insert((c.chrom.clone(), j.js as i64, j.je as i64));
            let (js, je) = (j.js as i64, j.je as i64);
            if db.junction_mask(cid, js, je) != 0 {
                continue;
            }
            for gi in db.genes_containing(cid, js, je, None) {
                let st = db.genes[gi as usize].strand;
                let against = if st == b'+' { j.plus == 0 && j.minus > 0 } else { j.minus == 0 && j.plus > 0 };
                if !against {
                    extra.entry(gi as usize).or_default().junctions.push((js, je));
                    nj += 1;
                }
            }
        }
    }
    for c in &cands {
        let Some(cid) = db.chrom_id(&c.chrom) else { continue };
        // both junctions of the exon pass
        if !pass.contains(&(c.chrom.clone(), c.left.other, c.start)) || !pass.contains(&(c.chrom.clone(), c.end, c.right.other)) {
            continue;
        }
        let st = if c.strand == b'.' { None } else { Some(c.strand) };
        for gi in db.genes_containing(cid, c.start, c.end, st) {
            let x = extra.entry(gi as usize).or_default();
            x.exons.push((c.start, c.end));
            x.junctions.push((c.left.other, c.start));
            x.junctions.push((c.end, c.right.other));
            ne += 1;
        }
    }
    (extra, nj, ne)
}
