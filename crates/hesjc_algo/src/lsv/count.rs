//! The reads across the two ends of an intron.
use super::graph::Gap;
use super::EvParams;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::Sjc;
use crate::util::fmt::norm_chrom;
use he_par::prelude::*;

/// The reads of every gap in every sample, at its left and its right end: an aligned block with `anchor` bases on both sides.
pub fn sjcs__gaps(db: &JcDb, sjcs: &[&Sjc], gaps: &[Gap], p: &EvParams) -> Vec<Vec<[u32; 2]>> {
    // per chromosome of the annotation: (end of the intron, strand, 2 * gap + side), sorted
    let mut ends: Vec<Vec<(i64, u8, usize)>> = vec![Vec::new(); db.chroms.len()];
    for (i, g) in gaps.iter().enumerate() {
        ends[g.cid as usize].extend([(g.js, g.strand, 2 * i), (g.je, g.strand, 2 * i + 1)]);
    }
    ends.iter_mut().for_each(|v| v.sort_unstable());
    let pol = p.policy();
    let per: Vec<Vec<u32>> = sjcs
        .par()
        .map(|s| {
            let at: Vec<&[(i64, u8, usize)]> = s.refs.iter().map(|r| db.chrom_id(&norm_chrom(&r.0)).map_or(&[][..], |c| &ends[c as usize][..])).collect();
            let mut n = vec![0u32; 2 * gaps.len()];
            let mut add = |ref_id: u32, strand: Option<u8>, (a, b): (i64, i64), c: u32| {
                let v = at[ref_id as usize];
                let from = v.partition_point(|x| x.0 < a + p.anchor);
                for x in v[from..].iter().take_while(|x| x.0 <= b - p.anchor) {
                    if strand.is_none_or(|st| st == x.1) {
                        n[x.2] += c;
                    }
                }
            };
            for (k, c, st) in pol.iter_exon(s) {
                add(k.ref_id, st, (k.start0 as i64, k.end0()), c);
            }
            for (k, c, st) in pol.iter_splice(s) {
                k.blocks().iter().for_each(|&b| add(k.ref_id, st, b, c));
            }
            n
        })
        .collect();
    (0..gaps.len()).map(|i| per.iter().map(|n| [n[2 * i], n[2 * i + 1]]).collect()).collect()
}
