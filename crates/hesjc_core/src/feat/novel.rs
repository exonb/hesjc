//! Novel (unannotated) exon discovery with a coverage-peak test.
use super::junction::JFeat;
use super::{ChromCov, FeatParams, Masks};
use crate::indexer::jcdb::JcDb;
use he_hash::AHashMap;

/// How the exon boundaries were found. [FT-N2, FT-N3]
pub mod bound {
    /// both ends are junction ends
    pub const BOTH: u8 = 0;
    /// start from a junction, end estimated from the coverage drop
    pub const START_KNOWN: u8 = 1;
    /// end from a junction, start estimated
    pub const END_KNOWN: u8 = 2;
    pub fn name(b: u8) -> &'static str {
        match b {
            BOTH => "both",
            START_KNOWN => "start_known",
            _ => "end_known",
        }
    }
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct NovelExon {
    pub cid: u32,
    pub strand: u8,
    pub gene: Option<u32>,
    pub s: i64,
    pub e: i64,
    pub bound: u8,
    /// junctions ending at `s` (je == s) and starting at `e` (js == e)
    pub left_j: Vec<(i64, i64)>,
    pub right_j: Vec<(i64, i64)>,
    pub reads: f64,
    /// per sample mean depth inside and fold over the flanks
    pub depth: Vec<f32>,
    pub fold: Vec<f32>,
    pub n_peak: u32,
    pub supported: bool,
    pub microexon: bool,
    /// estimated boundary closer than the 20 bp run window
    pub short_est: bool,
}

impl NovelExon {
    pub fn len(&self) -> i64 {
        self.e - self.s
    }
    /// reciprocal-min overlap fraction with [s, e)
    pub fn overlap_frac(&self, s: i64, e: i64) -> f64 {
        let o = (self.e.min(e) - self.s.max(s)).max(0) as f64;
        o / ((self.e - self.s).min(e - s).max(1)) as f64
    }
}

/// estimate the far boundary of an exon that starts (`dir = 1`) or ends (`dir = -1`) at `x0`.
/// Returns the boundary, or None for open / annotated-extension / uncovered candidates.
fn estimate(cc: &ChromCov, m: &Masks, st: u8, x0: i64, dir: i64, p: &FeatParams) -> Option<i64> {
    const RUN: usize = 20;
    let len = p.novel_max_len + RUN as i64;
    let (a, b) = if dir > 0 { (x0, x0 + len) } else { (x0 - len, x0) };
    if a < 0 {
        return None;
    }
    let mut prof = cc.pooled(a, b);
    if dir < 0 {
        prof.reverse();
    }
    let d0 = prof[..5].iter().sum::<f64>() / 5.0;
    if d0 <= 0.0 {
        return None;
    }
    let bg = if dir > 0 { cc.pooled_outside(&m.all, x0 - p.novel_flank, x0) } else { cc.pooled_outside(&m.all, x0, x0 + p.novel_flank) };
    let thr = (2.0 * bg).max(0.1 * d0);
    let mut run = 0usize;
    for (k, &v) in prof.iter().enumerate().skip(1) {
        if v < thr {
            run += 1;
            if run == RUN {
                let off = (k + 1 - RUN) as i64;
                let x1 = x0 + dir * off;
                let (s, e) = if dir > 0 { (x0, x1) } else { (x1, x0) };
                if m.strand(st).overlaps(s, e) {
                    return None;
                }
                return Some(x1);
            }
        } else {
            run = 0;
        }
    }
    None
}

/// per-sample peak test of [s, e).
fn peak(cc: &ChromCov, m: &Masks, s: i64, e: i64, p: &FeatParams) -> (Vec<f32>, Vec<f32>, u32) {
    let mut depth = Vec::with_capacity(cc.f.len());
    let mut fold = Vec::with_capacity(cc.f.len());
    let mut n = 0;
    for f in &cc.f {
        let din = f.mean(s, e);
        let (a1, l1) = m.all.outside(f, s - p.novel_flank, s);
        let (a2, l2) = m.all.outside(f, e, e + p.novel_flank);
        let bgf = if l1 + l2 > 0 { (a1 + a2) / (l1 + l2) as f64 } else { 0.0 };
        let fo = (din + 0.5) / (bgf + 0.5);
        if fo >= p.novel_fold && din >= p.novel_min_depth {
            n += 1;
        }
        depth.push(din as f32);
        fold.push(fo as f32);
    }
    (depth, fold, n)
}

/// Novel exon candidates of one chromosome. [FT-N1..FT-N7]
pub fn chrom__novel(db: &JcDb, cid: u32, jf: &[JFeat], cc: &ChromCov, m: &Masks, p: &FeatParams) -> Vec<NovelExon> {
    // candidate ends by strand: right ends (exon starts at je), left ends (exon ends at js)
    let mut starts: AHashMap<(u8, i64), Vec<(i64, i64)>> = AHashMap::new();
    let mut ends: AHashMap<(u8, i64), Vec<(i64, i64)>> = AHashMap::new();
    let mut reads: AHashMap<(i64, i64), f64> = AHashMap::new();
    for f in jf {
        // stranded samples: only reads compatible with the junction's gene strand count
        let r = if p.strand_check { f.ev.reads_on(f.strand) } else { f.ev.reads };
        if r < p.novel_min_reads || f.ev.positions < 2 {
            continue;
        }
        let mk = m.strand(f.strand);
        reads.insert((f.js, f.je), r);
        if !mk.contains(f.je) {
            starts.entry((f.strand, f.je)).or_default().push((f.js, f.je));
        }
        if !mk.contains(f.js - 1) {
            ends.entry((f.strand, f.js)).or_default().push((f.js, f.je));
        }
    }
    // mutual nearest pairs per strand
    let mut cands: Vec<(u8, i64, i64, u8, Vec<(i64, i64)>, Vec<(i64, i64)>)> = Vec::new();
    for st in [b'+', b'-', b'.'] {
        let mut a: Vec<i64> = starts.keys().filter(|k| k.0 == st).map(|k| k.1).collect();
        let mut d: Vec<i64> = ends.keys().filter(|k| k.0 == st).map(|k| k.1).collect();
        a.sort_unstable();
        d.sort_unstable();
        let mut paired_a = vec![false; a.len()];
        let mut paired_d = vec![false; d.len()];
        for (i, &x) in a.iter().enumerate() {
            let k = d.partition_point(|&y| y <= x);
            if k >= d.len() || d[k] - x > p.novel_max_len {
                continue;
            }
            let y = d[k];
            // nearest start left of y must be x
            let ka = a.partition_point(|&z| z < y);
            if ka == 0 || a[ka - 1] != x {
                continue;
            }
            if m.strand(st).overlaps(x, y) {
                continue;
            }
            paired_a[i] = true;
            paired_d[k] = true;
            cands.push((st, x, y, bound::BOTH, starts[&(st, x)].clone(), ends[&(st, y)].clone()));
        }
        // unpaired ends
        let unpaired: Vec<(i64, i64)> = a
            .iter()
            .enumerate()
            .filter(|(i, _)| !paired_a[*i])
            .map(|(_, &x)| (x, 1i64))
            .chain(d.iter().enumerate().filter(|(i, _)| !paired_d[*i]).map(|(_, &y)| (y, -1i64)))
            .collect();
        let est: Vec<(i64, i64, i64)> = he_par::map(&unpaired, |&(x0, dir)| estimate(cc, m, st, x0, dir, p).map(|x1| (x0, dir, x1))).into_iter().flatten().collect();
        for (x0, dir, x1) in est {
            if dir > 0 {
                cands.push((st, x0, x1, bound::START_KNOWN, starts[&(st, x0)].clone(), vec![]));
            } else {
                cands.push((st, x1, x0, bound::END_KNOWN, vec![], ends[&(st, x0)].clone()));
            }
        }
    }
    // merge identical coordinates
    let mut merged: AHashMap<(u8, i64, i64), (u8, Vec<(i64, i64)>, Vec<(i64, i64)>)> = AHashMap::new();
    for (st, s, e, b, l, r) in cands {
        let x = merged.entry((st, s, e)).or_insert((b, vec![], vec![]));
        x.0 = x.0.min(b);
        x.1.extend(l);
        x.2.extend(r);
    }
    let bounded: Vec<(u8, i64, i64)> = merged.iter().filter(|(_, v)| v.0 == bound::BOTH).map(|(k, _)| *k).collect();
    let mut keys: Vec<(u8, i64, i64)> = merged
        .keys()
        .copied()
        .filter(|k| {
            merged[k].0 == bound::BOTH
                || !bounded.iter().any(|b| {
                    b.0 == k.0 && {
                        let o = (b.2.min(k.2) - b.1.max(k.1)).max(0) as f64;
                        o / ((b.2 - b.1).min(k.2 - k.1).max(1)) as f64 >= 0.5
                    }
                })
        })
        .collect();
    keys.sort_unstable();
    he_par::map(&keys, |&(st, s, e)| {
            let (b, mut l, mut r) = merged[&(st, s, e)].clone();
            l.sort_unstable();
            l.dedup();
            r.sort_unstable();
            r.dedup();
            let rd: f64 = l.iter().chain(r.iter()).map(|j| reads.get(j).copied().unwrap_or(0.0)).sum();
            let (depth, fold, n_peak) = peak(cc, m, s, e, p);
            let gene = if st == b'+' || st == b'-' { db.genes_containing(cid, s, e, Some(st)).first().copied() } else { None };
            NovelExon {
                cid,
                strand: st,
                gene,
                s,
                e,
                bound: b,
                left_j: l,
                right_j: r,
                reads: rd,
                depth,
                fold,
                n_peak,
                supported: n_peak >= p.novel_min_samples,
                microexon: e - s < p.microexon_len,
                short_est: b != bound::BOTH && e - s < 20,
            }
        })
        .into_iter()
        .collect()
}
