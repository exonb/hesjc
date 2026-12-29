//! Fragment counts per bin and junction reads per sample. A read pair counts once for every bin one of its
//! aligned blocks overlaps (not its intron span, not the insert between its mates), as dexseq_count.py counts pairs; a pair on the bins
//! of two aggregate genes (either strand when unstranded) is ambiguous and dropped. Unique pairs (NH = 1; `.sjc` with unmerged pairs
//! recorded, else overlapping mates merged and the others as mates). The junction reads (fragments; gaps of >= 20 bp between blocks)
//! give the PSI of the mapped events.
use super::bins::Bins;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, ReadPolicy, Sjc};
use crate::util::fmt::norm_chrom;
use he_hash::AHashMap;
use he_par::prelude::*;

/// Shortest gap between two blocks that is an intron (shorter gaps are deletions).
pub const MIN_INTRON: i64 = 20;

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct DxCount {
    /// per sample (order of the `.sjc`), one count per bin
    pub bins: Vec<Vec<u32>>,
    /// junctions sorted by (chromosome id, js, je): reads per sample, and the strands its reads were given (bit 1 '+', 2 '-', 4 unknown)
    pub junc: Vec<((u32, i64, i64), Vec<u32>, u8)>,
    /// per sample: fragments counted on bins, ambiguous fragments
    pub counted: Vec<u64>,
    pub ambiguous: Vec<u64>,
}

struct Task {
    s: usize,
    cid: u32,
    /// counts of the chromosome's bin range
    c: Vec<u32>,
    junc: AHashMap<(i64, i64), (u32, u8)>,
    counted: u64,
    ambiguous: u64,
}

/// Strand code of a pattern: `Some(b'+' | b'-')` known, `None` either.
fn strand_of(req: Option<u8>, xs: u8) -> Option<u8> {
    req.or(match xs {
        1 => Some(b'+'),
        2 => Some(b'-'),
        _ => None,
    })
}

/// The counts of one sample: one per bin, its junctions `(chromosome id, js, je, reads, strand bits)` sorted, fragments counted on
/// bins and ambiguous ones. Label-free and independent of the other samples (cached one sample at a time, `bin`).
#[derive(Clone, Debug, Default)]
pub struct DxSample {
    pub bins: Vec<u32>,
    pub junc: Vec<(u32, i64, i64, u32, u8)>,
    pub counted: u64,
    pub ambiguous: u64,
}

/// Stage: `.sjc` -> bin counts and junction reads of every sample.
pub fn sjcs__dxcount(db: &JcDb, sjcs: &[&Sjc], bins: &Bins, lib: LibType) -> DxCount {
    dxsamples__dxcount(sjcs__dxsamples(db, sjcs, bins, lib), bins.bins.len())
}

/// The samples' counts in one table.
pub fn dxsamples__dxcount(samples: Vec<DxSample>, nbins: usize) -> DxCount {
    let ns = samples.len();
    let mut out = DxCount { bins: Vec::with_capacity(ns), junc: Vec::new(), counted: vec![0; ns], ambiguous: vec![0; ns] };
    let mut junc: AHashMap<(u32, i64, i64), (Vec<u32>, u8)> = AHashMap::new();
    for (s, x) in samples.into_iter().enumerate() {
        out.counted[s] = x.counted;
        out.ambiguous[s] = x.ambiguous;
        for (cid, js, je, n, bit) in x.junc {
            let e = junc.entry((cid, js, je)).or_insert_with(|| (vec![0; ns], 0));
            e.0[s] += n;
            e.1 |= bit;
        }
        debug_assert_eq!(x.bins.len(), nbins);
        out.bins.push(x.bins);
    }
    out.junc = junc.into_iter().map(|(k, (v, b))| (k, v, b)).collect();
    out.junc.sort_unstable_by_key(|x| x.0);
    out
}

/// Stage: `.sjc` -> the counts of every sample, each on its own.
pub fn sjcs__dxsamples(db: &JcDb, sjcs: &[&Sjc], bins: &Bins, lib: LibType) -> Vec<DxSample> {
    let pol = ReadPolicy::unique_pairs(lib);
    let jpol = ReadPolicy::unique_fragments(lib);
    // unstranded: the strand of a read is not used (dexseq_count.py -s no), so a fragment on the bins of an antisense gene is
    // ambiguous like one on two genes of a strand, and the whole fragment is dropped
    let stranded = !matches!(lib, LibType::Unstranded);
    let mut tasks: Vec<(usize, u32, u32)> = Vec::new();
    for (s, sj) in sjcs.iter().enumerate() {
        for (r, (name, _)) in sj.refs.iter().enumerate() {
            if let Some(cid) = db.chrom_id(&norm_chrom(name)) {
                if bins.by_chrom.contains_key(&cid) {
                    tasks.push((s, r as u32, cid));
                }
            }
        }
    }
    tasks.sort_by_key(|&(s, r, _)| (std::cmp::Reverse(sjcs[s].refs[r as usize].1), s, r));
    let done: Vec<Task> = tasks
        .par()
        .map(|&(s, r, cid)| {
            let cb = &bins.by_chrom[&cid];
            let mut t = Task { s, cid, c: vec![0; cb.hi - cb.lo], junc: AHashMap::new(), counted: 0, ambiguous: 0 };
            let mut hit: Vec<u32> = Vec::new();
            let add = |t: &mut Task, blocks: &[(i64, i64)], st: Option<u8>, n: u32, hit: &mut Vec<u32>| {
                hit.clear();
                for &(a, b) in blocks {
                    for &(_, _, bi) in cb.overlapping(a, b) {
                        let ag = &bins.aggs[bins.agg_of[bi as usize] as usize];
                        if st.is_some_and(|x| x != ag.strand()) {
                            continue;
                        }
                        hit.push(bi);
                    }
                }
                if hit.is_empty() {
                    return;
                }
                hit.sort_unstable();
                hit.dedup();
                let a0 = bins.agg_of[hit[0] as usize];
                if hit.iter().any(|&b| bins.agg_of[b as usize] != a0) {
                    t.ambiguous += n as u64;
                    return;
                }
                t.counted += n as u64;
                for &b in hit.iter() {
                    t.c[b as usize - cb.lo] += n;
                }
            };
            for tab in pol.exon_tables(sjcs[s]) {
                for (k, n) in tab.iter_ref(r) {
                    let Some(req) = pol.exon(&k) else { continue };
                    add(&mut t, &[(k.start0 as i64, k.end0())], req, n, &mut hit);
                }
            }
            // bins: every pair once (`unique_pairs`: merged fragments, unmerged pairs, mates without a recorded pair), on its aligned
            // blocks as they are (a gap between blocks is not exonic, whether a junction or the insert between two mates)
            let mut blk: Vec<(i64, i64)> = Vec::new();
            for tab in pol.splice_tables_of(sjcs[s], r) {
                for (k, n) in tab.iter() {
                    let Some(req) = pol.splice(&k) else { continue };
                    blk.clear();
                    blk.extend(k.blocks());
                    let st = strand_of(req, k.xs);
                    add(&mut t, &blk, if stranded { st } else { None }, n, &mut hit);
                }
            }
            // junction reads: fragments (the gaps of an unmerged pair are not all junctions); gaps below `MIN_INTRON` are deletions
            for tab in jpol.splice_tables(sjcs[s]) {
                for (k, n) in tab.iter_ref(r) {
                    let Some(req) = jpol.splice(&k) else { continue };
                    blk.clear();
                    for (a, b) in k.block_iter() {
                        match blk.last_mut() {
                            Some(l) if a - l.1 < MIN_INTRON => l.1 = b,
                            _ => blk.push((a, b)),
                        }
                    }
                    let bit = match strand_of(req, k.xs) {
                        Some(b'+') => 1u8,
                        Some(b'-') => 2,
                        _ => 4,
                    };
                    for w in blk.windows(2) {
                        let e = t.junc.entry((w[0].1, w[1].0)).or_insert((0, 0));
                        e.0 += n;
                        e.1 |= bit;
                    }
                }
            }
            t
        })
        .collect();
    let mut out: Vec<DxSample> = (0..sjcs.len()).map(|_| DxSample { bins: vec![0; bins.bins.len()], ..Default::default() }).collect();
    for t in done {
        let lo = bins.by_chrom[&t.cid].lo;
        let o = &mut out[t.s];
        for (i, &c) in t.c.iter().enumerate() {
            o.bins[lo + i] += c;
        }
        o.counted += t.counted;
        o.ambiguous += t.ambiguous;
        o.junc.extend(t.junc.into_iter().map(|((js, je), (n, bit))| (t.cid, js, je, n, bit)));
    }
    out.par_mut().for_each(|o| o.junc.sort_unstable());
    out
}

impl DxCount {
    /// the reads per sample of junction (cid, js, je) (None: not a junction of the reads)
    pub fn reads(&self, cid: u32, js: i64, je: i64) -> Option<&[u32]> {
        self.junc.binary_search_by_key(&(cid, js, je), |x| x.0).ok().map(|i| &self.junc[i].1[..])
    }
    /// the strands the reads of junction (cid, js, je) were given (None: not a junction of the reads)
    pub fn strands(&self, cid: u32, js: i64, je: i64) -> Option<u8> {
        self.junc.binary_search_by_key(&(cid, js, je), |x| x.0).ok().map(|i| self.junc[i].2)
    }
}
