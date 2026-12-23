//! `sjcs__sbcount`: junction read counts (regtools-like) and RI boundary-window counts (featureCounts-like)
//! of the features the events need. [R-SB-J1..J4]
use super::events::{Kind, SbEvents};
use super::EvParams;
use crate::indexer::jcdb::JcDb;
use crate::jmat::{JFilter, Junc, StrandMode};
use crate::indexer::sjc::{flags, pair, Level, LibType, ReadPolicy, Sjc};
use crate::util::fmt::norm_chrom;
use he_hash::AHashMap;
use he_par::prelude::*;

/// High bit of a feature id: boundary window (otherwise junction).
pub const WIN: u32 = 1 << 31;

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct SbCount {
    pub samples: Vec<String>,
    /// per kind: index into `SbEvents::ev[k]` of every event that is analysed, and its feature ids
    /// (the order of the fields of the event; RI: start window, end window, intron junction) [R-SB-J4]
    pub kept: [Vec<u32>; 8],
    pub fi: [Vec<Vec<u32>>; 8],
    /// junction features: (chrom id of the jcdb, js, je); counts row-major [junction][sample]
    pub juncs: Vec<(u32, i64, i64)>,
    pub jcounts: he_hvb::Arr<u32>,
    /// windows: (chrom id of the jcdb, 0-based start of the 2 bp window)
    pub wins: Vec<(u32, i64)>,
    pub wcounts: he_hvb::Arr<u32>,
}

impl SbCount {
    pub fn n(&self) -> usize {
        self.samples.len()
    }
    pub fn row(&self, f: u32) -> &[u32] {
        let n = self.n();
        if f & WIN != 0 {
            let i = (f & !WIN) as usize;
            &self.wcounts[i * n..(i + 1) * n]
        } else {
            let i = f as usize;
            &self.jcounts[i * n..(i + 1) * n]
        }
    }
}

/// Window / junction read policies (junctions as regtools extracts them: secondary alignments count, as in the original workflow).
pub fn junction_policy() -> ReadPolicy {
    ReadPolicy::regtools(LibType::Unstranded, true, false)
}
/// The junction counts, as a spec of the junction round: regtools-like extraction (junction-level anchor), strands merged later.
pub fn junction_spec(p: &EvParams) -> (ReadPolicy, JFilter) {
    (junction_policy(), JFilter { anchor: p.anchor, anchor_max: true, internal_free: false, min_intron: p.min_intron, max_intron: p.max_intron, strand: StrandMode::Xs })
}
/// featureCounts of the original workflow runs with `-p` but without `--countReadPairs` ("Count read pairs : no" in its log): every mate is counted, also in paired-end data.
pub fn window_policy(_paired: bool) -> ReadPolicy {
    ReadPolicy { level: Level::Mate, allow: flags::INDEL | flags::NONPROPER | flags::CLIPPED, read_length: None, lib: LibType::Unstranded, pair_deny: pair::MATE_UNMAPPED, qual_deny: 0 }
}

/// Shiba intron (a, b) -> `.sjc` junction (js, je).
fn jkey(a: i64, b: i64) -> (i64, i64) {
    (a, b - 1)
}

/// Stage: the events, their junctions' counts (`jm`, `junction_spec` of the junction round) and the samples (the RI windows) -> counts.
pub fn sjcs__sbcount(db: &JcDb, sjcs: &[&Sjc], evs: &SbEvents, jm: &crate::jmat::JuncMatrix) -> SbCount {
    let n = sjcs.len();
    let mut out = SbCount { samples: sjcs.iter().map(|s| s.sample.clone()).collect(), ..Default::default() };
    // 1. features of all events
    let mut jid: AHashMap<(u32, i64, i64), u32> = AHashMap::new();
    let mut wid: AHashMap<(u32, i64), u32> = AHashMap::new();
    let mut jf = |cid: u32, a: i64, b: i64, out: &mut SbCount| -> u32 {
        let (js, je) = jkey(a, b);
        *jid.entry((cid, js, je)).or_insert_with(|| {
            out.juncs.push((cid, js, je));
            (out.juncs.len() - 1) as u32
        })
    };
    let mut raw: [Vec<(u32, Vec<u32>, bool)>; 8] = Default::default();
    for (k, kind) in super::events::KINDS.iter().enumerate() {
        for (ei, e) in evs.ev[k].iter().enumerate() {
            let cid = db.gene_cid(e.gene);
            let mut f: Vec<u32> = Vec::new();
            if *kind == Kind::Ri {
                let (a, b) = e.ix[0][0];
                for p0 in [a - 1, b - 2] {
                    let w = *wid.entry((cid, p0)).or_insert_with(|| {
                        out.wins.push((cid, p0));
                        (out.wins.len() - 1) as u32
                    });
                    f.push(w | WIN);
                }
                f.push(jf(cid, a, b, &mut out));
            } else {
                for g in &e.ix {
                    for &(a, b) in g {
                        f.push(jf(cid, a, b, &mut out));
                    }
                }
            }
            raw[k].push((ei as u32, f, *kind == Kind::Ri));
        }
    }
    // 2. junction counts (the junction round's), strands merged
    let jchrom: AHashMap<&str, u32> = jm.chroms.iter().enumerate().map(|(i, c)| (c.as_str(), i as u32)).collect();
    let cmap: Vec<Option<u32>> = db.chroms.iter().map(|c| jchrom.get(c.as_str()).copied()).collect();
    let nj = out.juncs.len();
    let mut jcounts = vec![0u32; nj * n];
    let present: Vec<bool> = jcounts
        .par_chunks_mut(n.max(1))
        .zip(out.juncs.par())
        .map(|(row, &(cid, js, je))| {
            let Some(jc) = cmap[cid as usize] else { return false };
            let mut any = false;
            for st in [b'+', b'-', b'.', b'?'] {
                if let Some(i) = jm.find(&Junc { chrom: jc, strand: st, js, je }) {
                    any = true;
                    for (r, &v) in row.iter_mut().zip(jm.row(i)) {
                        *r += v;
                    }
                }
            }
            any
        })
        .collect();
    out.jcounts = jcounts.into();
    // 3. boundary windows
    out.wcounts = windows(db, sjcs, &out.wins).into();
    // 4. events analysed: at least one junction seen (RI: always, its windows are part of the table)
    for k in 0..8 {
        for (ei, f, is_ri) in std::mem::take(&mut raw[k]) {
            if is_ri || f.iter().any(|&x| x & WIN == 0 && present[x as usize]) {
                out.kept[k].push(ei);
                out.fi[k].push(f);
            }
        }
    }
    out
}

/// Reads (fragments) covering both bases of every window. [R-SB-J3]
fn windows(db: &JcDb, sjcs: &[&Sjc], wins: &[(u32, i64)]) -> Vec<u32> {
    let n = sjcs.len();
    if wins.is_empty() {
        return Vec::new();
    }
    let mut by_chrom: AHashMap<u32, Vec<(i64, u32)>> = AHashMap::new();
    for (i, &(cid, p0)) in wins.iter().enumerate() {
        by_chrom.entry(cid).or_default().push((p0, i as u32));
    }
    for v in by_chrom.values_mut() {
        v.sort_unstable();
    }
    let pol = window_policy(sjcs.iter().any(|s| s.paired));
    let per: Vec<Vec<u32>> = sjcs
        .par()
        .map(|s| {
            let mut cnt = vec![0u32; wins.len()];
            let rl: Vec<Option<&Vec<(i64, u32)>>> = s.refs.iter().map(|r| db.chrom_id(&norm_chrom(&r.0)).and_then(|c| by_chrom.get(&c))).collect();
            let mut add = |l: &Vec<(i64, u32)>, bs: i64, be: i64, c: u32| {
                if be - bs < 2 {
                    return;
                }
                let mut i = l.partition_point(|w| w.0 < bs);
                while i < l.len() && l[i].0 <= be - 2 {
                    cnt[l[i].1 as usize] += c;
                    i += 1;
                }
            };
            for (k, c, _) in pol.iter_exon(s) {
                if let Some(l) = rl[k.ref_id as usize] {
                    add(l, k.start0 as i64, k.end0(), c);
                }
            }
            for (k, c, _) in pol.iter_splice(s) {
                if let Some(l) = rl[k.ref_id as usize] {
                    let m = k.j.len();
                    add(l, k.start0(), k.j[0].0 as i64, c);
                    for q in 1..m {
                        add(l, k.j[q - 1].1 as i64, k.j[q].0 as i64, c);
                    }
                    add(l, k.j[m - 1].1 as i64, k.end0(), c);
                }
            }
            cnt
        })
        .collect();
    let mut out = vec![0u32; wins.len() * n];
    for (s, cnt) in per.iter().enumerate() {
        for (w, &v) in cnt.iter().enumerate() {
            out[w * n + s] = v;
        }
    }
    out
}
