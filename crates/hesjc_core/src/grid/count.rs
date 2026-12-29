//! Counting a sample at the cuts of a plan: per cut the junction reads ending there (Jl), starting there (Jr) and the unspliced
//! reads crossing it with the anchor on both sides (C); a cell's flux from its two cuts. Counts are integers in reads (mates): an
//! unmerged mate 1, a merged pair 2 (`mw`; 1 = independent observations, a merged pair once), a single-end read 1.
use super::types::*;
use crate::genecount::simple::policy;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{lib_of_counts, LibType, Sjc};

/// reads per fragment of a library
pub fn per_frag(s: &Sjc) -> u32 {
    if s.paired { 2 } else { 1 }
}

/// a sample's library type from its strand counts (unstranded when it cannot be told)
pub fn lib_of(s: &Sjc) -> LibType {
    let (a, d) = s.strand();
    lib_of_counts(a, d).unwrap_or(LibType::Unstranded)
}

/// `c` reads thinned by `th`: every read kept with probability p, the draw fixed by (seed, read pattern), so a pattern's reads
/// are thinned alike wherever they are counted (junctions and blocks)
pub fn thin<K: std::hash::Hash>(c: u32, th: Thin, k: &K) -> u32 {
    let Some((p, seed)) = th else { return c };
    use std::hash::{Hash, Hasher};
    let mut h = std::hash::DefaultHasher::new();
    seed.hash(&mut h);
    k.hash(&mut h);
    let mut z = h.finish();
    let lim = (p * u64::MAX as f64) as u64;
    (0..c).filter(|_| {
        // splitmix64
        z = z.wrapping_add(0x9E3779B97F4A7C15);
        let mut x = z;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
        (x ^ (x >> 31)) < lim
    }).count() as u32
}

/// A sample's junctions in independent observations: as gridcheck's junction_reads without a genome (the strand of the library or
/// the read, else the strand whose cut points fit better), every read pattern's count once, a merged pair being one observation
pub fn junction_obs(db: &JcDb, cut: &he_hash::AHashSet<(u32, u8, i64)>, x: &Sjc, lib: LibType, th: Thin) -> Junc {
    let pol = policy(lib);
    let cids: Vec<Option<u32>> = x.refs.iter().map(|(nm, _)| if matches!(nm.as_str(), "chrM" | "MT" | "M" | "chrMT") { None } else { db.chrom_id(nm) }).collect();
    let mut jr = Junc::default();
    for (k, c, req) in pol.iter_splice(x) {
        let Some(cid) = cids.get(k.ref_id as usize).copied().flatten() else { continue };
        let strand = req.or(k.xs_strand());
        let c = thin(c as u32, th, &k);
        if c == 0 {
            continue;
        }
        for &(js, je) in &k.j {
            let (js, je) = (js as i64, je as i64);
            let sd = strand.unwrap_or_else(|| {
                let f = |d: u8| cut.contains(&(cid, d, js)) as u8 + cut.contains(&(cid, d, je)) as u8;
                if f(b'-') > f(b'+') { b'-' } else { b'+' }
            });
            *jr.entry((cid, sd, js, je)).or_insert(0) += c;
        }
    }
    jr
}

/// raw counts at every cut of one sample in reads (junction reads `junc` as given)
pub fn count_cuts(db: &JcDb, x: &Sjc, lib: LibType, junc: &Junc, strands: &Strands, ncut: usize) -> CutCounts {
    count_cuts_w(db, x, lib, junc, strands, ncut, 2, None)
}

/// one sample's counts at every cut in independent observations (the counts the grid's test takes)
pub fn count_obs(db: &JcDb, ann: &he_hash::AHashSet<(u32, u8, i64)>, x: &Sjc, strands: &Strands, ncut: usize) -> CutCounts {
    let lib = lib_of(x);
    count_cuts_w(db, x, lib, &junction_obs(db, ann, x, lib, None), strands, ncut, 1, None)
}

/// count_cuts with the weight of a merged pair's pattern (2: reads, its two mates; 1: independent observations); the junction
/// counts `junc` are taken as given
pub fn count_cuts_w(db: &JcDb, x: &Sjc, lib: LibType, junc: &Junc, strands: &Strands, ncut: usize, mw: u32, th: Thin) -> CutCounts {
    let mut v = vec![[0u32; 3]; ncut];
    for (&(cid, sd, js, je), &w) in junc {
        if let Some(st) = strands.get(&(cid, sd)) {
            if let Ok(k) = st.pos.binary_search(&je) {
                v[st.id[k]][0] += w;
            }
            if let Ok(k) = st.pos.binary_search(&js) {
                v[st.id[k]][1] += w;
            }
        }
    }
    blocks(db, x, lib, mw, th, |cid, req, bs, be, w| {
        for sd in [b'+', b'-'] {
            if req.is_some_and(|r| r != sd) {
                continue;
            }
            if let Some(st) = strands.get(&(cid, sd)) {
                crossed(st, bs, be, |k| v[k][2] += w);
            }
        }
    });
    v
}

/// every aligned block of a sample's reads: (chrom, strand of the read or None, start, end, weight); a spliced read of an
/// unstranded library takes the strand of its XS
pub fn blocks(db: &JcDb, x: &Sjc, lib: LibType, mw: u32, th: Thin, mut f: impl FnMut(u32, Option<u8>, i64, i64, u32)) {
    let pol = policy(lib);
    let cids: Vec<Option<u32>> = x.refs.iter().map(|(n, _)| db.chrom_id(n)).collect();
    for (r, cid) in cids.iter().enumerate() {
        let Some(cid) = *cid else { continue };
        for t in pol.splice_tables(x) {
            for (k, c) in t.iter_ref(r as u32) {
                let Some(req) = pol.splice(&k) else { continue };
                let req = req.or(k.xs_strand());
                let w = thin(c as u32, th, &k) * if x.paired && k.merged() { mw } else { 1 };
                for (bs, be) in k.block_iter() {
                    f(cid, req, bs as i64, be as i64, w);
                }
            }
        }
        for t in pol.exon_tables(x) {
            for (k, c) in t.iter_ref(r as u32) {
                let Some(req) = pol.exon(&k) else { continue };
                let w = thin(c as u32, th, &k) * if x.paired && k.merged() { mw } else { 1 };
                f(cid, req, k.start0 as i64, k.end0() as i64, w);
            }
        }
    }
}

/// a stranded sample's reads of the other strand crossing every cut (reads, as C counts the cut's own strand)
pub fn anti_cuts(db: &JcDb, x: &Sjc, lib: LibType, strands: &Strands, ncut: usize) -> Vec<u32> {
    let mut v = vec![0u32; ncut];
    blocks(db, x, lib, 2, None, |cid, req, bs, be, w| {
        let Some(r) = req else { return };
        let sd = if r == b'+' { b'-' } else { b'+' };
        if let Some(st) = strands.get(&(cid, sd)) {
            crossed(st, bs, be, |k| v[k] += w);
        }
    });
    v
}

/// the cuts (ids) a block [bs, be) crosses with the anchors on both sides
pub fn crossed(st: &Strand, bs: i64, be: i64, mut f: impl FnMut(usize)) {
    let lo = st.pos.partition_point(|&p| p <= bs);
    for k in lo..st.pos.len() {
        let p = st.pos[k];
        if p >= be {
            break;
        }
        if bs <= p - st.al[k] && p + st.ar[k] <= be {
            f(st.id[k]);
        }
    }
}

/// cell flux: reads in + reads out (twice the one side at a gene end)
pub fn flux(c: &Cell, u: &[[u32; 3]]) -> u32 {
    let inn = u[c.a][0] + u[c.a][2];
    let out = u[c.b][1] + u[c.b][2];
    if c.first && !c.last {
        2 * out
    } else if c.last && !c.first {
        2 * inn
    } else {
        inn + out
    }
}

/// every cell's flux from one sample's cut counts
pub fn cell_flux(cells: &[Cell], u: &[[u32; 3]]) -> Vec<u32> {
    cells.iter().map(|c| flux(c, u)).collect()
}
