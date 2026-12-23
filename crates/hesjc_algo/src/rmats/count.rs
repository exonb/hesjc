//! Read counting: `.sjc` x event set -> per-event inclusion / skipping counts.
//!
//! Counts per event are `[jc_inc, jc_skp, body_inc, body_skp]`:
//!   * `jc_*`   : reads that discriminate the two isoforms through a junction, or by crossing
//!                a border that only one isoform has (alt. splice site "across short boundary",
//!                retained-intron exon/intron borders)
//!   * `body_*` : unspliced reads lying completely inside the form-specific region
//! JC counts use `jc_*` only; JCEC counts add the `body_*` values.
//!
//! The rules mirror rMATS but are evaluated on real read coordinates instead of positions
//! snapped to a gene-wide exon partition.
use super::events::{slot, EventSet, Kind};
use super::raw::RawRow;
use crate::util::table::Ints;
use crate::indexer::sjc::{ExKey, ReadPolicy, Sjc, SpKey, Tab};
use crate::util::fmt::norm_chrom;
use crate::util::index::{BucketIndex, BUCKET_SHIFT};
use he_hash::AHashMap;
use anyhow::Result;
use he_par::prelude::*;
use he_rec::dest::Dest;
use std::path::Path;

#[derive(Clone, Copy, Debug)]
pub struct CountOpts {
    /// which alignments are counted [R-C-0]
    pub policy: ReadPolicy,
    /// minimum aligned bases on each side of a border (rMATS `--anchorLength`) [R-C-ANCHOR]
    pub anchor: i64,
}

#[derive(Clone, Copy, Debug)]
struct Hit {
    kind: u8,
    ev: u32,
    gene: u32,
    /// junction role inside the event (meaning depends on the kind, see `eval_junc`)
    role: u8,
    /// the role supports the skipping form
    skip: bool,
}

const R_BODY_INC: u8 = 0;
const R_BODY_SKIP: u8 = 1;
/// retained intron: lo = upstream border (ue), hi = downstream border (ds)
const R_RI: u8 = 2;
/// alt. site with the flanking exon downstream: lo = short end (se), hi = long end (le)
const R_ALT_A: u8 = 3;
/// alt. site with the flanking exon upstream: lo = long start (ls), hi = short start (ss)
const R_ALT_B: u8 = 4;

#[derive(Clone, Copy, Debug)]
struct Region {
    kind: u8,
    ev: u32,
    gene: u32,
    rtype: u8,
    lo: i64,
    hi: i64,
}

/// A distinct form-specific body `[lo, hi]` on one strand; every event slot that counts reads inside it is a member.
#[derive(Clone, Copy, Debug)]
struct Body {
    lo: i64,
    hi: i64,
    strand: u8,
}

pub struct EventIndex {
    bucket: BucketIndex,
    junc: AHashMap<(u32, i64, i64), Vec<Hit>>,
    /// border regions (RI, alt. sites); the bodies are in `body*`
    regions: Vec<Region>,
    /// distinct bodies: many events share one (feature SE triplets of one novel exon), so a read is tested once per body and the
    /// per-body counts are handed to the members after counting
    body: Vec<Body>,
    /// (chromosome id, bucket) -> bodies covering the bucket, sorted by `lo`
    body_ix: AHashMap<(u32, i64), Vec<u32>>,
    /// members of body b: `body_mem[body_off[b]..body_off[b + 1]]` = (kind, event, count slot 2 = inclusion / 3 = skipping)
    body_off: Vec<u32>,
    body_mem: Vec<(u8, u32, u8)>,
    strands: Vec<u8>,
    coords: [Vec<[i64; 8]>; 5],
    pub n: [usize; 5],
}

#[allow(clippy::too_many_arguments)]
fn addj(junc: &mut AHashMap<(u32, i64, i64), Vec<Hit>>, cid: u32, kind: Kind, ev: u32, gene: u32, role: u8, skip: bool, js: i64, je: i64) {
    junc.entry((cid, js, je)).or_default().push(Hit { kind: kind.idx() as u8, ev, gene, role, skip });
}

#[allow(clippy::too_many_arguments)]
fn addr(
    bucket: &mut BucketIndex,
    regions: &mut Vec<Region>,
    btmp: &mut Vec<((u32, u8, i64, i64), (u8, u32, u8))>,
    cid: u32,
    strand: u8,
    chrom: &str,
    kind: Kind,
    ev: u32,
    gene: u32,
    rtype: u8,
    lo: i64,
    hi: i64,
    cover_lo: i64,
    cover_hi: i64,
) {
    if rtype == R_BODY_INC || rtype == R_BODY_SKIP {
        btmp.push(((cid, strand, lo, hi), (kind.idx() as u8, ev, if rtype == R_BODY_INC { 2 } else { 3 })));
        return;
    }
    let id = regions.len() as u32;
    regions.push(Region { kind: kind.idx() as u8, ev, gene, rtype, lo, hi });
    bucket.insert(chrom, cover_lo - 1, cover_hi + 1, id);
}

impl EventIndex {
    pub fn build(es: &EventSet) -> EventIndex {
        let mut ix = EventIndex {
            bucket: BucketIndex::new(),
            junc: AHashMap::new(),
            regions: Vec::new(),
            body: Vec::new(),
            body_ix: AHashMap::new(),
            body_off: vec![0],
            body_mem: Vec::new(),
            strands: es.genes.iter().map(|g| g.strand).collect(),
            coords: Default::default(),
            n: [0; 5],
        };
        let mut btmp: Vec<((u32, u8, i64, i64), (u8, u32, u8))> = Vec::new();
        for kind in Kind::ALL {
            ix.n[kind.idx()] = es.ev[kind.idx()].len();
            for (pos, e) in es.ev[kind.idx()].iter().enumerate() {
                ix.coords[kind.idx()].push(e.c);
                let g = &es.genes[e.gene as usize];
                let cid = ix.bucket.chrom_id(&g.chrom);
                let ev = pos as u32;
                let gi = e.gene;
                let c = &e.c;
                match kind {
                    Kind::SE => {
                        addj(&mut ix.junc, cid, kind, ev, gi, 0, false, c[slot::SE_UE], c[slot::SE_TS]);
                        addj(&mut ix.junc, cid, kind, ev, gi, 1, false, c[slot::SE_TE], c[slot::SE_DS]);
                        addj(&mut ix.junc, cid, kind, ev, gi, 2, true, c[slot::SE_UE], c[slot::SE_DS]);
                        addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_BODY_INC, c[slot::SE_TS], c[slot::SE_TE], c[slot::SE_TS], c[slot::SE_TE]);
                    }
                    Kind::MXE => {
                        // form A = first exon (ts, te), form B = second exon (ss, se); on the minus
                        // strand rMATS swaps the inclusion / skipping columns
                        let a_skip = g.strand == b'-';
                        addj(&mut ix.junc, cid, kind, ev, gi, 0, a_skip, c[slot::MXE_UE], c[slot::MXE_TS]);
                        addj(&mut ix.junc, cid, kind, ev, gi, 1, a_skip, c[slot::MXE_TE], c[slot::MXE_DS]);
                        addj(&mut ix.junc, cid, kind, ev, gi, 2, !a_skip, c[slot::MXE_UE], c[slot::MXE_SS]);
                        addj(&mut ix.junc, cid, kind, ev, gi, 3, !a_skip, c[slot::MXE_SE], c[slot::MXE_DS]);
                        let ta = if a_skip { R_BODY_SKIP } else { R_BODY_INC };
                        let tb = if a_skip { R_BODY_INC } else { R_BODY_SKIP };
                        addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, ta, c[slot::MXE_TS], c[slot::MXE_TE], c[slot::MXE_TS], c[slot::MXE_TE]);
                        addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, tb, c[slot::MXE_SS], c[slot::MXE_SE], c[slot::MXE_SS], c[slot::MXE_SE]);
                    }
                    Kind::A3SS | Kind::A5SS => {
                        if c[slot::ALT_LS] == c[slot::ALT_SS] {
                            // shared start, flanking exon downstream
                            addj(&mut ix.junc, cid, kind, ev, gi, 0, false, c[slot::ALT_LE], c[slot::ALT_FS]);
                            addj(&mut ix.junc, cid, kind, ev, gi, 1, true, c[slot::ALT_SE], c[slot::ALT_FS]);
                            addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_BODY_INC, c[slot::ALT_SE], c[slot::ALT_LE], c[slot::ALT_SE], c[slot::ALT_LE]);
                            addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_ALT_A, c[slot::ALT_SE], c[slot::ALT_LE], c[slot::ALT_LS], c[slot::ALT_LE]);
                        } else {
                            // shared end, flanking exon upstream
                            addj(&mut ix.junc, cid, kind, ev, gi, 0, false, c[slot::ALT_FE], c[slot::ALT_LS]);
                            addj(&mut ix.junc, cid, kind, ev, gi, 1, true, c[slot::ALT_FE], c[slot::ALT_SS]);
                            addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_BODY_INC, c[slot::ALT_LS], c[slot::ALT_SS], c[slot::ALT_LS], c[slot::ALT_SS]);
                            addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_ALT_B, c[slot::ALT_LS], c[slot::ALT_SS], c[slot::ALT_LS], c[slot::ALT_SS]);
                        }
                    }
                    Kind::RI => {
                        addj(&mut ix.junc, cid, kind, ev, gi, 0, true, c[slot::RI_UE], c[slot::RI_DS]);
                        addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_BODY_INC, c[slot::RI_UE], c[slot::RI_DS], c[slot::RI_UE], c[slot::RI_DS]);
                        addr(&mut ix.bucket, &mut ix.regions, &mut btmp, cid, g.strand, &g.chrom, kind, ev, gi, R_RI, c[slot::RI_UE], c[slot::RI_DS], c[slot::RI_US], c[slot::RI_DS]);
                    }
                }
            }
        }
        // distinct bodies, their members, and the bucket lists (sorted by lo so that a read stops at the first body starting after it)
        btmp.sort_unstable();
        for (i, &(key, m)) in btmp.iter().enumerate() {
            if i == 0 || btmp[i - 1].0 != key {
                if i > 0 {
                    ix.body_off.push(ix.body_mem.len() as u32);
                }
                let (cid, strand, lo, hi) = key;
                let b = ix.body.len() as u32;
                ix.body.push(Body { lo, hi, strand });
                let (l, h) = (lo.min(hi), lo.max(hi));
                for k in (l.max(0) >> BUCKET_SHIFT)..=(h.max(0) >> BUCKET_SHIFT) {
                    ix.body_ix.entry((cid, k)).or_default().push(b);
                }
            }
            ix.body_mem.push(m);
        }
        if !btmp.is_empty() {
            ix.body_off.push(ix.body_mem.len() as u32);
        }
        for v in ix.body_ix.values_mut() {
            v.sort_by_key(|&b| ix.body[b as usize].lo);
        }
        ix
    }

    pub fn n_junction_keys(&self) -> usize {
        self.junc.len()
    }
    pub fn n_regions(&self) -> usize {
        self.regions.len()
    }
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct EventCounts {
    pub c: [Vec<[u32; 4]>; 5],
}

impl EventCounts {
    pub fn zeros(n: &[usize; 5]) -> EventCounts {
        EventCounts {
            c: [
                vec![[0; 4]; n[0]],
                vec![[0; 4]; n[1]],
                vec![[0; 4]; n[2]],
                vec![[0; 4]; n[3]],
                vec![[0; 4]; n[4]],
            ],
        }
    }
    pub fn add(&mut self, o: &EventCounts) {
        for k in 0..5 {
            for (a, b) in self.c[k].iter_mut().zip(o.c[k].iter()) {
                for t in 0..4 {
                    a[t] += b[t];
                }
            }
        }
    }
    /// total of each count slot per kind: [kind][slot]
    pub fn totals(&self) -> [[u64; 4]; 5] {
        let mut t = [[0u64; 4]; 5];
        for k in 0..5 {
            for r in &self.c[k] {
                for s in 0..4 {
                    t[k][s] += r[s] as u64;
                }
            }
        }
        t
    }
}

fn strand_ok(req: Option<u8>, gene: u8) -> bool {
    match req {
        None => true,
        Some(s) => s == gene,
    }
}

const K_SE: u8 = 0;
const K_MXE: u8 = 1;

/// Does the junction at position `i` of the read satisfy the position conditions of `role`?
fn eval_junc(h: &Hit, c: &[i64; 8], i: usize, k: &SpKey, s0: i64, e1: i64) -> bool {
    let n = k.j.len();
    let next_is = |ps: i64, pe: i64| -> bool { i + 1 < n && k.j[i + 1].0 as i64 == ps && k.j[i + 1].1 as i64 == pe };
    match h.kind {
        K_SE => match h.role {
            // upstream -> target: read ends inside the target, or continues target -> downstream
            0 => {
                if i + 1 == n {
                    e1 <= c[slot::SE_TE]
                } else {
                    next_is(c[slot::SE_TE], c[slot::SE_DS])
                }
            }
            // target -> downstream: first junction, read starts inside the target
            1 => i == 0 && s0 >= c[slot::SE_TS],
            _ => true,
        },
        K_MXE => match h.role {
            0 => {
                if i + 1 == n {
                    e1 <= c[slot::MXE_TE]
                } else {
                    next_is(c[slot::MXE_TE], c[slot::MXE_DS])
                }
            }
            1 => i == 0 && s0 >= c[slot::MXE_TS],
            2 => {
                if i + 1 == n {
                    e1 <= c[slot::MXE_SE]
                } else {
                    next_is(c[slot::MXE_SE], c[slot::MXE_DS])
                }
            }
            3 => i == 0 && s0 >= c[slot::MXE_SS],
            _ => true,
        },
        _ => true,
    }
}

fn count_splice(
    ix: &EventIndex,
    refmap: &[Option<u32>],
    part: &[(SpKey, u32)],
    opts: &CountOpts,
    acc: &mut EventCounts,
) {
    let a = opts.anchor.max(1);
    let mut hits: Vec<(u8, u32, bool)> = Vec::new();
    for (k, cnt) in part {
        let req = match opts.policy.splice(k) {
            Some(r) => r,
            None => continue,
        };
        let cid = match refmap.get(k.ref_id as usize).copied().flatten() {
            Some(c) => c,
            None => continue,
        };
        hits.clear();
        let nj = k.j.len();
        let s0 = k.start0();
        let e1 = k.end0();
        for jj in 0..nj {
            let (js, je) = k.j[jj];
            if let Some(list) = ix.junc.get(&(cid, js as i64, je as i64)) {
                for h in list {
                    if !strand_ok(req, ix.strands[h.gene as usize]) {
                        continue;
                    }
                    let c = &ix.coords[h.kind as usize][h.ev as usize];
                    if eval_junc(h, c, jj, k, s0, e1) {
                        hits.push((h.kind, h.ev, h.skip));
                    }
                }
            }
        }
        // first block [s0, js_0): crossing a border that only the inclusion form lacks
        let js0 = k.j[0].0 as i64;
        for &rid in ix.bucket.query(cid, s0) {
            let r = &ix.regions[rid as usize];
            if !strand_ok(req, ix.strands[r.gene as usize]) {
                continue;
            }
            let ok = match r.rtype {
                R_RI => s0 <= r.hi - a && js0 >= r.hi + a,
                R_ALT_B => s0 >= r.lo && s0 <= r.hi - a && js0 >= r.hi + a,
                _ => false,
            };
            if ok {
                hits.push((r.kind, r.ev, false));
            }
        }
        // last block [je_last, e1)
        let bs = k.j[nj - 1].1 as i64;
        for &rid in ix.bucket.query(cid, bs) {
            let r = &ix.regions[rid as usize];
            if !strand_ok(req, ix.strands[r.gene as usize]) {
                continue;
            }
            let ok = match r.rtype {
                R_RI => bs <= r.lo - a && e1 >= r.lo + a,
                R_ALT_A => bs <= r.lo - a && e1 >= r.lo + a && e1 <= r.hi,
                _ => false,
            };
            if ok {
                hits.push((r.kind, r.ev, false));
            }
        }
        if hits.is_empty() {
            continue;
        }
        hits.sort_unstable();
        let mut last: Option<(u8, u32)> = None;
        for &(kind, ev, skip) in hits.iter() {
            if last == Some((kind, ev)) {
                continue; // inclusion (skip == false) sorts first and wins
            }
            last = Some((kind, ev));
            acc.c[kind as usize][ev as usize][if skip { 1 } else { 0 }] += *cnt;
        }
    }
}

fn count_exon(
    ix: &EventIndex,
    refmap: &[Option<u32>],
    part: &[(ExKey, u32)],
    opts: &CountOpts,
    acc: &mut EventCounts,
    body: &mut [u32],
) {
    let a = opts.anchor.max(1);
    let mut jc_done: Vec<(u8, u32)> = Vec::new();
    for (k, cnt) in part {
        let req = match opts.policy.exon(k) {
            Some(r) => r,
            None => continue,
        };
        let cid = match refmap.get(k.ref_id as usize).copied().flatten() {
            Some(c) => c,
            None => continue,
        };
        let s = k.start0 as i64;
        let e = s + k.alen as i64;
        // reads lying completely inside a body: once per distinct body (sorted by lo: stop at the first one starting after the read)
        if let Some(v) = ix.body_ix.get(&(cid, s.max(0) >> BUCKET_SHIFT)) {
            for &b in v {
                let bd = &ix.body[b as usize];
                if bd.lo > s {
                    break;
                }
                if e <= bd.hi && strand_ok(req, bd.strand) {
                    body[b as usize] += *cnt;
                }
            }
        }
        // one read counts at most once per event for the junction-level slot
        jc_done.clear();
        for &rid in ix.bucket.query(cid, s) {
            let r = &ix.regions[rid as usize];
            if !strand_ok(req, ix.strands[r.gene as usize]) {
                continue;
            }
            let ok = match r.rtype {
                R_RI => (s <= r.lo - a && e >= r.lo + a) || (s <= r.hi - a && e >= r.hi + a),
                R_ALT_A => s <= r.lo - a && e >= r.lo + a && e <= r.hi,
                R_ALT_B => s >= r.lo && s <= r.hi - a && e >= r.hi + a,
                _ => false,
            };
            if ok && !jc_done.contains(&(r.kind, r.ev)) {
                jc_done.push((r.kind, r.ev));
                acc.c[r.kind as usize][r.ev as usize][0] += *cnt;
            }
        }
    }
}


/// Count one sample against an event index (parallel over contiguous slices of the patterns
/// of every table the read policy uses).
pub fn count_sample(ix: &EventIndex, sjc: &Sjc, opts: &CountOpts) -> EventCounts {
    let refmap: Vec<Option<u32>> = sjc.refs.iter().map(|r| ix.bucket.chrom_id_of(&norm_chrom(&r.0))).collect();
    let nt = he_par::width().max(1);
    // contiguous block ranges of every table; a range decodes block by block into one reused buffer
    let sp_parts: Vec<(&Tab<SpKey>, usize, usize)> =
        opts.policy.splice_tables(sjc).into_iter().flat_map(|t| t.block_ranges(nt).into_iter().map(move |(a, b)| (t, a, b))).collect();
    let ex_parts: Vec<(&Tab<ExKey>, usize, usize)> =
        opts.policy.exon_tables(sjc).into_iter().flat_map(|t| t.block_ranges(nt).into_iter().map(move |(a, b)| (t, a, b))).collect();
    let zero = || EventCounts::zeros(&ix.n);
    let add = |mut a: EventCounts, b: EventCounts| {
        a.add(&b);
        a
    };
    let a = sp_parts
        .par()
        .map(|&(t, b0, b1)| {
            let mut acc = zero();
            let mut buf = Vec::new();
            for b in b0..b1 {
                t.decode_block(b, &mut buf);
                count_splice(ix, &refmap, &buf, opts, &mut acc);
            }
            acc
        })
        .reduce(zero, add);
    let nb = ix.body.len();
    let (b, body) = ex_parts
        .par()
        .map(|&(t, b0, b1)| {
            let mut acc = zero();
            let mut body = vec![0u32; nb];
            let mut buf = Vec::new();
            for b in b0..b1 {
                t.decode_block(b, &mut buf);
                count_exon(ix, &refmap, &buf, opts, &mut acc, &mut body);
            }
            (acc, body)
        })
        .reduce(
            || (zero(), vec![0u32; nb]),
            |(a1, mut b1), (a2, b2)| {
                for (x, y) in b1.iter_mut().zip(&b2) {
                    *x += *y;
                }
                (add(a1, a2), b1)
            },
        );
    let mut out = add(a, b);
    for (bi, &n) in body.iter().enumerate() {
        if n == 0 {
            continue;
        }
        for &(kind, ev, sl) in &ix.body_mem[ix.body_off[bi] as usize..ix.body_off[bi + 1] as usize] {
            out.c[kind as usize][ev as usize][sl as usize] += n;
        }
    }
    out
}

/// Build raw.input rows for one kind from per-sample counts.
pub fn raw_rows(kind: Kind, es: &EventSet, samples: &[&EventCounts], g1: &[usize], g2: &[usize], jcec: bool) -> Vec<RawRow> {
    let k = kind.idx();
    let pick = |c: &[u32; 4], skip: bool| -> i64 {
        match (jcec, skip) {
            (false, false) => c[0] as i64,
            (false, true) => c[1] as i64,
            (true, false) => c[0] as i64 + c[2] as i64,
            (true, true) => c[1] as i64 + c[3] as i64,
        }
    };
    es.ev[k]
        .iter()
        .enumerate()
        .map(|(pos, e)| {
            let col = |grp: &[usize], skip: bool| -> Vec<i64> { grp.iter().map(|&s| pick(&samples[s].c[k][pos], skip)).collect() };
            let (il, sl) = if jcec { (e.lens[2], e.lens[3]) } else { (e.lens[0], e.lens[1]) };
            RawRow {
                id: e.id,
                ijc1: Ints(col(g1, false)),
                sjc1: Ints(col(g1, true)),
                ijc2: Ints(col(g2, false)),
                sjc2: Ints(col(g2, true)),
                inc_len: il as i64,
                skp_len: sl as i64,
            }
        })
        .collect()
}

/// rMATS writes the events with reads of both forms and with reads in every group (a group without samples does not count).
fn written(r: &RawRow) -> bool {
    let n = |v: &Ints| v.0.iter().sum::<i64>();
    let (i1, s1, i2, s2) = (n(&r.ijc1), n(&r.sjc1), n(&r.ijc2), n(&r.sjc2));
    i1 + i2 > 0 && s1 + s2 > 0 && (r.ijc1.0.is_empty() || i1 + s1 > 0) && (r.ijc2.0.is_empty() || i2 + s2 > 0)
}

/// Write `JC.raw.input.<K>.txt` and `JCEC.raw.input.<K>.txt` for every kind.
pub fn write_raw_inputs(dest: &impl Dest, od: &Path, es: &EventSet, samples: &[&EventCounts], g1: &[usize], g2: &[usize]) -> Result<()> {
    for kind in Kind::ALL {
        for (jcec, prefix) in [(false, "JC"), (true, "JCEC")] {
            let mut rows = raw_rows(kind, es, samples, g1, g2, jcec);
            rows.retain(written);
            super::raw::write_raw(dest, &od.join(format!("{}.raw.input.{}.txt", prefix, kind.name())), &rows)?;
        }
    }
    Ok(())
}
