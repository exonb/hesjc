//! Read keys, cross-sample result cache (fingerprint, file, MateResult encoding), variant tables.

use crate::map::*;
use crate::search::*;
use crate::Index;
use anyhow::{Context, Result, ensure};
use std::collections::HashMap;
use std::path::Path;

/// Variant table (contig, 1-based pos, ref, alt, ...; a header line starting with "contig" is
/// skipped): position -> accepted read bases.
pub(crate) fn load_var(ix: &Index, p: &Path) -> Result<he_hash::AHashMap<u32, u8>> {
    let mut m: he_hash::AHashMap<u32, u8> = Default::default();
    for (i, line) in std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?.lines().enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 4 || f[0] == "contig" || line.starts_with('#') {
            continue;
        }
        let pos: u64 = f[1].parse().with_context(|| format!("{} line {}: position", p.display(), i + 1))?;
        let Some(g) = ix.global(f[0], pos - 1) else { continue };
        if let Some(b) = f[3].bytes().next().and_then(crate::enc) {
            *m.entry(g as u32).or_default() |= 1 << b;
        }
    }
    Ok(m)
}

/// Compact exact key of a read sequence, appended to `k`: 2 bits per base when it is pure ACGT, raw bytes otherwise.
pub(crate) fn seq_key(s: &[u8], k: &mut Vec<u8>) {
    if s.iter().all(|&b| crate::enc(b).is_some()) {
        k.push(0u8);
        k.push(s.len() as u8);
        for c in s.chunks(4) {
            k.push(c.iter().enumerate().fold(0u8, |a, (i, &b)| a | (crate::enc(b).unwrap() << (2 * i))));
        }
        if s.len() > 255 {
            k.extend_from_slice(&(s.len() as u32).to_le_bytes());
        }
    } else {
        k.push(1u8);
        k.extend_from_slice(s);
    }
}

/// Cross-sample cache: sequence key -> encoded MateResult, borrowed from the leaked file buffer.
pub(crate) type Cache = HashMap<&'static [u8], &'static [u8], he_hash::Build>;
pub(crate) const CACHE_MAGIC: &[u8; 4] = b"MEFC";
/// bump whenever map_read can give a different result for the same inputs
pub(crate) const CACHE_VERSION: u32 = 26;

pub(crate) fn fnv(h: u64, b: &[u8]) -> u64 {
    b.iter().fold(h, |h, &x| (h ^ x as u64).wrapping_mul(0x100000001b3))
}

/// Everything map_read depends on besides the read: genome, annotation, parameters, code version.
pub(crate) fn fingerprint(ix: &Index, o: &RunOpts) -> Result<u64> {
    use he_par::prelude::*;
    const SEED: u64 = 0xcbf29ce484222325;
    let parts: Vec<u64> = ix.genome_bytes().par_chunks(1 << 24).map(|c| fnv(SEED, c)).collect();
    let mut h = fnv(SEED, &CACHE_VERSION.to_le_bytes());
    for p in parts {
        h = fnv(h, &p.to_le_bytes());
    }
    for c in &ix.meta.contigs {
        h = fnv(h, c.name.as_bytes());
        h = fnv(h, &c.len.to_le_bytes());
    }
    if let Some(v) = o.var {
        h = fnv(h, &std::fs::read(v)?);
    }
    for f in [o.annot.join("genes.tsv"), o.annot.join("introns.tsv")] {
        h = fnv(h, &std::fs::read(&f).with_context(|| format!("reading {}", f.display()))?);
    }
    for &(s, e) in ix.nruns() {
        h = fnv(h, &s.to_le_bytes());
        h = fnv(h, &e.to_le_bytes());
    }
    if let Ok(t) = std::fs::read(o.annot.join("transcripts.tsv")) {
        h = fnv(h, &t);
    }
    let c = &o.cfg;
    for v in [c.max_me as u64, c.max_expl as u64, c.max_hits as u64, c.max_work as u64, c.decoy as u64, c.tol as u64, c.indel as u64, c.loose as u64, LOOSE_MM as u64, MAX_INS as u64, E as u64, MIN_INTRON as u64, STRIDE as u64, W as u64] {
        h = fnv(h, &v.to_le_bytes());
    }
    Ok(h)
}

/// (fingerprint, entries) of a cache file; a record cut short by an interrupted run is dropped.
pub(crate) fn load_cache(p: &Path) -> Result<(u64, Cache)> {
    let buf: &'static [u8] = Box::leak(std::fs::read(p).with_context(|| format!("reading {}", p.display()))?.into_boxed_slice());
    ensure!(buf.len() >= 16 && &buf[..4] == CACHE_MAGIC, "{} is not an alignment cache", p.display());
    let ver = u32::from_le_bytes(buf[4..8].try_into().unwrap());
    ensure!(ver == CACHE_VERSION, "{}: cache version {ver}, this build uses {CACHE_VERSION}", p.display());
    let fp = u64::from_le_bytes(buf[8..16].try_into().unwrap());
    let mut m: Cache = HashMap::with_capacity_and_hasher(buf.len() / 64, Default::default());
    let mut i = 16;
    while i < buf.len() {
        let kl = buf[i] as usize;
        if i + 3 + kl > buf.len() {
            break;
        }
        let key = &buf[i + 1..i + 1 + kl];
        let vl = u16::from_le_bytes(buf[i + 1 + kl..i + 3 + kl].try_into().unwrap()) as usize;
        let v0 = i + 3 + kl;
        if v0 + vl > buf.len() {
            break;
        }
        m.insert(key, &buf[v0..v0 + vl]);
        i = v0 + vl;
    }
    if i < buf.len() {
        eprintln!("[align] cache: incomplete last record ignored");
    }
    Ok((fp, m))
}

pub(crate) fn enc_result(m: &MateResult) -> Vec<u8> {
    let mut v = Vec::with_capacity(5 + m.expl.len() * 27);
    v.push(m.overflow as u8 | (m.repeat_skipped as u8) << 1 | (m.has_n as u8) << 2 | (m.short as u8) << 3 | (m.tier as u8) << 4 | (m.loose as u8) << 5 | (m.wide as u8) << 6);
    v.extend_from_slice(&m.n.to_le_bytes());
    v.extend_from_slice(&(m.expl.len() as u16).to_le_bytes());
    for e in &m.expl {
        v.push(e.rc as u8);
        v.extend_from_slice(&e.gene.unwrap_or(u32::MAX).to_le_bytes());
        v.extend_from_slice(&e.mm.unwrap_or(u16::MAX).to_le_bytes());
        v.push(e.xmm);
        v.push(e.blocks.len() as u8);
        for b in &e.blocks {
            v.extend_from_slice(&b.q.to_le_bytes());
            v.extend_from_slice(&b.len.to_le_bytes());
            v.extend_from_slice(&b.g.to_le_bytes());
            v.extend_from_slice(&b.alts.to_le_bytes());
        }
    }
    v
}

pub(crate) fn dec_result(v: &[u8]) -> MateResult {
    let u16at = |i: usize| u16::from_le_bytes(v[i..i + 2].try_into().unwrap());
    let u32at = |i: usize| u32::from_le_bytes(v[i..i + 4].try_into().unwrap());
    let f = v[0];
    let n = u16at(1);
    let ne = u16at(3) as usize;
    let mut i = 5;
    let mut expl = Vec::with_capacity(ne);
    for _ in 0..ne {
        let rc = v[i] == 1;
        let g = u32at(i + 1);
        let mm = u16at(i + 5);
        let xmm = v[i + 7];
        let nb = v[i + 8] as usize;
        i += 9;
        let mut blocks = Vec::with_capacity(nb);
        for _ in 0..nb {
            blocks.push(Block { q: u16at(i), len: u16at(i + 2), g: u32at(i + 4), alts: u32at(i + 8) });
            i += 12;
        }
        expl.push(Expl { rc, blocks, gene: (g != u32::MAX).then_some(g), mm: (mm != u16::MAX).then_some(mm), xmm });
    }
    MateResult { expl, overflow: f & 1 != 0, repeat_skipped: f & 2 != 0, has_n: f & 4 != 0, short: f & 8 != 0, tier: f & 16 != 0, loose: f & 32 != 0, wide: f & 64 != 0, n }
}
