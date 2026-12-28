//! The places of the multi-mapped reads (`table::MULTI`). The read tables keep a multi-mapped read at the alignments they keep (its
//! primary, its spliced secondaries) with no link between them, so a reader that shares such a read among its places (the gene
//! counts' EM) takes these sets: every distinct set of places once, with the reads that have it. One block, deflated: the number
//! of sets, then per set its reads and places, per place the reference and of each mate the number of blocks, the first start and
//! of every block its length and the gap before the next; the orientation after the reference. Positions are steps (zigzag): a
//! place's first start from the place before it (in the set, else the last of the set before, on the same reference; 0 on
//! another), the second mate's first start from the first mate's.
use crate::col::put_varint;
use crate::types::{Cur, MPlace, MSet};
use anyhow::{bail, Result};
use hesjc_util::util::codec;

fn zig(x: i64) -> u64 {
    ((x << 1) ^ (x >> 63)) as u64
}
fn unzig(u: u64) -> i64 {
    (u >> 1) as i64 ^ -((u & 1) as i64)
}

pub fn encode(v: &[MSet]) -> Result<Vec<u8>> {
    let mut b = Vec::with_capacity(v.len() * 24);
    put_varint(&mut b, v.len() as u64);
    let mut last = (u32::MAX, 0i64);
    for s in v {
        put_varint(&mut b, s.n as u64);
        put_varint(&mut b, s.places.len() as u64);
        for p in &s.places {
            put_varint(&mut b, p.ref_id as u64);
            put_varint(&mut b, p.ori as u64);
            let mut first = if p.ref_id == last.0 { last.1 } else { 0 };
            for (k, m) in p.mates.iter().enumerate() {
                put_varint(&mut b, m.len() as u64);
                let mut at = 0u32;
                for (i, &(x, y)) in m.iter().enumerate() {
                    if i == 0 {
                        put_varint(&mut b, zig(x as i64 - first));
                        if k == 0 {
                            last = (p.ref_id, x as i64);
                        }
                        first = x as i64;
                    } else {
                        put_varint(&mut b, (x - at) as u64);
                    }
                    put_varint(&mut b, (y - x) as u64);
                    at = y;
                }
            }
        }
    }
    // one block, written once and read whole: the best level
    Ok(he_zip::zlib_with(&b, he_zip::Level::Best))
}

pub fn decode(z: &[u8]) -> Result<Vec<MSet>> {
    let raw = codec::inflate(z)?;
    let r = &mut Cur::new(&raw);
    let ns = r.varint()? as usize;
    if ns > raw.len() {
        bail!("sjc multi: bad number of sets");
    }
    let mut v = Vec::with_capacity(ns);
    let mut last = (u32::MAX, 0i64);
    for _ in 0..ns {
        let n = r.varint()? as u32;
        let np = r.varint()? as usize;
        if np > raw.len() {
            bail!("sjc multi: bad number of places");
        }
        let mut places = Vec::with_capacity(np);
        for _ in 0..np {
            let ref_id = r.varint()? as u32;
            let ori = r.varint()? as u8;
            let mut first = if ref_id == last.0 { last.1 } else { 0 };
            let mut mates: [Vec<(u32, u32)>; 2] = Default::default();
            for (k, m) in mates.iter_mut().enumerate() {
                let nb = r.varint()? as usize;
                if nb > raw.len() {
                    bail!("sjc multi: bad number of blocks");
                }
                let mut at = 0u32;
                for i in 0..nb {
                    let x = if i == 0 {
                        let x = (first + unzig(r.varint()?)) as u32;
                        if k == 0 {
                            last = (ref_id, x as i64);
                        }
                        first = x as i64;
                        x
                    } else {
                        at + r.varint()? as u32
                    };
                    let y = x + r.varint()? as u32;
                    m.push((x, y));
                    at = y;
                }
            }
            places.push(MPlace { ref_id, ori, mates });
        }
        v.push(MSet { n, places });
    }
    Ok(v)
}

/// The sets of the multi-mapped records of a scan: (read name hash, reference, place key (the left mate's start), mate 0 / 1,
/// orientation, blocks). The records of a read with one place key are one place (its mates), the places of a read one set.
pub fn sets_of(mut v: Vec<(u64, u32, u32, u8, u8, Vec<(u32, u32)>)>) -> Vec<MSet> {
    v.sort_unstable();
    let mut count: he_hash::AHashMap<Vec<MPlace>, u32> = Default::default();
    for read in v.chunk_by(|a, b| a.0 == b.0) {
        let mut places: Vec<MPlace> = read
            .chunk_by(|a, b| (a.1, a.2) == (b.1, b.2))
            .map(|p| {
                let mut mates: [Vec<(u32, u32)>; 2] = Default::default();
                for x in p {
                    let m = &mut mates[x.3 as usize & 1];
                    if m.is_empty() {
                        m.clone_from(&x.5);
                    }
                }
                if mates[0].is_empty() {
                    mates.swap(0, 1);
                }
                MPlace { ref_id: p[0].1, ori: p[0].4, mates }
            })
            .collect();
        places.sort_unstable();
        places.dedup();
        *count.entry(places).or_default() += 1;
    }
    let mut out: Vec<MSet> = count.into_iter().map(|(places, n)| MSet { n, places }).collect();
    out.sort_unstable_by(|a, b| a.places.cmp(&b.places));
    out
}
