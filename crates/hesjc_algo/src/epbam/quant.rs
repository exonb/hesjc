//! Fragments per bin and per path of an event, with the effective lengths of the FPKM scale.
use super::events::{EpEvent, Kind};
use super::frag::Frags;
use super::graph::BinF;
use super::{EpCounts, EpGraph, EvParams};
use he_par::prelude::*;

/// [R-EP-Q1] fragments compatible with an exon bin.
pub fn bin_count(f: &Frags, st: u8, b: &BinF) -> u32 {
    let mut n = 0u32;
    for x in f.window(b.s, b.e, st) {
        let bl = f.blocks(x);
        if !bl.iter().any(|&(s, e)| s < b.e && e > b.s) {
            continue;
        }
        if f.introns(x).any(|(i0, i1)| i0 < b.e && i1 > b.s) {
            continue;
        }
        if (b.splice_l && bl.iter().any(|&(s, e)| s <= b.s - 1 && b.s - 1 < e)) || (b.splice_r && bl.iter().any(|&(s, e)| s <= b.e && b.e < e)) {
            continue;
        }
        n += x.n;
    }
    n
}

/// Path signals of the events: `n[ev][path][sample]` counts and `fp[..]` FPKM (path 0 = P1, 1 = P2, 2 = Ref).
#[derive(he_rec::Bin)]
pub struct EpPaths {
    pub n: Vec<[Vec<f64>; 3]>,
    pub fp: Vec<[Vec<f64>; 3]>,
    /// the event touches a dummy node: no counts (EventPointer NA)
    pub na: Vec<bool>,
}

fn eff_len(l: f64, f: f64, r: f64) -> f64 {
    let i = f - 2.0 * r;
    l + f - 1.0 - (i - l + 1.0).max(0.0)
}

/// [R-EP-Q2, Q3]
pub fn epcount__paths(g: &EpGraph, ev: &[EpEvent], c: &EpCounts, p: &EvParams) -> EpPaths {
    let ns = c.lib.len();
    let r = p.read_length as f64;
    let f = if p.frag_length > 0 { p.frag_length as f64 } else { 2.0 * r };
    let lj = eff_len((-2 * p.pred.anchor + 2) as f64, f, r);
    let rows: Vec<([Vec<f64>; 3], [Vec<f64>; 3], bool)> = ev
        .par()
        .map(|e| {
            let mut n: [Vec<f64>; 3] = [vec![0.0; ns], vec![0.0; ns], vec![0.0; ns]];
            let mut fp = n.clone();
            let mut na = false;
            for (k, path) in [&e.p1, &e.p2, &e.pref].into_iter().enumerate() {
                for x in path {
                    let (cnt, el): (&Vec<u32>, f64) = match x.kind {
                        Kind::Bin(b) => (&c.bins[e.sg][b as usize], eff_len(g.sgs[e.sg].bins[b as usize].e as f64 - g.sgs[e.sg].bins[b as usize].s as f64, f, r)),
                        Kind::Junc(j) => (&c.juncs[e.sg][j as usize], lj),
                        Kind::Dummy => {
                            na = true;
                            continue;
                        }
                        _ => continue,
                    };
                    for s in 0..ns {
                        n[k][s] += cnt[s] as f64;
                        fp[k][s] += cnt[s] as f64 / (el * 1e-3) / (c.lib[s] * 1e-6);
                    }
                }
            }
            (n, fp, na)
        })
        .collect();
    let mut out = EpPaths { n: Vec::new(), fp: Vec::new(), na: Vec::new() };
    for (n, fp, na) in rows {
        out.n.push(n);
        out.fp.push(fp);
        out.na.push(na);
    }
    out
}
