//! Events of a gene graph (EventPointer EventDetection): flux classes of the extended graph,
//! (P1, P2, Ref) triplets with f(P1) + f(P2) = f(Ref), trimmed reference path, canonical classes.
use super::graph::{Comp, StrandGraph};
use super::{EpGraph, EvParams};
use he_hash::AHashMap;
use he_par::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    Src,
    Sink,
    Bin(u32),
    Dummy,
    Junc(u32),
    Link,
}

impl he_rec::Bin for Kind {
    fn put_bin(&self, out: &mut Vec<u8>) {
        let (t, x) = match *self {
            Kind::Src => (0u32, 0u32),
            Kind::Sink => (1, 0),
            Kind::Bin(x) => (2, x),
            Kind::Dummy => (3, 0),
            Kind::Junc(x) => (4, x),
            Kind::Link => (5, 0),
        };
        he_rec::Bin::put_bin(&(t, x), out)
    }
}
impl he_rec::FromBin for Kind {
    fn get_bin(b: &mut he_rec::BinIn<'_>) -> he_rec::Result<Self> {
        Ok(match <(u32, u32) as he_rec::FromBin>::get_bin(b)? {
            (0, _) => Kind::Src,
            (1, _) => Kind::Sink,
            (2, x) => Kind::Bin(x),
            (3, _) => Kind::Dummy,
            (4, x) => Kind::Junc(x),
            (5, _) => Kind::Link,
            _ => return Err(he_rec::Error::msg("Kind: bad variant")),
        })
    }
}

/// Edge of the extended graph. `s`, `e` are 1-based closed coordinates (0 for source / sink edges); a junction
/// covers [js, je + 1] like an SGSeq junction, so `e - s == 1` marks a sub-exon link.
#[derive(Clone, Debug, he_rec::Bin)]
pub struct XEdge {
    pub from: u32,
    pub to: u32,
    pub typ: u8,
    pub s: i32,
    pub e: i32,
    pub kind: Kind,
}

pub struct XGraph {
    pub nn: usize,
    pub edges: Vec<XEdge>,
    /// EventPointer node number (bins in genomic order, then dummy nodes)
    pub names: Vec<u32>,
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct EpEvent {
    pub sg: usize,
    pub comp: usize,
    pub num: usize,
    pub etype: EpType,
    pub p1: Vec<XEdge>,
    pub p2: Vec<XEdge>,
    pub pref: Vec<XEdge>,
}

const S: u32 = 0;
const E: u32 = 1;
fn na(i: usize) -> u32 {
    2 + 2 * i as u32
}
fn nb(i: usize) -> u32 {
    3 + 2 * i as u32
}

/// [R-EP-E1] extended graph of a component.
pub fn xgraph(c: &Comp) -> XGraph {
    let n = c.nodes.len();
    let mut has_in = vec![false; n];
    let mut has_out = vec![false; n];
    for e in &c.edges {
        has_out[e.from] = true;
        has_in[e.to] = true;
    }
    let mut edges: Vec<XEdge> = Vec::with_capacity(c.edges.len() + 3 * n);
    for i in 0..n {
        if !has_in[i] {
            edges.push(XEdge { from: S, to: na(i), typ: b'J', s: 0, e: 0, kind: Kind::Src });
        }
    }
    for e in c.edges.iter().filter(|e| e.jid.is_some()) {
        edges.push(XEdge { from: nb(e.from), to: na(e.to), typ: b'J', s: e.js, e: e.je + 1, kind: Kind::Junc(e.jid.unwrap()) });
    }
    for e in c.edges.iter().filter(|e| e.jid.is_none()) {
        edges.push(XEdge { from: nb(e.from), to: na(e.to), typ: b'J', s: c.nodes[e.from].e, e: c.nodes[e.to].s + 1, kind: Kind::Link });
    }
    for (i, nd) in c.nodes.iter().enumerate() {
        let kind = match nd.bin {
            Some(b) => Kind::Bin(b),
            None => Kind::Dummy,
        };
        edges.push(XEdge { from: na(i), to: nb(i), typ: b'E', s: nd.s + 1, e: nd.e, kind });
    }
    for i in 0..n {
        if !has_out[i] {
            edges.push(XEdge { from: nb(i), to: E, typ: b'J', s: 0, e: 0, kind: Kind::Sink });
        }
    }
    let mut names = vec![0u32; n];
    let (mut kb, mut kd) = (0u32, 0u32);
    let nbins = c.nodes.iter().filter(|x| x.bin.is_some()).count() as u32;
    for (i, nd) in c.nodes.iter().enumerate() {
        if nd.bin.is_some() {
            kb += 1;
            names[i] = kb;
        } else {
            kd += 1;
            names[i] = nbins + kd;
        }
    }
    XGraph { nn: 2 * n + 2, edges, names }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// [R-EP-E2] K random unit flows (random split fractions at every node); returns flows[edge][k].
fn flows(x: &XGraph, k: usize, seed: u64) -> Vec<Vec<f64>> {
    let mut out_e: Vec<Vec<usize>> = vec![Vec::new(); x.nn];
    for (i, e) in x.edges.iter().enumerate() {
        out_e[e.from as usize].push(i);
    }
    let mut f = vec![vec![0.0f64; k]; x.edges.len()];
    let mut rng = Rng(seed);
    let mut inflow = vec![vec![0.0f64; k]; x.nn];
    inflow[S as usize] = vec![1.0; k];
    let mut order: Vec<usize> = vec![S as usize];
    order.extend(2..x.nn);
    for v in order {
        let oe = &out_e[v];
        if oe.is_empty() {
            continue;
        }
        for t in 0..k {
            let w: Vec<f64> = oe.iter().map(|_| 0.1 + rng.next()).collect();
            let sw: f64 = w.iter().sum();
            for (j, &ei) in oe.iter().enumerate() {
                let fl = inflow[v][t] * w[j] / sw;
                f[ei][t] = fl;
                inflow[x.edges[ei].to as usize][t] += fl;
            }
        }
    }
    f
}

fn close(a: &[f64], b: &[f64]) -> bool {
    a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-8)
}

/// Lookup of vectors by the first coordinate bucket (1e-6) verified on all coordinates.
struct VecIndex {
    m: AHashMap<i64, Vec<usize>>,
}
impl VecIndex {
    fn new() -> Self {
        VecIndex { m: AHashMap::new() }
    }
    fn bucket(v: &[f64]) -> i64 {
        (v[0] * 1e6).floor() as i64
    }
    fn find(&self, v: &[f64], store: &[Vec<f64>]) -> Option<usize> {
        let b = Self::bucket(v);
        for d in -1..=1 {
            if let Some(l) = self.m.get(&(b + d)) {
                for &i in l {
                    if close(&store[i], v) {
                        return Some(i);
                    }
                }
            }
        }
        None
    }
    fn add(&mut self, v: &[f64], i: usize) {
        self.m.entry(Self::bucket(v)).or_default().push(i);
    }
}

/// Events of one component.
pub fn comp_events(sg_i: usize, comp_i: usize, sg: &StrandGraph, p: &EvParams) -> Vec<EpEvent> {
    let c = &sg.comps[comp_i];
    let x = xgraph(c);
    if x.edges.len() > p.max_comp_edges {
        return Vec::new();
    }
    let f = flows(&x, p.flows, p.seed ^ ((sg_i as u64) << 32) ^ comp_i as u64);
    // flux classes, numbered by first edge
    let mut class_of = vec![0usize; x.edges.len()];
    let mut reps: Vec<Vec<f64>> = Vec::new();
    let mut idx = VecIndex::new();
    for (i, v) in f.iter().enumerate() {
        match idx.find(v, &reps) {
            Some(k) => class_of[i] = k,
            None => {
                idx.add(v, reps.len());
                class_of[i] = reps.len();
                reps.push(v.clone());
            }
        }
    }
    let g = reps.len();
    if g < 3 {
        return Vec::new();
    }
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); g];
    for (i, &k) in class_of.iter().enumerate() {
        members[k].push(i);
    }
    let minus = sg.strand == 2;
    let mut out = Vec::new();
    for i in 0..g {
        for j in i + 1..g {
            let sum: Vec<f64> = reps[i].iter().zip(&reps[j]).map(|(a, b)| a + b).collect();
            if let Some(k) = idx.find(&sum, &reps) {
                if k == i || k == j {
                    continue;
                }
                let get = |m: &Vec<usize>| m.iter().map(|&e| x.edges[e].clone()).collect::<Vec<XEdge>>();
                let (mut p1, mut p2, pr) = (get(&members[i]), get(&members[j]), trim_ref(get(&members[k]), &members[i], &members[j], &x));
                let len = |v: &Vec<XEdge>| -> i64 { v.iter().filter(|e| e.typ == b'E').map(|e| (e.e - e.s) as i64).sum() };
                if !(len(&p1) > len(&p2)) {
                    std::mem::swap(&mut p1, &mut p2);
                }
                let etype = classify(&x, &p1, &p2, minus);
                out.push(EpEvent { sg: sg_i, comp: comp_i, num: out.len() + 1, etype, p1, p2, pref: pr });
            }
        }
    }
    out
}

/// [R-EP-E3] reference path kept near the event (cumulative length < 250 from either side, at least one edge).
fn trim_ref(rf: Vec<XEdge>, m1: &[usize], m2: &[usize], x: &XGraph) -> Vec<XEdge> {
    let all: Vec<&XEdge> = m1.iter().chain(m2.iter()).map(|&i| &x.edges[i]).collect();
    let min_start = all.iter().map(|e| e.s).min().unwrap_or(0);
    let max_end = all.iter().map(|e| e.e).max().unwrap_or(0);
    let take = |order: Vec<usize>| -> Vec<usize> {
        let mut cum = 0i64;
        let flags: Vec<bool> = order
            .iter()
            .map(|&i| {
                cum += (rf[i].e - rf[i].s) as i64;
                cum < 250
            })
            .collect();
        if flags.iter().all(|&b| b) {
            order
        } else if !flags.iter().any(|&b| b) {
            vec![order[0]]
        } else {
            let last = flags.iter().rposition(|&b| b).unwrap();
            order[..(last + 2).min(order.len())].to_vec()
        }
    };
    let mut o1: Vec<usize> = (0..rf.len()).collect();
    o1.sort_by_key(|&i| (rf[i].e - min_start).abs());
    let mut o2: Vec<usize> = (0..rf.len()).collect();
    o2.sort_by_key(|&i| (rf[i].s - max_end).abs());
    let mut keep = take(o1);
    for i in take(o2) {
        if !keep.contains(&i) {
            keep.push(i);
        }
    }
    keep.into_iter().map(|i| rf[i].clone()).collect()
}

/// EventPointer's event classes (`ClassifyEvents`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, he_rec::Bin)]
pub enum EpType {
    AltFirst,
    AltLast,
    Cassette,
    Alt3,
    Alt5,
    Retained,
    Mxe,
    Complex,
}

impl EpType {
    /// the class as EventPointer writes it
    pub fn name(self) -> &'static str {
        match self {
            EpType::AltFirst => "Alternative First Exon",
            EpType::AltLast => "Alternative Last Exon",
            EpType::Cassette => "Cassette Exon",
            EpType::Alt3 => "Alternative 3' Splice Site",
            EpType::Alt5 => "Alternative 5' Splice Site",
            EpType::Retained => "Retained Intron",
            EpType::Mxe => "Mutually Exclusive Exons",
            EpType::Complex => "Complex Event",
        }
    }
}

/// [R-EP-E4] canonical classes of EventPointer ClassifyEvents; non-canonical shapes are `Complex Event`.
fn classify(x: &XGraph, p1: &[XEdge], p2: &[XEdge], minus: bool) -> EpType {
    let info: Vec<&XEdge> = p1.iter().chain(p2.iter()).collect();
    let t = if info.iter().any(|e| e.from == S) {
        EpType::AltFirst
    } else if info.iter().any(|e| e.to == E) {
        EpType::AltLast
    } else {
        let mut fs: Vec<u32> = info.iter().map(|e| e.from).collect();
        let mut ts: Vec<u32> = info.iter().map(|e| e.to).collect();
        fs.sort_unstable();
        fs.dedup();
        ts.sort_unstable();
        ts.dedup();
        let name = |id: u32| x.names[((id - 2) / 2) as usize];
        let dists = |p: &[XEdge]| -> Vec<i32> {
            let mut v: Vec<&XEdge> = p.iter().filter(|e| e.typ == b'J').collect();
            v.sort_by_key(|e| e.s);
            v.iter().map(|e| e.e - e.s).collect()
        };
        let ids = |p: &[XEdge]| -> Vec<u32> {
            let mut v: Vec<u32> = p.iter().flat_map(|e| [name(e.from), name(e.to)]).collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        let maxdiff = |v: &[u32]| v.windows(2).map(|w| w[1] - w[0]).max();
        let mut t = None;
        if fs.len() == 3 && ts.len() == 3 {
            let aa = dists(p1);
            if aa.len() == 2 && maxdiff(&ids(p1)) == Some(1) {
                t = Some(match (aa[0] > 1, aa[1] > 1) {
                    (true, true) => EpType::Cassette,
                    (true, false) => EpType::Alt3,
                    (false, true) => EpType::Alt5,
                    (false, false) => EpType::Retained,
                });
            }
        }
        if t.is_none() && fs.len() == 5 && ts.len() == 5 && !x.edges.iter().any(|e| e.from == fs[2] && e.to == ts[2]) {
            let (a1, a2) = (dists(p1), dists(p2));
            let mut u = ids(p1);
            u.extend(ids(p2));
            u.sort_unstable();
            u.dedup();
            if a1.len() == 2 && a2.len() == 2 && maxdiff(&u) == Some(1) && !a1.iter().chain(a2.iter()).any(|&d| d == 1) {
                t = Some(EpType::Mxe);
            }
        }
        t.unwrap_or(EpType::Complex)
    };
    match (minus, t) {
        (true, EpType::Alt5) => EpType::Alt3,
        (true, EpType::Alt3) => EpType::Alt5,
        (true, EpType::AltFirst) => EpType::AltLast,
        (true, EpType::AltLast) => EpType::AltFirst,
        _ => t,
    }
}

/// [R-EP-E*] Events of all gene graphs (one task per component, deterministic order).
pub fn epgraph__events(g: &EpGraph, p: &EvParams) -> Vec<EpEvent> {
    let tasks: Vec<(usize, usize)> = g.sgs.iter().enumerate().flat_map(|(i, sg)| (0..sg.comps.len()).map(move |c| (i, c))).collect();
    tasks.par().map(|&(i, c)| comp_events(i, c, &g.sgs[i], p)).collect::<Vec<_>>().into_iter().flatten().collect()
}
