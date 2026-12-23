//! Merge of the per-sample predictions, exon bins and gene splice graphs of SGSeq / EventPointer
//!: `mergeTxFeatures` (features seen in >= min_n_sample samples), `removeExonsIsolated`,
//! `processFeatures` (disjoin + merge exon bins at splice sites), the exon graph (nodes = bins and dummy nodes,
//! edges = junctions), clusters = genes, and the annotation filter.
use super::predict::SampleFeat;
use crate::indexer::jcdb::JcDb;
use he_hash::{AHashMap, AHashSet};

/// Exon bin feature (counted fragments: exonCompatible with the spliced-boundary flags).
#[derive(Clone, Debug, he_rec::Bin)]
pub struct BinF {
    pub s: i32,
    pub e: i32,
    pub splice_l: bool,
    pub splice_r: bool,
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct Node {
    pub s: i32,
    pub e: i32,
    /// index into the reference-strand bin table, None for a dummy node (a junction end without exon bin)
    pub bin: Option<u32>,
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct CEdge {
    pub from: usize,
    pub to: usize,
    /// junction (js, je); a sub-exon link between touching nodes has `jid == None` and (js, je) = (e, s)
    pub js: i32,
    pub je: i32,
    pub jid: Option<u32>,
}

/// One gene graph (connected component) of a reference and strand.
#[derive(Clone, Debug, he_rec::Bin)]
pub struct Comp {
    pub id: u32,
    /// nodes sorted by (s, e)
    pub nodes: Vec<Node>,
    pub edges: Vec<CEdge>,
}

/// All features of one reference and strand.
#[derive(Default, Clone, Debug, he_rec::Bin)]
pub struct StrandGraph {
    pub ref_id: u32,
    pub strand: u8,
    pub bins: Vec<BinF>,
    pub juncs: Vec<(i32, i32)>,
    pub comps: Vec<Comp>,
}

/// `mergeTxFeatures` + `removeExonsIsolated`.
pub fn merge(samples: &[SampleFeat], min_n: usize) -> SampleFeat {
    let mut cj: AHashMap<(i32, i32), usize> = AHashMap::new();
    let mut ci: AHashMap<(i32, i32), usize> = AHashMap::new();
    let mut ct: AHashMap<(u8, i32), Vec<(i32, i32)>> = AHashMap::new();
    for s in samples {
        for &k in &s.j {
            *cj.entry(k).or_insert(0) += 1;
        }
        for &k in &s.ie {
            *ci.entry(k).or_insert(0) += 1;
        }
        for &(kind, a, b) in &s.tl {
            ct.entry((kind, if kind == 0 { b } else { a })).or_default().push((a, b));
        }
    }
    let mut out = SampleFeat::default();
    out.j = cj.into_iter().filter(|x| x.1 >= min_n).map(|x| x.0).collect();
    out.ie = ci.into_iter().filter(|x| x.1 >= min_n).map(|x| x.0).collect();
    for ((kind, _), v) in ct {
        if v.len() >= min_n {
            let &(a, b) = v.iter().max_by_key(|x| (x.1 - x.0, -x.0)).unwrap();
            out.tl.push((kind, a, b));
        }
    }
    out.j.sort_unstable();
    out.ie.sort_unstable();
    out.tl.sort_unstable();
    if min_n > 1 {
        let ends: AHashSet<i32> = out.j.iter().map(|x| x.0).collect(); // intron starts
        let starts: AHashSet<i32> = out.j.iter().map(|x| x.1).collect(); // intron ends
        out.tl.retain(|&(kind, a, b)| if kind == 0 { ends.contains(&b) } else { starts.contains(&a) });
        out.ie.retain(|&(a, b)| starts.contains(&a) && ends.contains(&b));
    }
    process_terminal(&mut out);
    out
}

/// SGSeq `processTerminalExons` (R-EP-G1b): (1) a terminal exon sharing its splice site with an internal exon is dropped;
/// (2) the free end of a terminal exon is trimmed to the nearest boundary of an overlapping internal / opposite terminal
/// exon, unless that exon already covers the free end.
fn process_terminal(f: &mut SampleFeat) {
    let ie_end: AHashSet<i32> = f.ie.iter().map(|x| x.1).collect();
    let ie_start: AHashSet<i32> = f.ie.iter().map(|x| x.0).collect();
    f.tl.retain(|&(kind, a, b)| if kind == 0 { !ie_end.contains(&b) } else { !ie_start.contains(&a) });
    // other exons by start, with prefix maximum of ends
    let sorted = |kind: u8| {
        let mut v: Vec<(i32, i32)> = f.ie.clone();
        v.extend(f.tl.iter().filter(|x| x.0 == kind).map(|x| (x.1, x.2)));
        v.sort_unstable();
        let mut m = i32::MIN;
        let pm: Vec<i32> = v.iter().map(|x| { m = m.max(x.1); m }).collect();
        (v, pm)
    };
    let (x0, p0) = sorted(1); // partners of kind 0 (F): internal + L
    let (x1, p1) = sorted(0); // partners of kind 1 (L): internal + F
    for t in f.tl.iter_mut() {
        let (kind, a, b) = *t;
        if kind == 0 {
            // free end = a
            let i = x0.partition_point(|x| x.0 <= a);
            if i > 0 && p0[i - 1] > a {
                continue;
            }
            if i < x0.len() && x0[i].0 < b {
                t.1 = x0[i].0; // nearest start > a (x0 sorted by start)
            }
        } else {
            // free end = b (last base b - 1)
            let i = x1.partition_point(|x| x.0 <= b - 1);
            if i > 0 && p1[i - 1] > b - 1 {
                continue;
            }
            let mut best = None;
            for k in (0..i).rev() {
                if p1[k] <= a {
                    break;
                }
                let e = x1[k].1;
                if e > a && e <= b - 1 && best.map_or(true, |v| e > v) {
                    best = Some(e);
                }
            }
            if let Some(e) = best {
                t.2 = e;
            }
        }
    }
}

/// `processFeatures`: disjoin the exons, merge touching pieces unless a splice site is at the shared boundary.
fn make_bins(exons: &[(i32, i32)], sites: &AHashSet<i32>) -> Vec<(i32, i32)> {
    let mut ev: Vec<(i32, i32)> = Vec::with_capacity(exons.len() * 2);
    for &(a, b) in exons {
        ev.push((a, 1));
        ev.push((b, -1));
    }
    ev.sort_unstable();
    let mut pieces: Vec<(i32, i32)> = Vec::new();
    let (mut cur, mut pos) = (0i32, 0i32);
    let mut i = 0;
    while i < ev.len() {
        let p = ev[i].0;
        if cur > 0 && p > pos {
            pieces.push((pos, p));
        }
        while i < ev.len() && ev[i].0 == p {
            cur += ev[i].1;
            i += 1;
        }
        pos = p;
    }
    let mut out: Vec<(i32, i32)> = Vec::new();
    for (a, b) in pieces {
        match out.last_mut() {
            Some(l) if l.1 == a && !sites.contains(&(a - 1)) && !sites.contains(&a) => l.1 = b,
            _ => out.push((a, b)),
        }
    }
    out
}

fn find(p: &mut Vec<usize>, x: usize) -> usize {
    let mut r = x;
    while p[r] != r {
        r = p[r];
    }
    let mut y = x;
    while p[y] != r {
        let n = p[y];
        p[y] = r;
        y = n;
    }
    r
}

/// Gene graphs of one reference and strand from the merged features; `annotated(js, je)` / `exon_hit(s, e)` decide
/// which clusters are kept (a cluster needs an annotated junction or an annotated exon).
pub fn build(ref_id: u32, strand: u8, mf: &SampleFeat, annotated_junction: &dyn Fn(i32, i32) -> bool, _annotated_exon: &dyn Fn(i32, i32) -> bool) -> StrandGraph {
    let mut sg = StrandGraph { ref_id, strand, ..Default::default() };
    if mf.j.is_empty() {
        return sg;
    }
    let mut sites: AHashSet<i32> = AHashSet::new();
    let lsites: AHashSet<i32> = mf.j.iter().map(|x| x.0 - 1).collect();
    let rsites: AHashSet<i32> = mf.j.iter().map(|x| x.1).collect();
    sites.extend(lsites.iter());
    sites.extend(rsites.iter());
    let mut exons: Vec<(i32, i32)> = mf.ie.clone();
    exons.extend(mf.tl.iter().map(|&(_, a, b)| (a, b)));
    let bins = make_bins(&exons, &sites);
    let end_set: AHashSet<i32> = bins.iter().map(|x| x.1).collect();
    let start_set: AHashSet<i32> = bins.iter().map(|x| x.0).collect();
    sg.bins = bins
        .iter()
        .map(|&(s, e)| BinF { s, e, splice_l: rsites.contains(&s) && !end_set.contains(&s), splice_r: lsites.contains(&(e - 1)) && !start_set.contains(&e) })
        .collect();
    sg.juncs = mf.j.clone();

    // nodes: bins plus dummy nodes (one base) for junction ends without bin
    let mut nodes: Vec<Node> = sg.bins.iter().enumerate().map(|(i, b)| Node { s: b.s, e: b.e, bin: Some(i as u32) }).collect();
    let mut dummy: AHashSet<i32> = AHashSet::new();
    for &(js, je) in &mf.j {
        if !end_set.contains(&js) {
            dummy.insert(js - 1);
        }
        if !start_set.contains(&je) {
            dummy.insert(je);
        }
    }
    let mut dv: Vec<i32> = dummy.into_iter().collect();
    dv.sort_unstable();
    for p in dv {
        nodes.push(Node { s: p, e: p + 1, bin: None });
    }
    nodes.sort_by_key(|n| (n.s, n.e));
    let by_end: AHashMap<i32, Vec<usize>> = nodes.iter().enumerate().fold(AHashMap::new(), |mut m, (i, n)| { m.entry(n.e).or_default().push(i); m });
    let by_start: AHashMap<i32, Vec<usize>> = nodes.iter().enumerate().fold(AHashMap::new(), |mut m, (i, n)| { m.entry(n.s).or_default().push(i); m });
    let mut edges: Vec<CEdge> = Vec::new();
    for (jid, &(js, je)) in mf.j.iter().enumerate() {
        if let (Some(fs), Some(ts)) = (by_end.get(&js), by_start.get(&je)) {
            for &f in fs {
                for &t in ts {
                    edges.push(CEdge { from: f, to: t, js, je, jid: Some(jid as u32) });
                }
            }
        }
    }
    for i in 0..nodes.len().saturating_sub(1) {
        if nodes[i + 1].s == nodes[i].e {
            edges.push(CEdge { from: i, to: i + 1, js: nodes[i].e, je: nodes[i + 1].s, jid: None });
        }
    }
    // clusters
    let mut par: Vec<usize> = (0..nodes.len()).collect();
    for e in &edges {
        let (a, b) = (find(&mut par, e.from), find(&mut par, e.to));
        if a != b {
            par[a] = b;
        }
    }
    let mut groups: AHashMap<usize, Vec<usize>> = AHashMap::new();
    for i in 0..nodes.len() {
        let r = find(&mut par, i);
        groups.entry(r).or_default().push(i);
    }
    let mut gl: Vec<Vec<usize>> = groups.into_values().collect();
    gl.sort_by_key(|v| v[0]);
    for (gi, members) in gl.into_iter().enumerate() {
        let mset: AHashSet<usize> = members.iter().cloned().collect();
        let ce: Vec<&CEdge> = edges.iter().filter(|e| mset.contains(&e.from)).collect();
        if ce.is_empty() {
            continue;
        }
        let keep = ce.iter().any(|e| e.jid.is_some() && annotated_junction(e.js, e.je));
        if !keep {
            continue;
        }
        // renumber nodes inside the component
        let idx: AHashMap<usize, usize> = members.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let cn: Vec<Node> = members.iter().map(|&i| nodes[i].clone()).collect();
        let cedges: Vec<CEdge> = ce.iter().map(|e| CEdge { from: idx[&e.from], to: idx[&e.to], js: e.js, je: e.je, jid: e.jid }).collect();
        sg.comps.push(Comp { id: gi as u32 + 1, nodes: cn, edges: cedges });
    }
    sg
}

/// Annotation helpers over the jcdb: junction / exon of the strand (1 '+', 2 '-').
pub fn annotation<'a>(db: &'a JcDb, cid: u32, strand: u8) -> (impl Fn(i32, i32) -> bool + 'a, impl Fn(i32, i32) -> bool + 'a) {
    let aj = move |js: i32, je: i32| db.ix.junc.get(&(cid, js as i64, je as i64)).map_or(false, |m| m & strand != 0);
    let ae = move |s: i32, e: i32| {
        db.genes_overlapping(cid, s as i64, e as i64).into_iter().any(|g| {
            let g = &db.genes[g as usize];
            let m = match g.strand { b'+' => 1, b'-' => 2, _ => 3 };
            m & strand != 0 && g.exons.iter().any(|&(a, b)| a < e as i64 && b > s as i64)
        })
    };
    (aj, ae)
}
