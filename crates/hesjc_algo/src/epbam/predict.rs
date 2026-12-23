//! Per-sample feature prediction after SGSeq, one reference and strand. Coordinates: 0-based half-open; an SGSeq junction range [js - 1, je + 1) covers the
//! last base of the upstream exon, the intron and the first base of the downstream exon.
use super::frag::{introns, Cov, Frags};
use he_hash::AHashMap;

#[derive(Clone, Debug)]
pub struct PredParams {
    /// minimum fragments of a junction (both flanks >= `anchor` bases)
    pub min_junction_count: u32,
    pub anchor: i32,
    /// minimum relative coverage of internal exons (SGSeq beta)
    pub beta: f64,
    /// minimum relative coverage of terminal exons (SGSeq gamma)
    pub gamma: f64,
    /// loci with more overlapping junctions are skipped
    pub max_complexity: u32,
}

impl Default for PredParams {
    fn default() -> Self {
        PredParams { min_junction_count: 2, anchor: 6, beta: 0.2, gamma: 0.2, max_complexity: 30 }
    }
}

/// Features predicted in one sample on one strand.
#[derive(Default, Clone, Debug)]
pub struct SampleFeat {
    pub j: Vec<(i32, i32)>,
    /// internal exons [a, b)
    pub ie: Vec<(i32, i32)>,
    /// terminal exons: (kind, a, b); kind 0 = exon_L (spliced boundary at b), 1 = exon_R (spliced boundary at a)
    pub tl: Vec<(u8, i32, i32)>,
}

/// Anchored fragment count of every junction (js, je) (all junctions, no count filter).
pub fn junction_counts(f: &Frags, st: u8, anchor: i32) -> AHashMap<(i32, i32), u32> {
    let mut m: AHashMap<(i32, i32), u32> = AHashMap::new();
    for x in f.fr.iter().filter(|x| x.nb > 1 && !x.noj && (x.xs == 0 || x.xs == st)) {
        let bl = f.blocks(x);
        for (k, ij) in introns(bl).enumerate() {
            if bl[k].1 - bl[k].0 >= anchor && bl[k + 1].1 - bl[k + 1].0 >= anchor {
                *m.entry(ij).or_insert(0) += x.n;
            }
        }
    }
    m
}

fn covers(bl: &[(i32, i32)], p: i32) -> bool {
    bl.iter().any(|&(s, e)| s <= p && p < e)
}

/// Coverage over [a, b) of the fragments compatible with an exon [a, b): no intron overlaps the exon; with a spliced
/// boundary on a side, no exonic base on the flanking position (SGSeq exonCompatible / exonCoverage).
pub fn compat_cov(f: &Frags, st: u8, a: i32, b: i32, splice_l: bool, splice_r: bool) -> Vec<u32> {
    let mut d = vec![0i64; (b - a) as usize + 1];
    for x in f.window(a, b, st) {
        let bl = f.blocks(x);
        if f.introns(x).any(|(i0, i1)| i0 < b && i1 > a) {
            continue;
        }
        if (splice_l && covers(bl, a - 1)) || (splice_r && covers(bl, b)) {
            continue;
        }
        for &(s, e) in bl {
            let (s, e) = (s.max(a), e.min(b));
            if s < e {
                d[(s - a) as usize] += x.n as i64;
                d[(e - a) as usize] -= x.n as i64;
            }
        }
    }
    let mut c = 0i64;
    d[..(b - a) as usize].iter().map(|v| { c += v; c.max(0) as u32 }).collect()
}

fn merge_ranges(mut v: Vec<(i32, i32)>) -> Vec<(i32, i32)> {
    v.sort_unstable();
    let mut out: Vec<(i32, i32)> = Vec::new();
    for (a, b) in v {
        match out.last_mut() {
            Some(l) if a <= l.1 => l.1 = l.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

fn overlaps_any(sorted_disjoint: &[(i32, i32)], a: i32, b: i32) -> bool {
    let i = sorted_disjoint.partition_point(|r| r.1 <= a);
    sorted_disjoint.get(i).map_or(false, |r| r.0 < b)
}

pub fn predict(f: &Frags, st: u8, p: &PredParams) -> SampleFeat {
    let mut out = SampleFeat::default();
    if f.is_empty() {
        return out;
    }
    let jn = junction_counts(f, st, p.anchor);
    let mut junctions: Vec<((i32, i32), u32)> = jn.iter().filter(|(_, &n)| n >= p.min_junction_count).map(|(&k, &n)| (k, n)).collect();
    if junctions.is_empty() {
        return out;
    }
    junctions.sort_unstable();
    let cov = Cov::of(f, st);
    let lower = (p.min_junction_count as f64 * p.beta).max(1.0);
    let mut islands = cov.islands(lower.ceil() as u32);

    // skip loci where more than max_complexity junction ranges overlap [predictSpliced]
    {
        let mut ev: Vec<(i32, i32)> = Vec::with_capacity(junctions.len() * 2);
        for &((js, je), _) in &junctions {
            ev.push((js - 1, 1));
            ev.push((je + 1, -1));
        }
        ev.sort_unstable();
        let mut ir: Vec<(i32, i32)> = Vec::new();
        let (mut cur, mut start) = (0i32, 0i32);
        let mut i = 0;
        while i < ev.len() {
            let pos = ev[i].0;
            let before = cur;
            while i < ev.len() && ev[i].0 == pos {
                cur += ev[i].1;
                i += 1;
            }
            if before < p.max_complexity as i32 && cur >= p.max_complexity as i32 {
                start = pos;
            } else if before >= p.max_complexity as i32 && cur < p.max_complexity as i32 {
                ir.push((start, pos));
            }
        }
        if !ir.is_empty() {
            let ir = merge_ranges(ir);
            let mut all: Vec<(i32, i32)> = junctions.iter().map(|&((js, je), _)| (js - 1, je + 1)).collect();
            all.extend(islands.iter().cloned());
            let loci = merge_ranges(all);
            let excl: Vec<(i32, i32)> = loci.into_iter().filter(|&(a, b)| overlaps_any(&ir, a, b)).collect();
            junctions.retain(|&((js, je), _)| !overlaps_any(&excl, js - 1, je + 1));
            islands.retain(|&(a, b)| !overlaps_any(&excl, a, b));
            if junctions.is_empty() {
                return out;
            }
        }
    }
    out.j = junctions.iter().map(|x| x.0).collect();

    // splice sites of the retained junctions: L = last base of the upstream exon (js - 1), R = first base downstream (je)
    let mut lsite: AHashMap<i32, u32> = AHashMap::new();
    let mut rsite: AHashMap<i32, u32> = AHashMap::new();
    for &((js, je), n) in &junctions {
        *lsite.entry(js - 1).or_insert(0) += n;
        *rsite.entry(je).or_insert(0) += n;
    }
    let mut ls: Vec<i32> = lsite.keys().cloned().collect();
    let mut rs: Vec<i32> = rsite.keys().cloned().collect();
    ls.sort_unstable();
    rs.sort_unstable();
    // spliced fragments ending (starting) at a position, all junctions, for the relative-coverage tests
    let mut s_in: AHashMap<i32, u32> = AHashMap::new(); // intron ends at a: spliced boundary on the left of base a
    let mut s_out: AHashMap<i32, u32> = AHashMap::new(); // intron starts at b: spliced boundary on the right of base b - 1
    for (&(js, je), &n) in &jn {
        *s_in.entry(je).or_insert(0) += n;
        *s_out.entry(js).or_insert(0) += n;
    }

    for &(is, ie) in &islands {
        let l_i = ls.partition_point(|&x| x < is);
        let l_e = ls.partition_point(|&x| x < ie);
        let r_i = rs.partition_point(|&x| x < is);
        let r_e = rs.partition_point(|&x| x < ie);
        // internal exons: R site ... L site with enough coverage
        for &rb in &rs[r_i..r_e] {
            let nr = rsite[&rb];
            let k0 = l_i + ls[l_i..l_e].partition_point(|&x| x < rb);
            for &lb in &ls[k0..l_e] {
                let (a, b) = (rb, lb + 1);
                let m = cov.min_over(a, b);
                if m == 0 {
                    break;
                }
                let nl = lsite[&lb];
                if (m as f64) < p.beta * nr.min(nl) as f64 {
                    continue;
                }
                let c = compat_cov(f, st, a, b, true, true);
                let cmin = c.iter().copied().min().unwrap_or(0);
                let n_left = s_in.get(&a).copied().unwrap_or(0);
                let n_right = s_out.get(&b).copied().unwrap_or(0);
                if cmin as f64 >= p.beta * n_left.min(n_right) as f64 && cmin > 0 {
                    out.ie.push((a, b));
                }
            }
        }
        // terminal exons ending at an L site (exon_L) and starting at an R site (exon_R)
        for &lb in &ls[l_i..l_e] {
            let (a, b) = (is, lb + 1);
            let c = compat_cov(f, st, a, b, false, true);
            let n = s_out.get(&b).copied().unwrap_or(0) as f64;
            let ok: Vec<bool> = c.iter().map(|&v| v as f64 >= p.gamma * n).collect();
            if let Some(&last) = ok.last() {
                let rl = ok.iter().rev().take_while(|&&v| v == last).count() as i32;
                out.tl.push((0, b - rl, b));
            }
        }
        for &rb in &rs[r_i..r_e] {
            let (a, b) = (rb, ie);
            let c = compat_cov(f, st, a, b, true, false);
            let n = s_in.get(&a).copied().unwrap_or(0) as f64;
            let ok: Vec<bool> = c.iter().map(|&v| v as f64 >= p.gamma * n).collect();
            if let Some(&first) = ok.first() {
                let rl = ok.iter().take_while(|&&v| v == first).count() as i32;
                out.tl.push((1, a, a + rl));
            }
        }
    }
    out.ie.sort_unstable();
    out.ie.dedup();
    out
}
