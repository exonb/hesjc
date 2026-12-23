//! Units read from a locus: site units, binary inclusion / exclusion units, retention, junction sets, clusters.
use he_hash::AHashMap;
use super::types::*;

/// Site unit at site position `pos` of a locus: one class per way to pass the site (every junction with an end at `pos`, and the
/// continuous crossing), each observation in the class of the way it took; an observation that takes two ways at the site (its mates
/// disagree) or none is left out and returned in `conflict` (per sample).
pub fn site_unit(l: &Locus, pos: i64) -> Option<(Vec<Class>, Vec<f64>)> {
    let ci = l.cont_index(pos)?;
    let mut ways: Vec<u32> = l.juncs.iter().enumerate().filter(|(_, j)| j.0 == pos || j.1 == pos).map(|(k, _)| k as u32).collect();
    ways.push(ci);
    let ns = l.patterns.first().map_or(0, |p| p.counts.len());
    let mut cls: Vec<Class> = ways.iter().map(|&f| Class { feature: l.feature(f), counts: vec![0.0; ns] }).collect();
    let mut conflict = vec![0.0; ns];
    for p in &l.patterns {
        let took: Vec<usize> = ways.iter().enumerate().filter(|(_, f)| p.feats.binary_search(f).is_ok()).map(|(i, _)| i).collect();
        match took.len() {
            0 => {}
            1 => cls[took[0]].counts.iter_mut().zip(&p.counts).for_each(|(a, &c)| *a += c as f64),
            _ => conflict.iter_mut().zip(&p.counts).for_each(|(a, &c)| *a += c as f64),
        }
    }
    Some((cls, conflict))
}

/// The binary counts of a locus for the inclusion features `inc` and the exclusion features `exc` (indices into the locus features);
/// `window` = the stretch the consistency rule reads (None: no rule).
pub fn binary(l: &Locus, inc: &[u32], exc: &[u32], window: Option<(i64, i64)>) -> Binary {
    binary_with(l, inc, exc, &foreign_in(l, inc, exc, window))
}

/// The junctions of the locus inside `window` that are of neither side (the consistency rule of `binary`); none without a window.
pub fn foreign_in(l: &Locus, inc: &[u32], exc: &[u32], window: Option<(i64, i64)>) -> Vec<u32> {
    match window {
        Some((ws, we)) => (0..l.juncs.len() as u32).filter(|f| !inc.contains(f) && !exc.contains(f)).filter(|&f| { let (a, z) = l.juncs[f as usize]; a < we && z > ws }).collect(),
        None => Vec::new(),
    }
}

/// `binary` with the consistency rule's junctions given (`foreign`, features of the locus): a reading frozen once and counted on later
/// loci keeps the rule it had.
pub fn binary_with(l: &Locus, inc: &[u32], exc: &[u32], foreign: &[u32]) -> Binary {
    let ns = l.patterns.first().map_or(0, |p| p.counts.len());
    let mut b = Binary { inc: vec![0.0; ns], exc: vec![0.0; ns], both: vec![0.0; ns], other: vec![0.0; ns], pos: (0.0, 0.0), sides: (1, 1) };
    let (mut pi, mut ni, mut pe, mut ne) = (0.0, 0.0, 0.0, 0.0);
    let has = |p: &Pattern, s: &[u32]| s.iter().any(|f| p.feats.binary_search(f).is_ok());
    for p in &l.patterns {
        let (i, e) = (has(p, inc), has(p, exc));
        if !i && !e {
            continue;
        }
        let add = |v: &mut Vec<f64>| v.iter_mut().zip(&p.counts).for_each(|(a, &c)| *a += c as f64);
        if !foreign.is_empty() && has(p, foreign) {
            add(&mut b.other);
            continue;
        }
        let tot: f64 = p.counts.iter().map(|&c| c as f64).sum();
        if i {
            add(&mut b.inc);
            if e {
                add(&mut b.both);
            }
            pi += p.mid;
            ni += tot;
        } else {
            add(&mut b.exc);
            pe += p.mid;
            ne += tot;
        }
    }
    b.pos = (if ni > 0.0 { pi / ni } else { f64::NAN }, if ne > 0.0 { pe / ne } else { f64::NAN });
    b
}

/// the window of a reading: the span of its junctions
pub fn span(l: &Locus, fs: &[u32]) -> Option<(i64, i64)> {
    let js: Vec<(i64, i64)> = fs.iter().filter(|&&f| (f as usize) < l.juncs.len()).map(|&f| l.juncs[f as usize]).collect();
    Some((js.iter().map(|j| j.0).min()?, js.iter().map(|j| j.1).max()?))
}

/// Alternative site (A3SS / A5SS): the choice between two sites `keep` and `drop` on one exon edge, `left` = the sites are left ends of
/// junctions (else right ends). Inclusion = the junctions that use `keep` (the form that keeps the stretch between the sites), exclusion
/// = those that use `drop`, whatever their other end; a junction that spans both sites uses neither and is no part of the choice (a skip
/// of the whole exon is another event). None when either site has no junction.
pub fn alt_site(l: &Locus, keep: i64, drop: i64, left: bool) -> Option<Binary> {
    let at = |p: i64| -> Vec<u32> { l.juncs.iter().enumerate().filter(|(_, j)| if left { j.0 == p } else { j.1 == p }).map(|(k, _)| k as u32).collect() };
    let (inc, exc) = (at(keep), at(drop));
    if inc.is_empty() || exc.is_empty() {
        return None;
    }
    Some(binary(l, &inc, &exc, None))
}

/// Two-sided region [s, e) (an exon spliced in on both sides: E1, a cassette or each exon of an MXE / MSE run): inclusion = the
/// junctions that land on s or leave from e; exclusion = the junctions of the locus that span the whole region. None without a junction
/// on either side.
pub fn two_sided(l: &Locus, s: i64, e: i64) -> Option<Binary> {
    let inc: Vec<u32> = l.juncs.iter().enumerate().filter(|(_, j)| j.1 == s || j.0 == e).map(|(k, _)| k as u32).collect();
    let exc: Vec<u32> = l.juncs.iter().enumerate().filter(|(_, j)| j.0 <= s && j.1 >= e).map(|(k, _)| k as u32).collect();
    if inc.is_empty() || exc.is_empty() {
        return None;
    }
    let all: Vec<u32> = inc.iter().chain(&exc).copied().collect();
    let mut b = binary(l, &inc, &exc, span(l, &all));
    let left = l.juncs.iter().any(|j| j.1 == s);
    let right = l.juncs.iter().any(|j| j.0 == e);
    b.sides = (left as u32 + right as u32, 1);
    Some(b)
}

/// Border region (E2: a retained stretch [s, e) spliced out by the junctions over it): inclusion = the continuous crossings of
/// `crossed`, the borders where the stretch meets an exon (a whole intron: both ends; a partial retention: the one end it shares with
/// the intron's border); exclusion = the junctions of the locus that span the whole stretch.
pub fn border(l: &Locus, crossed: &[i64], s: i64, e: i64) -> Option<Binary> {
    let inc: Vec<u32> = crossed.iter().filter_map(|&p| l.cont_index(p)).collect();
    let exc: Vec<u32> = l.juncs.iter().enumerate().filter(|(_, j)| j.0 <= s && j.1 >= e).map(|(k, _)| k as u32).collect();
    if inc.is_empty() || exc.is_empty() {
        return None;
    }
    let mut b = binary(l, &inc, &exc, None);
    b.sides = (inc.len() as u32, 1);
    Some(b)
}

/// Retention reading of an intron's borders (E2): `borders` = where the retained stretch meets an exon (a whole intron: both ends; a
/// partial retention: the one it shares with the exon). Inclusion = the observations that cross a border continuously; exclusion =
/// those that splice at a border (any junction with an end there, whatever its other end: a junction to another exon removes the
/// stretch as well, as IRFinder reads the splicing). An observation counts once; one that both crosses and splices (its mates
/// disagree) is left out. Both sides are read at the same borders with the same anchor: offset 0. Every such junction ends at a site
/// of the locus, so the spliced form is complete within it.
pub fn retention(l: &Locus, borders: &[i64]) -> Option<Binary> {
    retention_with(l, borders, &splicing_at(l, borders))
}

/// The junctions of the locus with an end at one of `borders` (the splicing side of `retention`).
pub fn splicing_at(l: &Locus, borders: &[i64]) -> Vec<u32> {
    l.juncs.iter().enumerate().filter(|(_, j)| borders.iter().any(|&b| j.0 == b || j.1 == b)).map(|(k, _)| k as u32).collect()
}

/// `retention` with its splicing side given (`js`, features of the locus): a reading frozen once keeps its junctions on later loci.
pub fn retention_with(l: &Locus, borders: &[i64], js: &[u32]) -> Option<Binary> {
    let ns = l.patterns.first().map_or(0, |p| p.counts.len());
    let conts: Vec<u32> = borders.iter().filter_map(|&b| l.cont_index(b)).collect();
    if conts.is_empty() || js.is_empty() {
        return None;
    }
    let mut b = Binary { inc: vec![0.0; ns], exc: vec![0.0; ns], both: vec![0.0; ns], other: vec![0.0; ns], pos: (f64::NAN, f64::NAN), sides: (1, 1) };
    let (mut pi, mut ni, mut pe, mut ne) = (0.0, 0.0, 0.0, 0.0);
    let has = |p: &Pattern, s: &[u32]| s.iter().any(|f| p.feats.binary_search(f).is_ok());
    for p in &l.patterns {
        let tot: f64 = p.counts.iter().map(|&x| x as f64).sum();
        let add = |v: &mut Vec<f64>| v.iter_mut().zip(&p.counts).for_each(|(a, &x)| *a += x as f64);
        match (has(p, &conts), has(p, js)) {
            (true, false) => {
                add(&mut b.inc);
                pi += p.mid;
                ni += tot;
            }
            (false, true) => {
                add(&mut b.exc);
                pe += p.mid;
                ne += tot;
            }
            (true, true) => add(&mut b.other),
            _ => {}
        }
    }
    b.pos = (if ni > 0.0 { pi / ni } else { f64::NAN }, if ne > 0.0 { pe / ne } else { f64::NAN });
    Some(b)
}

/// Junction reading (E1t, one-sided: an alternative first / last exon; any choice the junctions alone tell apart): inclusion = the
/// junctions `inc`, exclusion = the junctions `exc` (those of the locus; the others are ignored); consistency over their span.
pub fn junctions(l: &Locus, inc: &[(i64, i64)], exc: &[(i64, i64)]) -> Option<Binary> {
    let fi: Vec<u32> = inc.iter().filter_map(|&j| l.junc_index(j)).collect();
    let fe: Vec<u32> = exc.iter().filter_map(|&j| l.junc_index(j)).collect();
    if fi.is_empty() || fe.is_empty() {
        return None;
    }
    let all: Vec<u32> = fi.iter().chain(&fe).copied().collect();
    let mut b = binary(l, &fi, &fe, span(l, &all));
    b.sides = (fi.len() as u32, fe.len() as u32);
    Some(b)
}

/// Junction reading over several loci: the junctions of `inc` / `exc` (of the chromosome and strand) may lie in different loci (an MXE:
/// the junctions before and after its exons share no site; an alternative terminal pair). Each locus reads its part (`junctions`), the
/// parts are summed (sides too). A fragment over both parts counts in each, as rMATS counts junction reads. None when no locus holds
/// junctions of both sides.
pub fn junctions_across(ls: &LocusSet, ix: &JunctionIndex, chrom: &str, strand: u8, inc: &[(i64, i64)], exc: &[(i64, i64)]) -> Option<Binary> {
    let mut lis: Vec<usize> = inc.iter().chain(exc).filter_map(|&j| ix.locus(chrom, strand, j)).collect();
    lis.sort_unstable();
    lis.dedup();
    let mut acc: Option<Binary> = None;
    let (mut has_inc, mut has_exc) = (false, false);
    for li in lis {
        let l = &ls.loci[li];
        let i2: Vec<(i64, i64)> = inc.iter().copied().filter(|&j| l.junc_index(j).is_some()).collect();
        let e2: Vec<(i64, i64)> = exc.iter().copied().filter(|&j| l.junc_index(j).is_some()).collect();
        // a locus with junctions of one side only still adds that side (an alternative terminal pair: each end its own locus)
        let b = match (i2.is_empty(), e2.is_empty()) {
            (true, true) => continue,
            (false, false) => match junctions(l, &i2, &e2) {
                Some(b) => b,
                None => continue,
            },
            _ => one_side(l, if i2.is_empty() { &e2 } else { &i2 }, i2.is_empty()),
        };
        has_inc |= !i2.is_empty();
        has_exc |= !e2.is_empty();
        acc = Some(match acc {
            None => b,
            Some(mut a) => {
                for (x, y) in [(&mut a.inc, &b.inc), (&mut a.exc, &b.exc), (&mut a.both, &b.both), (&mut a.other, &b.other)] {
                    x.iter_mut().zip(y).for_each(|(u, v)| *u += v);
                }
                a.sides = (a.sides.0 + b.sides.0, a.sides.1 + b.sides.1);
                a
            }
        });
    }
    acc.filter(|_| has_inc && has_exc)
}

/// The reads of one side's junctions in a locus that holds no junction of the other side: every observation with one of them
/// (`exc_side`: they are the exclusion).
pub fn one_side(l: &Locus, js: &[(i64, i64)], exc_side: bool) -> Binary {
    let ns = l.patterns.first().map_or(0, |p| p.counts.len());
    let fs: Vec<u32> = js.iter().filter_map(|&j| l.junc_index(j)).collect();
    let mut v = vec![0.0; ns];
    for p in &l.patterns {
        if fs.iter().any(|f| p.feats.binary_search(f).is_ok()) {
            v.iter_mut().zip(&p.counts).for_each(|(a, &c)| *a += c as f64);
        }
    }
    let z = vec![0.0; ns];
    let (inc, exc, sides) = if exc_side { (z.clone(), v, (0, fs.len() as u32)) } else { (v, z.clone(), (fs.len() as u32, 0)) };
    Binary { inc, exc, both: z.clone(), other: z, pos: (f64::NAN, f64::NAN), sides }
}

/// Cluster unit (as the clusters of LeafCutter): the observations of the locus over its junctions, each observation counted once: one
/// over m junctions gives 1/m to each, so the counts stay those of a multinomial over the observations (counted once per junction, a
/// fragment over several junctions would weigh several times and the variance of a DM test would be too small).
pub fn cluster_unit(l: &Locus) -> Vec<Class> {
    let ns = l.patterns.first().map_or(0, |p| p.counts.len());
    let mut cls: Vec<Class> = (0..l.juncs.len()).map(|k| Class { feature: l.feature(k as u32), counts: vec![0.0; ns] }).collect();
    for p in &l.patterns {
        let js: Vec<usize> = p.feats.iter().map(|&f| f as usize).filter(|&f| f < l.juncs.len()).collect();
        let w = 1.0 / js.len().max(1) as f64;
        for f in js {
            cls[f].counts.iter_mut().zip(&p.counts).for_each(|(a, &c)| *a += w * c as f64);
        }
    }
    cls
}

impl JunctionIndex {
    pub fn new(ls: &LocusSet) -> JunctionIndex {
        let mut at = AHashMap::new();
        let mut runs: AHashMap<(u32, u8), Vec<(i64, i64, u32, u32)>> = AHashMap::new();
        let mut maxlen = 0;
        for (li, l) in ls.loci.iter().enumerate() {
            for (k, &(a, b)) in l.juncs.iter().enumerate() {
                at.insert((l.chrom, l.strand, a, b), li as u32);
                runs.entry((l.chrom, l.strand)).or_default().push((a, b, li as u32, k as u32));
                maxlen = maxlen.max(b - a);
            }
        }
        for v in runs.values_mut() {
            v.sort_unstable();
        }
        JunctionIndex { at, chrom: ls.chroms.iter().enumerate().map(|(i, c)| (c.clone(), i as u32)).collect(), runs, maxlen }
    }
    /// The observations (per sample) of the loci other than `skip` that use a junction spanning the whole stretch [s, e) on `strand`:
    /// the exclusion a two-sided reading misses when a long skip shares no site with the region's own junctions. An observation counts
    /// once per locus.
    pub fn spanning_elsewhere(&self, ls: &LocusSet, chrom: &str, strand: u8, (s, e): (i64, i64), skip: usize) -> Vec<f64> {
        let mut out = vec![0.0; ls.samples.len()];
        let Some(&c) = self.chrom.get(chrom) else { return out };
        let Some(v) = self.runs.get(&(c, strand)) else { return out };
        let from = v.partition_point(|x| x.0 < s - self.maxlen);
        let to = v.partition_point(|x| x.0 <= s);
        let mut by: AHashMap<u32, Vec<u32>> = AHashMap::new();
        for x in &v[from..to] {
            if x.1 >= e && x.2 as usize != skip {
                by.entry(x.2).or_default().push(x.3);
            }
        }
        for (li, fs) in by {
            for p in &ls.loci[li as usize].patterns {
                if fs.iter().any(|f| p.feats.binary_search(f).is_ok()) {
                    out.iter_mut().zip(&p.counts).for_each(|(a, &x)| *a += x as f64);
                }
            }
        }
        out
    }
    /// The junctions `spanning_elsewhere` reads: those of the loci other than `skip` on `strand` that span the whole stretch [s, e).
    pub fn spanning_elsewhere_juncs(&self, chrom: &str, strand: u8, (s, e): (i64, i64), skip: usize) -> Vec<(i64, i64)> {
        let Some(&c) = self.chrom.get(chrom) else { return Vec::new() };
        let Some(v) = self.runs.get(&(c, strand)) else { return Vec::new() };
        let from = v.partition_point(|x| x.0 < s - self.maxlen);
        let to = v.partition_point(|x| x.0 <= s);
        v[from..to].iter().filter(|x| x.1 >= e && x.2 as usize != skip).map(|x| (x.0, x.1)).collect()
    }
    /// the locus of a junction on `strand`, else of the same junction with no strand known
    pub fn locus(&self, chrom: &str, strand: u8, j: (i64, i64)) -> Option<usize> {
        let c = *self.chrom.get(chrom)?;
        [strand, b'?', b'.'].iter().find_map(|&s| self.at.get(&(c, s, j.0, j.1))).map(|&x| x as usize)
    }
}
