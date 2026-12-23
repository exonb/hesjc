//! The plan: which cuts a gene is divided at. Annotated exon ends and gene ends, the ends of the junctions the samples support
//! (a `Support` rule: so many samples with so many fragments), thinned by the anchor; ids only appended, never changed.
use super::count::{lib_of, per_frag};
use super::types::*;
use crate::gridcheck::junction_reads;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use std::collections::{BTreeMap, HashMap};

/// The genes a plan covers: two exons or more (`only`: names or ids, for tests)
pub fn plan_genes(db: &JcDb, only: Option<&std::collections::HashSet<&str>>) -> Vec<u32> {
    (0..db.genes.len() as u32)
        .filter(|&g| db.genes[g as usize].exons.len() >= 2)
        .filter(|&g| only.is_none_or(|o| o.contains(db.genes[g as usize].name_clean()) || o.contains(db.genes[g as usize].id_clean())))
        .collect()
}

/// (library, reads per fragment, junction reads) of a sample; junction_reads weighs fragments (an unmerged mate 0.5), here in reads
pub fn sample_juncs(db: &JcDb, ann: &he_hash::AHashSet<(u32, u8, i64)>, x: &Sjc) -> (LibType, u32, Junc) {
    let lib = lib_of(x);
    let pf = per_frag(x);
    let j = junction_reads(db, ann, None, x, lib).into_iter().map(|(k, w)| (k, (w * pf as f64).round() as u32)).collect();
    (lib, pf, j)
}

/// The samples' junctions (reads per fragment, junction reads) into the support table: a junction inside a span of a plan gene
/// on its strand counts the samples with `rule.min_frags` fragments; an annotated intron also sums its fragments
pub fn add_support<'a>(db: &JcDb, genes: &[u32], jt: &mut JuncTab, juncs: impl IntoIterator<Item = (u32, &'a Junc)>, rule: &Support) {
    let mut spans: HashMap<(u32, u8), Vec<(i64, i64)>> = HashMap::new();
    let mut introns: he_hash::AHashSet<(u32, u8, i64, i64)> = Default::default();
    for &g in genes {
        let gg = &db.genes[g as usize];
        let (cid, sd) = (db.gene_cid(g), gg.strand);
        spans.entry((cid, sd)).or_default().push(gg.span());
        introns.extend(gg.txs.iter().flat_map(|t| t.windows(2)).map(|p| (cid, sd, gg.exons[p[0] as usize].1, gg.exons[p[1] as usize].0)));
    }
    let in_span = |k: &(u32, u8, i64, i64)| spans.get(&(k.0, k.1)).is_some_and(|v| v.iter().any(|&(s, e)| s <= k.2 && k.3 <= e));
    for (pf, j) in juncs {
        for (k, &w) in j {
            let (sup, an) = (w as f64 >= rule.min_frags * pf as f64, introns.contains(k));
            if (sup || an) && in_span(k) {
                let e = jt.entry(*k).or_insert((0, if an { 0.0 } else { f64::NAN }));
                e.0 += u32::from(sup);
                if an {
                    e.1 += w as f64 / pf as f64;
                }
            }
        }
    }
}

/// New junction-only cuts closer than `anchor` to a fixed cut (annotated, or `old`: already in the plan, ascending) or to the
/// new junction cut kept before them are dropped (no novel cell shorter than the anchor; the plan's cuts are never dropped);
/// returns how many
pub fn thin_cuts(m: &mut BTreeMap<i64, u8>, old: &[i64], anchor: i64) -> usize {
    let mut ann: Vec<i64> = m.iter().filter(|(_, s)| **s != SRC_JUNC).map(|(p, _)| *p).chain(old.iter().copied()).collect();
    ann.sort_unstable();
    let near_ann = |p: i64| {
        let k = ann.partition_point(|&x| x < p);
        (k < ann.len() && ann[k] - p < anchor) || (k > 0 && p - ann[k - 1] < anchor)
    };
    let n0 = m.len();
    let mut last = i64::MIN / 2;
    m.retain(|&p, s| {
        if *s != SRC_JUNC {
            return true;
        }
        let keep = !near_ann(p) && p - last >= anchor;
        if keep {
            last = p;
        }
        keep
    });
    n0 - m.len()
}

/// The plan extended by one batch: an empty plan takes the genes' annotated cuts; the ends of the junctions of `jt` supported by
/// `rule.min_samples` samples not yet in the plan are new cuts, thinned against the plan's; new cuts get the next ids in (chrom, strand,
/// pos) order. Returns (cuts newly from junctions, only or both; new junction-only cuts dropped by the anchor).
pub fn extend_plan(db: &JcDb, genes: &[u32], plan: &mut Vec<PlanCut>, jt: &JuncTab, anchor: i64, batch: u32, rule: &Support) -> (usize, usize) {
    let n0 = plan.len();
    let at: HashMap<(u32, u8, i64), usize> = plan.iter().enumerate().map(|(i, c)| ((c.cid, c.sd, c.pos), i)).collect();
    let mut cand: BTreeMap<(u32, u8), BTreeMap<i64, u8>> = BTreeMap::new();
    if n0 == 0 {
        for &g in genes {
            let gg = &db.genes[g as usize];
            let m = cand.entry((db.gene_cid(g), gg.strand)).or_default();
            for t in &gg.txs {
                for (j, &k) in t.iter().enumerate() {
                    let e = gg.exons[k as usize];
                    *m.entry(e.0).or_default() |= if j > 0 { SRC_ANN } else { SRC_TERM };
                    *m.entry(e.1).or_default() |= if j + 1 < t.len() { SRC_ANN } else { SRC_TERM };
                }
            }
            let (gs, ge) = gg.span();
            for x in [gs, ge] {
                *m.entry(x).or_default() |= SRC_TERM;
            }
        }
    }
    let mut n_junc = 0;
    for (&(cid, sd, js, je), &(n, _)) in jt {
        if (n as usize) < rule.min_samples {
            continue;
        }
        for x in [js, je] {
            let s = match at.get(&(cid, sd, x)) {
                Some(&i) => &mut plan[i].src,
                None => cand.entry((cid, sd)).or_default().entry(x).or_default(),
            };
            n_junc += usize::from(*s & SRC_JUNC == 0);
            *s |= SRC_JUNC;
        }
    }
    drop(at);
    let mut olds: HashMap<(u32, u8), Vec<i64>> = HashMap::new();
    for c in plan.iter() {
        olds.entry((c.cid, c.sd)).or_default().push(c.pos);
    }
    olds.values_mut().for_each(|v| v.sort_unstable());
    let n_thin: usize = cand.iter_mut().map(|(k, m)| thin_cuts(m, olds.get(k).map_or(&[][..], |v| v.as_slice()), anchor)).sum();
    plan.extend(cand.iter().flat_map(|(&(cid, sd), m)| m.iter().map(move |(&pos, &src)| PlanCut { cid, sd, pos, src, batch })));
    (n_junc, n_thin)
}

/// The plan's cuts by (chrom, strand), positions ascending, with their ids
pub fn strands_of(plan: &[PlanCut], anchor: i64) -> Strands {
    let mut by: HashMap<(u32, u8), Vec<usize>> = HashMap::new();
    for (i, c) in plan.iter().enumerate() {
        by.entry((c.cid, c.sd)).or_default().push(i);
    }
    by.into_iter()
        .map(|(k, mut id)| {
            id.sort_unstable_by_key(|&i| plan[i].pos);
            let pos: Vec<i64> = id.iter().map(|&i| plan[i].pos).collect();
            let n = pos.len();
            let al = (0..n).map(|i| if i > 0 { anchor.min(pos[i] - pos[i - 1]) } else { anchor }).collect();
            let ar = (0..n).map(|i| if i + 1 < n { anchor.min(pos[i + 1] - pos[i]) } else { anchor }).collect();
            (k, Strand { src: id.iter().map(|&i| plan[i].src).collect(), pos, al, ar, id })
        })
        .collect()
}

/// A study's plan (`jt`: its junction support, read by `rule`): the library's plan with the study's cuts appended when one is given (every cell
/// records its library parent; cells take its parent's other-strand flag), else the annotation's cuts and the study's in one batch.
/// Fails when the library's cells are not the cells of this annotation on its plan.
pub fn study_plan(db: &JcDb, genes: Vec<u32>, jt: &JuncTab, anchor: i64, lib: Option<LibPlan>, rule: &Support) -> anyhow::Result<Plan> {
    plan_with(db, genes, anchor, lib, &|g, c, a, b| {
        extend_plan(db, g, c, jt, a, b, rule);
    })
}

/// A study's plan on given cuts (chromosome id, strand, position; the core tables' cuts): as `study_plan`, the given cuts standing
/// for the study's junction cuts (thinned against the plan's alike).
pub fn plan_on(db: &JcDb, genes: Vec<u32>, given: &[(u32, u8, i64)], anchor: i64, lib: Option<LibPlan>) -> anyhow::Result<Plan> {
    plan_with(db, genes, anchor, lib, &|g, c, a, b| {
        extend_plan(db, g, c, &JuncTab::new(), a, b, &SUPPORT_STUDY);
        add_cuts(c, given, a, b);
    })
}

/// The cuts `given` not yet in the plan appended as junction cuts (batch `batch`), thinned against the plan's. Returns those added.
pub fn add_cuts(plan: &mut Vec<PlanCut>, given: &[(u32, u8, i64)], anchor: i64, batch: u32) -> usize {
    let at: std::collections::HashSet<(u32, u8, i64)> = plan.iter().map(|c| (c.cid, c.sd, c.pos)).collect();
    let mut cand: BTreeMap<(u32, u8), BTreeMap<i64, u8>> = BTreeMap::new();
    for &(cid, sd, pos) in given.iter().filter(|x| !at.contains(x)) {
        cand.entry((cid, sd)).or_default().insert(pos, SRC_JUNC);
    }
    let mut olds: HashMap<(u32, u8), Vec<i64>> = HashMap::new();
    for c in plan.iter() {
        olds.entry((c.cid, c.sd)).or_default().push(c.pos);
    }
    olds.values_mut().for_each(|v| v.sort_unstable());
    cand.iter_mut().for_each(|(k, m)| {
        thin_cuts(m, olds.get(k).map_or(&[][..], |v| v.as_slice()), anchor);
    });
    let n0 = plan.len();
    plan.extend(cand.iter().flat_map(|(&(cid, sd), m)| m.iter().map(move |(&pos, &src)| PlanCut { cid, sd, pos, src, batch })));
    plan.len() - n0
}

/// The plan of `genes` on the library's cuts (else none) and the cuts `add` appends (genes, cuts, anchor, batch).
fn plan_with(db: &JcDb, genes: Vec<u32>, anchor: i64, lib: Option<LibPlan>, add: &dyn Fn(&[u32], &mut Vec<PlanCut>, i64, u32)) -> anyhow::Result<Plan> {
    let Some(lib) = lib else {
        let mut cuts = Vec::new();
        add(&genes, &mut cuts, anchor, 0);
        let strands = strands_of(&cuts, anchor);
        let (cells, gene_cells) = super::cells::plan_cells(db, &genes, &strands);
        return Ok(Plan { anchor, cuts, n_lib: 0, genes, strands, cells, gene_cells, lib_parent: Vec::new() });
    };
    let LibPlan { anchor, mut cuts, cells: lib_cells } = lib;
    let n_lib = cuts.len();
    // the library's own cells, rebuilt on this annotation: they must be the library's
    let (lcells, lgc) = super::cells::plan_cells(db, &genes, &strands_of(&cuts, anchor));
    anyhow::ensure!(
        lcells.len() == lib_cells.len() && lcells.iter().zip(&lib_cells).all(|(c, l)| (c.a, c.b) == (l.0, l.1)),
        "the library's {} cells are not its plan's {} cells on this annotation: another annotation",
        lib_cells.len(),
        lcells.len()
    );
    let batch = cuts.iter().map(|c| c.batch + 1).max().unwrap_or(0);
    add(&genes, &mut cuts, anchor, batch);
    let strands = strands_of(&cuts, anchor);
    let (mut cells, gene_cells) = super::cells::plan_cells(db, &genes, &strands);
    let pos = |c: usize| cuts[c].pos;
    let lib_parent: Vec<Option<u32>> = cells
        .iter_mut()
        .map(|c| {
            let (l0, l1) = lgc[c.gene];
            let (s, e) = (pos(c.a), pos(c.b));
            let k = l0 + lcells[l0..l1].partition_point(|x| pos(x.b) <= s);
            let p = (k < l1 && pos(lcells[k].a) <= s && e <= pos(lcells[k].b)).then_some(k);
            if let Some(k) = p {
                c.anti = lib_cells[k].2;
            }
            p.map(|k| k as u32)
        })
        .collect();
    Ok(Plan { anchor, cuts, n_lib, genes, strands, cells, gene_cells, lib_parent })
}
