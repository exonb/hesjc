//! Cell types from a reference atlas: every cell against the mean profile of every type of the atlas.
//!
//! Over the genes that tell the types apart, the counts of a cell of type t are taken as Poisson around `s_n p_tg f_g`: its
//! library size, the share of the gene in the type, and a factor per gene and sample for what differs between the platform of the
//! atlas and that of the cells (probe panel, chemistry, intronic reads). A part of every cell is ambient RNA, the mean of its sample:
//! without it a cell with much of it looks like the type of the atlas with the least clean profile. Types, shares of the types and factors are fitted by EM;
//! the likelihood is divided by the overdispersion the fitted cells show, so that thousands of genes do not make every call certain.
use crate::table;
use crate::types::{Counts, LabelTable, Labels};
use anyhow::{ensure, Result};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

/// Mean expression (any unit proportional to CPM) of the types of an atlas.
#[derive(Clone, Debug, Default)]
pub struct Profiles {
    pub gene_id: Vec<String>,
    pub symbol: Vec<String>,
    pub types: Vec<(String, Vec<f64>)>,
}

#[derive(Clone, Copy, Debug)]
pub struct AtlasOpts {
    /// genes taken for each ordered pair of types: those highest in the first against the second
    pub per_pair: usize,
    /// below this probability a cell is "unassigned"
    pub min_prob: f64,
    pub max_iter: usize,
}

impl Default for AtlasOpts {
    fn default() -> Self {
        AtlasOpts { per_pair: 30, min_prob: 0.5, max_iter: 50 }
    }
}

/// The call of one cell: best and second type (indices into the profiles), the probability of the best, and how alike the cell and
/// the profile are (Bhattacharyya coefficient over the genes used, 0..1; low for every cell of a type the atlas lacks).
#[derive(Clone, Copy, Debug, Default)]
pub struct Call {
    pub best: usize,
    pub second: usize,
    pub prob: f64,
    /// share of ambient RNA
    pub ambient: f64,
    pub fit: f64,
}

/// The largest factor between platforms, either way.
const MAX_FACTOR: f64 = 10.0;
/// The shares of ambient RNA a cell may have.
const AMBIENT: [f64; 5] = [0.02, 0.1, 0.2, 0.35, 0.5];
/// Counts the factor of a gene is held to 1 with.
const PRIOR: f64 = 5.0;

/// The columns of `c` and the genes of the atlas they are: by id (version dropped), else by symbol.
fn shared(c: &Counts, p: &Profiles) -> Vec<(usize, usize)> {
    let bare = |s: &str| s.split('.').next().unwrap_or(s).to_string();
    let id: HashMap<String, usize> = p.gene_id.iter().enumerate().map(|(i, g)| (bare(g), i)).collect();
    let sym: HashMap<&str, usize> = p.symbol.iter().enumerate().filter(|x| !x.1.is_empty()).map(|(i, g)| (g.as_str(), i)).collect();
    let mut used = vec![false; p.gene_id.len()];
    (0..c.n_genes())
        .filter_map(|g| {
            let a = *id.get(&bare(&c.gene_ids[g])).or_else(|| sym.get(c.genes[g].as_str()))?;
            (!std::mem::replace(&mut used[a], true)).then_some((g, a))
        })
        .collect()
}

/// The genes that tell the types apart: for every ordered pair the `k` with the largest log ratio, a CPM of 5 added to both.
fn informative(q: &[Vec<f64>], k: usize) -> Vec<usize> {
    let lg: Vec<Vec<f64>> = q.iter().map(|v| v.iter().map(|x| (x * 1e6 + 5.0).ln()).collect()).collect();
    let pairs: Vec<(usize, usize)> = (0..q.len()).flat_map(|a| (0..q.len()).filter(move |&b| b != a).map(move |b| (a, b))).collect();
    let top: Vec<Vec<usize>> = he_par::map(&pairs, |&(a, b)| {
        let mut o: Vec<usize> = (0..lg[a].len()).filter(|&g| lg[a][g] - lg[b][g] > 0.5).collect();
        let by = |x: &usize, y: &usize| (lg[a][*y] - lg[b][*y]).total_cmp(&(lg[a][*x] - lg[b][*x])).then(x.cmp(y));
        if o.len() > k {
            o.select_nth_unstable_by(k, by);
            o.truncate(k);
        }
        o
    });
    let mut v: Vec<usize> = top.into_iter().flatten().collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// One call per cell.
pub fn calls(c: &Counts, p: &Profiles, o: &AtlasOpts) -> Result<Vec<Call>> {
    let nt = p.types.len();
    ensure!(nt >= 2, "the atlas has {nt} types: two or more are needed");
    let sh = shared(c, p);
    ensure!(sh.len() >= 200, "only {} genes of the matrix are in the atlas: other species, or other gene names?", sh.len());
    // the shares of the shared genes in each type
    let q: Vec<Vec<f64>> = p
        .types
        .iter()
        .map(|(_, m)| {
            let t: f64 = sh.iter().map(|x| m[x.1]).sum();
            sh.iter().map(|x| m[x.1] / t.max(1e-300)).collect()
        })
        .collect();
    let inf = informative(&q, o.per_pair);
    let ng = inf.len();
    ensure!(ng > 0, "no gene tells the types of the atlas apart");
    // a share of 0.1 CPM at least: one stray molecule does not exclude a type
    let q: Vec<f64> = inf.iter().flat_map(|&i| q.iter().map(move |t| t[i].max(1e-7))).collect();
    let mut at = vec![u32::MAX; c.n_genes()];
    let mut in_atlas = vec![false; c.n_genes()];
    sh.iter().for_each(|x| in_atlas[x.0] = true);
    inf.iter().enumerate().for_each(|(j, &i)| at[sh[i].0] = j as u32);

    let mut out = vec![Call::default(); c.n_cells()];
    for b in 0..c.samples.len() {
        let rows: Vec<usize> = (0..c.n_cells()).filter(|&i| c.batch[i] == b).collect();
        // per cell its library size over the shared genes and its counts of the genes used
        let cells: Vec<(f64, Vec<(usize, f64)>)> = he_par::map(&rows, |&i| {
            let (ix, v) = c.row(i);
            let s: f64 = ix.iter().zip(v).filter(|x| in_atlas[*x.0 as usize]).map(|x| *x.1 as f64).sum();
            (s, ix.iter().zip(v).filter(|x| at[*x.0 as usize] != u32::MAX).map(|x| (at[*x.0 as usize] as usize, *x.1 as f64)).collect())
        });
        fit_sample(&cells, &q, nt, ng, o).into_iter().zip(&rows).for_each(|(k, &i)| out[i] = k);
    }
    Ok(out)
}

/// The EM of one sample; `q` is genes x types. A state of a cell is a type and an ambient share.
fn fit_sample(cells: &[(f64, Vec<(usize, f64)>)], q: &[f64], nt: usize, ng: usize, o: &AtlasOpts) -> Vec<Call> {
    let (na, ns) = (AMBIENT.len(), nt * AMBIENT.len());
    let mut obs = vec![0.0; ng];
    cells.iter().for_each(|c| c.1.iter().for_each(|&(g, y)| obs[g] += y));
    let lib: f64 = cells.iter().map(|c| c.0).sum();
    let amb: Vec<f64> = obs.iter().map(|x| (x / lib.max(1.0)).max(1e-7)).collect();
    let mut f = vec![1.0f64; ng];
    let mut lpi = vec![-(nt as f64).ln(); nt];
    let mut phi = 1.0f64;
    let mut post: Vec<Vec<f64>> = Vec::new();
    let mut mu = vec![0.0; ng * ns];
    for _ in 0..o.max_iter {
        // the rate of every gene in every state, its log, the sums
        for g in 0..ng {
            for t in 0..nt {
                for (a, &w) in AMBIENT.iter().enumerate() {
                    mu[g * ns + t * na + a] = (1.0 - w) * q[g * nt + t] * f[g] + w * amb[g];
                }
            }
        }
        let lmu: Vec<f64> = mu.iter().map(|x| x.ln()).collect();
        let tot: Vec<f64> = (0..ns).map(|k| (0..ng).map(|g| mu[g * ns + k]).sum()).collect();
        let new: Vec<Vec<f64>> = he_par::map(cells, |(s, y)| {
            let mut l: Vec<f64> = tot.iter().map(|m| -s * m).collect();
            for &(g, v) in y {
                l.iter_mut().zip(&lmu[g * ns..(g + 1) * ns]).for_each(|(a, m)| *a += v * m);
            }
            l.iter_mut().enumerate().for_each(|(k, a)| *a = *a / phi + lpi[k / na]);
            let mx = l.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            l.iter_mut().for_each(|a| *a = (*a - mx).exp());
            let t: f64 = l.iter().sum();
            l.iter_mut().for_each(|a| *a /= t);
            l
        });
        let moved = if post.is_empty() { 1.0 } else { new.iter().zip(&post).map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>()).sum::<f64>() / cells.len() as f64 };
        post = new;
        if moved < 1e-3 {
            break;
        }
        // library size and cells per type, the ambient library -> the factors, the shares of the types
        let (mut st, mut n, mut sa) = (vec![0.0; nt], vec![1.0; nt], 0.0);
        for (c, p) in cells.iter().zip(&post) {
            for (k, x) in p.iter().enumerate() {
                st[k / na] += x * c.0 * (1.0 - AMBIENT[k % na]);
                sa += x * c.0 * AMBIENT[k % na];
                n[k / na] += x;
            }
        }
        for g in 0..ng {
            let e: f64 = (0..nt).map(|t| st[t] * q[g * nt + t]).sum();
            f[g] = (((obs[g] - sa * amb[g]).max(0.0) + PRIOR) / (e + PRIOR)).clamp(1.0 / MAX_FACTOR, MAX_FACTOR);
        }
        let tn: f64 = n.iter().sum();
        lpi = n.iter().map(|x| (x / tn).ln()).collect();
        // the overdispersion of the counts around the best state, from 2,000 cells at most
        let step = cells.len().div_ceil(2000).max(1);
        let (mut num, mut den) = (0.0, 0.0);
        for (c, p) in cells.iter().zip(&post).step_by(step) {
            let k = best(p).0;
            let m = |g: usize| c.0 * mu[g * ns + k];
            // sum of (y - m)^2 / m, the genes at zero giving m each
            num += c.0 * tot[k] + c.1.iter().map(|&(g, y)| (y - m(g)).powi(2) / m(g).max(0.01) - m(g)).sum::<f64>();
            den += ng as f64;
        }
        phi = (num / den.max(1.0)).max(1.0);
    }
    cells
        .iter()
        .zip(&post)
        .map(|((s, y), p)| {
            let by: Vec<f64> = p.chunks(na).map(|c| c.iter().sum()).collect();
            let (a, b) = best(&by);
            let k = a * na + best(&p[a * na..(a + 1) * na]).0;
            let my: f64 = y.iter().map(|x| x.1).sum();
            let mm: f64 = (0..ng).map(|g| mu[g * ns + k]).sum::<f64>() * s;
            let bc: f64 = y.iter().map(|&(g, v)| (v * s * mu[g * ns + k]).sqrt()).sum();
            Call { best: a, second: b, prob: by[a], ambient: p.chunks(na).flat_map(|c| c.iter().zip(&AMBIENT).map(|(x, w)| x * w)).sum(), fit: if my > 0.0 { bc / (my * mm).sqrt() } else { 0.0 } }
        })
        .collect()
}

/// The indices of the largest and the second value.
fn best(p: &[f64]) -> (usize, usize) {
    let mut o: Vec<usize> = (0..p.len()).collect();
    o.sort_by(|&a, &b| p[b].total_cmp(&p[a]));
    (o[0], o[1])
}

/// The calls as labels.
pub fn labels(p: &Profiles, k: &[Call], o: &AtlasOpts) -> Labels {
    Labels {
        name: k.iter().map(|c| if c.prob >= o.min_prob { p.types[c.best].0.clone() } else { "unassigned".into() }).collect(),
        prob: Some(k.iter().map(|c| c.prob).collect()),
        order: p.types.iter().map(|t| t.0.clone()).collect(),
        ..Default::default()
    }
}

/// `<out>.atlas.csv`: cell, type, probability, second type, ambient share, likeness to the profile. Returns the table for the page.
pub fn write(c: &Counts, p: &Profiles, k: &[Call], l: &Labels, out: &str) -> Result<LabelTable> {
    let path = format!("{out}.atlas.csv");
    let mut w = table::create(&path)?;
    writeln!(w, "cell,type,prob,second,ambient,fit")?;
    for (i, x) in k.iter().enumerate() {
        writeln!(w, "{},{},{:.4},{},{:.3},{:.3}", table::q(&c.cells[i]), table::q(&l.name[i]), x.prob, table::q(&p.types[x.second].0), x.ambient, x.fit)?;
    }
    w.flush()?;
    Ok(LabelTable { path: Path::new(&path).to_path_buf(), name: "atlas.csv".into(), desc: "cell types from the reference atlas: probability, second type, share of ambient RNA, likeness to the profile".into() })
}
