//! From raw counts to the scaled variable genes: cell floor, QC, log-normalisation, moments, variable genes, scaling.

use crate::fold::{add, block, fold_blocks};
use crate::types::*;
use he_par::Par;

/// Leave out the cells with fewer than `min_genes` detected genes (empty droplets).
pub fn floor(c: Counts, min_genes: usize, log: &dyn Fn(&str)) -> Counts {
    let rows: Vec<usize> = (0..c.n_cells()).filter(|&i| c.detected(i) >= min_genes).collect();
    if rows.len() == c.n_cells() {
        return c;
    }
    log(&format!("{} cells with fewer than {min_genes} genes left out", c.n_cells() - rows.len()));
    c.subset(&rows)
}

/// Detected genes, UMIs and mitochondrial share (genes named mt- / MT-) of raw counts.
pub fn qc(c: &Counts) -> Qc {
    let mito: Vec<bool> = c.genes.iter().map(|g| g.len() > 3 && g.as_bytes()[..3].eq_ignore_ascii_case(b"mt-")).collect();
    Qc {
        genes: (0..c.n_cells()).map(|i| c.detected(i) as u32).collect(),
        umi: c.lib.clone(),
        mt: he_par::map_range(c.n_cells(), |i| {
            let (ix, vx) = c.row(i);
            let m: f64 = ix.iter().zip(vx).filter(|(g, _)| mito[**g as usize]).map(|(_, v)| *v as f64).sum();
            100.0 * m / c.lib[i].max(1.0)
        }),
    }
}

/// ln(1 + count * 1e4 / library size), in place
pub fn normalise(c: &mut Counts) {
    const SIZE: usize = 1 << 16;
    let Counts { val, lib, indptr, .. } = c;
    let (lib, indptr) = (&*lib, &*indptr);
    he_par::chunks_mut(val, SIZE).enumerate().for_each(|(ch, vals)| {
        let start = ch * SIZE;
        let mut i = indptr.partition_point(|&p| p <= start) - 1;
        for (o, v) in vals.iter_mut().enumerate() {
            while indptr[i + 1] <= start + o {
                i += 1;
            }
            *v = (1.0 + *v as f64 * 1e4 / lib[i].max(1.0)).ln() as f32;
        }
    });
}

/// Per sample and gene: sum and sum of squares of the normalised values; cells detecting each gene.
pub fn moments(c: &Counts) -> Moments {
    let (ng, nb) = (c.n_genes(), c.samples.len());
    let mut cells = vec![0.0; nb];
    for &b in &c.batch {
        cells[b] += 1.0;
    }
    let zero = || Moments { sum: vec![0.0; nb * ng], sq: vec![0.0; nb * ng], det: vec![0; ng], cells: Vec::new() };
    let m = fold_blocks(
        c.n_cells(),
        block(c.n_cells(), 64),
        &zero,
        &|m: &mut Moments, i| {
            let b = c.batch[i] * ng;
            let (ix, vx) = c.row(i);
            for (&g, &v) in ix.iter().zip(vx) {
                let (g, v) = (g as usize, v as f64);
                m.sum[b + g] += v;
                m.sq[b + g] += v * v;
                m.det[g] += 1;
            }
        },
        &|a: &mut Moments, b: &Moments| {
            add(&mut a.sum, &b.sum);
            add(&mut a.sq, &b.sq);
            add(&mut a.det, &b.det);
        },
    );
    Moments { cells, ..m }
}

/// Highly variable genes, in gene order: chosen per sample, ranked by the number of samples that select a gene, then its mean z.
pub fn hvg(m: &Moments, ok: &[bool], n_hvg: usize) -> Vec<usize> {
    let ng = ok.len();
    let mut votes = vec![0usize; ng];
    let mut zsum = vec![0.0; ng];
    for (b, &nc) in m.cells.iter().enumerate().filter(|x| *x.1 >= 2.0) {
        let (sum, sq) = (&m.sum[b * ng..][..ng], &m.sq[b * ng..][..ng]);
        let mean: Vec<f64> = sum.iter().map(|s| s / nc).collect();
        let var: Vec<f64> = sq.iter().zip(&mean).map(|(q, mu)| ((q - nc * mu * mu) / (nc - 1.0)).max(0.0)).collect();
        for (g, z) in hvg_one(&mean, &var, ok, n_hvg) {
            votes[g] += 1;
            zsum[g] += z;
        }
    }
    let mz = |g: usize| zsum[g] / votes[g] as f64;
    let mut hv: Vec<usize> = (0..ng).filter(|&g| votes[g] > 0).collect();
    hv.sort_by(|&x, &y| votes[y].cmp(&votes[x]).then(mz(y).total_cmp(&mz(x))));
    hv.truncate(n_hvg);
    hv.sort_unstable();
    hv
}

/// One sample: log dispersion z-scored within 20 mean bins (Seurat-style).
fn hvg_one(mean: &[f64], var: &[f64], ok: &[bool], ntop: usize) -> Vec<(usize, f64)> {
    let cand: Vec<(usize, f64, f64)> = (0..mean.len())
        .filter(|&g| ok[g] && mean[g] >= 0.0125 && mean[g] <= 3.0 && var[g] > 0.0)
        .map(|g| (g, mean[g], (var[g] / mean[g]).ln()))
        .collect();
    let (lo, hi) = cand.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x.1), m.1.max(x.1)));
    let nbin = 20;
    let bin = |m: f64| (((m - lo) / (hi - lo).max(1e-12) * nbin as f64) as usize).min(nbin - 1);
    let mut s = vec![(0.0, 0.0, 0usize); nbin];
    for &(_, m, d) in &cand {
        let b = &mut s[bin(m)];
        b.0 += d;
        b.1 += d * d;
        b.2 += 1;
    }
    let mut z: Vec<(usize, f64)> = cand
        .iter()
        .map(|&(g, m, d)| {
            let (sum, sq, k) = s[bin(m)];
            if k < 2 {
                return (g, 1.0);
            }
            let mu = sum / k as f64;
            let sd = ((sq / k as f64 - mu * mu) * k as f64 / (k - 1) as f64).max(0.0).sqrt();
            (g, if sd > 0.0 { (d - mu) / sd } else { 0.0 })
        })
        .collect();
    z.sort_by(|a, b| b.1.total_cmp(&a.1));
    z.truncate(ntop);
    z
}

/// Mean per sample (or one for all) and 1 / standard deviation of the genes `hv`.
pub fn scale(m: &Moments, hv: &[usize], batch: Batch) -> Scale {
    let (nb, ng, h) = (m.cells.len(), m.det.len(), hv.len());
    let n: f64 = m.cells.iter().sum();
    let mut s = Scale { mu: vec![0.0; nb * h], d: vec![0.0; h] };
    for (j, &g) in hv.iter().enumerate() {
        let at = |b: usize| (m.sum[b * ng + g], m.sq[b * ng + g]);
        let var = match batch {
            Batch::None => {
                let (st, qt) = (0..nb).map(at).fold((0.0, 0.0), |m, x| (m.0 + x.0, m.1 + x.1));
                let mean = st / n;
                for b in 0..nb {
                    s.mu[b * h + j] = mean;
                }
                (qt - n * mean * mean) / (n - 1.0)
            }
            Batch::Center => {
                // pooled within-sample variance
                let mut ss = 0.0;
                for (b, &nc) in m.cells.iter().enumerate() {
                    let (st, qt) = at(b);
                    let mean = if nc > 0.0 { st / nc } else { 0.0 };
                    s.mu[b * h + j] = mean;
                    ss += qt - nc * mean * mean;
                }
                ss / (n - nb as f64).max(1.0)
            }
        };
        s.d[j] = if var > 1e-12 { 1.0 / var.sqrt() } else { 0.0 };
    }
    s
}
