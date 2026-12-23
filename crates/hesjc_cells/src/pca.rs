//! Randomized PCA (Halko, Martinsson & Tropp 2011, subspace iteration) of the centred and scaled sparse matrix
//! X~ = (X - M) D without ever forming it: M holds the mean of each column within the cell's sample (or the global
//! mean), D the inverse standard deviation of each column. Cost is linear in the number of non-zeros.

use crate::fold::{add, block, fold_blocks};
use crate::rng::Rng;
use crate::types::{Counts, Pca, Scale};
use he_par::{chunks_mut, Par};

/// Sparse rows restricted to the selected columns.
pub struct Sparse<'a> {
    pub n: usize,
    /// number of selected columns
    pub h: usize,
    pub indptr: &'a [usize],
    pub idx: &'a [u32],
    pub val: &'a [f32],
    /// original column -> selected column (u32::MAX: not selected)
    pub col: Vec<u32>,
    pub batch: &'a [usize],
    /// mean per (batch, selected column): mu[b * h + j]
    pub mu: &'a [f64],
    /// scale per selected column
    pub d: &'a [f64],
}

impl<'a> Sparse<'a> {
    /// The selected columns `cols` of the counts, centred and scaled by `s`.
    pub fn of(c: &'a Counts, cols: &[usize], s: &'a Scale) -> Sparse<'a> {
        let mut col = vec![u32::MAX; c.n_genes()];
        for (j, &g) in cols.iter().enumerate() {
            col[g] = j as u32;
        }
        Sparse { n: c.n_cells(), h: cols.len(), indptr: &c.indptr, idx: &c.idx, val: &c.val, col, batch: &c.batch, mu: &s.mu, d: &s.d }
    }

    /// X~ W for W (h x l, row-major) -> n x l row-major
    fn mul(&self, w: &[f64], l: usize) -> Vec<f64> {
        let h = self.h;
        let nb = self.mu.len() / h;
        // c_b = (mu_b o d)^T W
        let cb: Vec<Vec<f64>> = (0..nb)
            .map(|b| {
                let mut c = vec![0.0; l];
                for j in 0..h {
                    let s = self.mu[b * h + j] * self.d[j];
                    if s != 0.0 {
                        for (cv, wv) in c.iter_mut().zip(&w[j * l..(j + 1) * l]) {
                            *cv += s * wv;
                        }
                    }
                }
                c
            })
            .collect();
        let mut out = vec![0.0; self.n * l];
        chunks_mut(&mut out, l).enumerate().for_each(|(i, o)| {
            for k in self.indptr[i]..self.indptr[i + 1] {
                let j = self.col[self.idx[k] as usize];
                if j != u32::MAX {
                    let j = j as usize;
                    let s = self.val[k] as f64 * self.d[j];
                    for (ov, wv) in o.iter_mut().zip(&w[j * l..(j + 1) * l]) {
                        *ov += s * wv;
                    }
                }
            }
            for (ov, cv) in o.iter_mut().zip(&cb[self.batch[i]]) {
                *ov -= cv;
            }
        });
        out
    }

    /// X~^T Q for Q (n x l, row-major) -> h x l row-major
    fn tmul(&self, q: &[f64], l: usize) -> Vec<f64> {
        let h = self.h;
        let nb = self.mu.len() / h;
        let (mut acc, qsum) = fold_blocks(
            self.n,
            block(self.n, 256),
            &|| (vec![0.0; h * l], vec![0.0; nb * l]),
            &|(a, qs): &mut (Vec<f64>, Vec<f64>), i| {
                let qi = &q[i * l..(i + 1) * l];
                for k in self.indptr[i]..self.indptr[i + 1] {
                    let j = self.col[self.idx[k] as usize];
                    if j != u32::MAX {
                        let v = self.val[k] as f64;
                        for (av, qv) in a[j as usize * l..(j as usize + 1) * l].iter_mut().zip(qi) {
                            *av += v * qv;
                        }
                    }
                }
                add(&mut qs[self.batch[i] * l..(self.batch[i] + 1) * l], qi);
            },
            &|a, b| {
                add(&mut a.0, &b.0);
                add(&mut a.1, &b.1);
            },
        );
        for j in 0..h {
            let row = &mut acc[j * l..(j + 1) * l];
            for b in 0..nb {
                let m = self.mu[b * h + j];
                if m != 0.0 {
                    for (r, s) in row.iter_mut().zip(&qsum[b * l..(b + 1) * l]) {
                        *r -= m * s;
                    }
                }
            }
            for r in row.iter_mut() {
                *r *= self.d[j];
            }
        }
        acc
    }
}

/// Upper Cholesky factor R of a symmetric positive definite (p x p) matrix given by its upper triangle (G = R^T R).
fn chol(g: &[f64], p: usize) -> Option<Vec<f64>> {
    let mut r = vec![0.0; p * p];
    let scale = (0..p).map(|i| g[i * p + i]).fold(0.0, f64::max).max(1e-300);
    for j in 0..p {
        let d = g[j * p + j] - (0..j).map(|k| r[k * p + j] * r[k * p + j]).sum::<f64>();
        if d <= 1e-12 * scale {
            return None;
        }
        let rjj = d.sqrt();
        r[j * p + j] = rjj;
        for i in j + 1..p {
            r[j * p + i] = (g[j * p + i] - (0..j).map(|k| r[k * p + j] * r[k * p + i]).sum::<f64>()) / rjj;
        }
    }
    Some(r)
}

/// Orthonormalise the columns of a row-major (m x l) matrix in place: Cholesky QR applied twice (two parallel
/// passes over the rows each); modified Gram-Schmidt when the columns are (nearly) dependent.
fn orth(a: &mut [f64], m: usize, l: usize) {
    for _ in 0..2 {
        let rows = &*a;
        let g = fold_blocks(
            m,
            1024,
            &|| vec![0.0; l * l],
            &|g: &mut Vec<f64>, k| {
                let r = &rows[k * l..(k + 1) * l];
                for i in 0..l {
                    let ri = r[i];
                    if ri != 0.0 {
                        for j in i..l {
                            g[i * l + j] += ri * r[j];
                        }
                    }
                }
            },
            &|a, b| add(a, b),
        );
        let Some(r) = chol(&g, l) else {
            mgs(a, m, l);
            return;
        };
        // row x -> x R^{-1}
        chunks_mut(&mut *a, l).for_each(|row| {
            for j in 0..l {
                let mut s = row[j];
                for i in 0..j {
                    s -= row[i] * r[i * l + j];
                }
                row[j] = s / r[j * l + j];
            }
        });
    }
}

/// Modified Gram-Schmidt, applied twice.
fn mgs(a: &mut [f64], m: usize, l: usize) {
    let mut col: Vec<Vec<f64>> = (0..l).map(|k| (0..m).map(|i| a[i * l + k]).collect()).collect();
    for _ in 0..2 {
        for k in 0..l {
            for p in 0..k {
                let (lo, hi) = col.split_at_mut(k);
                let r: f64 = lo[p].iter().zip(&hi[0]).map(|(x, y)| x * y).sum();
                hi[0].iter_mut().zip(&lo[p]).for_each(|(y, x)| *y -= r * x);
            }
            let nrm = col[k].iter().map(|x| x * x).sum::<f64>().sqrt();
            let s = if nrm > 1e-300 { 1.0 / nrm } else { 0.0 };
            col[k].iter_mut().for_each(|x| *x *= s);
        }
    }
    for (k, c) in col.iter().enumerate() {
        for (i, v) in c.iter().enumerate() {
            a[i * l + k] = *v;
        }
    }
}

/// Eigen-decomposition of a symmetric (p x p, row-major) matrix by cyclic Jacobi rotations; returns (values, vectors
/// as columns of a row-major p x p matrix), sorted by decreasing value.
pub fn sym_eigen(a: &[f64], p: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0; p * p];
    for i in 0..p {
        v[i * p + i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..p).flat_map(|i| (0..p).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a[i * p + j].powi(2)).sum();
        let diag: f64 = (0..p).map(|i| a[i * p + i].powi(2)).sum();
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for i in 0..p {
            for j in i + 1..p {
                let aij = a[i * p + j];
                if aij.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[j * p + j] - a[i * p + i]) / (2.0 * aij);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..p {
                    let (aki, akj) = (a[k * p + i], a[k * p + j]);
                    a[k * p + i] = c * aki - s * akj;
                    a[k * p + j] = s * aki + c * akj;
                }
                for k in 0..p {
                    let (aik, ajk) = (a[i * p + k], a[j * p + k]);
                    a[i * p + k] = c * aik - s * ajk;
                    a[j * p + k] = s * aik + c * ajk;
                }
                for k in 0..p {
                    let (vki, vkj) = (v[k * p + i], v[k * p + j]);
                    v[k * p + i] = c * vki - s * vkj;
                    v[k * p + j] = s * vki + c * vkj;
                }
            }
        }
    }
    let mut ord: Vec<usize> = (0..p).collect();
    ord.sort_by(|&x, &y| a[y * p + y].total_cmp(&a[x * p + x]));
    let vals = ord.iter().map(|&k| a[k * p + k]).collect();
    let mut vecs = vec![0.0; p * p];
    for (newk, &k) in ord.iter().enumerate() {
        for i in 0..p {
            vecs[i * p + newk] = v[i * p + k];
        }
    }
    (vals, vecs)
}

/// Top `k` principal components with `oversample` extra directions and `power` subspace iterations.
pub fn pca(x: &Sparse, k: usize, oversample: usize, power: usize, seed: u64) -> Pca {
    let l = (k + oversample).min(x.h).min(x.n);
    let k = k.min(l);
    let mut r = Rng::new(seed);
    let om: Vec<f64> = (0..x.h * l).map(|_| r.normal()).collect();
    let mut y = x.mul(&om, l);
    orth(&mut y, x.n, l);
    for _ in 0..power {
        let mut z = x.tmul(&y, l);
        orth(&mut z, x.h, l);
        y = x.mul(&z, l);
        orth(&mut y, x.n, l);
    }
    // B = Q^T X~ (l x h); stored as its transpose bt = X~^T Q (h x l)
    let bt = x.tmul(&y, l);
    let mut bbt = vec![0.0; l * l];
    for j in 0..x.h {
        let row = &bt[j * l..(j + 1) * l];
        for a in 0..l {
            for b in 0..l {
                bbt[a * l + b] += row[a] * row[b];
            }
        }
    }
    let (s2, ub) = sym_eigen(&bbt, l);
    // scores = Q U_B S
    let mut scores = vec![0.0; x.n * k];
    chunks_mut(&mut scores, k).enumerate().for_each(|(i, o)| {
        let q = &y[i * l..(i + 1) * l];
        for (c, ov) in o.iter_mut().enumerate() {
            let s = s2[c].max(0.0).sqrt();
            *ov = s * (0..l).map(|a| q[a] * ub[a * l + c]).sum::<f64>();
        }
    });
    let var = s2[..k].iter().map(|v| v.max(0.0) / (x.n as f64 - 1.0).max(1.0)).collect();
    Pca { scores, k, var }
}
