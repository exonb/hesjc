//! Which barcodes hold cells, as Cell Ranger (>= 3) and STARsolo's `EmptyDrops_CR` tell it:
//! 1. by their counts: at least a tenth of the 99th percentile of the first N barcodes, N the cells expected;
//! 2. of the others with at least MIN counts, those whose genes are not the background's (EmptyDrops, Lun et al. 2019): the background
//!    is the sum of the barcodes ranked 45,000 to 90,000 by counts, its unseen genes given a share by the simple Good-Turing estimate; the
//!    multinomial likelihood of a barcode's counts is held against 10,000 draws of as many counts, with a false discovery rate of 1 %.
//!    With fewer barcodes than that only the first rule applies.
//!
//! The draws are seeded by their number: the same cells for any number of threads.
use he_h5::tenx::Matrix;
use std::ops::Range;

/// cells expected when nothing is said
pub const EXPECT: usize = 3000;
const AMBIENT: Range<usize> = 45_000..90_000;
/// counts of a barcode tested, and as a share of the median of the cells of rule 1
const MIN: f64 = 500.0;
const MIN_OF_MEDIAN: f64 = 0.01;
/// barcodes tested at most
const TESTED: usize = 20_000;
const DRAWS: usize = 10_000;
const FDR: f64 = 0.01;

/// The barcodes of cells of a matrix of all barcodes, ascending.
pub fn call(m: &Matrix, expect: usize) -> Vec<usize> {
    let tot = super::cells::totals(m);
    let mut by: Vec<usize> = (0..tot.len()).filter(|&b| tot[b] > 0.0).collect();
    by.sort_by(|&a, &b| tot[b].total_cmp(&tot[a]).then(a.cmp(&b)));
    let Some(last) = by.len().checked_sub(1) else { return vec![] };
    let cut = (tot[by[(expect / 100).min(last)]] / 10.0).max(1.0);
    let n = by.partition_point(|&b| tot[b] >= cut);
    let mut cells = by[..n].to_vec();
    if by.len() > AMBIENT.start {
        let min = MIN.max(MIN_OF_MEDIAN * tot[by[n / 2]]);
        let test = &by[n..by.partition_point(|&b| tot[b] >= min).clamp(n, n + TESTED)];
        let p = pvalues(m, test, &ambient(m, &by[AMBIENT.start..by.len().min(AMBIENT.end)]));
        cells.extend(discoveries(&p, FDR).into_iter().map(|i| test[i]));
    }
    cells.sort_unstable();
    cells
}

/// The share of every gene in the background (0: seen in no barcode at all).
fn ambient(m: &Matrix, low: &[usize]) -> Vec<f64> {
    let ng = m.feature_id.len();
    let mut seen = vec![false; ng];
    m.indices.iter().for_each(|&g| seen[g as usize] = true);
    let mut c = vec![0u64; ng];
    for &b in low {
        for k in m.indptr[b]..m.indptr[b + 1] {
            c[m.indices[k] as usize] += m.data[k] as u64;
        }
    }
    let (p0, share) = good_turing(&c);
    let unseen = (0..ng).filter(|&g| seen[g] && c[g] == 0).count();
    let p: Vec<f64> = (0..ng).map(|g| if c[g] > 0 { share[&c[g]] } else if seen[g] { p0 / unseen as f64 } else { 0.0 }).collect();
    let s: f64 = p.iter().sum();
    p.into_iter().map(|x| x / s).collect()
}

/// Simple Good-Turing (Gale & Sampson 1995): the share left to genes not seen, and that of a gene by its count.
fn good_turing(c: &[u64]) -> (f64, std::collections::BTreeMap<u64, f64>) {
    let mut nr: std::collections::BTreeMap<u64, f64> = Default::default();
    c.iter().filter(|&&x| x > 0).for_each(|&x| *nr.entry(x).or_default() += 1.0);
    let v: Vec<(f64, f64)> = nr.iter().map(|(&r, &n)| (r as f64, n)).collect();
    let total: f64 = v.iter().map(|x| x.0 * x.1).sum();
    if v.len() < 2 {
        return (0.0, nr.keys().map(|&r| (r, r as f64 / total.max(1.0))).collect());
    }
    // the counts of counts averaged over the gaps, and a line through their logarithms
    let k = v.len();
    let xy: Vec<(f64, f64)> = (0..k)
        .map(|i| {
            let q = if i == 0 { 0.0 } else { v[i - 1].0 };
            let t = if i + 1 == k { 2.0 * v[i].0 - q } else { v[i + 1].0 };
            (v[i].0.ln(), (2.0 * v[i].1 / (t - q)).ln())
        })
        .collect();
    let (mx, my) = (xy.iter().map(|p| p.0).sum::<f64>() / k as f64, xy.iter().map(|p| p.1).sum::<f64>() / k as f64);
    let slope = xy.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / xy.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>();
    let line = |r: f64| (my + slope * (r.ln() - mx)).exp();
    // the plain estimate while it differs from the line's, the line's from there on
    let mut on_line = false;
    let est: Vec<f64> = v
        .iter()
        .map(|&(r, n)| {
            let y = (r + 1.0) * line(r + 1.0) / line(r);
            if let (false, Some(&up)) = (on_line, nr.get(&(r as u64 + 1))) {
                let x = (r + 1.0) * up / n;
                if (x - y).abs() > 1.96 * ((r + 1.0).powi(2) * up / (n * n) * (1.0 + up / n)).sqrt() {
                    return x;
                }
            }
            on_line = true;
            y
        })
        .collect();
    let p0 = nr.get(&1).copied().unwrap_or(0.0) / total;
    let s: f64 = est.iter().zip(&v).map(|(e, x)| e * x.1).sum();
    (p0, nr.keys().zip(&est).map(|(&r, e)| (r, (1.0 - p0) * e / s)).collect())
}

/// How often draws from `p` are less likely than the barcode's counts, for each barcode of `test`.
fn pvalues(m: &Matrix, test: &[usize], p: &[f64]) -> Vec<f64> {
    let lp: Vec<f64> = p.iter().map(|x| x.ln()).collect();
    // (counts, log likelihood) of the barcodes, by counts; ln n! up to the most counts
    let sum = |b: usize| (m.indptr[b]..m.indptr[b + 1]).map(|k| m.data[k] as usize).sum::<usize>();
    let most = test.iter().map(|&b| sum(b)).max().unwrap_or(0);
    let mut fact = vec![0.0; most + 1];
    (1..=most).for_each(|i| fact[i] = fact[i - 1] + (i as f64).ln());
    let mut obs: Vec<(usize, f64, usize)> = test
        .iter()
        .enumerate()
        .map(|(i, &b)| {
            let r = m.indptr[b]..m.indptr[b + 1];
            let l: f64 = r.map(|k| (m.data[k], m.indices[k] as usize)).map(|(c, g)| c * lp[g] - fact[c as usize]).sum();
            (sum(b), l + fact[sum(b)], i)
        })
        .collect();
    obs.sort_by(|a, b| a.0.cmp(&b.0).then(a.2.cmp(&b.2)));
    let alias = Alias::new(p);
    let less = he_par::fold(
        DRAWS,
        || (vec![0u32; obs.len()], vec![0u32; p.len()], Vec::new()),
        |(less, c, used): &mut (Vec<u32>, Vec<u32>, Vec<usize>), d| {
            // one draw, a count at a time: its likelihood at every number of counts on the way
            let (mut x, mut l, mut n) = (0x9E37_79B9_7F4A_7C15u64.wrapping_mul(d as u64 + 1), 0.0, 0usize);
            for (o, t) in obs.iter().zip(less.iter_mut()) {
                while n < o.0 {
                    let g = alias.draw(&mut x);
                    n += 1;
                    c[g] += 1;
                    if c[g] == 1 {
                        used.push(g);
                    }
                    l += lp[g] + (n as f64 / c[g] as f64).ln();
                }
                *t += (l < o.1) as u32;
            }
            used.drain(..).for_each(|g| c[g] = 0);
        },
        |mut a, b| {
            a.0.iter_mut().zip(b.0).for_each(|(x, y)| *x += y);
            a
        },
    )
    .0;
    let mut out = vec![0.0; test.len()];
    obs.iter().zip(less).for_each(|(o, n)| out[o.2] = (1 + n) as f64 / (1 + DRAWS) as f64);
    out
}

/// Draws from a discrete distribution in constant time (Walker's alias table).
struct Alias {
    keep: Vec<f64>,
    other: Vec<u32>,
}

impl Alias {
    fn new(p: &[f64]) -> Alias {
        let n = p.len();
        let mut keep: Vec<f64> = p.iter().map(|x| x * n as f64).collect();
        let mut other: Vec<u32> = (0..n as u32).collect();
        let (mut small, mut large): (Vec<usize>, Vec<usize>) = (0..n).partition(|&i| keep[i] < 1.0);
        while let (Some(s), Some(&l)) = (small.pop(), large.last()) {
            other[s] = l as u32;
            keep[l] -= 1.0 - keep[s];
            if keep[l] < 1.0 {
                small.push(l);
                large.pop();
            }
        }
        // what rounding leaves over is whole (but a gene without a share is never drawn)
        small.into_iter().chain(large).filter(|&i| p[i] > 0.0).for_each(|i| keep[i] = 1.0);
        Alias { keep, other }
    }
    fn draw(&self, x: &mut u64) -> usize {
        // splitmix64
        let mut next = || {
            *x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = *x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        let i = ((next() as u128 * self.keep.len() as u128) >> 64) as usize;
        if (next() >> 11) as f64 / (1u64 << 53) as f64 <= self.keep[i] && self.keep[i] > 0.0 { i } else { self.other[i] as usize }
    }
}

/// The tests taken at a false discovery rate (Benjamini & Hochberg).
fn discoveries(p: &[f64], rate: f64) -> Vec<usize> {
    let mut by: Vec<usize> = (0..p.len()).collect();
    by.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let n = (0..by.len()).rev().find(|&i| p[by[i]] * p.len() as f64 <= rate * (i + 1) as f64).map_or(0, |i| i + 1);
    by.truncate(n);
    by
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 200 genes; `cells` barcodes of many counts, 100 of 600 counts on the first ten genes, 100 of 600 of the background, and 60,000
    /// of the background with 20 counts.
    fn matrix(cells: usize) -> Matrix {
        let mut m = Matrix { barcodes: vec![], feature_id: (0..200).map(|i| i.to_string()).collect(), feature_name: vec![], feature_type: vec![], indptr: vec![0], indices: vec![], data: vec![] };
        let flat = Alias::new(&[1.0 / 200.0; 200]);
        let mut x = 7u64;
        let mut add = |n: usize, genes: usize| {
            let mut c = [0f64; 200];
            (0..n).for_each(|_| c[flat.draw(&mut x) % genes] += 1.0);
            (0..200).filter(|&g| c[g] > 0.0).for_each(|g| {
                m.indices.push(g as u32);
                m.data.push(c[g]);
            });
            m.indptr.push(m.indices.len());
        };
        (0..cells).for_each(|_| add(8000, 50));
        (0..100).for_each(|_| add(600, 10));
        (0..100).for_each(|_| add(600, 200));
        (0..60_000).for_each(|_| add(20, 200));
        m
    }

    #[test]
    fn small_cells_are_told_from_background() {
        let m = matrix(300);
        let c = call(&m, 300);
        assert!((0..400).all(|b| c.contains(&b)), "every cell, large or small");
        assert!(c.len() <= 403, "background barcodes of the same size: {}", c.len() - 400);
        assert_eq!(c, call(&m, 300));
    }

    #[test]
    fn shares_add_up() {
        let c: Vec<u64> = (0..500u64).map(|i| 300 / (i + 1)).collect();
        let (p0, s) = good_turing(&c);
        let all: f64 = p0 + c.iter().filter(|&&x| x > 0).map(|x| s[x]).sum::<f64>();
        assert!((all - 1.0).abs() < 1e-9 && p0 > 0.0);
    }
}
