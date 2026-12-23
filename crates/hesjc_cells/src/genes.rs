//! Top genes per cluster: mean log expression and detection inside v outside.

use crate::fold::{add, block, fold_blocks};
use crate::types::*;

/// Up to `top` genes per cluster by the difference of the mean log expression, among the genes `ok` that `min_pct` of the
/// cluster's cells detect; `c` normalised, `size` the cells per cluster.
pub fn top_genes(c: &Counts, cl: &[usize], size: &[usize], ok: &[bool], top: usize, min_pct: f64) -> Vec<Vec<TopGene>> {
    let (n, ng, nk) = (c.n_cells(), c.n_genes(), size.len());
    let (sum, det) = fold_blocks(
        n,
        block(n, 64),
        &|| (vec![0f64; nk * ng], vec![0u32; nk * ng]),
        &|(s, d): &mut (Vec<f64>, Vec<u32>), i| {
            let o = cl[i] * ng;
            let (ix, vx) = c.row(i);
            for (&g, &v) in ix.iter().zip(vx) {
                s[o + g as usize] += v as f64;
                d[o + g as usize] += 1;
            }
        },
        &|a, b| {
            add(&mut a.0, &b.0);
            add(&mut a.1, &b.1);
        },
    );
    let tsum: Vec<f64> = (0..ng).map(|g| (0..nk).map(|k| sum[k * ng + g]).sum()).collect();
    let tdet: Vec<u32> = (0..ng).map(|g| (0..nk).map(|k| det[k * ng + g]).sum()).collect();
    he_par::map_range(nk, |k| {
        let (ni, no) = (size[k] as f64, (n - size[k]) as f64);
        let out = |x: f64| if no > 0.0 { x / no } else { 0.0 };
        let mut v: Vec<TopGene> = (0..ng)
            .filter(|&g| ok[g])
            .map(|g| {
                let (s, d) = (sum[k * ng + g], det[k * ng + g]);
                let (mean_in, mean_out) = (s / ni, out(tsum[g] - s));
                TopGene { gene: g, mean_in, mean_out, diff: mean_in - mean_out, pct_in: d as f64 / ni, pct_out: out((tdet[g] - d) as f64) }
            })
            .filter(|x| x.pct_in >= min_pct)
            .collect();
        v.sort_by(|x, y| y.diff.total_cmp(&x.diff));
        v.truncate(top);
        v
    })
}
