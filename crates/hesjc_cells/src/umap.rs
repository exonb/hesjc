//! UMAP layout (McInnes et al. 2018) of the fuzzy graph: gradient steps with edge sampling in proportion to the
//! weights and negative sampling. Each epoch computes every node's move in parallel from the positions at the start
//! of the epoch and applies them together (as GPU implementations do); negative samples come from a hash of
//! (seed, epoch, edge), so a seed gives the same picture for any number of threads. Starts from given coordinates
//! (the first two principal components; umap-learn defaults to a spectral start).

use crate::types::Graph;
use he_gpu::Resident;
use he_par::{par_mut, Par};

pub struct Params {
    pub min_dist: f64,
    pub spread: f64,
    pub epochs: usize,
    pub negative_rate: usize,
    pub seed: u64,
}

/// a, b of the curve 1 / (1 + a d^2b) fitted to the min_dist / spread target (least squares, Gauss-Newton).
pub fn find_ab(spread: f64, min_dist: f64) -> (f64, f64) {
    let xs: Vec<f64> = (1..300).map(|i| i as f64 * spread * 3.0 / 300.0).collect();
    let ys: Vec<f64> = xs.iter().map(|&x| if x < min_dist { 1.0 } else { (-(x - min_dist) / spread).exp() }).collect();
    let (mut a, mut b) = (1.0f64, 1.0f64);
    for _ in 0..200 {
        let (mut jtj, mut jtr) = ([0.0f64; 4], [0.0f64; 2]);
        for (&x, &y) in xs.iter().zip(&ys) {
            let x2b = x.powf(2.0 * b);
            let den = 1.0 + a * x2b;
            let f = 1.0 / den;
            let da = -x2b / (den * den);
            let db = -a * x2b * 2.0 * x.ln() / (den * den);
            let r = y - f;
            jtj[0] += da * da;
            jtj[1] += da * db;
            jtj[3] += db * db;
            jtr[0] += da * r;
            jtr[1] += db * r;
        }
        jtj[2] = jtj[1];
        let det = jtj[0] * jtj[3] - jtj[1] * jtj[2];
        if det.abs() < 1e-300 {
            break;
        }
        let sa = (jtj[3] * jtr[0] - jtj[1] * jtr[1]) / det;
        let sb = (jtj[0] * jtr[1] - jtj[2] * jtr[0]) / det;
        a = (a + sa).max(1e-3);
        b = (b + sb).max(1e-2);
        if sa.abs() < 1e-10 && sb.abs() < 1e-10 {
            break;
        }
    }
    (a, b)
}

/// Hash of a few integers to a uniform u64 (SplitMix64 finaliser).
fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// The move of node i in one epoch: attraction along its fired edges, repulsion from their negative samples (in f32;
/// the GPU and the pool can differ in the last bits of a division, so layouts agree to the eye, not to the bit).
#[he_gpu::kernel(cost = 1 + (indptr[i as usize + 1] - indptr[i as usize]) as u64 * 4, min = 1 << 16)]
fn step(i: Col<u32>, y: Tab<f32>, indptr: Tab<u32>, nbr: Tab<u32>, fire: Tab<u32>, a: f32, b: f32, alpha: f32, seed: u64, epoch: u32, n: u32, out: Out<[f32; 2]>) {
    fn mix(z0: u64) -> u64 {
        let z1 = (z0 ^ (z0 >> 30)) * 0xBF58_476D_1CE4_E5B9u64;
        let z2 = (z1 ^ (z1 >> 27)) * 0x94D0_49BB_1331_11EBu64;
        z2 ^ (z2 >> 31)
    }
    fn clip(v: f32) -> f32 {
        v.clamp(-4.0, 4.0)
    }
    let xi = y[i * 2];
    let yi = y[i * 2 + 1];
    let mut gx = 0.0;
    let mut gy = 0.0;
    for e in indptr[i]..indptr[i + 1] {
        let f = fire[e];
        if f == 0 {
            continue;
        }
        let j = nbr[e];
        let dx = xi - y[j * 2];
        let dy = yi - y[j * 2 + 1];
        let d2 = dx * dx + dy * dy;
        if d2 > 0.0 {
            // umap-learn moves both ends of an edge; here each end moves along its own directed edge, twice
            let c = -2.0 * a * b * d2.powf(b - 1.0) / (a * d2.powf(b) + 1.0);
            gx += 2.0 * clip(c * dx);
            gy += 2.0 * clip(c * dy);
        }
        for s in 0..f - 1 {
            let h = mix(seed ^ (epoch as u64) * 0x9E37_79B9_7F4A_7C15u64 ^ (e as u64) * 0xD6E8_FEB8_6659_FD93u64 ^ (s as u64) * 0xA076_1D64_78BD_642Fu64);
            let k = (((h >> 32) * (n as u64)) >> 32) as u32;
            if k == i {
                continue;
            }
            let dx = xi - y[k * 2];
            let dy = yi - y[k * 2 + 1];
            let d2 = dx * dx + dy * dy;
            if d2 > 0.0 {
                let c = 2.0 * b / ((0.001 + d2) * (a * d2.powf(b) + 1.0));
                gx += clip(c * dx);
                gy += clip(c * dy);
            } else {
                gx += 4.0;
                gy += 4.0;
            }
        }
    }
    // the moves of one epoch are summed before they are applied: cap the total like a single step
    out = [clip(gx) * alpha, clip(gy) * alpha];
}

/// Scale every axis of an n x 2 layout to [0, 10].
pub fn rescale(y: &mut [f64]) {
    let n = y.len() / 2;
    for d in 0..2 {
        let (lo, hi) = (0..n).fold((f64::INFINITY, f64::NEG_INFINITY), |m, i| (m.0.min(y[i * 2 + d]), m.1.max(y[i * 2 + d])));
        let s = if hi > lo { 10.0 / (hi - lo) } else { 1.0 };
        for i in 0..n {
            y[i * 2 + d] = (y[i * 2 + d] - lo) * s;
        }
    }
}

/// `init`: n x 2 start coordinates. Returns n x 2.
pub fn layout(g: &Graph, init: &[f64], p: &Params) -> Vec<f64> {
    let n = g.n;
    let (a, b) = find_ab(p.spread, p.min_dist);
    let ne = p.epochs as f64;
    let wmax = g.w.iter().copied().fold(0.0, f64::max);
    // per directed edge (CSR order of g): sampling period, and its negative-sample period; 0 = never sampled
    let eps: Vec<f64> = g.w.iter().map(|&w| if w >= wmax / ne && w > 0.0 { wmax / w } else { 0.0 }).collect();
    let mut next = eps.clone();
    let mut next_neg: Vec<f64> = eps.iter().map(|e| e / p.negative_rate as f64).collect();
    // per edge and epoch: 0 = not sampled, else 1 + number of negative samples
    let mut fire = vec![0u32; eps.len()];
    let mut y = init.to_vec();
    rescale(&mut y);
    let mut delta = vec![0.0f64; n * 2];
    let nodes: Vec<u32> = (0..n as u32).collect();
    let indptr = Resident::new(g.indptr.iter().map(|&e| e as u32).collect());
    let nbr = Resident::new(g.nbr.clone());
    let seed = mix(p.seed ^ 0x5DEE_CE66_D1CE_4E5B);
    for epoch in 0..p.epochs {
        let alpha = 1.0 - epoch as f64 / ne;
        let ep = epoch as f64;
        par_mut(&mut fire).zip(par_mut(&mut next)).zip(par_mut(&mut next_neg)).zip(&eps).for_each(|(((f, nx), nn), &e)| {
            *f = 0;
            if e > 0.0 && *nx <= ep {
                *nx += e;
                let epn = e / p.negative_rate as f64;
                let k = ((ep - *nn) / epn).max(0.0) as u32;
                *nn += k as f64 * epn;
                *f = 1 + k;
            }
        });
        let yf: Vec<f32> = y.iter().map(|&v| v as f32).collect();
        let dv = step(&nodes, &yf, &indptr, &nbr, &fire, a as f32, b as f32, alpha as f32, seed, epoch as u32, n as u32);
        delta.iter_mut().zip(dv.iter().flatten()).for_each(|(d, &v)| *d = v as f64);
        par_mut(&mut y).zip(&delta).for_each(|(v, d)| *v += d);
    }
    y
}

#[cfg(test)]
mod tests {
    #[test]
    fn ab_matches_umap_learn() {
        // umap-learn: min_dist 0.5, spread 1 -> a 0.583, b 1.334
        let (a, b) = super::find_ab(1.0, 0.5);
        assert!((a - 0.583).abs() < 0.02 && (b - 1.334).abs() < 0.02, "a {a} b {b}");
    }
}
