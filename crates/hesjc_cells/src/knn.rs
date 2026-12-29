//! Exact k nearest neighbours (Euclidean) by brute force: every cell against every cell, one he_gpu item per cell (GPU when
//! there is one, else the pool). Exact and deterministic: candidates are ranked by the expanded squared distance in f32 (the
//! same arithmetic on both targets, ties to the lower index), then the kept ones get their direct distance and are sorted.

use crate::types::Knn;
use he_gpu::Resident;
use he_par::Par;

/// The k cells nearest to cell i by |q|^2 + |r|^2 - 2 q.r (`bd` is working space).
#[he_gpu::kernel(cost = n as u64 * d as u64, min = 1 << 24, cpu = row_cpu)]
fn row(i: Col<u32>, x: Tab<f32>, norm: Tab<f32>, n: u32, d: u32, k: u32, bi: Put<u32, k>, bd: Put<f32, k>) {
    let inf = f32::from_bits(0x7f80_0000);
    for p in 0..k {
        bd[p] = inf;
        bi[p] = 0xffff_ffff;
    }
    let mut worst = inf;
    let qi = i * d;
    for j in 0..n {
        if j != i {
            let rj = j * d;
            let mut dot = 0.0;
            for t in 0..d {
                dot += x[qi + t] * x[rj + t];
            }
            let d2 = (norm[i] + norm[j] - 2.0 * dot).max(0.0);
            if d2 < worst {
                let mut p = k - 1;
                while p > 0 && bd[p - 1] > d2 {
                    bd[p] = bd[p - 1];
                    bi[p] = bi[p - 1];
                    p -= 1;
                }
                bd[p] = d2;
                bi[p] = j;
                worst = bd[k - 1];
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn row_cpu(i: u32, x: &[f32], norm: &[f32], _n: u32, d: u32, k: u32, bi: &mut [u32], bd: &mut [f32]) {
    let (i, d, k) = (i as usize, d as usize, k as usize);
    bd.fill(f32::INFINITY);
    bi.fill(u32::MAX);
    let q = &x[i * d..(i + 1) * d];
    for (j, r) in x.chunks_exact(d).enumerate() {
        if j == i {
            continue;
        }
        let dot: f32 = q.iter().zip(r).map(|(a, b)| a * b).sum();
        let d2 = (norm[i] + norm[j] - 2.0 * dot).max(0.0);
        if d2 < bd[k - 1] {
            let mut p = k - 1;
            while p > 0 && bd[p - 1] > d2 {
                bd[p] = bd[p - 1];
                bi[p] = bi[p - 1];
                p -= 1;
            }
            bd[p] = d2;
            bi[p] = j as u32;
        }
    }
}

pub fn knn(x: &[f64], n: usize, d: usize, k: usize) -> Knn {
    let k = k.min(n.saturating_sub(1)).max(1);
    let xf = Resident::new(x.iter().map(|&v| v as f32).collect());
    let norm: Vec<f32> = xf.chunks(d).map(|r| r.iter().map(|v| v * v).sum()).collect();
    let cells: Vec<u32> = (0..n as u32).collect();
    let (mut idx, _) = row(&cells, &xf, &norm, n as u32, d as u32, k as u32);
    let mut dist = vec![0f32; n * k];
    // the kept distances directly (the expanded form loses precision for close pairs), nearest first
    he_par::chunks_mut(&mut idx, k).zip(he_par::chunks_mut(&mut dist, k)).enumerate().for_each(|(i, (oi, od))| {
        let q = &xf[i * d..(i + 1) * d];
        let bd: Vec<f32> = oi.iter().map(|&j| q.iter().zip(&xf[j as usize * d..(j as usize + 1) * d]).map(|(a, b)| (a - b) * (a - b)).sum::<f32>().sqrt()).collect();
        let mut ord: Vec<usize> = (0..k).collect();
        ord.sort_by(|&a, &b| bd[a].total_cmp(&bd[b]));
        let bi = oi.to_vec();
        for (t, &p) in ord.iter().enumerate() {
            oi[t] = bi[p];
            od[t] = bd[p];
        }
    });
    Knn { k, idx, dist }
}
