//! Exact k nearest neighbours (Euclidean) by brute force: every cell against every cell, in parallel. Exact and
//! deterministic; quadratic in the number of cells (about a minute at 100,000 cells and 30 dimensions).

use crate::types::Knn;
use he_par::Par;

pub fn knn(x: &[f64], n: usize, d: usize, k: usize) -> Knn {
    let k = k.min(n.saturating_sub(1)).max(1);
    let xf: Vec<f32> = x.iter().map(|&v| v as f32).collect();
    let norm: Vec<f32> = xf.chunks(d).map(|r| r.iter().map(|v| v * v).sum()).collect();
    let mut idx = vec![0u32; n * k];
    let mut dist = vec![0f32; n * k];
    he_par::chunks_mut(&mut idx, k).zip(he_par::chunks_mut(&mut dist, k)).enumerate().for_each(|(i, (oi, od))| {
        let q = &xf[i * d..(i + 1) * d];
        // sorted ascending top list
        let mut bd = vec![f32::INFINITY; k];
        let mut bi = vec![u32::MAX; k];
        for (j, r) in xf.chunks(d).enumerate() {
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
        // recompute the kept distances directly (the expanded form loses precision for close pairs)
        for (p, &j) in bi.iter().enumerate() {
            let r = &xf[j as usize * d..(j as usize + 1) * d];
            bd[p] = q.iter().zip(r).map(|(a, b)| (a - b) * (a - b)).sum::<f32>().sqrt();
        }
        let mut ord: Vec<usize> = (0..k).collect();
        ord.sort_by(|&a, &b| bd[a].total_cmp(&bd[b]));
        for (t, &p) in ord.iter().enumerate() {
            oi[t] = bi[p];
            od[t] = bd[p];
        }
    });
    Knn { k, idx, dist }
}
