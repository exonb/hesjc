//! Weighted cell graph from the kNN lists: UMAP fuzzy simplicial set (McInnes et al. 2018), the graph scanpy calls
//! "connectivities". Per cell, w_ij = exp(-(d_ij - rho_i) / sigma_i) with rho_i the nearest distance and sigma_i set so
//! that the weights sum to log2(k + 1); then the fuzzy union w_ij + w_ji - w_ij w_ji.

use crate::types::{Graph, Knn};

impl Graph {
    pub fn edges(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.indptr[i]..self.indptr[i + 1]).map(move |p| (self.nbr[p] as usize, self.w[p]))
    }

    /// Build from undirected edge triples (each pair once, i != j).
    pub fn from_pairs(n: usize, pairs: &[(u32, u32, f64)]) -> Graph {
        let mut deg = vec![0usize; n];
        for &(i, j, _) in pairs {
            deg[i as usize] += 1;
            deg[j as usize] += 1;
        }
        let mut indptr = vec![0usize; n + 1];
        for i in 0..n {
            indptr[i + 1] = indptr[i] + deg[i];
        }
        let mut fill = indptr[..n].to_vec();
        let mut nbr = vec![0u32; indptr[n]];
        let mut w = vec![0f64; indptr[n]];
        for &(i, j, v) in pairs {
            for (a, b) in [(i, j), (j, i)] {
                let p = fill[a as usize];
                nbr[p] = b;
                w[p] = v;
                fill[a as usize] += 1;
            }
        }
        Graph { n, indptr, nbr, w }
    }
}

pub fn fuzzy_graph(k: &Knn, n: usize) -> Graph {
    let kk = k.k;
    let target = ((kk + 1) as f64).log2();
    let mean_all: f64 = k.dist.iter().map(|&d| d as f64).sum::<f64>() / k.dist.len().max(1) as f64;
    // directed memberships, row i sorted by neighbour index
    let rows: Vec<Vec<(u32, f64)>> = he_par::map_range(n, |i| {
        let d: Vec<f64> = k.dist[i * kk..(i + 1) * kk].iter().map(|&v| v as f64).collect();
        let rho = d.iter().copied().find(|&v| v > 0.0).unwrap_or(0.0);
        let (mut lo, mut hi, mut mid) = (0.0, f64::INFINITY, 1.0);
        for _ in 0..64 {
            let s: f64 = d.iter().map(|&v| if v - rho > 0.0 { (-(v - rho) / mid).exp() } else { 1.0 }).sum();
            if (s - target).abs() < 1e-5 {
                break;
            }
            if s > target {
                hi = mid;
                mid = (lo + hi) / 2.0;
            } else {
                lo = mid;
                mid = if hi.is_infinite() { mid * 2.0 } else { (lo + hi) / 2.0 };
            }
        }
        let mean_i = d.iter().sum::<f64>() / kk as f64;
        let floor = 1e-3 * if rho > 0.0 { mean_i } else { mean_all };
        let sigma = mid.max(floor);
        let mut r: Vec<(u32, f64)> = k.idx[i * kk..(i + 1) * kk]
            .iter()
            .zip(&d)
            .map(|(&j, &v)| (j, if v - rho <= 0.0 { 1.0 } else { (-(v - rho) / sigma).exp() }))
            .collect();
        r.sort_unstable_by_key(|x| x.0);
        r
    });
    let look = |a: usize, b: u32| rows[a].binary_search_by_key(&b, |x| x.0).ok().map(|p| rows[a][p].1);
    let mut pairs: Vec<(u32, u32, f64)> = Vec::with_capacity(n * kk);
    for (i, r) in rows.iter().enumerate() {
        for &(j, a) in r {
            let back = look(j as usize, i as u32);
            // a pair listed both ways is emitted once, from its smaller end
            if back.is_some() && (j as usize) < i {
                continue;
            }
            let b = back.unwrap_or(0.0);
            let v = a + b - a * b;
            if v > 0.0 {
                pairs.push((i as u32, j, v));
            }
        }
    }
    Graph::from_pairs(n, &pairs)
}
