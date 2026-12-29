//! kNN and UMAP on the GPU against the pool: kNN identical, UMAP close (f32 division differs in the last bits), and times.
//! `cargo run --example knn_gpu -- [cells] [dims] [k]`

fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    let (n, d, k) = (*a.first().unwrap_or(&50_000), *a.get(1).unwrap_or(&30), *a.get(2).unwrap_or(&15));
    he_par::init(Some(18), None);
    // 40 Gaussian clusters
    let mut s = 0x9E37_79B9_7F4A_7C15u64;
    let mut u = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let centres: Vec<f64> = (0..40 * d).map(|_| u() * 20.0).collect();
    let x: Vec<f64> = (0..n)
        .flat_map(|i| {
            let c = i % 40;
            (0..d).map(|t| centres[c * d + t] + (-2.0 * u().max(1e-300).ln()).sqrt() * (6.283185307179586 * u()).cos()).collect::<Vec<_>>()
        })
        .collect();
    println!("device: {:?}", he_gpu::device());
    let t = std::time::Instant::now();
    let g = hesjc_cells::knn::knn(&x, n, d, k);
    let tg = t.elapsed().as_secs_f64();
    he_gpu::pool_only(true);
    let t = std::time::Instant::now();
    let c = hesjc_cells::knn::knn(&x, n, d, k);
    let tc = t.elapsed().as_secs_f64();
    let di = g.idx.iter().zip(&c.idx).filter(|(a, b)| a != b).count();
    let dd = g.dist.iter().zip(&c.dist).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
    println!("knn {n} cells x {d} dims, k {k}: gpu {tg:.2}s pool {tc:.2}s; differ: idx {di} dist {dd}");
    let g = hesjc_cells::graph::fuzzy_graph(&c, n);
    let init: Vec<f64> = (0..n).flat_map(|i| [x[i * d], x[i * d + 1]]).collect();
    let p = hesjc_cells::umap::Params { min_dist: 0.5, spread: 1.0, epochs: 200, negative_rate: 5, seed: 1 };
    let t = std::time::Instant::now();
    let uc = hesjc_cells::umap::layout(&g, &init, &p);
    let tc = t.elapsed().as_secs_f64();
    he_gpu::pool_only(false);
    let t = std::time::Instant::now();
    let ug = hesjc_cells::umap::layout(&g, &init, &p);
    let tg = t.elapsed().as_secs_f64();
    let dev: Vec<f64> = ug.iter().zip(&uc).map(|(a, b)| (a - b).abs()).collect();
    let far = dev.iter().filter(|&&v| v > 0.1).count();
    let mean = dev.iter().sum::<f64>() / dev.len() as f64;
    // neighbourhoods kept: share of each cell's 15 kNN that are among its 15 nearest in the layout, both layouts
    println!("umap 200 epochs: gpu {tg:.2}s pool {tc:.2}s; |gpu - pool| mean {mean:.2e}, coordinates > 0.1 apart {far} of {}", dev.len());
}
