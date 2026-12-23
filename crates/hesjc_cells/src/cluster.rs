//! Clustering of cells: cell floor, log-normalisation, variable genes per sample, randomized PCA (optionally centred per
//! sample), exact kNN, UMAP fuzzy graph, Leiden, 2-D layouts, top genes per cluster.

use crate::types::*;
use crate::{genes, graph, knn, layout, leiden, pca, prep, table, umap};
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

fn lap(t: &mut Instant, what: &str, log: &dyn Fn(&str)) {
    log(&format!("{what}: {:.2}s", t.elapsed().as_secs_f64()));
    *t = Instant::now();
}

/// Cluster raw counts. Labels made on the raw counts come first, on the cells that stay (`prep::floor` with the same
/// `min_genes`; done again here it changes nothing).
pub fn cluster(c: Counts, o: &ClusterOpts, log: &dyn Fn(&str)) -> Result<Clustering> {
    if let Some(k) = o.layouts.iter().find(|k| !LAYOUTS.contains(&k.as_str())) {
        bail!("unknown layout {k} ({})", LAYOUTS.join(", "));
    }
    if o.layouts.is_empty() {
        bail!("no layout requested");
    }
    let mut t = Instant::now();
    let mut c = prep::floor(c, o.min_genes, log);
    if c.n_cells() < 3 {
        bail!("only {} cells", c.n_cells());
    }
    describe(&c, log);
    let qc = prep::qc(&c);
    prep::normalise(&mut c);
    let mom = prep::moments(&c);
    let ok: Vec<bool> = mom.det.iter().map(|&d| d as usize >= o.min_cells).collect();
    lap(&mut t, "normalise", log);
    let (cluster, layouts, emb) = match &o.reuse {
        Some(p) => {
            let (cl, lay) = load_cells(p, &c.cells)?;
            (cl, lay, None)
        }
        None => {
            let e = embed(&c, &mom, &ok, o, log)?;
            let mut t = Instant::now();
            let cl = leiden::leiden(&e.graph, o.resolution, o.seed, 10);
            log(&format!("Leiden: {} clusters, quality {:.4}", n_clusters(&cl), leiden::quality(&e.graph, &cl, o.resolution)));
            lap(&mut t, "Leiden", log);
            (cl, layouts(&e, o, log), Some(e))
        }
    };
    t = Instant::now();
    let mut size = vec![0usize; n_clusters(&cluster)];
    for &k in &cluster {
        size[k] += 1;
    }
    let top = genes::top_genes(&c, &cluster, &size, &ok, 20, 0.25);
    lap(&mut t, "cluster genes", log);
    let note = format!("{} Leiden clusters (resolution {}), {} PCs, k = {}", size.len(), o.resolution, o.n_pcs, o.k);
    Ok(Clustering { counts: c, qc, ok, cluster, size, layouts, top, embed: emb, note })
}

fn n_clusters(cl: &[usize]) -> usize {
    cl.iter().max().map_or(0, |m| m + 1)
}

/// Cells, median counts and median genes per sample.
fn describe(c: &Counts, log: &dyn Fn(&str)) {
    log(&format!("{} cells, {} genes, {} samples", c.n_cells(), c.n_genes(), c.samples.len()));
    let mut by: Vec<Vec<(f64, usize)>> = vec![Vec::new(); c.samples.len()];
    for i in 0..c.n_cells() {
        by[c.batch[i]].push((c.lib[i], c.detected(i)));
    }
    for (s, mut v) in c.samples.iter().zip(by).filter(|x| !x.1.is_empty()) {
        let h = v.len() / 2;
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let umi = v[h].0;
        v.sort_by_key(|x| x.1);
        log(&format!("  {s}: {} cells, median counts {umi:.0}, median genes {}", v.len(), v[h].1));
    }
}

/// Variable genes, PCA, kNN and graph of normalised counts.
pub fn embed(c: &Counts, m: &Moments, ok: &[bool], o: &ClusterOpts, log: &dyn Fn(&str)) -> Result<Embed> {
    let mut t = Instant::now();
    let hvg = prep::hvg(m, ok, o.n_hvg);
    if hvg.len() < 2 {
        bail!("only {} variable genes", hvg.len());
    }
    let s = prep::scale(m, &hvg, o.batch);
    let p = pca::pca(&pca::Sparse::of(c, &hvg, &s), o.n_pcs, 20, 4, o.seed);
    let tv = s.d.iter().filter(|&&x| x > 0.0).count() as f64;
    let share: Vec<String> = p.var.iter().take(5).map(|v| format!("{:.3}", v / tv)).collect();
    log(&format!("{} variable genes; {} components, variance share of the first five {}", hvg.len(), p.k, share.join(" ")));
    lap(&mut t, "PCA", log);
    let kn = knn::knn(&p.scores, c.n_cells(), p.k, o.k);
    lap(&mut t, "kNN", log);
    let graph = graph::fuzzy_graph(&kn, c.n_cells());
    lap(&mut t, "graph", log);
    Ok(Embed { hvg, pca: p, graph })
}

/// The requested layouts, started from PC1 / PC2.
fn layouts(e: &Embed, o: &ClusterOpts, log: &dyn Fn(&str)) -> Layouts {
    let (g, p) = (&e.graph, &e.pca);
    let mut t = Instant::now();
    let pc: Vec<f64> = p.scores.chunks(p.k).flat_map(|r| [r[0], r[1.min(p.k - 1)]]).collect();
    let epochs = if o.epochs > 0 {
        o.epochs
    } else if g.n <= 10_000 {
        500
    } else {
        200
    };
    let um = |min_dist: f64| umap::layout(g, &pc, &umap::Params { min_dist, spread: 1.0, epochs, negative_rate: 5, seed: o.seed });
    let mut out = Vec::new();
    for key in &o.layouts {
        let xy = match key.as_str() {
            "umap" => um(o.min_dist),
            "umap-compact" => um(0.1),
            "tsne" => layout::tsne(g, &pc, 750),
            "fa2" => layout::fa2(g, &pc, 600),
            _ => pc.clone(),
        };
        lap(&mut t, &format!("layout {key}"), log);
        out.push((key.clone(), xy));
    }
    out
}

/// Cluster and every layout (columns KEY_1, KEY_2) of `cells`, in their order, from an earlier cells table.
fn load_cells(path: &Path, cells: &[String]) -> Result<(Vec<usize>, Layouts)> {
    let at = path.display();
    let mut lines = table::lines(path).context("reuse needs an earlier run")?;
    let head = lines.next().with_context(|| format!("{at}: empty"))??;
    let sep = table::sep(&head);
    let hf = table::split(&head, sep);
    let ci = hf.iter().position(|x| x == "cluster").with_context(|| format!("{at}: no cluster column"))?;
    let pairs: Vec<(String, usize, usize)> = hf
        .iter()
        .enumerate()
        .filter_map(|(k, h)| {
            let key = h.strip_suffix("_1")?;
            let k2 = hf.iter().position(|x| *x == format!("{key}_2"))?;
            Some((key.to_string(), k, k2))
        })
        .collect();
    if pairs.is_empty() {
        bail!("{at}: no layout columns (KEY_1, KEY_2)");
    }
    let mut m: HashMap<String, (usize, Vec<f64>)> = HashMap::new();
    for (k, l) in lines.enumerate() {
        let l = l?;
        let f = table::split(&l, sep);
        if f.len() != hf.len() {
            bail!("{at}: line {} has {} fields", k + 2, f.len());
        }
        let xy = pairs.iter().flat_map(|&(_, a, b)| [a, b]).map(|k| f[k].parse()).collect::<std::result::Result<_, _>>().with_context(|| format!("{at}: line {}", k + 2))?;
        m.insert(f[0].to_string(), (f[ci].parse()?, xy));
    }
    let mut cl = Vec::with_capacity(cells.len());
    let mut lay: Layouts = pairs.iter().map(|p| (p.0.clone(), Vec::with_capacity(cells.len() * 2))).collect();
    for id in cells {
        let (k, xy) = m.get(id).with_context(|| format!("{at}: no cell {id}; reuse needs the same cells"))?;
        cl.push(*k);
        for (l, p) in lay.iter_mut().zip(xy.chunks(2)) {
            l.1.extend_from_slice(p);
        }
    }
    Ok((cl, lay))
}
