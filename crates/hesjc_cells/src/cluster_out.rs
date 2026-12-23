//! The files of a clustering: cells, clusters and marker tables, the graph, then the pages (`pages`).

use crate::pages;
use crate::table::{self, q};
use crate::types::*;
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::io::Write;

/// How the labels sit in the clusters.
pub(crate) struct Shares {
    /// share of the cell's label in its cluster
    pub cell: Vec<f64>,
    /// labels of every cluster by decreasing count
    pub cluster: Vec<Vec<(String, usize)>>,
}

fn shares(r: &Clustering, name: &[String]) -> Shares {
    let mut cnt: Vec<HashMap<&str, usize>> = vec![HashMap::new(); r.size.len()];
    for (&k, s) in r.cluster.iter().zip(name) {
        *cnt[k].entry(s.as_str()).or_default() += 1;
    }
    Shares {
        cell: r.cluster.iter().zip(name).map(|(&k, s)| cnt[k][s.as_str()] as f64 / r.size[k] as f64).collect(),
        cluster: cnt
            .into_iter()
            .map(|m| {
                let mut v: Vec<(String, usize)> = m.into_iter().map(|(s, x)| (s.to_string(), x)).collect();
                v.sort_by(|x, y| y.1.cmp(&x.1).then(x.0.cmp(&y.0)));
                v
            })
            .collect(),
    }
}

/// `<out>.cells.csv`, `<out>.clusters.csv`, `<out>.markers.csv`, and what `o` asks for.
pub fn write_cluster(out: &str, r: &Clustering, labels: Option<&Labels>, o: &ClusterOut) -> Result<()> {
    let n = r.counts.n_cells();
    if let Some(l) = labels {
        if l.name.len() != n || l.prob.as_ref().is_some_and(|p| p.len() != n) || l.subtype.as_ref().is_some_and(|s| s.len() != n) {
            bail!("labels of {} cells for a clustering of {n}", l.name.len());
        }
    }
    let sh = labels.map(|l| shares(r, &l.name));
    write_markers(out, r)?;
    write_cells(out, r, labels.zip(sh.as_ref()), o.min_share)?;
    write_clusters(out, r, sh.as_ref())?;
    if let (true, Some(e)) = (o.graph, &r.embed) {
        write_graph(out, r, e)?;
    }
    if o.html || o.view {
        pages::write(out, r, labels.zip(sh.as_ref()), o)?;
    }
    Ok(())
}

fn write_markers(out: &str, r: &Clustering) -> Result<()> {
    let mut w = table::create(&format!("{out}.markers.csv"))?;
    writeln!(w, "cluster,rank,gene,mean_in,mean_out,log_diff,pct_in,pct_out")?;
    for (k, v) in r.top.iter().enumerate() {
        for (i, x) in v.iter().enumerate() {
            writeln!(w, "{k},{},{},{:.4},{:.4},{:.4},{:.3},{:.3}", i + 1, q(&r.counts.genes[x.gene]), x.mean_in, x.mean_out, x.diff, x.pct_in, x.pct_out)?;
        }
    }
    Ok(w.flush()?)
}

fn write_cells(out: &str, r: &Clustering, labels: Option<(&Labels, &Shares)>, min_share: f64) -> Result<()> {
    let c = &r.counts;
    let mut w = table::create(&format!("{out}.cells.csv"))?;
    write!(w, "cell,sample,cluster,n_genes,umi,pct_mt")?;
    for (k, _) in &r.layouts {
        write!(w, ",{k}_1,{k}_2")?;
    }
    if let Some((l, _)) = labels {
        write!(w, ",assigned,cluster_major,share_in_cluster,rare_in_cluster")?;
        if l.subtype.is_some() {
            write!(w, ",subtype")?;
        }
        if l.prob.is_some() {
            write!(w, ",max_prob")?;
        }
    }
    writeln!(w)?;
    for i in 0..c.n_cells() {
        let k = r.cluster[i];
        write!(w, "{},{},{k},{},{:.0},{:.2}", q(&c.cells[i]), q(&c.samples[c.batch[i]]), r.qc.genes[i], r.qc.umi[i], r.qc.mt[i])?;
        for (_, xy) in &r.layouts {
            write!(w, ",{:.4},{:.4}", xy[i * 2], xy[i * 2 + 1])?;
        }
        if let Some((l, s)) = labels {
            write!(w, ",{},{},{:.4},{}", q(&l.name[i]), q(&s.cluster[k][0].0), s.cell[i], s.cell[i] < min_share)?;
            if let Some(st) = &l.subtype {
                write!(w, ",{}", q(&st[i]))?;
            }
            match l.prob.as_ref().map(|p| p[i]) {
                Some(p) if p.is_finite() => write!(w, ",{p:.4}")?,
                Some(_) => write!(w, ",NA")?,
                None => {}
            }
        }
        writeln!(w)?;
    }
    Ok(w.flush()?)
}

fn write_clusters(out: &str, r: &Clustering, sh: Option<&Shares>) -> Result<()> {
    let c = &r.counts;
    let (nk, nb) = (r.size.len(), c.samples.len());
    let mut cnt = vec![0usize; nk * nb];
    for (&k, &b) in r.cluster.iter().zip(&c.batch) {
        cnt[k * nb + b] += 1;
    }
    let mut w = table::create(&format!("{out}.clusters.csv"))?;
    write!(w, "cluster,cells")?;
    for s in &c.samples {
        write!(w, ",{}", q(s))?;
    }
    writeln!(w, ",top_genes,assigned_types")?;
    for k in 0..nk {
        write!(w, "{k},{}", r.size[k])?;
        for x in &cnt[k * nb..(k + 1) * nb] {
            write!(w, ",{x}")?;
        }
        let tg: Vec<&str> = r.top[k].iter().take(8).map(|x| c.genes[x.gene].as_str()).collect();
        let at: Vec<String> = sh.map_or(Vec::new(), |s| s.cluster[k].iter().take(6).map(|(s, x)| format!("{s}:{x}")).collect());
        writeln!(w, ",{},{}", q(&tg.join(",")), q(&at.join(",")))?;
    }
    Ok(w.flush()?)
}

fn write_graph(out: &str, r: &Clustering, e: &Embed) -> Result<()> {
    let mut w = table::create(&format!("{out}.graph.csv"))?;
    writeln!(w, "i,j,weight")?;
    for i in 0..e.graph.n {
        for (j, v) in e.graph.edges(i).filter(|x| i < x.0) {
            writeln!(w, "{i},{j},{v:.6}")?;
        }
    }
    w.flush()?;
    let mut w = table::create(&format!("{out}.pcs.csv"))?;
    write!(w, "cell")?;
    for k in 1..=e.pca.k {
        write!(w, ",PC{k}")?;
    }
    writeln!(w)?;
    for (id, s) in r.counts.cells.iter().zip(e.pca.scores.chunks(e.pca.k)) {
        write!(w, "{}", q(id))?;
        for v in s {
            write!(w, ",{v:.5}")?;
        }
        writeln!(w)?;
    }
    Ok(w.flush()?)
}
