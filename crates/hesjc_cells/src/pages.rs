//! What the page shows of a clustering: its categories, dot-plot genes and tables, for the self-contained html and the
//! viewer files of `report`.

use crate::cluster_out::Shares;
use crate::labels::orders;
use crate::report::{self, Category, EmbeddedFile, GeneSet, GeneValues, Report, TableRef};
use crate::table::tsv_to_csv;
use crate::types::*;
use anyhow::Result;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

pub(crate) fn write(out: &str, r: &Clustering, labels: Option<(&Labels, &Shares)>, o: &ClusterOut) -> Result<()> {
    let cats = categories(r, labels, o);
    let (dot, sets) = dot_genes(r, o.markers.as_ref());
    let slug = Path::new(out).file_name().map_or_else(|| out.to_string(), |s| s.to_string_lossy().into_owned());
    let tabs = tables(out, labels.map(|l| l.0));
    let lays: Vec<(String, &[f64])> = r.layouts.iter().map(|(k, xy)| (layout_label(k), xy.as_slice())).collect();
    let color_by = if labels.is_some() { "type" } else { "cluster" };
    let rep = Report {
        title: o.title.as_deref().unwrap_or(out),
        slug: &slug,
        note: &r.note,
        ids: &r.counts.cells,
        layouts: &lays,
        cats: &cats,
        dot_genes: &dot,
        sets: &sets,
        color_by,
        dot_rows: color_by,
        qc: Some(&r.qc),
    };
    if o.html {
        let files: Vec<EmbeddedFile> = tabs.iter().map(|t| embedded(t, &slug)).collect::<Result<_>>()?;
        report::write_html(&format!("{out}.html"), &rep, &dot_values(&r.counts, &dot), &files)?;
    }
    if o.view {
        let (names, cols) = gene_columns(&r.counts, &r.ok);
        let expr = report::write_expr(&format!("{out}.expr.bin"), &format!("{slug}.expr.bin"), &names, &cols)?;
        let dir = Path::new(out).parent().unwrap_or(Path::new(""));
        let refs: Vec<TableRef> = tabs
            .iter()
            .map(|t| TableRef {
                file: t.path.file_name().map_or_else(String::new, |s| s.to_string_lossy().into_owned()),
                name: format!("{slug}_{}.csv", t.name),
                desc: t.desc.clone(),
                size: std::fs::metadata(&t.path).map_or(0, |m| m.len()),
            })
            .collect();
        report::write_view(&format!("{out}.view.json.gz"), &rep, &expr, &refs)?;
        std::fs::write(dir.join("viewer.html"), report::viewer_html())?;
    }
    Ok(())
}

/// Display name of a layout key.
fn layout_label(key: &str) -> String {
    match key {
        "umap" => "UMAP".into(),
        "umap-compact" => "UMAP (compact, min_dist 0.1)".into(),
        "tsne" => "t-SNE".into(),
        "fa2" => "ForceAtlas2".into(),
        "pca" => "PCA (PC1 / PC2)".into(),
        k => k.into(),
    }
}

/// sample, group, cluster, then type, subtype and the rare-in-cluster flag when there are labels
fn categories(r: &Clustering, labels: Option<(&Labels, &Shares)>, o: &ClusterOut) -> Vec<Category> {
    let c = &r.counts;
    let plain = |name: &str, levels: Vec<String>, codes: Vec<u32>| Category {
        name: name.into(),
        colors: Some((0..levels.len()).map(report::distinct_color).collect()),
        levels,
        codes,
        flag: false,
    };
    let mut cats = vec![plain("sample", c.samples.clone(), c.batch.iter().map(|&b| b as u32).collect())];
    if !o.groups.is_empty() {
        let gm: HashMap<&str, &str> = o.groups.iter().map(|(s, g)| (s.as_str(), g.as_str())).collect();
        let mut levels: Vec<String> = Vec::new();
        let mut code = Vec::new();
        for s in &c.samples {
            let g = gm.get(s.as_str()).copied().unwrap_or("NA");
            code.push(levels.iter().position(|x| x == g).unwrap_or_else(|| {
                levels.push(g.into());
                levels.len() - 1
            }) as u32);
        }
        cats.push(plain("group", levels, c.batch.iter().map(|&b| code[b]).collect()));
    }
    cats.push(plain("cluster", (0..r.size.len()).map(|k| k.to_string()).collect(), r.cluster.iter().map(|&k| k as u32).collect()));
    if let Some((l, s)) = labels {
        let (mut order, mut sub_order) = o.markers.as_ref().map(orders).unwrap_or_default();
        order.extend_from_slice(&l.order);
        sub_order.extend_from_slice(&l.sub_order);
        cats.push(ordered_category("type", &l.name, &order));
        if let Some(st) = &l.subtype {
            cats.push(ordered_category("subtype", st, &sub_order));
        }
        let pct = o.min_share * 100.0;
        cats.push(Category {
            name: "type share in cluster".into(),
            levels: vec![format!(">= {pct}%"), format!("< {pct}% (rare in its cluster)")],
            codes: s.cell.iter().map(|&s| u32::from(s < o.min_share)).collect(),
            colors: Some(vec!["#4a90d9".into(), "#d0021b".into()]),
            flag: true,
        });
    }
    cats
}

/// Category from labels: levels in `order` first (those present), then the rest with Other / unassigned / NA last.
fn ordered_category(name: &str, labels: &[String], order: &[String]) -> Category {
    let mut rest: HashSet<&str> = labels.iter().map(String::as_str).collect();
    let mut levels: Vec<String> = order.iter().filter(|t| rest.remove(t.as_str())).cloned().collect();
    let tail = |x: &str| x == "Other" || x == "unassigned" || x == "NA" || x.ends_with(": unassigned") || x.ends_with(": Other");
    let mut rest: Vec<String> = rest.into_iter().map(str::to_string).collect();
    rest.sort_by_key(|x| (tail(x), x.clone()));
    levels.extend(rest);
    let pos: HashMap<&str, u32> = levels.iter().enumerate().map(|(i, s)| (s.as_str(), i as u32)).collect();
    let codes = labels.iter().map(|x| pos[x.as_str()]).collect();
    // distinct colours for the named levels in order (neighbours differ), grays for the left-overs
    let mut k = 0;
    let colors = levels
        .iter()
        .map(|s| match s.as_str() {
            x if x == "Other" || x.ends_with(": Other") => "#b0b0b0".to_string(),
            x if tail(x) => "#e0c0c0".to_string(),
            _ => {
                k += 1;
                report::distinct_color(k - 1)
            }
        })
        .collect();
    Category { name: name.into(), levels, codes, colors: Some(colors), flag: false }
}

/// Dot-plot genes and their headers: the panel's genes by type, subtype markers right after their type; without a panel the
/// top three genes of every cluster.
fn dot_genes(r: &Clustering, markers: Option<&Markers>) -> (Vec<String>, Vec<GeneSet>) {
    let c = &r.counts;
    let known: HashSet<&str> = c.genes.iter().map(String::as_str).collect();
    let mut list: Vec<String> = Vec::new();
    let mut sets: Vec<GeneSet> = Vec::new();
    let mut add = |name: String, genes: &mut dyn Iterator<Item = &String>| {
        let start = list.len();
        for g in genes {
            if known.contains(g.as_str()) && !list.contains(g) {
                list.push(g.clone());
            }
        }
        if list.len() > start {
            sets.push(GeneSet { name, start, len: list.len() - start });
        }
    };
    match markers {
        Some(m) => {
            for (t, v) in m.types.iter().zip(&m.genes) {
                add(t.clone(), &mut v.iter());
                if let Some((_, sm)) = m.subtypes.iter().find(|s| s.0 == *t) {
                    for (s, sg) in sm.types.iter().zip(&sm.genes) {
                        add(format!("{t}: {s}"), &mut sg.iter());
                    }
                }
            }
        }
        None => {
            for (k, tk) in r.top.iter().enumerate() {
                add(format!("c{k}"), &mut tk.iter().take(3).map(|x| &c.genes[x.gene]));
            }
        }
    }
    (list, sets)
}

/// Values of the dot-plot genes, dense.
fn dot_values(c: &Counts, dot: &[String]) -> Vec<GeneValues> {
    let gidx: HashMap<&str, usize> = c.genes.iter().enumerate().rev().map(|(i, g)| (g.as_str(), i)).collect();
    let mut slot = vec![usize::MAX; c.n_genes()];
    for (k, g) in dot.iter().enumerate() {
        slot[gidx[g.as_str()]] = k;
    }
    let mut vals = vec![vec![0f32; c.n_cells()]; dot.len()];
    for i in 0..c.n_cells() {
        let (ix, vx) = c.row(i);
        for (&g, &v) in ix.iter().zip(vx) {
            if let Some(x) = vals.get_mut(slot[g as usize]) {
                x[i] = v;
            }
        }
    }
    dot.iter().cloned().zip(vals).map(|(name, vals)| GeneValues { name, vals }).collect()
}

/// The genes `ok` by gene: unique names (a symbol used by two feature ids gets the id appended) and (cell, value) lists.
fn gene_columns(c: &Counts, ok: &[bool]) -> (Vec<String>, Vec<Vec<(u32, f32)>>) {
    let keep: Vec<usize> = (0..c.n_genes()).filter(|&g| ok[g]).collect();
    let mut col_of = vec![usize::MAX; c.n_genes()];
    for (k, &g) in keep.iter().enumerate() {
        col_of[g] = k;
    }
    let mut cols: Vec<Vec<(u32, f32)>> = vec![Vec::new(); keep.len()];
    for i in 0..c.n_cells() {
        let (ix, vx) = c.row(i);
        for (&g, &v) in ix.iter().zip(vx) {
            if let Some(x) = cols.get_mut(col_of[g as usize]) {
                x.push((i as u32, v));
            }
        }
    }
    let mut seen: HashSet<&str> = HashSet::new();
    let names = keep.iter().map(|&g| if seen.insert(&c.genes[g]) { c.genes[g].clone() } else { format!("{} ({})", c.genes[g], c.gene_ids[g]) }).collect();
    (names, cols)
}

/// The tables offered for download: the clustering's, then the labels'.
fn tables(out: &str, labels: Option<&Labels>) -> Vec<LabelTable> {
    let own = |file: &str, name: &str, desc: &str| LabelTable { path: PathBuf::from(format!("{out}.{file}.csv")), name: name.into(), desc: desc.into() };
    let mut v = vec![
        own("cells", "cells", "Per cell: sample, Leiden cluster, coordinates of every layout; with cell types also the assigned type, the cluster's major type and its share."),
        own("clusters", "clusters", "Per cluster: cells per sample, top genes, assigned types."),
        own("markers", "cluster_markers", "Top 20 genes per cluster: mean log expression inside / outside, detection inside / outside."),
    ];
    v.extend(labels.iter().flat_map(|l| l.tables.iter().cloned()));
    v.retain(|t| t.path.exists());
    v
}

fn embedded(t: &LabelTable, slug: &str) -> Result<EmbeddedFile> {
    let text = std::fs::read_to_string(&t.path)?;
    let tsv = t.path.extension().is_some_and(|e| e == "tsv");
    let content = if tsv { tsv_to_csv(&text) } else { text }.into_bytes();
    Ok(EmbeddedFile { name: format!("{slug}_{}.csv", t.name), desc: t.desc.clone(), content })
}
