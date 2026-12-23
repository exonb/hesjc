//! Pseudobulk differential expression per cell type, within each dataset and in one model over several datasets.
//!
//! Counts of the cells of a type are summed per sample (one sample = one animal / library). Per dataset, control v case:
//! a negative-binomial GLM Wald test (he_nbglm, the published DESeq2 method) when both groups have two samples or more,
//! otherwise effect sizes only (log2 ratio of the normalised means, share of cells detecting the gene), never a p-value.
//! With `model` only, over datasets: `~ dataset + stratum:case` (one case effect per stratum), the datasets as blocks, the
//! dispersions shared by all samples. Off by default: the dispersions can only come from datasets with replicates, so a
//! dataset with one sample per group borrows the variation of the others, an assumption the data cannot check.
//! Genes missing from any sample's feature list (probe panels) are left out.

use crate::table;
use crate::types::*;
use anyhow::{bail, Context, Result};
use he_nbglm::design::{self, DesignData, DesignTest};
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// Cell calls: a table (CSV or TSV) `cell`, `type` with cell = NAME:BARCODE; with a header, its columns `cell` (or `barcode`)
/// and `type` (or `assigned`, `celltype`, else `cluster`), else the first two columns.
pub fn read_calls(path: &Path) -> Result<HashMap<String, String>> {
    let mut m = HashMap::new();
    let mut sep = None;
    let (mut ci, mut ti) = (0, 1);
    for (k, l) in table::lines(path)?.enumerate() {
        let l = l?;
        let s = *sep.get_or_insert_with(|| table::sep(&l));
        let f = table::split(&l, s);
        if k == 0 {
            if let Some(c) = f.iter().position(|x| x == "cell" || x == "barcode") {
                let t = ["type", "assigned", "celltype", "cluster"].iter().find_map(|n| f.iter().position(|x| x == n));
                (ci, ti) = (c, t.with_context(|| format!("{}: no column type (or assigned)", path.display()))?);
                continue;
            }
        }
        let (Some(c), Some(t)) = (f.get(ci), f.get(ti)) else { bail!("{} line {}: expected cell, type", path.display(), k + 1) };
        m.insert(c.to_string(), t.to_string());
    }
    Ok(m)
}

/// Sample sheet: a table (CSV or TSV) with the header `sample dataset group stratum`.
pub fn read_sheet(path: &Path) -> Result<Vec<SheetRow>> {
    let mut lines = table::lines(path)?;
    let head = lines.next().with_context(|| format!("{}: empty", path.display()))??;
    let sep = table::sep(&head);
    let hf = table::split(&head, sep);
    let col = |n: &str| hf.iter().position(|h| h == n).with_context(|| format!("{}: no column {n}", path.display()));
    let (cs, cd, cg, ct) = (col("sample")?, col("dataset")?, col("group")?, col("stratum")?);
    lines
        .map(|l| {
            let l = l?;
            let f = table::split(&l, sep);
            let get = |i: usize| f.get(i).map(|s| s.to_string()).with_context(|| format!("{}: {l}", path.display()));
            Ok(SheetRow { sample: get(cs)?, dataset: get(cd)?, group: get(cg)?, stratum: get(ct)? })
        })
        .collect()
}

/// Test every type on raw counts. `calls`: type per cell (NAME:BARCODE), other cells are left out; `sheet`: a row for every sample.
pub fn deg(c: &Counts, calls: &HashMap<String, String>, sheet: &[SheetRow], o: &DegOpts, log: &dyn Fn(&str)) -> Result<DegResult> {
    let ns = c.samples.len();
    let sheet: Vec<SheetRow> =
        c.samples.iter().map(|s| sheet.iter().find(|r| r.sample == *s).cloned().with_context(|| format!("sample {s} is not in the sample sheet"))).collect::<Result<_>>()?;
    let case: Vec<bool> = sheet.iter().map(|r| r.group != o.ctrl).collect();
    // genes in every sample's feature list
    let genes: Vec<usize> = (0..c.n_genes()).filter(|&k| c.gene_in[k] as usize == ns).collect();
    let ng = genes.len();
    log(&format!("{} cells, {ng} genes in every sample (of {})", c.n_cells(), c.n_genes()));

    let mut types: Vec<String> = calls.values().cloned().collect::<HashSet<_>>().into_iter().collect();
    types.sort();
    let bulk = pseudobulk(c, calls, &types, &genes);
    // type of highest expression of every gene (pooled CPM), for spotting ambient RNA
    let cpm: Vec<Vec<f64>> = bulk.iter().map(|b| pooled_cpm(b, ng)).collect();
    let real: Vec<usize> = (0..types.len()).filter(|&t| !matches!(types[t].as_str(), "unassigned" | "Other")).collect();
    if real.is_empty() {
        bail!("no cell type among the calls");
    }
    let top: Vec<usize> = (0..ng).map(|g| real[1..].iter().fold(real[0], |a, &t| if cpm[t][g].total_cmp(&cpm[a][g]).is_ge() { t } else { a })).collect();

    let names: Vec<String> = if o.types.is_empty() { real.iter().map(|&t| types[t].clone()).collect() } else { o.types.clone() };
    let mut out = Vec::new();
    for name in names {
        let Some(t) = types.iter().position(|x| *x == name) else {
            log(&format!("{name}: no cells of this type"));
            continue;
        };
        let b = &bulk[t];
        let used: Vec<usize> = (0..ns).filter(|&s| b[s].cells >= o.min_cells).collect();
        let mut datasets: Vec<DatasetDeg> = Vec::new();
        let mut seen: Vec<&str> = Vec::new();
        for &s in &used {
            let d = sheet[s].dataset.as_str();
            if seen.contains(&d) {
                continue;
            }
            seen.push(d);
            let ss: Vec<usize> = used.iter().copied().filter(|&s| sheet[s].dataset == d).collect();
            let cs: Vec<bool> = ss.iter().map(|&s| case[s]).collect();
            if cs.iter().all(|&x| x) || cs.iter().all(|&x| !x) {
                log(&format!("{name} / {d}: only one group has >= {} cells, skipped", o.min_cells));
                continue;
            }
            let r = within(d, &ss.iter().map(|&s| &b[s]).collect::<Vec<_>>(), &cs, o.min_count)?;
            let how = if r.tested { "Wald test" } else { "effect sizes only (a group has one sample)" };
            log(&format!("{name} / {d}: {} v {} samples, {} genes, {how}", r.n[0], r.n[1], r.genes.len()));
            datasets.push(r);
        }
        let model = if o.model { blocked(&name, b, &used, &sheet, &case, &datasets, ng, o.min_count, log)? } else { None };
        let rel_top = (0..ng).map(|g| cpm[t][g] / cpm[top[g]][g]).collect();
        out.push(TypeDeg { name, bulk: b.clone(), used, rel_top, datasets, model });
    }
    Ok(DegResult {
        sheet,
        case,
        gene_ids: genes.iter().map(|&k| c.gene_ids[k].clone()).collect(),
        genes: genes.iter().map(|&k| c.genes[k].clone()).collect(),
        top_type: top.iter().map(|&t| types[t].clone()).collect(),
        types: out,
    })
}

/// Per type and sample, over the genes `genes`.
fn pseudobulk(c: &Counts, calls: &HashMap<String, String>, types: &[String], genes: &[usize]) -> Vec<Vec<Pseudobulk>> {
    let tix: HashMap<&str, usize> = types.iter().enumerate().map(|(i, t)| (t.as_str(), i)).collect();
    let mut local = vec![usize::MAX; c.n_genes()];
    for (i, &k) in genes.iter().enumerate() {
        local[k] = i;
    }
    let zero = Pseudobulk { counts: vec![0.0; genes.len()], det: vec![0; genes.len()], cells: 0 };
    let mut pb = vec![vec![zero; c.samples.len()]; types.len()];
    for i in 0..c.n_cells() {
        let Some(t) = calls.get(&c.cells[i]) else { continue };
        let s = &mut pb[tix[t.as_str()]][c.batch[i]];
        s.cells += 1;
        let (ix, vx) = c.row(i);
        for (&k, &v) in ix.iter().zip(vx) {
            let g = local[k as usize];
            if g != usize::MAX {
                s.counts[g] += v as f64;
                s.det[g] += u32::from(v > 0.0);
            }
        }
    }
    pb
}

fn pooled_cpm(b: &[Pseudobulk], ng: usize) -> Vec<f64> {
    let mut v = vec![0.0; ng];
    b.iter().for_each(|s| crate::fold::add(&mut v, &s.counts));
    let tot = v.iter().sum::<f64>().max(1.0);
    v.iter().map(|x| 1e6 * x / tot).collect()
}

/// Genes whose counts over the samples sum to `min` or more.
fn expressed(pb: &[&Pseudobulk], min: f64) -> Vec<usize> {
    (0..pb[0].counts.len()).filter(|&g| pb.iter().map(|s| s.counts[g]).sum::<f64>() >= min).collect()
}

/// genes x samples column-major matrix of the given samples, the rows `g`
fn matrix(pb: &[&Pseudobulk], g: &[usize]) -> Vec<f64> {
    pb.iter().flat_map(|s| g.iter().map(|&k| s.counts[k])).collect()
}

fn size_factors(c: &[f64], n: usize, m: usize) -> Vec<f64> {
    he_nbglm::size_factors(c, n, m).unwrap_or_else(|_| {
        let tot: Vec<f64> = c.chunks(n.max(1)).map(|s| s.iter().sum::<f64>().max(1.0)).collect();
        let gm = (tot.iter().map(|t| t.ln()).sum::<f64>() / m as f64).exp();
        tot.iter().map(|t| t / gm).collect()
    })
}

/// One dataset, control v case.
fn within(dataset: &str, pb: &[&Pseudobulk], case: &[bool], min_count: f64) -> Result<DatasetDeg> {
    let genes = expressed(pb, min_count);
    let (n, m) = (genes.len(), pb.len());
    let c = matrix(pb, &genes);
    let sf = size_factors(&c, n, m);
    let ns = [false, true].map(|k| case.iter().filter(|&&x| x == k).count());
    let cells = [false, true].map(|k| pb.iter().zip(case).filter(|(_, &x)| x == k).map(|(s, _)| s.cells).sum::<usize>());
    let mut norm = [vec![0.0; n], vec![0.0; n]];
    let mut pct = [vec![0.0; n], vec![0.0; n]];
    for (j, s) in pb.iter().enumerate() {
        let k = case[j] as usize;
        for (i, &gi) in genes.iter().enumerate() {
            norm[k][i] += c[i + n * j] / sf[j] / ns[k] as f64;
            pct[k][i] += 100.0 * s.det[gi] as f64 / cells[k] as f64;
        }
    }
    let na = || vec![f64::NAN; n];
    let mut r = DatasetDeg { dataset: dataset.into(), n: ns, genes, lfc: na(), se: na(), p: na(), padj: na(), base: na(), norm, pct, tested: false };
    if ns[0] >= 2 && ns[1] >= 2 {
        // one-factor fit (he_nbglm::fit / results): a group without counts gets the mean at which no count is the median
        // outcome, as DESeq2; the general design path would give such genes (all zero in one group) far too small p-values
        let d = he_nbglm::Data { counts: c, n, m, group: case.iter().map(|&x| x as usize).collect(), levels: vec!["ctrl".into(), "case".into()], avg_len: None };
        let f = he_nbglm::fit(&d, he_par::width())?;
        let t = he_nbglm::results(&d, &f, 1, 0);
        return Ok(DatasetDeg { lfc: t.lfc, se: t.se, p: t.pvalue, padj: t.padj, base: f.base_mean, tested: true, ..r });
    }
    r.lfc = (0..n).map(|i| ((r.norm[1][i] + 0.5) / (r.norm[0][i] + 0.5)).log2()).collect();
    r.base = (0..n).map(|i| (0..m).map(|j| c[i + n * j] / sf[j]).sum::<f64>() / m as f64).collect();
    Ok(r)
}

/// The blocked model over datasets: intercept, dataset blocks, one case column per stratum. None: too few datasets or samples.
#[allow(clippy::too_many_arguments)]
fn blocked(name: &str, bulk: &[Pseudobulk], used: &[usize], sheet: &[SheetRow], case: &[bool], within: &[DatasetDeg], ng: usize, min_count: f64, log: &dyn Fn(&str)) -> Result<Option<ModelDeg>> {
    let datasets: Vec<String> = within.iter().map(|d| d.dataset.clone()).collect();
    let block = |s: usize| datasets.iter().position(|d| *d == sheet[s].dataset);
    let samples: Vec<usize> = used.iter().copied().filter(|&s| block(s).is_some()).collect();
    let mut strata: Vec<&str> = Vec::new();
    for &s in samples.iter().filter(|&&s| case[s]) {
        if !strata.contains(&sheet[s].stratum.as_str()) {
            strata.push(&sheet[s].stratum);
        }
    }
    let (m, nd) = (samples.len(), datasets.len());
    let p = 1 + nd.saturating_sub(1) + strata.len();
    if nd < 2 || m <= p {
        log(&format!("{name}: model skipped ({nd} datasets, {m} samples for {p} coefficients)"));
        return Ok(None);
    }
    let mut x = vec![0.0; m * p];
    for (j, &s) in samples.iter().enumerate() {
        x[j] = 1.0;
        if let Some(d) = block(s).filter(|&d| d > 0) {
            x[j + m * d] = 1.0;
        }
        if let (true, Some(k)) = (case[s], strata.iter().position(|z| *z == sheet[s].stratum)) {
            x[j + m * (nd + k)] = 1.0;
        }
    }
    let pb: Vec<&Pseudobulk> = samples.iter().map(|&s| &bulk[s]).collect();
    let genes = expressed(&pb, min_count);
    let f = design::fit_design(&DesignData { counts: matrix(&pb, &genes), n: genes.len(), m, x, p, avg_len: None, norm_factors: None }, he_par::width())?;
    let unit = |k: usize| (0..p).map(|q| (q == k) as u8 as f64).collect::<Vec<_>>();
    let contrast = |name: String, t: DesignTest| Contrast { name, lfc: t.lfc, se: t.se, p: t.pvalue, padj: t.padj, agree: Vec::new(), datasets: 0 };
    // log2FC of every dataset alone, by gene
    let alone: Vec<Vec<f64>> = within
        .iter()
        .map(|d| {
            let mut v = vec![f64::NAN; ng];
            d.genes.iter().zip(&d.lfc).for_each(|(&g, &l)| v[g] = l);
            v
        })
        .collect();
    let by_stratum = strata.iter().enumerate().map(|(k, z)| {
        let mut t = contrast(z.to_string(), design::wald(&f, m, &unit(nd + k)));
        let ds: Vec<&Vec<f64>> = (0..nd).filter(|&d| samples.iter().any(|&s| block(s) == Some(d) && sheet[s].stratum == *z)).map(|d| &alone[d]).collect();
        t.datasets = ds.len();
        t.agree = genes
            .iter()
            .zip(&t.lfc)
            .map(|(&g, l)| {
                let own = || ds.iter().map(|d| d[g]).filter(|v| v.is_finite());
                [own().filter(|v| v.signum() == l.signum()).count(), own().count()]
            })
            .collect();
        t
    });
    let diffs = (1..strata.len()).map(|k| {
        let mut c = unit(nd + k);
        c[nd] = -1.0;
        contrast(format!("{}_minus_{}", strata[k], strata[0]), design::wald(&f, m, &c))
    });
    let r = ModelDeg {
        strata: by_stratum.collect(),
        diffs: diffs.collect(),
        coefs: p,
        base: f.base_mean.clone(),
        dispersion: f.dispersion.clone(),
        trend: f.trend.clone(),
        prior_var: f.prior_var,
        notes: f.notes.clone(),
        samples,
        datasets,
        genes,
    };
    log(&format!("{name}: model {m} samples, {} residual df, {} genes", m - p, r.genes.len()));
    Ok(Some(r))
}
