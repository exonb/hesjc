//! The files of `deg`: `<dir>/<type>/{samples,pseudobulk,ds_<dataset>}.csv`, with the blocked model also model.csv and
//! model_notes.txt.

use crate::table::{self, q};
use crate::types::*;
use anyhow::Result;
use std::io::Write;
use std::path::Path;

pub fn write_deg(dir: &Path, r: &DegResult) -> Result<()> {
    for t in &r.types {
        let d = dir.join(file_name(&t.name));
        let at = |f: &str| d.join(f).to_string_lossy().into_owned();
        write_bulk(&at("samples.csv"), &at("pseudobulk.csv"), r, t)?;
        for s in &t.datasets {
            write_dataset(&at(&format!("ds_{}.csv", file_name(&s.dataset))), r, t, s)?;
        }
        if let Some(m) = &t.model {
            write_model(&at("model.csv"), r, t, m)?;
            write_notes(&at("model_notes.txt"), r, t, m)?;
        }
    }
    Ok(())
}

fn num(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.6e}")
    } else {
        "NA".into()
    }
}

fn file_name(t: &str) -> String {
    t.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect()
}

fn write_bulk(samples: &str, bulk: &str, r: &DegResult, t: &TypeDeg) -> Result<()> {
    let mut w = table::create(samples)?;
    writeln!(w, "sample,dataset,stratum,case,cells,umi,used")?;
    for (s, (h, b)) in r.sheet.iter().zip(&t.bulk).enumerate() {
        let umi: f64 = b.counts.iter().sum();
        writeln!(w, "{},{},{},{},{},{umi},{}", q(&h.sample), q(&h.dataset), q(&h.stratum), r.case[s] as u8, b.cells, t.used.contains(&s) as u8)?;
    }
    w.flush()?;
    let mut w = table::create(bulk)?;
    write!(w, "gene_id,gene")?;
    for &s in &t.used {
        write!(w, ",{}", q(&r.sheet[s].sample))?;
    }
    writeln!(w)?;
    for g in 0..r.genes.len() {
        write!(w, "{},{}", q(&r.gene_ids[g]), q(&r.genes[g]))?;
        for &s in &t.used {
            write!(w, ",{}", t.bulk[s].counts[g])?;
        }
        writeln!(w)?;
    }
    Ok(w.flush()?)
}

fn write_dataset(path: &str, r: &DegResult, t: &TypeDeg, d: &DatasetDeg) -> Result<()> {
    let mut ord: Vec<usize> = (0..d.genes.len()).collect();
    if d.tested {
        ord.sort_by(|&x, &y| d.p[x].total_cmp(&d.p[y]));
    } else {
        // without replicates: largest changes among the genes with some expression first
        let key = |i: usize| if d.base[i] >= 5.0 { d.lfc[i].abs() } else { 0.0 };
        ord.sort_by(|&x, &y| key(y).total_cmp(&key(x)));
    }
    let mut w = table::create(path)?;
    writeln!(w, "gene_id,gene,baseMean,norm_ctrl,norm_case,pct_ctrl,pct_case,log2FC,lfcSE,pvalue,padj,top_type,rel_top")?;
    for i in ord {
        let k = d.genes[i];
        write!(w, "{},{},{},{},{},{:.2},{:.2}", q(&r.gene_ids[k]), q(&r.genes[k]), num(d.base[i]), num(d.norm[0][i]), num(d.norm[1][i]), d.pct[0][i], d.pct[1][i])?;
        writeln!(w, ",{},{},{},{},{},{:.4}", num(d.lfc[i]), num(d.se[i]), num(d.p[i]), num(d.padj[i]), q(&r.top_type[k]), t.rel_top[k])?;
    }
    Ok(w.flush()?)
}

fn write_model(path: &str, r: &DegResult, t: &TypeDeg, m: &ModelDeg) -> Result<()> {
    let mut head: Vec<String> = ["gene_id", "gene", "baseMean", "dispersion"].map(String::from).into();
    for s in &m.strata {
        head.extend(["log2FC", "lfcSE", "pvalue", "padj", "agree"].map(|k| format!("{k}_{}", s.name)));
    }
    for s in &m.diffs {
        head.extend(["log2FC", "pvalue", "padj"].map(|k| format!("{k}_{}", s.name)));
    }
    // log2FC of the datasets of the model, each alone
    let mut alone = vec![vec![f64::NAN; r.genes.len()]; m.datasets.len()];
    for (d, v) in t.datasets.iter().zip(&mut alone) {
        head.push(format!("log2FC_{}", d.dataset));
        d.genes.iter().zip(&d.lfc).for_each(|(&g, &l)| v[g] = l);
    }
    head.extend(["top_type", "rel_top"].map(String::from));
    let mut w = table::create(path)?;
    writeln!(w, "{}", head.iter().map(|h| q(h)).collect::<Vec<_>>().join(","))?;
    let minp: Vec<f64> = (0..m.genes.len()).map(|i| m.strata.iter().map(|t| t.p[i]).filter(|v| v.is_finite()).fold(f64::INFINITY, f64::min)).collect();
    let mut ord: Vec<usize> = (0..m.genes.len()).collect();
    ord.sort_by(|&x, &y| minp[x].total_cmp(&minp[y]));
    for i in ord {
        let k = m.genes[i];
        write!(w, "{},{},{},{}", q(&r.gene_ids[k]), q(&r.genes[k]), num(m.base[i]), num(m.dispersion[i]))?;
        for s in &m.strata {
            let [same, tested] = s.agree[i];
            write!(w, ",{},{},{},{},{same}/{tested}/{}", num(s.lfc[i]), num(s.se[i]), num(s.p[i]), num(s.padj[i]), s.datasets)?;
        }
        for s in &m.diffs {
            write!(w, ",{},{},{}", num(s.lfc[i]), num(s.p[i]), num(s.padj[i]))?;
        }
        for v in &alone {
            write!(w, ",{}", num(v[k]))?;
        }
        writeln!(w, ",{},{:.4}", q(&r.top_type[k]), t.rel_top[k])?;
    }
    Ok(w.flush()?)
}

fn write_notes(path: &str, r: &DegResult, t: &TypeDeg, m: &ModelDeg) -> Result<()> {
    let n = m.samples.len();
    let strata: Vec<&str> = m.strata.iter().map(|s| s.name.as_str()).collect();
    let names: Vec<&str> = m.samples.iter().map(|&s| r.sheet[s].sample.as_str()).collect();
    let mut w = table::create(path)?;
    writeln!(w, "{}: {n} samples, {} coefficients, {} residual df; datasets (blocks) {}; case effect per stratum {}", t.name, m.coefs, n - m.coefs, m.datasets.join(" "), strata.join(" "))?;
    writeln!(w, "samples: {}", names.join(" "))?;
    writeln!(w, "genes tested: {}; dispersion trend: {}; prior variance of log dispersions: {:.4}", m.genes.len(), m.trend, m.prior_var)?;
    for n in &m.notes {
        writeln!(w, "note: {n}")?;
    }
    Ok(w.flush()?)
}
