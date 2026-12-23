//! Cell types from a marker panel on raw counts (the CellAssign model of `model`): marker selection, fit, labels, the
//! second level (subtypes) and the output tables.

use crate::model;
use crate::table::{self, q};
use crate::types::*;
use anyhow::{bail, Result};
use he_par::Par;
use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::io::Write;

/// Fit the panel on raw counts (before any normalisation of `c`), then every `subtypes:` TYPE on the cells called TYPE.
pub fn assign(c: &Counts, m: &Markers, o: &AssignOpts, log: &dyn Fn(&str)) -> Result<Assignment> {
    let top = fit_level(c, m, o, log)?;
    log(&format!("assign: {} EM iterations, log-lik {:.2}; {}", top.fit.iters, top.fit.loglik, tally(&top.name)));
    let subs = if m.subtypes.is_empty() { None } else { Some(fit_subtypes(c, m, &top.name, o, log)?) };
    Ok(Assignment { top, subs })
}

/// One level: the model on the panel's genes that the matrix has.
pub fn fit_level(c: &Counts, m: &Markers, o: &AssignOpts, log: &dyn Fn(&str)) -> Result<Level> {
    let gname: HashMap<&str, usize> = c.genes.iter().enumerate().rev().map(|(i, g)| (g.as_str(), i)).collect();
    // marker genes present in the matrix, in first-use order
    let mut genes: Vec<String> = Vec::new();
    let mut col_of: HashMap<usize, usize> = HashMap::new();
    let mut missing: Vec<&str> = Vec::new();
    for g in m.genes.iter().flatten() {
        match gname.get(g.as_str()) {
            Some(&k) => {
                if let Entry::Vacant(e) = col_of.entry(k) {
                    e.insert(genes.len());
                    genes.push(g.clone());
                }
            }
            None if !missing.contains(&g.as_str()) => missing.push(g),
            None => {}
        }
    }
    if !missing.is_empty() {
        log(&format!("markers not in the matrices, dropped: {}", missing.join(" ")));
    }
    let mut types: Vec<String> = Vec::new();
    let mut cols: Vec<Vec<usize>> = Vec::new();
    for (t, gs) in m.types.iter().zip(&m.genes) {
        let mut ms: Vec<usize> = gs.iter().filter_map(|x| gname.get(x.as_str()).map(|k| col_of[k])).collect();
        ms.sort_unstable();
        ms.dedup();
        // an empty list in the file is a baseline type on purpose (over-expresses none of the other lists); a list
        // whose genes are all missing is dropped
        if ms.is_empty() && !gs.is_empty() {
            log(&format!("type {t}: no marker in the matrices, dropped"));
            continue;
        }
        types.push(t.clone());
        cols.push(ms);
    }
    if o.other {
        types.push("Other".into());
        cols.push(Vec::new());
    }
    let (g, nt, nb, n) = (genes.len(), types.len(), c.samples.len(), c.n_cells());
    if g == 0 || nt < 2 {
        bail!("need at least one marker and two types");
    }
    if n == 0 {
        bail!("no cells");
    }
    let mut rho = vec![false; g * nt];
    for (ci, ms) in cols.iter().enumerate() {
        for &k in ms {
            rho[k * nt + ci] = true;
        }
    }
    let mut slot = vec![u32::MAX; c.n_genes()];
    for (&k, &j) in &col_of {
        slot[k] = j as u32;
    }
    let mut y = vec![0f64; n * g];
    he_par::chunks_mut(&mut y, g).enumerate().for_each(|(i, yr)| {
        let (ix, vx) = c.row(i);
        for (&k, &v) in ix.iter().zip(vx) {
            if slot[k as usize] != u32::MAX {
                yr[slot[k as usize] as usize] += v as f64;
            }
        }
    });
    let mean_lib = c.lib.iter().map(|l| l.max(1.0)).sum::<f64>() / n as f64;
    let logs: Vec<f64> = c.lib.iter().map(|l| (l.max(1.0) / mean_lib).ln()).collect();
    log(&format!("assign: {n} cells, {g} marker genes, {nt} types, {nb} samples"));
    let fit = model::fit(&model::Data { y: &y, logs: &logs, batch: &c.batch, n, g, c: nt, nb, rho: &rho }, o, log);
    let best = |gr: &[f64]| gr.iter().enumerate().fold((0, -1.0), |m, (j, &p)| if p > m.1 { (j, p) } else { m });
    let (name, prob) = fit.gamma.chunks(nt).map(best).map(|(b, p)| (if p >= o.min_prob { types[b].clone() } else { "unassigned".into() }, p)).unzip();
    Ok(Level { types, genes, rho, fit, name, prob })
}

/// The subtypes of every type with `min_sub_cells` cells or more. A marker-less "Other" subtype is added unless the
/// panel declares a baseline subtype (empty list) itself: without a baseline, a subtype whose markers are hardly
/// detected anywhere becomes the sink for every cell with little signal.
fn fit_subtypes(c: &Counts, m: &Markers, name: &[String], o: &AssignOpts, log: &dyn Fn(&str)) -> Result<Vec<SubLevel>> {
    let mut out = Vec::new();
    for (parent, sm) in &m.subtypes {
        let rows: Vec<usize> = (0..name.len()).filter(|&i| name[i] == *parent).collect();
        if rows.len() < o.min_sub_cells {
            log(&format!("subtypes of {parent}: {} cells, skipped (fewer than {})", rows.len(), o.min_sub_cells));
            continue;
        }
        log(&format!("subtypes of {parent}:"));
        let other = !sm.genes.iter().any(|g| g.is_empty());
        let level = fit_level(&c.subset(&rows), sm, &AssignOpts { other, ..*o }, log)?;
        log(&format!("  {} EM iterations; {}", level.fit.iters, tally(&level.name)));
        out.push(SubLevel { parent: parent.clone(), rows, level });
    }
    Ok(out)
}

/// "type count, ..." by decreasing count
pub fn tally(name: &[String]) -> String {
    let mut t: HashMap<&str, usize> = HashMap::new();
    for l in name {
        *t.entry(l.as_str()).or_default() += 1;
    }
    let mut v: Vec<_> = t.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    v.iter().map(|(t, k)| format!("{t} {k}")).collect::<Vec<_>>().join(", ")
}

/// The labels of an assignment; `tables`: what `write_assign` returned, if its files were written.
pub fn labels(a: &Assignment, m: &Markers, tables: Vec<LabelTable>) -> Labels {
    let (order, sub_order) = crate::labels::orders(m);
    let subtype = a.subs.as_ref().map(|subs| {
        let mut r = a.top.name.clone();
        for s in subs {
            for (&i, l) in s.rows.iter().zip(&s.level.name) {
                r[i] = format!("{}: {l}", s.parent);
            }
        }
        r
    });
    Labels { name: a.top.name.clone(), prob: Some(a.top.prob.clone()), subtype, order, sub_order, tables }
}

/// `<out>.posterior.csv` (posterior per type, assigned type, max posterior), `<out>.params.csv` (beta, phi, w per sample,
/// delta per type) and, for a panel with subtypes, `<out>.subtypes.csv`.
pub fn write_assign(out: &str, c: &Counts, a: &Assignment) -> Result<Vec<LabelTable>> {
    let t = &a.top;
    let nt = t.types.len();
    let mut w = table::create(&format!("{out}.posterior.csv"))?;
    write!(w, "cell")?;
    for t in &t.types {
        write!(w, ",{}", q(t))?;
    }
    writeln!(w, ",assigned,max_prob")?;
    for (i, id) in c.cells.iter().enumerate() {
        write!(w, "{}", q(id))?;
        for p in &t.fit.gamma[i * nt..(i + 1) * nt] {
            write!(w, ",{p:.4}")?;
        }
        writeln!(w, ",{},{:.4}", q(&t.name[i]), t.prob[i])?;
    }
    w.flush()?;

    let nb = c.samples.len();
    let f = &t.fit;
    let mut w = table::create(&format!("{out}.params.csv"))?;
    write!(w, "gene,beta,phi_base")?;
    for s in &c.samples {
        write!(w, ",{}", q(&format!("w_{s}")))?;
    }
    for k in ["delta", "phi"] {
        for t in &t.types {
            write!(w, ",{}", q(&format!("{k}_{t}")))?;
        }
    }
    writeln!(w)?;
    for (gi, g) in t.genes.iter().enumerate() {
        write!(w, "{},{:.4},{:.4}", q(g), f.beta[gi], f.phi[gi])?;
        for v in &f.w[gi * nb..(gi + 1) * nb] {
            write!(w, ",{v:.4}")?;
        }
        for v in [&f.delta, &f.phi_on] {
            for k in gi * nt..(gi + 1) * nt {
                if t.rho[k] {
                    write!(w, ",{:.4}", v[k])?;
                } else {
                    write!(w, ",NA")?;
                }
            }
        }
        writeln!(w)?;
    }
    w.flush()?;

    if let Some(subs) = &a.subs {
        let mut w = table::create(&format!("{out}.subtypes.csv"))?;
        writeln!(w, "cell,type,subtype,max_prob,posterior")?;
        for s in subs {
            let l = &s.level;
            let nt = l.types.len();
            for (k, &i) in s.rows.iter().enumerate() {
                let post: Vec<String> = l.types.iter().zip(&l.fit.gamma[k * nt..]).map(|(t, p)| format!("{t}={p:.3}")).collect();
                writeln!(w, "{},{},{},{:.4},{}", q(&c.cells[i]), q(&s.parent), q(&l.name[k]), l.prob[k], q(&post.join(";")))?;
            }
        }
        w.flush()?;
    }
    Ok(crate::labels::tables(out, "csv"))
}
