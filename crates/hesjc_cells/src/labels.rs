//! Cell labels from a file, and what the tables and the page need to know about labels.

use crate::table;
use crate::types::*;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Labels of `cells` from a table (CSV or TSV) with the columns `cell` (NAME:BARCODE; else the first column) and `assigned` (or
/// `type`), optionally `max_prob`: a `<out>.posterior.csv` of `write_assign`, whose subtypes are read from beside it. A cell
/// that is not in the table is "NA".
pub fn read(path: &Path, cells: &[String]) -> Result<Labels> {
    let mut rd = table::lines(path)?;
    let head = rd.next().with_context(|| format!("{}: empty", path.display()))??;
    let sep = table::sep(&head);
    let hf = table::split(&head, sep);
    let col = |n: &str| hf.iter().position(|x| x == n);
    let id = col("cell").unwrap_or(0);
    let Some(ai) = col("assigned").or(col("type")) else { bail!("{}: no 'assigned' column", path.display()) };
    let pi = col("max_prob");
    let mut m: HashMap<String, (String, f64)> = HashMap::new();
    for l in rd {
        let l = l?;
        let f = table::split(&l, sep);
        if f.len() > ai.max(id) {
            let p = pi.and_then(|k| f.get(k)).and_then(|s| s.parse().ok()).unwrap_or(f64::NAN);
            m.insert(f[id].to_string(), (f[ai].to_string(), p));
        }
    }
    let (name, prob): (Vec<String>, Vec<f64>) = cells.iter().map(|c| m.get(c).cloned().unwrap_or_else(|| ("NA".into(), f64::NAN))).unzip();
    let mut l = Labels { prob: pi.map(|_| prob), name, ..Default::default() };
    let p = path.to_string_lossy();
    match ["csv", "tsv"].iter().find_map(|e| p.strip_suffix(&format!(".posterior.{e}")).map(|b| (b, e))) {
        Some((base, ext)) => {
            l.tables = tables(base, ext);
            if let Some(sub) = read_subtypes(&PathBuf::from(format!("{base}.subtypes.{ext}")))? {
                l.subtype = Some(cells.iter().zip(&l.name).map(|(id, t)| sub.get(id).unwrap_or(t).clone()).collect());
            }
        }
        None => l.tables.push(LabelTable { path: path.into(), name: "labels".into(), desc: "The cell labels as given.".into() }),
    }
    Ok(l)
}

/// cell -> "TYPE: SUBTYPE" of an earlier subtypes table, if there is one.
fn read_subtypes(path: &Path) -> Result<Option<HashMap<String, String>>> {
    if !path.exists() {
        return Ok(None);
    }
    let mut m = HashMap::new();
    let mut sep = None;
    for l in table::lines(path)? {
        let l = l?;
        let Some(s) = sep else {
            sep = Some(table::sep(&l));
            continue;
        };
        let f = table::split(&l, s);
        if f.len() >= 3 {
            m.insert(f[0].to_string(), format!("{}: {}", f[1], f[2]));
        }
    }
    Ok(Some(m))
}

/// The tables of the marker model that exist under a prefix.
pub(crate) fn tables(base: &str, ext: &str) -> Vec<LabelTable> {
    [
        ("posterior", "Marker model: posterior probability of every type per cell, assigned type, max posterior."),
        ("params", "Marker model per marker gene: baseline, dispersions, sample offsets, over-expression per type."),
        ("subtypes", "Marker model, second level: subtype of every cell of a type with `subtypes:`, its posterior and the posterior of each subtype."),
    ]
    .into_iter()
    .map(|(n, d)| LabelTable { path: format!("{base}.{n}.{ext}").into(), name: format!("assign_{n}"), desc: d.into() })
    .filter(|t| t.path.exists())
    .collect()
}

/// Types and subtypes ("TYPE: SUBTYPE", the types without subtypes in their place) in the order of a panel.
pub(crate) fn orders(m: &Markers) -> (Vec<String>, Vec<String>) {
    let mut sub = Vec::new();
    for t in &m.types {
        match m.subtypes.iter().find(|s| s.0 == *t) {
            Some((_, sm)) => {
                sub.extend(sm.types.iter().map(|s| format!("{t}: {s}")));
                sub.extend([format!("{t}: Other"), format!("{t}: unassigned")]);
            }
            None => sub.push(t.clone()),
        }
    }
    (m.types.clone(), sub)
}
