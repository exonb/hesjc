//! Files of a grid library (a folder): `plan.tsv` (cuts in id order), `meta.tsv` (the anchor among its keys), `grids.tsv` (cells;
//! first line `#plan <cuts>`). Only what a study's plan reads of a library; the library itself is built elsewhere.
use super::types::*;
use crate::indexer::jcdb::JcDb;
use anyhow::{anyhow, Result};
use std::io::Write;
use std::path::Path;

/// a cut's sources as written (`ss+junc`, ...)
pub fn src_name(s: u8) -> String {
    SRC_NAMES.iter().filter(|(b, _)| s & b != 0).map(|(_, n)| *n).collect::<Vec<_>>().join("+")
}

pub fn src_parse(s: &str) -> u8 {
    s.split('+')
        .map(|n| match n {
            "ss" | "ann" => SRC_ANN,
            "junc" => SRC_JUNC,
            "term" => SRC_TERM,
            _ => 0,
        })
        .fold(0, |a, b| a | b)
}

/// plan.tsv: cut chrom strand pos source batch, ids in order
pub fn read_plan_cuts(dir: &Path, db: &JcDb) -> Result<Vec<PlanCut>> {
    let mut v = Vec::new();
    for l in std::fs::read_to_string(dir.join("plan.tsv"))?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() >= 6 && f[0].parse::<usize>()? == v.len(), "plan.tsv: cut {} out of order", f[0]);
        let cid = db.chrom_id(f[1]).ok_or_else(|| anyhow!("plan.tsv: chromosome {} not in the annotation", f[1]))?;
        v.push(PlanCut { cid, sd: f[2].as_bytes()[0], pos: f[3].parse()?, src: src_parse(f[4]), batch: f[5].parse()? });
    }
    Ok(v)
}

pub fn write_plan(dir: &Path, db: &JcDb, plan: &[PlanCut]) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(dir.join("plan.tsv"))?);
    writeln!(w, "cut\tchrom\tstrand\tpos\tsource\tbatch")?;
    for (i, c) in plan.iter().enumerate() {
        writeln!(w, "{i}\t{}\t{}\t{}\t{}\t{}", db.chroms[c.cid as usize], c.sd as char, c.pos, src_name(c.src), c.batch)?;
    }
    w.flush()?;
    Ok(())
}

/// The value of `key` in meta.tsv (key value lines)
pub fn meta_value(dir: &Path, key: &str) -> Result<String> {
    let p = dir.join("meta.tsv");
    let t = std::fs::read_to_string(&p).map_err(|e| anyhow!("{}: {e}", p.display()))?;
    t.lines().filter_map(|l| l.split_once('\t')).find(|(k, _)| *k == key).map(|(_, v)| v.to_string()).ok_or_else(|| anyhow!("{}: no {key}", p.display()))
}

/// A library's plan as a study builds on it: anchor, cuts, and per cell of grids.tsv its cut ids and other-strand flag
pub fn read_lib_plan(dir: &Path, db: &JcDb) -> Result<LibPlan> {
    let cuts = read_plan_cuts(dir, db)?;
    let anchor: i64 = meta_value(dir, "anchor")?.parse()?;
    let txt = std::fs::read_to_string(dir.join("grids.tsv"))?;
    let mut it = txt.lines();
    anyhow::ensure!(it.next() == Some(format!("#plan\t{}", cuts.len()).as_str()), "grids.tsv is not of the plan's {} cuts", cuts.len());
    let h: Vec<&str> = it.next().ok_or_else(|| anyhow!("grids.tsv: no header"))?.split('\t').collect();
    let col = |n: &str| h.iter().position(|x| *x == n).ok_or_else(|| anyhow!("grids.tsv: no column {n}"));
    let (ia, ib, ix) = (col("cut_a")?, col("cut_b")?, col("anti")?);
    let cells = it
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Ok((f[ia].parse()?, f[ib].parse()?, f[ix] == "1"))
        })
        .collect::<Result<_>>()?;
    Ok(LibPlan { anchor, cuts, cells })
}
