//! The clusters in LeafCutter's count format.
use super::{Cluster, LcPrep};
use crate::jmat::JuncMatrix;
use crate::util::coord::lc_intron;
use anyhow::Result;
use he_rec::dest::{text, Dest, Head};
use crate::util::table::{Format, Writer};
use std::path::Path;

/// leafcutter intron name `chr:A:B:clu_N_strand` (raw chromosome name, as leafcutter writes it).
pub fn intron_name(m: &JuncMatrix, c: &Cluster, j: usize) -> String {
    let jj = &m.juncs[j];
    format!("{}:{}:{}", m.raw_chroms[jj.chrom as usize], lc_intron(jj.js, jj.je), c.label())
}

/// `perind_numers.counts.gz` over all samples (contrast independent): LeafCutter's space separated
/// format, a header of sample names only, then `intron count...` rows.
pub fn write_numers(dest: &impl Dest, path: &Path, m: &JuncMatrix, clusters: &[Cluster]) -> Result<()> {
    let names: Vec<&str> = std::iter::once("intron").chain(m.samples.iter().map(String::as_str)).collect();
    // the header line is the sample names only: the head replaces the column names
    let head = Head::Line(m.samples.join(" "));
    let mut t = Writer::to_names(dest.table(path, text(Format::Space, head))?, &names)?;
    for c in clusters {
        for &j in &c.introns {
            t.row(&(intron_name(m, c, j), m.row(j)))?;
        }
    }
    t.into_inner()?;
    Ok(())
}

/// The key columns of `junctions.csv.gz`; one count column per sample follows.
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct JmatKey {
    pub chrom: String,
    pub strand: char,
    pub js_0b: i64,
    pub je_0b: i64,
}

/// `junctions.csv.gz`: every extracted junction with its per-sample reads (regtools-style counts).
pub fn write_jmat(dest: &impl Dest, path: &Path, m: &JuncMatrix) -> Result<()> {
    let mut t = Writer::to::<JmatKey>(dest.table(path, Format::Csv)?, &m.samples)?;
    for (i, j) in m.juncs.iter().enumerate() {
        let k = JmatKey { chrom: m.chroms[j.chrom as usize].clone(), strand: j.strand as char, js_0b: j.js, je_0b: j.je };
        t.row_with(&k, m.row(i))?;
    }
    t.into_inner()?;
    Ok(())
}

/// `leafcutter_perind_numers.counts.gz`, the counts `leafcutter_ds.R` reads.
pub fn export(dest: &impl Dest, dir: &Path, x: &LcPrep) -> Result<()> {
    write_numers(dest, &dir.join("leafcutter_perind_numers.counts.gz"), &x.m, &x.clusters)
}
