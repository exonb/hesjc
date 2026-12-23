//! The variations as a table.
use super::{Kind, LsvPrep};
use crate::indexer::jcdb::JcDb;
use crate::util::table::{Format, Writer};
use anyhow::Result;
use he_rec::dest::Dest;
use std::path::Path;

/// The leading columns of `lsv.csv`; the reads of every sample follow.
#[derive(he_rec::Rec, Clone, Debug, Default)]
pub struct LsvRow {
    /// `gene:s|t:start-end`: the edges that leave (s) or enter (t) this exon (1-based)
    pub lsv_id: String,
    pub gene_id: String,
    pub gene_name: String,
    pub chrom: String,
    pub strand: char,
    /// junction | intron
    pub edge: String,
    /// intron, 0-based half-open
    pub js_0b: i64,
    pub je_0b: i64,
    pub denovo: bool,
}

/// `lsv.csv`: every edge of every variation with its reads in every sample (a retained intron: the mean of its two ends).
pub fn export(dest: &impl Dest, dir: &Path, db: &JcDb, x: &LsvPrep, samples: &[String]) -> Result<()> {
    let mut t = Writer::to::<LsvRow>(dest.table(&dir.join("lsv.csv"), Format::Csv)?, samples)?;
    for l in &x.lsvs {
        let g = &x.genes[l.gene];
        let gene = &db.genes[g.gene as usize];
        let exon = &g.exons[l.exon];
        let id = format!("{}:{}:{}-{}", gene.id_clean(), l.side, exon.s + 1, exon.e);
        for &k in &l.edges {
            let e = &g.edges[k];
            let row = LsvRow {
                lsv_id: id.clone(),
                gene_id: gene.id_clean().to_string(),
                gene_name: gene.name_clean().to_string(),
                chrom: gene.chrom.name().to_string(),
                strand: g.strand as char,
                edge: if e.kind == Kind::Intron { "intron" } else { "junction" }.into(),
                js_0b: e.js,
                je_0b: e.je,
                denovo: !e.annotated,
            };
            t.row_with(&row, &e.reads[..])?;
        }
    }
    t.into_inner()?;
    Ok(())
}
