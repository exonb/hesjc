//! Gene counts from the `.sjc` scans, for the differential expression of `he_deg` (every program of the family counts here):
//! - [`em`]: transcript equivalence-class EM / VBEM (salmon's method): reads on overlapping genes are shared, with the average
//!   transcript length per gene and sample (the length offsets of the GLM);
//! - [`simple`]: featureCounts-like, a fragment on the exons of more than one gene is dropped.
//!
//! - [`cells`]: molecules per gene and barcode of a `.ssjc`, as a 10x matrix; [`calling`]: which barcodes hold cells.
//!
//! The first two take one sample at a time ([`em::sample_tx`], [`simple::sjcs__estcount`] on one scan), so a pipeline can stream the scans
//! from disk and keep only the per-sample gene vectors; [`em_counts`] / [`simple_counts`] put them into a `he_deg::Counts`.
use crate::indexer::jcdb::JcDb;
use he_deg::{Counts, Genes};
use he_hash::StrCol;

pub mod calling;
pub mod cells;
pub mod em;
pub mod run;
pub mod simple;

/// The genes of the annotation as `he_deg` reads them: ids, symbols, chromosomes and the log10 exonic length (union of the exons).
pub fn genes(db: &JcDb) -> Genes {
    let strip = |s: &str| s.trim_matches('"').to_string();
    let n = db.genes.len();
    let (mut id, mut sym, mut chrom) = (StrCol::with_capacity(n, 16 * n), StrCol::with_capacity(n, 8 * n), StrCol::with_capacity(n, 5 * n));
    let mut log_len = Vec::with_capacity(n);
    for g in &db.genes {
        id.push(&strip(&g.id));
        sym.push(&strip(&g.name));
        chrom.push(&g.chrom.to_string());
        let len: i64 = simple::union_exons(&g.exons).iter().map(|e| e.1 - e.0).sum();
        log_len.push((len.max(1) as f64).log10() as f32);
    }
    Genes { id, sym, chrom, log_len }
}

/// The EM counts of the samples (`st` in the order of `samples`): rounded gene counts and the average transcript lengths.
pub fn em_counts(db: &JcDb, ix: &em::TxIndex, samples: &[String], st: &[em::SampleTx]) -> Counts {
    let (cnt, len) = em::gene_level(db, ix, st);
    Counts { genes: genes(db), samples: samples.to_vec(), c: cnt.iter().map(|v| v.round_ties_even().max(0.0) as u32).collect(), len: Some(len.iter().map(|&v| v as f32).collect()) }
}

/// The featureCounts-like counts of the samples (one `EstCount` of one scan per sample, in the order of `samples`).
pub fn simple_counts(db: &JcDb, samples: &[String], est: &[simple::EstCount]) -> Counts {
    let c: Vec<u32> = est.iter().flat_map(|e| e.count.iter().map(|v| v.round_ties_even().max(0.0) as u32)).collect();
    debug_assert_eq!(c.len(), db.genes.len() * samples.len());
    Counts { genes: genes(db), samples: samples.to_vec(), c, len: None }
}
