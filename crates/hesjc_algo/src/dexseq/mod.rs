//! DEXSeq counting bins: the genes of a strand that share exonic bases joined into an aggregate gene, its exons cut into disjoint bins
//! (`dexseq_prepare_annotation.py`), and the fragments of every sample on each bin (`dexseq_count.py`).
pub mod bins;
pub mod count;
pub mod output;

pub use bins::{jcdb__bins, Bins};
pub use count::{dxsamples__dxcount, sjcs__dxcount, sjcs__dxsamples, DxCount, DxSample};
pub use output::export;

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};

#[derive(Clone, Debug)]
pub struct EvParams {
    pub lib: LibType,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams { lib: LibType::Unstranded }
    }
}

/// The paired-end samples whose scan has no pair section (`hesjc scan --pairs`, or added by `hesjc scan pairs`): their mates that do
/// not overlap count one by one, where DEXSeq counts the pair once.
pub fn unpaired<'a>(sjcs: &[&'a Sjc]) -> Vec<&'a str> {
    sjcs.iter().filter(|s| s.paired && !s.has_pairs()).map(|s| s.sample.as_str()).collect()
}

/// The bins of the annotation and the fragments of every sample (read pairs, as far as the scans hold them: `unpaired`).
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> (Bins, DxCount) {
    let bins = jcdb__bins(db, matches!(p.lib, LibType::Unstranded));
    let count = sjcs__dxcount(db, sjcs, &bins, p.lib);
    (bins, count)
}
