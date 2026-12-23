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
use anyhow::Result;

/// The only choice of the counting is the library type.
#[derive(Clone, Debug)]
pub struct EvParams {
    pub lib: LibType,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams { lib: LibType::Unstranded }
    }
}

/// The bins of the annotation and the fragments of every sample. DEXSeq counts read pairs: every sample needs its pair section.
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> Result<(Bins, DxCount)> {
    let unpaired: Vec<&str> = sjcs.iter().filter(|s| !s.has_pairs()).map(|s| s.sample.as_str()).collect();
    anyhow::ensure!(unpaired.is_empty(), "DEXSeq counts read pairs, the scans of {} have no pair section: rescan with `hesjc scan --pairs` (or add it: `hesjc scan pairs`)", unpaired.join(", "));
    let bins = jcdb__bins(db, matches!(p.lib, LibType::Unstranded));
    let count = sjcs__dxcount(db, sjcs, &bins, p.lib);
    Ok((bins, count))
}
