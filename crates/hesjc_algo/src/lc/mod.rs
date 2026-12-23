//! LeafCutter clusters: the junctions of every sample as regtools extracts them, and the introns that share splice sites joined into
//! clusters (`leafcutter_cluster_regtools.py`).
pub mod cluster;
pub mod output;

pub use cluster::{jmat__clusters, Cluster};
pub use output::{export, intron_name, write_jmat, write_numers};

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, ReadPolicy, Sjc};
use crate::jmat::{JFilter, JuncMatrix};

#[derive(Clone, Debug, he_rec::Bin)]
pub struct EvParams {
    // regtools junctions extract
    pub anchor: i64,
    pub min_intron: i64,
    pub max_intron_extract: i64,
    pub with_secondary: bool,
    // leafcutter-cluster
    pub max_intron: i64,
    pub min_cluster_reads: u64,
    pub min_ratio: f64,
    /// fragment-level counts and annotation strand for XS-less reads [R-LC-X3]
    pub corrected: bool,
    pub lib: LibType,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams {
            anchor: 8,
            min_intron: 50,
            max_intron_extract: 500_000,
            with_secondary: true,
            max_intron: 500_000,
            min_cluster_reads: 30,
            min_ratio: 0.001,
            corrected: false,
            lib: LibType::Unstranded,
        }
    }
}

impl EvParams {
    pub fn policy(&self) -> ReadPolicy {
        ReadPolicy::regtools(self.lib, self.with_secondary, self.corrected)
    }
    pub fn filter(&self) -> JFilter {
        JFilter::regtools(self.lib, self.corrected, self.anchor, self.min_intron, self.max_intron_extract)
    }
}

#[derive(he_rec::Bin)]
pub struct LcPrep {
    pub m: JuncMatrix,
    pub clusters: Vec<Cluster>,
}

/// The junction counts of every sample (column = position in `sjcs`) and the clusters of all of them.
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> LcPrep {
    let m = crate::jmat::sjcs__jmat(sjcs, &p.policy(), &p.filter(), Some(db));
    let clusters = jmat__clusters(&m, p);
    LcPrep { m, clusters }
}
