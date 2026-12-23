//! hesjc_core: reads and annotation. The read tables of BAM files (`.sjc`, `.ssjc`, `.lsjc`: scan, format,
//! upgrades, imports), the `.jcdb` annotation index, junction matrices, read features and the novel-junction evidence store, with the
//! shared tools and the batch drivers. No splicing algorithm lives here.
#![allow(non_snake_case)]
#![allow(clippy::too_many_arguments)]
pub use hesjc_util::{build_info, geom, util};
pub mod assemble;
pub mod batch;
pub mod check;
pub mod grid;
pub mod gridcheck;
pub mod introns;
pub mod jdepth;
pub mod regions;
pub mod jprior;
pub mod feat;
pub mod genecount;
pub mod indexer;
pub mod jmat;
pub mod locus;
pub mod nsjc_store;
pub mod posmodel;
pub mod proj;
pub mod query;
pub mod reach;
pub mod samlike;
pub mod samples;
pub mod sc;
pub mod settings;
pub mod sql;
