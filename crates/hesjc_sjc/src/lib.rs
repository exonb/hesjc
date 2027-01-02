//! hesjc_sjc: the `.sjc` / `.ssjc` read tables of a sample. Every data structure is in `types`; the other
//! modules are functions over them: the block codecs of the records (`keys`, `alleles`, `links`, `col`), the tables (`tab`),
//! the file (`file`, current version only; `hesjc_upgrade` turns older files into it), the metadata (`meta`), the read policies
//! that select the patterns a view uses (`policy`, `strand`, `regions`) and the barcode split of a `.ssjc` (`ssjc`). The scan
//! of a BAM is `hesjc_scan`.
#![allow(non_snake_case)] // state-transition function names A__B

pub mod alleles;
pub mod barcode;
pub mod col;
pub mod file;
pub mod header;
pub mod index;
pub mod keys;
mod keys_v9;
pub mod links;
pub mod multi;
mod meta;
mod pairs;
pub mod policy;
pub mod regions;
pub mod ssjc;
pub mod strand;
pub mod sweep;
pub mod tab;
#[cfg(test)]
mod tests;
pub mod types;
pub mod window;

pub use col::set_compress;
pub use keys::{merge_runs, merge_tabs};
pub use links::covers;
pub use strand::{guess_lib, lib_of_counts, read_strand, strand_of};
pub use sweep::{sweep, sweep_in};
pub use ssjc::ssjc_path;
pub use types::*;
