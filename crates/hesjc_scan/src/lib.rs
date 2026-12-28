//! hesjc_scan: BAM -> `.sjc`: the one-pass scan of the read tables (`scan`), the allele counts and
//! links of a `snp_fasta` scan (`allele`), the imports of counts made elsewhere (`import`), the base-mismatch probe
//! (`snp_probe`), and the loading of a sample's stored `.sjc` or its scan (`load`). Every data structure is in `types`.
#![allow(non_snake_case)]
pub mod allele;
pub mod import;
pub mod load;
mod pair;
mod record;
pub mod scan;
pub mod snp_probe;
mod tables;
#[cfg(test)]
mod testbam;
pub mod types;

pub use load::{cached, load_cached, load_or_scan, open_cached, open_or_scan, samples_fp, scan_need, sjc_path, SCAN_PER_BAM, TABLES_PER_BAM, TABLES_PER_SJC};
pub use pair::{merge_blocks, union_blocks};
pub use record::ori_code;
pub use scan::{bam__pairs, bam__sjc, SCAN_VERSION};
pub use types::{BcOpts, Genome, ScanOpts, SjcFeed, SnpOpts};
