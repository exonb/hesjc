//! The `.sjc` read tables (`hesjc_sjc`), their scan from a BAM (`hesjc_scan`) and the upgrade of older files (`hesjc_upgrade`:
//! `open` / `read` take a file of any version), with the genotype and variant views built on them.
pub mod genotype;
pub mod variants;

pub use hesjc_scan::{allele, bam__pairs, bam__sjc, cached, import, load_cached, load_or_scan, open_cached, open_or_scan, ori_code, samples_fp, scan, scan_need, sjc_path, SCAN_PER_BAM, TABLES_PER_BAM, TABLES_PER_SJC, snp_probe, BcOpts, ScanOpts, SnpOpts, SCAN_VERSION};
pub use hesjc_sjc::*;
pub use hesjc_upgrade::{open, peek, read, upgrade};
