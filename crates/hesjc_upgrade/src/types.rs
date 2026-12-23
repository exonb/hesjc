//! The structure of the files before the current version, as far as reading them needs one: a v6 / v7 file opened (its blocks
//! are those of today's tables; its index and header differ).
use hesjc_sjc::Blk;
use std::fs::File;
use std::sync::Arc;

/// An open v6 / v7 file: its version, header and block index.
pub struct OldFile {
    pub v: u8,
    pub f: Arc<File>,
    pub head: Vec<u8>,
    /// splice, exon, fsplice, fexon (+ fpair, fpair_ex: v7 with the pair section)
    pub tables: Vec<Vec<Blk>>,
    pub alleles: Vec<Blk>,
    pub links: Vec<Blk>,
    /// v7: the metadata appended after the header's (offset, length)
    pub meta: Option<(u64, usize)>,
}
