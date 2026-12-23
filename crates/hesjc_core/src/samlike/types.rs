//! The data types of the samtools-like commands.
use crate::query::Locus;

/// Which reads a depth counts
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    /// unique primary alignments, a merged pair of mates once (the rule of `hesjc cov` and `hesjc query`)
    Fragments,
    /// the default filter of `samtools depth` / `coverage`: every mate, multi-mapped ones too; no secondary alignment, no duplicate, no
    /// QC-fail (the last two only where the file recorded the marks)
    Mates,
}

/// The primary alignments stored at mate level, counted by their marks
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub primary: u64,
    pub multi: u64,
    pub duplicate: u64,
    pub nonproper: u64,
    pub mate_unmapped: u64,
    pub mate_other_ref: u64,
}

/// `samtools flagstat` of a sample; None: the file cannot tell
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Flagstat {
    pub records: u64,
    pub primary: u64,
    pub secondary: u64,
    pub supplementary: u64,
    pub mapped: u64,
    pub primary_mapped: u64,
    pub duplicates: Option<u64>,
    pub paired: Option<u64>,
    pub properly_paired: Option<u64>,
    pub both_mates_mapped: Option<u64>,
    pub singletons: Option<u64>,
    pub mate_other_ref: Option<u64>,
    pub multi: u64,
}

/// The places a command looks at
pub struct Area {
    /// as asked for, 0-based half-open
    pub loci: Vec<Locus>,
    /// the references they lie on, in the order of the files
    pub chroms: Vec<Chrom>,
}

pub struct Chrom {
    pub name: String,
    /// its number in each sample (None: the sample does not have it)
    pub refs: Vec<Option<u32>>,
    /// the bases of the places: sorted, apart from each other
    pub win: Vec<(i64, i64)>,
}

/// What one sample shows at one place
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Cover {
    /// reads with an aligned base inside
    pub reads: u64,
    /// positions with depth above 0
    pub covered: u64,
    /// sum of the depth
    pub bases: u64,
}

/// The reads `view` shows
#[derive(Clone, Copy, Debug, Default)]
pub struct Shown {
    /// every mate on its own, not merged pairs
    pub mates: bool,
    /// secondary (spliced ones, no others are stored) and supplementary alignments too
    pub all: bool,
    /// Some(true): only multi-mapped reads, Some(false): only unique ones
    pub multi: Option<bool>,
    pub min_introns: usize,
}
