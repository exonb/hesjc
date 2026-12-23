//! Junction loci and their fragment pattern tables: the counting structure above the `.sjc`.
//!
//! A **locus** is a connected group of junctions that share a splice site (same chromosome and strand; two junctions are linked when
//! they share their left end or their right end, as the clusters of LeafCutter). Its **features** are its junctions and, at every site
//! position, the continuous crossing of that position (`Feature::Cont`: an aligned block reaching `anchor` bases on both sides, the
//! read does not splice there; a retained intron or the inner site of an alternative site is this competitor).
//!
//! The **pattern** of an observation in a locus is the sorted set of the locus features it touches; the **pattern table** of a locus
//! counts every pattern per sample. An observation is a merged mate pair (fragment) or, where the `.sjc` could not merge the mates,
//! a single mate (`ReadPolicy::unique_fragments`); `Pattern::merged` tells which. An observation appears once in each locus it
//! touches, so every view that sorts patterns into classes counts an observation at most once (site units, region units).
//!
//! Beyond the read policy and the junction filter (anchor, intron length), a mild admission of the junctions (`filter`): an annotated
//! junction is a feature on any read, a new one needs its own evidence. Low counts of the units and structure rules are the decision
//! layer's.
use crate::indexer::sjc::ReadPolicy;
use crate::jmat::{JFilter, StrandMode};

mod build;
mod count;
mod cover;
pub mod filter;
mod types;
mod units;

pub use cover::{sjcs__cover, Cover};
pub use count::{offsets, sjcs__loci, sjcs__loci_fixed, sjcs__loci_fixed_in, sjcs__table, table__loci};
pub use types::{Admitted, Binary, Catalog, Class, Feature, JunctionIndex, Locus, LocusParams, LocusSet, Pattern};
pub use units::*;
#[allow(unused_imports)]
use {build::*, count::*, types::*};
pub use filter::{JStat, JunctionFilter, Known};

impl LocusParams {
    pub fn new(lib: crate::indexer::sjc::LibType, anchor: i64) -> LocusParams {
        LocusParams { policy: ReadPolicy::unique_fragments(lib), anchor, min_intron: 20, max_intron: 1_000_000, strand: StrandMode::XsThenAnnot, admit: JunctionFilter::short_reads() }
    }
    pub fn filter(&self) -> JFilter {
        // per read anchor; a block between two junctions of the read (a microexon) is exempt
        JFilter { anchor: self.anchor, anchor_max: false, internal_free: true, min_intron: self.min_intron, max_intron: self.max_intron, strand: self.strand }
    }
}

impl Locus {
    /// feature index of junction k = k; of site position k = juncs.len() + k
    pub fn feature(&self, f: u32) -> Feature {
        let f = f as usize;
        if f < self.juncs.len() {
            let (a, b) = self.juncs[f];
            Feature::Junc(a, b)
        } else {
            Feature::Cont(self.sites[f - self.juncs.len()])
        }
    }
    pub fn n_features(&self) -> usize {
        self.juncs.len() + self.sites.len()
    }
    pub fn junc_index(&self, j: (i64, i64)) -> Option<u32> {
        self.juncs.binary_search(&j).ok().map(|k| k as u32)
    }
    pub fn cont_index(&self, pos: i64) -> Option<u32> {
        self.sites.binary_search(&pos).ok().map(|k| (self.juncs.len() + k) as u32)
    }
}

impl LocusSet {
    /// the junctions of the loci (and the strand flips of the admission), frozen
    pub fn catalog(&self) -> Catalog {
        let mut juncs: Vec<(String, u8, i64, i64)> =
            self.loci.iter().flat_map(|l| l.juncs.iter().map(move |&(a, b)| (self.chroms[l.chrom as usize].clone(), l.strand, a, b))).collect();
        juncs.sort();
        let mut flip: Vec<(String, u8, i64, i64)> = self.flip.iter().map(|&(c, st, a, b)| (self.chroms[c as usize].clone(), st, a, b)).collect();
        flip.sort();
        Catalog { juncs, flip }
    }

    /// whether the admission left this junction out (a junction of no read is not "left out": false)
    pub fn rejected(&self, chrom: &str, strand: u8, j: (i64, i64)) -> bool {
        self.chroms.iter().position(|c| c == chrom).is_some_and(|ci| self.rejected.contains(&(ci as u32, strand, j.0, j.1)))
    }
}

// ------------------------------------------------------------------------------------------------
// views

#[cfg(test)]
mod tests;
