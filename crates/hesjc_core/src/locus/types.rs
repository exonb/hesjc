//! Every data structure of the loci: what they are built and counted with, the loci, their features and patterns, the units
//! read from them.
use super::filter::JunctionFilter;
use crate::indexer::sjc::ReadPolicy;
use crate::jmat::StrandMode;
use he_hash::{AHashMap, AHashSet};

/// What a locus is built and counted with.
#[derive(Clone, Debug)]
pub struct LocusParams {
    /// which patterns of the `.sjc` count (default `ReadPolicy::unique_fragments`)
    pub policy: ReadPolicy,
    /// bases on both sides of a junction or of a crossed site
    pub anchor: i64,
    pub min_intron: i64,
    pub max_intron: i64,
    /// strand of a junction when the library does not give it (unstranded): the XS tag, then the annotation, else '?'
    pub strand: StrandMode,
    /// admission of the junctions (`JunctionFilter::short_reads` by default; without an annotation every junction is a new one with
    /// no known site)
    pub admit: JunctionFilter,
}

/// A feature of a locus.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Feature {
    /// junction (js, je): 0-based half-open intron
    Junc(i64, i64),
    /// a block crosses the site position (an exon-intron boundary: a junction's js or je) with `anchor` bases on both sides
    Cont(i64),
}

/// One pattern of a locus: the features touched (indices into `Locus::features`, sorted) and the observations per sample.
#[derive(Clone, Debug, PartialEq, he_rec::Bin)]
pub struct Pattern {
    pub feats: Vec<u32>,
    /// true: merged mate pairs (fragment level); false: single mates the `.sjc` could not merge
    pub merged: bool,
    /// observations per sample; fractional where an unspliced fragment of an unstranded library is shared between the strands
    /// (`strand_weights`)
    pub counts: Vec<f32>,
    /// sum of the observations' midpoints (genomic, every sample pooled): their mean position is `mid / total` (position bias)
    pub mid: f64,
}

/// A locus: its junctions (sorted), its site positions (sorted, distinct) and its pattern table.
#[derive(Clone, Debug, he_rec::Bin)]
pub struct Locus {
    pub chrom: u32,
    pub strand: u8,
    pub juncs: Vec<(i64, i64)>,
    pub sites: Vec<i64>,
    pub patterns: Vec<Pattern>,
}

/// The loci of a run and their pattern tables.
#[derive(Clone, Debug, Default)]
pub struct LocusSet {
    /// normalised chromosome names (as `JuncMatrix::chroms`)
    pub chroms: Vec<String>,
    pub samples: Vec<String>,
    pub loci: Vec<Locus>,
    /// junctions of the reads, kept, and left out by each rule of `JunctionFilter`
    pub admitted: Admitted,
    /// the junctions the admission left out: (chromosome index into `chroms`, strand, js, je)
    pub rejected: AHashSet<(u32, u8, i64, i64)>,
    /// kept junctions canonical only on the other strand: the reads of the library strand through them are counted on the other
    /// strand (chromosome index, strand of the reads, js, je)
    pub flip: AHashSet<(u32, u8, i64, i64)>,
    /// unstranded library: every sample's gene densities the patterns were counted with (`gene_density`), for the counts that follow
    /// on the same samples (`sjcs__cover`); None when not made here (stranded, a region reading, loaded)
    pub dens: Option<Vec<Vec<(f32, f32)>>>,
}

type J4 = (u32, u8, i64, i64);

/// Stored as its parts: the junction sets as `Vec`s; `dens` is not kept.
impl he_rec::Bin for LocusSet {
    fn put_bin(&self, out: &mut Vec<u8>) {
        he_rec::Bin::put_bin(&(&self.chroms, &self.samples, &self.loci, &self.admitted, &*self.rejected, &*self.flip), out)
    }
}
impl he_rec::FromBin for LocusSet {
    fn get_bin(b: &mut he_rec::BinIn<'_>) -> he_rec::Result<Self> {
        type P = (Vec<String>, Vec<String>, Vec<Locus>, Admitted, std::collections::HashSet<J4, he_hash::Build>, std::collections::HashSet<J4, he_hash::Build>);
        let (chroms, samples, loci, admitted, rejected, flip) = <P as he_rec::FromBin>::get_bin(b)?;
        Ok(LocusSet { chroms, samples, loci, admitted, rejected: rejected.into_iter().collect(), flip: flip.into_iter().collect(), dens: None })
    }
}

/// A frozen junction set (`LocusSet::catalog`): loci counted on it (`sjcs__loci_fixed`) have the same junctions, sites and features
/// whatever samples are counted, one or many, so the counts of a sample do not depend on the samples counted with it. Chromosome
/// names normalised as `chroms`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Catalog {
    /// (chromosome, strand, js, je) of every junction of the loci
    pub juncs: Vec<(String, u8, i64, i64)>,
    /// the junctions whose library-strand reads are counted on the other strand (`LocusSet::flip`)
    pub flip: Vec<(String, u8, i64, i64)>,
}

/// What the admission of the junctions did.
#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct Admitted {
    /// the evidence the admission read: "reads", "reads+annotation", "reads+annotation+genome"
    pub level: crate::util::name::Name,
    pub junctions: usize,
    pub kept: usize,
    /// new junctions canonical on neither strand (with a genome; kept or not)
    pub noncanonical: usize,
    /// junctions canonical only on the other strand (with a genome): their reads are counted on the other strand
    pub restranded: usize,
    /// kept junctions the annotation holds
    pub annotated: usize,
    pub dropped: Vec<(crate::util::name::Name, usize)>,
}

/// Where a feature of the run lives: junction (chrom, strand, js, je) -> (locus, feature); site (chrom, strand) -> sorted (pos, locus,
/// feature).
pub(crate) struct Index {
    pub(crate) junc: AHashMap<(u32, u8, i64, i64), (u32, u32)>,
    pub(crate) sites: AHashMap<(u32, u8), Vec<(i64, u32, u32)>>,
    /// strands present per chromosome (a continuous read without a strand looks at every one)
    pub(crate) strands: AHashMap<u32, Vec<u8>>,
}

/// (locus, sorted features, merged) -> observations of one sample
pub(crate) type Acc = AHashMap<(u32, Vec<u32>, bool), (f32, f64)>;

/// The buffers of the per-read counting of one thread (no allocation per read).
#[derive(Default)]
pub(crate) struct Scratch {
    pub(crate) hits: Vec<(u32, u32)>,
    pub(crate) rows: Vec<u32>,
    pub(crate) strands: Vec<u8>,
    pub(crate) key: (u32, Vec<u32>, bool),
    pub(crate) genes: Vec<u32>,
    pub(crate) w: Vec<f32>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::default();
}

/// `f` on this thread's [`Scratch`] (not re-entered: a read's counting calls no other counting).
pub(crate) fn scratch<R>(f: impl FnOnce(&mut Scratch) -> R) -> R {
    SCRATCH.with(|s| f(&mut s.borrow_mut()))
}

/// One class of a view and its observations per sample.
#[derive(Clone, Debug, PartialEq)]
pub struct Class {
    pub feature: Feature,
    pub counts: Vec<f64>,
}

/// A binary reading of a locus (a region unit): the features that show the inclusion, those that show the exclusion. A pattern with a
/// feature of one side counts for that side, one with both for the inclusion (`both`, reported), one with neither is not counted. With
/// a window, a pattern that also uses a junction inside the window that is of neither side took another way through the region and is
/// not counted (`other`, reported): the consistency rule.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Binary {
    pub inc: Vec<f64>,
    pub exc: Vec<f64>,
    /// observations with features of both sides (counted as inclusion)
    pub both: Vec<f64>,
    /// observations of a side that use another junction inside the window (not counted)
    pub other: Vec<f64>,
    /// mean position (midpoint) of the inclusion and of the exclusion observations, every sample pooled (NaN without any)
    pub pos: (f64, f64),
    /// the sides of the inclusion and of the exclusion (junction ends or crossed borders): the ratio of their effective lengths
    pub sides: (u32, u32),
}

/// Where the junctions of a locus set are: (chromosome name, strand, js, je) -> locus. A junction of an unknown strand is found under
/// '?' and '.' as well.
pub struct JunctionIndex {
    pub(crate) at: AHashMap<(u32, u8, i64, i64), u32>,
    pub(crate) chrom: AHashMap<String, u32>,
    /// (chrom, strand) -> (js, je, locus, feature) sorted by js
    pub(crate) runs: AHashMap<(u32, u8), Vec<(i64, i64, u32, u32)>>,
    /// longest junction
    pub(crate) maxlen: i64,
}
