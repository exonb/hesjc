//! The types of the splice grid: cuts, the plan they make, the cells between consecutive cuts, and the per-sample counts.
use std::collections::{BTreeMap, HashMap};

/// The junction support that makes a junction's ends cuts: `min_frags` fragments in one sample, in `min_samples` samples
#[derive(Clone, Copy, Debug)]
pub struct Support {
    pub min_frags: f64,
    pub min_samples: usize,
}

/// a study's grid: 3 fragments in each of 2 samples (a junction the study shares)
pub const SUPPORT_STUDY: Support = Support { min_frags: 3.0, min_samples: 2 };
/// one sample is enough: 5 fragments in any sample (a reference of single persons, whose private junctions must become cuts)
pub const SUPPORT_ONE: Support = Support { min_frags: 5.0, min_samples: 1 };
/// crossing anchor (bases on each side, at most that side's cell length). A cut found from junctions alone closer than this to
/// another cut is not taken (annotated cuts always are)
pub const ANCHOR: i64 = 8;
/// trunk: exon cells whose flux is at least this share of the gene's largest (median over samples)
pub const TRUNK_SHARE: f64 = 0.3;
/// a cell's `ann` reads the transcripts whose weakest junction has at least this share of the gene's strongest (junction reads)
pub const USED_SHARE: f64 = 0.05;

/// cut sources (bits): an annotated splice site, a junction end found in the samples, an annotated transcript end (start / end of
/// a transcript or of the gene; no junction there)
pub const SRC_ANN: u8 = 1;
pub const SRC_JUNC: u8 = 2;
pub const SRC_TERM: u8 = 4;
pub const SRC_NAMES: [(u8, &str); 3] = [(SRC_ANN, "ss"), (SRC_JUNC, "junc"), (SRC_TERM, "term")];

/// cell kinds: inside an annotated exon of its gene, bounded by a junction-only cut, else intronic
pub const KINDS: [&str; 3] = ["exon", "novel", "intron"];

/// A cut of a plan (its id = its index in the plan): chromosome, strand, position, sources, the append that added it
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PlanCut {
    pub cid: u32,
    pub sd: u8,
    pub pos: i64,
    pub src: u8,
    pub batch: u32,
}

/// The cuts of one strand of one chromosome: positions ascending, their sources, left / right anchors, cut ids
pub struct Strand {
    pub pos: Vec<i64>,
    pub src: Vec<u8>,
    pub al: Vec<i64>,
    pub ar: Vec<i64>,
    pub id: Vec<usize>,
}

pub type Strands = HashMap<(u32, u8), Strand>;

/// A cell: the stretch between two consecutive cuts inside a gene's span on its strand
#[derive(Clone, Debug)]
pub struct Cell {
    /// index into the plan's gene list (gene_cells)
    pub gene: usize,
    /// cut ids of the two ends
    pub a: usize,
    pub b: usize,
    pub kind: &'static str,
    /// the gene's first / last cell
    pub first: bool,
    pub last: bool,
    /// the other strand is transcribed over the cell (measured in stranded samples, else an annotated exon of the other strand):
    /// an unstranded library's unspliced coverage there is of either strand, so the cell is no row of an unstranded comparison
    pub anti: bool,
}

/// junction reads per (chrom, strand, start, end)
pub type Junc = he_hash::AHashMap<(u32, u8, i64, i64), u32>;

/// per junction inside a gene of the plan on its strand: the samples with the rule's fragments (`Support::min_frags`) and, for an annotated intron, the
/// fragments over all samples (NaN for the others); rows: support or an annotated intron
pub type JuncTab = BTreeMap<(u32, u8, i64, i64), (u32, f64)>;

/// one sample's counts at every cut: (junction reads ending there, starting there, unspliced reads crossing it)
pub type CutCounts = Vec<[u32; 3]>;

/// read-level thinning of a sample: every read kept with probability p, the draw fixed by (seed, read pattern)
pub type Thin = Option<(f64, u64)>;

/// A grid plan over the genes of an annotation: the cuts (ids = indices; the first `n_lib` from a library, ids kept, the study's
/// appended after them), the cuts by strand, the cells and each gene's cell range, and each cell's library parent (empty: no
/// library; None: a gene the library has no cell of).
pub struct Plan {
    pub anchor: i64,
    pub cuts: Vec<PlanCut>,
    pub n_lib: usize,
    /// annotation gene indices of the plan's genes (two exons or more)
    pub genes: Vec<u32>,
    pub strands: Strands,
    pub cells: Vec<Cell>,
    pub gene_cells: Vec<(usize, usize)>,
    pub lib_parent: Vec<Option<u32>>,
}

/// A library's plan as the study's plan builds on it: its cuts in id order and, per library cell in its own order, its two
/// cut ids and the other strand over it (the library measures it in its stranded samples)
pub struct LibPlan {
    pub anchor: i64,
    pub cuts: Vec<PlanCut>,
    pub cells: Vec<(usize, usize, bool)>,
}

/// A cell's description from the annotation and the study's junctions: role in the used transcripts (`cell_ann`), the main
/// transcript's exon number (5' to 3', 0 = none) and that transcript's name
pub struct CellAnn<'a> {
    pub ann: &'static str,
    pub main_exon: usize,
    pub main_tx: &'a str,
}
