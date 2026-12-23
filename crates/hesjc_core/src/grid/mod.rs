//! The splice grid: a gene cut at fixed points (annotated exon ends, gene ends, the ends of the junctions the samples support),
//! per sample the counts at every cut (junction reads ending there, starting there, unspliced reads crossing it) and the cells
//! between consecutive cuts, whose flux is the reads entering plus the reads leaving. A cell's value is set by its two cuts only,
//! so a finer plan leaves the coarser cells' values as they were.
//!
//! The functions take data in memory (annotation, scans, tables) and return data; files of a library are read in `libio`. The
//! statistics on the cells live with the programs that test them.
pub mod cells;
pub mod count;
pub mod libio;
pub mod plan;
pub mod types;

pub use cells::{annotate, cell_ann, gene_used, main_exon, merge_iv, merged_exons, overlaps, plan_cells, trunk_of};
pub use count::{anti_cuts, blocks, cell_flux, count_cuts, count_cuts_w, count_obs, crossed, flux, junction_obs, lib_of, per_frag, thin};
pub use plan::{add_cuts, add_support, extend_plan, plan_genes, plan_on, sample_juncs, strands_of, study_plan, thin_cuts};
pub use types::*;
