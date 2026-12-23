//! hesjc_cells: what is done with single-cell count matrices, and with nothing else (no BAM, no `.sjc`):
//! * `input`: 10x `.h5`, `.h5ad`, or matrix.mtx / features / barcodes files; `Counts::of` joins the samples;
//! * `assign`: marker-based cell types (CellAssign model, EM fit), the panels in `markers`;
//! * `atlas`: cell types from the mean profiles of a reference atlas;
//! * `cluster`: log-normalisation, variable genes, PCA, kNN, UMAP graph, Leiden, 2-D layouts, genes per cluster;
//!   `write_cluster`: its tables, the self-contained html page and the viewer files;
//! * `deg`: pseudobulk differential expression per cell type.
//!
//! Every program is a pair: a function that computes and one that writes its files. Cell labels reach the tables and
//! the page as one struct (`Labels`), whoever made them. Parallel work runs on the process's pool (`he_par`, its width set by
//! the caller); a seed gives the same result for any width.
pub mod assign;
pub mod atlas;
pub mod cluster;
mod cluster_out;
mod counts;
pub mod deg;
mod deg_out;
mod fold;
pub mod genes;
pub mod graph;
pub mod input;
pub mod knn;
pub mod labels;
pub mod layout;
pub mod leiden;
pub mod markers;
pub mod model;
mod pages;
pub mod pca;
pub mod prep;
mod report;
mod rng;
mod special;
mod table;
pub mod types;
pub mod umap;

pub use assign::{assign, write_assign};
pub use cluster::cluster;
pub use cluster_out::write_cluster;
pub use deg::deg;
pub use deg_out::write_deg;
pub use types::*;
