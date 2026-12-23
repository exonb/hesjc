//! Data types: the count matrix, the options and the results of each program.

use std::path::PathBuf;

/// Counts of several samples as one cell x gene CSR matrix (gene-expression features only; genes are matched across
/// samples by feature id).
#[derive(Clone, Debug, Default)]
pub struct Counts {
    /// gene symbols (output) and feature ids (identity across samples)
    pub genes: Vec<String>,
    pub gene_ids: Vec<String>,
    /// number of samples whose feature list holds the gene (a gene missing from a probe panel is not a zero count)
    pub gene_in: Vec<u32>,
    /// NAME:BARCODE per cell, sample index per cell, sample names
    pub cells: Vec<String>,
    pub batch: Vec<usize>,
    pub samples: Vec<String>,
    /// library size per cell (all gene-expression counts)
    pub lib: Vec<f64>,
    /// cell i holds entries indptr[i]..indptr[i+1], sorted by gene
    pub indptr: Vec<usize>,
    pub idx: Vec<u32>,
    pub val: Vec<f32>,
}

/// QC per cell on the raw counts.
#[derive(Clone, Debug, Default)]
pub struct Qc {
    /// detected genes, UMIs, mitochondrial %
    pub genes: Vec<u32>,
    pub umi: Vec<f64>,
    pub mt: Vec<f64>,
}

/// Types and their marker genes, in file order; optional subtypes of some types (second level, fitted only on the
/// cells of that type).
#[derive(Clone, Debug, Default)]
pub struct Markers {
    pub types: Vec<String>,
    pub genes: Vec<Vec<String>>,
    pub subtypes: Vec<(String, Markers)>,
}

/// Cell labels, one per cell of the matrix, whoever made them (the marker model, a file, a reference atlas).
#[derive(Clone, Debug, Default)]
pub struct Labels {
    /// type per cell ("unassigned": undecided, "NA": not labelled, "Other": none of the known types)
    pub name: Vec<String>,
    /// probability (confidence) of `name` per cell, NaN where unknown
    pub prob: Option<Vec<f64>>,
    /// "TYPE: SUBTYPE" per cell; the type alone where it has no subtypes
    pub subtype: Option<Vec<String>>,
    /// types / subtypes in the order to show them (those not listed follow by name); a marker panel's order goes first
    pub order: Vec<String>,
    pub sub_order: Vec<String>,
    /// tables about the labels, offered for download in the page
    pub tables: Vec<LabelTable>,
}

/// A table (CSV, or an earlier TSV) that belongs to the labels.
#[derive(Clone, Debug)]
pub struct LabelTable {
    pub path: PathBuf,
    /// short name for the downloaded file, one line of description
    pub name: String,
    pub desc: String,
}

// ---------- assign

#[derive(Clone, Copy, Debug)]
pub struct AssignOpts {
    /// smallest log over-expression of a marker in its type
    pub min_delta: f64,
    /// below this posterior a cell is "unassigned"
    pub min_prob: f64,
    pub max_iter: usize,
    /// stop when the relative change of the log-likelihood falls below this ...
    pub tol: f64,
    /// ... or when no cell's posterior moves by more than this
    pub gamma_tol: f64,
    /// add the marker-less "Other" type
    pub other: bool,
    /// subtypes of a type are fitted when it has this many cells or more
    pub min_sub_cells: usize,
}

impl Default for AssignOpts {
    fn default() -> Self {
        AssignOpts { min_delta: 2.0, min_prob: 0.5, max_iter: 300, tol: 1e-7, gamma_tol: 1e-4, other: true, min_sub_cells: 20 }
    }
}

/// Fitted parameters of the marker model (g genes, c types, nb samples).
#[derive(Clone, Debug)]
pub struct Fit {
    pub beta: Vec<f64>,
    /// genes x samples (column 0 = 0)
    pub w: Vec<f64>,
    /// genes x types (meaningful where rho)
    pub delta: Vec<f64>,
    /// dispersion of the baseline state, per gene
    pub phi: Vec<f64>,
    /// dispersion of the over-expressed state, genes x types (meaningful where rho)
    pub phi_on: Vec<f64>,
    pub log_pi: Vec<f64>,
    /// posterior, cells x types
    pub gamma: Vec<f64>,
    pub loglik: f64,
    pub iters: usize,
}

/// One fit of the marker model: the types of the panel, or the subtypes of one type.
#[derive(Clone, Debug)]
pub struct Level {
    /// types of the fit (types without a marker in the matrix dropped, "Other" last if added)
    pub types: Vec<String>,
    /// marker genes of the fit
    pub genes: Vec<String>,
    /// marker matrix, genes x types
    pub rho: Vec<bool>,
    pub fit: Fit,
    /// assigned type per cell ("unassigned" below min_prob) and its posterior
    pub name: Vec<String>,
    pub prob: Vec<f64>,
}

/// Second level: the subtypes of one type, fitted on the cells assigned to it.
#[derive(Clone, Debug)]
pub struct SubLevel {
    pub parent: String,
    /// rows (cells) of the full matrix
    pub rows: Vec<usize>,
    pub level: Level,
}

#[derive(Clone, Debug)]
pub struct Assignment {
    pub top: Level,
    /// None: the panel has no subtypes; types with too few cells are not in the list
    pub subs: Option<Vec<SubLevel>>,
}

// ---------- cluster

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Batch {
    /// one global mean per gene
    #[default]
    None,
    /// centre (and scale) every gene within each sample before PCA
    Center,
}

#[derive(Clone, Debug)]
pub struct ClusterOpts {
    pub n_hvg: usize,
    pub n_pcs: usize,
    /// neighbours per cell (self not counted)
    pub k: usize,
    pub resolution: f64,
    pub batch: Batch,
    /// genes detected in fewer cells are left out
    pub min_cells: usize,
    /// cells with fewer detected genes are left out before anything else (empty droplets)
    pub min_genes: usize,
    /// of the `umap` layout
    pub min_dist: f64,
    /// UMAP epochs (0: 500 up to 10,000 cells, else 200)
    pub epochs: usize,
    pub seed: u64,
    /// 2-D layouts, the first is the default view: umap, umap-compact (min_dist 0.1), tsne, fa2 (ForceAtlas2), pca
    pub layouts: Vec<String>,
    /// take clusters and layouts from an earlier `<out>.cells.csv` (same cells) instead of computing them
    pub reuse: Option<PathBuf>,
}

impl Default for ClusterOpts {
    fn default() -> Self {
        ClusterOpts {
            n_hvg: 3000,
            n_pcs: 30,
            k: 14,
            resolution: 0.6,
            batch: Batch::None,
            min_cells: 3,
            min_genes: 200,
            min_dist: 0.5,
            epochs: 0,
            seed: 0,
            layouts: LAYOUTS.iter().map(|s| s.to_string()).collect(),
            reuse: None,
        }
    }
}

/// Every 2-D layout, in the default order.
pub const LAYOUTS: [&str; 5] = ["umap", "umap-compact", "tsne", "fa2", "pca"];

/// 2-D layouts: key (as in `ClusterOpts::layouts` and the columns KEY_1, KEY_2 of the cells table), n x 2 coordinates.
pub type Layouts = Vec<(String, Vec<f64>)>;

/// Sums of the log expression per sample and gene (b * genes + g), and the cells detecting each gene.
pub struct Moments {
    pub sum: Vec<f64>,
    pub sq: Vec<f64>,
    pub det: Vec<u32>,
    /// cells per sample
    pub cells: Vec<f64>,
}

/// Centring and scaling of the selected genes.
pub struct Scale {
    /// mean per (sample, selected gene): mu[b * h + j]
    pub mu: Vec<f64>,
    /// 1 / standard deviation per selected gene (0: constant)
    pub d: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct Pca {
    /// n x k row-major cell scores
    pub scores: Vec<f64>,
    pub k: usize,
    /// variance of each component (per cell, n - 1 denominator)
    pub var: Vec<f64>,
}

pub struct Knn {
    pub k: usize,
    /// n x k neighbour indices (self excluded), nearest first
    pub idx: Vec<u32>,
    /// n x k distances
    pub dist: Vec<f32>,
}

/// Symmetric weighted graph without self-loops, adjacency lists in CSR form.
#[derive(Clone, Debug)]
pub struct Graph {
    pub n: usize,
    pub indptr: Vec<usize>,
    pub nbr: Vec<u32>,
    pub w: Vec<f64>,
}

/// The space the cells were clustered in.
#[derive(Clone, Debug)]
pub struct Embed {
    /// variable genes, in gene order
    pub hvg: Vec<usize>,
    pub pca: Pca,
    pub graph: Graph,
}

/// A gene of a cluster: mean log expression and share of cells detecting it, inside and outside.
#[derive(Clone, Copy, Debug)]
pub struct TopGene {
    pub gene: usize,
    pub mean_in: f64,
    pub mean_out: f64,
    pub diff: f64,
    pub pct_in: f64,
    pub pct_out: f64,
}

pub struct Clustering {
    /// the cells that passed `min_genes`, values ln(1 + CP10k)
    pub counts: Counts,
    pub qc: Qc,
    /// genes detected in `min_cells` cells or more
    pub ok: Vec<bool>,
    /// cluster per cell, numbered by decreasing size; cells per cluster
    pub cluster: Vec<usize>,
    pub size: Vec<usize>,
    pub layouts: Layouts,
    /// top 20 genes per cluster
    pub top: Vec<Vec<TopGene>>,
    /// None with `reuse`
    pub embed: Option<Embed>,
    /// one line on the settings, for the page
    pub note: String,
}

/// What `write_cluster` writes besides the tables.
#[derive(Clone, Debug)]
pub struct ClusterOut {
    /// panel for the dot-plot genes and the type order (None: top genes per cluster)
    pub markers: Option<Markers>,
    /// (sample, group): experimental group of a sample, a category of the page
    pub groups: Vec<(String, String)>,
    /// flag a cell whose type is below this share of its cluster
    pub min_share: f64,
    /// `<out>.html`: one self-contained page (marker genes only)
    pub html: bool,
    /// the viewer files: `<out>.view.json.gz`, `<out>.expr.bin` (every gene) and viewer.html next to them
    pub view: bool,
    /// title of the page (None: the output prefix)
    pub title: Option<String>,
    /// also `<out>.graph.csv` (i, j, weight; 0-based cell rows) and `<out>.pcs.csv`
    pub graph: bool,
}

impl Default for ClusterOut {
    fn default() -> Self {
        ClusterOut { markers: None, groups: Vec::new(), min_share: 0.05, html: false, view: false, title: None, graph: false }
    }
}

// ---------- deg

#[derive(Clone, Debug)]
pub struct DegOpts {
    /// control level of the group column; every other level is a case
    pub ctrl: String,
    /// types to test (empty: every type except unassigned / Other)
    pub types: Vec<String>,
    /// a sample enters a type's tests with this many cells of the type or more
    pub min_cells: usize,
    /// a gene is tested when its counts over the samples of the test sum to this or more
    pub min_count: f64,
    /// also fit the blocked model over datasets (~ dataset + stratum:case); use only when every dataset has replicates
    pub model: bool,
}

impl Default for DegOpts {
    fn default() -> Self {
        DegOpts { ctrl: String::new(), types: Vec::new(), min_cells: 20, min_count: 10.0, model: false }
    }
}

/// A line of the sample sheet.
#[derive(Clone, Debug)]
pub struct SheetRow {
    pub sample: String,
    pub dataset: String,
    pub group: String,
    pub stratum: String,
}

/// Counts of the cells of one type, summed per sample.
#[derive(Clone, Debug)]
pub struct Pseudobulk {
    pub counts: Vec<f64>,
    /// cells detecting the gene
    pub det: Vec<u32>,
    pub cells: usize,
}

/// Control v case within one dataset, over the genes `genes` (indices into `DegResult::genes`).
#[derive(Clone, Debug)]
pub struct DatasetDeg {
    pub dataset: String,
    /// samples: control, case
    pub n: [usize; 2],
    pub genes: Vec<usize>,
    pub lfc: Vec<f64>,
    pub se: Vec<f64>,
    pub p: Vec<f64>,
    pub padj: Vec<f64>,
    pub base: Vec<f64>,
    /// normalised group means and % of cells detecting the gene: control, case
    pub norm: [Vec<f64>; 2],
    pub pct: [Vec<f64>; 2],
    /// false: a group has one sample, effect sizes only
    pub tested: bool,
}

/// One tested contrast of the blocked model.
#[derive(Clone, Debug)]
pub struct Contrast {
    pub name: String,
    pub lfc: Vec<f64>,
    pub se: Vec<f64>,
    pub p: Vec<f64>,
    pub padj: Vec<f64>,
    /// per gene: datasets of the stratum with the sign of the model's effect, datasets where the gene was tested
    /// (empty for a difference of strata)
    pub agree: Vec<[usize; 2]>,
    /// datasets of the stratum
    pub datasets: usize,
}

/// The blocked model over datasets.
#[derive(Clone, Debug)]
pub struct ModelDeg {
    /// sample indices, number of coefficients
    pub samples: Vec<usize>,
    pub coefs: usize,
    pub datasets: Vec<String>,
    pub genes: Vec<usize>,
    pub base: Vec<f64>,
    pub dispersion: Vec<f64>,
    /// the case effect of every stratum, then every stratum minus the first
    pub strata: Vec<Contrast>,
    pub diffs: Vec<Contrast>,
    pub trend: String,
    pub prior_var: f64,
    pub notes: Vec<String>,
}

/// One cell type.
#[derive(Clone, Debug)]
pub struct TypeDeg {
    pub name: String,
    /// per sample
    pub bulk: Vec<Pseudobulk>,
    /// samples with enough cells
    pub used: Vec<usize>,
    /// the type's pooled CPM of every gene relative to the highest type's
    pub rel_top: Vec<f64>,
    pub datasets: Vec<DatasetDeg>,
    pub model: Option<ModelDeg>,
}

#[derive(Clone, Debug)]
pub struct DegResult {
    /// one line per sample, in the order of the matrix, and whether it is a case
    pub sheet: Vec<SheetRow>,
    pub case: Vec<bool>,
    /// genes in every sample's feature list
    pub gene_ids: Vec<String>,
    pub genes: Vec<String>,
    /// type of highest pooled CPM of every gene
    pub top_type: Vec<String>,
    pub types: Vec<TypeDeg>,
}
