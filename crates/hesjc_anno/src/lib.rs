//! Labels of the annotation: the reading-frame / NMD consequence of every junction of the coding genes (`nmd`), and the poison exons
//! (exons only NMD transcripts use) with their junction PSI (`poison`). Inputs are the annotation index and the genome
//! (`.jcdb`, FASTA), the novel junctions and exons of `.sjc` files, and a junction count matrix; the outputs are tables a program
//! or a person joins to their rows.
#![allow(non_snake_case)]
#![allow(clippy::too_many_arguments)]
pub mod nmd;
pub mod poison;

/// The key columns of a junction table (`junctions.csv.gz` of a run); one count column per sample follows.
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct JmatKey {
    pub chrom: String,
    pub strand: char,
    pub js_0b: i64,
    pub je_0b: i64,
}

/// The test of one SE event of a contrast, from a splicing run (an optional input of the poison tables): p, fdr, calls.
#[derive(Clone, Copy, Debug, Default)]
pub struct SeStat {
    pub p: f64,
    pub fdr: f64,
    pub n_sig: usize,
}

/// The junction-level key of an SE event (`chr:strand:paths`), as the splicing runs key their rows.
pub fn se_key(chrom: &str, strand: u8, ue: i64, ts: i64, te: i64, ds: i64) -> String {
    use hesjc_core::geom::{Chr, Piece, Shape, Strand};
    Shape::new(Chr::of(chrom), Strand::of(strand), vec![vec![Piece::jump((ue, ts)), Piece::jump((te, ds))], vec![Piece::jump((ue, ds))]]).sjc_key()
}
