//! Independent poison-exon candidates and junction PSI. See devdoc/SPEC_POISON.md.
//! Core stages are pure; `output` contains the filesystem/FASTA boundary.
pub mod consequence;
pub mod detect;
pub mod output;
pub mod input;
pub mod quantify;


#[derive(Clone, Debug)]
pub struct PoisonParams {
    pub enabled: bool,
    pub nmd_distance: i64,
}

impl Default for PoisonParams {
    fn default() -> Self {
        Self { enabled: false, nmd_distance: 50 }
    }
}

#[derive(Clone, Debug)]
pub struct Candidate {
    pub gene: usize,
    pub start: i64,
    pub end: i64,
    pub annotated: bool,
    pub strict_annotation: bool,
    pub coding_overlap: bool,
    pub terminal: bool,
    pub nmd_transcripts: usize,
}

#[derive(Clone, Debug)]
pub struct Context {
    pub candidate: usize,
    pub upstream_end: i64,
    pub downstream_start: i64,
    pub annotated_context: bool,
    /// Compatible skipping paths in the gene's transcript array, not Ensembl IDs.
    pub coding_paths: Vec<usize>,
}

#[derive(Clone, Debug, Default)]
pub struct Catalogue {
    pub exons: Vec<Candidate>,
    pub contexts: Vec<Context>,
}

#[derive(Clone, Debug)]
pub struct Measurement {
    pub left: u64,
    pub right: u64,
    pub skipping: u64,
    pub unresolved_strand: bool,
}

impl Measurement {
    pub fn denominator(&self) -> f64 {
        self.left as f64 + self.right as f64 + 2.0 * self.skipping as f64
    }
    pub fn psi(&self) -> Option<f64> {
        let d = self.denominator();
        (d > 0.0).then(|| (self.left as f64 + self.right as f64) / d)
    }
    pub fn one_sided(&self) -> bool {
        (self.left == 0) != (self.right == 0)
    }
}

#[cfg(test)]
mod tests;
