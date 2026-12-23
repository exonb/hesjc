//! Local splicing variations as Vaquero-Garcia et al. (eLife 2016, 5:e11752) define them: all the edges (junctions, and the retained
//! intron next to the exon) that leave one exon, or that enter it. Built on the counts of this library: unique fragments, no model of
//! the positions of the reads and no correction. A binary or complex variation is one set of edges; nothing is split into pairs.
//!
//! - [`graph`]: the exons of every gene and the junctions that connect them, annotated or read often enough;
//! - [`count`]: the reads that run across the ends of the introns between two exons;
//! - [`prep`]: the graph and its variations; [`export`]: one row per edge with the reads of every sample.
pub mod count;
pub mod graph;
pub mod output;

pub use graph::{Edge, Kind, Lsv, SgGene};
pub use output::export;

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, ReadPolicy, Sjc};
use crate::jmat::{JFilter, StrandMode};
use he_par::prelude::*;

#[derive(Clone, Debug)]
pub struct EvParams {
    pub lib: LibType,
    /// aligned bases a read needs on both sides of a splice site
    pub anchor: i64,
    /// reads of an annotated edge / of one the annotation lacks, in at least `min_samples` samples (all of them when there are fewer)
    pub min_reads: u32,
    pub min_denovo: u32,
    pub min_samples: usize,
    pub max_intron: i64,
    /// a splice site this close to an exon moves the end of the exon; farther away it belongs to an exon of its own
    pub max_extension: i64,
    /// the longest exon made of two unannotated splice sites
    pub max_denovo_exon: i64,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams { lib: LibType::Unstranded, anchor: 8, min_reads: 3, min_denovo: 5, min_samples: 2, max_intron: 1_000_000, max_extension: 500, max_denovo_exon: 2000 }
    }
}

impl EvParams {
    pub fn policy(&self) -> ReadPolicy {
        ReadPolicy::unique_fragments(self.lib)
    }
    fn filter(&self) -> JFilter {
        let strand = if self.lib == LibType::Unstranded { StrandMode::XsThenAnnot } else { StrandMode::Library };
        JFilter { anchor: self.anchor, anchor_max: false, internal_free: true, min_intron: 1, max_intron: self.max_intron, strand }
    }
    /// Is an edge with these reads per sample read often enough?
    fn seen(&self, reads: &[u32], annotated: bool) -> bool {
        let min = if annotated { self.min_reads } else { self.min_denovo };
        reads.iter().filter(|&&x| x >= min).count() >= self.min_samples.clamp(1, reads.len().max(1))
    }
}

/// The genes with their edges, and the variations of all of them.
pub struct LsvPrep {
    pub genes: Vec<SgGene>,
    pub lsvs: Vec<Lsv>,
}

/// The variations of all samples together, with the reads of each sample (column = position in `sjcs`).
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> LsvPrep {
    let m = crate::jmat::sjcs__jmat(sjcs, &p.policy(), &p.filter(), Some(db));
    let juncs = graph::jmat__genes(db, &m);
    drop(m);
    let mut genes: Vec<SgGene> = juncs.into_par().enumerate().map(|(g, js)| graph::gene__graph(db, g as u32, js, sjcs.len(), p)).filter(|g| !g.edges.is_empty()).collect();
    let gaps = graph::gaps(db, &genes, p);
    let reads = count::sjcs__gaps(db, sjcs, &gaps, p);
    graph::add_introns(&mut genes, gaps, reads, p);
    let lsvs = genes.iter().enumerate().flat_map(|(i, g)| graph::gene__lsvs(i, g)).collect();
    LsvPrep { genes, lsvs }
}

#[cfg(test)]
mod tests {
    use super::graph::{exons_of, gene__lsvs, Edge, Exon, Kind, SgGene};

    fn gene(strand: u8, n: usize, juncs: &[(usize, usize)]) -> SgGene {
        let exons: Vec<Exon> = (0..n as i64).map(|i| Exon { s: i * 100, e: i * 100 + 50, annotated: true }).collect();
        let edges = juncs
            .iter()
            .map(|&(l, r)| Edge { kind: Kind::Junction, js: exons[l].e, je: exons[r].s, left: l, right: r, annotated: true, seen: true, reads: vec![9] })
            .collect();
        SgGene { gene: 0, cid: 0, strand, exons, edges }
    }

    #[test]
    fn a_skipped_exon_is_a_source_and_a_target() {
        for (strand, first) in [(b'+', 's'), (b'-', 't')] {
            let v = gene__lsvs(0, &gene(strand, 3, &[(0, 1), (1, 2), (0, 2)]));
            let got: Vec<(char, usize, Vec<usize>)> = v.into_iter().map(|l| (l.side, l.exon, l.edges)).collect();
            let second = if first == 's' { 't' } else { 's' };
            assert_eq!(got, vec![(first, 0, vec![0, 2]), (second, 2, vec![1, 2])]);
        }
    }

    #[test]
    fn the_same_edges_from_both_ends_are_one_variation() {
        // two junctions between the same two exons (an alternative splice site)
        let mut g = gene(b'+', 2, &[(0, 1), (0, 1)]);
        g.edges[1].js -= 10;
        let v = gene__lsvs(0, &g);
        assert_eq!((v.len(), v[0].side), (1, 's'));
    }

    #[test]
    fn a_retained_intron_does_not_join_its_exons() {
        // (0, 300) runs over the intron 100..200 of another transcript
        assert_eq!(exons_of(&[(0, 100), (0, 300), (200, 300)], &[(100, 200)]), vec![(0, 100), (200, 300)]);
        assert_eq!(exons_of(&[(0, 100), (50, 120), (200, 300)], &[(100, 200), (120, 200)]), vec![(0, 120), (200, 300)]);
    }
}
