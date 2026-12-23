//! EventPointer events from alignments: the features of every sample and their splice graph (SGSeq), the events of the graph (a pair of
//! paths between two nodes, found by its flows), and the fragments on the two paths and on their common part.
//!
//! [`sjcs__epfeat`] -> [`epfeat__epgraph`] -> [`events::epgraph__events`]; [`sjcs__epcount`] -> [`quant::epcount__paths`]; [`prep`]: all.
pub mod events;
pub mod frag;
pub mod graph;
pub mod output;
pub mod predict;
pub mod quant;

pub use events::{epgraph__events, EpEvent};
pub use output::{event_ids, export};
pub use quant::{epcount__paths, EpPaths};

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::Sjc;
use crate::util::fmt::norm_chrom;
use anyhow::Result;
use he_hash::AHashMap;
use he_par::prelude::*;

#[derive(Clone, Debug)]
pub struct EvParams {
    pub pred: predict::PredParams,
    /// features must be seen in this many samples (0 = min(3, samples)) [R-EP-G1]
    pub min_n_sample: usize,
    /// read length R and fragment length F of the effective-length model (0 = 2R) [R-EP-Q3]
    pub read_length: i64,
    pub frag_length: i64,
    /// random flows for the event search [R-EP-E2]
    pub flows: usize,
    pub seed: u64,
    pub max_comp_edges: usize,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams { pred: Default::default(), min_n_sample: 0, read_length: 150, frag_length: 0, flows: 10, seed: 20251102, max_comp_edges: 4000 }
    }
}

/// The graphs of the samples, their events and the reads of the events' paths.
pub struct EpEvents {
    pub g: EpGraph,
    pub ev: Vec<EpEvent>,
    pub pt: EpPaths,
}

pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> Result<EpEvents> {
    anyhow::ensure!(!sjcs.is_empty(), "EventPointer events need a sample");
    let g = epfeat__epgraph(db, sjcs[0], &sjcs__epfeat(db, sjcs, p));
    let ev = epgraph__events(&g, p);
    let pt = epcount__paths(&g, &ev, &sjcs__epcount(sjcs, &g, p), p);
    Ok(EpEvents { g, ev, pt })
}

/// Merged features of every reference and strand.
pub struct EpFeat {
    pub items: Vec<(u32, u8, predict::SampleFeat)>,
}

#[derive(he_rec::Bin)]
pub struct EpGraph {
    pub sgs: Vec<graph::StrandGraph>,
    /// reference names of the `.sjc` and the jcdb chromosome id of each
    pub refs: Vec<(String, u32)>,
}

fn ref_map(db: &JcDb, s: &Sjc) -> Vec<Option<u32>> {
    s.refs.iter().map(|(n, _)| db.chrom_id(&norm_chrom(n))).collect()
}

/// [R-EP-P*, R-EP-G1/G2] Per-sample feature prediction on all (sample, reference) tasks, then the merge.
pub fn sjcs__epfeat(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> EpFeat {
    let pol = frag::policy();
    let rm = ref_map(db, sjcs[0]);
    let min_n = if p.min_n_sample == 0 { sjcs.len().min(3) } else { p.min_n_sample };
    let mut tasks: Vec<(usize, u32)> = Vec::new();
    for r in 0..sjcs[0].refs.len() as u32 {
        if rm[r as usize].is_some() {
            for s in 0..sjcs.len() {
                tasks.push((s, r));
            }
        }
    }
    // heaviest references first: better load balance
    tasks.sort_by_key(|&(_, r)| std::cmp::Reverse(sjcs[0].refs[r as usize].1));
    let res: Vec<(u32, [predict::SampleFeat; 2])> = tasks
        .par()
        .map(|&(s, r)| {
            let f = frag::Frags::from_sjc(sjcs[s], r, &pol);
            (r, [predict::predict(&f, 1, &p.pred), predict::predict(&f, 2, &p.pred)])
        })
        .collect();
    let mut by: AHashMap<u32, Vec<[predict::SampleFeat; 2]>> = AHashMap::new();
    for (r, x) in res {
        by.entry(r).or_default().push(x);
    }
    let mut keys: Vec<(u32, u8)> = by.keys().flat_map(|&r| [(r, 1u8), (r, 2u8)]).collect();
    keys.sort_unstable();
    let items = keys
        .par()
        .map(|&(r, st)| {
            let v: Vec<predict::SampleFeat> = by[&r].iter().map(|x| x[st as usize - 1].clone()).collect();
            (r, st, graph::merge(&v, min_n))
        })
        .collect();
    EpFeat { items }
}

/// [R-EP-G3..G5] Exon bins, gene graphs and the annotation filter.
pub fn epfeat__epgraph(db: &JcDb, sjc0: &Sjc, ft: &EpFeat) -> EpGraph {
    let rm = ref_map(db, sjc0);
    let sgs: Vec<graph::StrandGraph> = ft
        .items
        .par()
        .filter_map(|(r, st, mf)| {
            let cid = rm[*r as usize]?;
            let (aj, ae) = graph::annotation(db, cid, *st);
            Some(graph::build(*r, *st, mf, &aj, &ae))
        })
        .collect();
    let refs = sjc0.refs.iter().enumerate().map(|(i, (n, _))| (n.clone(), rm[i].unwrap_or(u32::MAX))).collect();
    EpGraph { sgs, refs }
}

/// Fragment counts of every bin and junction feature: `bins[sg][bin][sample]`, `juncs[sg][junction][sample]` [R-EP-Q1].
pub struct EpCounts {
    pub bins: Vec<Vec<Vec<u32>>>,
    pub juncs: Vec<Vec<Vec<u32>>>,
    /// aligned fragments per sample (library size of the FPKM scale)
    pub lib: Vec<f64>,
}

pub fn sjcs__epcount(sjcs: &[&Sjc], g: &EpGraph, p: &EvParams) -> EpCounts {
    let pol = frag::policy();
    let ns = sjcs.len();
    let mut by_ref: AHashMap<u32, Vec<usize>> = AHashMap::new();
    for (i, sg) in g.sgs.iter().enumerate() {
        by_ref.entry(sg.ref_id).or_default().push(i);
    }
    let mut tasks: Vec<(usize, u32)> = Vec::new();
    for &r in by_ref.keys() {
        for s in 0..ns {
            tasks.push((s, r));
        }
    }
    tasks.sort_by_key(|&(s, r)| (std::cmp::Reverse(sjcs[0].refs[r as usize].1), s));
    // (sg, sample, bin counts, junction counts)
    let res: Vec<Vec<(usize, usize, Vec<u32>, Vec<u32>)>> = tasks
        .par()
        .map(|&(s, r)| {
            let f = frag::Frags::from_sjc(sjcs[s], r, &pol);
            by_ref[&r]
                .iter()
                .map(|&i| {
                    let sg = &g.sgs[i];
                    let jn = predict::junction_counts(&f, sg.strand, p.pred.anchor);
                    let jc: Vec<u32> = sg.juncs.iter().map(|k| jn.get(k).copied().unwrap_or(0)).collect();
                    let bc: Vec<u32> = sg.bins.iter().map(|b| quant::bin_count(&f, sg.strand, b)).collect();
                    (i, s, bc, jc)
                })
                .collect()
        })
        .collect();
    let mut out = EpCounts {
        bins: g.sgs.iter().map(|sg| vec![vec![0; ns]; sg.bins.len()]).collect(),
        juncs: g.sgs.iter().map(|sg| vec![vec![0; ns]; sg.juncs.len()]).collect(),
        lib: sjcs.iter().map(|s| (s.stats.n_records.saturating_sub(s.stats.outcomes[crate::indexer::sjc::outcome::UNMAPPED])) as f64 / if s.paired { 2.0 } else { 1.0 }).collect(),
    };
    for (i, s, bc, jc) in res.into_iter().flatten() {
        for (k, v) in bc.into_iter().enumerate() {
            out.bins[i][k][s] = v;
        }
        for (k, v) in jc.into_iter().enumerate() {
            out.juncs[i][k][s] = v;
        }
    }
    out
}
