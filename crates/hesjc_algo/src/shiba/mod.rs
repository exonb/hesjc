//! Shiba events: every event the transcripts of a gene describe (SE, FIVE, THREE, MXE, RI, MSE, AFE, ALE), the reads of their junctions
//! as regtools extracts them, and the reads over the ends of the retained introns.
pub mod count;
pub mod events;
pub mod output;

pub use count::{sjcs__sbcount, SbCount};
pub use events::{jcdb__sbevents, SbEvents, KINDS};
pub use output::{export, write_events};

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::Sjc;

#[derive(Clone, Debug)]
pub struct EvParams {
    /// largest number of skipped exons of an MSE event
    pub max_mse: usize,
    /// regtools `-a` (6: template of the workflow; standalone bam2junc.py has 8), `-m`, `-M` [R-SB-J1]
    pub anchor: i64,
    pub min_intron: i64,
    pub max_intron: i64,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams { max_mse: 500, anchor: 6, min_intron: 70, max_intron: 500_000 }
    }
}

#[derive(he_rec::Bin)]
pub struct SbPrep {
    pub evs: SbEvents,
    pub cnt: SbCount,
}

/// The events of the annotation and the counts of every sample.
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> SbPrep {
    let t = std::time::Instant::now();
    let lap = |what: &str| eprintln!("shiba prep: {what} ({:.1}s)", t.elapsed().as_secs_f64());
    let evs = jcdb__sbevents(db, p);
    lap("events");
    let (pol, f) = count::junction_spec(p);
    let jm = crate::jmat::sjcs__jmat(sjcs, &pol, &f, Some(db));
    lap("junction matrix");
    let cnt = sjcs__sbcount(db, sjcs, &evs, &jm);
    lap("counts");
    SbPrep { evs, cnt }
}
