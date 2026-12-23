//! rMATS events: the splice graph of every gene from its transcripts and the reads' junctions, the five event types (SE, A5SS, A3SS,
//! MXE, RI) and their inclusion and skipping reads per sample, on junctions only (JC) and with the exon bodies (JCEC).
//!
//! - [`jmat__universe`]: annotation + junctions of the samples -> gene graphs and events
//! - [`universe__counts`]: events + samples -> reads per event and sample
//! - [`prep`]: both; [`export`]: `fromGTF.*.txt` and `*.raw.input.*.txt`, the input of `rmats.py --task stat`
pub mod count;
pub mod events;
pub mod graph;
pub mod novelss;
pub mod raw;

pub use count::{CountOpts, EventCounts, EventIndex};
pub use events::{Event, EventSet, Kind};
pub use graph::GeneModel;
pub use raw::RawRow;

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, ReadPolicy, Sjc};
use anyhow::Result;
use he_par::prelude::*;
use he_rec::dest::Dest;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct EvParams {
    /// `--readLength`
    pub read_length: i64,
    /// `--variable-read-length`
    pub variable: bool,
    /// `--anchorLength`
    pub anchor: i64,
    /// `--allow-clipping`
    pub allow_clipping: bool,
    /// count fragments, not mates, and the reads with an indel too
    pub corrected: bool,
    pub lib: LibType,
    /// `--novelSS`
    pub novel_ss: bool,
    /// `--mil`
    pub min_intron: i64,
    /// `--mel`
    pub max_exon: i64,
    /// novel splice sites: reads (all samples) a junction with one unannotated end needs to open a novel site
    pub novel_ss_min_reads: u64,
    /// novel splice sites: at most this many novel partner sites per annotated splice site, the best read-supported first (0 = no limit,
    /// as rMATS). The candidate exons and their events then grow linearly with the splice sites, not with the square of the novel sites
    /// at one site
    pub novel_ss_max_partners: usize,
}

impl Default for EvParams {
    fn default() -> Self {
        EvParams {
            read_length: 150,
            variable: true,
            anchor: 1,
            allow_clipping: true,
            corrected: false,
            lib: LibType::Unstranded,
            novel_ss: false,
            min_intron: 50,
            max_exon: 500,
            novel_ss_min_reads: 2,
            novel_ss_max_partners: 4,
        }
    }
}

impl EvParams {
    pub fn policy(&self) -> ReadPolicy {
        ReadPolicy::rmats(self.lib, if self.variable { None } else { Some(self.read_length) }, self.allow_clipping, self.corrected)
    }
    pub fn count_opts(&self) -> CountOpts {
        CountOpts { policy: self.policy(), anchor: self.anchor }
    }
}

/// Gene graphs plus the events of all samples.
pub struct Universe {
    pub models: Vec<GeneModel>,
    pub es: EventSet,
}

/// Stage: annotation + the discovery's junctions (`graph::discovery_spec`) -> gene graphs and events. [R-G-*, R-SE/MXE/A35/RI]
pub fn jmat__universe(db: &JcDb, jm: &crate::jmat::JuncMatrix, p: &EvParams) -> Universe {
    let t = std::time::Instant::now();
    let lap = |what: &str, extra: String| eprintln!("rmats universe: {} {} ({:.1}s)", what, extra, t.elapsed().as_secs_f64());
    let mut models: Vec<GeneModel> = db.genes.par().cloned().map(GeneModel::new).collect();
    let (chroms, juncs, reads) = graph::jmat__junction_reads(jm);
    lap("junctions collected", format!("{}", juncs.len()));
    graph::discover(&mut models, &chroms, &juncs);
    lap("graph discovered", format!("{} edges from reads", models.iter().map(|m| m.edge_bam.len()).sum::<usize>()));
    let es = events::detect_all(&models, p.read_length, p.anchor);
    lap("events detected", format!("{:?}", es.ev.iter().map(Vec::len).collect::<Vec<_>>()));
    if !p.novel_ss {
        return Universe { models, es };
    }
    let expanded = novelss::expand_models_with_reads(&models, &chroms, &juncs, Some(&reads), p);
    lap("models expanded", format!("{} exons -> {}", models.iter().map(|m| m.gene.exons.len()).sum::<usize>(), expanded.iter().map(|m| m.gene.exons.len()).sum::<usize>()));
    let mut ext = events::detect_all(&expanded, p.read_length, p.anchor);
    lap("expanded events detected", format!("{:?}", ext.ev.iter().map(Vec::len).collect::<Vec<_>>()));
    novelss::mark_and_preserve(&mut ext, &es);
    Universe { models: expanded, es: ext }
}

/// Stage: events + samples -> reads per event of every sample (order of `sjcs`). [R-C-*]
pub fn universe__counts(es: &EventSet, sjcs: &[&Sjc], p: &EvParams) -> Vec<EventCounts> {
    let ix = EventIndex::build(es);
    let opts = p.count_opts();
    sjcs.iter().map(|s| count::count_sample(&ix, s, &opts)).collect()
}

/// The events of the samples together and the reads of each.
pub fn prep(db: &JcDb, sjcs: &[&Sjc], p: &EvParams) -> (EventSet, Vec<EventCounts>) {
    let es = {
        let (pol, f) = graph::discovery_spec(p);
        let jm = crate::jmat::sjcs__jmat(sjcs, &pol, &f, Some(db));
        jmat__universe(db, &jm, p).es
    };
    let counts = universe__counts(&es, sjcs, p);
    (es, counts)
}

/// What `rmats.py --task stat` reads: the events (`fromGTF.<K>.txt`, with the novel junction and novel splice site lists) and the reads
/// of the samples `g1` and `g2` (`JC.raw.input.<K>.txt`, `JCEC.raw.input.<K>.txt`).
pub fn export(dest: &impl Dest, dir: &Path, db: &JcDb, es: &EventSet, counts: &[EventCounts], g1: &[usize], g2: &[usize]) -> Result<()> {
    events::write_from_gtf(dest, dir, db, es, true)?;
    count::write_raw_inputs(dest, dir, es, &counts.iter().collect::<Vec<_>>(), g1, g2)
}

/// Read back the `fromGTF.*.txt` of a directory.
pub fn load_events(od: &Path, db: &JcDb, p: &EvParams) -> Result<EventSet> {
    let rows = events::gene_rows(db);
    let mut es = EventSet::new();
    let mut found = false;
    for k in Kind::ALL {
        let f = od.join(format!("fromGTF.{}.txt", k.name()));
        if f.exists() {
            events::read_from_gtf(&f, &rows, k, &mut es, p.read_length, p.anchor)?;
            found = true;
        }
    }
    if !found {
        anyhow::bail!("no fromGTF.*.txt files in {}", od.display());
    }
    events::read_novel_flags(od, &mut es)?;
    Ok(es)
}
