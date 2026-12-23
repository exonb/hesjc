//! The events and the reads of their paths as tables.
use super::events::{EpEvent, XEdge};
use super::{EpGraph, EpPaths};
use crate::indexer::jcdb::JcDb;
use anyhow::Result;
use he_rec::dest::Dest;
use crate::util::table::{Fix, Format, Na, Writer};
use std::path::Path;

fn path_str(p: &[XEdge]) -> String {
    let mut v: Vec<&XEdge> = p.iter().filter(|e| e.s > 0).collect();
    v.sort_by_key(|e| (e.s, e.e, e.typ));
    v.iter().map(|e| format!("{}:{}-{}", e.typ as char, e.s, e.e)).collect::<Vec<_>>().join(";")
}

/// Event ids "<gene>_<n>" with gene numbers running over the gene graphs in (reference, strand) order.
pub fn event_ids(g: &EpGraph, ev: &[EpEvent]) -> Vec<String> {
    let mut off = vec![0usize; g.sgs.len() + 1];
    for (i, sg) in g.sgs.iter().enumerate() {
        off[i + 1] = off[i] + sg.comps.len();
    }
    ev.iter().map(|e| format!("{}_{}", off[e.sg] + e.comp + 1, e.num)).collect()
}

fn genes_of(db: &JcDb, g: &EpGraph, e: &EpEvent) -> String {
    let sg = &g.sgs[e.sg];
    let cid = g.refs[sg.ref_id as usize].1;
    let c = &sg.comps[e.comp];
    let (lo, hi) = (c.nodes.first().map_or(0, |n| n.s), c.nodes.last().map_or(0, |n| n.e));
    let m = if sg.strand == 1 { 1u8 } else { 2 };
    let mut names: Vec<String> = db
        .genes_overlapping(cid, lo as i64, hi as i64)
        .into_iter()
        .map(|i| &db.genes[i as usize])
        .filter(|ge| (if ge.strand == b'+' { 1 } else if ge.strand == b'-' { 2 } else { 3 }) & m != 0 && c.nodes.iter().any(|n| ge.exons.iter().any(|&(a, b)| a < n.e as i64 && b > n.s as i64)))
        .map(|ge| ge.id.trim_matches('"').to_string())
        .collect();
    names.sort_unstable();
    names.dedup();
    names.join(";")
}

/// One row of `events.csv`.
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct EventRow {
    pub event_id: String,
    pub chrom: String,
    pub strand: char,
    /// gene ids, `;` joined
    pub genes: String,
    #[rec("type")]
    pub etype: String,
    pub p1: String,
    pub p2: String,
    pub pref: String,
    pub counts_na: bool,
}

/// `events.csv` and `counts.csv`: the events with their paths, and the reads and FPKM of the paths in every sample.
pub fn export(dest: &impl Dest, dir: &Path, db: &JcDb, g: &EpGraph, ev: &[EpEvent], pt: &EpPaths, samples: &[String]) -> Result<()> {
    let ids = event_ids(g, ev);
    let rows: Vec<EventRow> = ev
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let sg = &g.sgs[e.sg];
            EventRow {
                event_id: ids[i].clone(),
                chrom: g.refs[sg.ref_id as usize].0.clone(),
                strand: if sg.strand == 1 { '+' } else { '-' },
                genes: genes_of(db, g, e),
                etype: e.etype.name().to_string(),
                p1: path_str(&e.p1),
                p2: path_str(&e.p2),
                pref: path_str(&e.pref),
                counts_na: pt.na[i],
            }
        })
        .collect();
    dest.rows(&dir.join("events.csv"), Format::Csv, &rows)?;
    // counts.csv: path counts, then path FPKM, per sample x (P1, P2, Ref)
    let mut h = vec!["event_id".to_string()];
    for pre in ["", "fpkm."] {
        for s in samples {
            h.extend(["P1", "P2", "Ref"].map(|k| format!("{pre}{k}.{s}")));
        }
    }
    let mut c = Writer::to_names(dest.table(&dir.join("counts.csv"), Format::Csv)?, &h)?;
    for i in 0..ev.len() {
        let n = samples.len();
        c.row_by(|r| {
            r.cell(&ids[i]);
            let na = pt.na[i];
            for s in 0..n {
                for k in 0..3 {
                    r.cell(&Na((!na).then(|| pt.n[i][k][s])));
                }
            }
            for s in 0..n {
                for k in 0..3 {
                    r.cell(&Na((!na).then(|| Fix::<6>(pt.fp[i][k][s]))));
                }
            }
        })?;
    }
    c.into_inner()?;
    Ok(())
}
