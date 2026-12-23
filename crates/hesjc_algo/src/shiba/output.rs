//! The events and junction reads in the files of Shiba's own first steps.
use super::events::{Ex, Kind, SbEvent, SbEvents, KINDS};
use super::SbCount;
use crate::indexer::jcdb::JcDb;
use anyhow::Result;
use he_par::prelude::*;
use he_rec::dest::Dest;
use crate::util::table::{Format, Writer};
use std::path::Path;

fn list(chrom: &str, v: &[Ex]) -> String {
    v.iter().map(|e| format!("{}:{}-{}", chrom, e.0, e.1)).collect::<Vec<_>>().join(";")
}

fn field_names(k: Kind) -> &'static [&'static str] {
    match k {
        Kind::Se => &["exon", "intron_a", "intron_b", "intron_c"],
        Kind::Five | Kind::Three | Kind::Afe | Kind::Ale => &["exon_a", "exon_b", "intron_a", "intron_b"],
        Kind::Mxe => &["exon_a", "exon_b", "intron_a1", "intron_a2", "intron_b1", "intron_b2"],
        Kind::Ri => &["exon_a", "exon_b", "exon_c", "intron_a"],
        Kind::Mse => &["mse_n", "exon", "intron"],
    }
}

pub fn event_cells(db: &JcDb, k: Kind, ki: usize, e: &SbEvent, pos_id: &str) -> Vec<String> {
    let g = &db.genes[e.gene as usize];
    let mut c = vec![format!("{}_{}", k.name(), ki + 1), pos_id.to_string()];
    if k == Kind::Mse {
        c.push(e.ex[0].len().to_string());
    }
    for v in e.ex.iter().chain(e.ix.iter()) {
        c.push(list(&g.chrom, v));
    }
    c.push((g.strand as char).to_string());
    c.push(g.id_clean().to_string());
    c.push(g.name_clean().to_string());
    c.push("annotated".into());
    c
}

pub fn header_base(k: Kind) -> Vec<String> {
    let mut h = vec!["event_id".to_string(), "pos_id".into()];
    h.extend(field_names(k).iter().map(|s| s.to_string()));
    h.extend(["strand", "gene_id", "gene_name", "label"].iter().map(|s| s.to_string()));
    h
}

/// A Shiba table: the columns of each file are set per event kind by the original tool, so they are
/// named at run time (`field_names`, `junction_names`, `test_names`); the writer checks every row's width.
pub fn write_rows<R: he_rec::Cols>(dest: &impl Dest, path: &Path, header: &[String], rows: impl IntoIterator<Item = R>) -> Result<()> {
    let mut t = Writer::to_names(dest.table(path, Format::Tsv)?, header)?;
    for r in rows {
        t.row(&r)?;
    }
    t.into_inner()?;
    Ok(())
}

/// Annotation-derived events with their fields (all events, before the read filter): `events_<kind>.txt`.
pub fn write_events(dest: &impl Dest, dir: &Path, db: &JcDb, evs: &SbEvents) -> Result<()> {
    let ev_dir = dir.join("events");
    for ki in 0..8 {
        let k = KINDS[ki];
        let rows: Vec<Vec<String>> = evs.ev[ki].par().enumerate().map(|(i, e)| event_cells(db, k, i, e, &evs.pos_id(db, ki, i))).collect();
        write_rows(dest, &ev_dir.join(format!("EVENT_{}.txt", k.name())), &header_base(k), rows)?;
    }
    Ok(())
}

/// `events/EVENT_<K>.txt` and `junctions/junctions.bed` (the reads of every sample on the junctions of the events and on the ends of
/// the retained introns), the input of Shiba's PSI step.
pub fn export(dest: &impl Dest, dir: &Path, db: &JcDb, evs: &SbEvents, cnt: &SbCount) -> Result<()> {
    write_events(dest, dir, db, evs)?;
    let mut names: Vec<String> = ["chr", "start", "end", "ID"].map(String::from).to_vec();
    names.extend(cnt.samples.iter().cloned());
    // Shiba's end is one base past the intron's last; an intron end is the 2 bp window over it
    let mut rows: Vec<(u32, i64, i64, u32)> = Vec::with_capacity(cnt.juncs.len() + cnt.wins.len());
    rows.extend(cnt.juncs.iter().enumerate().map(|(i, &(c, js, je))| (c, js, je + 1, i as u32)));
    rows.extend(cnt.wins.iter().enumerate().map(|(i, &(c, p0))| (c, p0 + 1, p0 + 2, i as u32 | super::count::WIN)));
    // as Shiba: only what has reads
    rows.retain(|r| cnt.row(r.3).iter().any(|&n| n > 0));
    rows.sort_unstable();
    write_rows(
        dest,
        &dir.join("junctions").join("junctions.bed"),
        &names,
        rows.into_iter().map(|(c, a, b, f)| {
            let chr = &db.chroms[c as usize];
            (chr.as_str(), a, b, format!("{chr}:{a}-{b}"), cnt.row(f))
        }),
    )
}
