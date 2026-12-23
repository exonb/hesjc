//! Alternative splicing event detection (SE, MXE, A3SS, A5SS, RI) on the splice graph, the
//! effective-length formulas, and the `fromGTF.*.txt` / `known_junctions.txt` file formats.
use super::graph::GeneModel;
use crate::indexer::jcdb::JcDb;
use he_hash::{AHashMap, AHashSet};
use anyhow::{bail, Context, Result};
use std::fs;
use std::io::BufReader;
use std::path::Path;
use he_rec::dest::Dest;
use crate::util::table::{Format, Writer};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, he_rec::Bin)]
pub enum Kind {
    SE,
    MXE,
    A3SS,
    A5SS,
    RI,
}

impl Kind {
    pub const ALL: [Kind; 5] = [Kind::SE, Kind::MXE, Kind::A3SS, Kind::A5SS, Kind::RI];

    pub fn name(self) -> &'static str {
        match self {
            Kind::SE => "SE",
            Kind::MXE => "MXE",
            Kind::A3SS => "A3SS",
            Kind::A5SS => "A5SS",
            Kind::RI => "RI",
        }
    }
    pub fn idx(self) -> usize {
        match self {
            Kind::SE => 0,
            Kind::MXE => 1,
            Kind::A3SS => 2,
            Kind::A5SS => 3,
            Kind::RI => 4,
        }
    }
    pub fn from_name(s: &str) -> Option<Kind> {
        Kind::ALL.iter().copied().find(|k| k.name() == s)
    }
    /// number of coordinate columns in fromGTF
    pub fn n_coords(self) -> usize {
        match self {
            Kind::MXE => 8,
            _ => 6,
        }
    }
    /// Coordinate column names (the `Event::c` slots, see [`slot`]), as rMATS writes them.
    pub fn coord_names(self) -> &'static [&'static str] {
        match self {
            Kind::SE => &["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
            Kind::MXE => &["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
            Kind::A3SS | Kind::A5SS => &["longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"],
            Kind::RI => &["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
        }
    }

    /// Columns of `fromGTF.<K>.txt`: [`EventHead`], then the kind's coordinates.
    pub fn header(self) -> Vec<String> {
        let mut h = he_rec::table::header::<EventHead>();
        h.extend(self.coord_names().iter().map(|s| s.to_string()));
        h
    }
}

/// Coordinate slots of `Event::c` per kind.
///   SE : ts te us ue ds de
///   MXE: ts te ss se us ue ds de
///   A3SS/A5SS: ls le ss se fs fe
///   RI : rs re us ue ds de
pub mod slot {
    pub const SE_TS: usize = 0;
    pub const SE_TE: usize = 1;
    pub const SE_US: usize = 2;
    pub const SE_UE: usize = 3;
    pub const SE_DS: usize = 4;
    pub const SE_DE: usize = 5;
    pub const MXE_TS: usize = 0;
    pub const MXE_TE: usize = 1;
    pub const MXE_SS: usize = 2;
    pub const MXE_SE: usize = 3;
    pub const MXE_US: usize = 4;
    pub const MXE_UE: usize = 5;
    pub const MXE_DS: usize = 6;
    pub const MXE_DE: usize = 7;
    pub const ALT_LS: usize = 0;
    pub const ALT_LE: usize = 1;
    pub const ALT_SS: usize = 2;
    pub const ALT_SE: usize = 3;
    pub const ALT_FS: usize = 4;
    pub const ALT_FE: usize = 5;
    pub const RI_RS: usize = 0;
    pub const RI_RE: usize = 1;
    pub const RI_US: usize = 2;
    pub const RI_UE: usize = 3;
    pub const RI_DS: usize = 4;
    pub const RI_DE: usize = 5;
}

#[derive(Clone, Debug, he_rec::Bin)]
/// A gene of the event set: its jcdb gene id (`NONE`: an event on no annotated gene), chromosome and strand. Id and symbol are the
/// jcdb's, joined at output.
pub struct GeneRef {
    pub gene: u32,
    pub chrom: crate::geom::Chr,
    pub strand: u8,
}

/// `GeneRef::gene` of an event on no annotated gene
pub const NONE: u32 = u32::MAX;

impl GeneRef {
    /// gene id and symbol as rMATS writes them ("NA" without a gene)
    pub fn names<'a>(&self, db: &'a JcDb) -> (&'a str, &'a str) {
        db.genes.get(self.gene as usize).map_or(("NA", "NA"), |g| (g.id.as_str(), g.name.as_str()))
    }
}

#[derive(Clone, Debug, he_rec::Bin)]
pub struct Event {
    pub id: u32,
    pub kind: Kind,
    pub gene: u32,
    pub c: [i64; 8],
    /// effective lengths [inc_len, skp_len, inc_len_jcec, skp_len_jcec]
    pub lens: [i32; 4],
    /// supported only by read-derived (non-annotated) graph edges
    pub bam_tx: bool,
    /// Event introduced only after unannotated splice sites were considered.
    pub novel_ss: bool,
}

#[derive(Default)]
pub struct EventSet {
    pub genes: Vec<GeneRef>,
    pub ev: [Vec<Event>; 5],
    gene_key: AHashMap<(u32, crate::geom::Chr, u8), u32>,
}

/// Stored as its genes and events; the gene key is rebuilt (`from_parts`).
impl he_rec::Bin for EventSet {
    fn put_bin(&self, out: &mut Vec<u8>) {
        he_rec::Bin::put_bin(&(&self.genes, &self.ev), out)
    }
}

impl he_rec::FromBin for EventSet {
    fn get_bin(b: &mut he_rec::BinIn<'_>) -> he_rec::Result<Self> {
        let (genes, ev) = <(Vec<GeneRef>, [Vec<Event>; 5]) as he_rec::FromBin>::get_bin(b)?;
        Ok(EventSet::from_parts(genes, ev))
    }
}

impl EventSet {
    pub fn new() -> Self {
        Self::default()
    }
    /// Genes in the same order as `GeneModel`s, which follow the jcdb's genes (so gene indices are shared).
    pub fn with_models(models: &[GeneModel]) -> Self {
        let genes = models.iter().enumerate().map(|(i, m)| GeneRef { gene: i as u32, chrom: m.gene.chrom, strand: m.gene.strand }).collect();
        EventSet::from_parts(genes, Default::default())
    }
    /// A set from its genes and events (a cache): the gene keys of `gene_index` are rebuilt (the first gene of a key wins).
    pub fn from_parts(genes: Vec<GeneRef>, ev: [Vec<Event>; 5]) -> Self {
        let mut gene_key = AHashMap::with_capacity(genes.len());
        for (i, g) in genes.iter().enumerate() {
            gene_key.entry((g.gene, g.chrom, g.strand)).or_insert(i as u32);
        }
        EventSet { genes, ev, gene_key }
    }
    /// The index of a gene (jcdb id or `NONE`, chromosome, strand), added when new.
    pub fn gene_index(&mut self, gene: u32, chrom: crate::geom::Chr, strand: u8) -> u32 {
        let k = (gene, chrom, strand);
        if let Some(&i) = self.gene_key.get(&k) {
            return i;
        }
        let i = self.genes.len() as u32;
        self.genes.push(GeneRef { gene, chrom, strand });
        self.gene_key.insert(k, i);
        i
    }
    pub fn total(&self) -> usize {
        self.ev.iter().map(|v| v.len()).sum()
    }
}

// ---------------------------------------------------------------------------------------
// effective lengths
// ---------------------------------------------------------------------------------------

pub fn event_lens(kind: Kind, c: &[i64; 8], strand: u8, rl: i64, rl_jl: i64) -> [i32; 4] {
    let b = rl - 2 * rl_jl + 1;
    let single = |len: i64| -> [i32; 4] {
        let first = b + len.min(b);
        let second = b;
        let third = first + (len - rl + 1).max(0);
        [first as i32, second as i32, third as i32, second as i32]
    };
    match kind {
        Kind::SE => single(c[slot::SE_TE] - c[slot::SE_TS]),
        Kind::A3SS | Kind::A5SS => single((c[slot::ALT_LE] - c[slot::ALT_LS]) - (c[slot::ALT_SE] - c[slot::ALT_SS])),
        Kind::RI => single(c[slot::RI_DS] - c[slot::RI_UE]),
        Kind::MXE => {
            let t = c[slot::MXE_TE] - c[slot::MXE_TS];
            let s = c[slot::MXE_SE] - c[slot::MXE_SS];
            let (t, s) = if strand == b'-' { (s, t) } else { (t, s) };
            let first = b + t.min(b);
            let second = b + s.min(b);
            let third = first + (t - rl + 1).max(0);
            let fourth = second + (s - rl + 1).max(0);
            [first as i32, second as i32, third as i32, fourth as i32]
        }
    }
}

// ---------------------------------------------------------------------------------------
// detection
// ---------------------------------------------------------------------------------------

type Key = (u32, [i64; 6]);

pub struct Detector {
    rl: i64,
    rl_jl: i64,
    maps: [AHashMap<Key, Event>; 5],
    chrom_ids: AHashMap<String, u32>,
    /// record mode (parallel detection): every candidate is pushed here instead of being inserted, to be replayed in gene order
    record: Option<Vec<(Kind, Key, Event)>>,
}

impl Detector {
    pub fn new(read_length: i64, rl_jl: i64) -> Detector {
        Detector {
            rl: read_length,
            rl_jl,
            maps: Default::default(),
            chrom_ids: AHashMap::new(),
            record: None,
        }
    }

    fn chrom_id(&mut self, c: &str) -> u32 {
        if let Some(&i) = self.chrom_ids.get(c) {
            return i;
        }
        let i = self.chrom_ids.len() as u32;
        self.chrom_ids.insert(c.to_string(), i);
        i
    }

    /// Insert a candidate event, or replace the stored one following rMATS' preference
    /// (annotated beats read-derived; otherwise longer inclusion form wins).
    fn upsert(&mut self, kind: Kind, key: Key, mut ev: Event) {
        if let Some(r) = self.record.as_mut() {
            r.push((kind, key, ev));
            return;
        }
        let map = &mut self.maps[kind.idx()];
        match map.get_mut(&key) {
            None => {
                ev.id = map.len() as u32;
                map.insert(key, ev);
            }
            Some(old) => {
                let increased = ev.lens[0] > old.lens[0] || (ev.lens[0] == old.lens[0] && ev.lens[1] > old.lens[1]);
                let converts_to_annotated = !ev.bam_tx && old.bam_tx;
                let maintains = ev.bam_tx == old.bam_tx;
                if converts_to_annotated || (increased && maintains) {
                    ev.id = old.id;
                    *old = ev;
                }
            }
        }
    }

    fn make(&self, kind: Kind, gi: u32, strand: u8, c: [i64; 8], bam_tx: bool) -> Event {
        Event { id: 0, kind, gene: gi, c, lens: event_lens(kind, &c, strand, self.rl, self.rl_jl), bam_tx, novel_ss:false }
    }

    /// Detect all events of one gene. `gi` is the gene's index in the shared gene table.
    pub fn detect_gene(&mut self, gi: u32, m: &GeneModel) {
        let n = m.gene.exons.len();
        if n == 0 {
            return;
        }
        let cid = self.chrom_id(&m.gene.chrom);
        for idx in 0..n {
            self.se_mxe(gi, cid, m, idx);
            self.alt35(gi, cid, m, idx);
            self.ri(gi, cid, m, idx);
        }
    }

    fn se_mxe(&mut self, gi: u32, cid: u32, m: &GeneModel, idx: usize) {
        let g = &m.gene;
        let ex = &g.exons;
        let t = ex[idx];
        let strand = g.strand;
        let idx32 = idx as u32;
        for &left in &m.preds[idx] {
            let all_novel_left = !m.edge_gtf.contains(&(left, idx32));
            let l = ex[left as usize];
            for &right in &m.succs[idx] {
                let all_novel_right = !m.edge_gtf.contains(&(idx32, right));
                let r = ex[right as usize];

                // ---- skipped exon: needs a skipping edge between exons sharing the flanking sites
                let mut skip_novel: Option<bool> = None;
                if let (Some(sls), Some(srs)) = (g.by_end.get(&l.1), g.by_start.get(&r.0)) {
                    'find: for &sl in sls {
                        if sl >= idx32 {
                            break;
                        }
                        for &sr in srs {
                            if sr <= idx32 {
                                continue;
                            }
                            let in_gtf = m.edge_gtf.contains(&(sl, sr));
                            let in_bam = m.edge_bam.contains(&(sl, sr));
                            if in_gtf || in_bam {
                                skip_novel = Some(!in_gtf);
                                break 'find;
                            }
                        }
                    }
                }
                if let Some(all_novel_skip) = skip_novel {
                    let bam_tx = all_novel_left || all_novel_right || all_novel_skip;
                    let mut c = [0i64; 8];
                    c[slot::SE_TS] = t.0;
                    c[slot::SE_TE] = t.1;
                    c[slot::SE_US] = l.0;
                    c[slot::SE_UE] = l.1;
                    c[slot::SE_DS] = r.0;
                    c[slot::SE_DE] = r.1;
                    let key: Key = (cid, [l.1, r.0, t.0, t.1, 0, 0]);
                    let ev = self.make(Kind::SE, gi, strand, c, bam_tx);
                    self.upsert(Kind::SE, key, ev);
                }

                // ---- mutually exclusive exons
                for &mid in &m.preds[right as usize] {
                    if mid < idx32 {
                        continue;
                    }
                    let mx = ex[mid as usize];
                    if mx.0 < t.1 {
                        continue;
                    }
                    let fm_g = m.tri_gtf.contains(&(left, mid, right));
                    let fm_b = m.tri_bam.contains(&(left, mid, right));
                    let fi_g = m.tri_gtf.contains(&(left, idx32, right));
                    let fi_b = m.tri_bam.contains(&(left, idx32, right));
                    if !((fm_g || fm_b) && (fi_g || fi_b)) {
                        continue;
                    }
                    let bam_tx = fm_b || fi_b;
                    let mut c = [0i64; 8];
                    c[slot::MXE_TS] = t.0;
                    c[slot::MXE_TE] = t.1;
                    c[slot::MXE_SS] = mx.0;
                    c[slot::MXE_SE] = mx.1;
                    c[slot::MXE_US] = l.0;
                    c[slot::MXE_UE] = l.1;
                    c[slot::MXE_DS] = r.0;
                    c[slot::MXE_DE] = r.1;
                    let key: Key = (cid, [mx.0, mx.1, l.1, r.0, t.0, t.1]);
                    let ev = self.make(Kind::MXE, gi, strand, c, bam_tx);
                    self.upsert(Kind::MXE, key, ev);
                }
            }
        }
    }

    fn alt35(&mut self, gi: u32, cid: u32, m: &GeneModel, idx: usize) {
        let g = &m.gene;
        let ex = &g.exons;
        let t = ex[idx];
        let strand = g.strand;
        let idx32 = idx as u32;
        let preds = &m.preds[idx];
        for (pi, &i) in preds.iter().enumerate() {
            let all_novel_i = !m.edge_gtf.contains(&(i, idx32));
            for &j in &preds[pi + 1..] {
                if ex[i as usize].0 != ex[j as usize].0 {
                    continue;
                }
                let all_novel_j = !m.edge_gtf.contains(&(j, idx32));
                let ei = ex[i as usize];
                let ej = ex[j as usize];
                // exons sharing a start, different ends -> alternative 5' (+) / 3' (-) site [rules::alt35]
                if strand != b'+' && strand != b'-' {
                    continue;
                }
                let Some((five, _, _)) = crate::rules::alt35(strand, ei, ej) else { continue };
                let kind = if five { Kind::A5SS } else { Kind::A3SS };
                let mut c = [0i64; 8];
                c[slot::ALT_LS] = ei.0;
                c[slot::ALT_LE] = ej.1;
                c[slot::ALT_SS] = ei.0;
                c[slot::ALT_SE] = ei.1;
                c[slot::ALT_FS] = t.0;
                c[slot::ALT_FE] = t.1;
                let key: Key = (cid, [ei.1, ej.1, t.0, 0, 0, 0]);
                let ev = self.make(kind, gi, strand, c, all_novel_i || all_novel_j);
                self.upsert(kind, key, ev);
            }
        }
        let succs = &m.succs[idx];
        for (pi, &i) in succs.iter().enumerate() {
            let all_novel_i = !m.edge_gtf.contains(&(idx32, i));
            for &j in &succs[pi + 1..] {
                if ex[i as usize].1 != ex[j as usize].1 {
                    continue;
                }
                let all_novel_j = !m.edge_gtf.contains(&(idx32, j));
                let ei = ex[i as usize];
                let ej = ex[j as usize];
                // exons sharing an end, different starts -> alternative 3' (+) / 5' (-) site [rules::alt35]
                if strand != b'+' && strand != b'-' {
                    continue;
                }
                let Some((five, _, _)) = crate::rules::alt35(strand, ei, ej) else { continue };
                let kind = if five { Kind::A5SS } else { Kind::A3SS };
                let mut c = [0i64; 8];
                c[slot::ALT_LS] = ei.0;
                c[slot::ALT_LE] = ei.1;
                c[slot::ALT_SS] = ej.0;
                c[slot::ALT_SE] = ei.1;
                c[slot::ALT_FS] = t.0;
                c[slot::ALT_FE] = t.1;
                let key: Key = (cid, [t.1, ei.0, ej.0, 0, 0, 0]);
                let ev = self.make(kind, gi, strand, c, all_novel_i || all_novel_j);
                self.upsert(kind, key, ev);
            }
        }
    }

    fn ri(&mut self, gi: u32, cid: u32, m: &GeneModel, idx: usize) {
        let g = &m.gene;
        let ex = &g.exons;
        let t = ex[idx];
        let idx32 = idx as u32;
        for &i in &m.preds[idx] {
            let ei = ex[i as usize];
            // [rules::ri_exon] the retained form with both ends aligned
            if crate::rules::ri_exon(|e| m.exon_set.contains(&e), ei, t).is_none() {
                continue;
            }
            let all_novel = !m.edge_gtf.contains(&(i, idx32));
            let mut c = [0i64; 8];
            c[slot::RI_RS] = ei.0;
            c[slot::RI_RE] = t.1;
            c[slot::RI_US] = ei.0;
            c[slot::RI_UE] = ei.1;
            c[slot::RI_DS] = t.0;
            c[slot::RI_DE] = t.1;
            let key: Key = (cid, [ei.1, t.0, 0, 0, 0, 0]);
            let ev = self.make(Kind::RI, gi, g.strand, c, all_novel);
            self.upsert(Kind::RI, key, ev);
        }
    }

    /// Finish: events per kind ordered by id.
    pub fn finish(self, mut es: EventSet) -> EventSet {
        for (k, map) in self.maps.into_iter().enumerate() {
            let mut v: Vec<Event> = map.into_values().collect();
            v.sort_by_key(|e| e.id);
            es.ev[k] = v;
        }
        es
    }
}

/// Run detection over all gene models (sorted order) and return the event set.
///
/// The genes are independent until the candidates meet in the shared maps (the same key can come from two genes, and the id of a new event
/// is the size of its map). So the candidates of a batch of genes are first recorded in parallel, one list per gene, and then replayed
/// into the maps in gene order: the result is identical to the serial run (same winners, same ids) and the cores do the heavy part.
pub fn detect_all(models: &[GeneModel], read_length: i64, rl_jl: i64) -> EventSet {
    use he_par::prelude::*;
    let es = EventSet::with_models(models);
    let mut d = Detector::new(read_length, rl_jl);
    const BATCH: usize = 4096;
    let t0 = std::time::Instant::now();
    let mut slowest = (0.0f64, 0usize);
    for (b, chunk) in models.chunks(BATCH).enumerate() {
        let recs: Vec<(Vec<(Kind, Key, Event)>, f64)> = chunk
            .par()
            .enumerate()
            .map(|(i, m)| {
                let t = std::time::Instant::now();
                let mut r = Detector::new(read_length, rl_jl);
                r.record = Some(Vec::new());
                r.detect_gene((b * BATCH + i) as u32, m);
                (r.record.take().unwrap_or_default(), t.elapsed().as_secs_f64())
            })
            .collect();
        for (i, (calls, secs)) in recs.into_iter().enumerate() {
            let m = &chunk[i];
            if secs > slowest.0 {
                slowest = (secs, b * BATCH + i);
            }
            if m.gene.exons.is_empty() {
                continue;
            }
            let cid = d.chrom_id(&m.gene.chrom);
            for (kind, mut key, ev) in calls {
                key.0 = cid;
                d.upsert(kind, key, ev);
            }
        }
    }
    if !models.is_empty() && t0.elapsed().as_secs() >= 5 {
        let g = &models[slowest.1].gene;
        eprintln!("rmats events: {} genes in {:.1}s; slowest gene {} ({} exons) {:.1}s", models.len(), t0.elapsed().as_secs_f64(), g.name, g.exons.len(), slowest.0);
    }
    d.finish(es)
}

// ---------------------------------------------------------------------------------------
// files
// ---------------------------------------------------------------------------------------

/// The leading columns of an rMATS event row (`fromGTF.<K>.txt`, `<K>.MATS.*.txt`).
#[derive(Clone, Debug, Default, he_rec::Rec)]
pub struct EventHead {
    #[rec("ID")]
    pub id: u32,
    #[rec("GeneID")]
    pub gene_id: String,
    #[rec("geneSymbol")]
    pub gene_symbol: String,
    pub chr: String,
    pub strand: char,
}

pub fn event_head(db: &JcDb, es: &EventSet, e: &Event) -> EventHead {
    let g = &es.genes[e.gene as usize];
    let (id, name) = g.names(db);
    EventHead { id: e.id, gene_id: id.to_string(), gene_symbol: name.to_string(), chr: g.chrom.to_string(), strand: g.strand as char }
}

fn write_rows(dest: &impl Dest, path: &Path, db: &JcDb, kind: Kind, es: &EventSet, source: u8) -> Result<()> {
    let mut w = Writer::to_names(dest.table(path, Format::Tsv)?, &kind.header())?;
    for e in &es.ev[kind.idx()] {
        if (source==1 && (!e.bam_tx || e.novel_ss)) || (source==2 && !e.novel_ss) {
            continue;
        }
        w.row(&(event_head(db, es, e), &e.c[..kind.n_coords()]))?;
    }
    Ok(w.into_inner()?)
}

/// Write `fromGTF.<K>.txt` (all events); `full`: also `fromGTF.novelJunction.<K>.txt` (events that rely on read-supported junctions)
/// and `fromGTF.novelSpliceSite.<K>.txt`, as rMATS.
pub fn write_from_gtf(dest: &impl Dest, od: &Path, db: &JcDb, es: &EventSet, full: bool) -> Result<()> {
    for k in Kind::ALL {
        write_rows(dest, &od.join(format!("fromGTF.{}.txt", k.name())), db, k, es, 0)?;
        if full {
            write_rows(dest, &od.join(format!("fromGTF.novelJunction.{}.txt", k.name())), db, k, es, 1)?;
            write_rows(dest, &od.join(format!("fromGTF.novelSpliceSite.{}.txt", k.name())), db, k, es, 2)?;
        }
    }
    Ok(())
}

/// jcdb gene id string (as rMATS writes it) -> jcdb gene id
pub fn gene_rows(db: &JcDb) -> AHashMap<&str, u32> {
    db.genes.iter().enumerate().map(|(i, g)| (g.id.as_str(), i as u32)).collect()
}

/// Read one `fromGTF.<K>.txt` back. Effective lengths are recomputed from the coordinates; genes are found in the jcdb by their id
/// (`gene_rows`), else on no gene.
pub fn read_from_gtf(path: &Path, rows: &AHashMap<&str, u32>, kind: Kind, es: &mut EventSet, rl: i64, rl_jl: i64) -> Result<()> {
    let f = fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut rd = he_csv::ReaderBuilder::new().delimiter(b'\t').quoting(false).flexible(true).from_reader(BufReader::new(f));
    let nc = kind.n_coords();
    let mut out = Vec::new();
    let lay = he_rec::table::Layout::<EventHead>::positional();
    let hw = <EventHead as he_rec::Col>::WIDTH;
    let mut rec = he_csv::ByteRecord::new();
    let mut i = 0;
    while rd.read_byte_record(&mut rec)? {
        i += 1;
        if rec.len() < hw {
            bail!("{}:{}: bad event row", path.display(), i + 1);
        }
        let h = lay.read(rec.iter().take(hw)).with_context(|| format!("{}:{}: bad event row", path.display(), i + 1))?;
        let cs = rec
            .iter()
            .skip(hw)
            .map(|f| std::str::from_utf8(f).ok().and_then(|t| t.parse::<i64>().ok()).with_context(|| format!("{}:{}: bad event row", path.display(), i + 1)))
            .collect::<Result<Vec<i64>>>()?;
        if cs.len() < nc {
            bail!("{}:{}: expected {} coordinates, found {}", path.display(), i + 1, nc, cs.len());
        }
        let strand = h.strand as u8;
        let gi = es.gene_index(rows.get(h.gene_id.as_str()).copied().unwrap_or(NONE), crate::geom::Chr::of(&h.chr), strand);
        let mut c = [0i64; 8];
        c[..nc].copy_from_slice(&cs[..nc]);
        out.push(Event { id: h.id, kind, gene: gi, c, lens: event_lens(kind, &c, strand, rl, rl_jl), bam_tx: false, novel_ss: false });
    }
    es.ev[kind.idx()] = out;
    Ok(())
}

/// The ID column of an event file.
#[derive(he_rec::Rec, Default)]
struct EventId {
    #[rec("ID")]
    id: u32,
}

/// Mark the events listed in `fromGTF.novelJunction.<K>.txt` as read-derived (optional).
pub fn read_novel_flags(od: &Path, es: &mut EventSet) -> Result<()> {
    for k in Kind::ALL {
        for (label,is_ss) in [("novelJunction",false),("novelSpliceSite",true)] {
            let p=od.join(format!("fromGTF.{}.{}.txt",label,k.name()));
            if !p.exists() {continue;}
            let ids:AHashSet<u32>=he_rec::table::read_path::<EventId>(&p,Format::Tsv)?.into_iter().map(|r| r.id).collect();
            for e in &mut es.ev[k.idx()] {
                if is_ss {e.novel_ss=ids.contains(&e.id);e.bam_tx|=e.novel_ss;}
                else {e.bam_tx=ids.contains(&e.id);}
            }
        }
    }
    Ok(())
}

/// One row of `known_junctions.txt`.
#[derive(Clone, Debug, Default, he_rec::Rec)]
pub struct KnownRow {
    pub gene_id: String,
    pub jstart: i64,
    pub jend: i64,
}

/// `known_junctions.txt`: gene_id <TAB> jstart <TAB> jend
pub fn write_known(dest: &impl Dest, path: &Path, models: &[GeneModel]) -> Result<()> {
    let mut rows = Vec::new();
    for m in models {
        let mut v: Vec<(i64, i64)> = m.known.iter().copied().collect();
        v.sort_unstable();
        rows.extend(v.into_iter().map(|(a, b)| KnownRow { gene_id: m.gene.id.clone(), jstart: a, jend: b }));
    }
    Ok(dest.rows(path, Format::Tsv, &rows)?)
}

pub type KnownMap = AHashMap<u32, AHashSet<(i64, i64)>>;

/// Known junctions of the genes that appear in `es` (matched by their jcdb gene id).
pub fn read_known(path: &Path, db: &JcDb, es: &EventSet) -> Result<KnownMap> {
    let mut by_id: AHashMap<&str, Vec<u32>> = AHashMap::new();
    for (i, g) in es.genes.iter().enumerate() {
        by_id.entry(g.names(db).0).or_default().push(i as u32);
    }
    let mut out: KnownMap = AHashMap::new();
    for r in he_rec::table::read_path::<KnownRow>(path, Format::Tsv)? {
        if let Some(gis) = by_id.get(r.gene_id.as_str()) {
            for &gi in gis {
                out.entry(gi).or_default().insert((r.jstart, r.jend));
            }
        }
    }
    Ok(out)
}

/// Known junctions straight from in-memory gene models (gene index == model index).
pub fn known_from_models(models: &[GeneModel]) -> KnownMap {
    let mut out: KnownMap = AHashMap::new();
    for (i, m) in models.iter().enumerate() {
        if !m.known.is_empty() {
            out.insert(i as u32, m.known.clone());
        }
    }
    out
}
