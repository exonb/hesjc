//! Streaming GTF reader: `exon` and `CDS` records -> per-gene exon / transcript models in 0-based
//! half-open coordinates, transcript biotypes / tags / CDS spans and the derived exon / intron
//! flags. [J-1..J-4, J-11..J-14]
use hesjc_util::util::fmt::norm_chrom;
use he_hash::AHashMap;
use anyhow::{anyhow, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

/// Biotype codes.
pub mod bio {
    pub const OTHER: u8 = 0;
    pub const CODING: u8 = 1;
    pub const NMD: u8 = 2;
    pub const RETAINED_INTRON: u8 = 3;
    pub const LNC: u8 = 4;
    pub fn code(s: &str) -> u8 {
        match s.trim_matches('"') {
            "protein_coding" => CODING,
            "nonsense_mediated_decay" => NMD,
            "retained_intron" => RETAINED_INTRON,
            "lncRNA" | "lincRNA" | "antisense" => LNC,
            _ => OTHER,
        }
    }
    pub fn name(c: u8) -> &'static str {
        match c {
            CODING => "protein_coding",
            NMD => "nonsense_mediated_decay",
            RETAINED_INTRON => "retained_intron",
            LNC => "lncRNA",
            _ => "other",
        }
    }
}

/// Transcript tag flags.
pub mod txf {
    pub const CANONICAL: u8 = 1;
    pub const BASIC: u8 = 2;
    pub const MANE: u8 = 4;
    /// in the NCBI RefSeq annotation merged in (`merge`): added from it, or a base transcript with the same intron chain
    pub const REFSEQ: u8 = 8;
    /// an NCBI model (XM / XR) added from RefSeq
    pub const PREDICTED: u8 = 16;
}

/// Exon flags.
pub mod exf {
    pub const CODING: u16 = 1;
    pub const NMD: u16 = 2;
    /// internal exon of an NMD transcript, absent from every protein-coding transcript
    pub const POISON: u16 = 4;
    /// only in retained_intron transcripts
    pub const RI_TX: u16 = 8;
    /// first / last exon in every transcript containing it
    pub const TERMINAL_ONLY: u16 = 16;
    /// terminal in some transcript and overlapping an internal exon of another one
    pub const TERM_OVERLAP: u16 = 32;
    pub const IN_CDS: u16 = 64;
    pub const TERMINAL: u16 = 128;
    pub const INTERNAL: u16 = 256;
}

/// Annotated intron flags.
pub mod inf {
    /// first or last intron of every transcript containing it
    pub const TERM: u8 = 1;
    /// TERM and attached to a TERM_OVERLAP terminal exon
    pub const TERM_OVERLAP: u8 = 2;
}

#[derive(Clone, Debug, Default)]
pub struct Gene {
    /// gene_id exactly as written in the GTF attribute value (quotes included, like rMATS)
    pub id: String,
    /// gene_name value (quotes included) or "NA"
    pub name: String,
    /// chromosome with "chr" prefix (`geom::Chr`, 2 bytes)
    pub chrom: hesjc_util::geom::Chr,
    pub strand: u8,
    /// unique exons, 0-based half-open [s, e), sorted
    pub exons: Vec<(i64, i64)>,
    /// transcripts as ascending (genomic order) lists of indices into `exons`
    pub txs: Vec<Vec<u32>>,
    /// gene biotype code (`bio::*`)
    pub biotype: u8,
    /// per transcript: biotype code, tag flags (`txf::*`), CDS span
    pub tx_bio: Vec<u8>,
    pub tx_flags: Vec<u8>,
    pub tx_cds: Vec<Option<(i64, i64)>>,
    /// exon end -> exon indices ascending (rebuilt by `reindex`)
    pub by_end: AHashMap<i64, Vec<u32>>,
    /// exon start -> exon indices ascending (rebuilt by `reindex`)
    pub by_start: AHashMap<i64, Vec<u32>>,
    /// per exon flags (`exf::*`, rebuilt by `reindex`)
    pub exon_flags: Vec<u16>,
    /// annotated intron -> flags (`inf::*`, rebuilt by `reindex`)
    pub intron_flags: AHashMap<(i64, i64), u8>,
    /// per transcript: transcript_id and transcript_name without quotes ("" when the GTF has none), and the transcript
    /// biotype as written; the gene biotype as written.
    pub tx_ids: Vec<String>,
    pub tx_names: Vec<String>,
    pub tx_biotype_names: Vec<String>,
    pub biotype_name: String,
    /// exon_id of each unique exon (the first one the GTF gives for those coordinates; "" when none)
    pub exon_ids: Vec<String>,
    /// per transcript: protein_id, ccds_id, and the start / stop codon spans (0-based half-open; Ensembl's CDS records leave
    /// the stop codon out)
    pub tx_protein_ids: Vec<String>,
    pub tx_ccds: Vec<String>,
    pub tx_start_codon: Vec<Option<(i64, i64)>>,
    pub tx_stop_codon: Vec<Option<(i64, i64)>>,
    /// the gene's main transcript: MANE Select, else Ensembl canonical, else the longest CDS, else the longest transcript
    pub main_tx: Option<u32>,
}

impl Gene {
    /// (min exon start, max exon end)
    pub fn span(&self) -> (i64, i64) {
        let s = self.exons.first().map(|e| e.0).unwrap_or(0);
        let e = self.exons.iter().map(|e| e.1).max().unwrap_or(0);
        (s, e)
    }
    pub fn exon_index(&self, ex: (i64, i64)) -> Option<u32> {
        self.exons.binary_search(&ex).ok().map(|i| i as u32)
    }
    /// gene_id without quotes
    pub fn id_clean(&self) -> &str {
        self.id.trim_matches('"')
    }
    pub fn name_clean(&self) -> &str {
        self.name.trim_matches('"')
    }
    pub fn reindex(&mut self) {
        let mut by_end: AHashMap<i64, Vec<u32>> = AHashMap::new();
        let mut by_start: AHashMap<i64, Vec<u32>> = AHashMap::new();
        for (i, e) in self.exons.iter().enumerate() {
            by_end.entry(e.1).or_default().push(i as u32);
            by_start.entry(e.0).or_default().push(i as u32);
        }
        self.by_end = by_end;
        self.by_start = by_start;
        self.derive_flags();
    }
    /// Exon and intron flags from the transcript biotypes. [J-13, J-14]
    fn derive_flags(&mut self) {
        let n = self.exons.len();
        let mut f = vec![0u16; n];
        let mut n_tx = vec![0u32; n];
        let mut n_ri = vec![0u32; n];
        let mut n_term = vec![0u32; n];
        for (t, tx) in self.txs.iter().enumerate() {
            let b = self.tx_bio.get(t).copied().unwrap_or(bio::OTHER);
            let last = tx.len().saturating_sub(1);
            for (k, &x) in tx.iter().enumerate() {
                let x = x as usize;
                let terminal = k == 0 || k == last;
                n_tx[x] += 1;
                if terminal {
                    n_term[x] += 1;
                    f[x] |= exf::TERMINAL;
                } else {
                    f[x] |= exf::INTERNAL;
                }
                match b {
                    bio::CODING => f[x] |= exf::CODING,
                    bio::NMD => {
                        f[x] |= exf::NMD;
                        if !terminal {
                            f[x] |= exf::POISON;
                        }
                    }
                    bio::RETAINED_INTRON => n_ri[x] += 1,
                    _ => {}
                }
            }
        }
        let cds: Vec<(i64, i64)> = self.coding_cds().collect();
        for x in 0..n {
            if f[x] & exf::CODING != 0 {
                f[x] &= !exf::POISON;
            }
            if n_tx[x] > 0 && n_ri[x] == n_tx[x] {
                f[x] |= exf::RI_TX;
            }
            if n_tx[x] > 0 && n_term[x] == n_tx[x] {
                f[x] |= exf::TERMINAL_ONLY;
            }
            let (s, e) = self.exons[x];
            if cds.iter().any(|&(a, b)| a < e && s < b) {
                f[x] |= exf::IN_CDS;
            }
        }
        // POISON: a distinct exon, not a splice-site variant of a coding exon
        let coding: Vec<(i64, i64)> = (0..n).filter(|&x| f[x] & exf::CODING != 0).map(|x| self.exons[x]).collect();
        for x in 0..n {
            if f[x] & exf::POISON != 0 {
                let (s, e) = self.exons[x];
                if coding.iter().any(|&(a, b)| a < e && s < b) {
                    f[x] &= !exf::POISON;
                }
            }
        }
        // long / short transcripts: a terminal exon overlapping another transcript's internal exon
        for x in 0..n {
            if f[x] & exf::TERMINAL == 0 {
                continue;
            }
            let (s, e) = self.exons[x];
            for y in 0..n {
                let (a, b) = self.exons[y];
                if a >= e {
                    break;
                }
                if y != x && f[y] & exf::INTERNAL != 0 && s < b {
                    f[x] |= exf::TERM_OVERLAP;
                    break;
                }
            }
        }
        // introns: (tx count, terminal count, attached to a TERM_OVERLAP terminal exon)
        let mut im: AHashMap<(i64, i64), (u32, u32, bool)> = AHashMap::new();
        for tx in &self.txs {
            if tx.len() < 2 {
                continue;
            }
            let last = tx.len() - 2;
            for k in 0..=last {
                let (x, y) = (tx[k] as usize, tx[k + 1] as usize);
                let e = im.entry((self.exons[x].1, self.exons[y].0)).or_insert((0, 0, false));
                e.0 += 1;
                if k == 0 || k == last {
                    e.1 += 1;
                    e.2 |= (k == 0 && f[x] & exf::TERM_OVERLAP != 0) || (k == last && f[y] & exf::TERM_OVERLAP != 0);
                }
            }
        }
        self.intron_flags = im
            .into_iter()
            .filter(|(_, v)| v.1 == v.0)
            .map(|(k, v)| (k, inf::TERM | if v.2 { inf::TERM_OVERLAP } else { 0 }))
            .collect();
        self.exon_flags = f;
    }
    pub fn exon_flag(&self, ex: (i64, i64)) -> u16 {
        self.exon_index(ex).map(|i| self.exon_flags[i as usize]).unwrap_or(0)
    }
    /// Union of the flags of all annotated exons overlapping [s, e).
    pub fn exon_flags_overlapping(&self, s: i64, e: i64) -> u16 {
        let mut m = 0u16;
        for (i, &(a, b)) in self.exons.iter().enumerate() {
            if a >= e {
                break;
            }
            if s < b {
                m |= self.exon_flags[i];
            }
        }
        m
    }
    /// CDS spans of the protein-coding transcripts.
    pub fn coding_cds(&self) -> impl Iterator<Item = (i64, i64)> + '_ {
        self.tx_cds.iter().enumerate().filter(|(t, _)| self.tx_bio.get(*t) == Some(&bio::CODING)).filter_map(|(_, c)| *c)
    }
    /// First exons (in transcription direction) of all transcripts.
    pub fn first_exons(&self) -> Vec<u32> {
        let mut v: Vec<u32> = self
            .txs
            .iter()
            .filter_map(|t| if self.strand == b'-' { t.last().copied() } else { t.first().copied() })
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    }
    /// Last exons (in transcription direction) of all transcripts.
    pub fn last_exons(&self) -> Vec<u32> {
        let mut v: Vec<u32> = self
            .txs
            .iter()
            .filter_map(|t| if self.strand == b'-' { t.first().copied() } else { t.last().copied() })
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    }
    /// Annotated introns (js, je) of this gene, sorted and unique.
    pub fn introns(&self) -> Vec<(i64, i64)> {
        let mut v: Vec<(i64, i64)> = Vec::new();
        for tx in &self.txs {
            for w in tx.windows(2) {
                v.push((self.exons[w[0] as usize].1, self.exons[w[1] as usize].0));
            }
        }
        v.sort_unstable();
        v.dedup();
        v
    }
    /// Annotated retained intron (js, je), the rMATS rule (fromGTF RI): annotated exons (s, js) and (je, e) and the long
    /// exon (s, e) with both ends aligned to them; the splicing between the two short exons may be annotated or observed.
    pub fn ri_annotated(&self, js: i64, je: i64) -> bool {
        // the rule for retained introns (the long exon (up.start, down.end) with both ends aligned)
        let ex = &self.exons;
        ex.iter().filter(|a| a.1 == js).any(|&a| ex.iter().filter(|b| b.0 == je).any(|&b| a.1 < b.0 && ex.contains(&(a.0, b.1))))
    }
    /// Is the gap [a, b) between two splice-graph exons covered by one annotated exon reaching into
    /// both neighbours (annotated intron retention)? [R-MJ-G5]
    pub fn gap_retained(&self, a: i64, b: i64) -> bool {
        self.exons.iter().any(|&(s, e)| s < a && e > b)
    }
}

struct Build {
    name: String,
    chrom: String,
    strand: u8,
    strand_votes: [u32; 2],
    biotype: u8,
    tx_ix: HashMap<String, usize>,
    txs: Vec<Vec<(i64, i64)>>,
    tx_bio: Vec<u8>,
    tx_flags: Vec<u8>,
    /// CDS spans by transcript id (CDS lines may precede exon lines)
    cds: HashMap<String, (i64, i64)>,
    biotype_name: String,
    tx_ids: Vec<String>,
    tx_names: Vec<String>,
    tx_biotype_names: Vec<String>,
    /// per transcript: (exon, exon_id) as read
    tx_exon_ids: Vec<Vec<((i64, i64), String)>>,
    tx_ccds: Vec<String>,
    /// by transcript id: protein_id, start codon, stop codon (these lines may precede the exon lines)
    protein: HashMap<String, String>,
    start: HashMap<String, (i64, i64)>,
    stop: HashMap<String, (i64, i64)>,
}

struct Attrs<'a> {
    gid: &'a str,
    tid: &'a str,
    gname: &'a str,
    gbio: u8,
    tbio: u8,
    tflags: u8,
    tname: &'a str,
    gbio_s: &'a str,
    tbio_s: &'a str,
    exon_id: &'a str,
    protein_id: &'a str,
    ccds_id: &'a str,
}

/// gene_id / transcript_id / gene_name (values keep their quotes), biotypes and tags. [J-1, J-11]
fn parse_attrs(attr: &str) -> Attrs<'_> {
    let mut a = Attrs { gid: "", tid: "", gname: "NA", gbio: bio::OTHER, tbio: bio::OTHER, tflags: 0, tname: "", gbio_s: "", tbio_s: "", exon_id: "", protein_id: "", ccds_id: "" };
    for part in attr.split(';') {
        let t = part.trim();
        let mut it = t.splitn(2, ' ');
        let key = it.next().unwrap_or("");
        let val = it.next().unwrap_or("").trim();
        if val.is_empty() {
            continue;
        }
        match key {
            "gene_id" => a.gid = val,
            "transcript_id" => a.tid = val,
            "gene_name" => a.gname = val,
            "transcript_name" => a.tname = val,
            "exon_id" => a.exon_id = val,
            "protein_id" => a.protein_id = val,
            "ccds_id" => a.ccds_id = val,
            "gene_biotype" | "gene_type" => {
                a.gbio = bio::code(val);
                a.gbio_s = val;
            }
            "transcript_biotype" | "transcript_type" => {
                a.tbio = bio::code(val);
                a.tbio_s = val;
            }
            "tag" => match val.trim_matches('"') {
                "Ensembl_canonical" => a.tflags |= txf::CANONICAL,
                "basic" | "gencode_basic" => a.tflags |= txf::BASIC,
                "MANE_Select" => a.tflags |= txf::MANE,
                _ => {}
            },
            _ if key.eq_ignore_ascii_case("gene_id") => a.gid = val,
            _ if key.eq_ignore_ascii_case("transcript_id") => a.tid = val,
            _ if key.eq_ignore_ascii_case("gene_name") => a.gname = val,
            _ => {}
        }
    }
    a
}

/// Read a GTF. `only_chrom`: keep a single chromosome (normalised name), for quick runs.
pub fn read_gtf(path: &str, only_chrom: Option<&str>) -> Result<Vec<Gene>> {
    let f = File::open(path).with_context(|| format!("open gtf {}", path))?;
    let mut rd = BufReader::with_capacity(1 << 22, f);
    let mut genes: HashMap<String, Build> = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        if rd.read_line(&mut line)? == 0 {
            break;
        }
        let t = line.trim_end();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut f = t.splitn(9, '\t');
        let (c0, _c1, c2, c3, c4, _c5, c6, _c7, c8) =
            (f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next());
        let (c0, c2, c3, c4, c6, c8) = match (c0, c2, c3, c4, c6, c8) {
            (Some(a), Some(b), Some(c), Some(d), Some(e), Some(g)) => (a, b, c, d, e, g),
            _ => continue,
        };
        let is_cds = c2 == "CDS";
        let codon = c2 == "start_codon" || c2 == "stop_codon";
        if c2 != "exon" && !is_cds && !codon {
            continue;
        }
        let chrom = norm_chrom(c0);
        if let Some(c) = only_chrom {
            if chrom != c {
                continue;
            }
        }
        let at = parse_attrs(c8);
        if at.gid.is_empty() || at.tid.is_empty() {
            continue;
        }
        let s1: i64 = c3.parse().map_err(|_| anyhow!("bad GTF start: {}", c3))?;
        let e1: i64 = c4.parse().map_err(|_| anyhow!("bad GTF end: {}", c4))?;
        let strand = c6.as_bytes().first().copied().unwrap_or(b'.');
        let g = genes.entry(at.gid.to_string()).or_insert_with(|| Build {
            name: at.gname.to_string(),
            chrom: chrom.clone(),
            strand,
            strand_votes: [0, 0],
            biotype: at.gbio,
            tx_ix: HashMap::new(),
            txs: Vec::new(),
            tx_bio: Vec::new(),
            tx_flags: Vec::new(),
            cds: HashMap::new(),
            biotype_name: at.gbio_s.trim_matches('"').to_string(),
            tx_ids: Vec::new(),
            tx_names: Vec::new(),
            tx_biotype_names: Vec::new(),
            tx_exon_ids: Vec::new(),
            tx_ccds: Vec::new(),
            protein: HashMap::new(),
            start: HashMap::new(),
            stop: HashMap::new(),
        });
        // 1-based inclusive -> 0-based half-open
        let ex = (s1 - 1, e1);
        if is_cds {
            let c = g.cds.entry(at.tid.to_string()).or_insert(ex);
            c.0 = c.0.min(ex.0);
            c.1 = c.1.max(ex.1);
            if !at.protein_id.is_empty() {
                g.protein.entry(at.tid.to_string()).or_insert_with(|| at.protein_id.trim_matches('"').to_string());
            }
            continue;
        }
        if codon {
            // a codon split by an intron has two records: keep the span
            let m = if c2 == "start_codon" { &mut g.start } else { &mut g.stop };
            let c = m.entry(at.tid.to_string()).or_insert(ex);
            c.0 = c.0.min(ex.0);
            c.1 = c.1.max(ex.1);
            continue;
        }
        match strand {
            b'+' => g.strand_votes[0] += 1,
            b'-' => g.strand_votes[1] += 1,
            _ => {}
        }
        match g.tx_ix.get(at.tid) {
            Some(&i) => {
                g.txs[i].push(ex);
                g.tx_exon_ids[i].push((ex, at.exon_id.trim_matches('"').to_string()));
            }
            None => {
                g.tx_exon_ids.push(vec![(ex, at.exon_id.trim_matches('"').to_string())]);
                g.tx_ccds.push(at.ccds_id.trim_matches('"').to_string());
                g.tx_ix.insert(at.tid.to_string(), g.txs.len());
                g.txs.push(vec![ex]);
                g.tx_bio.push(at.tbio);
                g.tx_flags.push(at.tflags);
                g.tx_ids.push(at.tid.trim_matches('"').to_string());
                g.tx_names.push(at.tname.trim_matches('"').to_string());
                g.tx_biotype_names.push(at.tbio_s.trim_matches('"').to_string());
            }
        }
    }
    let mut out: Vec<Gene> = genes.into_iter().filter(|(_, b)| !b.txs.is_empty()).map(|(id, b)| finalize(id, b)).collect();
    out.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.exons[0].0.cmp(&b.exons[0].0)).then(a.id.cmp(&b.id)));
    Ok(out)
}

fn finalize(id: String, mut b: Build) -> Gene {
    // strand by majority when a gene has records on both strands
    if b.strand_votes[0] > 0 && b.strand_votes[1] > 0 {
        eprintln!("WARNING: gene {} has exons on both strands; using the majority", id);
        b.strand = if b.strand_votes[0] >= b.strand_votes[1] { b'+' } else { b'-' };
    }
    let mut all: Vec<(i64, i64)> = Vec::new();
    for tx in b.txs.iter_mut() {
        tx.sort_unstable();
        tx.dedup();
        all.extend_from_slice(tx);
    }
    all.sort_unstable();
    all.dedup();
    let txs: Vec<Vec<u32>> = b.txs.iter().map(|tx| tx.iter().map(|e| all.binary_search(e).unwrap() as u32).collect()).collect();
    let mut tx_cds: Vec<Option<(i64, i64)>> = vec![None; txs.len()];
    let mut tx_protein_ids = vec![String::new(); txs.len()];
    let mut tx_start_codon: Vec<Option<(i64, i64)>> = vec![None; txs.len()];
    let mut tx_stop_codon: Vec<Option<(i64, i64)>> = vec![None; txs.len()];
    for (tid, &i) in &b.tx_ix {
        tx_cds[i] = b.cds.get(tid).copied();
        tx_protein_ids[i] = b.protein.get(tid).cloned().unwrap_or_default();
        tx_start_codon[i] = b.start.get(tid).copied();
        tx_stop_codon[i] = b.stop.get(tid).copied();
    }
    // one exon_id per unique exon: the first non-empty one given for its coordinates
    let mut exon_ids = vec![String::new(); all.len()];
    for v in &b.tx_exon_ids {
        for (ex, id) in v {
            let i = all.binary_search(ex).unwrap();
            if exon_ids[i].is_empty() && !id.is_empty() {
                exon_ids[i] = id.clone();
            }
        }
    }
    let tx_len = |t: usize| -> i64 { txs[t].iter().map(|&e| all[e as usize].1 - all[e as usize].0).sum() };
    let main_tx = (0..txs.len())
        .max_by_key(|&t| {
            let f = b.tx_flags[t];
            let cds_len: i64 = tx_cds[t].map_or(0, |(cs, ce)| txs[t].iter().map(|&e| (all[e as usize].1.min(ce) - all[e as usize].0.max(cs)).max(0)).sum());
            (f & txf::MANE != 0, f & txf::CANONICAL != 0, cds_len, tx_len(t), std::cmp::Reverse(t))
        })
        .map(|t| t as u32);
    let mut g = Gene {
        id,
        name: b.name,
        chrom: hesjc_util::geom::Chr::of(&b.chrom),
        strand: b.strand,
        exons: all,
        txs,
        biotype: b.biotype,
        tx_bio: b.tx_bio,
        tx_flags: b.tx_flags,
        tx_cds,
        tx_ids: b.tx_ids,
        tx_names: b.tx_names,
        tx_biotype_names: b.tx_biotype_names,
        biotype_name: b.biotype_name,
        exon_ids,
        tx_protein_ids,
        tx_ccds: b.tx_ccds,
        tx_start_codon,
        tx_stop_codon,
        main_tx,
        ..Default::default()
    };
    g.reindex();
    g
}
