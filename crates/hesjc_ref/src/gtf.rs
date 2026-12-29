//! The gene models of a jcdb (read from a he_ref annotation file, `anno`): exons / transcripts in 0-based
//! half-open coordinates, transcript biotypes / tags / CDS spans and the derived exon / intron
//! flags. [J-1..J-4, J-11..J-14]
use he_hash::AHashMap;

/// Biotype codes.
pub mod bio {
    pub use he_ref::anno::model::bio::*;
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

/// Exon flags (`exf`) and annotated intron flags (`inf`): those of the annotation file.
pub use he_ref::anno::derive::{exf, inf};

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
    /// Lookup maps and exon / intron flags, after the models were made or changed.
    pub fn reindex(&mut self) {
        self.index();
        let cds: Vec<(i64, i64)> = self.coding_cds().collect();
        let (f, iv) = he_ref::anno::derive::gene_flags(&self.exons, &self.txs, &self.tx_bio, &cds);
        self.exon_flags = f;
        self.intron_flags = iv.into_iter().filter(|x| x.1 != 0).collect();
    }
    /// Lookup maps only (the flags are already there: read from the annotation file).
    pub fn index(&mut self) {
        let mut by_end: AHashMap<i64, Vec<u32>> = AHashMap::new();
        let mut by_start: AHashMap<i64, Vec<u32>> = AHashMap::new();
        for (i, e) in self.exons.iter().enumerate() {
            by_end.entry(e.1).or_default().push(i as u32);
            by_start.entry(e.0).or_default().push(i as u32);
        }
        self.by_end = by_end;
        self.by_start = by_start;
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

