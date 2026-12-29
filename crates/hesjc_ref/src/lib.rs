//! The annotation shared by all views: the gene models of a he_ref annotation file (`.hanno`, built beside the GTF on first
//! use) in memory, with lookup tables (`JcIndex`) derived on loading.
#![allow(non_snake_case)]
pub mod anno;
pub mod fasta;
pub mod gtf;

pub use gtf::Gene;

use hesjc_util::util::cache::Fp;
use hesjc_util::util::fmt::norm_chrom;
use hesjc_util::util::index::BucketIndex;
use he_hash::{AHashMap, AHashSet};
use anyhow::{bail, Context, Result};
use he_ref::anno::{AnnoFile, Sources};
use std::path::{Path, PathBuf};


/// Annotation class of a junction relative to the annotation (by strand when known). [R-LC-X4]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JClass {
    Annotated,
    /// both splice sites annotated, combination new
    NovelPair,
    NovelDonor,
    NovelAcceptor,
    NovelBoth,
}

impl JClass {
    pub fn name(self) -> &'static str {
        match self {
            JClass::Annotated => "annotated",
            JClass::NovelPair => "novel_pair",
            JClass::NovelDonor => "novel_donor",
            JClass::NovelAcceptor => "novel_acceptor",
            JClass::NovelBoth => "novel_both",
        }
    }
    pub fn is_annotated(self) -> bool {
        self == JClass::Annotated
    }
}

#[derive(Default)]
pub struct JcIndex {
    pub chrom_ids: AHashMap<String, u32>,
    /// chromosome id of every gene
    pub gene_cid: Vec<u32>,
    /// span of every gene (`Gene::span`)
    pub gene_span: Vec<(i64, i64)>,
    /// global id of the first transcript of every gene, plus the total at the end
    pub tx_first: Vec<u32>,
    pub genes: BucketIndex,
    /// annotated junction -> strand mask (1 '+', 2 '-') 
    pub junc: AHashMap<(u32, i64, i64), u8>,
    /// splice site -> mask: 1 left(js) '+', 2 left '-', 4 right(je) '+', 8 right '-' 
    pub site: AHashMap<(u32, i64), u8>,
    /// exon boundaries (any gene): starts and ends
    pub exon_start: AHashSet<(u32, i64)>,
    pub exon_end: AHashSet<(u32, i64)>,
}

#[derive(Default)]
pub struct JcDb {
    pub source: String,
    pub chroms: Vec<String>,
    pub genes: Vec<Gene>,
    pub ix: JcIndex,
}

fn smask(strand: u8) -> u8 {
    match strand {
        b'+' => 1,
        b'-' => 2,
        _ => 3,
    }
}

impl JcDb {
    /// Rebuild the lookup tables. [J-5, J-6, J-9]
    pub fn finish(&mut self) {
        let mut ix = JcIndex { tx_first: vec![0], ..Default::default() };
        for (i, c) in self.chroms.iter().enumerate() {
            ix.chrom_ids.insert(c.clone(), i as u32);
            ix.genes.chrom_id(c);
        }
        for (gi, g) in self.genes.iter_mut().enumerate() {
            // flags come with the models (the annotation file, or the caller's `reindex`); derived here when missing
            if g.exon_flags.len() == g.exons.len() {
                g.index();
            } else {
                g.reindex();
            }
            let cid = *ix.chrom_ids.get(g.chrom.name()).expect("gene chromosome in table");
            ix.gene_cid.push(cid);
            ix.tx_first.push(ix.tx_first.last().copied().unwrap_or(0) + g.txs.len() as u32);
            let (s, e) = g.span();
            ix.gene_span.push((s, e));
            ix.genes.insert(&g.chrom, s, e, gi as u32);
            let m = smask(g.strand);
            for &(js, je) in &g.introns() {
                *ix.junc.entry((cid, js, je)).or_insert(0) |= m;
                *ix.site.entry((cid, js)).or_insert(0) |= m;
                *ix.site.entry((cid, je)).or_insert(0) |= m << 2;
            }
            for &(s, e) in &g.exons {
                ix.exon_start.insert((cid, s));
                ix.exon_end.insert((cid, e));
            }
        }
        self.ix = ix;
    }

    pub fn chrom_id(&self, name: &str) -> Option<u32> {
        self.ix.chrom_ids.get(&norm_chrom(name)).copied()
    }
    /// Global tx id of transcript `i` of gene `g`.
    pub fn tx_id(&self, g: u32, i: u32) -> u32 {
        self.ix.tx_first[g as usize] + i
    }
    /// Gene id and index within the gene of the global tx id `t`.
    pub fn tx_gene(&self, t: u32) -> (u32, u32) {
        let g = self.ix.tx_first.partition_point(|&x| x <= t) - 1;
        (g as u32, t - self.ix.tx_first[g])
    }
    /// [`Gene::span`] of gene `g`, kept by the index.
    pub fn gene_span(&self, g: u32) -> (i64, i64) {
        self.ix.gene_span[g as usize]
    }
    pub fn gene_cid(&self, g: u32) -> u32 {
        self.ix.gene_cid[g as usize]
    }

    /// Genes whose span overlaps [s, e) on chromosome `cid`.
    pub fn genes_overlapping(&self, cid: u32, s: i64, e: i64) -> Vec<u32> {
        let mut out: Vec<u32> = Vec::new();
        self.genes_overlapping_into(cid, s, e, &mut out);
        out
    }

    /// [`genes_overlapping`](Self::genes_overlapping) into `out` (cleared first): a caller's buffer, no allocation per query.
    pub fn genes_overlapping_into(&self, cid: u32, s: i64, e: i64, out: &mut Vec<u32>) {
        out.clear();
        let mut b = s >> hesjc_util::util::index::BUCKET_SHIFT;
        let b1 = (e.max(s + 1) - 1) >> hesjc_util::util::index::BUCKET_SHIFT;
        while b <= b1 {
            for &g in self.ix.genes.query(cid, b << hesjc_util::util::index::BUCKET_SHIFT) {
                let (gs, ge) = self.ix.gene_span[g as usize];
                if gs < e && s < ge {
                    out.push(g);
                }
            }
            b += 1;
        }
        out.sort_unstable();
        out.dedup();
    }

    /// Genes containing the whole interval [s, e), optionally restricted to a strand.
    pub fn genes_containing(&self, cid: u32, s: i64, e: i64, strand: Option<u8>) -> Vec<u32> {
        self.ix
            .genes
            .query(cid, s)
            .iter()
            .copied()
            .filter(|&g| {
                let gg = &self.genes[g as usize];
                let (gs, ge) = self.ix.gene_span[g as usize];
                gs <= s && e <= ge && strand.map_or(true, |st| st == gg.strand)
            })
            .collect()
    }

    /// Strand mask of an annotated junction (0 when not annotated).
    pub fn junction_mask(&self, cid: u32, js: i64, je: i64) -> u8 {
        self.ix.junc.get(&(cid, js, je)).copied().unwrap_or(0)
    }
    pub fn site_mask(&self, cid: u32, pos: i64) -> u8 {
        self.ix.site.get(&(cid, pos)).copied().unwrap_or(0)
    }
    pub fn is_exon_start(&self, cid: u32, pos: i64) -> bool {
        self.ix.exon_start.contains(&(cid, pos))
    }
    pub fn is_exon_end(&self, cid: u32, pos: i64) -> bool {
        self.ix.exon_end.contains(&(cid, pos))
    }

    /// Strand implied by the annotation for a junction: from the junction itself, else from its
    /// splice sites; None when absent or ambiguous.
    pub fn annotated_strand(&self, cid: u32, js: i64, je: i64) -> Option<u8> {
        let pick = |m: u8| match m {
            1 => Some(b'+'),
            2 => Some(b'-'),
            _ => None,
        };
        let m = self.junction_mask(cid, js, je);
        if m != 0 {
            return pick(m);
        }
        let l = self.site_mask(cid, js) & 3;
        let r = (self.site_mask(cid, je) >> 2) & 3;
        let both = l & r;
        if both != 0 {
            return pick(both);
        }
        pick(l | r)
    }

    /// Annotation class of a junction on `strand` ('.' = either strand). [R-LC-X4]
    pub fn classify(&self, cid: u32, js: i64, je: i64, strand: u8) -> JClass {
        let sm = smask(strand);
        if self.junction_mask(cid, js, je) & sm != 0 {
            return JClass::Annotated;
        }
        let left = self.site_mask(cid, js) & sm != 0 || (self.is_exon_end(cid, js));
        let right = (self.site_mask(cid, je) >> 2) & sm != 0 || (self.is_exon_start(cid, je));
        match (left, right) {
            (true, true) => JClass::NovelPair,
            (false, false) => JClass::NovelBoth,
            (l, _) => {
                // the unknown site is the donor when it is the 5' end in transcription direction
                let left_is_donor = strand != b'-';
                let unknown_is_left = !l;
                if unknown_is_left == left_is_donor {
                    JClass::NovelDonor
                } else {
                    JClass::NovelAcceptor
                }
            }
        }
    }

    /// Flags of an annotated intron in gene `g` (0 when not annotated there).
    pub fn intron_flags(&self, g: u32, js: i64, je: i64) -> u8 {
        self.genes[g as usize].intron_flags.get(&(js, je)).copied().unwrap_or(0)
    }

    pub fn summary(&self) -> String {
        let n_tx: usize = self.genes.iter().map(|g| g.txs.len()).sum();
        let n_ex: usize = self.genes.iter().map(|g| g.exons.len()).sum();
        let count = |m: u16| -> usize { self.genes.iter().map(|g| g.exon_flags.iter().filter(|&&f| f & m != 0).count()).sum() };
        format!(
            "source={} genes={} transcripts={} unique_exons={} chromosomes={} annotated_junctions={} poison_exons={} term_overlap_exons={}",
            self.source,
            self.genes.len(),
            n_tx,
            n_ex,
            self.chroms.len(),
            self.ix.junc.len(),
            count(gtf::exf::POISON),
            count(gtf::exf::TERM_OVERLAP)
        )
    }

    /// The genes of a he_ref annotation file (of one chromosome, normalised name).
    pub fn of_anno(a: &AnnoFile, only_chrom: Option<&str>) -> JcDb {
        let (chroms, genes) = anno::genes(a, only_chrom);
        let mut db = JcDb { source: anno::source_of(a), chroms, genes, ix: JcIndex::default() };
        db.finish();
        db
    }

    /// An annotation as `open_anno` reads it; the fingerprint is the content of the gene models.
    pub fn load(path: &Path) -> Result<(Fp, JcDb)> {
        let db = JcDb::of_anno(&open_anno(path)?, None);
        Ok((Fp(db.content_fp()), db))
    }

    /// Open for random access (genes read by name or position).
    pub fn open(path: &Path) -> Result<anno::Anno> {
        Ok(anno::Anno::of_anno(open_anno(path)?))
    }
}

/// The annotation file a path names: a he_ref file (`.hanno`), a genome folder holding `anno.hanno`, or a GTF (plain or gzip;
/// its `.hanno` is built beside it when missing or stale).
pub fn open_anno(path: &Path) -> Result<AnnoFile> {
    let ctx = || path.display().to_string();
    if path.is_dir() {
        return AnnoFile::open(&path.join(he_ref::ANNO)).with_context(ctx);
    }
    let name = path.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    if name.ends_with(".jcdb") {
        bail!("{}: the old .jcdb is no longer read; give the GTF (its .hanno is built beside it) or a .hanno", path.display());
    }
    if name.ends_with(&format!(".{}", he_ref::anno::EXT)) {
        return AnnoFile::open(path).with_context(ctx);
    }
    AnnoFile::of(&Sources { gtf: path.to_path_buf(), ..Default::default() }, None).with_context(ctx)
}

impl JcDb {
    /// Identity of the gene models, whatever file they were read from.
    pub fn content_fp(&self) -> u64 {
        self.genes
            .iter()
            .fold(Fp::new("jcdb-content"), |f, g| g.exons.iter().fold(f.str(&g.id).str(&g.chrom).u64(g.strand as u64), |f, e| f.u64(e.0 as u64).u64(e.1 as u64)))
            .0
    }
}

/// Where the annotation file of a GTF lives: `<dir>/<gtf stem>.hanno`, `dir` = the configured folder (relative to the GTF
/// folder), else the GTF folder. One GTF has one file for every project on it.
pub fn default_path(gtf: &Path, dir: Option<&Path>) -> PathBuf {
    let p = Sources { gtf: gtf.to_path_buf(), ..Default::default() }.default_path();
    match (dir, p.file_name()) {
        (Some(d), Some(n)) => p.parent().unwrap_or(Path::new(".")).join(d).join(n),
        _ => p,
    }
}

/// GTF -> JcDb (the annotation file at its default place).
pub fn gtf__jcdb(gtf: &Path, only_chrom: Option<&str>) -> Result<JcDb> {
    load_or_build(gtf, only_chrom, None, false)
}

/// An annotation path -> JcDb. A GTF is read through its annotation file at `cache` (default: beside it), built when missing,
/// stale or `force`; any other path (`open_anno`) is read as it is.
pub fn load_or_build(gtf: &Path, only_chrom: Option<&str>, cache: Option<&Path>, force: bool) -> Result<JcDb> {
    let name = gtf.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let is_gtf = !gtf.is_dir() && (name.ends_with(".gtf") || name.ends_with(".gtf.gz") || name.ends_with(".gff") || name.ends_with(".gff.gz"));
    if !is_gtf {
        let db = JcDb::load(gtf)?.1;
        return Ok(match only_chrom {
            Some(c) => {
                let mut db = db;
                db.genes.retain(|g| g.chrom.name() == c);
                db.chroms.retain(|x| x == c);
                db.finish();
                db
            }
            None => db,
        });
    }
    let src = Sources { gtf: gtf.to_path_buf(), ..Default::default() };
    let a = if force {
        let p = cache.map_or_else(|| src.default_path(), Path::to_path_buf);
        he_ref::anno::build(&src, &p).with_context(|| p.display().to_string())?;
        AnnoFile::open(&p)?
    } else {
        AnnoFile::of(&src, cache)?
    };
    Ok(JcDb::of_anno(&a, only_chrom))
}

/// A main GTF with an added one (NCBI RefSeq, its assembly report and the genome for the splice-motif check) -> the merged
/// annotation file at `out` (default beside the main GTF), and its genes.
pub fn merged(src: &Sources, out: Option<&Path>) -> Result<(JcDb, Option<he_ref::anno::merge::Stat>)> {
    let p = out.map_or_else(|| src.default_path(), Path::to_path_buf);
    let built = he_ref::anno::build(src, &p).with_context(|| p.display().to_string())?;
    let a = AnnoFile::open(&p)?;
    Ok((JcDb::of_anno(&a, None), built.merge))
}

#[cfg(test)]
mod path_tests {
    use crate::*;

    #[test]
    fn default_path_follows_gtf_and_config() {
        let g = Path::new("/db/mm39/mm39.gtf.gz");
        assert_eq!(default_path(g, None), Path::new("/db/mm39/mm39.hanno"));
        assert_eq!(default_path(g, Some(Path::new("idx"))), Path::new("/db/mm39/idx/mm39.hanno"));
    }
}

#[cfg(test)]
mod tx_tests {
    use crate::*;

    #[test]
    fn transcript_ids_names_and_biotypes_round_trip() {
        let dir = std::env::temp_dir().join(format!("hesjc_ref_tx_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let gtf = dir.join("t.gtf");
        let a = |t: &str, n: &str, b: &str| format!("gene_id \"G1\"; transcript_id \"{t}\"; gene_name \"AAA\"; transcript_name \"{n}\"; gene_biotype \"protein_coding\"; transcript_biotype \"{b}\";");
        let t1 = a("T1", "AAA-201", "protein_coding") + " tag \"MANE_Select\";";
        let t2 = a("T2", "AAA-202", "nonsense_mediated_decay");
        let rows = [
            format!("chr1\tx\texon\t100\t200\t.\t+\t.\t{t1} exon_id \"E1\";"),
            format!("chr1\tx\tCDS\t150\t200\t.\t+\t0\t{t1} protein_id \"P1\";"),
            format!("chr1\tx\texon\t300\t400\t.\t+\t.\t{t1} exon_id \"E3\";"),
            format!("chr1\tx\tCDS\t300\t350\t.\t+\t0\t{t1} protein_id \"P1\";"),
            format!("chr1\tx\tstop_codon\t351\t353\t.\t+\t0\t{t1}"),
            format!("chr1\tx\texon\t100\t200\t.\t+\t.\t{t2} exon_id \"E1\";"),
            format!("chr1\tx\texon\t250\t260\t.\t+\t.\t{t2} exon_id \"E2\";"),
            format!("chr1\tx\texon\t300\t400\t.\t+\t.\t{t2} exon_id \"E3\";"),
        ];
        std::fs::write(&gtf, rows.join("\n") + "\n").unwrap();
        gtf__jcdb(&gtf, None).unwrap();
        let (_, back) = JcDb::load(&dir.join("t.hanno")).unwrap();
        let g = &back.genes[0];
        assert_eq!(g.tx_ids, vec!["T1", "T2"]);
        assert_eq!(g.tx_names, vec!["AAA-201", "AAA-202"]);
        assert_eq!(g.tx_biotype_names, vec!["protein_coding", "nonsense_mediated_decay"]);
        assert_eq!(g.biotype_name, "protein_coding");
        assert_eq!(g.exon_ids, vec!["E1", "E2", "E3"]);
        assert_eq!(g.tx_protein_ids[0], "P1");
        assert_eq!(g.tx_cds[0], Some((149, 350)));
        assert_eq!(g.tx_stop_codon[0], Some((350, 353)));
        assert_eq!(g.main_tx, Some(0));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
