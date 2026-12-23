//! `features/` tables.
use super::novel::bound;
use super::Feat;
use crate::indexer::jcdb::JcDb;
use crate::util::coord::{junctions, strand_char};
use crate::util::fmt::num;
use anyhow::Result;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::Path;
use crate::util::table::{CsvSink, Format, Na, Num, Sink, Writer, B01};
use he_rec::Rec;

/// A new file (its directory created) behind a buffer.
fn create(path: &Path) -> Result<BufWriter<fs::File>> {
    if let Some(d) = path.parent() {
        fs::create_dir_all(d)?;
    }
    Ok(BufWriter::new(fs::File::create(path)?))
}

/// per-sample depth columns
fn depths(v: &[f32]) -> Vec<Num> {
    v.iter().map(|&d| Num(d as f64)).collect()
}

fn med(v: &[f32]) -> f64 {
    let mut x: Vec<f64> = v.iter().map(|&a| a as f64).filter(|a| a.is_finite()).collect();
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if x.is_empty() {
        f64::NAN
    } else if x.len() % 2 == 1 {
        x[x.len() / 2]
    } else {
        0.5 * (x[x.len() / 2 - 1] + x[x.len() / 2])
    }
}

/// `library_types.csv`
#[derive(Rec, Debug, Clone, Default)]
pub struct LibRow {
    pub sample: String,
    pub lib_type: String,
    pub plus_first_reads: u64,
    pub minus_first_reads: u64,
    pub fraction_plus_first: Num,
    pub insufficient: B01,
}

/// Per-sample library type used by the strand check.
pub fn write_libs(path: &Path, f: &Feat) -> Result<()> {
    write_lib_guesses(path, &f.samples, &f.libs)
}

/// [`write_libs`] into any table sink
pub fn libs_to<S: Sink>(s: S, f: &Feat) -> Result<S::Out> {
    lib_guesses_to(s, &f.samples, &f.libs)
}

/// `write_libs` from the library guesses alone (a run without the feature stage)
pub fn write_lib_guesses(path: &Path, samples: &[String], libs: &[super::LibGuess]) -> Result<()> {
    lib_guesses_to(CsvSink::new(create(path)?, Format::Csv), samples, libs)?.flush()?;
    Ok(())
}

/// [`write_lib_guesses`] into any table sink
pub fn lib_guesses_to<S: Sink>(s: S, samples: &[String], libs: &[super::LibGuess]) -> Result<S::Out> {
    let mut t = Writer::to::<LibRow>(s, &[])?;
    for (s, l) in samples.iter().zip(libs) {
        let tot = (l.plus_first + l.minus_first).max(1) as f64;
        t.row(&LibRow {
            sample: s.clone(),
            lib_type: l.lib.name().into(),
            plus_first_reads: l.plus_first as u64,
            minus_first_reads: l.minus_first as u64,
            fraction_plus_first: Num(l.plus_first as f64 / tot),
            insufficient: B01(l.insufficient),
        })?;
    }
    Ok(t.into_inner()?)
}

/// `novel_exons.csv`, then one `depth_<sample>` column per sample
#[derive(Rec, Debug, Clone, Default)]
pub struct NovelRow {
    pub region_0b: String,
    pub strand: char,
    pub gene_id: Na<String>,
    pub gene_symbol: Na<String>,
    pub length: i64,
    pub microexon: B01,
    pub bound: String,
    pub flags: Na<String>,
    pub supported: B01,
    pub n_peak_samples: usize,
    pub fold_median: Num,
    pub fold_max: Num,
    pub junction_reads: Num,
    pub left_junctions_0b: String,
    pub right_junctions_0b: String,
}

pub fn write_novel(path: &Path, db: &JcDb, f: &Feat) -> Result<()> {
    novel_to(CsvSink::new(create(path)?, Format::Csv), db, f)?.flush()?;
    Ok(())
}

/// [`write_novel`] into any table sink
pub fn novel_to<S: Sink>(s: S, db: &JcDb, f: &Feat) -> Result<S::Out> {
    let ds: Vec<String> = f.samples.iter().map(|s| format!("depth_{}", s)).collect();
    let mut t = Writer::to::<NovelRow>(s, &ds)?;
    for n in &f.novel {
        let gg = n.gene.map(|g| &db.genes[g as usize]);
        let fmax = n.fold.iter().fold(f32::NAN, |a, &b| a.max(b));
        let r = NovelRow {
            region_0b: format!("{}:{}-{}", db.chroms[n.cid as usize], n.s, n.e),
            strand: strand_char(n.strand),
            gene_id: Na(gg.map(|g| g.id_clean().into())),
            gene_symbol: Na(gg.map(|g| g.name_clean().into())),
            length: n.len() as i64,
            microexon: B01(n.microexon),
            bound: bound::name(n.bound).into(),
            flags: Na(n.short_est.then(|| "short_est".into())),
            supported: B01(n.supported),
            n_peak_samples: n.n_peak as usize,
            fold_median: Num(med(&n.fold)),
            fold_max: Num(fmax as f64),
            junction_reads: Num(n.reads),
            left_junctions_0b: junctions(&n.left_j),
            right_junctions_0b: junctions(&n.right_j),
        };
        t.row_with(&r, &depths(&n.depth))?;
    }
    Ok(t.into_inner()?)
}

/// `junctions.csv.gz`, then one `bg_<sample>` column per sample
#[derive(Rec, Debug, Clone, Default)]
pub struct GtfRow {
    pub seqname: String,
    pub source: String,
    pub feature: String,
    pub start: i64,
    pub end: i64,
    pub score: String,
    pub strand: char,
    pub frame: String,
    pub attribute: String,
}

/// `detect_novel` normal / aggressive: the novel exon candidates as GTF, every exon in a small transcript with its flanking exons so the file can be
/// loaded as annotation (`detect_novel: <file.gtf>`). `supported_only` keeps the exons with a coverage peak; otherwise all candidates are written.
/// Flanking exons are the annotated exons of the gene that end at / start at the junction, else a 1 nt stub. GTF is 1-based inclusive, the table is 0-based.
pub fn write_novel_gtf(path: &Path, db: &JcDb, f: &Feat) -> Result<usize> {
    if let Some(d) = path.parent() {
        fs::create_dir_all(d)?;
    }
    let mut w = BufWriter::new(fs::File::create(path)?);
    writeln!(w, "{NOVEL_GTF_NOTE}")?;
    let (n, text) = novel_gtf_to(CsvSink::new(Vec::new(), Format::Tsv), db, f)?;
    // the file has no header line: the sink's first line is dropped
    let at = text.iter().position(|&b| b == b'\n').map_or(text.len(), |i| i + 1);
    w.write_all(&text[at..])?;
    w.flush()?;
    Ok(n)
}

/// the comment line that starts the novel exon GTF (a table of the run records it as its head: `Head::Line`)
pub const NOVEL_GTF_NOTE: &str = "#!hesjc novel exons: all candidates, attribute supported = with a coverage peak; unverified, not an annotation";

/// [`write_novel_gtf`]'s rows (the [`GtfRow`] columns, the first line of a text sink being their names) into `s`; the candidates' count and the sink's result.
pub fn novel_gtf_to<S: Sink>(s: S, db: &JcDb, f: &Feat) -> Result<(usize, S::Out)> {
    let mut t = Writer::to::<GtfRow>(s, &[])?;
    let mut n_out = 0usize;
    for (k, n) in f.novel.iter().enumerate() {
        let chrom = &db.chroms[n.cid as usize];
        let st = strand_char(n.strand);
        let (gid, gname, gene) = match n.gene {
            Some(g) => (db.genes[g as usize].id_clean().to_string(), db.genes[g as usize].name_clean().to_string(), Some(g)),
            None => (format!("NOVEL_G{}", k + 1), format!("NOVEL_G{}", k + 1), None),
        };
        let flank = |js: i64, left: bool| -> (i64, i64) {
            match gene {
                Some(g) => {
                    let gg = &db.genes[g as usize];
                    if left {
                        gg.exons.iter().filter(|q| q.1 == js).map(|q| (q.0, q.1)).min().unwrap_or((js - 1, js))
                    } else {
                        gg.exons.iter().filter(|q| q.0 == js).map(|q| (q.0, q.1)).max_by_key(|q| q.1).unwrap_or((js, js + 1))
                    }
                }
                None => if left { (js - 1, js) } else { (js, js + 1) },
            }
        };
        let up = n.left_j.first().map(|j| flank(j.0, true));
        let dn = n.right_j.first().map(|j| flank(j.1, false));
        let mut exons: Vec<(i64, i64)> = Vec::new();
        exons.extend(up);
        exons.push((n.s, n.e));
        exons.extend(dn);
        let tid = format!("NOVEL_T{}", k + 1);
        let attr = |extra: &str| format!("gene_id \"{}\"; transcript_id \"{}\"; gene_name \"{}\";{}", gid, tid, gname, extra);
        let (a, b) = (exons.first().unwrap().0 + 1, exons.last().unwrap().1);
        let note = format!(" hesjc_novel_exon \"{}\"; supported \"{}\"; bound \"{}\"; junction_reads \"{}\";", k + 1, n.supported as u8, bound::name(n.bound), num(n.reads));
        let gtf = |feature: &str, start, end, attribute| GtfRow {
            seqname: chrom.clone(),
            source: "hesjc".into(),
            feature: feature.into(),
            start,
            end,
            score: ".".into(),
            strand: st,
            frame: ".".into(),
            attribute,
        };
        t.row(&gtf("transcript", a, b, attr(&note)))?;
        for (i, (s0, e0)) in exons.iter().enumerate() {
            let novel = (*s0, *e0) == (n.s, n.e);
            t.row(&gtf("exon", s0 + 1, *e0, format!("{} exon_number \"{}\"; exon_class \"{}\";", attr(""), i + 1, if novel { "novel" } else { "flank" })))?;
        }
        n_out += 1;
    }
    Ok((n_out, t.into_inner()?))
}
