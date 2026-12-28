//! `merge`: the files of one sample (lanes, runs) as one. Equal patterns add up in every table, so the result holds what a scan of
//! the merged BAM would, but for the allele tables: a file stores a site only where it has enough non-reference reads itself, so
//! at a site of one file the reference reads of the others are not known, and a sum would overstate the allele share.
use crate::indexer::sjc::{self, merge_tabs, ScanOpts, ScanStats, Sjc};
use crate::util::cache::Fp;
use anyhow::{bail, ensure, Context, Result};
use he_yml::{Mapping, Value};
use std::path::PathBuf;

/// The merged sample `name` and what was left out. `drop_alleles`: merge files with allele tables, without them.
pub fn merge(files: &[PathBuf], name: &str, drop_alleles: bool) -> Result<(Sjc, Vec<String>)> {
    ensure!(files.len() >= 2, "merge: give at least two files");
    // refuse on the headers, before the tables are read
    let heads: Vec<Sjc> = files.iter().map(|f| sjc::peek(f).with_context(|| format!("{}: not an .sjc file this program reads", f.display()))).collect::<Result<_>>()?;
    same_kind(files, &heads)?;
    let mut notes = Vec::new();
    if heads.iter().any(|h| h.alleles.is_some()) {
        ensure!(drop_alleles, "merge: allele tables cannot be added up (a site is stored only where the file itself has enough non-reference reads): give --drop-alleles to merge without them, and scan the merged BAM when alleles are needed");
        notes.push("allele tables and links left out".into());
    }
    let pairs = heads.iter().all(|h| h.fpair_info);
    if !pairs && heads.iter().any(|h| h.fpair_info) {
        notes.push("pair section left out: not every file has one".into());
    }
    drop(heads);
    let v: Vec<Sjc> = he_par::map(files, |f| sjc::read(f)).into_iter().collect::<Result<_>>()?;
    let mut m = Sjc {
        sample: name.to_string(),
        paired: v.iter().any(|s| s.paired),
        bam_fp: joint_fp(&v),
        opts_fp: tables_fp(v[0].opts_fp),
        pair_info: v[0].pair_info,
        qual_info: v[0].qual_info,
        indel_info: v[0].indel_info,
        clip_info: v[0].clip_info,
        build: crate::build_info::build(),
        strand_hdr: Some(v.iter().map(|s| s.strand()).fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1))),
        refs: v[0].refs.clone(),
        stats: v.iter().fold(ScanStats::default(), |mut a, s| {
            a.add(&s.stats);
            a
        }),
        fpair_info: pairs,
        meta: sources(&v)?,
        ..Default::default()
    };
    macro_rules! tabs {
        ($t:ident) => {
            merge_tabs(&v.iter().map(|s| &s.$t).collect::<Vec<_>>())
        };
    }
    ((m.splice, m.exon), (m.fsplice, m.fexon)) = he_par::join(|| he_par::join(|| tabs!(splice), || tabs!(exon)), || he_par::join(|| tabs!(fsplice), || tabs!(fexon)));
    if pairs {
        let whole: Vec<_> = v.iter().map(|s| s.try_fpair()).collect::<Result<_>>()?;
        let (p, x) = he_par::join(|| merge_tabs(&whole), || tabs!(fpair_ex));
        (m.pairs, m.fpair_ex) = (p.into(), x);
    }
    Ok((m, notes))
}

/// The fingerprint of the options that made the read tables: the pair section, which other scans add later, set aside
fn tables_fp(fp: u64) -> u64 {
    if fp == (ScanOpts { pairs: true, ..Default::default() }).fp().0 { ScanOpts::default().fp_tables().0 } else { fp }
}

fn joint_fp(v: &[Sjc]) -> u64 {
    let mut fps: Vec<u64> = v.iter().map(|s| s.bam_fp).collect();
    fps.sort_unstable();
    fps.into_iter().fold(Fp::new("merge"), Fp::u64).0
}

fn same_kind(files: &[PathBuf], v: &[Sjc]) -> Result<()> {
    let a = &v[0];
    for (i, (f, b)) in files.iter().zip(v).enumerate() {
        let no = |why: &str| -> Result<()> { bail!("merge: {} and {} {why}", files[0].display(), f.display()) };
        if b.bc.is_some() {
            bail!("merge: {} has barcodes, whose numbers differ between files: scan the merged BAM", f.display());
        }
        if let Some(j) = v[..i].iter().position(|x| x.bam_fp == b.bam_fp) {
            bail!("merge: {} and {} are scans of the same BAM: its reads would count twice", files[j].display(), f.display());
        }
        if a.refs != b.refs {
            no("have different references")?;
        }
        if tables_fp(a.opts_fp) != tables_fp(b.opts_fp) {
            no("were scanned with different options or scanner versions: rescan one of them")?;
        }
        if (a.pair_info, a.qual_info, a.indel_info, a.clip_info) != (b.pair_info, b.qual_info, b.indel_info, b.clip_info) {
            no("differ in what was recorded (mate information, quality marks, indels or clip sides): rescan the older one")?;
        }
    }
    Ok(())
}

/// The metadata: `merged:`, for each input its sample, fingerprint and BAM header. Other sections (`qc:`) were measured on one input
/// and are not kept.
fn sources(v: &[Sjc]) -> Result<String> {
    let key = |k: &str| Value::String(k.into());
    let of = |s: &Sjc| {
        let mut m = Mapping::new();
        m.insert(key("sample"), key(&s.sample));
        m.insert(key("bam_fp"), Value::String(format!("{:016x}", s.bam_fp)));
        if let Ok(Value::Mapping(x)) = he_yml::yml::from_str::<Value>(&s.meta) {
            for k in ["bam", "merged"] {
                x.get(k).into_iter().for_each(|b| _ = m.insert(key(k), b.clone()));
            }
        }
        Value::Mapping(m)
    };
    let mut top = Mapping::new();
    top.insert(key("merged"), Value::Sequence(v.iter().map(of).collect()));
    Ok(he_yml::yml::to_string(&Value::Mapping(top))?)
}
