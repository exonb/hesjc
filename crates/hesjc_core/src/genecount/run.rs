//! The gene counts and differential expression of a run, as the programs of the family run them: the `deg:` section, the library type, the counts
//! (EM or featureCounts-like), the samples' 3' bias (`crate::posmodel`) and the tests of `he_deg`. The caller gives its scans
//! (`Samples`), design and settings; the count matrix lives inside `run` only (released when it returns).
use super::{em, simple};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use crate::posmodel::SampleShape;
use crate::proj::Design;
use crate::samples::Samples;
use anyhow::{bail, Result};
use he_template::{f, Field};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

/// `deg:` block of the project file: gene counts and differential expression from the `.sjc` scans.
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct DegSection {
    /// an analysis run with the deg route also writes the gene counts / DEG tables (default true)
    pub run: Option<bool>,
    /// output folder: absolute, or relative to the folder of the project file. Default: `<out>/deg`
    pub out: Option<String>,
    /// counting kernel: `em` (transcript equivalence classes, default) | `simple` (featureCounts-like)
    pub count: Option<String>,
    /// isoform inference of `count: em`: `vbem` (default) | `em`
    pub em: Option<String>,
    /// VBEM prior per transcript (default 0.01)
    pub vb_prior: Option<f64>,
    /// multi-mapping reads join the EM (default true)
    pub multi: Option<bool>,
    /// genes need rowSums(counts) >= this before the test (default 10)
    pub prefilter: Option<f64>,
    /// only genes of the standard chromosomes (1..n, X, Y; default true)
    pub std_chroms: Option<bool>,
    /// gene ids left out before the test
    pub exclude_genes: Option<Vec<String>>,
    /// count matrix (gene_id[,gene_symbol],<samples>) instead of the scans: only the test runs
    pub counts: Option<String>,
    /// TREAT fold of the tests: the null |fold change| <= this (default 1.1; 1 = the point null)
    pub treat: Option<f64>,
    /// label permutations of every test, for the lfdr of the calls (default 20; 0 = none: calls at the TREAT padj)
    pub perm: Option<usize>,
}

impl DegSection {
    /// the pre-filter and the tests
    pub fn cfg(&self) -> he_deg::Cfg {
        let d = he_deg::Cfg::default();
        he_deg::Cfg {
            prefilter: self.prefilter.unwrap_or(d.prefilter),
            std_chroms: self.std_chroms.unwrap_or(d.std_chroms),
            exclude: self.exclude_genes.clone().unwrap_or_default(),
            treat: self.treat.unwrap_or(d.treat),
            perm: self.perm.unwrap_or(d.perm),
            seed: d.seed,
        }
    }
}

/// The library type of the samples `cols`: given, else the majority of the scans (loaded samples only).
fn library(db: &JcDb, samples: &Samples, cols: &[usize], given: Option<LibType>, say: &dyn Fn(&str)) -> Result<LibType> {
    if let Some(l) = given {
        return Ok(l);
    }
    let Samples::Loaded(all) = samples else { bail!("deg: the library type must be given when the samples are read from files") };
    let sjcs: Vec<&Sjc> = cols.iter().map(|&j| &all[j]).collect();
    let g = crate::feat::evidence::sjcs__libs(db, &sjcs, None);
    let mut votes: Vec<(LibType, usize)> = Vec::new();
    for x in &g {
        match votes.iter_mut().find(|v| v.0 == x.lib) {
            Some(v) => v.1 += 1,
            None => votes.push((x.lib, 1)),
        }
    }
    votes.sort_by(|a, b| b.1.cmp(&a.1));
    if votes.len() > 1 {
        say(&format!("WARNING samples disagree on the library type: {:?}; using the majority", votes.iter().map(|v| (v.0.name(), v.1)).collect::<Vec<_>>()));
    }
    Ok(votes.first().map(|v| v.0).unwrap_or(LibType::Unstranded))
}

/// The gene counts of the design samples `cols` (one scan at a time).
pub fn count(db: &JcDb, samples: &Samples, cols: &[usize], names: &[String], cfg: &DegSection, lib: LibType, say: &dyn Fn(&str)) -> Result<he_deg::Counts> {
    match cfg.count.as_deref().unwrap_or("em") {
        "em" => {
            let vb = match cfg.em.as_deref().unwrap_or("vbem") {
                "vbem" => cfg.vb_prior.unwrap_or(0.01),
                "em" => 0.0,
                x => bail!("deg: em: '{}' (vbem | em)", x),
            };
            em::VB_PRIOR.store(vb.to_bits(), std::sync::atomic::Ordering::Relaxed);
            let multi = cfg.multi.unwrap_or(true);
            let t0 = Instant::now();
            let ix = em::tx_index(db);
            let st = samples.map(cols, &|s| em::sample_tx(db, &ix, s, lib, multi))?;
            let (ok, un): (f64, f64) = (st.iter().map(|s| s.assigned).sum(), st.iter().map(|s| s.unassigned).sum());
            say(&format!(
                "count em ({}, {}{}): {} transcripts; {:.0} fragments on transcripts, {:.1}% compatible with none; {:.1}s",
                lib.name(),
                if vb > 0.0 { "vbem" } else { "em" },
                if multi { ", multi-mapping reads in" } else { "" },
                ix.tx_len.len(),
                ok,
                100.0 * un / (ok + un).max(1.0),
                t0.elapsed().as_secs_f64()
            ));
            for (s, x) in names.iter().zip(&st) {
                say(&format!(
                    "  {}: {} classes, EM {} iterations max; multi-mapping fragments {:.0}; merged pairs {:.0}%, fragment length mean {:.0}{}",
                    s,
                    x.n_classes,
                    x.iters,
                    x.multi_frag,
                    100.0 * x.merged_frac,
                    x.fld_mean,
                    if x.fld_default { " (too few merged pairs: default N(250,25))" } else { "" }
                ));
            }
            Ok(super::em_counts(db, &ix, names, &st))
        }
        "simple" => {
            let est = samples.map(cols, &|s| simple::sjcs__estcount(db, &[s], lib))?;
            let sum = |f: &dyn Fn(&simple::EstCount) -> f64| est.iter().map(f).sum::<f64>();
            let (ok, amb, none) = (sum(&|e| e.assigned[0]), sum(&|e| e.ambiguous[0]), sum(&|e| e.no_feature[0]));
            let all = (ok + amb + none).max(1.0);
            say(&format!("count simple ({}): {:.0} fragments counted, {:.1}% on several genes (dropped), {:.1}% on no exon", lib.name(), ok, 100.0 * amb / all, 100.0 * none / all));
            Ok(super::simple_counts(db, names, &est))
        }
        x => bail!("deg: count: '{}' (em | simple)", x),
    }
}

/// the design as he_deg reads it
pub fn view(d: &Design) -> he_deg::DesignView<'_> {
    he_deg::DesignView {
        samples: &d.samples,
        groups: &d.groups,
        contrasts: d.contrasts.iter().map(|c| he_deg::ContrastRef { name: &c.name, g1: &c.g1, g2: &c.g2 }).collect(),
        model: d.model.as_ref(),
    }
}

/// What a run hands to `run`.
pub struct DegRun<'a> {
    pub section: &'a DegSection,
    /// folder of the project file (relative paths of the section)
    pub base_dir: &'a Path,
    /// the folder of the tables (names them; the tables go to the run's `dest`; the development log is written here)
    pub out: &'a Path,
    /// the library type, if known (else from the scans, loaded samples only)
    pub lib: Option<LibType>,
    /// library type of the position model when `lib` is unknown
    pub lib_default: LibType,
    pub read_length: i64,
    pub threads: usize,
    /// take the samples' 3' bias out of the genes
    pub pos_fix: bool,
    /// development outputs (avg_len.csv, fit_samples.csv, fit_genes.csv, deg.log)
    pub dev: bool,
    /// write the counts only
    pub count_only: bool,
}

/// Counts and tests of a design, the tables into `dest`. `shape`: the run's position model, else fitted here when the 3' bias is taken out.
pub fn run(db: &JcDb, samples: &Samples, design: &Design, r: &DegRun, dest: &impl he_deg::write::Dest, shape: Option<&SampleShape>, log: &(dyn Fn(&str) + Sync)) -> Result<()> {
    run_counts(db, samples, design, r, dest, shape, log).map(drop)
}

/// `run`, handing back the gene counts as counted (the columns `he_deg::plan`'s count samples; the 3' bias fix touches only the
/// lengths), for a caller that tests other units against the genes.
pub fn run_counts(db: &JcDb, samples: &Samples, design: &Design, r: &DegRun, dest: &impl he_deg::write::Dest, shape: Option<&SampleShape>, log: &(dyn Fn(&str) + Sync)) -> Result<he_deg::Counts> {
    let logf = std::sync::Mutex::new(if r.dev { std::fs::create_dir_all(r.out).and_then(|_| std::fs::File::create(r.out.join("deg.log"))).ok() } else { None });
    let say = |s: &str| {
        log(s);
        if let Some(f) = logf.lock().unwrap().as_mut() {
            let _ = writeln!(f, "{}", s);
        }
    };
    let v = view(design);
    let plan = he_deg::plan(&v);
    let names = plan.count_samples(&v);
    say(&format!(
        "{} samples, groups {:?}, {} contrast(s){}, {} threads",
        plan.cols.len(),
        plan.levels,
        design.contrasts.len(),
        design.model.as_ref().map_or(String::new(), |sp| format!(", design model with {} samples and {} test(s)", sp.n(), sp.tests.len())),
        r.threads
    ));
    let from_file = r.section.counts.is_some();
    let mut k = match &r.section.counts {
        Some(f) => {
            let path = r.base_dir.join(f);
            say(&format!("counts from {}", path.display()));
            he_deg::Counts::from_file(&path, &names)?
        }
        None => {
            let lib = library(db, samples, &plan.count_cols, r.lib, &say)?;
            count(db, samples, &plan.count_cols, &names, r.section, lib, &say)?
        }
    };
    if r.count_only {
        he_deg::write::counts_to(dest.table("counts.csv")?, &k)?;
        if let Some(l) = &k.len {
            he_deg::write::avg_len_to(dest.table("avg_len.csv")?, &k, l)?;
        }
        say(&format!("counts only -> {}", r.out.display()));
        return Ok(k);
    }
    // the samples' position-model slopes for the 3' bias fix: the run's model, else fitted here
    let own;
    let shape = match shape {
        Some(s) => Some(s),
        None if r.pos_fix && !from_file => {
            let idx: Vec<usize> = (0..design.samples.len()).collect();
            match crate::posmodel::shape_of(db, *samples, &design.samples, &idx, r.lib.unwrap_or(r.lib_default), crate::posmodel::read_len(r.read_length)) {
                Ok(s) => {
                    own = s;
                    Some(&own)
                }
                Err(e) => {
                    say(&format!("position model failed ({:#}): no 3' bias fix", e));
                    None
                }
            }
        }
        None => None,
    };
    let slopes = if r.pos_fix { shape.and_then(|s| s.count_bias(&names)) } else { None };
    he_deg::run(&v, &plan, &mut k, &r.section.cfg(), slopes.as_deref(), dest, r.threads.max(1), r.dev, &say)?;
    Ok(k)
}

/// The `deg:` section.
pub static DEG: &[Field] = &[
    f("run", "true", false, "an analysis run (route deg) also writes the gene counts / DEG tables (default true)"),
    f("out", "deg", false, "output folder: absolute, or relative to the folder of this file. Default: <out>/deg"),
    f("count", "em", false, "counting kernel: em (transcript equivalence classes; default) | simple (featureCounts-like, overlaps of several genes dropped)"),
    f("em", "vbem", false, "isoform inference of count: em: vbem (default) | em"),
    f("vb_prior", "0.01", false, "VBEM prior per transcript"),
    f("multi", "true", false, "multi-mapping reads join the EM"),
    f("prefilter", "10", false, "genes need rowSums(counts) >= this before the test"),
    f("std_chroms", "true", false, "only genes of the standard chromosomes (1..n, X, Y)"),
    f("exclude_genes", "[ENSG00000000001]", false, "gene ids left out before the test"),
    f("counts", "counts.csv", false, "count matrix (gene_id[,gene_symbol],<samples>) instead of the scans: only the test runs"),
    f("treat", "1.1", false, "TREAT fold of the tests: the null |fold change| <= this (1 = the point null)"),
    f("perm", "20", false, "label permutations of every test, for the lfdr of the calls (0 = none: calls at the TREAT padj)"),
];
