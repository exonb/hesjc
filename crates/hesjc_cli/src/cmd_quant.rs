//! Commands from the reads to a table of the experiment: gene counts, differential expression (he_deg), cell-type composition
//! (he_decon) and the samples' position model. They read stored `.sjc` files; none of them needs a BAM.
use crate::*;
use anyhow::{anyhow, bail, ensure, Context, Result};
use clap::Args;
use hesjc_core::check::{Check, V};
use hesjc_core::genecount::run::{count, run as run_deg, DegRun, DegSection};
use hesjc_core::indexer::sjc::{self, LibType};
use hesjc_core::posmodel::{read_len, shape_of, SampleShape};
use hesjc_core::proj::{Design, Overrides};
use hesjc_core::query::{self, Locus};
use hesjc_core::samples::Samples;

/// Stored scans and the annotation they are read with
#[derive(Args)]
pub(crate) struct Scans {
    /// .sjc files
    files: Vec<PathBuf>,
    /// annotation index (.jcdb)
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// fr-unstranded / fr-firststrand / fr-secondstrand (default: the majority of the files' strand counts)
    #[arg(long = "lib-type")]
    lib_type: Option<String>,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct CountArgs {
    #[command(flatten)]
    scans: Scans,
    /// em (transcript equivalence classes) or simple (a fragment on the exons of several genes is dropped)
    #[arg(long, default_value = "em")]
    count: String,
    /// output folder: counts.csv, avg_len.csv (em)
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
}

#[derive(Args)]
pub(crate) struct DegArgs {
    /// a project file (.yml: groups, contrasts or model, annotation, sjc folder, the `deg:` section), or .sjc files with
    /// --jcdb, --group and --contrast
    #[command(flatten)]
    scans: Scans,
    /// NAME=s1,s2: a group and its samples (file names without extension); repeat for each group
    #[arg(long)]
    group: Vec<String>,
    /// EXP_v_CTRL: two of the groups; repeat for several
    #[arg(long)]
    contrast: Vec<String>,
    /// em (transcript equivalence classes) or simple (as featureCounts: a fragment on the exons of several genes is dropped);
    /// default: `count` of the project file's `deg:` section, else em
    #[arg(long)]
    count: Option<String>,
    /// leave the samples' 3' bias in the counts
    #[arg(long = "no-pos-fix")]
    no_pos_fix: bool,
    /// read length of the position model
    #[arg(long = "read-length")]
    read_length: Option<i64>,
    /// output folder (default with a project file: <out>/deg)
    #[arg(short = 'o', long = "out")]
    out: Option<PathBuf>,
}

/// The single-cell reference and the method
#[derive(Args)]
pub(crate) struct RefArgs {
    /// single-cell reference: an .hdref (`hesjc decon ref`), a folder of <type>/pseudobulk.csv or one gene x type count table
    #[arg(long = "ref")]
    reference: Option<PathBuf>,
    /// condition of an .hdref (default: the only one, else normal)
    #[arg(long = "ref-cond")]
    ref_cond: Option<String>,
    /// only these cell types, comma-separated
    #[arg(long, value_delimiter = ',')]
    types: Vec<String>,
    /// prism (BayesPrism's model by EM), music (weighted NNLS) or nnls (marker signature)
    #[arg(long, default_value = "prism")]
    method: String,
    /// prism: leave out the genes the fit misses by more than 2^this in some sample (states or types the reference lacks;
    /// their reads are the `unexplained` column); 0 keeps every gene
    #[arg(long = "state-fold", default_value_t = 3.0)]
    state_fold: f64,
}

#[derive(Args)]
pub(crate) struct DeconArgs {
    #[command(flatten)]
    scans: Scans,
    /// a gene count table (gene_id, gene_symbol, samples) instead of .sjc files
    #[arg(long)]
    counts: Option<PathBuf>,
    #[command(flatten)]
    reference: RefArgs,
    /// prism: also the counts of every gene the fit gives to each type (expr/<type>.csv)
    #[arg(long)]
    expr: bool,
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
}

#[derive(Args)]
pub(crate) struct DeconRefArgs {
    /// the .hdref to write (or to show with --info)
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// NAME=DIR per condition (repeatable): DIR/<type>/pseudobulk.csv (gene_id, gene_symbol, raw counts summed per donor) and
    /// samples.csv (sample, cells, umi). See docs/decon.md; tools/pseudobulk.py writes them from an .h5ad
    #[arg(long = "cond")]
    cond: Vec<String>,
    #[arg(long, default_value = "")]
    species: String,
    /// where the data come from (title, DOI, accession, license)
    #[arg(long, default_value = "")]
    source: String,
    /// keep genes with a mean CPM of at least this in some type
    #[arg(long = "min-cpm", default_value_t = 0.0)]
    min_cpm: f64,
    /// GTF: stores the genes' intron lengths, the covariate that corrects a single-nucleus reference for exonic bulk data (recommended for nuclei)
    #[arg(long)]
    gtf: Option<PathBuf>,
    #[arg(long)]
    info: bool,
}

/// The parts of `hesjc check` that need more than one pass over a file
#[derive(Args)]
pub(crate) struct CheckExtra {
    /// also fit the samples' position model (coverage along the transcripts, against the mean of these samples):
    /// pos_slope, pos_bend, pos_count_bias, all log2
    #[arg(long)]
    position: bool,
    #[command(flatten)]
    reference: RefArgs,
}

#[derive(Args)]
pub(crate) struct CovArgs {
    /// .sjc files
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// BED file: the mean depth of each of its regions in every sample, one table (CSV)
    #[arg(long)]
    bed: Option<PathBuf>,
    /// output folder: <sample>.bedgraph (depth 0 left out), or with --bed the table
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct QueryArgs {
    /// .sjc files
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// chrom:position or chrom:start-end (1-based, inclusive); repeat for several
    #[arg(long)]
    at: Vec<String>,
    /// BED file of places (0-based; the fourth column names them)
    #[arg(long)]
    bed: Option<PathBuf>,
    /// gene names, comma-separated: their spans in --jcdb
    #[arg(long, value_delimiter = ',')]
    genes: Vec<String>,
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// output prefix (default: print the tables)
    #[arg(short = 'o', long = "out")]
    out: Option<PathBuf>,
    #[arg(long)]
    threads: Option<usize>,
}

/// The files opened as they are needed, with what every count needs of them
struct Set {
    db: JcDb,
    files: Vec<PathBuf>,
    names: Vec<String>,
    lib: LibType,
}

fn parse_lib(l: &str) -> Result<LibType> {
    LibType::parse(l).ok_or_else(|| anyhow!("unknown --lib-type {l}"))
}

impl Set {
    fn new(db: JcDb, files: Vec<PathBuf>, lib: Option<LibType>) -> Result<Set> {
        ensure!(!files.is_empty(), "no .sjc files given");
        let names: Vec<String> = files.iter().map(|f| stem(f)).collect();
        for (i, n) in names.iter().enumerate() {
            ensure!(!names[..i].contains(n), "two files share the name '{n}'");
        }
        let lib = match lib {
            Some(l) => l,
            None => majority(&files)?,
        };
        Ok(Set { db, files, names, lib })
    }
    fn of(a: &Scans) -> Result<Set> {
        let j = a.jcdb.as_ref().ok_or_else(|| anyhow!("give the annotation index (--jcdb)"))?;
        Set::new(JcDb::load(j)?.1, a.files.clone(), a.lib_type.as_deref().map(parse_lib).transpose()?)
    }
    fn with<T>(&self, f: impl FnOnce(&Samples) -> Result<T>) -> Result<T> {
        f(&Samples::Files(&|i| sjc::open(&self.files[i])))
    }
    fn all(&self) -> Vec<usize> {
        (0..self.files.len()).collect()
    }
    fn counts(&self, kernel: &str) -> Result<he_deg::Counts> {
        let cfg = DegSection { count: Some(kernel.into()), ..Default::default() };
        self.with(|s| count(&self.db, s, &self.all(), &self.names, &cfg, self.lib, &say))
    }
    fn shape(&self, read_length: i64) -> Result<SampleShape> {
        self.with(|s| shape_of(&self.db, *s, &self.names, &self.all(), self.lib, read_len(read_length)))
    }
}

fn say(s: &str) {
    eprintln!("{s}");
}

/// The library type most files show
fn majority(files: &[PathBuf]) -> Result<LibType> {
    let mut votes: Vec<(LibType, usize)> = Vec::new();
    for l in he_par::map(files, |f| -> Result<LibType> {
        let (a, d) = sjc::open(f)?.strand();
        Ok(sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded))
    }) {
        let l = l?;
        match votes.iter_mut().find(|v| v.0 == l) {
            Some(v) => v.1 += 1,
            None => votes.push((l, 1)),
        }
    }
    votes.sort_by_key(|v| std::cmp::Reverse(v.1));
    if votes.len() > 1 {
        say(&format!("WARNING the files disagree on the library type: {:?}; using the majority", votes.iter().map(|v| (v.0.name(), v.1)).collect::<Vec<_>>()));
    }
    Ok(votes[0].0)
}

pub(crate) fn count_cmd(a: &CountArgs) -> Result<()> {
    he_par::init(a.scans.threads, None);
    let k = Set::of(&a.scans)?.counts(&a.count)?;
    he_deg::write::counts_to(he_deg::write::file_sink(&a.out.join("counts.csv"))?, &k)?;
    if let Some(l) = &k.len {
        he_deg::write::avg_len_to(he_deg::write::file_sink(&a.out.join("avg_len.csv"))?, &k, l)?;
    }
    say(&format!("{} genes x {} samples -> {}", k.n(), k.m(), a.out.join("counts.csv").display()));
    Ok(())
}

/// The `deg:` section of a project file (its other keys are read by `proj`)
#[derive(Default, he_yml::Yml)]
struct DegFile {
    deg: Option<DegSection>,
}

pub(crate) fn deg_cmd(a: &DegArgs) -> Result<()> {
    he_par::init(a.scans.threads, None);
    let yml = a.scans.files.first().filter(|f| f.extension().is_some_and(|e| e.eq_ignore_ascii_case("yml") || e.eq_ignore_ascii_case("yaml")));
    let lib = a.scans.lib_type.as_deref().map(parse_lib).transpose()?;
    let mut read_length = a.read_length;
    let (set, design, mut section, base, out) = match yml {
        Some(f) => {
            ensure!(a.scans.files.len() == 1 && a.group.is_empty() && a.contrast.is_empty(), "deg: the project file names the samples and the contrasts");
            let inp = proj::read(f)?;
            let design = Design::from_inputs(&inp)?;
            let section = he_yml::yml::from_str::<DegFile>(&he_yml::read_text(f)?).map_err(|e| anyhow!("{}: {e}", f.display()))?.deg.unwrap_or_default();
            let r = proj::resolve(Some(&inp), &design.samples, &Overrides::default(), true)?;
            let gtf = a.scans.jcdb.clone().or(r.gtf.clone()).ok_or_else(|| anyhow!("deg: no annotation (gtf: in the project file, or --jcdb)"))?;
            let db = hesjc_core::batch::load_jcdb(&gtf, None, r.jcdb_dir.as_deref(), r.cache_dir().as_deref(), false)?;
            let files: Vec<PathBuf> = design.samples.iter().map(|s| sjc::sjc_path(&r.sjc_dir_of(s), s)).collect();
            if let Some(m) = files.iter().find(|p| !p.is_file()) {
                bail!("deg: {} is missing (run `hesjc scan {}` first)", m.display(), f.display());
            }
            read_length = read_length.or(inp.read_length);
            let lib = lib.or(inp.lib_type.as_deref().map(parse_lib).transpose()?);
            let out = a.out.clone().unwrap_or_else(|| section.out.as_ref().map_or_else(|| inp.out_dir().join("deg"), |o| inp.path(o)));
            (Set::new(db, files, lib)?, design, section, inp.base_dir.clone(), out)
        }
        None => {
            let design = Design::from_args(&a.group, &a.contrast)?;
            let given = a.scans.files.clone();
            let files = design
                .samples
                .iter()
                .map(|s| given.iter().find(|f| &stem(f) == s).cloned().ok_or_else(|| anyhow!("deg: no .sjc file for sample {s}")))
                .collect::<Result<Vec<_>>>()?;
            let out = a.out.clone().ok_or_else(|| anyhow!("deg: give the output folder (-o)"))?;
            (Set::of(&Scans { files, jcdb: a.scans.jcdb.clone(), lib_type: a.scans.lib_type.clone(), threads: None })?, design, DegSection::default(), PathBuf::new(), out)
        }
    };
    if a.count.is_some() {
        section.count.clone_from(&a.count);
    }
    let r = DegRun {
        section: &section,
        base_dir: &base,
        out: &out,
        lib: Some(set.lib),
        lib_default: set.lib,
        read_length: read_length.unwrap_or(150),
        threads: he_par::width(),
        pos_fix: !a.no_pos_fix,
        dev: false,
        count_only: false,
    };
    set.with(|s| run_deg(&set.db, s, &design, &r, &he_deg::write::Files(&out), None, &say))?;
    say(&format!("-> {}", out.display()));
    Ok(())
}

/// The counts as the deconvolution reads them
fn bulk_of(k: &he_deg::Counts) -> he_decon::Table {
    he_decon::Table {
        gene_id: (0..k.n()).map(|i| k.genes.id[i].to_string()).collect(),
        symbol: (0..k.n()).map(|i| k.genes.sym[i].to_string()).collect(),
        cols: k.samples.clone(),
        data: (0..k.m()).map(|j| (0..k.n()).map(|i| k.get(i, j)).collect()).collect(),
    }
}

impl RefArgs {
    /// Read before anything is counted: a wrong name or condition stops the command at once
    fn read(&self) -> Result<he_decon::Reference> {
        let path = self.reference.as_ref().ok_or_else(|| anyhow!("give the single-cell reference (--ref)"))?;
        ensure!(matches!(self.method.as_str(), "prism" | "music" | "nnls"), "--method {}: prism, music or nnls", self.method);
        he_decon::read_reference(path, &self.types, self.ref_cond.as_deref())
    }
}

/// Fractions of every sample. A reference with intron lengths is corrected for the intron reads a single-nucleus library counts and
/// an exonic one does not.
fn decompose(bulk: &he_decon::Table, r: &he_decon::Reference, a: &RefArgs, expr: bool) -> Result<(he_decon::Decon, he_decon::Prepared)> {
    let o = he_decon::Opts::default();
    let mut p = he_decon::prepare(bulk, r, &o)?;
    match he_decon::bias::fit(&p) {
        Some(b) => {
            he_decon::bias::apply(&mut p, &b.factor);
            p.log.push(b.log);
        }
        None => p.log.push("intron-length bias: not corrected (the reference has no intron lengths)".into()),
    }
    let d = match a.method.as_str() {
        "prism" => he_decon::prism::run(&p, &he_decon::prism::PrismOpts { expr, state_fold: a.state_fold, ..Default::default() })?,
        "music" => he_decon::music::run(&p, &Default::default())?,
        "nnls" => he_decon::run_nnls(&p, &o)?,
        m => bail!("--method {m}: prism, music or nnls"),
    };
    Ok((d, p))
}

pub(crate) fn decon_cmd(a: &DeconArgs) -> Result<()> {
    he_par::init(a.scans.threads, None);
    let sc = a.reference.read()?;
    let bulk = match &a.counts {
        Some(f) => {
            ensure!(a.scans.files.is_empty(), "decon: give .sjc files or --counts, not both");
            he_decon::read_bulk(f)?
        }
        None => bulk_of(&Set::of(&a.scans)?.counts("em")?),
    };
    let (d, p) = decompose(&bulk, &sc, &a.reference, a.expr)?;
    he_decon::write(&d, &p, &a.out)?;
    d.log.iter().for_each(|l| say(l));
    let low: Vec<&str> = (0..d.samples.len()).filter(|&i| poor_fit(&d, i)).map(|i| d.samples[i].as_str()).collect();
    if !low.is_empty() {
        say(&format!("WARNING: the reference explains these samples poorly (r < 0.8 or scale < 0.5): {}", low.join(", ")));
    }
    say(&format!("{} samples x {} types, shares of the {} -> {}", d.samples.len(), d.types.len(), d.kind.name(), a.out.join("fractions.csv").display()));
    Ok(())
}

fn poor_fit(d: &he_decon::Decon, i: usize) -> bool {
    d.r[i] < 0.8 || d.scale[i] < 0.5
}

pub(crate) fn decon_ref_cmd(a: &DeconRefArgs) -> Result<()> {
    if a.info {
        print!("{}", he_decon::RefBin::read(&a.out)?.info());
        return Ok(());
    }
    let conds: Vec<(String, PathBuf)> = a
        .cond
        .iter()
        .map(|c| c.split_once('=').map(|(n, d)| (n.to_string(), PathBuf::from(d))).ok_or_else(|| anyhow!("--cond {c}: NAME=DIR")))
        .collect::<Result<_>>()?;
    ensure!(!conds.is_empty(), "decon-ref: give --cond NAME=DIR (or --info)");
    let introns = a.gtf.as_deref().map(he_decon::gtf::intron_lengths).transpose()?;
    let r = he_decon::RefBin::build(&stem(&a.out), &a.species, &a.source, &conds, a.min_cpm, introns.as_ref())?;
    r.write(&a.out).with_context(|| format!("write {}", a.out.display()))?;
    print!("{}", r.info());
    Ok(())
}

/// The position model and the composition of the checked samples as further columns of their rows (`rows` in the order of `files`);
/// a sample whose composition leaves the others' (by more than three robust standard deviations and 0.1 of the RNA) is flagged `composition_<type>`.
pub(crate) fn check_extra(x: &CheckExtra, files: &[PathBuf], jcdb: &Path, lib: Option<LibType>, rows: &mut [Check]) -> Result<()> {
    if !x.position && x.reference.reference.is_none() {
        return Ok(());
    }
    let sc = x.reference.reference.is_some().then(|| x.reference.read()).transpose()?;
    let set = Set::new(JcDb::load(jcdb)?.1, files.to_vec(), lib)?;
    let mut put = |i: usize, k: String, v: f64, d: usize| rows[i].cols.push((k, V::F(v, d)));
    if x.position {
        ensure!(files.len() >= 2, "check --position compares samples: give at least two");
        let s = set.shape(150)?;
        for (i, &(a, c)) in s.shape.beta.iter().enumerate() {
            put(i, "pos_slope".into(), a, 3);
            put(i, "pos_bend".into(), c, 3);
            put(i, "pos_count_bias".into(), s.shape.count_bias(i), 3);
        }
        say(&format!("position model: {} genes, turning point {:.2}", s.shape.n_genes, s.shape.b));
    }
    if let Some(sc) = &sc {
        let (d, _) = decompose(&bulk_of(&set.counts("simple")?), sc, &x.reference, false)?;
        for i in 0..files.len() {
            d.types.iter().zip(&d.frac[i]).for_each(|(t, f)| put(i, format!("comp_{t}"), *f, 4));
            put(i, "comp_r".into(), d.r[i], 3);
        }
        for (i, row) in rows.iter_mut().enumerate() {
            if poor_fit(&d, i) {
                row.flags.push("composition_poor_fit".into());
            }
        }
        if files.len() >= 4 {
            for (t, name) in d.types.iter().enumerate() {
                let v: Vec<f64> = d.frac.iter().map(|f| f[t]).collect();
                let med = median(v.clone());
                let mad = 1.4826 * median(v.iter().map(|x| (x - med).abs()).collect());
                for (row, x) in rows.iter_mut().zip(&v) {
                    if (x - med).abs() > (3.0 * mad).max(0.1) {
                        row.flags.push(format!("composition_{name}"));
                    }
                }
            }
        }
    }
    Ok(())
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}

/// The regions of a BED file, named by its fourth column or by their coordinates
pub(crate) fn read_bed(f: &Path) -> Result<Vec<Locus>> {
    let txt = std::fs::read_to_string(f).with_context(|| format!("read {}", f.display()))?;
    txt.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#') && !l.starts_with("track") && !l.starts_with("browser"))
        .map(|l| {
            let x: Vec<&str> = l.trim_end().split('\t').collect();
            match (x.first(), x.get(1).and_then(|v| v.parse().ok()), x.get(2).and_then(|v| v.parse().ok())) {
                (Some(c), Some(s), Some(e)) if e > s => Ok(Locus { id: x.get(3).map_or_else(|| format!("{c}:{}-{e}", s + 1), |n| n.to_string()), chrom: c.to_string(), s, e }),
                _ => bail!("{}: not a BED line: {l}", f.display()),
            }
        })
        .collect()
}

/// Depth from the read patterns: unique primary alignments, a merged mate pair once.
pub(crate) fn cov_cmd(a: &CovArgs) -> Result<()> {
    use hesjc_core::feat::cov::{cov_policy, CovFn};
    use std::fmt::Write as _;
    use std::io::Write as _;
    he_par::init(a.threads, None);
    std::fs::create_dir_all(&a.out)?;
    if let Some(b) = &a.bed {
        let loci = read_bed(b)?;
        let got = query::query(&a.files, &loci)?;
        let mut w = std::io::BufWriter::new(std::fs::File::create(a.out.join("depth.csv"))?);
        writeln!(w, "chrom,start,end,{}", a.files.iter().map(|f| stem(f)).collect::<Vec<_>>().join(","))?;
        for (i, l) in loci.iter().enumerate() {
            write!(w, "{},{},{}", l.chrom, l.s, l.e)?;
            got.iter().try_for_each(|g| write!(w, ",{:.3}", depth(&g.hits[i], l)))?;
            writeln!(w)?;
        }
        w.flush()?;
    } else {
        let pol = cov_policy();
        for f in &a.files {
            let s = sjc::open(f)?;
            let refs: Vec<usize> = (0..s.refs.len()).collect();
            let text = he_par::map(&refs, |&r| {
                let (name, len) = &s.refs[r];
                let mut t = String::new();
                for (x, y, d) in CovFn::of_sample(&s, r as u32, &pol).runs(0, *len as i64) {
                    let _ = writeln!(t, "{name}\t{x}\t{y}\t{d}");
                }
                t
            });
            let mut w = std::fs::File::create(a.out.join(format!("{}.bedgraph", stem(f))))?;
            text.iter().try_for_each(|t| w.write_all(t.as_bytes()))?;
        }
    }
    say(&format!("{} samples -> {}", a.files.len(), a.out.display()));
    Ok(())
}

fn depth(h: &query::Hit, l: &Locus) -> f64 {
    h.bases as f64 / (l.e - l.s).max(1) as f64
}

/// Any number of places in any number of samples: <out>.loci.csv, <out>.junc.csv and, with allele tables, <out>.alleles.csv; or all on the screen.
pub(crate) fn query_cmd(a: &QueryArgs) -> Result<()> {
    use std::io::Write as _;
    he_par::init(a.threads, None);
    let mut loci: Vec<Locus> = a.at.iter().map(|t| query::parse(t)).collect::<Result<_>>()?;
    if let Some(b) = &a.bed {
        loci.extend(read_bed(b)?);
    }
    if !a.genes.is_empty() {
        let db = JcDb::load(a.jcdb.as_ref().context("query: --genes needs --jcdb")?)?.1;
        let names: Vec<&str> = a.genes.iter().map(|x| x.as_str()).collect();
        let found = hesjc_core::feat::sashimi::gene_regions(&db, &names, 0);
        for n in names.iter().filter(|n| found.iter().all(|r| r.id != **n)) {
            bail!("query: no gene {n} in the annotation");
        }
        loci.extend(found.into_iter().map(|r| Locus { id: r.id, chrom: r.chrom, s: r.w0, e: r.w1 }));
    }
    ensure!(!loci.is_empty(), "query: give places by --at, --bed or --genes");
    let got = query::query(&a.files, &loci)?;
    let names: Vec<String> = a.files.iter().map(|f| stem(f)).collect();
    let sink = |kind: &str| -> Result<Box<dyn std::io::Write>> {
        Ok(match &a.out {
            Some(o) => Box::new(std::io::BufWriter::new(std::fs::File::create(format!("{}.{kind}.csv", o.display()))?)),
            None => Box::new(std::io::BufWriter::new(std::io::stdout())),
        })
    };
    let id = |l: &Locus| l.id.replace(',', "");
    let mut w = sink("loci")?;
    writeln!(w, "locus,chrom,start_0b,end_0b,sample,depth,reads,skip")?;
    for (i, l) in loci.iter().enumerate() {
        for (g, n) in got.iter().zip(&names) {
            let h = &g.hits[i];
            writeln!(w, "{},{},{},{},{n},{:.3},{},{}", id(l), l.chrom, l.s, l.e, depth(h, l), h.reads, h.skip)?;
        }
    }
    w.flush()?;
    let keys: std::collections::BTreeSet<(u32, u32, u32)> = got.iter().flat_map(|g| g.junc.keys().copied()).collect();
    let mut w = sink("junc")?;
    writeln!(w, "locus,chrom,js_0b,je_0b,{}", names.join(","))?;
    for k in &keys {
        let l = &loci[k.0 as usize];
        write!(w, "{},{},{},{}", id(l), l.chrom, k.1, k.2)?;
        got.iter().try_for_each(|g| write!(w, ",{}", g.junc.get(k).unwrap_or(&0)))?;
        writeln!(w)?;
    }
    w.flush()?;
    if got.iter().any(|g| !g.sites.is_empty()) {
        let mut w = sink("alleles")?;
        writeln!(w, "locus,chrom,pos,ref,sample,A,C,G,T")?;
        for (g, n) in got.iter().zip(&names) {
            for (l, s) in &g.sites {
                let l = &loci[*l as usize];
                writeln!(w, "{},{},{},{},{n},{},{},{},{}", id(l), l.chrom, s.pos + 1, b"ACGT"[s.refb as usize] as char, s.n[0], s.n[1], s.n[2], s.n[3])?;
            }
        }
        w.flush()?;
    }
    say(&format!("{} places x {} samples, {} junctions", loci.len(), a.files.len(), keys.len()));
    Ok(())
}
