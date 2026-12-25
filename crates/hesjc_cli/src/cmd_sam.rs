//! The everyday questions of samtools, answered from `.sjc` files (`hesjc_core::samlike`): flagstat, idxstats, coverage, depth, view,
//! quickcheck, merge; and of BAM files: sort, index.
use crate::cmd_quant::read_bed;
use anyhow::{bail, ensure, Context, Result};
use clap::{Args, Subcommand};
use hesjc_core::samlike::types::{Area, Rule, Shown};
use hesjc_core::samlike::{self, counts, cover, merge, verify, view};
use hesjc_core::sql::{self, types::Sample};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

/// samtools' questions, asked of .sjc files
#[derive(Subcommand)]
pub(crate) enum SamCmd {
    /// as `samtools flagstat`, a row per sample (CSV), passed and failed quality checks together. From the header, exact: records, primary,
    /// secondary, supplementary, mapped, primary_mapped. Counted over the stored primary alignments: duplicates (empty when the scan
    /// did not record quality marks), properly_paired, both_mates_mapped, singletons, mate_other_reference, multi_mapped (NH is not 1).
    /// So `duplicates` is samtools' "primary duplicates": unspliced secondary alignments are not stored. The pair columns are empty when
    /// only some of the records are paired. Shares: of the records (mapped), the primary ones (duplicates), the paired ones
    /// (properly_paired, singletons), the primary mapped ones (multi_mapped)
    Flagstat(Files),
    /// as `samtools idxstats`, a row per sample and reference (CSV): its length, the primary alignments on it and the multi-mapped ones
    /// (NH is not 1) among them. samtools counts secondary and supplementary alignments too; here every mapped read counts once
    Idxstats(Files),
    /// as `samtools coverage`, a row per sample and reference, region or BED line (CSV): start and end (1-based, inclusive), reads with an
    /// aligned base inside, bases covered, their share, mean depth over all bases. Reads: see --mates
    Coverage(CoverageArgs),
    /// as `samtools depth`: the depth at every position (1-based), a column per sample (CSV); positions no sample covers are left out
    /// unless -a. Reads: see --mates
    Depth(DepthArgs),
    /// the stored read patterns as BED12, as IGV shows it: a line per pattern, its aligned blocks, the number of its reads as the name,
    /// at most 1000 of them as the score; 0-based, in genome order. Or their number of reads (-c, CSV). Primary alignments, unique and
    /// multi-mapped, a merged pair of overlapping mates as one read. There are no read names, bases or qualities to show
    View(ViewArgs),
    /// is each file complete and readable: magic at both ends, header, block index, every block decoded, in order and where the index
    /// says, the numbers of primary alignments and merged pairs as in the header. Prints a line `file: reason` for each bad file and then exits with 1;
    /// silent when all are good. The format has no checksums: a damaged value that breaks none of this is not noticed
    Quickcheck(Files),
    /// a BAM file sorted by coordinate, with its index (.bai), as `samtools sort --write-index` does: by reference, start and strand,
    /// equal records in the order of the input, unplaced ones last. In memory when it fits; else the sorted parts go through one
    /// temporary file, about as large as the input. The order does not depend on the memory or the number of threads
    Sort(SortArgs),
    /// the index (.bai) of coordinate-sorted BAM files, written beside each, as `samtools index` does
    Index(IndexArgs),
    /// the files of ONE sample (lanes, runs) as one: counts of equal patterns and the header's statistics add up, as if the BAM files had
    /// been merged and scanned. The pair section is kept when all files have it. Refuses files with other references or scan
    /// options, with barcodes, or of the same BAM; and files with allele tables unless --drop-alleles. The inputs are held in memory
    Merge(MergeArgs),
}

#[derive(Args)]
pub(crate) struct Files {
    /// .sjc files
    #[arg(required = true)]
    files: Vec<PathBuf>,
    #[arg(long)]
    threads: Option<usize>,
}

/// Samples and places
#[derive(Args)]
pub(crate) struct Where {
    #[command(flatten)]
    of: Files,
    /// chr1, chr1:100-200 (1-based, inclusive) or, as in samtools, chr1:100 = from 100 to the end; with or without chr; repeatable
    #[arg(short = 'r', long = "region")]
    region: Vec<String>,
    /// BED file of places (0-based)
    #[arg(short = 'b', long, conflicts_with = "region")]
    bed: Option<PathBuf>,
}

#[derive(Args)]
pub(crate) struct Reads {
    /// count every mate on its own, multi-mapped ones too, as samtools does (no secondary alignments, duplicates or QC-failed reads);
    /// default: unique primary alignments, a merged pair of overlapping mates once, as `cov` and `query`. Deleted bases count as covered
    /// in both (`samtools depth -J`)
    #[arg(long)]
    mates: bool,
}

#[derive(Args)]
pub(crate) struct CoverageArgs {
    #[command(flatten)]
    at: Where,
    #[command(flatten)]
    reads: Reads,
}

#[derive(Args)]
pub(crate) struct DepthArgs {
    #[command(flatten)]
    at: Where,
    #[command(flatten)]
    reads: Reads,
    /// every position of the references or regions, also those without a read
    #[arg(short = 'a', long)]
    all: bool,
}

#[derive(Args)]
pub(crate) struct ViewArgs {
    /// reads whose span, introns included, overlaps the places, each once
    #[command(flatten)]
    at: Where,
    /// print the number of reads of each sample (sample,reads)
    #[arg(short = 'c', long)]
    count: bool,
    /// only reads with at least this many introns
    #[arg(long = "min-introns", default_value_t = 0)]
    min_introns: usize,
    /// only multi-mapped reads
    #[arg(long, conflicts_with = "unique")]
    multi: bool,
    /// only uniquely mapped reads
    #[arg(long)]
    unique: bool,
    /// every mate on its own, not merged pairs: what samtools counts
    #[arg(long)]
    mates: bool,
    /// also supplementary and secondary alignments (of the secondary ones only the spliced are stored)
    #[arg(long)]
    all: bool,
    /// folder for <sample>.bed (default: print the one file given)
    #[arg(short = 'o', long = "out")]
    out: Option<PathBuf>,
}

#[derive(Args)]
pub(crate) struct IndexArgs {
    /// .bam files
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// threads (default: all)
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct SortArgs {
    /// .bam file, in any order
    file: PathBuf,
    /// the sorted .bam file; its index is written beside it
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// memory to stay within (about), of the whole program and not per thread: 32G, 800M; `none`: no limit, never a temporary
    /// file. Default: 80 % of the memory free now
    #[arg(short = 'm', long)]
    mem: Option<String>,
    /// folder of the temporary file (default: that of the output)
    #[arg(long)]
    tmp: Option<PathBuf>,
    /// compression of the output: fast (a tenth larger, a third less time), default or best
    #[arg(long, default_value = "default", value_parser = ["fast", "default", "best"])]
    level: String,
    /// threads (default: all)
    #[arg(long)]
    threads: Option<usize>,
    /// replace an existing output
    #[arg(short = 'f', long)]
    force: bool,
}

#[derive(Args)]
pub(crate) struct MergeArgs {
    #[command(flatten)]
    of: Files,
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// name of the merged sample (default: the output's file name)
    #[arg(long)]
    sample: Option<String>,
    /// merge files with allele tables, leaving out the alleles and their links
    #[arg(long = "drop-alleles")]
    drop_alleles: bool,
    /// replace an existing output
    #[arg(short = 'f', long)]
    force: bool,
}

pub(crate) fn run(cmd: SamCmd) -> Result<()> {
    let done = match cmd {
        SamCmd::Flagstat(a) => flagstat(&a),
        SamCmd::Idxstats(a) => idxstats(&a),
        SamCmd::Coverage(a) => coverage(&a),
        SamCmd::Depth(a) => depth(&a),
        SamCmd::View(a) => view(&a),
        SamCmd::Quickcheck(a) => quickcheck(&a),
        SamCmd::Merge(a) => merge(&a),
        SamCmd::Sort(a) => sort(&a),
        SamCmd::Index(a) => index(&a),
    };
    // `| head` has read enough
    match done {
        Err(e) if e.downcast_ref::<std::io::Error>().is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe) => Ok(()),
        r => r,
    }
}

impl Files {
    fn open(&self) -> Result<Vec<Sample>> {
        he_par::init(self.threads, None);
        Ok(sql::open(&self.files, None)?.samples)
    }
}

impl Where {
    fn open(&self) -> Result<(Vec<Sample>, Area)> {
        let samples = self.of.open()?;
        let (area, notes) = samlike::area(&samples, &self.region, self.bed.as_deref().map(read_bed).transpose()?)?;
        notes.iter().for_each(|n| eprintln!("note: {n}"));
        Ok((samples, area))
    }
}

impl Reads {
    fn rule(&self) -> Rule {
        if self.mates { Rule::Mates } else { Rule::Fragments }
    }
}

fn out() -> BufWriter<std::io::Stdout> {
    BufWriter::with_capacity(1 << 20, std::io::stdout())
}

fn share(a: u64, of: u64) -> String {
    if of == 0 { String::new() } else { format!("{:.6}", a as f64 / of as f64) }
}

/// 32G, 1.5G, 800M, 64K or bytes; `none`: None
fn memory(s: &str) -> Result<Option<u64>> {
    if s == "none" {
        return Ok(None);
    }
    let t = s.trim_end_matches(['B', 'b', 'i']);
    let (n, unit) = match t.char_indices().last() {
        Some((i, c)) if c.is_ascii_alphabetic() => (&t[..i], c.to_ascii_uppercase()),
        _ => (t, ' '),
    };
    let shift = match unit {
        ' ' => 0,
        'K' => 10,
        'M' => 20,
        'G' => 30,
        'T' => 40,
        _ => bail!("--mem {s}: give a size as 32G or 800M, or none"),
    };
    let n: f64 = n.parse().ok().filter(|n| *n > 0.0).with_context(|| format!("--mem {s}: give a size as 32G or 800M, or none"))?;
    let b = (n * (1u64 << shift) as f64) as u64;
    ensure!(b >= 256 << 20, "--mem {s}: at least 256M");
    Ok(Some(b))
}

fn sort(a: &SortArgs) -> Result<()> {
    he_par::init(a.threads, None);
    if a.out.exists() {
        ensure!(a.force, "sort: {} exists (-f to replace it)", a.out.display());
        ensure!(a.out.canonicalize()? != a.file.canonicalize()?, "sort: the output is the input");
    }
    let mem = match &a.mem {
        Some(s) => memory(s)?,
        None => he_par::available_mem().map(|m| m / 5 * 4),
    };
    let level = match a.level.as_str() {
        "best" => he_zip::Level::Best,
        "fast" => he_zip::Level::Fast,
        _ => he_zip::Level::Default,
    };
    let d = hesjc_bam::sort::sort(&a.file, &a.out, &hesjc_bam::sort::SortOpts { mem, tmp: a.tmp.clone(), level })?;
    let how = if d.spills == 0 { "in memory".to_string() } else { format!("{} parts through {:.1} GB of temporary file", d.spills, d.spilled as f64 / 1e9) };
    eprintln!("{} records, {how} -> {}", d.records, a.out.display());
    if !d.indexed {
        eprintln!("note: no index: a reference is longer than a .bai can hold (512 Mb)");
    }
    Ok(())
}

fn index(a: &IndexArgs) -> Result<()> {
    he_par::init(a.threads, None);
    for f in &a.files {
        let n = hesjc_bam::index::write(f)?;
        eprintln!("{}: {n} records -> {}.bai", f.display(), f.display());
    }
    Ok(())
}

fn flagstat(a: &Files) -> Result<()> {
    let samples = a.open()?;
    let mut w = out();
    writeln!(w, "sample,records,primary,secondary,supplementary,mapped,primary_mapped,duplicates,paired,properly_paired,both_mates_mapped,singletons,mate_other_reference,multi_mapped,mapped_share,duplicate_share,properly_paired_share,singleton_share,multi_mapped_share")?;
    let opt = |v: Option<u64>| v.map_or_else(String::new, |x| x.to_string());
    for (s, f) in samples.iter().zip(he_par::map(&samples, |s| counts::flagstat(&s.sjc))) {
        let of = |v: Option<u64>, n: Option<u64>| v.zip(n).map_or_else(String::new, |(v, n)| share(v, n));
        let row = [
            f.records.to_string(),
            f.primary.to_string(),
            f.secondary.to_string(),
            f.supplementary.to_string(),
            f.mapped.to_string(),
            f.primary_mapped.to_string(),
            opt(f.duplicates),
            opt(f.paired),
            opt(f.properly_paired),
            opt(f.both_mates_mapped),
            opt(f.singletons),
            opt(f.mate_other_ref),
            f.multi.to_string(),
            share(f.mapped, f.records),
            of(f.duplicates, Some(f.primary)),
            of(f.properly_paired, f.paired),
            of(f.singletons, f.paired),
            share(f.multi, f.primary_mapped),
        ];
        writeln!(w, "{},{}", s.name, row.join(","))?;
        let lost = counts::unusable(&s.sjc);
        if lost > 0 {
            eprintln!("note: {}: {lost} mapped records with an unusable CIGAR are in the header's counts only", s.name);
        }
        if s.sjc.bc.as_ref().is_some_and(|b| b.umi_dedup) {
            eprintln!("note: {}: a molecule counts once in duplicates, the pair columns and multi_mapped (UMI duplicates are not stored)", s.name);
        }
    }
    Ok(w.flush()?)
}

fn idxstats(a: &Files) -> Result<()> {
    let samples = a.open()?;
    let mut w = out();
    writeln!(w, "sample,chrom,length,primary,multi_mapped")?;
    for (s, by_ref) in samples.iter().zip(he_par::map(&samples, |s| counts::tally(&s.sjc))) {
        for ((name, len), t) in s.sjc.refs.iter().zip(by_ref) {
            writeln!(w, "{},{name},{len},{},{}", s.name, t.primary, t.multi)?;
        }
    }
    Ok(w.flush()?)
}

fn coverage(a: &CoverageArgs) -> Result<()> {
    let (samples, area) = a.at.open()?;
    let got = cover::coverage(&samples, &area, a.reads.rule());
    let mut w = out();
    writeln!(w, "sample,chrom,start,end,reads,covered_bases,covered_share,mean_depth")?;
    for (s, v) in samples.iter().zip(&got) {
        for (l, c) in area.loci.iter().zip(v) {
            let len = (l.e - l.s) as u64;
            writeln!(w, "{},{},{},{},{},{},{},{:.4}", s.name, l.chrom, l.s + 1, l.e, c.reads, c.covered, share(c.covered, len), c.bases as f64 / len as f64)?;
        }
    }
    Ok(w.flush()?)
}

fn depth(a: &DepthArgs) -> Result<()> {
    let (samples, area) = a.at.open()?;
    let mut w = out();
    cover::depth(&samples, &area, a.reads.rule(), a.all, &mut w)?;
    Ok(w.flush()?)
}

fn view(a: &ViewArgs) -> Result<()> {
    ensure!(a.count || a.out.is_some() || a.at.of.files.len() == 1, "view: give the folder for the BED files of several samples (-o)");
    let (samples, area) = a.at.open()?;
    let shown = Shown { mates: a.mates, all: a.all, multi: (a.multi || a.unique).then_some(a.multi), min_introns: a.min_introns };
    if a.count {
        println!("sample,reads");
        samples.iter().zip(view::count(&samples, &area, &shown)).for_each(|(s, n)| println!("{},{n}", s.name));
        return Ok(());
    }
    let Some(dir) = &a.out else {
        let mut w = out();
        view::bed(&samples, 0, &area, &shown, &mut w)?;
        return Ok(w.flush()?);
    };
    std::fs::create_dir_all(dir)?;
    for (i, s) in samples.iter().enumerate() {
        let f = dir.join(format!("{}.bed", s.name));
        let mut w = BufWriter::with_capacity(1 << 20, std::fs::File::create(&f).with_context(|| f.display().to_string())?);
        view::bed(&samples, i, &area, &shown, &mut w)?;
        w.flush()?;
    }
    eprintln!("{} samples -> {}", samples.len(), dir.display());
    Ok(())
}

fn quickcheck(a: &Files) -> Result<()> {
    he_par::init(a.threads, None);
    let bad: Vec<String> = a.files.iter().zip(he_par::map(&a.files, |f| verify::quickcheck(f))).filter_map(|(f, r)| r.err().map(|e| format!("{}: {e:#}", f.display()))).collect();
    bad.iter().for_each(|l| println!("{l}"));
    if !bad.is_empty() {
        std::process::exit(1);
    }
    Ok(())
}

fn merge(a: &MergeArgs) -> Result<()> {
    he_par::init(a.of.threads, None);
    if a.out.exists() {
        ensure!(a.force, "merge: {} exists (-f to replace it)", a.out.display());
        let out = a.out.canonicalize()?;
        if a.of.files.iter().any(|f| f.canonicalize().is_ok_and(|f| f == out)) {
            bail!("merge: the output is one of the inputs");
        }
    }
    let name = a.sample.clone().unwrap_or_else(|| crate::stem(&a.out));
    let (s, notes) = merge::merge(&a.of.files, &name, a.drop_alleles)?;
    notes.iter().for_each(|n| eprintln!("note: {n}"));
    s.write_safe(&a.out)?;
    eprintln!("{} files, {} records -> {}", a.of.files.len(), s.stats.n_records, a.out.display());
    Ok(())
}
