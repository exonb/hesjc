//! Reads to `.sjc` without a BAM (`hesjc_align`): the genome index and its annotation tables, the alignment of FASTQ or SRA runs
//! (trimmed in memory as fastp would), and trimmed FASTQ for other programs.
use anyhow::{bail, Context, Result};
use clap::{Args, Subcommand};
use hesjc_align::reads::Input;
use hesjc_core::settings::Settings;
use std::path::PathBuf;

#[derive(Subcommand)]
pub(crate) enum AlignCmd {
    /// paired (or, without --r2, single-end) FASTQ, or an SRA run read directly (--sra), aligned to the genome: PREFIX.sjc
    /// (the tables of a scan of the alignments, made as they leave the sort: no BAM is needed), PREFIX.ReadsPerGene.tab, the
    /// microexon table PREFIX.me.tsv and PREFIX.summary.tsv. Raw reads are fine: poly(G) tails and adapters are cut in memory as fastp
    /// does (PREFIX.trim.csv, PREFIX.insert.csv). A BAM only when asked for (--bam coord)
    Align(AlignArgs),
    /// the genome folder of `align` from a FASTA (plain or gzip): seq.hseq and the seed index seed.hseed (about 3 GB for mm39 /
    /// hg38, 1.5 min, 8 GB to build). A folder made by `heref fetch` (genome/<spec>) already is one; the motif and loci tables
    /// (align/) are made on first use, the loci from its anno.hanno
    #[command(name = "align-index")]
    AlignIndex {
        #[arg(long)]
        fasta: PathBuf,
        #[arg(short, long)]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the genome-wide splice-motif tables of an index (align/ of a genome folder; made on first use anyway)
    #[command(name = "align-motif")]
    AlignMotif {
        #[arg(long)]
        index: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the loci of `align` from another annotation than the genome folder's: GTF (through its .hanno) or .hanno -> genes.tsv,
    /// introns.tsv, transcripts.tsv in OUT (give it as --annot; every gene type kept)
    #[command(name = "align-annot")]
    AlignAnnot {
        /// a GTF (plain or gzip) or a .hanno
        #[arg(long)]
        gtf: PathBuf,
        #[arg(short, long)]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the microexon tables of many runs (PREFIX.me.tsv) as one table, a row per locus and a column per sample
    #[command(name = "align-merge")]
    AlignMerge {
        #[arg(short, long)]
        out: PathBuf,
        files: Vec<PathBuf>,
    },
    /// every 32-mer of a sequence, both strands: its exact matches in the genome, as the seeding of `align` finds them
    #[command(name = "align-query")]
    AlignQuery {
        #[arg(long)]
        index: PathBuf,
        #[arg(long)]
        seq: String,
        /// positions shown per 32-mer
        #[arg(long, default_value_t = 5)]
        show: usize,
    },
    /// FASTQ of FASTQ or of an SRA run, trimmed and filtered as fastp by default (poly(G) tails; adapters by mate overlap or learnt
    /// sequence; pairs failing Q15 40 % / N > 5 / length < 15 dropped), for other programs. `--sra RUN.sra --no-trim --no-filter` is
    /// the run as fasterq-dump --split-files writes it. `align` takes the same inputs and trims by itself. Tallies in
    /// O1-stem.trim.csv, fragment lengths in O1-stem.insert.csv
    Fq(FqArgs),
}

#[derive(Args)]
pub(crate) struct Reads {
    #[arg(long)]
    r1: Option<PathBuf>,
    /// mate 2; without it the reads are single-end
    #[arg(long)]
    r2: Option<PathBuf>,
    /// an SRA run (.sra) read directly, without fasterq-dump: pairs or single reads by its layout. Repeated: the runs of
    /// one library, read one after the other (all paired or all single-end)
    #[arg(long, conflicts_with_all = ["r1", "r2"])]
    sra: Vec<PathBuf>,
    /// only the first N pairs
    #[arg(long)]
    max_pairs: Option<u64>,
}

impl Reads {
    fn input(&self) -> Result<Input<'_>> {
        Ok(match &self.r1 {
            _ if !self.sra.is_empty() => Input::sra(&self.sra)?,
            Some(r1) => Input::Fastq(r1, self.r2.as_deref()),
            None => bail!("give --r1 or --sra"),
        })
    }
}

#[derive(Args)]
pub(crate) struct FqArgs {
    #[command(flatten)]
    reads: Reads,
    /// read 1 (.gz: gzip)
    #[arg(long)]
    o1: PathBuf,
    /// read 2 (paired input)
    #[arg(long)]
    o2: Option<PathBuf>,
    #[arg(long)]
    no_trim: bool,
    #[arg(long)]
    no_filter: bool,
    /// Nanopore cDNA reads: cut the kit's primers with everything outside them and the poly(A) tail, split fused reads,
    /// turn reads into the transcript's sense (header tag or:A:+ / - / ?). No quality filter
    #[arg(long, conflicts_with_all = ["o2", "r2", "no_trim", "no_filter"])]
    long: bool,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct AlignArgs {
    #[arg(long)]
    index: PathBuf,
    /// folder with genes.tsv / introns.tsv / transcripts.tsv (default: align/ of the genome folder, made from its anno.hanno;
    /// the folder of an older index)
    #[arg(long)]
    annot: Option<PathBuf>,
    #[command(flatten)]
    reads: Reads,
    /// output prefix; the sample is its file name. With --samples a folder
    #[arg(short, long)]
    out: PathBuf,
    /// --long: the samples of a study in one run, a CSV with the columns sample,input (several files of one: a.sra;b.sra). New introns are
    /// judged once, by the reads of all, so none is taken in one sample and refused in another. ~150 bytes of memory an insert
    #[arg(long, requires = "long", conflicts_with_all = ["r1", "sra"])]
    samples: Option<PathBuf>,
    /// a 10x 3' single-cell library: read 1 is barcode and UMI, read 2 the cDNA (mapped as a single read); 10xv3 (also v3.1) or 10xv2.
    /// Writes PREFIX.ssjc (barcodes and UMIs corrected as STARsolo does) instead of the .sjc, and PREFIX.solo.csv; with --bam coord
    /// the records carry CR CY UR UY CB UB
    #[arg(long, requires = "whitelist", value_name = "CHEMISTRY")]
    solo: Option<String>,
    /// the barcodes of the chemistry, one a line (.gz too)
    #[arg(long, requires = "solo")]
    whitelist: Option<PathBuf>,
    /// no .sjc
    #[arg(long)]
    no_sjc: bool,
    /// the .sjc keeps which mates belong together when they do not overlap (as `scan --pairs`)
    #[arg(long)]
    pairs: bool,
    /// scan setting key=value of the .sjc (repeatable; `hesjc docs params`): the allele rules snp_min_q, snp_min_alt, snp_trim,
    /// snp_links (default here: true)
    #[arg(long = "set")]
    set: Vec<String>,
    /// no allele table in the .sjc (by default it counts the alleles against the genome of the index, with the patterns that carry
    /// them, as `scan --set snp_fasta=genome.fa --set snp_links=true`)
    #[arg(long)]
    no_snp: bool,
    /// alignments: none | coord (coordinate-sorted) | unsorted
    #[arg(long, default_value = "none")]
    bam: String,
    /// deflate level of the BAM (0-1 fastest, 2-4 fast, 5-7 default, 8-9 best)
    #[arg(long, default_value_t = 1)]
    bam_level: u32,
    /// memory for sorting before sorted runs go to disk (GiB) [default: 4, 1 with --low-mem]
    #[arg(long)]
    sort_mem: Option<f64>,
    /// low memory: motif tables only inside genes, memo of results capped (--memo-mem 2), --sort-mem 1; same output, somewhat slower
    #[arg(long)]
    low_mem: bool,
    /// map the index files instead of loading private copies: concurrent runs share them
    #[arg(long)]
    mmap: bool,
    /// cap of the per-sequence result memo (GiB, approximate); beyond it results are computed again
    #[arg(long)]
    memo_mem: Option<f64>,
    /// hit lists of seed windows in repeat families kept for reuse (GiB; 0 = off) [default: 0.5, 0.25 with --low-mem]
    #[arg(long)]
    win_memo: Option<f64>,
    /// BAM tags: all | minimal (NH HI AS nM XS)
    #[arg(long, default_value = "all")]
    tags: String,
    /// also keep mates without a proper partner (single mates, discordant pairs) as single alignments, and count a lone mapped mate;
    /// default: such pairs are unmapped and not counted, as STAR
    #[arg(long)]
    unpaired: bool,
    /// pairs aligned to more loci are unmapped (STAR outFilterMultimapNmax)
    #[arg(long, default_value_t = 10)]
    max_multi: usize,
    /// exact matches only (no mismatch / clipping tier)
    #[arg(long)]
    no_tol: bool,
    /// tolerant tier: the one edit is a mismatch only, no deletion (1-19 nt) or insertion (1-10 nt)
    #[arg(long)]
    no_indel: bool,
    /// no loose tier (mates the exact and tolerant tiers leave unmapped: up to 5 mismatches, ungapped blocks joined through
    /// annotated introns)
    #[arg(long)]
    no_loose: bool,
    /// no trimming (default: poly(G) tails and adapters cut in memory as fastp does; with --solo also the template switch oligo and
    /// the poly(A) tail)
    #[arg(long)]
    no_trim: bool,
    /// map every pair (default: pairs failing fastp's read filters are dropped, as fastp drops them: a mate with > 40 % of its
    /// bases below Q15, > 5 N, or < 15 bases after trimming; counted in PREFIX.trim.csv)
    #[arg(long)]
    no_filter: bool,
    /// variants accepted as matches (contig, 1-based position, ref, alt per line)
    #[arg(long)]
    var: Option<PathBuf>,
    /// ReadsPerGene: also count multi-locus pairs whose loci all lie in one gene
    #[arg(long)]
    count_multi_same_gene: bool,
    /// per-mate text table of all explanations, for debugging: none | novel (mates with novel structure) | all
    #[arg(long, default_value = "none")]
    reads_table: String,
    /// result cache shared by runs (created if missing, new sequences appended)
    #[arg(long)]
    cache: Option<PathBuf>,
    /// decoy run: novel splice sites must carry the opposite-strand motif (chance-level control)
    #[arg(long)]
    decoy: bool,
    #[arg(long, default_value_t = 51)]
    max_me: usize,
    #[arg(long, default_value_t = 32)]
    max_expl: usize,
    /// a 32-base window found at more places than this tells nothing and is skipped; a mate with such windows only is looked for
    /// next to the other mate
    #[arg(long, default_value_t = 64)]
    max_hits: usize,
    #[arg(long, default_value_t = 200000)]
    max_work: usize,
    /// long cDNA reads (Nanopore), single: primers, barcodes and tails are cut (--no-trim: the reads as they are), fused reads split;
    /// writes PREFIX.lsjc, as `scan long` makes from a BAM, and with --bam coord the BAM. Uses --index, --annot, --sort-mem, --mmap
    /// and the inputs; the options of short reads do not apply
    #[arg(long, conflicts_with_all = ["r2", "solo", "cache", "var", "pairs", "decoy"])]
    long: bool,
    /// --long: study and platform kept in the .lsjc
    #[arg(long, default_value = "", requires = "long")]
    study: String,
    #[arg(long, default_value = "ONT", requires = "long")]
    platform: String,
    #[arg(long)]
    threads: Option<usize>,
}

pub(crate) fn run(cmd: AlignCmd) -> Result<()> {
    match cmd {
        AlignCmd::Align(a) => align(&a)?,
        AlignCmd::AlignIndex { fasta, out, threads } => {
            he_par::init(threads, None);
            hesjc_align::build(&fasta, &out)?
        }
        AlignCmd::AlignMotif { index, threads } => {
            he_par::init(threads, None);
            hesjc_align::motif::build(&index)?
        }
        AlignCmd::AlignAnnot { gtf, out, threads } => {
            he_par::init(threads, None);
            if gtf.extension().is_some_and(|e| e == he_ref::anno::EXT) {
                hesjc_align::annot::of_anno(&he_ref::anno::AnnoFile::open(&gtf)?, &out)?
            } else {
                hesjc_align::annot::prep(&gtf, &out)?
            }
        }
        AlignCmd::AlignMerge { out, files } => hesjc_align::merge::merge(&files, &out)?,
        AlignCmd::AlignQuery { index, seq, show } => query(&index, &seq, show)?,
        AlignCmd::Fq(a) => {
            he_par::init(a.threads, None);
            let t = std::time::Instant::now();
            if a.long {
                let st = hesjc_align::reads::write_fq_long(&a.reads.input()?, a.reads.max_pairs, &a.o1)?;
                st.write(&hesjc_align::reads::stem(&a.o1))?;
                eprintln!("[fq] {} in {:.1}s", st.line(), t.elapsed().as_secs_f64());
                return Ok(());
            }
            let prep = hesjc_align::reads::write_fq(&a.reads.input()?, a.reads.max_pairs, &a.o1, a.o2.as_deref(), !a.no_trim, !a.no_filter)?;
            let line = prep.report(&hesjc_align::reads::stem(&a.o1))?;
            eprintln!("[fq] {} in {:.1}s", line.unwrap_or_else(|| format!("{} pairs", prep.stats.pairs)), t.elapsed().as_secs_f64());
        }
    }
    Ok(())
}

/// the samples of --samples: name, files
fn sheet(p: &std::path::Path) -> Result<Vec<(String, Vec<PathBuf>)>> {
    let s = std::fs::read_to_string(p).with_context(|| p.display().to_string())?;
    let mut l = s.trim_start_matches('\u{feff}').lines().map(str::trim).filter(|x| !x.is_empty());
    anyhow::ensure!(l.next() == Some("sample,input"), "{}: the header is not sample,input", p.display());
    let v = l
        .map(|x| {
            let (n, f) = x.split_once(',').with_context(|| format!("{}: {x}", p.display()))?;
            anyhow::ensure!(!n.is_empty() && !n.contains(['/', '\\']), "{}: sample name {n:?}", p.display());
            Ok((n.to_string(), f.split(';').map(|x| x.trim().into()).collect()))
        })
        .collect::<Result<Vec<(String, Vec<PathBuf>)>>>()?;
    let names: std::collections::BTreeSet<&str> = v.iter().map(|x| x.0.as_str()).collect();
    anyhow::ensure!(!v.is_empty() && names.len() == v.len(), "{}: no sample, or a name twice", p.display());
    Ok(v)
}

/// .sra runs, or one FASTQ of single reads
fn files(f: &[PathBuf]) -> Result<Input<'_>> {
    match f {
        [x] if x.extension().is_none_or(|e| e != "sra") => Ok(Input::Fastq(x, None)),
        _ => Input::sra(f),
    }
}

fn align(a: &AlignArgs) -> Result<()> {
    he_par::init(a.threads, None);
    if a.long {
        anyhow::ensure!(a.bam != "unsorted", "--long: --bam none or coord");
        let annot = a.annot.clone().unwrap_or_else(|| hesjc_align::tables_dir(&a.index));
        let sheet = a.samples.as_deref().map(sheet).transpose()?;
        let samples = match &sheet {
            None => vec![hesjc_align::long::Sample { input: a.reads.input()?, out: a.out.clone() }],
            Some(v) => {
                std::fs::create_dir_all(&a.out)?;
                v.iter().map(|(n, f)| Ok(hesjc_align::long::Sample { input: files(f)?, out: a.out.join(n) })).collect::<Result<_>>()?
            }
        };
        return hesjc_align::long::run(&hesjc_align::long::LongOpts {
            index: &a.index,
            annot: &annot,
            samples,
            max_reads: a.reads.max_pairs,
            sjc: !a.no_sjc,
            bam: a.bam == "coord",
            bam_level: hesjc_align::bam::level(a.bam_level),
            sort_mem: (a.sort_mem.unwrap_or(4.0) * (1u64 << 30) as f64) as usize,
            trim: !a.no_trim,
            mmap: a.mmap,
            study: &a.study,
            platform: &a.platform,
            cmdline: std::env::args().collect::<Vec<_>>().join(" "),
        });
    }
    let mut snp_index = false;
    let sjc = if a.no_sjc {
        None
    } else {
        let mut s = Settings::default();
        s.snp.links = true;
        for kv in &a.set {
            let (k, v) = kv.split_once('=').with_context(|| format!("--set {kv}: key=value"))?;
            if !s.set(k, v)? {
                bail!("--set {k}: not a setting (`hesjc docs params`)");
            }
        }
        s.scan.pairs = a.pairs;
        if a.solo.is_some() {
            // the alleles of every cell only when asked for (--set snp_fasta=)
            s.scan.bc = Some(Default::default());
            s.scan.pairs = false;
        }
        if a.no_snp || a.solo.is_some() && s.scan.snp.is_none() {
            s.scan.snp = None;
        } else if s.scan.snp.is_none() {
            // the genome of the index; the fasta it was built from only names the table
            snp_index = true;
            s.snp.fasta = hesjc_align::read_meta(&a.index)?.fasta.into();
            s.scan.snp = Some(s.snp.clone());
        }
        Some(s.scan)
    };
    anyhow::ensure!(sjc.is_some() || a.bam != "none", "--no-sjc with --bam none writes no alignments");
    let solo = match (&a.solo, &a.whitelist) {
        (Some(c), Some(w)) => {
            anyhow::ensure!(a.bam != "unsorted", "--solo: barcodes are settled as the records leave the sort (--bam coord)");
            anyhow::ensure!(a.reads.input()?.paired(), "--solo: read 1 (barcode, UMI) and read 2 (cDNA)");
            Some(hesjc_align::solo::Solo::new(c, w, a.bam == "coord", !a.no_trim)?)
        }
        _ => None,
    };
    let annot = a.annot.clone().unwrap_or_else(|| hesjc_align::tables_dir(&a.index));
    let gib = |x: f64| (x * (1u64 << 30) as f64) as usize;
    hesjc_align::map::run(&hesjc_align::map::RunOpts {
        index: &a.index,
        annot: &annot,
        input: a.reads.input()?,
        out: &a.out,
        max_pairs: a.reads.max_pairs,
        reads: &a.reads_table,
        cache: a.cache.as_deref(),
        bam: &a.bam,
        sjc,
        snp_index,
        bam_level: hesjc_align::bam::level(a.bam_level),
        sort_mem: gib(a.sort_mem.unwrap_or(if a.low_mem { 1.0 } else { 4.0 })),
        max_multi: a.max_multi,
        cmdline: std::env::args().collect::<Vec<_>>().join(" "),
        var: a.var.as_deref(),
        tags: &a.tags,
        unpaired: a.unpaired,
        trim: !a.no_trim,
        // the single-cell pipelines drop no read
        filter: !a.no_filter && a.solo.is_none(),
        count_same: a.count_multi_same_gene,
        low_mem: a.low_mem,
        mmap: a.mmap,
        // hundreds of millions of reads
        memo_mem: a.memo_mem.or(a.low_mem.then_some(2.0)).or(a.solo.is_some().then_some(12.0)).map(gib),
        solo,
        win_memo: gib(a.win_memo.unwrap_or(if a.low_mem { 0.25 } else { 0.5 })),
        cfg: hesjc_align::map::Cfg {
            max_me: a.max_me,
            max_expl: a.max_expl,
            max_hits: a.max_hits,
            max_work: a.max_work,
            decoy: a.decoy,
            tol: !a.no_tol,
            indel: !a.no_indel,
            loose: !a.no_loose,
        },
    })
}

fn query(index: &std::path::Path, seq: &str, show: usize) -> Result<()> {
    he_par::init(None, None);
    hesjc_align::prepare(index)?;
    let ix = hesjc_align::Index::open(index)?;
    let r = hesjc_align::genome::Ref::new(&ix)?;
    let s: Vec<u8> = seq.bytes().map(hesjc_align::enc).collect::<Option<_>>().context("--seq: ACGT only")?;
    let rc: Vec<u8> = s.iter().rev().map(|&b| 3 - b).collect();
    println!("offset\tstrand\thits\tpositions");
    for (strand, q) in [('+', &s), ('-', &rc)] {
        for (i, h) in hesjc_align::search::find32(&r, q) {
            let shown: Vec<String> = h
                .iter()
                .take(show)
                .map(|&g| {
                    let (ci, p) = ix.locate(g as u64);
                    format!("{}:{}", ix.meta.contigs[ci].name, p + 1)
                })
                .collect();
            println!("{i}\t{strand}\t{}\t{}", h.len(), shown.join(","));
        }
    }
    Ok(())
}
