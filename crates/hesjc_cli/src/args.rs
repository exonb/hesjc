//! The command line: its subcommands and their arguments.
use clap::{Parser, Subcommand};
use crate::VERSION;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "hesjc", version = VERSION, long_version = crate::long_version(), about = "hesjc: BAM files -> .sjc read tables, their upgrades and imports; the .jcdb annotation index, and queries on both")]
pub(crate) struct Cli {
    #[command(subcommand)]
    pub(crate) cmd: Cmd,
}

#[derive(Subcommand)]
pub(crate) enum Cmd {
    /// BAM files -> .sjc. With a project file: every sample of its groups into its sjc folder (the stored scans that are still
    /// valid are kept); otherwise one .sjc per
    /// --bam into -o, named after the file stem
    Scan {
        /// project file (groups, bam_dir / bams, cache / sjc_dir, the `hesjc:` section)
        #[arg(value_name = "CONFIG")]
        config: Option<PathBuf>,
        #[arg(long = "bam")]
        bams: Vec<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: Option<PathBuf>,
        /// folder with <sample>.bam (overrides the project file)
        #[arg(long = "bam-dir")]
        bam_dir: Option<PathBuf>,
        /// cache folder (overrides the project file)
        #[arg(long)]
        cache: Option<PathBuf>,
        #[arg(long)]
        threads: Option<usize>,
        /// no mate pair resolution: no merged fragments (fsplice / fexon), no pair section
        #[arg(long = "no-mate-merge")]
        no_mate_merge: bool,
        /// also keep which mates belong together when they do not overlap. Only pair-level counts, such as `export dexseq`, need it;
        /// the file is 10 - 50 % larger, the more the shorter the reads. A stored file without the pairs is scanned again
        #[arg(long)]
        pairs: bool,
        /// scan again even when a valid .sjc is stored
        #[arg(long)]
        force: bool,
        /// setting key=value (repeatable; `hesjc docs params`)
        #[arg(long = "set")]
        set: Vec<String>,
    },
    /// add the pair section (every clean mate pair on one reference that is not merged, once; the pair level of the readers)
    /// to stored .sjc files without rescanning their tables: each BAM is read once (it must be the BAM of the scan); the file is
    /// rewritten with its table blocks copied as bytes, the section and a new index (written to a temporary file and renamed)
    Pairs {
        /// the .sjc files, one per --bam in the same order (or --sjc-dir)
        files: Vec<PathBuf>,
        #[arg(long = "bam", required = true)]
        bams: Vec<PathBuf>,
        /// folder with <BAM file stem>.sjc (instead of the files)
        #[arg(long = "sjc-dir")]
        sjc_dir: Option<PathBuf>,
        #[arg(long)]
        threads: Option<usize>,
        /// replace a pair section the file already has
        #[arg(long)]
        force: bool,
    },
    /// BAM(s) with cell / spot barcodes (STARsolo CB / UB) -> .ssjc (one record set per barcode, UMI duplicates counted once);
    /// named after the file stem
    Ssjc {
        #[arg(long = "bam", required = true)]
        bams: Vec<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
        #[arg(long = "barcode-tag", default_value = "CB")]
        barcode_tag: String,
        /// UMI tag (empty = none)
        #[arg(long = "umi-tag", default_value = "UB")]
        umi_tag: String,
        /// the barcodes to keep: a text file (or .gz), one in the first column of each line (called cells, spots under tissue). Reads of
        /// the others are counted without a barcode. With a list the scan needs little memory, whatever the size of the BAM
        #[arg(long)]
        barcodes: Option<PathBuf>,
        #[arg(long = "no-umi-dedup")]
        no_umi_dedup: bool,
        #[arg(long = "no-mate-merge")]
        no_mate_merge: bool,
        /// barcode table (barcode,celltype): report reads and cells per cell type
        #[arg(long)]
        cells: Option<PathBuf>,
        /// allele setting key=value (repeatable; the snp_* of `hesjc docs params`): snp_fasta=genome.fa counts the alleles of every
        /// cell, snp_links=true also keeps which patterns carry them
        #[arg(long = "set")]
        set: Vec<String>,
    },
    /// long-read BAM(s) -> .lsjc: the tables of a .sjc for long reads, every read with all its introns and both ends, so that the other
    /// commands read it too; one per --bam into -o, named after the file stem (an up-to-date file is kept)
    Lscan {
        #[arg(long = "bam", required = true)]
        bams: Vec<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// data set name stored in the files (default: `<grandparent>_<parent>` of the first BAM)
        #[arg(long)]
        study: Option<String>,
        /// sequencing platform stored in the files
        #[arg(long, default_value = "ont")]
        platform: String,
        /// single-cell / spatial long reads: the BAM tag with the barcode (e.g. CB)
        #[arg(long = "barcode-tag")]
        barcode_tag: Option<String>,
        /// the tag with the UMI (e.g. UB): the molecules are stored too, each as its most complete read
        #[arg(long = "umi-tag", requires = "barcode_tag")]
        umi_tag: Option<String>,
        /// the barcodes to keep, as for `ssjc`
        #[arg(long, requires = "barcode_tag")]
        barcodes: Option<PathBuf>,
    },
    /// regtools-style junction files (`regtools junctions extract`, BED12: reads, longest overhang on each side), one <sample>.junc per
    /// .sjc: the input of LeafCutter's clustering and of Shiba, without reading the BAMs again. Same rules as regtools: anchor on the
    /// longest overhang of each side, intron length bounds, secondary alignments counted; strand from the library, for unstranded
    /// libraries from the XS tag ('?' without one)
    Junc {
        /// .sjc files
        #[arg(required = true)]
        sjc: Vec<PathBuf>,
        /// output folder
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// fr-unstranded | fr-firststrand | fr-secondstrand (default: from each file's strand counts)
        #[arg(long)]
        lib_type: Option<String>,
        /// minimum overhang on both sides (regtools -a)
        #[arg(long, default_value_t = 8)]
        anchor: i64,
        /// shortest intron (regtools -m)
        #[arg(long, default_value_t = 50)]
        min_intron: i64,
        /// longest intron (regtools -M)
        #[arg(long, default_value_t = 500_000)]
        max_intron: i64,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// long reads in regions, for plots: from .lsjc files (--lsjc NAME=FILE, repeatable) the depth per bin, the junctions and the read
    /// chains (isoforms) inside each region: <out>.cov.csv, <out>.junc.csv, <out>.chains.csv
    Lregion {
        #[arg(long = "lsjc", required = true)]
        lsjc: Vec<String>,
        /// chrom:start-end, 0-based half-open; repeat for several
        #[arg(long, required = true)]
        region: Vec<String>,
        /// bins over the region (default: one per base)
        #[arg(long)]
        bins: Option<usize>,
        /// read chains kept per library, most reads first
        #[arg(long, default_value_t = 30)]
        top: usize,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// the annotation of a .jcdb as two CSV tables: <out>.exons.csv (unique exons with their flags: coding, nmd, poison, ri_tx,
    /// terminal_only, term_overlap, in_cds, terminal, internal) and <out>.tx.csv (transcripts: biotype, tags, span, 5' / 3' end,
    /// CDS span)
    Annot {
        jcdb: PathBuf,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// GTF (plain or .gz) -> the annotation file (.hanno, he_ref) beside it; every command builds it on first use, this one
    /// rebuilds it, or merges an NCBI RefSeq annotation in
    Jcdb {
        /// project file (gtf or db_dir + species, jcdb_dir)
        #[arg(value_name = "CONFIG")]
        config: Option<PathBuf>,
        #[arg(long)]
        gtf: Option<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: Option<PathBuf>,
        /// an NCBI RefSeq GTF merged in by coordinates (Ensembl primary: same intron chain = the Ensembl transcript takes the
        /// NCBI id; others join the gene sharing the most splice sites, or the gene of their NCBI gene)
        #[arg(long = "add-gtf")]
        add_gtf: Option<PathBuf>,
        /// the NCBI assembly report of --add-gtf (RefSeq accessions -> chromosome names)
        #[arg(long)]
        report: Option<PathBuf>,
        /// the genome (FASTA or .hseq): chromosome lengths and the splice-motif check of --add-gtf
        #[arg(long)]
        fasta: Option<PathBuf>,
    },
    /// rewrite older .sjc files (v4 - v9) in the current format v10, each checked to read back pattern by pattern as the old file
    /// (less its unspliced secondary alignments, which v8 and later do not keep) before it replaces it; v8 and v9 files are also read
    /// as they are, but take more room. Upgraded files and v8 files have the tables of a scan of their BAM without the quality marks (`scan.quality`:
    /// duplicates, QC-fail, MAPQ); from v6 or older also without the indel record (`scan.indels`): rescan the BAM for those
    Upgrade {
        files: Vec<PathBuf>,
        /// write the plain column forms only (setting `compress: false`)
        #[arg(long = "no-compress")]
        no_compress: bool,
    },
    /// the metadata of a .sjc (YAML: bam, scan, reads, qc ...), or set values of it, appended to the file: --set qc.rin=8.5 (any section but scan /
    /// reads, which are made from the file)
    Meta {
        file: PathBuf,
        #[arg(long = "set")]
        set: Vec<String>,
    },
    /// build .sjc files without BAMs from per-sample junction counts and read starts (text form); writes <out>/<sample>.sjc. Run
    /// the project with `sjc_only: true`
    Import {
        /// one text file per sample (gzip or plain)
        files: Vec<PathBuf>,
        /// folder for the .sjc files
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// recount3: cut a project's junction matrix (MM / RR / ID) into one <sample id>.jx.gz per sample (input of r3-sjc)
    #[command(name = "r3-split")]
    R3Split {
        #[arg(long)]
        mm: PathBuf,
        #[arg(long)]
        rr: PathBuf,
        #[arg(long)]
        id: PathBuf,
        /// folder for the per-sample files
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// recount3: one sample (one or more runs) from bigWig coverage + junction counts straight to a .sjc (no BAM; run the project
    /// with `sjc_only: true` and an unstranded library type). Coverage and counts of the runs are summed
    #[command(name = "r3-sjc")]
    R3Sjc {
        /// sample name (the .sjc is <name>.sjc in the project)
        #[arg(long)]
        name: String,
        /// bigWig of each run (comma separated); none = junction reads only (needs --sizes or --chain)
        #[arg(long, value_delimiter = ',')]
        bw: Vec<PathBuf>,
        /// chromosome lengths (`<name> <length>`, e.g. STAR chrNameLength.txt) for a junction-only file
        #[arg(long)]
        sizes: Option<PathBuf>,
        /// <sample id>.jx.gz of each run from r3-split (comma separated)
        #[arg(long, value_delimiter = ',', required = true)]
        jx: Vec<PathBuf>,
        #[arg(long)]
        read_len: u32,
        #[arg(long)]
        paired: bool,
        /// liftover chain (source -> target assembly, e.g. mm10ToMm39.over.chain.gz)
        #[arg(long)]
        chain: Option<PathBuf>,
        /// junction counts taken as fragments (default, recount3) or as mates
        #[arg(long, default_value = "fragment")]
        level: String,
        /// output .sjc (written through a temporary file)
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// library type of each .sjc from its header (spliced reads agreeing with the XS strand under fr-firststrand); folders = their
    /// *.sjc. Prints sample, agree, disagree, share, type, and a last line with the type `lib_type: auto` would take
    Strand {
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
    /// check: the pattern tables of two .sjc files are the same, pattern by pattern
    #[command(hide = true)]
    SjcSame { a: PathBuf, b: PathBuf },
    /// can the annotation's exon boundaries cut genes into windows no splice read crosses? Per sample the junction reads with
    /// both ends on cut points (annotated exon starts / ends, gene ends) and those with an end inside a window; every off-cut
    /// end over the samples with its reads and its share of the splicing at its partner end (<out>_samples.csv, <out>_sites.tsv)
    Gridcheck {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output prefix
        #[arg(short = 'o', long = "out", default_value = "gridcheck")]
        out: PathBuf,
        /// genome (with .fai): the strand of an unstranded junction from its splice motif
        #[arg(long)]
        fasta: Option<PathBuf>,
        /// cut points added to the annotation (gridfill's <prefix>_cuts.tsv)
        #[arg(long = "extra-cuts")]
        extra_cuts: Option<PathBuf>,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the shape of every gene's locus from the annotation alone (CSV): transcripts, basic ones, the spread of their 5' and 3'
    /// ends, the shortest basic transcript's share of the locus, same-strand genes overlapping it, the canonical transcript's exonic length; to pick genes whose transcripts
    /// all cover about the same span
    Loci {
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output CSV
        #[arg(short = 'o', long = "out", default_value = "loci.csv")]
        out: PathBuf,
    },
    /// transcript models from the junction chains of the samples (what StringTie contributes to a Shiba run, without the BAMs): new
    /// transcripts only, GTF; put it after the annotation (`cat`) for an assembled annotation
    AssembleGtf {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output GTF
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// fragments (all samples) a junction and an edge need
        #[arg(long, default_value_t = 4.0)]
        min_reads: f64,
        /// a junction needs this share of the most supported junction at its donor and at its acceptor
        #[arg(long, default_value_t = 0.01)]
        frac: f64,
        /// extent of a terminal exon the annotation gives none for
        #[arg(long, default_value_t = 150)]
        end_len: i64,
        /// minimum overhang on both sides of a junction
        #[arg(long, default_value_t = 8)]
        anchor: i64,
        /// write chromosome names without the chr prefix (Ensembl GTFs)
        #[arg(long)]
        plain: bool,
        /// fr-unstranded | fr-firststrand | fr-secondstrand (default: from the first file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// per gene and sample, on the gene's strand: the largest junction read count, the depth at its two exon edges, and the
    /// depth of the gene's exons (peak, 90th percentile, median, mean); fragments on both scales (CSV, one row per sample and gene)
    Jdepth {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output CSV
        #[arg(short = 'o', long = "out", default_value = "jdepth.csv")]
        out: PathBuf,
        /// only these genes (names, comma separated)
        #[arg(long, value_delimiter = ',')]
        genes: Option<Vec<String>>,
        /// also every junction of the genes (CSV): reads, reads of all junctions at each end, the depth beside each end
        #[arg(long)]
        junctions: Option<PathBuf>,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the reads of every annotated intron in each sample, in one pass: spliced reads, mean depth of the intron's body (without the
    /// exons inside it), mean depth of the exonic bases beside it (<out>.spliced.csv, .depth.csv, .flank.csv; one column per sample)
    Introns {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output prefix
        #[arg(short = 'o', long = "out", default_value = "introns")]
        out: PathBuf,
        /// least bases of the intron outside every exon
        #[arg(long = "min-body", default_value_t = 40)]
        min_body: i64,
        /// least spliced reads in the mean over the samples
        #[arg(long = "min-reads", default_value_t = 10.0)]
        min_reads: f64,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// complete the annotation's cut points from the splice ends common to the samples: each common end that is no
    /// annotated exon boundary is read as a new site in an exon, an exon extension, a new exon, a new terminal exon or outside genes
    /// (<out>_novel.tsv, <out>_cuts.tsv, <out>_readthrough.tsv)
    Gridfill {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// genome (with .fai): the strand of an unstranded junction from its splice motif
        #[arg(long)]
        fasta: PathBuf,
        /// a junction is common when this share of the samples has it
        #[arg(long = "min-frac", default_value_t = 0.5)]
        min_frac: f64,
        /// output prefix
        #[arg(short = 'o', long = "out", default_value = "gridfill")]
        out: PathBuf,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the natural spread of every junction's use (its share at the donor and at the acceptor end) in a baseline of healthy samples:
    /// rho within each study, pooled over the studies; a prior of the dispersion for group tests (he_bin cache, section `jprior`)
    Jprior {
        /// TSV: study <TAB> .sjc path, one sample per line
        #[arg(long)]
        list: PathBuf,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output (.hbc)
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// an end keeps its rho with at least this many samples (in studies with >= 2 there)
        #[arg(long = "min-k", default_value_t = 10)]
        min_k: u32,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// cut every gene into regions at the middle of its constitutive exons (not skipped in the samples): no splice read crosses a
    /// cut, so a region is one observation window (he_bin cache, section `regions`)
    Regions {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output (.hbc)
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// an exon is skipped in a sample when this share of its reads crosses its middle
        #[arg(long = "max-share", default_value_t = 0.01)]
        max_share: f64,
        /// ... and constitutive when skipped in less than this share of the samples
        #[arg(long = "max-frac", default_value_t = 0.05)]
        max_frac: f64,
        /// ... with a median skipping share below this
        #[arg(long = "max-median", default_value_t = 0.001)]
        max_median: f64,
        /// a splice end separating two candidate cuts is one of a junction read in this share of the samples
        #[arg(long = "common-frac", default_value_t = 0.05)]
        common_frac: f64,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// any number of places (--at, --bed, --genes) in any number of .sjc files at once: per place and sample the mean depth, the fragments
    /// with a base in it and those with an intron over it; the junctions with an end in it, one column per sample; and the allele
    /// counts in it (<out>.loci.csv, .junc.csv, .alleles.csv). Each block of the files is read once and only when a place needs it,
    /// all threads share the work
    Query(crate::cmd_quant::QueryArgs),
    /// what long reads (.lsjc) say about the transcripts of genes: <out>.transcripts.csv, per transcript the reads with all its introns
    /// and both ends, those short of an end, and how far they stop short; <out>.reads.csv, every read shape with its class; <out>.pairs.csv,
    /// which two exons occur together in one read (only reads that reach past both). Spliced reads only
    #[command(name = "query-long")]
    QueryLong(crate::cmd_cells::QueryLongArgs),
    /// the input files of another program, written from .sjc files without the BAM: junction tables (tab: STAR's SJ.out.tab, junc: regtools)
    /// and the events of a splicing program with their reads in every sample (rmats, leafcutter, shiba, dexseq:
    /// its preparation step, with its default settings and no statistics; these need --jcdb)
    Export(crate::cmd_export::ExportArgs),
    /// a query in SQL on .sjc files and the annotation, answered as CSV: SELECT columns or count / sum / min / max / avg, FROM one table,
    /// WHERE conditions joined by AND, GROUP BY, ORDER BY, LIMIT; region = 'chr1:100-200' (1-based) and gene = 'Ttn' keep what
    /// overlaps. junctions and depth count unique primary fragments, as `query` does; reads gives every stored pattern at the
    /// fragment level with its marks as columns, to filter by hand. --tables prints the tables and columns
    Sql(crate::cmd_sql::SqlArgs),
    /// the same queries over HTTP, the files kept open: GET /sql?q=... or POST /sql, /tables, /samples; CSV, or format=json. Read-only,
    /// on this computer only unless --host says otherwise; there is no authentication
    Serve(crate::cmd_sql::ServeArgs),
    #[command(flatten)]
    Sam(crate::cmd_sam::SamCmd),
    #[command(flatten)]
    Align(crate::cmd_align::AlignCmd),
    /// two .sjc files of the same reads (two aligners, two versions of one) compared at their heterozygous-looking sites: the alt share
    /// of each, the alt and reference reads of A over B, sites only one of them shows; by the number of other such sites within
    /// --window (a read over several variants is the hard case) and, with --truth (the sample's genotypes, `bcftools query -f
    /// '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n'`), by what the DNA says the site is. OUT.summary.csv, OUT.sites.csv (the --sites of
    /// `dev bamcmp`). Both files need an allele table (scan with snp_fasta)
    Allelecmp {
        #[arg(long)]
        a: PathBuf,
        #[arg(long)]
        b: PathBuf,
        #[arg(long)]
        truth: Option<PathBuf>,
        /// read length: sites closer than this can sit in one read
        #[arg(long, default_value_t = 100)]
        window: u32,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },
    /// two BAM files of the same reads (two aligners, two versions of one) compared mate by mate at given positions: what A did with
    /// every mate of B that shows the base looked for (primary, NH 1, base quality >= 20): same, multi (NH > 1), other_base, clipped,
    /// gap (deletion or intron), absent. SITES: CSV with header chrom,pos,alt,class (pos 0-based, as the alleles of `sql`; class a
    /// label to tally by). OUT.summary.csv: class, status, mates; OUT.absent.csv: each absent mate with A's record of it anywhere
    /// (unmapped too, its tags ml / uT / tl), positions 1-based. The files need not be sorted or indexed
    Bamcmp {
        #[arg(long)]
        sites: PathBuf,
        #[arg(long)]
        a: PathBuf,
        #[arg(long)]
        b: PathBuf,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// two BAM files of the same reads: the primary mapped mates only one of them has. OUT.summary.csv: side (a_only / b_only),
    /// rescued (rs tag), tier (last part of the ml label), mismatches (nM), shape (indel / clip / spliced / plain), multi (NH > 1),
    /// mate_in_other (the other file maps its mate), mates; OUT.sample.csv: every 1000th such mate. Unsorted files are fine
    Matediff {
        #[arg(long)]
        a: PathBuf,
        #[arg(long)]
        b: PathBuf,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// two BAM files of the same long reads compared read by read: place, introns, and the better alignment under one scoring.
    /// OUT.summary.csv: a row per class; OUT.sample.csv: reads of the classes that differ. Unsorted files are fine
    Longcmp {
        #[arg(long)]
        a: PathBuf,
        #[arg(long)]
        b: PathBuf,
        /// annotated introns (introns.tsv of the aligner's tables: gene, chromosome, start, end), counted in both
        #[arg(long)]
        introns: Option<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// what every junction of the coding genes does to the reading frame: none, a premature stop that triggers nonsense-mediated decay
    /// (NMD), or another change. From the annotation and the genome, with the novel exons and junctions of --sjc: nmd_junctions.tsv,
    /// nmd_tx.tsv, nmd_summary.txt
    Nmd(crate::cmd_label::NmdArgs),
    /// the poison exons of an annotation (exons only NMD transcripts use) and their PSI in a junction table: poison_exons.csv and the
    /// tables of every context
    Poison(crate::cmd_label::PoisonArgs),
    /// base coverage of .sjc files: a bedGraph per sample, or the mean depth of the regions of a BED file
    Cov(crate::cmd_quant::CovArgs),
    /// gene counts of .sjc files (counts.csv)
    Count(crate::cmd_quant::CountArgs),
    /// gene counts per cell or spot of .ssjc files, as 10x matrices (.h5): each molecule (barcode, UMI and place) counts once, for the
    /// one gene it lies on
    #[command(name = "count-cells")]
    CountCells(crate::cmd_cells::CountCellsArgs),
    /// gene and transcript counts of long reads (.lsjc): each read to the transcript with its introns, partial reads shared among those
    /// they fit; per cell as 10x matrices (.h5) when the scan had barcodes
    #[command(name = "count-long")]
    CountLong(crate::cmd_cells::CountLongArgs),
    /// clusters of cells and their 2-D layouts, from count matrices or .ssjc files: normalisation, variable genes, principal components,
    /// neighbour graph, Leiden; the genes of each cluster and, with --types, its cell types. Tables, and a page to look at them (--html)
    #[command(name = "cells-cluster")]
    CellsCluster(crate::cmd_cells::ClusterArgs),
    /// the type of every cell, from marker genes (a built-in panel or your own) or a reference atlas
    #[command(name = "cells-types")]
    CellsTypes(crate::cmd_cells::TypesArgs),
    /// differential expression per cell type between groups of samples: the cells of a type summed per sample, a negative binomial test
    #[command(name = "cells-deg")]
    CellsDeg(crate::cmd_cells::CellsDegArgs),
    /// groups of cells as bulk samples: the reads of every pool of a table summed into one .sjc, for the programs that read .sjc files
    #[command(name = "cells-pool")]
    CellsPool(crate::cmd_cells::CellsPoolArgs),
    /// the built-in marker panels, or the text of one, to start your own from
    #[command(name = "cells-panel")]
    CellsPanel {
        /// a panel (default: list them)
        name: Option<String>,
    },
    /// differential expression from .sjc files: gene counts, each sample's 3' bias taken out, a negative binomial test per contrast
    Deg(crate::cmd_quant::DegArgs),
    /// cell-type composition of bulk samples (.sjc files or a count table) from a single-cell reference
    Decon(crate::cmd_quant::DeconArgs),
    /// build a single-cell reference for `decon` / `check --ref` from pseudobulk tables, or show one (--info)
    #[command(name = "decon-ref")]
    DeconRef(crate::cmd_quant::DeconRefArgs),
    /// basic quality of .sjc files (one row per sample, CSV): used / multi-mapped shares, read and fragment lengths, strand,
    /// exonic / intronic / intergenic / mitochondrial shares, annotated junctions, genes detected, TIN and 3' bias, sex from
    /// XIST / chrY genes; with allele tables the mismatch rate, heterozygous sites and the closest genotype (swaps, duplicates); flags
    Check {
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output table (CSV, one row per sample); the gene-body profiles go next to it (<stem>_genebody.csv)
        #[arg(short = 'o', long = "out", default_value = "sjc_check.csv")]
        out: PathBuf,
        /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from each file's strand counts)
        #[arg(long = "lib-type")]
        lib_type: Option<String>,
        #[arg(long)]
        threads: Option<usize>,
        #[command(flatten)]
        extra: crate::cmd_quant::CheckExtra,
    },
    /// candidate variant sites of several .sjc (with allele tables) as one TSV: chrom, pos, ref, alt, then alt/depth per sample
    /// (`*`: no allele record, depth from the read tables)
    #[command(hide = true)]
    Genotype {
        files: Vec<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long = "min-depth", default_value_t = 10)]
        min_depth: u32,
        #[arg(long = "min-share", default_value_t = 0.15)]
        min_share: f64,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// variant sites of several .sjc (with allele tables) in chosen genes / regions, placed on the annotation (gene, transcript,
    /// exon number, CDS / UTR / intron / splice site, NMD-only exon; codon change with --fasta), alt/depth per sample; with
    /// --paths the read paths through each site per sample (alt reads and reference reads per splice path, from the allele links)
    Variants {
        files: Vec<PathBuf>,
        #[arg(long)]
        jcdb: PathBuf,
        #[arg(long)]
        fasta: Option<PathBuf>,
        /// gene names or ids, comma-separated
        #[arg(long, value_delimiter = ',')]
        genes: Vec<String>,
        /// chrom:start-end (1-based, inclusive); repeat for several
        #[arg(long)]
        region: Vec<String>,
        /// bases added on both sides of a gene
        #[arg(long, default_value_t = 2000)]
        flank: i64,
        #[arg(long = "min-depth", default_value_t = 10)]
        min_depth: u32,
        #[arg(long = "min-share", default_value_t = 0.15)]
        min_share: f64,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long)]
        paths: Option<PathBuf>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the allele table of an .sjc as TSV (chrom, 1-based pos, ref, A, C, G, T); one reference or all
    #[command(hide = true)]
    Alleles {
        file: PathBuf,
        #[arg(long)]
        chrom: Option<String>,
        /// of a .ssjc: a line per cell and position, the barcode at its end
        #[arg(long = "by-cell")]
        by_cell: bool,
    },
    /// prototype: base mismatches of a coordinate-sorted BAM against the reference (sizes an allele table; writes nothing)
    #[command(hide = true)]
    SnpProbe {
        #[arg(long)]
        bam: PathBuf,
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(long = "min-q", default_value_t = 20)]
        min_q: u8,
        #[arg(long, default_value_t = 3)]
        trim: u32,
        /// reference whose sites are written to --dump-out (pos ref A C G T)
        #[arg(long = "dump-chrom")]
        dump_chrom: Option<String>,
        #[arg(long = "dump-out")]
        dump_out: Option<PathBuf>,
    },
    /// show what a .sjc, .ssjc, .lsjc or .jcdb file holds: `info FILE`; `info cells FILE`: the reads of every barcode of a .ssjc or
    /// .lsjc (CSV); `info --csv FILE...`: a CSV row per .sjc / .ssjc / .lsjc from its header and index alone, for catalogues
    /// (format version, build, records, which optional tables it has, what made it)
    Info {
        #[arg(value_name = "[cells] FILE", required = true, num_args = 1..)]
        args: Vec<PathBuf>,
        #[arg(long)]
        csv: bool,
    },
    /// candidates for exons the annotation lacks, straight from .sjc files: two splice sites, each joined to the outside by an
    /// unannotated junction, with no annotated exon there. A CSV row per candidate: the junctions, reads, samples and studies of each
    /// side, whether the coverage rises between the two sites (peak), and the genes around it
    Novel {
        /// .sjc files, or folders of them
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// annotation index (.jcdb)
        #[arg(long)]
        jcdb: PathBuf,
        /// output CSV
        #[arg(short, long, default_value = "novel.csv")]
        out: PathBuf,
        /// study of all the files (default: the folder a file lies in)
        #[arg(long)]
        study: Option<String>,
        /// a setting of the search, KEY=VALUE (repeatable; `hesjc docs params`)
        #[arg(long = "set")]
        set: Vec<String>,
        /// files held in memory at once
        #[arg(long = "at-once", default_value_t = 4)]
        at_once: usize,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the keys of the `hesjc:` section with their defaults
    Params,
    /// the manual inside this program, of the same version: without a page the list of pages, otherwise the page as Markdown
    Docs {
        /// readme, annotation, cells, decon or skill
        page: Option<String>,
    },
    /// sashimi plots, per group of samples (.sjc) or, with --cells and --types, per group of cells straight from .ssjc files: a picture
    /// of each gene of --genes (<out>.<gene>.svg), and the data as <out>.cov.csv and <out>.junc.csv (with --jcdb also <out>.tx.csv)
    Sashimi {
        /// project file (groups, the sashimi: section)
        #[arg(value_name = "CONFIG")]
        config: Option<PathBuf>,
        /// directory with <sample>.sjc
        #[arg(long)]
        sjc_dir: Option<PathBuf>,
        /// sample<TAB>group per line (instead of the groups of the project file)
        #[arg(long)]
        groups: Option<PathBuf>,
        /// [NAME=]FILE.ssjc, instead of --sjc-dir and --groups; repeat for several samples. NAME: as in the table of --types
        #[arg(long, requires = "types", conflicts_with_all = ["config", "sjc_dir", "groups"])]
        cells: Vec<String>,
        /// your groups of the cells: a table with the columns cell (BARCODE, or NAME:BARCODE) and type; that of `cells cluster` works
        #[arg(long, requires = "cells")]
        types: Option<PathBuf>,
        /// these groups of cells only, in this order (comma separated)
        #[arg(long, value_delimiter = ',', requires = "cells")]
        only: Vec<String>,
        /// CSV with region_0b, left_junctions_0b, right_junctions_0b (e.g. a novel exon table)
        #[arg(long)]
        regions: Option<PathBuf>,
        /// coverage bins per region (0: one per base; default: 160, with --genes 1000)
        #[arg(long)]
        bins: Option<usize>,
        /// output prefix: <out>.cov.csv and <out>.junc.csv
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// annotation index: also <out>.tx.csv, the annotated transcripts with an exon in each region
        #[arg(long)]
        jcdb: Option<PathBuf>,
        /// regions by gene names (comma separated) from --jcdb instead of --regions: each gene's span with --flank on both sides,
        /// the region id the gene name
        #[arg(long)]
        genes: Option<String>,
        /// bases added on both sides of each gene of --genes
        #[arg(long, default_value_t = 300)]
        flank: i64,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// read counts of junction-set events (sjc_key) in many libraries at once: per library the mean reads of each side's junctions,
    /// from stored .sjc (--sjc-dir, --groups) and / or junction tables (--junc NAME=FILE); Fisher tests of library pairs (--test A:B)
    Evcount {
        /// CSV (.gz ok) with an sjc_key column and, optionally, region (the inclusion side keeps it)
        #[arg(long)]
        events: PathBuf,
        /// directory with <sample>.sjc
        #[arg(long)]
        sjc_dir: Option<PathBuf>,
        /// sample<TAB>library per line (a library = the mean of its samples)
        #[arg(long)]
        groups: Option<PathBuf>,
        /// NAME=FILE: a junction table chrom<TAB>start<TAB>end<TAB>reads (intron [start, end), 0-based), repeatable
        #[arg(long)]
        junc: Vec<String>,
        /// A:B: two-sided Fisher exact test of libraries A and B (side reads rounded), repeatable
        #[arg(long)]
        test: Vec<String>,
        /// also each junction's reads (inc_j|lib, exc_j|lib)
        #[arg(long)]
        junctions: bool,
        #[arg(short, long)]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// 3' reach of tag data (10x 3' single cell / nucleus) of a finished single-cell run, from its stored .ssjc (never rescanned):
    /// <out>/sc_reach.yml + sc_reach.csv, sc_reach.yml copied into every celltypes/<ct>/
    Reach {
        /// project file (groups, the sc: section)
        config: PathBuf,
        /// the run folder (default: out of the project file)
        #[arg(long)]
        dir: Option<PathBuf>,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// the `hesjc:` section of a project file with every key, its default and what it does
    Template {
        /// output file; default: stdout
        #[arg(short = 'o', long = "out")]
        out: Option<PathBuf>,
        /// every key, also the fine tuning ones
        #[arg(long)]
        full: bool,
    },
}
