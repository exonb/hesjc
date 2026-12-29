//! What a person reads first: the commands by purpose with one line each, examples, and the documents inside the program.
//! The doc comment of a command (args.rs) is its long description, shown by `hesjc COMMAND --help`; `-h` shows the line given here.
use clap::Command;
use std::ffi::OsString;

pub(crate) struct Entry {
    name: &'static str,
    flat: &'static str,
    line: &'static str,
    /// one per line
    examples: &'static str,
}

const fn e(name: &'static str, flat: &'static str, line: &'static str, examples: &'static str) -> Entry {
    Entry { name, flat, line, examples }
}

/// Families without a command of their own: `hesjc sam` lists its members
const FAMILIES: &[(&str, &str)] = &[
    ("plot", "sashimi plots, of samples or of groups of cells; the data of long-read plots"),
    ("sam", "flagstat, idxstats, coverage, depth, view, merge, quickcheck, sort, index"),
    ("anno", "tables, loci, reading frame and NMD, poison exons, new transcripts"),
    ("cells", "clusters, cell types, pages and differential expression of single cells"),
    ("file", "what a file holds, its metadata, library type, upgrade"),
    ("dev", "steps of other programs"),
];

fn entries() -> impl Iterator<Item = &'static Entry> {
    GROUPS.iter().flat_map(|g| g.1)
}

/// `count` -> its other forms, `sam` -> its members
fn members(word: &str) -> impl Iterator<Item = &'static Entry> + '_ {
    entries().filter(move |x| x.name.split_once(' ').is_some_and(|n| n.0 == word))
}

fn list(v: impl Iterator<Item = &'static Entry>) -> String {
    v.map(|x| format!("  {:<22} {}\n", x.name, x.line)).collect()
}

/// The arguments with a two-word command as its flat name; the text to print instead for a family without a member's name
pub(crate) fn resolve(mut v: Vec<OsString>) -> Result<Vec<OsString>, String> {
    let word = |i: usize| v.get(i).and_then(|x| x.to_str()).unwrap_or("");
    let two = format!("{} {}", word(1), word(2));
    if let Some(x) = entries().find(|x| x.name == two) {
        v.splice(1..3, [OsString::from(x.flat)]);
    } else if let Some((f, line)) = FAMILIES.iter().find(|f| f.0 == word(1)) {
        return Err(format!("hesjc {f}: {line}\n\n{}\n`hesjc {f} NAME --help`: options and examples.\n", list(members(f))));
    }
    Ok(v)
}

/// The commands people see. One with two words (`scan cells`) is another form of its first word or a member of a family; the
/// parser knows it by its flat name, which works too. The last group, without a title, is not listed.
#[rustfmt::skip]
pub(crate) const GROUPS: &[(&str, &[Entry])] = &[
    ("Build, once", &[
        e("align", "align", "reads (FASTQ or SRA, raw: trimmed in memory) aligned straight to .sjc", "hesjc align --index mm39 --r1 a_1.fq.gz --r2 a_2.fq.gz -o sjc/a\nhesjc align --index mm39 --sra SRR30424934.sra -o sjc/SRR30424934\nhesjc align --index mm39 --sra x.sra -o sjc/x --bam coord\nhesjc align --index mm39 --sra a_lane1.sra --sra a_lane2.sra -o sjc/a"),
        e("align index", "align-index", "the genome index of align", "hesjc align index --fasta mm39.fa -o mm39\nhesjc align motif --index mm39\nhesjc align annot --gtf mm39.gtf -o mm39"),
        e("align motif", "align-motif", "the splice-motif tables of an index", "hesjc align motif --index mm39"),
        e("align annot", "align-annot", "the annotation tables of an index", "hesjc align annot --gtf mm39.gtf -o mm39"),
        e("align merge", "align-merge", "microexon tables of many runs as one", "hesjc align merge -o me.tsv sjc/*.me.tsv"),
        e("fq", "fq", "FASTQ trimmed and filtered as fastp, of FASTQ or an SRA run", "hesjc fq --r1 a_1.fq.gz --r2 a_2.fq.gz --o1 t_1.fq.gz --o2 t_2.fq.gz\nhesjc fq --sra x.sra --o1 x_1.fq.gz --o2 x_2.fq.gz --no-trim --no-filter"),
        e("scan", "scan", "BAM files to .sjc, many at once", "hesjc scan --bam a.bam --bam b.bam -o sjc\nhesjc scan --bam a.bam -o sjc --pairs\nhesjc scan --bam a.bam -o sjc --set snp_fasta=genome.fa --set snp_links=true\nhesjc scan project.yml"),
        e("scan cells", "ssjc", "single cells and spatial spots, to .ssjc", "hesjc scan cells --bam x.bam -o cells --barcodes barcodes.tsv.gz"),
        e("scan long", "lscan", "long reads, bulk or per cell, to .lsjc", "hesjc scan long --bam ont.bam -o long\nhesjc scan long --bam ont.bam -o long --barcode-tag CB --umi-tag UB"),
        e("scan pairs", "pairs", "add mate pairs to files made without them", "hesjc scan pairs --bam a.bam sjc/a.sjc"),
        e("jcdb", "jcdb", "index an annotation: GTF to .jcdb", "hesjc jcdb --gtf genes.gtf.gz -o genes.jcdb"),
        e("import", "import", "junction and read-start tables to .sjc, without a BAM", "hesjc import a.txt.gz b.txt.gz -o sjc"),
        e("import recount3-split", "r3-split", "first cut a recount3 project's junctions into samples", "hesjc import recount3-split --mm x.MM.gz --rr x.RR.gz --id x.ID.gz -o jx"),
        e("import recount3", "r3-sjc", "a recount3 sample from its coverage and junctions", "hesjc import recount3 --name s1 --bw s1.bw --jx jx/s1.jx.gz --read-len 100 --paired -o sjc/s1.sjc"),
    ]),
    ("Ask", &[
        e("query", "query", "depth, reads, junctions and alleles at any places in all samples", "hesjc query sjc/*.sjc --genes Ttn --jcdb genes.jcdb\nhesjc query sjc/*.sjc --at chr2:76700000-76710000\nhesjc query sjc/*.sjc --bed exons.bed -o out"),
        e("query long", "query-long", "long reads against transcripts: whole, short of an end, or novel; exons together in one read", "hesjc query long long/*.lsjc --jcdb genes.jcdb --genes Tpm1 -o tpm1\nhesjc query long long/*.lsjc --jcdb genes.jcdb --exons chr9:66941000-66941076,chr9:66951000-66951079 -o pair"),
        e("sql", "sql", "a question in SQL on the reads or the annotation, answered as CSV", "hesjc sql --tables\nhesjc sql \"SELECT * FROM junctions WHERE region = 'chr1:1-9000000' AND reads >= 5\" sjc/*.sjc\nhesjc sql \"SELECT sample, sum(reads) FROM junctions WHERE gene = 'Ttn' GROUP BY sample\" sjc/*.sjc --jcdb genes.jcdb\nhesjc sql \"SELECT * FROM exons WHERE gene = 'Ttn'\" --jcdb genes.jcdb"),
        e("serve", "serve", "the same SQL over HTTP, the files kept open", "hesjc serve sjc/*.sjc --jcdb genes.jcdb"),
    ]),
    ("Measure", &[
        e("count", "count", "gene counts", "hesjc count sjc/*.sjc --jcdb genes.jcdb -o counts\nhesjc count sjc/*.sjc --jcdb genes.jcdb -o counts --count simple"),
        e("count cells", "count-cells", "gene counts per cell or spot, as a 10x matrix (.h5)", "hesjc count cells cells/x.ssjc --jcdb genes.jcdb -o counts\nhesjc count cells cells/x.ssjc --jcdb genes.jcdb -o counts --raw"),
        e("count long", "count-long", "genes and transcripts of long reads, bulk or per cell", "hesjc count long long/*.lsjc --jcdb genes.jcdb -o counts\nhesjc count long long/*.lsjc --jcdb genes.jcdb -o counts --gtf novel.gtf"),
        e("count introns", "introns", "reads and depth of every annotated intron", "hesjc count introns sjc/*.sjc --jcdb genes.jcdb -o introns"),
        e("count events", "evcount", "reads of given splicing events in other libraries", "hesjc count events --events events.csv --sjc-dir sjc --groups groups.tsv -o events"),
        e("count depth", "jdepth", "junction reads and exon depth per gene and sample", "hesjc count depth sjc/*.sjc --jcdb genes.jcdb --genes Ttn,Ryr2 -o jdepth.csv"),
        e("cov", "cov", "coverage as bedGraph, or the mean of BED regions", "hesjc cov sjc/*.sjc -o cov\nhesjc cov sjc/*.sjc --bed regions.bed -o cov"),
        e("deg", "deg", "differential expression with adjusted P values", "hesjc deg sjc/*.sjc --jcdb genes.jcdb --group ctl=a,b,c --group ko=d,e,f --contrast ko_v_ctl -o deg\nhesjc deg sjc/*.sjc --jcdb genes.jcdb --group ctl=a,b,c --group ko=d,e,f --contrast ko_v_ctl -o deg --count simple"),
        e("check", "check", "quality of the samples, a row each", "hesjc check sjc/*.sjc --jcdb genes.jcdb -o qc.csv\nhesjc check sjc/*.sjc --jcdb genes.jcdb --position -o qc.csv"),
        e("decon", "decon", "cell composition of bulk samples", "hesjc decon sjc/*.sjc --jcdb genes.jcdb --ref tissue.hdref -o cells"),
        e("decon ref", "decon-ref", "build the single-cell reference of decon", "hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf -o tissue.hdref\nhesjc decon ref -o tissue.hdref --info"),
        e("variants", "variants", "variants in genes, and allele-specific splicing", "hesjc variants sjc/*.sjc --jcdb genes.jcdb --fasta genome.fa --genes LMNA,TTN -o variants.tsv --paths paths.tsv"),
        e("novel", "novel", "exons the annotation lacks, from the samples", "hesjc novel sjc/*.sjc --jcdb genes.jcdb -o novel.csv"),
    ]),
    ("Single cells", &[
        e("cells cluster", "cells-cluster", "clusters, layouts and an interactive page", "hesjc cells cluster counts/x.h5 -o out/x --types human_pbmc --html\nhesjc cells cluster ctl=a.h5 ko=b.h5ad -o out/both --types my_markers.yml --group ctl=control --group ko=knockout --html\nhesjc cells cluster cells/x.ssjc --jcdb genes.jcdb -o out/x --types atlas.hdref"),
        e("cells types", "cells-types", "the type of every cell, from marker genes or an atlas", "hesjc cells types counts/x.h5 --types human_pbmc -o out/x\nhesjc cells types counts/x.h5 --types atlas.hdref -o out/x"),
        e("cells deg", "cells-deg", "differential expression per cell type", "hesjc cells deg c1=c1.h5 c2=c2.h5 k1=k1.h5 k2=k2.h5 --types out/all.cells.csv --design samples.csv --ctrl control -o deg"),
        e("cells pool", "cells-pool", "groups of cells as bulk .sjc samples", "hesjc cells pool cells/a.ssjc cells/b.ssjc --pools pools.csv -o pooled"),
        e("cells panel","cells-panel", "the built-in marker panels", "hesjc cells panel\nhesjc cells panel human_pbmc > my_markers.yml"),
    ]),
    ("Hand over", &[
        e("export", "export", "the input files of rMATS, LeafCutter, Shiba, DEXSeq and others; BAM and bigWig files", "hesjc export tab sjc/*.sjc -o tab\nhesjc export rmats sjc/*.sjc --jcdb genes.jcdb -o rmats --b1 a --b2 b\nhesjc export leafcutter sjc/*.sjc --jcdb genes.jcdb -o leafcutter\nhesjc export bam sjc/a.sjc --fasta genome.fa --region chr2:76700000-76900000 -o bam\nhesjc export bam sjc/a.sjc --fasta genome.fa -o - | samtools view -c -\nhesjc export bigwig sjc/*.sjc -o bw"),
        e("plot sashimi", "sashimi", "sashimi plots, of samples or of groups of cells", "hesjc plot sashimi --sjc-dir sjc --groups groups.tsv --genes Ttn,Ryr2 --jcdb genes.jcdb -o plots\nhesjc plot sashimi --cells cells/x.ssjc --types my_cells.csv --genes PTPRC,CD44 --jcdb genes.jcdb -o plots"),
        e("plot long", "lregion", "the data of long-read plots", "hesjc plot long --lsjc heart=long/ont.lsjc --region chr2:76700000-76710000 -o plot"),
    ]),
    ("As samtools", &[
        e("sam flagstat", "flagstat", "alignments by flag, a row per sample", "hesjc sam flagstat sjc/*.sjc"),
        e("sam idxstats", "idxstats", "alignments per reference", "hesjc sam idxstats sjc/*.sjc"),
        e("sam coverage", "coverage", "reads, covered bases and mean depth of references or regions", "hesjc sam coverage sjc/*.sjc -r chr1:1-9000000"),
        e("sam depth", "depth", "depth at every base, a column per sample", "hesjc sam depth sjc/*.sjc -r chr1:4000000-4001000 -a"),
        e("sam view", "view", "the read patterns as BED12, or their number (-c)", "hesjc sam view sjc/a.sjc -r chr1:1-9000000\nhesjc sam view -c --unique --min-introns 1 sjc/*.sjc"),
        e("sam merge", "merge", "the lanes of one sample as one file", "hesjc sam merge lane1.sjc lane2.sjc -o sample.sjc"),
        e("sam sort", "sort", "a BAM file sorted by coordinate, with its index", "hesjc sam sort a.bam -o a.sorted.bam\nhesjc sam sort a.bam -o a.sorted.bam --mem 32G --tmp scratch"),
        e("sam index", "index", "the index (.bai) of BAM files", "hesjc sam index a.bam b.bam"),
        e("sam quickcheck", "quickcheck", "are the files complete and readable", "hesjc sam quickcheck sjc/*.sjc"),
    ]),
    ("Annotation", &[
        e("anno tables", "annot", "the whole annotation as two tables", "hesjc anno tables genes.jcdb -o genes"),
        e("anno loci", "loci", "where the transcripts of each gene start and end", "hesjc anno loci --jcdb genes.jcdb -o loci.csv"),
        e("anno nmd", "nmd", "what each junction does to the reading frame", "hesjc anno nmd --gtf genes.gtf --fasta genome.fa -o nmd"),
        e("anno poison", "poison", "poison exons and their inclusion", "hesjc anno poison --gtf genes.gtf --junctions junctions.csv.gz -o poison"),
        e("anno assemble", "assemble-gtf", "new transcripts from the junction chains, as GTF", "hesjc anno assemble sjc/*.sjc --jcdb genes.jcdb -o new.gtf"),
    ]),
    ("Files", &[
        e("file info", "info", "what a file holds; --csv: a row per file from its header (catalogues)", "hesjc file info sjc/a.sjc\nhesjc file info cells cells/x.ssjc\nhesjc file info --csv sjc/*.sjc"),
        e("file meta", "meta", "the metadata of a file; --set writes a value", "hesjc file meta sjc/a.sjc\nhesjc file meta sjc/a.sjc --set qc.rin=8.5"),
        e("file strand", "strand", "library type of the samples", "hesjc file strand sjc"),
        e("file upgrade", "upgrade", "older .sjc files to the current format", "hesjc file upgrade sjc/*.sjc"),
    ]),
    ("Manual", &[
        e("docs", "docs", "the manual inside this program", "hesjc docs\nhesjc docs annotation\nhesjc docs skill"),
        e("docs params", "params", "the settings with their defaults", "hesjc docs params"),
        e("docs template", "template", "a commented settings section for a project file", "hesjc docs template --full -o hesjc.yml"),
    ]),
    ("", &[
        e("junc", "junc", "regtools junction files, as `export junc`, with regtools' limits as options", "hesjc junc sjc/*.sjc -o junc"),
        e("align query", "align-query", "the genome matches of every 32-mer of a sequence", "hesjc align query --index mm39 --seq ACGT..."),
        e("dev allelecmp", "allelecmp", "two .sjc files of the same reads compared at heterozygous sites: reference bias, lost alt reads", "hesjc dev allelecmp --a new.sjc --b star.sjc --window 75 --truth genotypes.tsv -o cmp"),
        e("dev bamcmp", "bamcmp", "two BAM files of the same reads compared mate by mate at positions", "hesjc dev bamcmp --sites sites.csv --a new.bam --b star.bam -o cmp"),
        e("dev matediff", "matediff", "two BAM files of the same reads: the mapped mates only one of them has, by class", "hesjc dev matediff --a new.bam --b star.bam -o diff"),
        e("dev longcmp", "longcmp", "two BAM files of the same long reads compared read by read: place, introns, the better alignment", "hesjc dev longcmp --a new.bam --b minimap2.bam --introns idx/introns.tsv -o cmp"),
        e("dev gridcheck", "gridcheck", "do splice reads cross the exon boundaries of the annotation", "hesjc dev gridcheck sjc/*.sjc --jcdb genes.jcdb -o check"),
        e("dev gridfill", "gridfill", "cut points the annotation lacks", "hesjc dev gridfill sjc/*.sjc --jcdb genes.jcdb --fasta genome.fa -o fill"),
        e("dev regions", "regions", "genes cut at their constitutive exons", "hesjc dev regions sjc/*.sjc --jcdb genes.jcdb -o regions.hbc"),
        e("dev jprior", "jprior", "the natural spread of junction use in healthy samples", "hesjc dev jprior --list samples.tsv --jcdb genes.jcdb -o prior.hbc"),
        e("dev reach", "reach", "3' reach of tag data in a finished single-cell run", "hesjc dev reach project.yml"),
    ]),
];

/// what an argument without its own text means: command (`*`: any), argument, text
#[rustfmt::skip]
const ARGS: &[(&str, &str, &str)] = &[
    ("*", "threads", "threads (default: all)"),
    ("*", "bams", "BAM file; repeat for several"),
    ("*", "files", ".sjc files"),
    ("*", "jcdb", "annotation index (.jcdb, from `hesjc jcdb`)"),
    ("*", "gtf", "annotation (GTF, plain or .gz)"),
    ("*", "min_depth", "least reads at a site in a sample"),
    ("*", "min_share", "least share of the other base in a sample"),
    ("*", "no_mate_merge", "keep overlapping mates apart instead of merging them to one fragment"),
    ("scan", "out", "output folder: one <BAM name>.sjc each"),
    ("cells-cluster", "seed", "seed of the random numbers; the same seed gives the same result"),
    ("ssjc", "out", "output folder: one <BAM name>.ssjc each"),
    ("ssjc", "barcode_tag", "BAM tag with the barcode"),
    ("ssjc", "no_umi_dedup", "count every read, not every UMI"),
    ("lscan", "out", "output folder: one <BAM name>.lsjc each"),
    ("lregion", "lsjc", "NAME=FILE.lsjc; repeat for several"),
    ("lregion", "out", "output prefix"),
    ("query-long", "files", ".lsjc files (`hesjc scan long`)"),
    ("query-long", "out", "output prefix"),
    ("annot", "out", "output prefix"),
    ("jcdb", "out", "output file (.jcdb)"),
    ("jcdb", "only_chrom", "index this chromosome only"),
    ("meta", "file", "a .sjc file"),
    ("meta", "set", "SECTION.KEY=VALUE, written to the file; repeat for several"),
    ("r3-split", "mm", "the project's junction counts (.MM.gz)"),
    ("r3-split", "rr", "the project's junctions (.RR.gz)"),
    ("r3-split", "id", "the project's sample ids (.ID.gz)"),
    ("r3-sjc", "read_len", "read length"),
    ("r3-sjc", "paired", "the library is paired-end"),
    ("strand", "paths", ".sjc files, or folders of them"),
    ("merge", "out", "output file (.sjc)"),
    ("decon", "out", "output folder"),
    ("decon-ref", "info", "show the reference given by -o instead of building one"),
    ("decon-ref", "species", "species written into the reference"),
    ("export", "b2", "rmats: the samples of the second group, `,` separated"),
    ("nmd", "fasta", "genome (with .fai)"),
    ("info", "args", "a .sjc, .ssjc, .lsjc or .jcdb file; with `cells` before it the reads of every barcode; with --csv any number of .sjc / .ssjc / .lsjc"),
    ("info", "csv", "file,version,build,records,paired,snp,links,pairs,multi,aligner per file, from its header and index alone (no table read); version 0: not a complete file"),
    ("variants", "fasta", "genome (with .fai): adds the codon change"),
    ("variants", "out", "output table (TSV)"),
    ("variants", "paths", "also the splice paths of the reads with and without each variant (TSV)"),
    ("evcount", "out", "output table"),
];

const START: &str = "  hesjc jcdb --gtf genes.gtf -o genes.jcdb             once per annotation
  hesjc scan --bam a.bam --bam b.bam -o sjc            once per sample; everything below reads only sjc/
  hesjc check sjc/*.sjc --jcdb genes.jcdb -o qc.csv
  hesjc query sjc/*.sjc --genes Ttn --jcdb genes.jcdb";

fn overview() -> String {
    let mut s = format!("hesjc {}\nThe reads of an RNA-seq sample as a small database, and the program that queries it.\n\nUsage: hesjc COMMAND [OPTIONS]\n\nStart here:\n{START}\n", crate::VERSION);
    for (title, v) in GROUPS.iter().filter(|g| !g.0.is_empty()) {
        s += &format!("\n{title}:\n");
        let mut last = "";
        for x in *v {
            let word = x.name.split(' ').next().unwrap_or("");
            if word == last {
                continue;
            }
            last = word;
            match FAMILIES.iter().find(|f| f.0 == word) {
                Some(f) => s += &format!("  {:<10} {}\n", f.0, f.1),
                None => {
                    let more: Vec<&str> = members(word).filter_map(|m| m.name.split_once(' ')).map(|m| m.1).collect();
                    s += &format!("  {word:<10} {}{}\n", x.line, if more.is_empty() { String::new() } else { format!("; also: {}", more.join(", ")) });
                }
            }
        }
    }
    s + "\n`hesjc COMMAND --help`: options and examples. `hesjc docs readme`: the manual.\n"
}

/// The command line with its help
pub(crate) fn dress(mut c: Command) -> Command {
    for x in entries() {
        c = c.mut_subcommand(x.flat, |s| {
            let long = s.get_long_about().or(s.get_about()).cloned().unwrap_or_default();
            let mut after = format!("Examples:\n{}", x.examples.lines().map(|l| format!("  {l}\n")).collect::<String>());
            if members(x.name).next().is_some() {
                after += &format!("\nOther forms:\n{}", list(members(x.name)));
            }
            let s = s.about(x.line).long_about(long).after_help(after.trim_end().to_string());
            let s = s.mut_args(|a| match ARGS.iter().filter(|t| t.1 == a.get_id().as_str() && (t.0 == x.flat || t.0 == "*")).max_by_key(|t| t.0 == x.flat) {
                Some(t) if a.get_help().is_none() => a.help(t.2),
                _ => a,
            });
            let usage = s.clone().bin_name(format!("hesjc {}", x.name)).render_usage().to_string();
            s.override_usage(usage.trim_start_matches("Usage:").trim().to_string())
        });
    }
    c.bin_name("hesjc").override_help(overview())
}

/// name, title, text
pub(crate) const DOCS: &[(&str, &str, &str)] = &[
    ("readme", "what it does, every task with its command, limits", include_str!("../../../Readme.md")),
    ("align", "reads (FASTQ, SRA) aligned straight to .sjc; trimmed FASTQ", include_str!("../../../docs/align.md")),
    ("annotation", "tables and queries of an annotation index", include_str!("../../../docs/annotation.md")),
    ("decon", "cell composition, and how to build a reference", include_str!("../../../docs/decon.md")),
    ("cells", "single cells and long reads: counts, clusters, cell types", include_str!("../../../docs/cells.md")),
    ("skill", "instructions for an AI assistant that uses hesjc (SKILL.md)", include_str!("../../../skills/hesjc/SKILL.md")),
];

pub(crate) fn docs_cmd(name: Option<&str>) -> anyhow::Result<()> {
    use std::io::Write;
    let text = match name {
        None => DOCS.iter().map(|d| format!("hesjc docs {:<11} {}\n", d.0, d.1)).collect(),
        Some(n) => DOCS.iter().find(|d| d.0 == n).map(|d| d.2.replace("\r\n", "\n")).ok_or_else(|| anyhow::anyhow!("docs: no page {n} (there are: {})", DOCS.iter().map(|d| d.0).collect::<Vec<_>>().join(", ")))?,
    };
    match std::io::stdout().write_all(text.as_bytes()) {
        Err(e) if e.kind() != std::io::ErrorKind::BrokenPipe => Err(e.into()),
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    /// The commands are built in one frame, which without optimization is about as large as the stack of a test
    fn roomy(f: fn()) {
        std::thread::Builder::new().stack_size(16 << 20).spawn(f).unwrap().join().unwrap();
    }

    fn cmd() -> Command {
        dress(crate::args::Cli::command())
    }

    /// The words of a shell line: quotes kept together, a comment and what follows a redirection or a pipe left out
    fn words(line: &str) -> Vec<String> {
        let (mut v, mut w, mut quote) = (Vec::new(), String::new(), None);
        for ch in line.chars() {
            match (quote, ch) {
                (Some(q), _) if ch == q => quote = None,
                (None, '"' | '\'') => quote = Some(ch),
                (None, '#' | '>' | '|') => break,
                (None, ' ') => v.extend((!w.is_empty()).then(|| std::mem::take(&mut w))),
                _ => w.push(ch),
            }
        }
        v.extend((!w.is_empty()).then_some(w));
        v
    }

    #[test]
    fn every_command_and_option_is_explained() {
        roomy(explained);
    }

    #[test]
    fn examples_are_valid_commands() {
        roomy(examples);
    }

    fn explained() {
        let listed: Vec<&str> = entries().map(|x| x.flat).collect();
        let mut bad = Vec::new();
        for s in cmd().get_subcommands().filter(|s| !s.is_hide_set() && s.get_name() != "help") {
            if !listed.contains(&s.get_name()) {
                bad.push(format!("{}: in no group", s.get_name()));
            }
            bad.extend(s.get_arguments().filter(|a| a.get_help().is_none() && !a.is_hide_set()).map(|a| format!("{}: {} has no text", s.get_name(), a.get_id())));
        }
        assert!(bad.is_empty(), "{}", bad.join("\n"));
    }

    fn examples() {
        let help = entries().flat_map(|x| x.examples.lines()).chain(START.lines().map(|l| l.split("   ").next().unwrap_or(l).trim_start()).filter(|l| !l.is_empty()));
        let fenced = DOCS.iter().flat_map(|d| d.2.split("```").skip(1).step_by(2)).flat_map(|b| b.lines());
        let mut bad = Vec::new();
        for l in help.chain(fenced).map(str::trim).filter(|l| l.starts_with("hesjc ") && !l.contains("COMMAND") && !l.ends_with('\\')) {
            let e = match resolve(words(l).into_iter().map(OsString::from).collect()) {
                Ok(v) => cmd().try_get_matches_from(v).err().filter(|e| e.use_stderr()).map(|e| e.to_string()),
                Err(family) => Some(family),
            };
            bad.extend(e.map(|e| format!("{l}\n  {}", e.lines().next().unwrap_or(""))));
        }
        assert!(bad.is_empty(), "{}", bad.join("\n"));
    }
}
