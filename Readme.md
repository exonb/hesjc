# hesjc

<p>
  <a href="https://www.rust-lang.org/"><img src="https://img.shields.io/badge/language-Rust-cb7352?style=flat-square&amp;logo=rust&amp;logoColor=white" alt="Language: Rust"></a>
  <a href="#quick-start"><img src="https://img.shields.io/badge/binary-hesjc-227e77?style=flat-square" alt="Binary: hesjc"></a>
  <a href="https://doi.org/10.21203/rs.3.rs-12230964/v1"><img src="https://img.shields.io/badge/preprint-Research_Square-3b6fb6?style=flat-square" alt="Preprint: Research Square"></a>
  <a href="https://exonb.com/"><img src="docs/exonb-badge.svg" alt="Project: exonb"></a>
  <a href="https://claude.ai/"><img src="https://img.shields.io/badge/built_with-Claude-D97757?style=flat-square&amp;logo=claude&amp;logoColor=white" alt="Built with Claude"></a>
</p>

**The reads of an RNA-seq sample as a small database, and the program that queries it.**

`hesjc` reads a BAM file once and writes a `.sjc` file: every distinct alignment pattern (blocks, introns, strand, flags) with
the number of reads that show it. The file is a small fraction of the BAM file and answers the questions the BAM file is
usually opened for: junctions, coverage, gene counts, quality, plots, and the input of splicing programs. The commands work on
one sample or on hundreds at once, and the BAM file can stay in the archive. With its own aligner, `hesjc align`, raw reads (FASTQ
or an SRA run) become a `.sjc` directly, without a BAM file.

## Speed and size

![Time and size of hesjc against programs that read the BAM file](docs/performance.svg)

One mouse RNA-seq sample with 87 million alignments (3.7 GB as BAM), 68 hardware threads, input in memory; blue is `hesjc`. Medians
of three runs, except samtools in f and all of h, which ran once. In b the `.sjc` sizes of the 229 samples are estimated from files
of the previous format and five converted ones. In h, *fc* counts fragments as featureCounts does (`--count simple`) and *EM* by
transcript classes, the default; the light parts are the steps before the test.

## Install

Take the package for your system from [Releases](https://github.com/exonb/hesjc/releases) and unpack it. It holds one program without
dependencies; put it in a folder of your `PATH`.

```bash
tar xzf hesjc-*-linux-x86_64.tar.gz
install hesjc-*-linux-x86_64/hesjc ~/.local/bin/
hesjc --version
```

The packages are for Linux (x86-64, glibc 2.35 or later: Ubuntu 22.04, Debian 12, RHEL 10), Windows (x86-64) and macOS (Apple silicon
and Intel in one program, macOS 13 or later). The macOS program is not tested; if macOS refuses to open it after a download with a browser, run
`xattr -d com.apple.quarantine hesjc`. On other systems, [build it](#build) from source.

## Quick start

```bash
hesjc jcdb --gtf genes.gtf.gz                     # annotation file genes.hanno (also built on first use)
hesjc scan --bam a.bam --bam b.bam -o sjc         # BAM -> sjc/a.sjc, sjc/b.sjc
hesjc align --index idx --r1 c_1.fq.gz --r2 c_2.fq.gz -o sjc/c   # or reads -> sjc/c.sjc (index: `hesjc docs align`)

hesjc check sjc/*.sjc --jcdb genes.hanno -o qc.csv               # quality, one row per sample
hesjc count sjc/*.sjc --jcdb genes.hanno -o counts               # gene counts
hesjc query sjc/*.sjc --genes Ttn --jcdb genes.hanno             # depth and junctions of a gene
hesjc sql "SELECT sample, sum(reads) FROM junctions WHERE gene = 'Ttn' GROUP BY sample" sjc/*.sjc --jcdb genes.hanno
hesjc export rmats sjc/*.sjc --jcdb genes.hanno -o rmats --b1 a --b2 b   # the input of rMATS, without the BAM files
```

`hesjc` alone lists the commands by purpose, `hesjc COMMAND --help` explains the options with examples, and `hesjc docs readme`
prints this page. Tables are CSV. BAM files need no index and no particular aligner; junction
strands of unstranded libraries come from the `XS` tag (STAR: `--outSAMstrandField intronMotif`).

## Use cases

**A collection that is asked again and again.** Scan every BAM file once, then keep the `.sjc` files at hand and the BAM files in the
archive. A new question about any gene, junction or region runs on all samples in one command, or from Python and R through the server.

```bash
hesjc query sjc/*.sjc --bed exons.bed -o exons
hesjc serve sjc/*.sjc --jcdb genes.hanno
```

**Two groups, from quality to splicing.** Quality, differential expression, the input of the splicing program you use, and plots of
the genes it finds.

```bash
hesjc check sjc/*.sjc --jcdb genes.hanno -o qc.csv
hesjc deg sjc/*.sjc --jcdb genes.hanno --group ctl=a,b,c --group ko=d,e,f --contrast ko_v_ctl -o deg
hesjc export rmats sjc/*.sjc --jcdb genes.hanno -o rmats --b1 d,e,f --b2 a,b,c      # or leafcutter, shiba, dexseq
hesjc plot sashimi --sjc-dir sjc --groups groups.tsv --genes Ttn,Ryr2 --jcdb genes.hanno -o plots
```

**Single cells, from the BAM file to splicing per cell type.** Count, cluster and name the cells, by marker genes or by a
[reference atlas](#build-a-reference-atlas), then plot the junctions of each type from the same file.

```bash
hesjc scan cells --bam x.bam -o cells --barcodes barcodes.tsv.gz
hesjc count cells cells/x.ssjc --jcdb genes.hanno -o counts
hesjc cells cluster counts/x.h5 --types human_pbmc -o out/x --html
hesjc plot sashimi --cells cells/x.ssjc --types out/x.cells.csv --genes PTPRC --jcdb genes.hanno -o plots
```

**Bulk tissue with changing cell composition.** Estimate the share of each cell type, to see whether a difference between groups may
come from the cells rather than from their regulation.

```bash
hesjc decon sjc/*.sjc --jcdb genes.hanno --ref tissue.hdref -o cells
```

**Long reads.** Count genes and transcripts, and see which exons occur together in one read.

```bash
hesjc scan long --bam ont.bam -o long
hesjc count long long/*.lsjc --jcdb genes.hanno -o counts
hesjc query long long/*.lsjc --jcdb genes.hanno --genes Pkm -o pkm
```

**A genome browser, or a program that reads only BAM or bigWig.** Write the track, or the reads of one region, when they are needed.

```bash
hesjc export bigwig sjc/*.sjc -o bw
hesjc export bam sjc/a.sjc --fasta genome.fa --region chr2:76700000-76900000 -o bam
```

## What it does

### Make files

| task | command |
|---|---|
| BAM to `.sjc`, many at once | `hesjc scan --bam a.bam --bam b.bam -o sjc` |
| raw reads (FASTQ or an SRA run) to `.sjc` with alleles, trimmed and filtered as fastp in memory | `hesjc align --index idx --r1 a_1.fq.gz --r2 a_2.fq.gz -o sjc/a` |
| ... the genome index, once | `hesjc align index`, `hesjc align motif`, `hesjc align annot` |
| long cDNA reads (FASTQ or an SRA run) to `.lsjc`, primers and tails cut | `hesjc align --long --index idx --sra x.sra -o long/x` |
| FASTQ trimmed as fastp, of FASTQ or an SRA run | `hesjc fq --sra x.sra --o1 x_1.fq.gz --o2 x_2.fq.gz` |
| ... with the mate pairs, which `export dexseq` counts | `hesjc scan --bam a.bam -o sjc --pairs` |
| ... with alleles, and the reads that carry them | `hesjc scan --bam a.bam -o sjc --set snp_fasta=genome.fa --set snp_links=true` |
| single cells and spatial spots (STARsolo, Cell Ranger, Space Ranger) | `hesjc scan cells --bam x.bam -o cells --barcodes barcodes.tsv.gz` |
| ... with the alleles of every cell, and the reads that carry them | `... --set snp_fasta=genome.fa --set snp_links=true` |
| long reads, bulk or per cell | `hesjc scan long --bam ont.bam -o long [--barcode-tag CB --umi-tag UB]` |
| recount3 samples and junction tables, without BAM files | `hesjc import recount3-split`, `hesjc import recount3`, `hesjc import` |
| BAM sorted by coordinate, with its index; a scan needs it and refuses other files | `hesjc sam sort a.bam -o a.sorted.bam` |
| BAM to `.bai`, the index of a sorted BAM file | `hesjc sam index a.bam` |
| add mate pairs to files made without them | `hesjc scan pairs --bam a.bam sjc/a.sjc` |
| bring older files to the current format | `hesjc file upgrade sjc/*.sjc` |

### Look at files

| task | command |
|---|---|
| what a file holds | `hesjc file info sjc/a.sjc`, `hesjc file meta sjc/a.sjc` |
| write a value into its metadata | `hesjc file meta sjc/a.sjc --set qc.rin=8.5` |
| library type | `hesjc file strand sjc` |

The everyday questions of samtools, under the same names:

| samtools | from the `.sjc` |
|---|---|
| `flagstat` | `hesjc sam flagstat sjc/*.sjc`: a row per sample |
| `idxstats` | `hesjc sam idxstats sjc/*.sjc`: primary and multi-mapped alignments per reference |
| `coverage` | `hesjc sam coverage sjc/*.sjc -r chr1:1-9000000`: reads, covered bases, mean depth |
| `depth` | `hesjc sam depth sjc/*.sjc -r chr1:4000000-4001000 -a`: per base, a column per sample |
| `bedcov` | `hesjc cov sjc/*.sjc --bed regions.bed -o means.csv` |
| `view` | `hesjc sam view sjc/a.sjc -r chr1:1-9000000 > a.bed`: the read patterns as BED12, for IGV |
| `view -c` | `hesjc sam view -c --unique --min-introns 1 sjc/*.sjc`: here, the unique spliced reads |
| `merge` | `hesjc sam merge lane1.sjc lane2.sjc -o sample.sjc`: lanes of one sample, without allele tables |
| `quickcheck` | `hesjc sam quickcheck sjc/*.sjc`: complete and readable? Exit code 1 if not |
| `index` | `hesjc sam index a.bam`: writes `a.bam.bai`, for programs that need it; a `.sjc` has its index inside |
| `sort` | `hesjc sam sort a.bam -o a.sorted.bam`: a BAM by coordinate, with its index; `--mem 32G` limits the memory of the whole program. A `.sjc` is always in order |

`coverage` and `depth` count unique fragments, a merged mate pair once. `--mates` counts every mate with the read filter of
samtools. Deleted bases count as covered, as in `samtools depth -J`.

### Ask

| task | command |
|---|---|
| a place in all samples: depth, reads, reads that skip it, junctions, alleles | `hesjc query sjc/*.sjc --at chr2:76700000-76710000` |
| 100,000 places in one call | `hesjc query sjc/*.sjc --bed exons.bed -o out` |
| anything else, in SQL | `hesjc sql "SELECT * FROM junctions WHERE region = 'chr1:1-9000000' AND reads >= 5" sjc/*.sjc` |
| the tables and columns | `hesjc sql --tables` |
| SQL over HTTP, with the files kept open | `hesjc serve sjc/*.sjc --jcdb genes.hanno` |

```python
import pandas as pd, urllib.parse as u
q = "SELECT sample, chrom, start, end, reads FROM junctions WHERE gene = 'Ttn' ORDER BY reads DESC LIMIT 20"
pd.read_csv("http://127.0.0.1:8650/sql?q=" + u.quote(q))
```

The tables are `samples`, `junctions`, `reads`, `depth` and `alleles` of the read files, and `genes`, `transcripts` and `exons`
of the annotation. The language is one table with conditions, groups, order and limit, without joins. The server only reads. It
listens on the local machine unless told otherwise and has no authentication.

### Count and compare

| task | command |
|---|---|
| gene counts: by transcript classes (EM), or simple as featureCounts | `hesjc count sjc/*.sjc --jcdb genes.hanno -o counts [--count simple]` |
| differential expression, with the 3' bias of each sample taken out | `hesjc deg sjc/*.sjc --jcdb genes.hanno --group ctl=a,b,c --group ko=d,e,f --contrast ko_v_ctl -o deg [--count simple]` |
| coverage as bedGraph, or the mean of BED intervals | `hesjc cov sjc/*.sjc -o cov [--bed regions.bed]` |
| coverage as bigWig | `hesjc export bigwig sjc/*.sjc -o bw` |
| reads and depth of every annotated intron | `hesjc count introns sjc/*.sjc --jcdb genes.hanno -o introns` |
| reads of given splicing events in other libraries | `hesjc count events --events events.csv --sjc-dir sjc --groups groups.tsv -o events` |
| junction reads and exon depth per gene and sample | `hesjc count depth sjc/*.sjc --jcdb genes.hanno --genes Ttn -o depth.csv` |
| transcripts from the junction chains, as GTF | `hesjc anno assemble sjc/*.sjc --jcdb genes.hanno -o new.gtf` |

### Single cells and long reads

| task | command |
|---|---|
| gene counts per cell or spot, as a 10x matrix (`.h5`) that scanpy and Seurat read | `hesjc count cells cells/x.ssjc --jcdb genes.hanno -o counts [--exons-only] [--raw]` |
| clusters, layouts (UMAP, t-SNE, ...), cell types and an interactive page | `hesjc cells cluster counts/x.h5 -o out/x --types human_pbmc --html` |
| the same from your own `.h5`, `.h5ad`, matrix folder or `.ssjc`, several samples at once | `hesjc cells cluster ctl=a.h5 ko=b.h5ad --group ctl=control --group ko=knockout -o out/both --html` |
| cell types only | `hesjc cells types counts/x.h5 --types SOURCE -o out/x` |
| differential expression per cell type | `hesjc cells deg c1=c1.h5 ... --types out/all.cells.csv --design samples.csv --ctrl control -o deg` |
| genes and transcripts of long reads, bulk or per cell | `hesjc count long long/*.lsjc --jcdb genes.hanno -o counts [--gtf novel.gtf]` |
| long reads against the transcripts of a gene, and which exons occur together in one read | `hesjc query long long/*.lsjc --jcdb genes.hanno --genes Pkm -o pkm` |

Cell types come from one of three sources, all given to `--types`: a built-in marker panel (`hesjc cells panel` lists them), a marker
file of your own (`hesjc cells panel human_pbmc > my_markers.yml` to start from one), or a reference atlas (`.hdref`,
[how to build one](#build-a-reference-atlas)). A table `cell,type` works too. The steps, options and files are
described in [Single cells and long reads](docs/cells.md).

#### Build a reference atlas

An atlas holds the mean expression of every cell type of a tissue. It is built once from data whose cells already have types, for example
a published `.h5ad`, and serves both single cells (`hesjc cells`) and bulk samples (`hesjc decon`).

```bash
# 1. raw counts summed per cell type and donor; the options name the columns of the .h5ad
python tools/pseudobulk.py heart.h5ad --type cell_type --donor donor_id --cond condition -o pseudobulk

# 2. the atlas: one --cond NAME=FOLDER per condition, the folder with one subfolder per cell type
hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf --species human --source "title, accession" -o heart.hdref
hesjc decon ref --info -o heart.hdref                                 # its conditions, types, donors and cells

# 3. use it
hesjc cells types counts/x.h5 --types heart.hdref -o out/x            # the type of every cell
hesjc cells cluster counts/x.h5 --types heart.hdref -o out/x --html   # with clusters and the page
hesjc decon sjc/*.sjc --jcdb genes.hanno --ref heart.hdref -o cells    # the composition of bulk samples
```

`tools/pseudobulk.py` is in this repository and needs Python with `anndata`, `scipy` and `pandas`. The counts must be raw, the
species and the kind of gene names those of your data, and the atlas should have every major type of the tissue. Without a condition column,
leave out `--cond` in step 1 and give `--cond normal=pseudobulk` in step 2. The tables, for other sources than an `.h5ad`, and advice on a
good reference are in [Reference atlas and cell composition](docs/decon.md).

### Quality

| task | command |
|---|---|
| read classes, exonic / intronic share, TIN, 3' bias, sex, contamination, closest genotype (sample swaps) | `hesjc check sjc/*.sjc --jcdb genes.hanno -o qc.csv` |
| slope of the coverage along transcripts | `hesjc check sjc/*.sjc --jcdb genes.hanno --position` |
| cell composition of bulk samples | `hesjc decon sjc/*.sjc --jcdb genes.hanno --ref tissue.hdref -o cells` |
| a single-cell reference for it ([how to build one](#build-a-reference-atlas)) | `hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf -o tissue.hdref` |

### Alleles

For files scanned with `snp_fasta`:

| task | command |
|---|---|
| variants in genes, placed on transcripts and codons | `hesjc variants sjc/*.sjc --jcdb genes.hanno --fasta genome.fa --genes LMNA,TTN -o variants.tsv` |
| allele-specific splicing: the splice paths of the reads with and without the variant | `... --paths paths.tsv` |

### Plots

`hesjc plot sashimi` draws genes (`.svg`: coverage and junctions per group, annotated transcripts) and writes the data as CSV files,
per group of samples or, straight from a `.ssjc`, per group of cells that you name in a table (`cell,type`); `hesjc plot long` does so for long reads and adds the most frequent read chains. Any plotting program can draw the CSV
files too.

```bash
hesjc plot sashimi --sjc-dir sjc --groups groups.tsv --genes Ttn,Ryr2 --jcdb genes.hanno -o plots
hesjc plot sashimi --cells cells/x.ssjc --types my_cells.csv --genes PTPRC,CD44 --jcdb genes.hanno -o plots
```

### Input for other programs

Splicing programs start by reading the BAM files, defining events and counting them. `hesjc export` writes that result from the
stored files; the program continues with its own statistics.

| `hesjc export ...` | writes | read by |
|---|---|---|
| `tab` | `SJ.out.tab` | programs that read STAR's junctions |
| `junc` | regtools BED12 | LeafCutter, Shiba |
| `rmats` | `fromGTF.*.txt`, `JC` / `JCEC.raw.input.*.txt` | rMATS `--task stat` |
| `leafcutter` | `leafcutter_perind_numers.counts.gz` | LeafCutter `leafcutter_ds.R` |
| `shiba` | `events/EVENT_*.txt`, `junctions/junctions.bed` | Shiba |
| `dexseq` | `flattened.gff`, `counts/*.txt` (needs the mate pairs) | DEXSeq |
| `bam` | a sorted BAM file and its `.bai`, whole or with `--region` | genome browsers, and programs that read nothing but BAM |
| `bigwig` | `<sample>.bw`: base coverage of unique fragments | genome browsers, deepTools, megadepth |

`SJ.out.tab` has every junction of the reads, without the filters STAR puts on unannotated ones. Its multi-mapped column counts
alignments, not reads, and is higher than STAR's.

```bash
hesjc export bam sjc/a.sjc --fasta genome.fa -o bam                                  # the whole sample
hesjc export bam sjc/a.sjc --fasta genome.fa --region chr2:76700000-76900000 -o bam  # a gene, for a genome browser
hesjc export bam sjc/a.sjc --fasta genome.fa -o - | featureCounts -p --countReadPairs -a genes.gtf -o counts.txt  # no BAM on disk
```

`-o -` writes the BAM of one sample to the standard output, for programs that read a stream (`samtools`, `featureCounts`,
`htseq-count`, `bedtools`, `stringtie`). A stream has no index: programs that need one, or a file name, take the exported file.

In the exported BAM every stored alignment is there with its place, junctions, strand and flags. Names are numbers, every quality is
30, and the bases are those of the genome. With `--set snp_links=true` in the scan the reads also carry their alleles, in the right
number and on the right splice pattern; which alleles of two sites were on one read is not known. Mates that do not overlap find each
other only in files scanned with `--pairs`. Do not call variants from such a file.

### Annotation

A `.jcdb` is a GTF file as an index: genes, transcripts, exons, coding ranges, junctions and splice sites.

| task | command |
|---|---|
| index a GTF | `hesjc jcdb --gtf genes.gtf -o genes.jcdb` |
| **experimental:** merge a second annotation into it, such as RefSeq into Ensembl | `hesjc jcdb --gtf ensembl.gtf --add-gtf refseq.gtf.gz -o merged.jcdb` |
| genes, transcripts and exons by a query, 0.05 s for a gene ([columns and examples](docs/annotation.md)) | `hesjc sql "SELECT * FROM exons WHERE gene = 'Ttn'" --jcdb genes.hanno` |
| where the transcripts of each gene start and end | `hesjc anno loci --jcdb genes.hanno -o loci.csv` |
| the whole annotation as two tables | `hesjc anno tables genes.jcdb -o genes` |
| what each junction does to the reading frame, and whether it triggers NMD | `hesjc anno nmd --gtf genes.gtf --fasta genome.fa -o nmd [--sjc sjc/]` |
| poison exons and their PSI in a junction table | `hesjc anno poison --gtf genes.gtf --junctions junctions.csv.gz -o poison` |
| exons the annotation lacks, from the samples | `hesjc novel sjc/*.sjc --jcdb genes.hanno -o novel.csv` |

The merge works on coordinates. A RefSeq transcript with the intron chain of an Ensembl one only marks it; the others, predicted
models included, join the gene they share most splice sites with, or form a new gene. No Ensembl gene is changed. The result
has more transcripts than either source, and its rules may still change.

### Project files

`hesjc project.yml` scans every sample of a YAML file and keeps the scans that are still valid. `hesjc docs template` prints a
commented `hesjc:` section and `hesjc docs params` its defaults.

### With an AI assistant

[skills/hesjc/SKILL.md](skills/hesjc/SKILL.md) teaches an assistant when to use `hesjc`, which command answers which question and what is
easy to get wrong. It takes the details from the manual inside the program. For Claude Code:

```bash
mkdir -p ~/.claude/skills/hesjc
hesjc docs skill > ~/.claude/skills/hesjc/SKILL.md
```

## What a file does not hold

Read names, base sequences and base qualities are not stored; bases other than the reference are, when the scan is given a
genome. Unspliced secondary alignments are counted and dropped. The BAM file of the aligner cannot be made again from a `.sjc`, so
keep the FASTQ or the CRAM.

What `hesjc export bam` writes is a working copy of the stored patterns ([above](#input-for-other-programs)), not that file.

## Files

| file | holds |
|---|---|
| `.sjc` | bulk short reads: mates, fragments, mate pairs, optional alleles, metadata, quality values |
| `.ssjc` | the same with a cell or spot barcode, the optional alleles counted per cell, UMI duplicates counted once; the molecules, each the union of its reads |
| `.lsjc` | the same for long reads, per library or per cell: every read with all its introns and both ends |
| `.jcdb` | an annotation |

Each file states the build that wrote it. New versions read or upgrade the files of earlier ones. How the format works and why:
[DESIGN.md](DESIGN.md).

## Build

With a current stable [Rust](https://rustup.rs) and the base libraries [hetools](https://github.com/exonb/hetools) in the folder
next to this one, both at the same version:

```bash
git clone https://github.com/exonb/hetools
git clone https://github.com/exonb/hesjc
cd hesjc
cargo build --release -p hesjc_cli          # target/release/hesjc
```

For work on the code, `--profile quick` compiles faster, `cargo test --profile quick --workspace` runs the tests, and
`bash tools/build.sh release` makes the packages for Windows and Linux.

| crate | what |
|---|---|
| `hesjc_bam` | BAM reading: BGZF inflated in parallel, records without copies |
| `hesjc_sjc` | the format: pattern tables, column codec, read policies, sweeps |
| `hesjc_scan` | BAM to `.sjc`, `.ssjc` and `.lsjc`: patterns, mate merging, pairs, molecules, alleles |
| `hesjc_lr` | splicing of long reads on `.lsjc` files: junction noise, reads to genes and transcripts, per cell too; two groups compared (library only) |
| `hesjc_cells` | count matrices of single cells, and nothing else: clusters, layouts, cell types, differential expression, the page |
| `hesjc_ref` | the annotation: gene models of a he_ref `.hanno` with lookup tables, the FASTA reader |
| `hesjc_upgrade`, `hesjc_r3` | older files; recount3 |
| `hesjc_core` | the crates above in one place, with junction matrices, SQL, quality and the search for novel exons |
| `hesjc_algo` | the events of `hesjc export`: definitions and counts, no statistics |
| `hesjc_anno` | labels of the annotation: reading frame and NMD of every junction, poison exons |
| `hesjc_util`, `hesjc_cli` | shared helpers; the command |

Rust programs can read the files through `hesjc_core`.

## Citation

If you use `hesjc`, please cite the article and give the version you used (`hesjc --version`):

> Guo W. hesjc: compact storage and rapid splicing and expression analysis of bulk, single-cell and long-read RNA-seq
> alignments. *Research Square* (preprint), 2026. https://doi.org/10.21203/rs.3.rs-12230964/v1

```bibtex
@article{guo2026hesjc,
  title   = {hesjc: compact storage and rapid splicing and expression analysis of bulk, single-cell and long-read RNA-seq alignments},
  author  = {Guo, Weiheng},
  journal = {Research Square},
  note    = {Preprint},
  year    = {2026},
  doi     = {10.21203/rs.3.rs-12230964/v1},
  url     = {https://doi.org/10.21203/rs.3.rs-12230964/v1}
}
```

## License

Copyright (C) 2026 exonb project. [AGPL-3.0-or-later](LICENSE). Contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

Developed in collaboration with [Claude](https://claude.ai/).
