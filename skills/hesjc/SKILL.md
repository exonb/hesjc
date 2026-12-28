---
name: hesjc
description: Answer questions about aligned RNA-seq data with the hesjc program instead of reading BAM or GTF files again. Use it for junction reads, coverage or depth at genes and regions, exon skipping, gene counts, differential expression with adjusted P values, sample quality, library strandedness, cell composition, single-cell counts, clusters and cell types, long-read transcripts, variants and allele-specific splicing, sashimi plots, bigWig tracks, input files for rMATS / LeafCutter / Shiba / DEXSeq, and lookups of genes, transcripts and exons in an annotation. Also when .sjc, .ssjc, .lsjc or .jcdb files are present.
---

# hesjc

A BAM file is read once and stored as a small `.sjc` file; a GTF becomes a `.jcdb` index. Every question after that is a command on
these files and takes seconds, for one sample or hundreds.

## Learn the details from the program

This page only says how to work. The commands and options are in the manual, which is built into the program and matches its version:

```bash
hesjc docs readme          # every task with its command: read this first
hesjc docs annotation      # columns and examples for genes, transcripts, exons
hesjc docs cells           # single cells and long reads
hesjc docs decon           # reference atlas and cell composition
hesjc sql --tables         # tables and columns of the SQL
hesjc COMMAND --help       # options and examples of one command
```

Do not guess an option or a column name; look it up there. In a checkout of the repository the manual is `Readme.md`.

## Work in this order

1. **Look for stored files.** If `.sjc` and `.jcdb` files exist, use them. `hesjc file info FILE` shows what one holds.
2. **Build what is missing, once.** Keep the files next to the project, not in a temporary folder.

   ```bash
   hesjc jcdb --gtf genes.gtf -o genes.jcdb
   hesjc scan --bam a.bam --bam b.bam -o sjc
   hesjc scan cells --bam x.bam -o cells --barcodes barcodes.tsv.gz     # single cells, spots: .ssjc
   hesjc scan long --bam ont.bam -o long                                # long reads: .lsjc
   ```

   Give all BAM files in one call: the program shares threads and memory among them. Decide first whether alleles are needed
   (`--set snp_fasta=genome.fa --set snp_links=true`), because adding them later means scanning again.
3. **Check the samples** before any comparison: `hesjc check sjc/*.sjc --jcdb genes.jcdb -o qc.csv`, and read the flags.
4. **Ask.** Pass all samples and all places in one call. Do not loop over genes or samples.

## Which command

| question | command |
|---|---|
| raw reads (FASTQ, an SRA run) to `.sjc`, no BAM; trimmed FASTQ | `align` (`hesjc docs align`); `fq` |
| a gene or region: depth, reads, junctions, reads that skip it | `query` |
| a filter, a sum, a ranking, a table to continue with | `sql` |
| many questions in a row, or from Python or R | `serve`, then `GET /sql?q=...` |
| where a gene, transcript or exon lies | `sql` on `genes`, `transcripts`, `exons`, with `--jcdb` alone |
| gene counts; genes that change between groups | `count`; `deg` |
| what samtools would be asked | `sam flagstat`, `sam depth`, `sam view` ... |
| input for a splicing program | `export rmats`, `leafcutter`, `shiba`, `dexseq`, `junc`, `tab` |
| a track for a genome browser; reads for a program that needs BAM | `export bigwig`; `export bam`, with `--region` for a place |
| a picture of the splicing of a gene | `plot sashimi`; `plot long` |
| cell composition of bulk samples | `decon`, with a reference atlas |
| single cells: counts; clusters and types; types only; expression per type | `count cells`; `cells cluster`; `cells types`; `cells deg` |
| long reads: genes and transcripts; exons that occur together | `count long`; `query long` |
| exons the annotation lacks | `novel` |
| variants and the splicing of each allele | `variants` |

```bash
hesjc query sjc/*.sjc --genes Ttn,Ryr2 --jcdb genes.jcdb -o out
hesjc sql "SELECT sample, start, end, reads FROM junctions WHERE gene = 'Ttn' ORDER BY reads DESC LIMIT 20" sjc/*.sjc --jcdb genes.jcdb
hesjc sql "SELECT exon_id, start, end FROM exons WHERE gene = 'Ttn' AND internal = 1" --jcdb genes.jcdb
hesjc deg sjc/*.sjc --jcdb genes.jcdb --group ctl=a,b,c --group ko=d,e,f --contrast ko_v_ctl -o deg
```

`deg` counts the genes itself; no count table is needed. `--count simple` counts as featureCounts does (the default resolves
fragments by transcript classes). In `deg/ko_v_ctl.csv`, `log2FoldChange` is the first group over the
second, `padj` is the adjusted P value, `lfdr` the false discovery rate from permuted labels.

## Single cells and the reference atlas

```bash
hesjc count cells cells/x.ssjc --jcdb genes.jcdb -o counts
hesjc cells cluster counts/x.h5 --types human_pbmc -o out/x --html      # x.cells.csv has a row per cell
hesjc plot sashimi --cells cells/x.ssjc --types out/x.cells.csv --genes PTPRC --jcdb genes.jcdb -o plots
```

`--types` takes a built-in panel (`hesjc cells panel` lists them), a marker file, or an atlas (`.hdref`). Use an atlas when annotated
cells of the same tissue and species exist. It is built once, from raw counts, and also serves `hesjc decon`:

```bash
python tools/pseudobulk.py heart.h5ad --type cell_type --donor donor_id --cond condition -o pseudobulk   # script of the repository
hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf --species human --source "title, accession" -o heart.hdref
hesjc cells types counts/x.h5 --types heart.hdref -o out/x
```

Look at the columns of the `.h5ad` first; do not guess which one holds the types or the donors. With an atlas, a cell of a type it lacks goes to
the most similar one: read `fit`. With markers it is called `Other`.

## Easy to get wrong

- **Coordinates.** Columns of the output are 0-based with the end excluded. Regions you type (`--at`, `region = 'chr1:100-200'`) are
  1-based with both ends included. BED input is 0-based. `plot long --region` is 0-based.
- **A sample's name** is the file name without its extension. Groups and contrasts use these names.
- **What is counted.** `query`, `junctions` and `depth` count unique primary fragments, a merged mate pair once. The `sam` commands
  have `--mates` to count as samtools does. `reads` in SQL filters nothing.
- **Strand** of an unstranded library comes from the `XS` tag. Without it junction strands are unknown: say so, do not guess.
- **SQL** reads one table: no joins, no subqueries. Get two tables and join them in your own code.
- **Large output.** `depth` and `reads` can have millions of rows. Give a gene or region, a `LIMIT`, or `-o FILE`, and read a part.
- **Not in the file:** read names, sequences, base qualities. For those go back to the BAM file, and never delete it or the FASTQ
  because a `.sjc` exists.
- **`serve`** has no authentication. Keep it on the local machine, and stop it when done.

## Report

Name the command, the samples and the filter behind a number. An empty result means no such reads or a wrong name: check the gene
name with `SELECT gene FROM genes WHERE gene LIKE 'Tt%'` before saying that something is not expressed.
