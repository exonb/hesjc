# hesjc align

Reads to `.sjc` without a BAM file. `hesjc align` aligns paired (or single-end) RNA-seq reads to a genome with annotated genes and
scans its alignments into a `.sjc` as they leave the sort, in the same process. The `.sjc` is the one a scan of the
coordinate-sorted BAM of those alignments would give, table for table. The reads can be raw: poly(G) tails and adapters are cut in
memory and the pairs fastp would drop are dropped, as fastp's defaults. An SRA run (`.sra`) is read directly, without the
NCBI tools.

The aligner explains every read by the annotated loci (exons, introns) and the genome, and finds microexons inside introns. Its
design is in `docs/align-design.md` of the source.

## Index, once per genome and annotation

```bash
hesjc align index --fasta genome.fa -o idx       # 2-bit genome and the minimizer of every 32-mer (mouse: 2.9 GB, 1.5 min, 8 GB to build)
hesjc align motif --index idx                    # splice-motif tables
hesjc align annot --gtf genes.gtf -o idx         # genes.tsv, introns.tsv, transcripts.tsv
```

The contig names of the FASTA and the GTF must agree. A new GTF needs only `align annot` again; `--annot DIR` takes the tables from
another folder.

## Align

```bash
hesjc align --index idx --r1 a_1.fq.gz --r2 a_2.fq.gz -o sjc/a           # sjc/a.sjc, sjc/a.ReadsPerGene.out.tab, ...
hesjc align --index idx --sra SRR30424934.sra -o sjc/SRR30424934           # an SRA run: pairs or single reads by its layout
hesjc align --index idx --r1 a_1.fq.gz --r2 a_2.fq.gz -o sjc/a --no-snp       # no allele table
hesjc align --index idx --r1 a_1.fq.gz --r2 a_2.fq.gz -o out/a --bam coord          # also a BAM
```

The sample is the file name of the prefix. The `.sjc` counts the alleles against the genome of the index, with the patterns that
carry them (as `scan --set snp_fasta=genome.fa --set snp_links=true`; `--no-snp` leaves them out). Other options of the `.sjc` are
those of `scan`: `--pairs` keeps the mate pairs that do not overlap, `--set multi=true` the places of every multi-mapped read (the
gene counts then split them over their own places; a file about a third larger), `--set key=value` any scan setting
(`hesjc docs params`). `--no-sjc` writes none; then `--bam` must say which BAM to write.

| option | |
|---|---|
| `--bam none\|coord\|unsorted` | no BAM (default), a coordinate-sorted one, or one in read order |
| `--sort-mem GiB` | memory for sorting before sorted runs go to disk (4; 1 with `--low-mem`) |
| `--no-trim` | reads are mapped as they are |
| `--no-filter` | pairs fastp would drop are mapped too (default: dropped, a mate with > 40 % of bases below Q15, > 5 N or < 15 bases) |
| `--no-snp` | no allele table in the `.sjc` |
| `--unpaired` | keep mates without a proper partner as single alignments (default: such pairs are unmapped, as STAR) |
| `--max-multi N` | pairs aligned to more loci are unmapped (10) |
| `--no-tol`, `--no-indel`, `--no-loose` | exact matches only; no indels in the tolerant tier; none of the last tiers (loose, far, wide) |
| `--var FILE` | known variants accepted as matches |
| `--low-mem` | motif tables inside genes only, result memo 2 GiB, sort 1 GiB: same output, slower |
| `--mmap` | runs at the same time share one copy of the index |
| `--cache FILE` | results of distinct sequences shared by runs |
| `--max-pairs N` | the first N pairs only |

Memory: the index (3 GB), the motif tables (8.5 GB), the memo of results and the sort, which grow with the depth.

## Outputs (`-o PREFIX`)

| file | |
|---|---|
| `PREFIX.sjc` | the read tables; its fingerprint is that of the reads, index, annotation and options |
| `PREFIX.ReadsPerGene.out.tab` | gene counts in STAR's format (unstranded, read 1 sense, read 1 antisense) |
| `PREFIX.me.tsv` | microexons inside introns, by evidence |
| `PREFIX.summary.tsv` | totals, classes, time per stage, the self-check |
| `PREFIX.trim.csv`, `PREFIX.insert.csv` | what trimming cut and why, the pairs the filter dropped, the learnt adapters; fragment lengths from mate overlap |
| `PREFIX.bam` | with `--bam`: STAR-compatible tags and the aligner's own |

Every alignment is checked base by base against the genome; `check_violations` in the summary must be 0, else the run fails.
`hesjc align merge -o me.tsv sjc/*.me.tsv` makes one microexon table of many runs.

## Trimmed FASTQ for other programs

```bash
hesjc fq --r1 a_1.fq.gz --r2 a_2.fq.gz --o1 t_1.fq.gz --o2 t_2.fq.gz          # trimmed and filtered as fastp's defaults
hesjc fq --sra SRR30424934.sra --o1 t_1.fq.gz --o2 t_2.fq.gz                  # the same from an SRA run
hesjc fq --sra SRR30424934.sra --o1 r_1.fq.gz --o2 r_2.fq.gz --no-trim --no-filter   # as fasterq-dump --split-files
```

Trimming and filtering are the code `align` runs: pairs with a mate of more than 40 % of bases below Q15, more than 5 N, or shorter
than 15 are dropped. Read names keep their first word.

## Long reads

```bash
hesjc align --long --index idx --sra run.sra -o long/a                # long/a.lsjc, a.summary.csv, a.trim.csv
hesjc align --long --index idx --r1 a.fq.gz -o long/a --bam coord     # also the BAM
hesjc align --long --index idx --samples study.csv -o long            # the samples of a study: long/NAME.lsjc ...
hesjc fq --long --sra run.sra --o1 a.fq.gz                            # the inserts only, for other aligners
```

For Nanopore cDNA-PCR reads. The kit's two primers are searched in the whole read, with errors: what lies outside them (adapter, barcode) and
the poly(A) tail are cut, a read of two molecules is split, and the read is turned into the transcript's sense. The orientation is kept in the
tag `or` (`+` sequenced in sense, `-` turned, `?` not known); `hesjc fq --long` writes it in the header as `or:A:+`, which `minimap2 -y` keeps.
Reads without primers stay whole. No read is dropped for its quality; inserts below 50 bases are.

The `.lsjc` is that of `hesjc scan long` on the BAM. `PREFIX.summary.csv` has the mapped share, the errors by kind, and the share of
annotated introns by orientation: the two orientations should agree.

Two passes: the first finds the introns, those that several reads bear out are then known, and the reads near them are aligned again.
The input is read twice, so it has to be a file. A read that fits a gene and its processed (intronless) copy equally well is the gene's. A read
with several places as good is kept, with `NH` above 1 and MAPQ 0 (`multi` in the `.lsjc`); most such reads are short pieces, so the summary
also has the share of unique reads among inserts of 200 bases on. `PREFIX.length.csv` has inserts, mapped, unique and spliced ones by length: samples with
many short pieces have less depth than their number of reads says.

Samples to be compared belong in one run (`--samples`, a CSV with the columns `sample,input`, several files of a sample joined by `;`). A weak
splice site beside a strong one counts as an error of the strong one below 5 % of its reads; judged sample by sample it could be kept
in one and not in another, which reads as a difference in splicing. In one run the reads of all samples decide, once. Annotated introns, and new
pairings of annotated sites of a gene, are never given to a stronger neighbour.

Do not give such reads to `minimap2 -uf` as they come: half of them are antisense, and their junctions are then lost.

## SRA runs

Runs are read with the decoder of hetools (`he_sra`): the archive with its bases, qualities and spot layout.
Aligned runs (cSRA, from a submitted BAM) keep a read as its differences to reference sequences; those that are not in the `.sra` are
files named by accession (`NC_000067.6`) that must lie beside it, where `prefetch` puts them. SRA Lite (no qualities) is refused
with a message; take the FASTQ of those.
A run can be fetched from NCBI's open bucket, `https://sra-pub-run-odp.s3.amazonaws.com/sra/RUN/RUN`.
