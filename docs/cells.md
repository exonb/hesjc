# Single cells and long reads

From a BAM file with cell barcodes to counts, clusters, cell types and differential expression, and from long reads to transcripts.

```
BAM ──> x.ssjc ──> x.h5 ──> clusters, layouts, cell types, page ──> expression per cell type
     scan cells   count cells          cells cluster                      cells deg
```

Each step reads ordinary files, so you can enter anywhere: `hesjc cells` takes the matrices of Cell Ranger and other programs as well.

## In four commands

```sh
hesjc scan cells --bam x.bam -o cells
hesjc jcdb --gtf genes.gtf -o genes.jcdb
hesjc count cells cells/x.ssjc --jcdb genes.jcdb -o counts
hesjc cells cluster counts/x.h5 --types human_pbmc --html -o out/x
```

`out/x.html` is one page with the layouts, genes, cell types and tables; it needs no server and no network.

## Counts: `hesjc count cells`

The BAM file must have the barcodes and UMIs in its tags (by default `CB` and `UB`, as Cell Ranger writes them). Reads with the same
barcode, UMI and strand that lie close together become one molecule in the scan, and each molecule counts once, for one gene.

| option | meaning |
|---|---|
| `--exons-only` | leave out molecules that lie in introns only. Without it they count for the gene, as in Cell Ranger 7 and later |
| `--raw` | keep every barcode. Without it only the barcodes that look like cells are kept |
| `--lib-type` | the strand of the library, if the one found is wrong |

The result is `<sample>.h5` in the layout of `filtered_feature_bc_matrix.h5`. In Python, `scanpy.read_10x_h5("counts/x.h5")` reads it.

**Exons only or not?** For whole cells the two are similar. Nuclei hold mostly unspliced RNA: keep the introns.

## Clusters: `hesjc cells cluster`

Input, one path per sample, as `PATH` or `NAME=PATH`:

- a 10x `.h5`;
- an `.h5ad` with raw counts;
- a folder with `matrix.mtx`, `features.tsv` and `barcodes.tsv` (or `.gz`);
- a `.ssjc`, with `--jcdb`.

Several samples are analysed together. `--group NAME=GROUP` names the group of a sample, to colour and compare by.
`--center-samples` centres every gene within each sample first, which takes out differences between samples, wanted ones included.

| option | default | meaning |
|---|---|---|
| `--resolution` | 0.6 | larger: more, smaller clusters |
| `--min-genes` | 200 | cells with fewer genes are left out |
| `--hvg`, `--pcs`, `--neighbors` | 3000, 30, 14 | variable genes, principal components, neighbours of a cell |
| `--layouts` | all | `umap`, `umap-compact`, `tsne`, `fa2`, `pca`; the first is shown first |
| `--html` | | the page |
| `--view` | | viewer files with every gene, for large data sets |
| `--reuse FILE` | | take clusters and layouts from an earlier `.cells.csv`, for example to try other cell types |

| file | content |
|---|---|
| `<out>.cells.csv` | a row per cell: cluster, genes, UMI, mitochondrial share, layouts, and its type with `--types` |
| `<out>.clusters.csv` | cells per sample, leading genes and types of every cluster |
| `<out>.markers.csv` | the genes of every cluster |

Cells are named `SAMPLE:BARCODE` in all files.

## Cell types: `--types`

`hesjc cells cluster --types` adds the types to the clustering; `hesjc cells types` does this step alone. There are three sources.

**A built-in marker panel.** No reference data are needed. `hesjc cells panel` lists the panels:

| species | tissues |
|---|---|
| human | brain, heart, kidney, liver, lung, blood (`human_pbmc`) |
| mouse | adipose, brain, heart, immune, intestine, kidney, liver, lung, skeletal muscle |

**Your own markers.** A YAML file with the genes of each type. Start from a panel: `hesjc cells panel human_pbmc > my_markers.yml`.

```yaml
types:
  T cell: [CD3D, CD3E, IL7R]
  B cell: [MS4A1, CD79A, CD19]
subtypes:            # optional: a second level within a type
  T cell:
    CD4: [CD4, CCR7]
    CD8: [CD8A, CD8B]
```

**A reference atlas.** An `.hdref` file with the mean expression of the types of the tissue, built once from data whose cells
already have types; the same file serves `hesjc decon`.

```sh
python tools/pseudobulk.py heart.h5ad --type cell_type --donor donor_id --cond condition -o pseudobulk
hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf --species human --source "title, accession" -o heart.hdref
hesjc cells types counts/x.h5 --types heart.hdref -o out/x
```

The first command sums the raw counts of an `.h5ad` per cell type and donor, the second makes the atlas of them. With several
conditions in the atlas, `--ref-cond` chooses one. The tables, the options and what makes a good atlas:
[Reference atlas and cell composition](decon.md).

A table `cell,type` (`.csv`) works for `cells cluster` too, for types you already have.

| | markers | atlas |
|---|---|---|
| needs | a few genes per type | annotated cells of the same tissue |
| a type it does not know | is called `Other` | goes to the most similar type: look at `fit` |
| table of `cells types` | `<out>.posterior.csv`: the probability of every type | `<out>.atlas.csv`: type, probability, second type, share of ambient RNA, `fit` |

A cell whose best type has a probability below `--min-prob` (0.5) is `unassigned`. `fit`, from 0 to 1, says how alike the cell and
the type are; it depends on the depth, so compare it between the types of one data set. Dividing cells are low in it, as atlases seldom
have them as a type.

## Expression per cell type: `hesjc cells deg`

```sh
hesjc cells deg c1=c1.h5 c2=c2.h5 k1=k1.h5 k2=k2.h5 --types out/all.cells.csv --design samples.csv --ctrl control -o deg
```

`samples.csv` describes the samples. The names must be those given before `=`, and those in the cell names of the `--types` table:

```
sample,dataset,group,stratum
c1,study1,control,all
c2,study1,control,all
k1,study1,knockout,all
k2,study1,knockout,all
```

The cells of a type are summed per sample, so that a sample, not a cell, is the unit of the test. Each group needs two samples or
more; with one, the table has fold changes but no p-values. `--model` fits one model over several datasets.

The output has a folder per type: `ds_<dataset>.csv` (fold change, p-value, share of cells with the gene), `pseudobulk.csv` (the
counts) and `samples.csv` (cells and UMI per sample).

## Splicing of your groups: `hesjc plot sashimi --cells`

A matrix holds one number per gene; the `.ssjc` still has the reads. Group the cells wherever you like, name the groups in a table, and
look at a gene in each of them:

```sh
hesjc plot sashimi --cells cells/x.ssjc --types my_cells.csv --genes PTPRC,CD44 --jcdb genes.jcdb -o plots/x
```

`my_cells.csv` has the columns `cell` (the barcode, or `NAME:BARCODE` with several samples) and `type`; `x.cells.csv` of `cells cluster`
works as it is. Nothing is split or exported first. `--only A,B` picks groups and their order.

The result is `plots/x.PTPRC.svg`, a track per group with the sum of its cells. Every track has its own scale, introns are drawn shorter than they are, and the numbers are reads,
not molecules. In 3' libraries most reads lie at the end of the transcripts, so junctions far from it have few or none.

## Long reads: `hesjc count long`

```sh
hesjc scan long --bam ont.bam -o long
hesjc count long long/*.lsjc --jcdb genes.jcdb -o counts
```

Reads with the introns of an annotated transcript count for it, and partial reads are shared among the transcripts they fit. An intron
chain that the annotation lacks is reported as a new transcript from `--min-novel` (3) reads on. Junctions a few bases beside an
annotated one are moved onto it, and reads that the aligner put on the wrong strand are moved to the other.

| file | content |
|---|---|
| `genes.csv` | reads per gene and sample, spliced and unspliced |
| `transcripts.csv` | reads per transcript, annotated and new, with its introns |

If the scan had cell barcodes (`--barcode-tag`, `--umi-tag`), the result is `<sample>.genes.h5` and `<sample>.transcripts.h5`, one
column per cell. Counts per cell of long reads are new and have not been compared with another program yet.

`--gtf novel.gtf` writes the new transcripts as annotation, with the names they have in `transcripts.csv`. The names come from the
introns, so the same transcript has the same name in every run.

A `.lsjc` has the tables of a `.sjc`, so `hesjc query`, `hesjc file info` and the other commands on read files take it too.

## Does a read cover the transcript: `hesjc query long`

```sh
hesjc query long long/*.lsjc --jcdb genes.jcdb --genes Pkm,Tpm1 -o out/x
hesjc query long long/*.lsjc --jcdb genes.jcdb --tx ENSMUST00000113685 -o out/x
hesjc query long long/*.lsjc --jcdb genes.jcdb --exons chr9:59582311-59582478,chr9:59582850-59583017 -o out/x
```

| file | content |
|---|---|
| `x.transcripts.csv` | per transcript and sample the reads of each class, those that fit no other transcript (`only_this`), how far the reads stop short of the annotated ends, and the ends the reads show |
| `x.reads.csv` | every read shape: introns, start, end, number, class, and the transcripts it fits |
| `x.pairs.csv` | for two exons the reads with both, the first only, the second only and neither, with Fisher's test |

| class | the read has |
|---|---|
| `full_length` | all introns, and reaches both ends within `--end-tol` (50) bases |
| `all_introns` | all introns, but stops short of an end |
| `short_5`, `short_3` | the introns up to the 3' (5') end only; the part towards the 5' (3') end is missing |
| `internal` | introns from the middle |
| `novel_chain` | introns that no annotated transcript has in this order |

An end is reached at the annotated position, or where at least 40% of the reads with all introns of the transcript start or stop: the
annotated ends are often not those used in a tissue. cDNA reads often break off before the 5' end. A `short_5` read is therefore no
evidence of a short transcript; if one with exactly its introns is annotated, the read counts for that one as well.

Only reads that reach past both exons count in `x.pairs.csv`. With `--genes` or `--tx` every two exons that vary in the gene are tested.
Only spliced reads are used, after the same filter as in `count long`.

## Messages

| message | cause |
|---|---|
| `no cells: does the list name them NAME:BARCODE?` | the sample names differ from those in the `--types` or `--cells` table |
| `only N genes of the matrix are in the atlas` | another species, or other gene names |
| `effect sizes only (a group has one sample)` | `cells deg` without replicates |
