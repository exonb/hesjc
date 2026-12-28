# Reference atlas and cell composition

`hesjc decon` estimates how much of the RNA of a bulk sample comes from each cell type. It needs a **reference**: the expression of
every cell type of the tissue, taken from annotated single-cell or single-nucleus data. The reference is built once and stored as one
`.hdref` file; every later run only reads that file. The same file names the types of single cells:
`hesjc cells types counts/x.h5 --types heart.hdref -o out/x` ([Single cells and long reads](cells.md)).

```
annotated cells ──> pseudobulk tables ──> tissue.hdref ──> hesjc decon
   (.h5ad)          (pseudobulk.py)     (hesjc decon ref)
```

`hesjc` does not annotate cells. The data must already have a cell type for every cell, and should name the donor (the animal, the
patient) of every cell.

## In three commands

```sh
# 1. raw counts summed per cell type and donor
python tools/pseudobulk.py heart.h5ad --type cell_type --donor donor_id --cond condition -o pseudobulk

# 2. the reference
hesjc decon ref --cond normal=pseudobulk/normal --gtf genes.gtf --species mouse \
    --source "title, accession, license" -o heart.hdref

# 3. the composition of bulk samples
hesjc decon sjc/*.sjc --jcdb genes.jcdb --ref heart.hdref -o cells
```

`hesjc decon ref --info -o heart.hdref` shows what a reference holds: conditions, cell types, donors, cells and UMI per cell.

## Step 1: the pseudobulk tables

One folder per cell type, named after it, with two CSV files:

```
pseudobulk/normal/
  Cardiomyocyte/pseudobulk.csv
  Cardiomyocyte/samples.csv
  Fibroblast/pseudobulk.csv
  ...
```

`pseudobulk.csv`: the raw counts of all cells of this type, summed per donor. One row per gene, one column per donor.

```
gene_id,gene_symbol,mouse1,mouse2,mouse3
ENSMUSG00000051951,Xkr4,3,0,5
```

`samples.csv`: how many cells and counts are behind each column.

```
sample,cells,umi
mouse1,3289,28811540
```

- **Raw counts**, not normalised or log values. The script stops when it finds fractions.
- **Every type lists the same genes.** The genes of the first folder decide; a gene that only another folder has is ignored.
- `gene_id` is matched with the bulk annotation without its version, then by a unique `gene_symbol`. Ensembl ids are the safest.
- `samples.csv` may be missing. The shares of the RNA stay the same, but the shares of the *cells* cannot be given.
- Folders named `unassigned` or `Other` are skipped.

`tools/pseudobulk.py` writes these files from an `.h5ad` (it needs `anndata`, `scipy`, `pandas`). `--layer` names the raw counts when
they are in a layer, `--symbol` the column of the gene symbols, and `--min-cells` (10) leaves out donors with too few cells of a type.
Any other program can write the same two files.

## Step 2: `hesjc decon ref`

| option | meaning |
|---|---|
| `--cond NAME=DIR` | a condition and its folder of cell types; repeat it for several (`--cond normal=... --cond infarct=...`) |
| `--gtf FILE` | stores the intron length of every gene. **Give it for single-nucleus data** (below) |
| `--min-cpm X` | keeps the genes with at least this mean CPM in some type (default: every gene with counts) |
| `--species`, `--source` | free text kept in the file: write down where the data come from |
| `-o FILE.hdref` | the reference; with `--info`, the one to show |

Per condition, type and gene the file stores the mean over the donors in counts per million and the standard deviation between them.

**Why the GTF matters.** Nuclei contain unspliced RNA, so single-nucleus counts are too high for genes with long introns, and bulk
mRNA counts are not. With the intron lengths in the reference, `hesjc decon` fits this difference and removes it. Without them it
says `intron-length bias: not corrected` in `log.txt`.

## What makes a good reference

- **All major cell types of the tissue.** RNA of a missing type is given to the most similar ones.
- **No nearly identical types.** Merge subtypes that share most of their expression; their shares cannot be told apart.
- **Three or more donors.** With one donor the variation between donors is unknown, and `--method music` has no weights from it.
- **Healthy tissue under the name `normal`**, used unless `--ref-cond` names another condition. Use one condition for all samples
  of a comparison, or the reference itself makes a difference between the groups.

## Step 3: `hesjc decon`

| option | meaning |
|---|---|
| `--ref FILE` | an `.hdref`; also a folder of cell types as in step 1, or one table with a column per type |
| `--ref-cond NAME` | the condition to use |
| `--types A,B` | only these cell types |
| `--method` | `prism` (default), `music` or `nnls` |
| `--counts FILE` | a table of gene counts instead of `.sjc` files |
| `--expr` | `prism`: also the counts each type contributes to every gene (`expr/<type>.csv`) |
| `--state-fold X` | `prism`: leaves out the genes the fit misses by more than 2^X (default 3) in some sample; 0 keeps every gene |

It writes:

| file | content |
|---|---|
| `fractions.csv` | a row per sample: the share of every type, then `scale`, `r`, `resid`, `unexplained` |
| `fractions_rna.csv`, `fractions_cells.csv` | shares of the RNA and of the cells, when the reference knows its cells |
| `unstable_genes.csv` | `prism`: the state genes left out, with their worst miss (log2) |
| `log.txt` | genes matched and dropped, donors per type, the corrections; and which kind of share `fractions.csv` has |

**RNA is not cells.** A large cell has more RNA, so cardiomyocytes have a larger share of the RNA than of the cells. `prism` and `nnls`
estimate RNA, `music` cells.

**States the reference does not hold.** A gene that changes its level inside cells (a fetal program, a metabolic switch, a tumour)
is still given to some type of the reference, and moves that type's share. `prism` therefore drops every gene the fitted mixture
misses by more than 2^`--state-fold` in some sample (with at least 20 reads), the same genes for every sample, and fits again
until no gene is left out. The types share the RNA the reference explains; `unexplained` is the part of each sample's RNA on the
dropped genes beyond what the mixture predicts (it includes a protocol part common to all samples, so
compare samples rather than read the level). Compare it between groups: a group far above its control is in a state the
reference does not describe, and its shares are only an approximation. Haemoglobins (the blood in the tissue) are left out with
the protocol genes.

**Check the fit first.** `r` is the correlation between the sample and its fit, and `resid` the part of the RNA the fit puts in the
wrong place. `hesjc` warns when `r` is below 0.8 or, for `music` and `nnls`, `scale` below 0.5: a cell type is missing or the reference does not
suit the tissue. The shares serve to compare samples of one study; they are not absolute measurements.

`hesjc check sjc/*.sjc --jcdb genes.jcdb --ref heart.hdref -o qc.csv` adds the same shares to the quality table and flags samples
whose composition differs from the others.

## Messages

| message | cause |
|---|---|
| `the reference needs at least two cell types` | the folder given is not the one that holds the cell-type folders (often `pseudobulk/` instead of `pseudobulk/normal/`) |
| `the first column must be the gene id` | name the first column `gene_id` |
| few genes `matched` in `log.txt` | other kind of gene ids, or another species |
| `choose a condition with --ref-cond` | several conditions, none named `normal` |
