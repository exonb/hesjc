# Querying an annotation

A `.jcdb` file is a GTF as an index. `hesjc sql` reads genes, transcripts and exons from it with a query and prints CSV. No
`.sjc` file is needed, and there is no server or database to set up.

## 1. Build the index

```bash
hesjc jcdb --gtf genes.gtf -o genes.jcdb      # genes.gtf.gz works too
hesjc file info genes.jcdb                         # what is in it
```

This is done once per GTF and takes 12 s for the mouse annotation of Ensembl 116. The index has 31 MB, the GTF 3.5 GB.

## 2. Ask

```bash
hesjc sql "SELECT transcript, exons, length FROM transcripts WHERE gene = 'Ttn' ORDER BY length DESC LIMIT 3" --jcdb genes.jcdb
```

```
transcript,exons,length
Ttn-203,347,107543
Ttn-204,312,100404
Ttn-201,191,82187
```

`-o FILE` writes to a file. Times on a desktop computer, from start to exit, for the mouse annotation (54,707 genes, 458,164
transcripts, 883,040 exons):

| question | condition | time |
|---|---|---|
| a gene | `FROM genes WHERE gene = 'Ttn'` | 0.05 s |
| its transcripts | `FROM transcripts WHERE gene = 'Ttn'` | 0.05 s |
| its internal exons | `FROM exons WHERE gene = 'Ttn' AND internal = 1` | 0.05 s |
| the genes of a region | `FROM genes WHERE region = 'chr2:76000001-77000000'` | 0.05 s |
| genes per biotype | `FROM genes GROUP BY biotype` | 0.10 s |
| every coding microexon (at most 27 bases) | `FROM exons WHERE internal = 1 AND cds = 1 AND length <= 27` | 0.11 s |
| the main transcript of every coding gene | `FROM transcripts WHERE main = 1 AND biotype = 'protein_coding'` | 0.14 s |

A `gene` or `region` condition reads only the blocks of the file that hold those genes. Without one the whole index is read.

## 3. Tables

`hesjc sql --tables` prints every column with its meaning.

| table | a row | columns |
|---|---|---|
| `genes` | a gene | `gene`, `gene_id`, `chrom`, `start`, `end`, `strand`, `biotype`, `transcripts`, `exons` |
| `transcripts` | a transcript | name, id, gene and position as above; `biotype`, `exons`, `length`, `cds_start`, `cds_end`, `protein_id`, `ccds`; 1 or 0: `main`, `mane`, `canonical`, `basic`, `refseq`, `predicted` |
| `exons` | a distinct exon of a gene | `exon_id`, gene and position as above; `length`, `transcripts` (how many use it); 1 or 0: `coding`, `cds`, `nmd`, `poison`, `terminal`, `internal` |

`main` is one transcript per gene: MANE Select, else the canonical one, else the one with the longest coding sequence. `poison`
marks internal exons found only in transcripts subject to nonsense-mediated decay.

## 4. Rules

- `start` is 0-based and `end` is not included, as in BED. The text of `region = 'chr1:100-200'` is 1-based and includes both ends,
  as in a genome browser.
- `chr1` and `1` are the same chromosome. `gene = 'X'` takes a name or an id, in any case.
- `gene IN ('Ttn', 'Myom1')` and `region IN (...)` take lists.
- A query reads one table: there are no joins. Conditions are joined by `AND`; `IN`, `BETWEEN`, `LIKE 'a%'`, `IS NULL`,
  `GROUP BY`, `ORDER BY` and `LIMIT` work, with `count`, `sum`, `min`, `max` and `avg`.

## 5. Other ways in

| need | command |
|---|---|
| many queries, or from another program | `hesjc serve --jcdb genes.jcdb`, then `GET /sql?q=...`; the file stays open, a gene takes 0.01 s |
| everything as two CSV tables | `hesjc anno tables genes.jcdb -o genes` |
| where the transcripts of each gene start and end, and what they share | `hesjc anno loci --jcdb genes.jcdb -o loci.csv` |
| the effect of every junction on the reading frame, NMD included | `hesjc anno nmd --gtf genes.gtf --fasta genome.fa -o nmd` |
| exons the annotation lacks, from your samples | `hesjc novel sjc/*.sjc --jcdb genes.jcdb -o novel.csv` |

`hesjc novel` reads the `.sjc` files directly; sixteen mouse heart samples take 21 s. A candidate lies between two unannotated
junctions, and the row gives the reads and samples of each. Most candidates with few reads are noise, so filter on the columns
`peak`, `left_samples` and `right_samples`.
