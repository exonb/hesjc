# hesjc design

Why the `.sjc` format and the hesjc tools are built the way they are. The byte-level layout lives in the code
(`hesjc_sjc`); this file explains the decisions and what they cost.

## 1. The problem

Splicing analyses (rMATS, LeafCutter/regtools, DEXSeq, intron retention, novel exon discovery, allele-specific
splicing) read the same BAM files again and again, each with its own read filter, its own unit (alignment, fragment,
pair) and its own strand convention. A BAM is large, slow to decode, and holds far more than these analyses use (bases,
qualities, tags). A junction count file (`SJ.out.tab`, `.junc`) is small but has already fixed the filter, the unit and
the strand, and has lost everything else: anchors, multi-junction chains, mate relations, coverage.

`.sjc` sits between the two: one file per sample that keeps every fact the splicing analyses need, decided once at scan
time, and none of the bases. In the data sets measured so far the read tables take 2.5–4.2 % of the BAM's bytes
(GSE275835, GSE236374).

**The file is the database and the program is its query engine.** A `.sjc` is a set of sorted, indexed tables; every hesjc
command is one query on them. A general engine (SQLite, DuckDB, Parquet readers) would work, but the schema and the
questions of this field are fixed, so both are compiled in: the codec knows its columns, a scan knows its filter, and a
query runs as a typed loop over blocks with no planner, no row materialisation and no value boxing. What a database gives
its users is kept: tables with a documented schema, an index, predicate push-down, a server that holds files open, SQL
(§12) and exports (§13).

## 2. Principles

1. **Keep everything, select when reading.** The scan applies no analysis filter. Every usable alignment is stored with
   its flags; a `ReadPolicy` chosen at read time decides what counts. Changing a policy, or imitating another tool,
   never needs a rescan. Presets reproduce the read rules of rMATS, regtools/LeafCutter and DEXSeq's counter.
2. **Count patterns, not reads.** Reads with the same geometry and the same flags are one record with a count. Tens of
   millions of reads collapse to far fewer patterns, and every downstream analysis is a fold over patterns.
3. **The file is the memory layout.** A table in memory is the bytes of the file: it is read by copying them and written
   by copying them back. There is no serialisation step and no second representation to keep in sync.
4. **A file identifies itself.** Every file carries the fingerprint of its input (BAM content, not path), the
   fingerprint of the scan options, the build that wrote it and the oldest build that may read it. A cache is valid by
   content, so a BAM copied to another machine or seen through another mount is the same BAM.
5. **Neutral storage, conventions at view time.** Strand is stored as a neutral orientation code; library type,
   counting unit and filters are applied by the reader.
6. **No large dependencies.** BAM decoding, the column codec, YAML, the thread pool and the file formats are in-house
   (hetools). The binary has no htslib, serde or rayon; the build is a plain `cargo build` on Linux and Windows.

## 3. What a sample holds

### 3.1 Patterns

- `SpKey`: a spliced alignment, blocks `B (N B)+`, stored as its intron chain (0-based half-open introns) plus the
  anchors of the first and last block. Multi-junction chains stay whole, so phasing of junctions within one read is
  never lost.
- `ExKey`: an unspliced alignment, stored as start and aligned length.
- Every key also carries: orientation code, XS strand, eight flag bits (indel, multi-mapped, non-proper, merged,
  secondary, supplementary, clipped, inconsistent pair), pair bits (mate unmapped, mate on another reference — the
  featureCounts `-B` / `-C` cases), quality marks (duplicate, QC-fail, and MAPQ below 30 / 10 / 1, see §3.4), total
  clipping and how much of it is before the alignment, poly(A) marks (§3.7), a barcode index (single cell), and
  per-junction indel detail.

### 3.2 Three counting levels

| level | unit | used by |
|---|---|---|
| Mate | every kept alignment once | rMATS, regtools |
| Fragment | an overlapping mate pair merged into one read | coverage, gene counts, most views |
| Pair | every clean mate pair once | DEXSeq-style counting |

All three come from the same scan. The mate tables (`splice`, `exon`) hold every kept alignment; the mates of a merged
pair are flagged `MERGED` there and appear again, once, in the fragment tables (`fsplice`, `fexon`). A policy at
fragment or pair level skips `MERGED` mates, so nothing is counted twice.

### 3.3 Merging mates

Two mates are merged only if they **overlap or start together** and their blocks agree: neither mate's intron is
covered by aligned bases of the other, and the union of their blocks has no gap that is not a junction of one of them.
The merged fragment keeps the junctions of both mates.

Pairs that do not overlap are not merged: the unread insert between them is unknown, and guessing it would put
invented introns or exonic bases into the tables. Such pairs stay as two mates; when a pair-level count is needed, the
optional pair section (§5.1) holds them. Contradictory overlapping pairs are flagged `INCONS` on both mates, so a
policy can drop them.

The cost: merged fragments under-represent long inserts, which matters for fragment-length estimates; these are
therefore taken only as an approximation.

### 3.4 What the scan drops

- Unmapped records and records with an unusable CIGAR (counted in the outcome table of the header).
- **Unspliced secondary alignments.** The primary of a multi-mapped read is kept with `MULTI`; its unspliced
  secondaries add nothing any view uses and are the bulk of a multi-mapper's records. Spliced secondaries stay,
  because regtools (and so LeafCutter) counts their junctions.
- In barcoded scans only: UMI duplicates.

Everything else stays with its flags, PCR duplicates and low mapping quality included: each key carries the BAM's
duplicate and QC-fail flags and its MAPQ as three thresholds (below 30, 10, 1; a lower MAPQ carries every mark above it,
and STAR's 255 none), and a policy denies the marks it does not want. MAPQ is kept as thresholds, not as a value: for
STAR and HISAT2 it follows the number of hits, and a raw value would split one pattern into several records for nothing.
The outcome counts follow rMATS's decision order, for reporting only.

### 3.5 Strand

The scan stores `ori`: 0 when no orientation can be derived, otherwise + or − under the fr-firststrand rule (single-end
reads from the reverse flag; pairs only when the mates face each other and exactly one is READ1). The library type is
applied at view time, so a file is never wrong because the library type was guessed wrong. The header stores how often
`ori` agrees with XS on primary spliced reads; a reader knows the library type from the header alone (≥ 1000
informative reads, share ≥ 0.8 first-strand, ≤ 0.2 second-strand).

### 3.6 Coverage lives in the patterns

Every pattern keeps its aligned blocks (an unspliced pattern its start and aligned length, a spliced one its anchors and
intron chain), so base coverage is stored exactly, without a separate track: it is a sweep over the blocks under a
policy (by default: fragment level, unique primary alignments, any strand). A separate track would fix one policy and
hold again what the patterns already hold. The derived coverage is a piecewise-constant
function with a cumulative integral (16 bytes a breakpoint), so sums and means over any interval are O(log n).

### 3.7 Clips

A clip is kept as its length on each side and one mark per side: the soft clip after the alignment is a run of A, the one
before it a run of T. Read on the reference, that is the poly(A) tail of a '+' or of a '-' transcript, whichever mate shows
it, so the reads that end in a tail mark the polyadenylation sites without a second pass over the BAM. A run is at least 6
clipped bases of which, among the 20 next to the alignment, all but one in ten are the base. The side of a clip places
unannotated splice sites, exon ends and fusion breakpoints: the clipped reads of such a place stop at one base on one side.
Bases are not kept, so nothing else about a clip (adapter, foreign sequence) can be told later.

Both go into one column over the clipped patterns only; most clips are plain and on one side, so the column is nearly
constant and costs next to nothing. A merged fragment has no clip of its own and carries the tails of either mate.

## 4. File layout

```
magic (version byte) | header | table blocks | block index | index offset | magic
```

### 4.1 Blocks and columns

A table is a sorted sequence of blocks of at most 8192 patterns. A block never spans two references and decodes on its
own. Inside a block each field is a column, and **each column picks its own encoding by actual size**: all-equal,
varints, bit-packed, most-frequent-value with exceptions, or tANS over the values themselves or over their magnitudes. An
entropy code matters here because most columns are nearly constant: the flag of a repeated chain or the count of a
pattern holds a fraction of a bit, where a Huffman code spends a whole one. A coded column is cut into four streams that
are decoded side by side.

What the neighbours already say is not stored again:

- A repeated intron chain is one flag; a new one is a step from the chain before.
- Reads of one library have one length, so the last block of a read (or the length of an unspliced one) is stored as the
  difference to the common read length, which is nearly always 0.
- Within a chain and flag tuple the first block ascends, and so does the length of fragments that start together: the step
  is stored.
- The clip length is a column of its own, coded apart for clipped reads; in the tuple dictionary it would multiply the
  tuples.

The result is about 1–1.5 bytes a pattern, against 20–90 bytes as an in-memory `(key, count)` vector, without any
general-purpose compressor. A general compressor would make blocks larger to decompress than to scan, and would hide
the per-column structure the codec exploits. The entropy-coded forms can be switched off (`compress: false`): a larger file,
written a little faster; readers take every form, so it is the same format.

### 4.2 Order and random access

Patterns are in a canonical order (reference, then the first donor for spliced keys or the start for unspliced keys,
then the other fields). Two consequences:

- During the scan, every key at or after a read's start leads with a position at or after it, so everything before the
  current position is final and can be written out (§6.2).
- The block index records each block's reference and position span, so a region query decodes only the blocks that
  overlap it. Spliced blocks are ordered by donor, so their spans overlap; a query may return records left of its
  start, and readers clip.

### 4.3 Reading

`Sjc::open` reads only the header and index; blocks are read through a thread-local 1 MiB read-ahead as they are
iterated, so a sample in flight holds a few MB. `Sjc::read` loads whole tables. Tables can also borrow memory owned
elsewhere (a shared region). `sweep` reads many samples chromosome by chromosome for many consumers at once: each block
is decoded once and handed to every reader whose policy accepts it, and only one chromosome is held at a time.

### 4.4 Adding to a stored file

Metadata edits and the pair section are added without decoding the read tables: the header and the blocks of the kept
tables are copied as bytes, the new blocks, metadata and index follow, and the file is replaced as a whole. Files of
older builds may hold earlier indexes in the middle (sections were once appended in place); readers follow the last
trailer.

Every file is written to a temporary name (carrying host and process id, since the folder may be shared between
machines) and renamed into place, so an interrupted write never leaves a valid-looking file.

## 5. Optional sections

### 5.1 Pair section

Every clean mate pair that is not merged, once, as the union of both mates' blocks. Nearly every such pair is a pattern of
its own, so stored as patterns the section could outweigh the rest of the file (short reads of long fragments). But both
mates are in the tables already, and only their connection is new: the file links each left mate to its right mate, by
rank among the mates of that strand that start after it and still lack a partner. That takes 4–6 bits a pair instead of
26–32. A pair that two stored mates do not give back exactly stays a pattern, so the section reads back unchanged; the
patterns are made from the links when they are first asked for.

The section is needed only for pair-level counting and costs scan memory (every mate is held until its partner arrives),
so it is optional and can be added to an
existing file (`hesjc scan pairs`). The mate-merging rule is the same with or without it, so the four read tables are
byte-identical either way and an existing scan keeps its fingerprint.

### 5.2 Alleles and links

With a reference FASTA the scan counts A/C/G/T at positions where at least two reads show a non-reference base. Only
primary, unique, non-duplicate, non-QC-fail reads with base quality ≥ 20 count, and three bases are trimmed at each
block end, since alignment ends and splice sites carry most misplaced bases. Where proper mates overlap only one counts.
The allele share and the depth come from the same bases.

Links tie each non-reference base to the pattern of its read, which is what allele-specific splicing needs. Reference
reads are not linked: their number is covering reads minus linked reads. Low-quality and N bases are not linked either
(they are everywhere, would cost more than the links, and their share does not depend on the pattern). Alignments with
indels are not linked, because their blocks do not show where bases were trimmed.

Bulk link blocks are a row layout compressed with deflate: unlike patterns they are sparse and few.

In a barcode file the sites are those of all reads together, chosen by the same rule: a cell alone rarely has the reads to
show a site. A further table holds the counts of every cell at them, one record per cell and site, the reference base
included, so a cell without the variant is told from a cell without reads. Links carry their barcode, and there are many
more of them, so their blocks are columns; a junction already seen in the link before costs one flag.

Counting every base of every cell on the way would cost far more than the result. A read is therefore a run of reference
bases (+1 at its start, -1 after its end) and its few other bases; when a page of positions is complete, the running
sum of each cell is read at the sites only.

### 5.3 Multi-set table

The read tables keep only the primary of a multi-mapped read, so which copy of a duplicated gene it counts for is the
aligner's arbitrary choice (one aligner puts the pseudo-autosomal reads on X, another on Y). With `multi` set, the scan
also records every distinct set of places of the multi-mapped reads (reference, orientation and the blocks of both
mates at each place) with its read count, and the gene EM gives each such read the union of the transcripts it fits at
any of its places instead of those at its primary. Places are delta-coded and deflated; still the file grows by about a
third for a few hundred genes in duplicated families, so the table is off by default and enters the fingerprint only
when on.

## 6. Scan engine

### 6.1 BAM decoding

BGZF blocks are inflated in parallel. A record's start inside a block is known for sure only after the previous blocks,
but its bytes are cheap to read only while they sit in the cache of the core that inflated them. So each thread guesses
the first record start (the first offset where four records in a row look valid), processes its records at once, and
redoes the run in the rare case the guess was wrong. Records are zero-copy views.

### 6.2 Bounded memory

Records go in ~8 MiB batches; each batch counts its patterns into hash maps and sorts them. Mates are paired by workers
that each own a share of the read-name hashes and take batches in file order. An ordered assembler then settles every
segment that lies before both the next batch's start and the earliest mate still waiting for its partner, and the six
tables encode that segment's blocks in parallel. Memory therefore holds the batches in flight and the patterns that can
still grow, not the sample's tables. Measured peak: about 0.22 × the BAM size (12.9 GB BAM, 16 threads, 2.8 GB).

The settling, the molecules and the allele pages all rely on the order of the file. So a scan takes only a BAM sorted by
coordinate, told by its records and not by its header: the first ones are checked before anything is read, all of them on
the way. An unsorted file is an error that names `hesjc sam sort`; it is never sorted silently.

### 6.3 Determinism

Keys are unique, so the parallel unstable sort is deterministic; barcode ids are ranks of sorted strings, independent of
thread timing. The same BAM and options give the same bytes, whatever the batch size or thread count.

### 6.4 Many samples

A project scans all its samples in one task graph. Concurrent scans are admitted against a memory budget (by default
80 % of free memory, each scan estimated from its BAM size); stored scans whose fingerprints still match are kept, and a
sample whose BAM is gone runs from its stored file.

## 7. Versions

- **File version** (magic byte, now 11): the layout.
- **Scan version**: part of the options fingerprint; a change makes stored scans stale.
- **Build numbers**: each file records the build that wrote it and the oldest build that may read it; an older program
  refuses a newer file instead of misreading it, and never overwrites it.

v11 adds the clip sides and the poly(A) marks (§3.7) as a column of the pattern blocks, which start with two 0 bytes. v10
files are read as they are, both 0 and the header saying they were not recorded; a view that needs them asks for a rescan.

v10 codes the blocks as in §4.1 and links the pairs (§5.1). Every block says which layout it has, so v8 and v9 files are
read as they are, and a section added to one leaves its other blocks alone; `hesjc file upgrade` codes them anew, which
saves about 40 %.

v9 added the quality marks without changing a block: they share the dictionary byte of the pair bits, which used two of
its eight bits. A v8 file is therefore read as it is, its marks 0 and its header saying they were not recorded; the
version byte moved only so that a v8 program refuses a v9 file instead of reading the marks as pair bits. Stored scans
stay valid; a view that needs the marks asks for a rescan of the samples that lack them.

Older files (v4–v7) are upgraded from themselves, because their BAM may be gone: converted to a temporary file, read
back and compared record by record with the original, then renamed over it. They get the tables of a scan of their BAM
without the quality marks; v6 and older also lack the indel detail. Both need a rescan.

## 8. Annotation: `.hanno` (he_ref)

The annotation is a he_ref annotation file (`.hanno`, hetools `he_ref`): one per GTF, built beside it on first use (the GTF
plain or gzip) and rebuilt when the GTF or the build rules change; `--jcdb` takes the GTF, the `.hanno`, or a genome folder
holding `anno.hanno` (`heref fetch` makes those, Ensembl with NCBI RefSeq merged in). An old `.jcdb` (v6) is still read.
The file holds genes with their distinct exons and introns, transcripts as exon lists, biotypes, transcript tags (MANE,
canonical, basic, NCBI, predicted), CDS and codon spans, a main transcript (MANE, else canonical, else longest CDS, else
longest), the junction and splice-site tables and a name index; it is mapped, not parsed.

Only protein-coding and lncRNA genes are read (with all their transcripts; an NCBI-only gene by its NCBI biotype): the
genes counts, DEG and splicing use. In memory the genes are the jcdb model (`JcDb`): sorted by chromosome name, start and id, ids and names quoted as in the
GTF, transcripts in the order of the file (by start within a gene). Exon classes such as poison exons (internal NMD exons
that overlap no coding exon) and the lookup tables are derived at load. `JcDb::open` is the random-access view: genes
converted on demand, in blocks of 256.

The content fingerprint of the gene models (ids, strands, exons), whatever file they came from, keys the tables derived
from an annotation.

### 8.1 Ensembl + RefSeq

`hesjc jcdb --gtf ENSEMBL.gtf.gz --add-gtf REFSEQ.gtf.gz --report ASSEMBLY_REPORT --fasta GENOME` builds the merged file
(he_ref `anno::merge`, Ensembl primary): an NCBI transcript with the intron chain of an Ensembl one gives it its NCBI id;
another joins the overlapping gene sharing the most splice sites, else the gene of its NCBI gene, else a new gene
`ncbi:<GeneID>`. Nothing is dropped. RefSeq sequence names are mapped through the assembly report.

## 9. Novel exons and labels of the annotation

`hesjc novel` reads the samples' `.sjc` files each time; nothing is accumulated beside the annotation. Per sample it takes the
novel junctions with ≥ 2 reads (reads, unique reads, reads with both anchors ≥ 12, distinct read offsets, strand split) and
log-scaled coverage in windows on the outer side of novel splice sites that lie outside annotated exons, the only place a new
exon can be. Only this stays in memory. Merging the samples (a BAM under two names counts once) gives candidates supported by
junction pairs and a coverage peak, separated into same-study and cross-study support.

The crate `hesjc_anno` labels the annotation. `hesjc anno nmd` carries the reading frame of the verified coding sequences through the
splice graph of a gene, novel exons and junctions included on request, and tells for every junction whether a premature stop
follows and lies far enough upstream of the last junction to trigger nonsense-mediated decay. `hesjc anno poison` lists the exons that
only such transcripts use, with their PSI in a junction table.

## 10. Files without BAMs

recount3 or plain junction counts can be turned into `.sjc`, so public cohorts enter the same views. Each junction count
becomes a single-junction pattern with synthetic anchors; bigWig coverage minus the junction reads' anchors becomes
synthetic exon reads that rebuild it exactly. Such a file has no orientation, flags, pair information, multi-junction
chains, alleles or real read offsets; views that need them see nothing, and an unstranded library type must be used.

## 11. Barcodes and long reads

### 11.1 Barcodes

Single cells, spots and spatial bins are one thing to the format: a barcode, an index in every key (0 = none). What
changes is scale. A 10x whitelist has 6.8 million strings, a grid of 2 um bins eleven million; as heap strings they would
cost more memory than the reads.

No barcode is therefore stored as a string. The table notes which characters occur at each position; a barcode is its
mixed-radix number over them, up to four 64-bit words. A constant position (prefix, separator, `-1` suffix) costs
nothing, a base 2 bits, a digit of a grid coordinate log2(10); a shorter string ends in the character 0, so codes sort as
strings do. One rule covers cell barcodes, combinatorial indexing and `s_002um_00123_00456-1`; no technology is named in
the code. The codes are a table of the file like any other: sorted, delta coded, in blocks that decode on their own, left
in the file when it is opened for a pass. Measured: 0.56 bytes a barcode for the 10x whitelist, one bit for a full grid.
The count of a barcode in its table is its reads, so the reads per cell need no pass over the patterns.

Ids are ranks of the sorted strings. Without a list they are known only at the end: the scan writes its tables as it goes
under provisional ids, as a bulk scan does, and renumbers them when it is done. The barcode is one of the last fields of
the order, so new ids move only patterns that are equal up to it, and no two become one: every block keeps its number of
records and is written anew on its own. With a list of the barcodes to keep (`--barcodes`: called cells, spots under
tissue) every id is final from the first read. Reads of other barcodes are kept without one:
the file still holds every read of the sample, the ambient ones summed over barcodes. The lookup is an array of codes with a
directory over their leading bits: no hash map, no lock, about 12 bytes a barcode.

### 11.2 `.ssjc`

A `.sjc` with barcodes, read as pseudobulk samples per cell group. A molecule (barcode, UMI, alignment, mate) counts once.
Its copies share a reference and start, so in a coordinate-sorted BAM (required for deduplication) the BAM reader cuts
batches only between places, and a batch-local set sees every copy. The copies count once in the alleles too.

A group of cells gets the allele table and the links that a bulk scan of its reads alone would give.

### 11.3 `.lsjc`

Long reads have no format of their own: a `.lsjc` is a `.sjc` with a mark in its header, written by the same scanner with
`ScanOpts::long`. A pattern already holds all introns of a read and, through its outer blocks, both ends. The one structure
`Sjc` serves short reads, long reads and either with barcodes, so a change to the format reaches all of them, and the
commands on read files need no second path.

What the option changes is how a record is read: the strand is in `ts` (minimap2), which counts from the read and not from
the reference; without `NH` a read at MAPQ 0 is multi-mapped; secondary alignments are not kept.

Nothing is judged in the scan. Whether a read shows a junction clean (20 aligned bases on both sides, no indel within 4 of
it), coverage, and the read chains are made from the patterns when an analysis asks (`hesjc_lr::reads`). The price is size:
read ends hardly repeat, and four libraries take 80 MB, not the 33 MB of the summary kept before, from 11.7 GB of BAM.

Molecules lie in the pair section, as in `.ssjc` (`Sjc::molecules`). For short reads a molecule is the union of its reads.
Copies of a long molecule differ by where they break off, so there it is one real read, the one with most blocks, then most
aligned bases.

## 12. Queries

Three ways in, one way of working: list the blocks the question needs from the block indexes alone, share them among the
threads, decode each block once and fold it. No result depends on the number of threads.

- **Commands** (`junc`, `cov`, `count`, `query`, `sashimi`, ...): the frequent questions, each a compiled loop.
- **`hesjc sql "SELECT ..." FILES`**: ad hoc questions.
- **`hesjc serve FILES`**: the same SQL over HTTP. The files stay open (headers, block indexes and the index of the
  annotation in memory, blocks and genes read on demand), so a query costs its blocks and not the opening. It listens on the loopback address unless told
  otherwise, only reads, and knows only the files it was started with.

### 12.1 Tables

The SQL tables are views; none is stored twice. Coordinates are 0-based half-open, as in BED. `sample` is a column of every
per-sample table, so a cohort is one table.

| table | a row | from |
|---|---|---|
| `samples` | a file: reads, library type, pairing, QC values | headers |
| `junctions` | sample x junction (`chrom, start, end, length, strand, reads`); unique primary fragments | spliced patterns |
| `reads` | sample x pattern (`chrom, start, end, introns, strand, reads, multi, ...`); fragments, unfiltered, with their marks | patterns |
| `depth` | sample x run of equal depth above 0 (`chrom, start, end, length, depth, bases`), cut at the region; mean depth is `sum(bases)` / length of the region | patterns |
| `alleles` | sample x position (`chrom, pos, ref, a, c, g, t, depth, alt`) | allele section |
| `genes`, `transcripts`, `exons` | the annotation | `.hanno` / GTF (`--jcdb`) |

### 12.2 The language

A subset that maps onto a scan: `SELECT` columns, `*` or aggregates (`count, sum, min, max, avg`), `FROM` one table, `WHERE`
an `AND` of comparisons, `IN`, `BETWEEN`, `LIKE` (each with `NOT`) and `IS [NOT] NULL`, `GROUP BY`, `ORDER BY`, `LIMIT`. Two predicates carry the genome:
`region = 'chr1:100-200'` (1-based inclusive, as in samtools) and `gene = 'Ttn'`; both keep the rows that overlap: a junction by its
intron, a read pattern by its span with the introns. In the annotation tables `gene` names the gene itself. There are no
joins and no subqueries: they would need a planner and temporary tables, and results are small enough to join elsewhere. An
unsupported construct is an error that names it, never a silently different answer.

`sample`, `chrom`, `start`, `end`, `pos`, `region` and `gene` are pushed down: a sample that cannot match is not read, a block that cannot
match is not decoded. A row of `junctions` or `depth` is a sum over patterns, so a condition on its reads or depth is tested on
the finished row; in the other tables conditions are tested on the decoded record. For `depth` only a lower bound on `start`
and an upper bound on `end` skip blocks: other bounds would change where runs are cut. Aggregates fold in the worker, `LIMIT`
without `ORDER BY` stops the scan, and with it only the best rows are kept. Work is shared by chromosome of a sample, so the
largest chromosome bounds a whole-genome query of one sample. The parser yields a typed query; each table is a function from it to
rows, so a new table is one function.

The fixed commands do not go through SQL. They fold several tables under read rules (§3.2) that SQL has no words for.

## 13. Exports

`hesjc export FORMAT FILES` writes what another program would otherwise extract from the BAM files:

| format | what | for |
|---|---|---|
| `tab` | `SJ.out.tab` | anything that reads STAR's junctions |
| `junc` | regtools `junctions extract` BED12 | LeafCutter, Shiba |
| `rmats` | `fromGTF.*.txt` and per-sample inclusion / skipping counts | rMATS `--task stat` |
| `leafcutter` | intron clusters, `perind_numers.counts.gz` | LeafCutter `ds` |
| `shiba` | the eight event types and their junction reads | Shiba |
| `dexseq` | flattened exonic bins and a count file per sample | DEXSeq |
| `bigwig` | base coverage of unique fragments, with zoom levels | genome browsers, deepTools |

This is the preparation step of those programs: events and counts, no statistics. The event code is the crate
`hesjc_algo`, implemented again on read patterns after the publications and documentation of the programs. Programs that test the events use the same crate, hence the same types: an event
exported here and one tested there are one struct. The crate order is a line: hetools base crates, hesjc (reads and
annotation, then `hesjc_algo` and `hesjc_anno`), then the programs.

`hesjc_algo` holds nothing that needs a design: no groups, no test, no permutation, no threshold on a difference.

## 14. Limits

- The format has no checksums. `quickcheck` tests structure, order, spans and totals; a changed value that breaks none of them
  goes unnoticed.
- Allele tables of several files cannot be added up: a file stores a site only where it has enough non-reference reads itself, so
  the reference reads of the others are unknown there. `merge` leaves them out.
- Duplicates are known only as the BAM marks them: a BAM without Picard / samtools markdup has no duplicate marks.
- Mates are paired by a 64-bit name hash plus positions; a collision is possible, though unlikely at these sizes.
- Non-overlapping pairs are never merged (§3.3).
- Barcodes are read from a string tag; platforms that write coordinates as integer tags are not read yet.
