# hesjc align: design

## 1. Goals and scope

- Within annotated loci (introns included), align high-quality paired-end RNA-seq by exact explanation, with the focus on microexons.
- No novel gene discovery or variant calling at the same time: when needed these are separate tasks (variants can be called by other tools and passed in with `--var`).
- No heuristic estimates; the cache only memoizes exact results. All information is kept as tags; classification comes last.

## 2. Explanation model

- Explanation = blocks within one gene, in genomic order.
- Every splice junction has at least one end in the annotation: annotated→annotated, annotated donor→novel acceptor, novel donor→annotated acceptor. When both ends are novel (consecutive novel exons,
  first/last exons entered from a novel site), the acceptor must fall on another seed block of the same read (an independent exact 32-mer match, ≥ 12 nt after the cut),
  so both sides are anchored and short tails are not placed by chance (a 19 nt one like Kansl1 is still not accepted). WT_1: among junctions STAR has and the aligner does not,
  this class (within a gene, overhang ≥ 20) is the largest, 458 junctions, 5,600 reads. A novel end must carry the motif of the gene's strand
  (+ strand GT..AG, − strand CT..AC in forward coordinates); introns ≥ 20. Contiguous matches need no annotation (whole genome).
- Microexon: an internal block with at least one novel end, length ≤ max_me (51), and not overlapping any annotated exon of the gene.
  A short internal novel block overlapping an annotated exon is an alternative splice site (type `alt`).
- Microexon tier (`novel_me` / `me_strict`): novel microexons are not scored alongside ordinary explanations (one mismatch and a k nt novel block matched by chance score
  about the same, so the result would depend on scoring details rather than evidence); they form a tier of their own with explicit conditions: exact tier only; the whole read has no mismatch, no indel,
  no clipping; ≥ 12 nt of read on each side of every novel microexon; lying between an annotated exon end and an annotated exon start of the gene (a novel exon inserted in an annotated
  intron); AG before and GT after (by gene strand). Used only when there is no other exact explanation and the tolerant tier has no clean single-mismatch explanation (one mismatch,
  no clipping, no indel): one mismatch on a read is far more common than a canonical novel exon appearing by chance in an intron. The tolerant and loose tiers produce no novel
  microexons; short annotated exons are ordinary exons, handled by every tier as usual (mismatches allowed). There is also `near_absorbed`: when the first j bases of the microexon
  continue the upstream block and the rest continue the downstream block with ≤ 1 mismatch in total, the read is one junction plus one mismatch (the mismatch sits next to the junction, and the tolerant tier,
  which requires 8 exact bases on each side, cannot find it). WT_1: Lrrc39 5 nt, Ndufa9 4 nt (both one mismatch in STAR), Inmt 3 nt (with a mismatch of its own)
  are therefore no longer microexons (`near_absorbed` only accepts the junction the aligner would accept: each end annotated or carrying the gene-strand motif, at least one end annotated;
  otherwise 3–4 nt would be vetoed by chance continuations).
  The microexon tier has its own search pass (only for reads without an ordinary exact explanation): after an annotated donor, the ordinary search looks up novel acceptors with the read's next 6 bases;
  for an exon shorter than 6 nt the genome after it is GT while the read is the next exon, so it is found only by chance (spike-in: 3 nt 8/60, 4 nt 34/60);
  this pass also looks up acceptors with the exon's own k bases (3 ≤ k < 6), requiring a donor motif right after (mirror case: look up donors before an annotated acceptor).
  Spike-in (real AG–k–GT segments from the intron inserted between real adjacent annotated exons, single-end 150 nt, 60 reads per k): 3 nt 46, 4 nt 56,
  5 nt 57, 6 nt 59, ≥ 7 nt 60; the rest map to another position in the same intron with the same sequence and the same motif (indistinguishable from the read).
  Cache version 16.
- Reads with exactly one N: the N matches any base (encoded as A; a mismatch on the N is not counted), otherwise the alignment would be pulled to positions where the genome happens to be A
  (Inmt 3 nt: with N as A it matched 44 nt away, while the in-place continuation is C). `absorbed` is judged on read bases (N counts as a match).
- Short terminal chains (`short_chain`): an explanation in which two or more blocks < 12 nt at a read end are chained by junctions is void, annotated or not
  (Eef1a1 1 nt + 3 nt tail, both ends sites of its many annotated models); left to the tolerant tier to clip or mismatch.
- Fragment chains: internal blocks < 12 nt with an adjacent block also < 12 nt (`weak_blocks`) are almost always unmatched sequence assembled from motif positions;
  type `frag`, each scored as one mismatch in pairing.
- Short ends: a first/last block < 3 nt next to any junction (annotated introns included, as STAR's alignSJDBoverhangMin 3) is clipped off (soft clip, `clip_short_ends`): a 1–2 nt tail matches the start of the next annotated exon by chance with probability 1/4, 1/16, and the annotated-intron bonus makes it beat the explanation extending into the intron (mm_AG_24M WT_1 once had 3.5k such annotated junctions, 82k reads; STAR had none). Clip, do not discard: voiding the whole explanation leaves reads of genes with processed pseudogenes (Rpl37a) only the contiguous alignment on the pseudogene, and the pair becomes unmapped. When a first/last block is < 12 nt and the adjacent junction has an end not in the annotation (`short_end`), the explanation is void.
  A k nt tail matches at random among the thousands of motif positions of a gene (about 1/4^k), so sequencing errors, variants or unannotated ends at read ends
  get assembled into false novel junctions (GSE275835: the BAM had 1.2 M junctions absent from SJ.out.tab, 54% with only 1 read,
  read ends landing at ≤ 2 positions, 89% keeping one real end). Such reads, if they have no other exact explanation, go to the tolerant tier and are soft-clipped there
  (consistent with STAR's handling of short overhangs). Junctions with both ends at annotated sites (annotated introns and new combinations of annotated sites) are exempt.
  The old ≤ 6 nt merged terminal blocks (with candidate counts, alts) are therefore no longer generated.
- Absorbable microexons (`absorbed`): an internal block with at least one novel end whose first j bases equal the rightward continuation of the upstream block and the rest equal the leftward
  continuation of the downstream block means the read is one junction (site shifted by k nt, NAGNAG-like); one junction is simpler than two, so the explanation is void; if that junction's motif
  is valid the exact tier has another explanation, otherwise the read goes to the tolerant tier. mm_AG_24M WT_1: Ehd2 4 nt (10 mates) is such a case. Cache version 10.
- Chance probability `me_chance` = span/256 × 4^-k (expected number of positions within span with motifs on both sides and k matching bases) is only written to me.tsv,
  not used as a filter: chance blocks scatter over different reads while real microexons recur; a per-read cutoff would delete real
  3–6 nt microexons in long introns.

## 3. Search

- Seeds: 32-mer windows on the read, step 8 (pigeonhole: any block ≥ 39 nt contains a window); seed = all identical positions of the window in the genome
  (no N, not crossing contigs); this set is determined by sequence alone, independent of how the index looks it up.
- Index (minimizer): for each valid 32-mer, the leftmost position of the one of its 17 16-mers with the smallest `mkey` (minimizer);
  `mkey` = (genome-wide count if ≥ 1024, << 32) | murmur fmix32(code): rare ones first, and different codes never tie,
  so the minimizer depends only on these 32 bases. Deduplicated and bucketed by 16-mer code (mouse 330 M entries):
  `k16m.pos` positions (u32); `k16m.bits` stores bucket sizes in unary (the j-th entry in code order is bit c + j,
  each code's entries followed by a 0); `k16m.base` stores the entry count before every 64 codes; a bucket lookup = locate the start bit via base, then
  select the 0 within 1–2 words. `k16m.heavy` stores exact counts of 16-mers occurring ≥ 1024 times. Mouse/human about 2.2 GB + 2-bit genome.
- Lookup: a read window computes its own minimizer; candidates = positions in that 16-mer's bucket minus the offset, verified by 32-base word comparison and barriers
  (N regions, contig starts). A genomic 32-mer identical to the window necessarily has the minimizer at the same offset, so the hit set is complete.
  Buckets of all windows are prefetched before use, overlapping memory latency.
- Repeat test: the smaller genome-wide count of the window's two 16-mers > 64 × max_hits (max_hits ≥ 16 is required so the threshold is ≥ 1024,
  needing only the heavy table); with hits > max_hits the whole window is dropped (no partial hits), so the result is independent of lookup order.
- The former full 16-mer index (29 GB, intersecting two 16-mer lists) and the step-8 sampled index were removed: output is identical,
  and the minimizer index is fastest (2M mouse pairs: 9.4 s; full index 13.6 s; sampled 14.7 s).
- Take the MEM of each diagonal and enumerate left/right continuations recursively from it (`Ctx::left/right`): annotated sites by XOR comparison of 16-base codes,
  4-base bucketing, pruning by continuation offsets (rf/lf); novel acceptors/donors start from the annotated end and are looked up in motif position tables keyed by 2/4/6 bases;
  novel donors/acceptors are scanned inside blocks; terminal tails ≤ 6 nt are merged into one block with a candidate count.
- Explanation limit (`--max-expl`, default 32): MEMs within gene intervals first, then by length from long to short; beyond the limit keep the best 32 by pair score
  (`mate_score`, the same STAR-like scoring as pair.rs). When the positions of contiguous full matches alone exceed the limit (processed pseudogenes,
  repeats), all of them are kept and not extended, and only non-full MEMs within gene intervals are extended: only explanations crossing annotated introns (+2) can beat them.
  Previously enumeration was in genomic coordinate order and stopped at the limit: the spliced Gapdh mate came after more than 32 pseudogene copies and was never enumerated,
  and the pair became a multimapper among pseudogenes or unmapped (WT_1: of 14,826 pairs uniquely mapped to Gapdh by STAR, the aligner's Gapdh count rose from 10,430 to 12,468).
- Tiers: exact tier first; only when there is no exact explanation (and not over the limit, not repetitive) or only fragment-chain explanations, the tolerant tier runs on the same seeds:
  one mismatch (≥ 8 exact bases on each side within the mismatched block, so site keys stay exact) and/or end clipping (each mate ≥ 32% aligned, the pair ≥ 66%, see section 4),
  keeping only the explanations with the smallest penalty (mismatch 2 points + clipped bases, within 1 point). Reads with exactly one N go straight to the tolerant tier.
  A mismatch near a read end only needs ≥ 2 exact bases after it (`MM_TAIL`; E = 8 is used only next to junctions, where a mismatch makes the site ambiguous): whether the last t bases
  are "genome + one error" (about e) or "sequence from elsewhere matching by chance" (about 4^-t), the ratio is about 4^t·e/π, so from t ≥ 2 extension wins, consistent with STAR's
  +1/−1. Clipped ends of the chosen explanation are then extended contiguously along the genome to the best +1/−1 score (`extend_ends`, STAR's extendAlign), ≤ 5 mismatches per
  mate, new mismatches recorded in `Expl::xmm`: clips forced only by the one-edit budget (a second mismatch, a mismatch next to a junction) are taken back,
  while clips on adapters, poly(A) and unannotated splicing stay because the score drops. WT_1: uniquely aligned reads with clipping 5.06 M → 3.66 M (STAR 3.57 M),
  unmapped pairs 728 k → 630 k, gene counts aligner/STAR 0.998 → 0.9999. Cache version 17.
- Tier order and passes (`map_read`): one exact pass (novel microexons of 6 nt and above are also found here); done if there is an ordinary exact explanation. Otherwise only one
  more pass: the tolerant tier, doing the microexon tier's short-key lookups on the paths that are still exact (novel exons 3–5 nt, only up to the next annotated exon start);
  results kept apart: clean single-mismatch explanation > novel microexon > clipped tolerant explanation > loose tier. WT_1 full sample 87 s (93 s with three separate passes).
  Cache version 18.
- Loose tier (off with `--no-loose`): mates with no explanation in the exact and tolerant tiers (no rerun of all reads; existing seeds reused; reads without seeds cost nothing):
  take ≤ 8 diagonals, preferring within-gene and longer seeds; on each take the best ungapped +1/−2 segment, and when there is an annotated intron near the end and the score is higher, jump to the corresponding exon
  and continue (≤ 3 times per side); ≤ 5 mismatches (STAR 10 per pair), ≥ 32% aligned, keep the best within 1 point. No novel junctions or microexons; tag `.loose`.
  STAR has no second-round alignment; its single round of scoring tolerates these mismatches (SAM 0x100 marks non-primary positions of multimappers, not a second round).
- indel (on by default, off with `--no-indel`): the one edit of the tolerant tier may also be a deletion (< 20, otherwise an intron) or an insertion (≤ 10), with ≥ 8 exact bases on each side;
  penalty 2 + 2 × length (insertions + length again), left-aligned. WT_1: unmapped pairs 1.08 M → 0.96 M, about 270 k more alignments with indels,
  junctions and microexons unchanged, time +3%. CIGAR uses I/D, NM counts indel bases, MD uses ^.
- `--var`: given bases at given positions count as matches (the match function looks up the table at a mismatch and continues).

- Variants next to junctions (measured 2026-12-28 on GEUVADIS HG00096, 75 nt pairs, against STAR at 10,442 heterozygous-looking sites; `hesjc dev
  bamcmp`): 13% of STAR's alt mates at isolated sites, 51% at sites with ≥ 3 others within a read, were lost, mostly spliced mates, so allele counts
  leaned to the reference. Three causes, three changes:
  - a junction plus a variant leaves a 75 nt mate no exact stretch of 39 nt, so no seed: a mate that the tolerant tier leaves without an explanation of
    the whole read is seeded again from every window (any exact 32 nt), and enumerated again; only those mates pay for it;
  - a mismatch < E bases from a junction whose two sites are both annotated is allowed (`near_r` / `near_l`): annotation fixes the junction, so the
    mismatch cannot move it; E exact bases are still needed on its other side (or the rest of a block ≥ ANCHOR). The 4-base site key may then hold the
    mismatch, so its 12 one-base neighbours are looked up too;
  - when the mate has no exact 32 nt anywhere at its locus, its partner places it: mate rescue through annotated introns (section 4).
  After: lost alt mates 5.9% (isolated) to 39% (≥ 3 neighbours); gene counts against STAR r 0.9821 → 0.9832 (HG00096), mouse IR2 genes 0.9947 → 0.9979,
  annotated junction reads 0.978 → 0.991; time +7%. Two variants in one 75 nt mate stay hard: the tolerant tier allows one mismatch.

## 3a. Low-memory mode (`--low-mem`)

- Motif tables: lookups are only within gene intervals [start, end], so on load only positions inside some gene interval are kept (read from the file mapping;
  the original file never enters private memory).
- Result cache (dedup) cap: the prepare stage estimates the bytes of dictionary + results; when over, it clears and marks the batch; the collect stage drops
  old results before that batch (freed on another thread), and repeated sequences are recomputed afterwards. Output unchanged.
- `--mmap`: index files are mapped directly, so several processes share the page cache.

## 3b. Coordinates and strand

- Internally always 0-based half-open: GTF 1-based closed [s, e] is read as [s-1, e); intron [e, a), e the first intron base,
  a the first base of the downstream exon. The genome is stored forward strand only; the read's reverse complement is generated during alignment; motifs are judged on forward-strand bases
  (+ strand genes GT..AG, − strand genes CT..AC in forward coordinates).
- Text output always 1-based closed: me.tsv (locus, up_exon_end, down_exon_start), reads.tsv, jI;
  BAM POS per the format spec (binary 0-based). `--var` input is 1-based. XS takes the gene strand.
- Checks: recompute NM/MD with calmd, compare POS/strand with STAR, intron end bases of SJ, bases flanking microexons,
  the three ReadsPerGene columns.

## 4. Pairing and output (pair.rs)

- Score (after STAR): aligned bases − 2 × mismatches + 2 × annotated introns − 2 × fragments + genomic span penalty
  min(0, ceil(−0.25·log2(span) − 0.5)).
- Proper pair: same contig, opposite orientation, the forward mate neither starts nor ends after the reverse mate (start and end by read extent including soft clips, so a mate whose first few
  bases are wrong and clipped does not break the pair, as STAR), span ≤ 589,824, blocks in the overlap where both are aligned identical, the pair ≥ 66% aligned
  (STAR's 66% is for the whole pair: a mate reading into the poly(A) tail can be mostly clipped, Actb); single mates and single-end reads need ≥ 66% themselves;
  when the only disagreement is an inner end < 3 nt (e.g. 1–2 nt extending into the intron by chance while the other mate splices there), clip those bases and pair.
- Read pairs without a proper pair (single mate, two discordant mates) are written as unmapped pairs (uT:A:1) and not counted, as STAR (its pairing must cover 66% of the two mates' total length);
  with `--unpaired` they are written as single alignments (no 0x2), and mates aligned alone count in ReadsPerGene. mm_AG_24M WT_1: such mates were about 3.5% of fragments (raw fq, mostly adapters).
- Keep only the best alignment per locus, report loci within 1 point of the best; NH = number of loci, > 10 counts as unmapped; MAPQ 255/3/1/0.
- Mate rescue: when a mate has no explanation, the two make no proper pair, or every proper pair clips a mate, each mate is looked for within 1 kb of
  the other's alignments: on every diagonal of a 12-mer of the window, the best +1/−2 ungapped segment continued through annotated introns (`loose_on`,
  the loose tier's step), ≥ 66% of the mate, ≤ 4 mismatches, unique in the window; the rescued alignments join the others before pairing.
- Self-check: every alignment is checked base by base against the genome; mismatches (excluding `--var` variants) beyond what the explanation allows count as violations; the violation count goes into
  the summary, and the program errors if it is nonzero.

## 5. Counting

- ReadsPerGene (STAR format): uniquely paired read pairs whose aligned blocks overlap the gene's merged exons by ≥ 1 base; the three strand columns follow STAR.
- Splice site tables and transcript quantification are not done here: they come from the `.sjc` (hesjc), on the same footing as results of other aligners.
- Microexon evidence: all explanations of the mate contain this microexon, both adjacent blocks ≥ 12 nt, no clipping, no mismatch next to it.

## 6. Pipeline (map.rs, front end in reads.rs)

Reads go in and out by one road only (reads.rs): source → paired batches → processing → sink.
- Source `source`: FASTQ (one thread per file decompressing and parsing, then one thread pairing, checking read names, truncating at `--max-pairs`) or an SRA run
  (he_sra decodes whole-blob ranges, 4 ranges at once); both output `Vec<Pair>` batches.
- Processing `Prep::batch`: trimming (6a), fastp filtering, sequence keys, in any combination, chunked over 4 own threads; keys are computed once after trimming, and a batch's
  keys are written in one buffer (two per pair, no per-read allocation).
- Sink: alignment (`hesjc align`) or FASTQ output (`hesjc fq`: text assembled in parallel, he_zip parallel compression).
All three flows are combinations of this road: SRA → `.sjc` / BAM, SRA / FASTQ → trimmed FASTQ (or unchanged FASTQ, `--no-trim --no-filter`),
FASTQ → `.sjc` / BAM. Trimmed output from SRA and FASTQ sources is byte-identical; IR2 aligned with `--sra` and from the raw FASTQ gives byte-identical gene counts, microexon table and
summary. The front end uses its own threads, not the thread pool: as pool tasks they queued behind long alignment tasks and ran almost serially (human CTRL_3 full-sample trimming
took 48 s and slowed the prepare stage; with own threads the full sample is only 3 s slower than with fastp input).

The alignment part of `hesjc align`: source → pairing stage (Prep: trimming and keys) → prepare (full-sample dictionary he_hash `ShardInterner`: lookups split by hash into 64 shards run in parallel on the thread pool; seen sequences reuse their number, new sequences are numbered by shard, and within a shard in order of first
appearance (depends only on the input, not on thread count), then handed to alignment) → alignment (he_par thread pool, one task per batch, at most 6 batches in flight) → registration (in batch order: results
stored in a shared segment appended per batch, cache records) → output tasks (one thread pool task per batch, HIGH lane, several batches at once: per-read table, pairing, BAM records,
tags and gene counts, self-check) → drain (reordered by batch sequence: write the read table, microexon statistics, push to the BAM writer thread or the sorter, return the batch token).
Coordinate sorting goes through `sorter`: fully in memory within half the memory budget; beyond that a background thread sorts and writes temp files (one segment per 4096 records, fastest
compression level, segment first keys as index, one at a time); finally the key space is cut into ranges by cumulative size, and each range in parallel reads the relevant segments from every temp file,
k-way merges, compresses, and writes in order; the result equals a full in-memory sort (WT_1 full-sample finish 34 → 22 s).
The sorted records go to the scan of the `.sjc` in memory (`hesjc_scan::SjcFeed`): the same tables as a scan of the coordinate-sorted BAM, without the BAM. The `.sjc` stores, where a scan stores its BAM's fingerprint, the fingerprint of the reads (size, first and last MB of every input), the index, the annotation and the options.
At the end of a run the wait / work time of each stage is printed (`[align] stages`): a stage that waits on neither side is the bottleneck. Output work used to run on the collect thread
serially batch by batch, and the alignment thread pool spent 106 s (WT_1 full sample) waiting for it; after that, in-batch dedup in the prepare stage + key computation outside the pool became the bottleneck.
Both fixes left output byte-identical. Then the dictionary became the bottleneck: still slow after sharding, because he_par's `claim` made callers outside the pool only wait, with the parallel tasks
queued behind long alignment tasks; letting the caller claim indices too took the dictionary from 51 → 26 s (full sample 150.6 → 85.7 s).

## 6a. Trimming (trim.rs)

Raw FASTQ is aligned directly, without running fastp first: the processing stage shortens sequences and qualities in memory (no copy, no intermediate files) before keys are computed. Rules follow fastp defaults, in the same order: poly(G) tail (1 mismatch allowed per 8 bases,
≥ 10) → paired-end overlap (with insert L < read length, R1[..L] = rc(R2[..L]); going down from L = read length, take the first with ≤ min(5, L/5) mismatches in the first 50 bases
(as fastp: mate starts have the best quality, so the 3' end of a poor-quality mate does not count; 0.1% of human CTRL_3 pairs are trimmed only by this), N counts as a match; L = read length is tried first, so polyA/polyT pairs are not trimmed) → adapter sequence (when no overlap is found, each mate separately). Adapter sequences are learned by per-position majority consensus from overlapping read-throughs in the first 50k
pairs (one each for R1 and R2, ≤ 32 nt, no kit list needed, MGI is learned too); single-end picks from common kits by
frequency. For paired-end, adapter sequence is trimmed only when ≥ 12 bases are exposed (chance 4^-12): it covers read-throughs the overlap misses (fragment < 30, adapter dimers, one mate
too poor to match); shorter tails are left to the overlap, since the last 5 bases of a read resemble the adapter by chance about 1/800 of the time (fastp trims these when it detects an adapter).
Adapters exposed by both mates at the same position (≥ 5 bases each, chance about 4^-10) are also trimmed: fragments a few bases shorter than the read length whose two mates have
too many mismatches to overlap (0.19% of the first 1 M human CTRL_3 pairs; untrimmed they become unmapped). Searching only the first 30 positions was tried: human CTRL_3 (MGI adapter, 7% read-through) got 45k more unmapped pairs from it. Single-end follows fastp (≥ 5 bases).
poly(G) is always on: fastp decides by instrument from the read name, and SRA
read names carry no instrument information. Overlap and adapter comparisons are 2-bit packed, 32 bases per comparison. `hesjc align` trims but does not filter (low-quality, N-rich mates are handled by the aligner
itself); statistics go to PREFIX.trim.csv and the fragment length distribution to PREFIX.insert.csv; `hesjc fq` writes trimmed FASTQ and, as
fastp defaults, drops read pairs with > 40% bases below Q15, N > 5, or length < 15, for use by other tools.
Pair-by-pair comparison with fastp (first 2 M pairs of WT_1): both mate lengths identical for 99.90%; the rest is mainly fastp accepting "overlaps" with a dozen
mismatches in the first 50 bases (it only breaks off comparison within the first 50 bases), and the two choosing different overlap lengths in repeats.

## 7. Determinism

Output order depends only on the input: BTreeMap, complete sort keys, smallest gene id on ties; sort ties by arrival order.

## 8. Code structure (crates/hesjc_align/src)

| File | Content |
|---|---|
| `lib.rs` | `Index` (minimizer tables or genome only), `align index` build and self-check, prefetch |
| `store.rs` | Index files loaded into huge-page memory, or mapped (`--mmap`) |
| `motif.rs` | Motif position tables; optionally only positions within gene intervals |
| `annot.rs` | GTF → genes / introns / transcripts |
| `genome.rs` | `Ref`: barriers, 32-base word comparison, variants |
| `loci.rs` | `Annot`: genes, site codes, gene bins, merged exons |
| `search.rs` | Block and explanation types, enumeration, seeds, tiers, `map_read` |
| `classify.rs` | Explanation types, mate tags, shared microexons, text formats |
| `cache.rs` | Read keys, cross-sample cache, result encoding, variant table |
| `pair.rs` | Pairing, rescue, BAM records and tags, self-check |
| `quant.rs` | Gene counts, transcript quantification |
| `bam.rs` | BAM encoding, BGZF parallel compression |
| `sorter.rs` | Coordinate sort with a memory cap |
| `trim.rs` | Trimming rules (poly(G), overlap, adapter sequence, fastp filter) and statistics |
| `reads.rs` | Reads in and out: sources (FASTQ / SRA), batch processing (trimming, filtering, keys), FASTQ output |
| `map.rs` | `hesjc align` pipeline and report files |
| `merge.rs` | Multi-sample microexon table merge |

Dependencies: besides anyhow / clap / mimalloc only hetools: thread pool he_par (`-t` sets thread count), hash tables and MD5 he_hash, gzip / BGZF he_zip, file mapping he_block::map, metadata he_yml (indexes write `meta.yml`; `meta.json` of old indexes is still readable).
