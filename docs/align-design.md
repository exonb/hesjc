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
- Repeats: a window with > 64 hits (`--max-hits`) tells nothing and is skipped; it says nothing about the rest of the read. The other windows map the read as usual,
  every tier included; an exact placement of the whole read holds all its windows, the telling ones too, so the exact placements stay complete. A mate with skipped windows only
  (`repeat_skipped`) is looked for next to the other mate (section 4). STAR does the same in its terms: seeds at ≤ 50 places anchor (winAnchorMultimapNmax), the others are only used
  next to an anchor. Before (build 2844) windows up to 2000 hits were extended one by one, and one skipped window ended the search of a read without an exact explanation.
  Against STAR on the same 0.2 M pairs, pairs only STAR places uniquely that stay unmapped here: sorted brain cells (mostly unspliced reads), 150 nt 5364 → 2480, poly(A) RNA 1865 → 1524,
  total RNA 2076 → 1256; the same place among the pairs unique in both 99.71 → 99.67 %, 99.74 → 99.73 %, 99.37 → 99.28 %; CPU time of the search −46 %, −37 %, −63 %.
  The first set single-end: 6291 → 2069. A limit of 32 gives the same within 0.1 % of the pairs, so it is not a tuned number.
- Blocks not enumerated: an exact block inside a longer exact block of another place (in read coordinates) marks a copy with a mismatch where the other has none; if that copy is
  better elsewhere in the read it has a block there that reaches past the longer one. Not applied where an annotated site lies within the read's span: the exon beyond it may hold < 32
  bases of the read and so no block of its own, and a processed pseudogene holds both (without this exception 99.73 → 99.14 % of the poly(A) pairs unique in both were at STAR's place).
- Dense seeding (a window at every base) runs only when every explanation leaves ≥ 32 bases open: it can add nothing but an exact stretch of ≥ 32. It used to run for any clipped base;
  a template-switching library (3 untemplated bases at the start of mate 2, 93 % of its mates clipped) sent 63 % of its sequences there, half of the search time. Results the same.
- CPU time of the search on the three sets, build 2844 → now: 47.1 → 14.6 s, 14.7 → 7.8 s, 23.2 → 6.7 s; at STAR's place 99.70, 99.73, 99.28 %.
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
- Tiers: exact tier first; only when there is no exact explanation (and not over the limit) or only fragment-chain explanations, the tolerant tier runs on the same seeds:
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
- Far tier (after the loose tier, same switch): a mate with a variant every < 32 nt (HLA and other divergent alleles) has no exact 32-mer, so no seed and no diagonal.
  Every 16-mer of the mate is looked up among the index minimizers (those stored at ≤ 64 places; repeats cast no vote); diagonals with ≥ 2 votes are scored as in the
  loose tier, with its limits. A random 16-mer lands on a given diagonal with odds about 1e-9, so two votes on one are not chance. The order of the tiers keeps exact
  explanations first: a mate reaches this tier only when every earlier one is empty, so it cannot take a read from a better place.
- Wide tier (last): a mate with more than 5 mismatches, or with an indel among them, on a voted diagonal: ungapped with ≤ 10 mismatches (STAR's
  outFilterMismatchNmax, per pair), or two voted diagonals ≤ 10 apart joined by one indel, placed where the prefix score on one and the suffix score on the other
  add to the most (best prefix ending / suffix starting at every read position), kept only when the indel beats the better single diagonal by more than its penalty.
  Tag `.wide`. A pair with a loose or wide mate holds ≤ 10 mismatches in total.
- Variants in clusters (measured 2026-12-28 on HG00096 with its 1000 Genomes genotypes, `hesjc dev allelecmp --truth`): at isolated and non-HLA clustered true
  heterozygous sites the alt reads equal STAR's; most of the remaining gap at clustered sites was RNA editing (sites where the DNA is reference). In HLA, true
  heterozygous sites with ≥ 3 neighbours in a read: alt reads aligner/STAR 0.768 → 0.792 (far) → 0.944 (wide and the pair budget of the rescue, section 4),
  alt share 0.450 against STAR's 0.470; the far tier costs 3% of the mapping time.
- indel (on by default, off with `--no-indel`): the one edit of the tolerant tier may also be a deletion (< 20, otherwise an intron) or an insertion (≤ 10), with ≥ 8 exact bases on each side;
  penalty 2 + 2 × length (insertions + length again), left-aligned. WT_1: unmapped pairs 1.08 M → 0.96 M, about 270 k more alignments with indels,
  junctions and microexons unchanged, time +3%. CIGAR uses I/D, NM counts indel bases, MD uses ^.
  An insertion right at an annotated intron needs no exact bases between them (`ins_r` / `ins_l`: ≥ 12 exact bases of the next exon after it;
  the annotation fixes the junction); CIGAR `kI` then `N`. A deletion there is still clipped.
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
  the other's alignments: on every diagonal of a 12-mer of the window, and on every two such diagonals ≤ 10 apart joined by one indel, the best +1/−2 segment
  continued through annotated introns (`wide_on`, the wide tier's step), ≥ 66% of the mate, unique in the window. Its mismatches are what the pair has left:
  10 minus those of the anchoring mate (STAR counts per pair). The rescued alignments join the others before pairing.
- `hesjc dev matediff` lists the mapped mates only one of two BAM files of the same reads has, by tier, mismatches, shape and whether the other mate is mapped
  there: every mate only the aligner mapped turned out to be a whole pair STAR never saw (fastp had dropped it, section 6a).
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
By default it carries the allele table and links against the genome of the index (HG00096, 26 M pairs: 33 MB without, 40.5 MB with; the BAM is 5.9 GB). The places of
multi-mapped reads (`--set multi=true`) are not kept by default: they fix only which copy of identical genes gets a read (PAR X/Y, rDNA, segmental duplicates;
genes discordant with STAR 514 → 228) for a file a third larger, and a run of one aligner already places them the same way in every sample.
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
read names carry no instrument information. Overlap and adapter comparisons are 2-bit packed, 32 bases per comparison. After trimming, pairs are dropped as fastp's
defaults drop them: a mate with > 40% bases below Q15, N > 5, or length < 15 (`--no-filter` maps them). The aligner once mapped these itself, but a STAR run
on fastp output never sees them, and on HG00096 (from the raw `.sra`) they were 1.16 M of 27.26 M pairs, 1.5 M more mapped mates than STAR, nearly all
whole pairs; with the filter the kept pairs are 26,098,543 against fastp's 26,097,499, mapped mates 51.45 M against STAR's 51.66 M, and the gene counts are
those of a run on fastp's FASTQ. Statistics go to PREFIX.trim.csv and the fragment length distribution to PREFIX.insert.csv; `hesjc fq` writes trimmed and
filtered FASTQ for use by other tools.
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

## 9. Single-cell libraries (`--solo`, solo.rs)

10x 3' only (10xv3, 10xv2). Read 1 (barcode, UMI) becomes a block of tags of fixed length at the end of the read's record; read 2, without the
template switch oligo and the poly(A) tail, is mapped as a single-end read. When the sorted records leave the sort all barcodes have been counted, so
barcodes and UMIs are corrected there (`solo.rs`: `settle`, `resolve`) and the records go on to the scan (`.ssjc`) and, with `--bam coord`, to the BAM.

- Rules as STARsolo's `1MM_multi_Nbase_pseudocounts`, `1MM_CR`, `MultiGeneUMI_CR`.
- A read with several places counts when only one gene lies under them (MAPQ 255, that place its primary): mitochondrial genes have nuclear copies.
- No read is dropped by the fastp filters; the result memo is capped at 12 GB by default.
- `--no-trim` leaves oligo and tail on (Cell Ranger cuts both from version 4 on, STARsolo with `--clipAdapterType CellRanger4`).
- Cells are called by `count cells` (EmptyDrops_CR, `genecount/calling.rs`), not here.

Checked on one 10x v3 nuclei sample (26.7 M reads) against STARsolo (GeneFull, no trimming, same annotation), its 1562 nuclei after QC:

| | trimmed | `--no-trim` |
|---|---|---|
| UMIs per nucleus: r, median ratio | 0.99996, 1.043 | 0.99995, 1.005 |
| genes within 10 % | 81 % | 92 % |
| nuclei called (of the 1562) | 2000 (1561) | 1941 |

The genes left apart, read by read: reads of the oligo and poly(A) alone, which STAR places on genomic A runs (Gm57285, 24,000 UMIs); pieces of
ribosomal RNA on one or another partial copy; genes that overlap on a strand, where `count cells` takes the one with an exon under the molecule and
STARsolo counts none. The BAM (`--bam coord`) scanned by `scan cells` gives the same matrix. Not checked: 10xv2.

## 10. Long reads (`--long`, long/)

Reads -> inserts (ltrim.rs) -> anchors and chains (chain.rs) -> base-level alignment of every good chain (fill.rs) -> the best place ->
new introns judged by all reads (found.rs) -> second pass -> records.

- **Anchors**: every 16-mer of the read is looked up in the minimizer index. At 6.5 % errors that is one anchor per ~27 bases.
- **Places**: the 8 best chains are aligned base by base; more, up to 64 for a short read, only while the read has no second place as good, or
  none that fits as well as errors allow. The score of a chain is a poor guide for a short read, where an anchor or two make a third
  of it. When chains about as good are left out, the read counts as having several places.
- **Junctions**: the piece between two anchors is aligned from both sides and split where the sum, with the cost of the sites, is best. For
  every split the best site and the best known one are kept on either side, since what a site is worth depends on the other. Known
  sites are free. A new intron pays for its motif and for the room it was found in (log2), since a short piece of a read is found
  somewhere in a long stretch by chance.
- **Ends**: the outer anchors give back up to 10 bases before the ends are extended, as an anchor may run a base or two past an exon by
  chance and hide the site; the extension goes on through known introns.
- **Short exons** without an anchor: the annotated ones in between are tried, then new ones whose first and last 8 bases are in the read,
  between sites that are known or have the common motif, in introns up to 20 kb.
- **Two passes**: one read cannot tell a new intron from a chance hit, many can. The first pass is to see all there may be, so a site near
  an annotated one is cheap: a true one 3 bases off gains a read no more than an indel costs. An intron is accepted with two reads that
  are no copies of each other (other ends), have one place and are good on either side up to the next new intron, with a GT-AG,
  GC-AG or AT-AC motif and 5 % of the reads of any intron with both ends within 30 bases. The second pass knows the accepted
  ones and is strict on the others: the room is the intron's length, and a new intron with both ends within 100 bases of a known one of 20
  reads or more is taken for that one with an error (with 30 bases, the reads went to the next motif, 31 to 60 bases off). Aligned again is
  every insert with an intron not accepted, or whose place, or next best place, is near an accepted one: a read of a gene may lie on its
  processed copy as long as the introns are not known. The price: a true new site next to a strong one with less than 5 % of its reads is
  given to the strong one. Annotated introns, and new pairings of annotated sites of a gene, are exempt.
- **Samples together** (`--samples`): the 5 % are judged by the reads of all samples, once. Judged by sample, 52 of 380 weak introns with
  the depth to tell were gone from some of 4 samples and kept in others, a donor of *Tnnt2* among them; judged together, 3 of 417.
- **Short gaps**: a new intron below 50 bases is written as a deletion.
- **Processed copies**: a place with an annotated intron has 8 points (1.5 differing bases) over one without. Before that,
  a gene and its intronless copy tied, and the reads of many ribosomal protein genes had no unique place.

Measured on SRR30424918 (mouse heart, cDNA-PCR, 3.18 M inserts), 18 threads, annotation Ensembl 116:

| | hesjc | minimap2 `-ax splice --junc-bed` |
|---|---|---|
| annotated junction reads | 4,151,512 | 3,759,598 |
| left-out introns: reads found | 98.5 % | 94.4 % |
| left-out introns: introns found | 92.6 % | 92.9 % |
| junction reads not annotated | 0.93 % | 1.10 % |
| both ends within 30 bases of annotated sites | 5,385 | 3,761 |
| one end within 30 bases, the other far | 2,255 | 1,284 |
| beside a strong intron, the other end 31-60 bases off | 3,004 | 1,302 |
| not annotated, with 3 or more short reads | 5,457 | 5,783 |
| neither annotated nor in short reads (>= 3) | 33,564 | 35,844 |

Our column is this sample judged with the 3 others of its study; the rows of left-out introns are the sample alone. For those a random 5 % of the
introns are left out of the annotation of both programs. Counted are the 4,529 that have 3 or more short reads of the same hearts and that both
programs see with the full annotation; the reads are the lesser of the two full runs. The programs find as many introns; ours gives them more of
their reads. Of all 12,148 left-out introns with 3 short reads or more, ours finds 35.6 % and minimap2 34.8 %: the depth of the long reads
decides (39.2 % and 37.5 % with the full annotation). More samples together accept more introns (2 good reads are enough beyond 30 bases of a strong
one), so the share not annotated is 0.85 % for the sample alone and 0.93 % with the others. The sample alone takes 100 s
(18 threads, BAM and `.lsjc`).

Half of the time of the first pass was the alignment kernel, cell by cell; it and the search for the best split now do 8 cells at once
(AVX2, else as before), with the same result in every cell: 162 s became 100 s. Lookup and chaining were tried as a he_gpu kernel and taken out. Its
chains were right (16,000 reads compared one by one), but an RTX 3060 took about 90 us a read, the pool of 18 threads 5 to 6 us: each
anchor looks back at 64 others, one read of memory after the other, and a group of 64 reads waits for its slowest. A read in repeats
(35 ms on the CPU, the mean 0.2 ms) held the device past the 2 s after which Windows resets the driver.

The aligner leans on the annotation, and gives weak new sites to strong ones: both favour annotated structures. What is claimed of new or weak
sites should hold with a second aligner. Tested on Nanopore cDNA-PCR of mouse hearts only: no PacBio, no direct RNA, no other species.

The mapped share of a library is not the aligner's alone: in the 4 samples 1.4 to 10.1 % of the inserts are a piece of the 28S rRNA (its 5' end),
hardly any of which maps, and 44 to 63 % are below 200 bases. Above 200 bases over 99.8 % map in each.
