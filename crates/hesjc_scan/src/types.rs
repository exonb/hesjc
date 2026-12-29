//! Every data structure of a scan: its options, the working state of the scan workers (alignments
//! waiting for their mate, the count maps of a batch), what they hand the assembler and of the allele counting. The other
//! modules are functions over these and the tables of `hesjc_sjc`.
use he_hash::{AHashMap, AHashSet};
use hesjc_sjc::{AlleleSpec, BcIds, BcList, CellSite, ExKey, Indel, LKey, Link, ScanStats, Site, SpKey, Tab, TabBuilder, ReadTally};
use he_par::{Group, Ordered};
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

/// positions of an allele counting page
pub const PAGE: usize = 1024;

/// what the allele counting of a scan gives: the allele table with its rules, the links, the counts by cell
pub type AlleleOut = ((AlleleSpec, Tab<Site>), Option<Tab<Link>>, Option<Tab<CellSite>>);

/// Counts of the cells in a page, sparse: (`barcode << 16 | offset in the page << 3 | kind`, count). Kind 0: the depth in reference
/// bases changes here by the count (a run of them is +1 at its start, -1 after its end, so a read is a few entries, not one a
/// base); 1 + b: reads with base b, not that of the reference.
pub type CellCounts = Vec<(u64, i32)>;

/// the allele counts of `PAGE` positions
pub type Page = Box<[[u32; 4]; PAGE]>;

/// Scan options of the allele table.
#[derive(Clone, Debug, PartialEq)]
pub struct SnpOpts {
    /// reference fasta (with its .fai) of the alignments
    pub fasta: PathBuf,
    pub min_q: u8,
    pub trim: u8,
    /// alt bases (all non-reference bases of the position) for a site to be kept
    pub min_alt: u32,
    /// also keep the allele links of the mate-level patterns (`link.rs`)
    pub links: bool,
}

/// The reference of the scan, base codes 0..3 (A C G T) and 4 (other), one sequence per BAM reference (empty when the fasta does
/// not have it).
pub struct Genome {
    pub seqs: Vec<Vec<u8>>,
    pub spec: AlleleSpec,
    /// keep the allele links (`SnpOpts::links`)
    pub links: bool,
}

/// What a worker counted in one batch.
pub struct BatchCounts {
    pub seq: u64,
    /// where the batch starts (as `Part::bound`)
    pub first: Option<(u32, u32)>,
    pub pages: Vec<(u64, Page)>,
    pub cells: Vec<(u64, CellCounts)>,
    pub bases: u64,
    pub mismatches: u64,
    /// allele links of the batch: (reference, position, base, index into `lkeys`)
    pub links: Vec<(u32, u32, u8, u32)>,
    pub lkeys: Vec<LKey>,
}

/// The counting side of a scan worker.
pub struct AlLocal {
    pub g: Arc<Genome>,
    /// pages of the batch and their place in `pv`
    pub pages: AHashMap<u64, usize>,
    pub pv: Vec<(u64, Page)>,
    /// a barcode scan: the counts by cell too
    pub cells: Option<CellObs>,
    pub bases: u64,
    pub mismatches: u64,
    pub links: Vec<(u32, u32, u8, u32)>,
    pub lkeys: Vec<LKey>,
    pub obs: Vec<(u32, u8)>,
}

/// The bases of a batch by cell: (page, entry of `CellCounts`), and the read being counted: its reference and barcode, the run of
/// reference bases it is in.
#[derive(Default)]
pub struct CellObs {
    pub v: Vec<(u64, (u64, i32))>,
    pub ref_id: u32,
    pub bc: u32,
    pub run: (u32, u32),
}

/// A page that may still get reads: its counts (none: only links so far), the links on it (position, base, key), the counts by cell
/// (`packed` of them summed).
#[derive(Default)]
pub struct OpenPage {
    pub n: Option<Page>,
    pub links: Vec<(u32, u8, Arc<LKey>)>,
    pub cells: CellCounts,
    pub packed: usize,
}

/// The rows of closed pages, in table order.
#[derive(Default)]
pub struct AlRows {
    pub sites: Vec<(Site, u32)>,
    pub links: Vec<(Link, u32)>,
    pub cells: Vec<(CellSite, u32)>,
}

/// The allele tables being built. `held`: rows not added yet; what closes at once seldom fills a block, so they are gathered until
/// several blocks can be encoded side by side.
#[derive(Default)]
pub struct AlTabs {
    pub held: AlRows,
    pub sites: TabBuilder<Site>,
    pub links: TabBuilder<Link>,
    pub cells: TabBuilder<CellSite>,
}

/// Adds the batches in file order; the pages they have passed go to tasks, whose rows are added to the tables in their order.
pub struct Merger {
    pub g: Arc<Genome>,
    pub group: Group,
    pub tabs: Ordered<AlTabs, AlRows>,
    pub open: BTreeMap<u64, OpenPage>,
    pub last: (u32, u32),
    /// closings so far
    pub n: u64,
    pub bases: u64,
    pub mismatches: u64,
}

#[derive(Clone, Debug)]
pub struct ScanOpts {
    /// merge overlapping clean mate pairs into fragments
    pub mate_merge: bool,
    /// also record the pair section (`fpair` / `fpair_ex`: every clean pair on one reference that is not merged, once; needs
    /// `mate_merge`). Holds every mate until its partner comes: more memory than a scan without
    pub pairs: bool,
    /// bulk short reads: also record the multi-set table (`MULTI`: every distinct set of places of the multi-mapped reads, with
    /// its read count; the gene EM then splits each read over its own places). Off by default: a larger file for little gain
    pub multi: bool,
    /// long reads (`.lsjc`): `NH` may be missing (then a read is multi-mapped at MAPQ 0), the transcript's strand is in `ts`, no
    /// secondary alignment is kept, a molecule is the read that shows the most of it
    pub long: bool,
    /// decompressed bytes of a batch of records (8 MiB; small ones in tests make many batches)
    pub batch_bytes: usize,
    /// single-cell / spatial: keep the barcode of every read (`.ssjc`); None = bulk
    pub bc: Option<BcOpts>,
    /// with `bc`: the barcodes to keep; the others count as no barcode
    pub bc_list: Option<Arc<BcList>>,
    /// count the alleles against this reference (`allele.rs`); None = no allele table. Not part of `fp`: the table's own rules are
    /// stored with it (`AlleleSpec::same_rules`)
    pub snp: Option<SnpOpts>,
}

/// Barcode scan options.
#[derive(Clone, Debug)]
pub struct BcOpts {
    /// BAM tag with the cell / spot barcode (STARsolo `CB`)
    pub tag: [u8; 2],
    /// BAM tag with the UMI (`UB`); None = no UMI
    pub umi_tag: Option<[u8; 2]>,
    /// count a molecule (same barcode, UMI, alignment) once; needs `umi_tag`
    pub umi_dedup: bool,
}

/// Blocks an alignment holds without a heap allocation (nearly every short read).
pub const BLOCKS_INLINE: usize = 4;

/// The aligned blocks of an alignment, sorted, 0-based half-open: up to `BLOCKS_INLINE` in the value itself, so a record costs no
/// allocation; a longer chain spills to the heap. Read as a slice.
#[derive(Clone, Debug)]
pub enum Blocks {
    Inline(u8, [(u32, u32); BLOCKS_INLINE]),
    Heap(Vec<(u32, u32)>),
}

impl Default for Blocks {
    fn default() -> Self {
        Blocks::Inline(0, [(0, 0); BLOCKS_INLINE])
    }
}

impl Blocks {
    pub fn with_capacity(n: usize) -> Blocks {
        if n <= BLOCKS_INLINE {
            Blocks::default()
        } else {
            Blocks::Heap(Vec::with_capacity(n))
        }
    }
    pub fn push(&mut self, x: (u32, u32)) {
        match self {
            Blocks::Inline(n, a) if (*n as usize) < BLOCKS_INLINE => {
                a[*n as usize] = x;
                *n += 1;
            }
            Blocks::Inline(_, a) => {
                let mut v = Vec::with_capacity(2 * BLOCKS_INLINE);
                v.extend_from_slice(a);
                v.push(x);
                *self = Blocks::Heap(v);
            }
            Blocks::Heap(v) => v.push(x),
        }
    }
}

impl From<&[(u32, u32)]> for Blocks {
    fn from(s: &[(u32, u32)]) -> Blocks {
        if s.len() <= BLOCKS_INLINE {
            let mut a = [(0, 0); BLOCKS_INLINE];
            a[..s.len()].copy_from_slice(s);
            Blocks::Inline(s.len() as u8, a)
        } else {
            Blocks::Heap(s.to_vec())
        }
    }
}

impl std::ops::Deref for Blocks {
    type Target = [(u32, u32)];
    fn deref(&self) -> &[(u32, u32)] {
        match self {
            Blocks::Inline(n, a) => &a[..*n as usize],
            Blocks::Heap(v) => v,
        }
    }
}

impl std::ops::DerefMut for Blocks {
    fn deref_mut(&mut self) -> &mut [(u32, u32)] {
        match self {
            Blocks::Inline(n, a) => &mut a[..*n as usize],
            Blocks::Heap(v) => v,
        }
    }
}

/// Aligned part of one mate waiting for (or left without) its partner.
#[derive(Clone, Debug)]
pub struct Frag {
    pub ref_id: u32,
    pub ori: u8,
    pub xs: u8,
    pub flags: u8,
    /// `pair::*` bits
    pub pair: u8,
    /// `qual::*` marks
    pub qual: u8,
    pub clip: u16,
    /// clipped bases before the alignment; `tail::*` bits (`SpKey`)
    pub lclip: u16,
    pub tail: u8,
    pub blocks: Blocks,
    /// barcode id (`BcIds`), 0 = none
    pub bc: u32,
    /// the read's insertions / deletions (`format::Indel`; None without any, and on merged fragments)
    pub ind: Option<Box<Indel>>,
}

/// A mate pair as both mates name it: (hash of the read name, reference, left mate's start, right mate's start). The left mate
/// holds itself under it, the right one looks it up from its own start and its mate's.
pub type MateKey = (u64, u32, u32, u32);

/// The mates of one batch left without their partner, for one pairer (the names hashed to it): `rights` may find their partner
/// among the held mates of earlier batches, `held` wait for a partner in a later batch. Every batch sends one to every pairer
/// (empty too), so that a pairer takes the batches in file order. `start`: where the batch starts (a held mate whose partner's
/// position, in its key, lies before it will not meet it).
pub struct Loose {
    pub seq: u64,
    pub start: (u32, u32),
    pub rights: Vec<(MateKey, Frag)>,
    pub held: Vec<(MateKey, Frag)>,
    /// the batch's reads with a UMI, by molecule (`MolKey`), in file order
    pub mols: Vec<(MolKey, Frag)>,
}

/// A molecule: a hash of (barcode, UMI, reference, strand; of long reads without the strand: either end is sequenced first).
pub type MolKey = u64;

/// A molecule being gathered: the union of its reads so far (a pair pattern; of long reads the fullest one) and its end.
pub struct Mol {
    pub f: Frag,
    pub end: u32,
}

/// The count maps of one batch (or of what a pairer resolved in it): mate level, merged fragments, unmerged pairs.
#[derive(Default)]
pub struct Tables {
    pub sp: AHashMap<SpKey, u32>,
    pub ex: AHashMap<ExKey, u32>,
    pub fsp: AHashMap<SpKey, u32>,
    pub fex: AHashMap<ExKey, u32>,
    pub fpr: AHashMap<SpKey, u32>,
    pub fpx: AHashMap<ExKey, u32>,
}

/// Counted patterns in canonical order, one vector per table (`Tables`' order).
#[derive(Default, Clone)]
pub struct Counts {
    pub sp: Vec<(SpKey, u32)>,
    pub ex: Vec<(ExKey, u32)>,
    pub fsp: Vec<(SpKey, u32)>,
    pub fex: Vec<(ExKey, u32)>,
    pub fpr: Vec<(SpKey, u32)>,
    pub fpx: Vec<(ExKey, u32)>,
}

/// What batch `seq` adds to the tables, for the assembler: from a scan worker (`bound` = the start of the batch's first record) or
/// from a pairer (`bound` = the first start among the mates it still holds; None = none).
pub struct Part {
    pub seq: u64,
    pub pairer: bool,
    pub bound: Option<(u32, u32)>,
    pub counts: Counts,
}

/// The six tables of a scan, in `Tables`' order.
pub type ScanTabs = (Tab<SpKey>, Tab<ExKey>, Tab<SpKey>, Tab<ExKey>, Tab<SpKey>, Tab<ExKey>);

/// The working state of a batch (`Work::Run` of the scan; kept for the next batch, its maps keep their room).
#[derive(Default)]
pub struct Local {
    /// (reference, position) of the batch's first record
    pub first: Option<(i32, i32)>,
    pub span: hesjc_bam::order::Span,
    pub stats: ScanStats,
    pub t: Tables,
    pub cig: Vec<(u8, u32)>,
    pub blocks: Vec<(u32, u32)>,
    /// per junction of the record: (left, right, before) of `format::Indel`
    pub cuts: Vec<(u16, u16, i16)>,
    /// mates of clean pairs waiting for their partner inside the current batch (without `pairs`: overlapping pairs only)
    pub pending: AHashMap<MateKey, Frag>,
    /// mates of the current batch whose partner may wait in an earlier batch (sent to the pairers at the end of the batch)
    pub unresolved: Vec<(MateKey, Frag)>,
    /// barcode scan: the shared ids, this worker's lookups, molecules seen in the current batch (it holds whole places)
    pub ids: Option<Arc<BcIds>>,
    pub bc_cache: AHashMap<Vec<u8>, u32>,
    pub seen: AHashSet<u64>,
    /// barcode scan with UMIs: the batch's reads by molecule, duplicates left out
    pub mols: Vec<(MolKey, Frag)>,
    /// allele counts of the current batch
    pub al: Option<AlLocal>,
    /// the batch's multi-mapped records (`Mode::multi`)
    pub multi: Vec<MRec>,
    pub n_umi_dup: u64,
    pub n_no_bc: u64,
    pub n_off_list: u64,
    pub mode: Mode,
}

/// A pairer: the loose mates of the read names hashed to it, the batches taken in file order (`pair::pair_batch`).
pub struct Pairer {
    pub t: Tables,
    pub st: ScanStats,
    pub held: AHashMap<MateKey, Frag>,
    /// the starts of the held mates (a multiset), and the held mates by their partner's position
    pub starts: BTreeMap<(u32, u32), u32>,
    pub due: BTreeSet<((u32, u32), MateKey)>,
    /// the molecules that may still get reads
    pub mols: AHashMap<MolKey, Mol>,
    /// the batch after the last one taken
    pub next: u64,
    /// its place among the pairers, and their number (the numbers of its parts at the assembler)
    pub k: usize,
    pub np: usize,
    /// loose mates taken
    pub n: usize,
    pub mode: Mode,
    pub asm: AsmStage,
}

/// The assembler: the parts of every batch in file order (part `seq * (npair + 1)` its batch task's, `+ 1 + k` pairer k's);
/// settles the segments every batch passed (`tables::assemble`).
pub struct Assembler {
    /// the counts not settled yet
    pub runs: Vec<Arc<Counts>>,
    /// the parts of the batch being gathered
    pub cur: Vec<Part>,
    /// segments handed out
    pub nseg: u64,
    /// the first start the pairers held after the previous batch; the bound settled so far
    pub held: Option<(u32, u32)>,
    pub done: Option<(u32, u32)>,
    pub npair: usize,
    pub group: Group,
    pub appenders: Appenders,
}

/// The appender of one table: its merged segments added in their order.
pub type TabStage<K> = Ordered<(TabBuilder<K>, ReadTally), (Vec<(K, u32)>, ReadTally)>;

/// The appenders of the six tables (`Tables`' order): each its own stage, so the tables grow side by side.
#[derive(Clone)]
pub struct Appenders {
    pub sp: TabStage<SpKey>,
    pub ex: TabStage<ExKey>,
    pub fsp: TabStage<SpKey>,
    pub fex: TabStage<ExKey>,
    pub fpr: TabStage<SpKey>,
    pub fpx: TabStage<ExKey>,
}

pub type PairStage = Ordered<Pairer, Loose>;
pub type AsmStage = Ordered<Assembler, Part>;
pub type AlStage = Ordered<Merger, BatchCounts>;

/// What a batch hands on once its records are worked (`Work::Out` of the scan): where it starts (as `Part::bound`), its counts,
/// its loose mates for each pairer (`Loose::rights`, `Loose::held`), its allele counts, its tallies.
pub struct BatchOut {
    pub bound: Option<(u32, u32)>,
    pub span: hesjc_bam::order::Span,
    pub counts: Counts,
    pub loose: Vec<(Vec<(MateKey, Frag)>, Vec<(MateKey, Frag)>, Vec<(MolKey, Frag)>)>,
    pub al: Option<BatchCounts>,
    pub multi: Vec<MRec>,
    pub stats: ScanStats,
    pub n_umi_dup: u64,
    pub n_no_bc: u64,
    pub n_off_list: u64,
}

/// What every task of a scan shares.
pub struct ScanCtx {
    pub opts: ScanOpts,
    pub mode: Mode,
    pub ids: Option<Arc<BcIds>>,
    pub genome: Option<Arc<Genome>>,
    /// the working states of the batches not running now
    pub locals: Mutex<Vec<Local>>,
    /// the tallies of the batches committed: records and outcomes, UMI duplicates, reads without a barcode, off the list
    pub totals: Mutex<(ScanStats, u64, u64, u64)>,
    /// the places of every batch, by its number: the file must be sorted
    pub spans: Mutex<Vec<(u64, hesjc_bam::order::Span)>>,
    pub pairers: Vec<PairStage>,
    pub asm: AsmStage,
    pub alleles: Option<AlStage>,
    /// the multi-mapped records of the batches committed (`Mode::multi`)
    pub multi: Mutex<Vec<MRec>>,
    pub err: Mutex<Option<anyhow::Error>>,
}

/// What pair resolution records
#[derive(Clone, Copy, Default)]
pub struct Mode {
    /// the pair section too (`ScanOpts::pairs`)
    pub pairs: bool,
    /// the pair section alone (`bam__pairs`): no mate or fragment patterns
    pub only_pairs: bool,
    /// long reads (`ScanOpts::long`)
    pub long: bool,
    /// the places of the multi-mapped reads (`Sjc::multi`): bulk short-read scans of the read tables
    pub multi: bool,
}

/// A multi-mapped record: (read name hash, reference, place key (the left mate's start), mate 0 / 1, orientation, blocks)
pub type MRec = (u64, u32, u32, u8, u8, Vec<(u32, u32)>);

#[derive(Default)]
pub struct Tally {
    pub bases: u64,
    pub mism: u64,
    pub reads: u64,
    pub used: u64,
    pub far: u64,
    /// sites with alt reads >= 1, 2, 3; >= 2 and alt share >= 0.1; depth >= 10 and alt share >= 0.2
    pub sites: [u64; 5],
    /// varint bytes of (delta pos, ref, A, C, G, T) for the sites of each of the first three classes
    pub bytes: [u64; 3],
    pub last: [(i32, u64); 3],
    /// allele share of the top alt allele at depth >= 20, alt >= 3, bins of 0.05
    pub af: [u64; 21],
}

/// Tests (`testbam.rs`): one alignment of a BAM written from scratch.
#[cfg(test)]
/// (name, flag (name, flag, ref, pos, cigar as (op, len), mate ref, mate pos, NH)
pub struct Aln {
    pub name: String,
    pub flag: u16,
    pub ref_id: i32,
    pub pos: i32,
    pub cigar: Vec<(u8, u32)>,
    pub mref: i32,
    pub mpos: i32,
    pub nh: u8,
}

/// A scan under way: its stages, waiting for the records of one coordinate-sorted stream (a BAM, or an aligner's output fed in
/// memory: `SjcFeed`)
pub struct Live {
    pub ctx: Arc<ScanCtx>,
    pub group: he_par::Group,
    pub apps: Appenders,
    pub refs: Vec<(String, u32)>,
    pub sample: String,
    /// seconds the reference took (allele scans), the start of the stream
    pub t_ref: f64,
    pub t1: std::time::Instant,
}

/// The `.sjc` of records made in memory: an aligner hands its coordinate-sorted records in order (`push`), and the scan works them
/// as it would the batches of a BAM; `finish` gives the sample's tables. Same tables as a scan of the BAM of those records.
pub struct SjcFeed {
    pub(crate) live: Live,
    pub(crate) feed: hesjc_bam::Feed<ScanCtx>,
}
