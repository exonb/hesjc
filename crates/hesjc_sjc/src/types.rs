//! Every data structure of a `.sjc`. The other modules of this crate define none: they are functions
//! from these structures to these structures (decode / encode a block, select patterns, read / write the file).
//!
//! A sample is a set of tables of one kind each, all `Tab<K>`: blocks of at most `K::BLOCK` records of one reference, sorted,
//! each block encoded on its own (`K::put_block`); the same bytes in memory and in the file.
//!   * `splice` / `exon`   (`SpKey` / `ExKey`): mate level, every kept alignment (no unspliced secondary alignment), tagged with
//!     `flags`; the two mates of a merged pair carry flags::MERGED
//!   * `fsplice` / `fexon` : merged overlapping mate pairs (fragment level, `clip == MERGED_CLIP`)
//!   * `fpair` / `fpair_ex`: the optional pair section: every clean mate pair on one reference that is not merged, once, as the
//!     union of both mates' blocks (`clip == MERGED_CLIP`)
//!     In a barcode file with UMIs the pair section holds the molecules instead, each once (`Sjc::molecules`)
//!   * `alleles` (`Site`) and `links` (`Link`): the optional allele counts and allele links of a `snp_fasta` scan;
//!     in a barcode file the links carry their barcode, and `cell_alleles` (`CellSite`) has the counts of every cell
//!
//! Every kind of library is this one structure: `.sjc` (short reads), `.ssjc` (`bc`: cells or spots), `.lsjc` (`long`; with or
//! without `bc`). They differ in how the scan reads the BAM tags, not in what is stored; a reader of the tables reads them all.
use std::fs::File;
use std::marker::PhantomData;
use std::sync::Arc;

// ------------------------------------------------------------------------------------------------------------------------------
// constants of the records
// ------------------------------------------------------------------------------------------------------------------------------

/// `clip` value marking a merged mate pair or a pair of the pair section (read-length filters do not apply)
pub const MERGED_CLIP: u16 = u16::MAX;

/// Alignment flags kept per pattern.
pub mod flags {
    /// CIGAR contains I or D
    pub const INDEL: u8 = 1;
    /// NH != 1 (or no NH tag; of long reads without the tag: MAPQ 0)
    pub const MULTI: u8 = 2;
    /// paired read without the proper-pair flag
    pub const NONPROPER: u8 = 4;
    /// this mate is part of a merged fragment stored in the fragment tables
    pub const MERGED: u8 = 8;
    /// a spliced secondary alignment (unspliced ones are not kept)
    pub const SECONDARY: u8 = 16;
    pub const SUPPL: u8 = 32;
    /// soft / hard clipped
    pub const CLIPPED: u8 = 64;
    /// EPBAM pair rules (EventPointer readGapPair). On a mate: the pair is inconsistent (the mates contradict each
    /// other) or both mates carry >= 2 junctions without being merged; a policy rejects such mates only when `allow`
    /// contains this bit. On a merged fragment: both mates carry >= 2 junctions, EPBAM ignores the introns of the pair
    /// (the exonic part still counts). Every other policy ignores the bit.
    pub const INCONS: u8 = 128;
}

/// Paired-end facts of a mate that the other fields do not carry (`pair` byte of the keys). Files scanned before the byte
/// existed read as 0 and `Sjc::pair_info` is false; a policy that denies pair bits then cannot apply them.
pub mod pair {
    /// the mate is unmapped (featureCounts `-B` drops such reads)
    pub const MATE_UNMAPPED: u8 = 1;
    /// the mate is mapped to another reference sequence (featureCounts `-C` drops such reads)
    pub const MATE_OTHER_REF: u8 = 2;
}

/// Quality marks of an alignment (`qual` byte of the keys): the BAM's duplicate and QC-fail flags, and its mapping quality as
/// three thresholds (a lower MAPQ carries every mark above it, so `qual_deny` with `MAPQ_LT10` drops MAPQ < 10). MAPQ 255
/// (unavailable; STAR's unique reads) carries none. On a merged fragment or a pair: the marks of either mate. On disk the byte
/// shares the dictionary byte of `pair` (bits 2-6), so files scanned before it existed (v8) read as 0 and `Sjc::qual_info` is
/// false; a policy that denies quality marks then cannot apply them.
pub mod qual {
    /// BAM flag 0x400 (marked by Picard / samtools markdup)
    pub const DUP: u8 = 1;
    /// BAM flag 0x200
    pub const QCFAIL: u8 = 2;
    pub const MAPQ_LT30: u8 = 4;
    pub const MAPQ_LT10: u8 = 8;
    pub const MAPQ_LT1: u8 = 16;
    /// where the marks sit in the dictionary byte they share with `pair`
    pub(crate) const SHIFT: u32 = 2;

    /// The MAPQ marks of a mapping quality.
    pub fn of_mapq(q: u8) -> u8 {
        match q {
            255 | 30.. => 0,
            10..=29 => MAPQ_LT30,
            1..=9 => MAPQ_LT30 | MAPQ_LT10,
            0 => MAPQ_LT30 | MAPQ_LT10 | MAPQ_LT1,
        }
    }
    /// `pair` and `qual` as one byte (block dictionaries, links)
    pub(crate) fn pack(pair: u8, qual: u8) -> u8 {
        pair | qual << SHIFT
    }
    /// (pair, qual) of a packed byte
    pub(crate) fn unpack(b: u8) -> (u8, u8) {
        (b & ((1 << SHIFT) - 1), b >> SHIFT)
    }
}

/// Which side a clip is on and what it holds (`lclip`, `tail` of the keys; meaningful with `Sjc::clip_info`). Read on the reference:
/// the poly(A) tail of a '+' transcript follows the alignment as A, that of a '-' one precedes it as T, whichever mate it is.
pub mod tail {
    /// the soft clip after the last aligned base is a run of A
    pub const A_RIGHT: u8 = 1;
    /// the soft clip before the first aligned base is a run of T
    pub const T_LEFT: u8 = 2;
}

/// Index into `ScanStats::outcomes`; the first nine entries mirror rMATS' read outcomes and are computed for every record with
/// the rMATS decision order (reporting only, nothing is dropped except unmapped records and unusable CIGARs).
pub mod outcome {
    pub const USED: usize = 0;
    pub const NOT_PAIRED: usize = 1;
    pub const NOT_NH_1: usize = 2;
    pub const NOT_EXPECTED_CIGAR: usize = 3;
    pub const NOT_EXPECTED_READ_LENGTH: usize = 4;
    pub const NOT_EXPECTED_STRAND: usize = 5;
    pub const EXON_NOT_MATCHED: usize = 6;
    pub const JUNCTION_NOT_MATCHED: usize = 7;
    pub const CLIPPED: usize = 8;
    pub const UNMAPPED: usize = 9;
    pub const MATE_MERGED: usize = 10;
    pub const INDEL: usize = 11;
    pub const SECONDARY: usize = 12;
    pub const SUPPL: usize = 13;
    pub const N: usize = 14;
    pub const NAMES: [&str; N] = [
        "USED",
        "NOT_PAIRED",
        "NOT_NH_1",
        "NOT_EXPECTED_CIGAR",
        "NOT_EXPECTED_READ_LENGTH",
        "NOT_EXPECTED_STRAND",
        "EXON_NOT_MATCHED_TO_ANNOTATION",
        "JUNCTION_NOT_MATCHED_TO_ANNOTATION",
        "CLIPPED",
        "UNMAPPED",
        "MATE_PAIRS_MERGED",
        "WITH_INDEL",
        "SECONDARY",
        "SUPPLEMENTARY",
    ];
}

// ------------------------------------------------------------------------------------------------------------------------------
// records
// ------------------------------------------------------------------------------------------------------------------------------

/// What the blocks of an alignment with an insertion or deletion do not show (mate-level patterns with `flags::INDEL`; none
/// from recount3 imports or on fragments): `net` = inserted - deleted bases of the read; per junction (left, right, before):
/// the aligned bases next to the junction up to the nearest insertion or deletion on each side (the anchors of regtools), and
/// the inserted - deleted bases of the read before the junction.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct Indel {
    pub net: i16,
    pub cut: Vec<(u16, u16, i16)>,
}

/// Splice pattern: a read of blocks B (N B)+. `j` holds (js, je) per junction (0-based half-open intron); first block =
/// [js_0 - l, js_0), last block = [je_last, je_last + r); inner blocks are [je_k, js_{k+1}).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SpKey {
    pub ref_id: u32,
    /// read orientation code (`strand.rs`)
    pub ori: u8,
    /// strand of the transcript by the aligner (XS tag; of long reads `ts`): 0 none, 1 '+', 2 '-'
    pub xs: u8,
    pub flags: u8,
    /// `pair::*` bits
    pub pair: u8,
    /// `qual::*` bits
    pub qual: u8,
    pub clip: u16,
    /// clipped bases before the first aligned base (`clip - lclip` after the last); 0 on merged fragments
    pub lclip: u16,
    /// `tail::*` bits; of a merged fragment those of either mate
    pub tail: u8,
    pub l: u32,
    pub r: u32,
    pub j: Juncs,
    /// cell / spot barcode index (1-based into `BcMeta::barcodes`, 0 = none); always 0 in a bulk `.sjc`
    pub bc: u32,
    pub ind: Option<Box<Indel>>,
}

/// The junctions (js, je) of a splice pattern: up to [`Juncs::INLINE`] in place (nearly every short read), more on the heap. Reads,
/// compares and hashes as the slice (as the `Vec` it replaces).
#[derive(Clone)]
pub enum Juncs {
    In(u8, [(u32, u32); Juncs::INLINE]),
    Heap(Box<[(u32, u32)]>),
}

impl Juncs {
    pub const INLINE: usize = 2;
    pub fn as_slice(&self) -> &[(u32, u32)] {
        match self {
            Juncs::In(n, a) => &a[..*n as usize],
            Juncs::Heap(v) => v,
        }
    }
}

impl Default for Juncs {
    fn default() -> Juncs {
        Juncs::In(0, [(0, 0); Juncs::INLINE])
    }
}

impl std::ops::Deref for Juncs {
    type Target = [(u32, u32)];
    fn deref(&self) -> &[(u32, u32)] {
        self.as_slice()
    }
}

impl From<&[(u32, u32)]> for Juncs {
    fn from(v: &[(u32, u32)]) -> Juncs {
        if v.len() <= Juncs::INLINE {
            let mut a = [(0, 0); Juncs::INLINE];
            a[..v.len()].copy_from_slice(v);
            Juncs::In(v.len() as u8, a)
        } else {
            Juncs::Heap(v.into())
        }
    }
}

impl From<Vec<(u32, u32)>> for Juncs {
    fn from(v: Vec<(u32, u32)>) -> Juncs {
        if v.len() <= Juncs::INLINE { Juncs::from(&v[..]) } else { Juncs::Heap(v.into_boxed_slice()) }
    }
}

impl FromIterator<(u32, u32)> for Juncs {
    fn from_iter<I: IntoIterator<Item = (u32, u32)>>(it: I) -> Juncs {
        let mut it = it.into_iter();
        let mut a = [(0, 0); Juncs::INLINE];
        for n in 0..Juncs::INLINE {
            match it.next() {
                Some(x) => a[n] = x,
                None => return Juncs::In(n as u8, a),
            }
        }
        match it.next() {
            None => Juncs::In(Juncs::INLINE as u8, a),
            Some(x) => Juncs::Heap(a.into_iter().chain(std::iter::once(x)).chain(it).collect()),
        }
    }
}

impl<'a> IntoIterator for &'a Juncs {
    type Item = &'a (u32, u32);
    type IntoIter = std::slice::Iter<'a, (u32, u32)>;
    fn into_iter(self) -> Self::IntoIter {
        self.as_slice().iter()
    }
}

impl PartialEq for Juncs {
    fn eq(&self, o: &Juncs) -> bool {
        self.as_slice() == o.as_slice()
    }
}
impl Eq for Juncs {}

impl std::hash::Hash for Juncs {
    fn hash<H: std::hash::Hasher>(&self, h: &mut H) {
        self.as_slice().hash(h)
    }
}

impl std::fmt::Debug for Juncs {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.as_slice().fmt(f)
    }
}

/// Exon pattern: a read of a single block.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ExKey {
    pub ref_id: u32,
    pub ori: u8,
    pub flags: u8,
    pub pair: u8,
    pub qual: u8,
    pub clip: u16,
    /// as in `SpKey`
    pub lclip: u16,
    pub tail: u8,
    pub start0: u32,
    pub alen: u32,
    pub bc: u32,
    /// inserted - deleted bases of the read (mate-level patterns with `flags::INDEL`; else 0)
    pub net: i16,
}

/// One allele site: counts of A, C, G, T at a position (`refb`: the reference base, 0..3 in that order); its count in the table
/// is its depth.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Site {
    pub ref_id: u32,
    /// 0-based
    pub pos: u32,
    pub refb: u8,
    pub n: [u32; 4],
}

/// The counts of one cell at an allele site (`site.n`: that cell's reads, the reference base included); its count in the table is
/// its depth. Reads without a barcode are only in the `Site` of all reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CellSite {
    pub site: Site,
    pub bc: u32,
}

/// One allele link: reads (the count of the record in its table) of the mate-level pattern `key` carry `base` (0..3 = A C G T)
/// at (`ref_id`, `pos`). The pattern is the mate-level key without the bits set at pair resolution (flags::MERGED,
/// flags::INCONS).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Link {
    pub ref_id: u32,
    pub pos: u32,
    pub base: u8,
    pub key: LKey,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LKey {
    pub ori: u8,
    pub xs: u8,
    pub flags: u8,
    pub pair: u8,
    pub qual: u8,
    pub clip: u16,
    /// aligned blocks, 0-based half-open
    pub blocks: Vec<(u32, u32)>,
    /// as in `SpKey`
    pub bc: u32,
}

// ------------------------------------------------------------------------------------------------------------------------------
// tables
// ------------------------------------------------------------------------------------------------------------------------------

/// A record of a table: its block size and block codec (`keys.rs`, `alleles.rs`, `links.rs`).
pub trait Rec: Sized + Clone + PartialEq + Send + Sync {
    /// records per block at most (decode unit; also the grain of parallel scans)
    const BLOCK: usize;
    fn ref_id(&self) -> u32;
    /// 0-based [start, end) of the record on its reference
    fn span(&self) -> (i64, i64);
    /// the records of one block (one reference, sorted)
    fn put_block(v: &[(Self, u32)], b: &mut Vec<u8>);
    /// decode a block of `n` records of reference `ref_id`, appended to `out`
    fn get_block(b: &[u8], n: usize, ref_id: u32, out: &mut Vec<(Self, u32)>) -> anyhow::Result<()>;
}

/// Canonical order of a pattern table (total: equal ⇔ same key).
pub trait Canon {
    fn canon(&self, o: &Self) -> std::cmp::Ordering;
    /// (reference, position) that leads the canonical order (the start of an unspliced pattern, the first donor of a spliced one):
    /// every key at or after a read's start leads with a value at or after it, so a scan past a position has its keys before it
    /// final
    fn lead(&self) -> (u32, u32);
    /// equal in every field before the barcode: such keys stand together in a table, ordered by barcode
    fn same_pattern(&self, o: &Self) -> bool;
    fn bc_mut(&mut self) -> &mut u32;
}

/// Memory a table borrows from its owner (e.g. a memory-mapped or shared region); the owner lives as long as the table.
pub type Owner = Arc<dyn AsRef<[u8]> + Send + Sync>;

/// Where the bytes of blocks live: in memory (`off` relative to its start), in a file (`off` relative to `base`), or in memory
/// owned elsewhere (`off` relative to `at` in the owner's bytes).
#[derive(Clone)]
pub enum Bytes {
    Mem(Arc<Vec<u8>>),
    /// `id` is unique per table, so that a thread's read-ahead buffer never serves another table
    File { id: u64, f: Arc<File>, base: u64 },
    Shared { owner: Owner, at: usize },
}

impl std::fmt::Debug for Bytes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Bytes::Mem(d) => write!(f, "Mem({} bytes)", d.len()),
            Bytes::File { id, base, .. } => write!(f, "File {{ id: {id}, base: {base} }}"),
            Bytes::Shared { owner, at } => write!(f, "Shared {{ {} bytes, at: {at} }}", (**owner).as_ref().len()),
        }
    }
}

/// One block: its bytes, its records, its reference and the lowest start / highest end of its records.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Blk {
    pub off: u64,
    pub len: usize,
    pub n: usize,
    pub ref_id: u32,
    pub lo: i64,
    pub hi: i64,
}

/// A table: its blocks and where their bytes are.
pub struct Tab<K: Rec> {
    pub n: usize,
    pub data: Bytes,
    pub blocks: Vec<Blk>,
    pub _k: PhantomData<K>,
}

/// A table being built from sorted records (`tab.rs`).
pub struct TabBuilder<K: Rec> {
    pub data: Vec<u8>,
    pub blocks: Vec<Blk>,
    pub n: usize,
    pub pending: Vec<(K, u32)>,
}

/// One place of a multi-mapped read: its reference and the blocks of each mate (the second empty: single-end, or a mate whose
/// partner is not at this place)
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MPlace {
    pub ref_id: u32,
    /// read orientation of the place (`SpKey::ori`: 1 / 2 the strand a library type reads it on, 0 none)
    pub ori: u8,
    pub mates: [Vec<(u32, u32)>; 2],
}

/// The places of a multi-mapped read (sorted, each once) and the reads that have exactly these places
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MSet {
    pub n: u32,
    pub places: Vec<MPlace>,
}

/// Reader of encoded bytes (blocks, header, index).
pub struct Cur<'a> {
    pub b: &'a [u8],
    pub p: usize,
}

// ------------------------------------------------------------------------------------------------------------------------------
// a sample
// ------------------------------------------------------------------------------------------------------------------------------

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ScanStats {
    pub n_records: u64,
    pub n_paired: u64,
    pub outcomes: [u64; outcome::N],
}

/// Barcode side of a `.ssjc`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BcMeta {
    /// BAM tag holding the cell / spot barcode (`CB`)
    pub tag: String,
    /// BAM tag holding the UMI (`UB`), empty = none
    pub umi_tag: String,
    /// molecules read several times were counted once (same barcode, UMI and alignment pattern)
    pub umi_dedup: bool,
    /// reads dropped as UMI duplicates / reads without a usable barcode
    pub n_umi_dup: u64,
    pub n_no_bc: u64,
    /// reads whose barcode is not on the list of the scan (`BcList`); they are kept without it, as those without a barcode
    pub n_off_list: u64,
    /// record `bc == i` names barcode `i` (1-based), 0 = no barcode
    pub barcodes: Barcodes,
}

/// 64-bit words of a barcode code
pub const BC_WORDS: usize = 4;

/// A barcode as a number over its `BcForm` (`barcode.rs`); its count in the table is its mate-level reads.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct BcCode(pub [u64; BC_WORDS]);

/// What barcode codes mean: the characters of each position (sorted; 0 = the string has ended), and the positions each code word
/// covers (`words[w]..words[w + 1]`).
#[derive(Clone, Debug, PartialEq)]
pub struct BcForm {
    pub alphabets: Vec<Vec<u8>>,
    pub words: Vec<usize>,
}

impl Default for BcForm {
    fn default() -> Self {
        BcForm { alphabets: Vec::new(), words: vec![0, 0] }
    }
}

/// The barcodes of a sample, sorted: codes in a block table, no string kept.
#[derive(Clone, Debug, Default)]
pub struct Barcodes {
    pub form: BcForm,
    pub tab: Tab<BcCode>,
}

/// Barcode string -> id: the codes flat in memory (`nw` words each) and a directory over their leading bits (barcodes whose first
/// word is `d << shift ..` are `dir[d]..dir[d + 1]`).
pub struct BcLookup {
    pub form: BcForm,
    pub rank: Vec<[u8; 256]>,
    pub nw: usize,
    pub keys: Vec<u64>,
    pub shift: u32,
    pub dir: Vec<u32>,
}

/// The barcodes a scan keeps (called cells, spots under tissue), known before it starts: their ids are final from the first read,
/// so a scan writes its tables as it goes instead of holding them to the end.
pub struct BcList {
    pub barcodes: Barcodes,
    pub lookup: BcLookup,
    /// of the strings (part of the scan's fingerprint)
    pub fp: u64,
}

/// The barcode ids of a running scan: given by a list, or in order of appearance (provisional). Open ids are read under a shared
/// lock; only a barcode never seen before takes it exclusively.
pub enum BcIds {
    Open(std::sync::RwLock<he_hash::Interner>),
    List(Arc<BcList>),
}

/// The rules of an allele table (in the header of the file).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AlleleSpec {
    /// file name of the reference fasta (no folder)
    pub fasta: String,
    /// fingerprint of the reference: names and lengths of its sequences (its .fai)
    pub ref_fp: u64,
    pub min_q: u8,
    pub trim: u8,
    pub min_alt: u32,
    /// bases counted, of them not the reference base
    pub bases: u64,
    pub mismatches: u64,
}

/// The spliced pairs of the pair section (`pairs.rs`): a table, or as a file holds them, links to the mates of the read tables and
/// the patterns that are not two of them; `whole`: the table made from the links when it is first asked for (`Sjc::fpair`).
#[derive(Clone, Debug, Default)]
pub struct Pairs {
    pub rest: Tab<SpKey>,
    pub links: PairLinks,
    pub whole: std::sync::OnceLock<Tab<SpKey>>,
}

/// The encoded pair links: a block per reference and strand (`Blk::n` links, offsets in `data`).
#[derive(Clone, Default)]
pub struct PairLinks {
    pub blocks: Vec<Blk>,
    pub data: Arc<Vec<u8>>,
}

impl std::fmt::Debug for PairLinks {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PairLinks({} blocks, {} bytes)", self.blocks.len(), self.data.len())
    }
}

/// What `reads:` of the metadata says, counted from patterns weighted by their reads: lengths, and of the primary mate-level reads
/// the spliced, all and multi-mapped ones (`meta.rs`).
#[derive(Clone, Debug, Default)]
pub struct ReadTally {
    pub len: he_hash::AHashMap<i64, u64>,
    pub spliced: u64,
    pub all: u64,
    pub multi: u64,
}

impl ReadTally {
    /// a mate-level pattern: primary reads only; the length of the unclipped ones without indels
    pub fn mate(&mut self, fl: u8, clip: u16, len: i64, c: u32, spliced: bool) {
        if fl & (flags::SECONDARY | flags::SUPPL) != 0 || clip == MERGED_CLIP {
            return;
        }
        let c = c as u64;
        self.all += c;
        self.spliced += if spliced { c } else { 0 };
        self.multi += if fl & flags::MULTI != 0 { c } else { 0 };
        if clip == 0 && fl & flags::INDEL == 0 {
            *self.len.entry(len).or_default() += c;
        }
    }
    /// a merged fragment: its length
    pub fn frag(&mut self, len: i64, c: u32) {
        *self.len.entry(len).or_default() += c as u64;
    }
    pub fn add(&mut self, o: ReadTally) {
        o.len.into_iter().for_each(|(l, c)| *self.len.entry(l).or_default() += c);
        (self.spliced, self.all, self.multi) = (self.spliced + o.spliced, self.all + o.all, self.multi + o.multi);
    }
}

#[derive(Clone, Debug, Default)]
pub struct Sjc {
    pub sample: String,
    /// any record carried the paired flag
    pub paired: bool,
    /// long reads (`.lsjc`)
    pub long: bool,
    /// fingerprint of the BAM and of the scan options
    pub bam_fp: u64,
    pub opts_fp: u64,
    /// the keys carry meaningful `pair` bits
    pub pair_info: bool,
    /// the keys carry meaningful `qual` marks (false: files scanned before v9, imports)
    pub qual_info: bool,
    /// the insertions / deletions of the reads were recorded (`Indel`); false: files upgraded from v6 or older, imports
    pub indel_info: bool,
    /// the keys carry the clip side and the poly(A) marks (`lclip`, `tail`; v11 scans); false: they are 0
    pub clip_info: bool,
    /// build number of the program that wrote the file (0 = unknown)
    pub build: u32,
    /// (agree, disagree) of `strand_counts`, from the header or counted at the scan; None = not known yet
    pub strand_hdr: Option<(u64, u64)>,
    pub refs: Vec<(String, u32)>,
    pub stats: ScanStats,
    pub splice: Tab<SpKey>,
    pub exon: Tab<ExKey>,
    pub fsplice: Tab<SpKey>,
    pub fexon: Tab<ExKey>,
    /// the pair section (`fpair_info`; empty without it): the spliced pairs (`Sjc::fpair`), the unspliced ones
    pub pairs: Pairs,
    pub fpair_ex: Tab<ExKey>,
    pub fpair_info: bool,
    /// barcode table of a `.ssjc` (None = bulk `.sjc`: every key has `bc == 0`)
    pub bc: Option<BcMeta>,
    /// allele counts and their rules (None = not counted)
    pub alleles: Option<(AlleleSpec, Tab<Site>)>,
    /// allele links (with `alleles`)
    pub links: Option<Tab<Link>>,
    /// the places of every multi-mapped read, a set of places once with its reads (`multi.rs`); None: not recorded (barcode
    /// and long-read scans, files scanned before)
    pub multi: Option<Vec<MSet>>,
    /// the counts of every cell at the sites of `alleles` (a barcode file with `alleles`)
    pub cell_alleles: Option<Tab<CellSite>>,
    /// metadata (YAML): `scan:` / `reads:` made when written (`meta.rs`), the other sections kept (`bam:` the BAM header of the
    /// scan, `qc:` measures set later)
    pub meta: String,
    /// `reads:` of the mate-level and of the fragment tables, counted by the scan that made them (None: the metadata folds the tables)
    pub tally: Option<(ReadTally, ReadTally)>,
}

/// A `.ssjc`: an `Sjc` whose records carry a cell / spot barcode (`bc`, `BcMeta` in the header).
pub struct Ssjc(pub Sjc);

/// Barcode -> group table (`barcode<TAB or ,>group`, optional header line; a third column, when present, is the sample).
#[derive(Clone, Debug, Default)]
pub struct CellMap {
    /// (sample or "", barcode, group)
    pub rows: Vec<(String, String, String)>,
}

// ------------------------------------------------------------------------------------------------------------------------------
// the file
// ------------------------------------------------------------------------------------------------------------------------------

/// The magic of every `.sjc`: this prefix, then the version byte.
pub const MAGIC_PREFIX: &[u8; 7] = b"RSJC\0\0\0";
/// The format version written by this crate; it reads `DIRECT..=VERSION` (older files: `hesjc_upgrade`).
pub const VERSION: u8 = 11;
/// The oldest version read as it is: v8 is v9 without the `qual` marks (their bits are 0, `qual_info` false); v10 codes the blocks
/// anew (each says itself which layout it has) and holds the spliced pairs as links (`pairs.rs`); v11 adds the clip side and
/// the poly(A) marks to the blocks (a v10 block reads them as 0, `clip_info` false).
pub const DIRECT: u8 = 8;

/// The tables of a file, by their code in the block index.
pub mod table {
    pub const SPLICE: u8 = 0;
    pub const EXON: u8 = 1;
    pub const FSPLICE: u8 = 2;
    pub const FEXON: u8 = 3;
    pub const FPAIR: u8 = 4;
    pub const FPAIR_EX: u8 = 5;
    pub const ALLELES: u8 = 6;
    pub const LINKS: u8 = 7;
    /// barcode codes (`.ssjc`)
    pub const BARCODES: u8 = 8;
    /// the spliced pairs that are two mates of the tables (`pairs.rs`); `FPAIR` holds the others
    pub const PAIR_LINKS: u8 = 9;
    /// allele counts by cell (`.ssjc`)
    pub const CELL_ALLELES: u8 = 10;
    /// the places of the multi-mapped reads (`multi.rs`)
    pub const MULTI: u8 = 11;
}

/// An open `.sjc` file: its header and its block index (the last one written: things are added to a file by appending them, a
/// new index and a new trailer).
pub struct SjcFile {
    pub f: Arc<File>,
    pub size: u64,
    pub head: Vec<u8>,
    /// the blocks of each table present (`table::*` code, its blocks; offsets in the file)
    pub tables: Vec<(u8, Vec<Blk>)>,
    /// the metadata appended after the header's (offset, length)
    pub meta: Option<(u64, usize)>,
}

// ------------------------------------------------------------------------------------------------------------------------------
// reading
// ------------------------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, he_rec::Bin)]
pub enum LibType {
    Unstranded,
    FirstStrand,
    SecondStrand,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    /// every alignment once (overlapping mates count twice), like rMATS / regtools / MAJIQ
    Mate,
    /// merged mate pairs count once
    Fragment,
    /// every clean mate pair on one reference once, nothing else: merged pairs as fragments, the others as their pattern of the
    /// pair section; mates without such a partner (mate unmapped / on another reference, not a proper pair, single-end reads)
    /// are left out, as DEXSeq's `dexseq_count` drops them. Needs the pair section (`Sjc::fpair_info`)
    Pair,
}

/// Which patterns of a `.sjc` a view uses (`policy.rs`). The scan keeps everything; changing a policy
/// never needs a rescan.
#[derive(Clone, Copy, Debug)]
pub struct ReadPolicy {
    pub level: Level,
    /// flags a pattern may carry (MERGED is handled by `level`)
    pub allow: u8,
    /// Some(rl): only alignments whose total length is rl (merged fragments exempt)
    pub read_length: Option<i64>,
    pub lib: LibType,
    /// `pair::*` bits that reject a pattern (needs a file with `Sjc::pair_info`; otherwise nothing is rejected)
    pub pair_deny: u8,
    /// `qual::*` marks that reject a pattern (needs a file with `Sjc::qual_info`; otherwise nothing is rejected)
    pub qual_deny: u8,
}

/// Regions per reference: sorted, disjoint, 0-based half-open (`regions.rs`).
#[derive(Clone, Debug, Default)]
pub struct RefRegions {
    pub by: Vec<Vec<(i64, i64)>>,
}

/// A reader of a sweep (`sweep.rs`): what it folds of the patterns of one task (a run of blocks of one chromosome of one sample) under
/// its read policy, and what it makes of each chromosome once every sample's tasks of it are folded. A sweep reads each sample's
/// tables once, chromosome after chromosome, for all its readers together.
pub trait Sink: Sync {
    /// the accumulator of one task
    type Part: Send;
    /// the patterns it reads (its splice tables by `level`; the exon tables too when `exons`)
    fn policy(&self) -> &ReadPolicy;
    fn exons(&self) -> bool {
        false
    }
    /// a fresh accumulator for a task of sample `s` on chromosome `chrom` (an index of the sweep's chromosome table)
    fn part(&self, s: usize, chrom: u32) -> Self::Part;
    /// an accepted splice pattern (`st`: its strand requirement under the policy)
    fn splice(&self, p: &mut Self::Part, k: &SpKey, c: u32, st: Option<u8>);
    /// an accepted exon pattern (`exons` only)
    fn exon(&self, _p: &mut Self::Part, _k: &ExKey, _c: u32, _st: Option<u8>) {}
    /// chromosome `chrom` is done: the tasks of every sample (`parts[s]`, in block order). Chromosomes come in order, one at a time.
    fn chrom(&self, chrom: u32, parts: Vec<Vec<Self::Part>>);
}

/// A sink in a sweep: it keeps the parts of the chromosome being read until the chromosome is done.
pub struct Reader<S: Sink> {
    pub(crate) sink: S,
    /// (sample, task, part) of the current chromosome
    pub(crate) got: std::sync::Mutex<Vec<(usize, usize, S::Part)>>,
}

/// A reader of a sweep with its sink's types erased (`Reader`): the sweep holds a list of them.
pub trait Read: Sync {
    #[doc(hidden)]
    fn reads(&self, table: u8) -> bool;
    /// a task's accumulator, fed block by block
    #[doc(hidden)]
    fn begin(&self, s: usize, chrom: u32) -> Box<dyn Open + '_>;
    #[doc(hidden)]
    fn chrom_done(&self, chrom: u32, n_samples: usize);
}

/// The accumulator of one task of a reader (`Read::begin`): the decoded blocks of the task, then `end`.
pub trait Open: Send {
    #[doc(hidden)]
    fn splice(&mut self, pats: &[(SpKey, u32)]);
    #[doc(hidden)]
    fn exon(&mut self, pats: &[(ExKey, u32)]);
    #[doc(hidden)]
    fn end(self: Box<Self>, s: usize, task: usize);
}

/// A task's accumulator of a `Reader`.
pub(crate) struct Opened<'a, S: Sink> {
    pub(crate) r: &'a Reader<S>,
    pub(crate) p: S::Part,
}
