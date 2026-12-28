//! The data of a BAM stream: its options, the header, the record batches and the framer's state.
use crate::record::Record;
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct StreamOpts {
    /// decompressed bytes of a batch of records (about)
    pub batch_bytes: usize,
}

#[derive(Clone, Debug, Default)]
pub struct Header {
    pub text: String,
    pub refs: Vec<(String, u32)>,
}

/// where an inflated chunk's records may start, found while it was inflated: (first record, end of the whole records from it)
pub(crate) type Guess = Option<(usize, usize)>;

/// A run of complete BAM records, each stored as `[u32 block_size][body]`. Dropping it frees its place among the chunks in flight
/// (the stream reads on).
pub struct Batch {
    /// position of the batch in the file (0, 1, 2, ...): consumers that need file order restore it with this
    pub seq: u64,
    pub(crate) c: he_zip::Chunk<Guess>,
    /// where the first record starts
    pub(crate) start: usize,
}

pub struct BatchIter<'a> {
    pub(crate) buf: &'a [u8],
    pub(crate) off: usize,
}

/// What a consumer does with the records of a stream (`stream_work`), in runs: a run is a stretch of whole records in file
/// order. Most runs are worked on the thread that inflated their bytes, while those are in its cache, before the stream knows
/// for sure where the records start; a run begun at a wrong guess is dropped and its records worked again. So `begin`, `record`
/// and `finish` touch the run alone (or `ahead` is false); what a run means for the rest of the program happens in `commit`,
/// once per run.
pub trait Work: Send + Sync + 'static {
    /// a run being worked
    type Run: Send + 'static;
    /// what a finished run hands on
    type Out: Send + 'static;
    /// runs may be worked ahead, on the inflating thread (false: `record` changes shared state, and no run is ever dropped)
    fn ahead(&self) -> bool {
        true
    }
    /// a run never splits the records of one place (reference and start, placed records only): the framer moves the last place
    /// of a chunk into the run of the records that cross into the next. Only for runs not worked ahead (`ahead` false)
    fn whole_places(&self) -> bool {
        false
    }
    fn begin(&self) -> Self::Run;
    fn record(&self, run: &mut Self::Run, rec: Record<'_>);
    /// after the run's last record, on the thread that worked it
    fn finish(&self, run: Self::Run) -> Self::Out;
    /// the run is the `seq`-th of the file (0, 1, ..., no gap); on a task of the stream's group, runs in any order
    fn commit(&self, out: Self::Out, seq: u64);
    /// the error that ends the stream
    fn fail(&self, e: anyhow::Error);
}

/// A chunk's run worked while it was inflated: where its records were guessed to start, how far the walk over them got, the run
/// while it grows, its output once the chunk is whole. `start` None: no guess (none made, or given up).
pub(crate) struct Ahead<W: Work> {
    pub(crate) start: Option<usize>,
    pub(crate) tried: bool,
    pub(crate) cut: usize,
    pub(crate) run: Option<W::Run>,
    pub(crate) out: Option<W::Out>,
}

/// The framer of `stream_work`: takes the chunks in order, skips the header, makes the records that cross from one chunk into
/// the next a run of their own, commits the runs worked ahead (or works those that were not).
pub(crate) struct Lead<W: Work> {
    /// header bytes still to skip
    pub(crate) skip: usize,
    /// the start of records that go on in the next chunk
    pub(crate) tail: Vec<u8>,
    pub(crate) seq: u64,
    pub(crate) done: bool,
    /// `Work::whole_places`
    pub(crate) whole_places: bool,
    pub(crate) w: Arc<W>,
    pub(crate) group: he_par::Group,
}

/// Records not handed out yet: `c[start..cut]` whole records, `c[cut..]` the start of one that goes on in the next chunk.
pub(crate) struct Pending {
    pub(crate) c: he_zip::Chunk<Guess>,
    pub(crate) start: usize,
    pub(crate) cut: usize,
}

/// The framer: takes the chunks in order, skips the header, completes the record that crosses into the next chunk and makes the
/// batches.
pub(crate) struct Framer {
    /// header bytes still to skip
    pub(crate) skip: usize,
    pub(crate) prev: Option<Pending>,
    pub(crate) seq: u64,
}

/// A stream read as an iterator (it runs the pool's tasks while it waits).
pub struct BamStream {
    pub header: Header,
    pub(crate) c: he_zip::Chunks<Guess>,
    pub(crate) f: Framer,
    pub(crate) done: bool,
}

/// Records made in memory (an aligner's coordinate-sorted output) worked as the runs of a stream (`Work`), without a file: every
/// buffer of whole records given in order is a run on a task of the group. At most `limit` runs are in flight; `push` waits.
pub struct Feed<W: Work> {
    /// with `Work::whole_places`: the last place of the buffers so far, waiting for the next
    pub(crate) tail: Vec<u8>,
    pub(crate) seq: u64,
    pub(crate) whole_places: bool,
    pub(crate) w: Arc<W>,
    pub(crate) group: he_par::Group,
    pub(crate) flight: Arc<std::sync::atomic::AtomicUsize>,
    pub(crate) limit: usize,
}

/// A genome position at which two BAM files are compared read by read (`cmp::bamcmp`): 0-based, the base looked for, a label to
/// tally by
#[derive(Clone, Debug)]
pub struct Site {
    pub chrom: String,
    pub pos: u32,
    pub alt: u8,
    pub class: String,
}
