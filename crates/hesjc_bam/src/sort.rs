//! Sorting a BAM by coordinate, in memory or within a limit through a temporary file. The order is (reference, start, strand), equal
//! records in the order of the input; records without a reference come last, as they came.
//!
//! Every step but the reading and the writing of bytes is cut into independent tasks of the pool:
//! * the batches of the stream are kept as they were inflated, each with a sorted table of its records (`Run`): no record is copied;
//! * a merge cuts the whole order into pieces of equal size at sampled places (`cuts`). A piece looks up its share of every run,
//!   sorts those entries, copies the records once and compresses them; an `Ordered` stage writes the pieces. A place (`Cut`) names a
//!   single record, not a position, so a position with millions of reads is cut like any other;
//! * above the limit the oldest runs are merged the same way into the temporary file (a spill: sorted, in blocks) while the input is
//!   read on. At the end the order is cut into windows that fit the memory; a window is read from all spills, each in one stretch,
//!   while the window before it is merged and written.
use crate::record::{flag, Record};
use crate::stream::{fits, BamStream};
use crate::write::{beside, BamOut, Piece, Raw};
use crate::StreamOpts;
use anyhow::{bail, ensure, Context, Result};
use he_par::{Budget, Grant, Group, Ordered, Serial, HIGH, NORMAL, ORDER};
use he_zip::Level;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

pub struct SortOpts {
    /// bytes of memory to stay within (about); None: no limit, everything in memory
    pub mem: Option<u64>,
    /// folder of the temporary file (made only when the limit is reached); None: beside the output
    pub tmp: Option<PathBuf>,
    pub level: Level,
}

pub struct Done {
    pub records: u64,
    /// sorted parts that went through the temporary file, and its bytes
    pub spills: usize,
    pub spilled: u64,
    /// the index was written too (not for a reference longer than a .bai can hold)
    pub indexed: bool,
}

/// A record of a run: its key, and its bytes (length field included) in the run's buffer
struct Entry {
    k: u64,
    off: u32,
    len: u32,
}

/// Records in one buffer with their sorted table. Runs of one `rank` follow each other (`base`: records of it before this run).
struct Run {
    rank: u32,
    base: u64,
    buf: Vec<u8>,
    recs: Vec<Entry>,
}

/// A place in the order: (key, rank, number within the rank), so that every record has its own
type Cut = (u64, u32, u64);
const FIRST: Cut = (0, 0, 0);
const LAST: Cut = (u64::MAX, u32::MAX, u64::MAX);

/// A record of a piece
struct Pick {
    k: u64,
    run: u32,
    off: u32,
    len: u32,
}

/// A block of a spill: whole records, compressed on its own
struct Block {
    k: u64,
    /// records of the spill before it, and its own
    first: u64,
    n: u32,
    raw: u32,
    /// in the temporary file
    at: u64,
    z: u32,
}

const ENTRY: u64 = std::mem::size_of::<Entry>() as u64;

fn key(r: Record<'_>) -> u64 {
    if r.ref_id() < 0 {
        return u64::from(u32::MAX) << 32;
    }
    // a start is at most 2^31 - 2, so the strand fits below it
    (r.ref_id() as u64) << 32 | ((r.pos() as i64 + 1) as u64) << 1 | (r.flag() & flag::REVERSE != 0) as u64
}

/// The records of `buf[at..]` as a run.
fn run_of(buf: Vec<u8>, at: usize, rank: u32, base: u64) -> Result<Run> {
    let mut recs = Vec::with_capacity((buf.len() - at) / 256 + 16);
    let mut o = at;
    while o < buf.len() {
        let len = 4 + u32::from_le_bytes(buf[o..o + 4].try_into()?) as usize;
        let rec = &buf[o + 4..o + len];
        ensure!(fits(rec), "a damaged record");
        recs.push(Entry { k: key(Record(rec)), off: o as u32, len: len as u32 });
        o += len;
    }
    recs.sort_by_key(|e| e.k);
    recs.shrink_to_fit();
    Ok(Run { rank, base, buf, recs })
}

impl Run {
    fn size(&self) -> u64 {
        self.buf.capacity() as u64 + self.recs.len() as u64 * ENTRY
    }
    /// How many of its records lie before `c`.
    fn before(&self, c: Cut) -> usize {
        let lo = self.recs.partition_point(|e| e.k < c.0);
        let same = || self.recs[lo..].partition_point(|e| e.k == c.0);
        match self.rank.cmp(&c.1) {
            std::cmp::Ordering::Greater => lo,
            std::cmp::Ordering::Less => lo + same(),
            std::cmp::Ordering::Equal => (c.2.saturating_sub(self.base) as usize).clamp(lo, lo + same()),
        }
    }
}

/// `lo..hi` cut into pieces of about `piece` bytes: `lo`, the places between, `hi`. Every run gives a sample per 1/256 of a piece, the
/// first at an offset of its own (else the samples of runs with alike contents would bunch).
fn cuts(runs: &[Run], lo: Cut, hi: Cut, piece: usize) -> Vec<Cut> {
    const PER: usize = 256;
    let step = (piece / PER).max(1) as u64;
    let mut s: Vec<Cut> = he_par::map_range(runs.len(), |i| {
        let r = &runs[i];
        let from = r.before(lo);
        let mut sum = (i as u32).wrapping_mul(2_654_435_769) as u64 * step >> 32;
        let mut v = Vec::new();
        for (j, e) in r.recs[from..r.before(hi).max(from)].iter().enumerate() {
            sum += e.len as u64;
            if sum >= step {
                // a record longer than a step counts for as many
                v.extend(std::iter::repeat_n((e.k, r.rank, r.base + (from + j) as u64), (sum / step) as usize));
                sum %= step;
            }
        }
        v
    })
    .concat();
    he_par::global().sort_unstable(&mut s);
    let mut out = vec![lo];
    out.extend(s.into_iter().skip(PER).step_by(PER));
    out.push(hi);
    out.dedup();
    out
}

/// The records from `a` to before `b`, in order.
fn picks(runs: &[Run], a: Cut, b: Cut) -> Vec<Pick> {
    let mut v = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let from = r.before(a);
        v.extend(r.recs[from..r.before(b).max(from)].iter().map(|e| Pick { k: e.k, run: i as u32, off: e.off, len: e.len }));
    }
    // stable: the runs come by rank and base, so equal keys keep the order of the input
    v.sort_by_key(|p| p.k);
    v
}

fn bytes<'a>(runs: &'a [Run], p: &Pick) -> &'a [u8] {
    &runs[p.run as usize].buf[p.off as usize..(p.off + p.len) as usize]
}

type Pack<P> = Arc<dyn Fn(&[Run], &[Pick]) -> P + Send + Sync>;

/// What a sink writes to, and the first error of it
struct Target<S> {
    s: S,
    err: Option<anyhow::Error>,
}

/// Merged pieces on their way into a file: made on any thread, at most `room` of them at once, written in order.
struct Sink<S, P> {
    group: Group,
    room: Budget,
    out: Ordered<Target<S>, (Option<P>, Grant)>,
    sent: u64,
    bad: Arc<AtomicBool>,
    pack: Pack<P>,
}

impl<S: Send + 'static, P: Send + 'static> Sink<S, P> {
    fn new(s: S, room: u64, pack: impl Fn(&[Run], &[Pick]) -> P + Send + Sync + 'static, write: impl Fn(&mut S, P) -> Result<()> + Send + Sync + 'static) -> Self {
        let group = he_par::global().group();
        let bad = Arc::new(AtomicBool::new(false));
        let b = bad.clone();
        let out = Ordered::new(&group, ORDER, "sort-write", Target { s, err: None }, move |t: &mut Target<S>, (p, _room): (Option<P>, Grant)| {
            let Some(p) = p.filter(|_| t.err.is_none()) else { return };
            if let Err(e) = write(&mut t.s, p) {
                t.err = Some(e);
                b.store(true, Ordering::Release);
            }
        });
        Sink { group, room: Budget::new(room), out, sent: 0, bad, pack: Arc::new(pack) }
    }
    /// Merge the records of `lo..hi`; returns at once. The runs are let go with the last piece.
    fn merge(&mut self, runs: Vec<Run>, lo: Cut, hi: Cut, piece: usize) {
        let runs = Arc::new(runs);
        for w in cuts(&runs, lo, hi, piece).windows(2) {
            let (a, b, n) = (w[0], w[1], self.sent);
            let (runs, out, bad, pack) = (runs.clone(), self.out.clone(), self.bad.clone(), self.pack.clone());
            self.group.spawn_with(NORMAL, "sort-merge", &self.room, 1, move |room| {
                let p = (!bad.load(Ordering::Acquire)).then(|| pack(&runs, &picks(&runs, a, b)));
                drop(runs);
                out.send(n, (p, room));
            });
            self.sent += 1;
        }
    }
    /// Everything merged so far is written.
    fn wait(&self) -> Result<()> {
        self.group.wait();
        self.out.with(|t| t.err.take()).map_or(Ok(()), Err)
    }
}

/// The temporary file; it goes when this does.
struct Spill {
    sink: Sink<Temp, (Vec<u8>, Vec<Block>)>,
    path: PathBuf,
}

struct Temp {
    f: Option<File>,
    size: u64,
    spills: Vec<Vec<Block>>,
}

impl Spill {
    fn new(path: PathBuf, room: u64, block: usize) -> Result<Spill> {
        let f = File::options().read(true).write(true).create_new(true).open(&path).with_context(|| format!("temporary file {}", path.display()))?;
        let pack = move |runs: &[Run], v: &[Pick]| {
            let (mut z, mut blocks) = (Vec::new(), Vec::new());
            let (mut raw, mut k, mut n) = (Vec::with_capacity(block + (1 << 16)), 0, 0u32);
            for (i, p) in v.iter().enumerate() {
                if n == 0 {
                    k = p.k;
                }
                raw.extend_from_slice(bytes(runs, p));
                n += 1;
                if raw.len() >= block || i + 1 == v.len() {
                    let at = z.len();
                    z.extend_from_slice(&he_zip::gzip_with(&raw, Level::Fast));
                    blocks.push(Block { k, first: 0, n, raw: raw.len() as u32, at: at as u64, z: (z.len() - at) as u32 });
                    raw.clear();
                    n = 0;
                }
            }
            (z, blocks)
        };
        let write = |t: &mut Temp, (z, blocks): (Vec<u8>, Vec<Block>)| {
            t.f.as_mut().unwrap().write_all(&z).context("write the temporary file")?;
            let s = t.spills.last_mut().unwrap();
            for b in blocks {
                let first = s.last().map_or(0, |l| l.first + l.n as u64);
                s.push(Block { first, at: t.size + b.at, ..b });
            }
            t.size += z.len() as u64;
            Ok(())
        };
        Ok(Spill { sink: Sink::new(Temp { f: Some(f), size: 0, spills: Vec::new() }, room, pack, write), path })
    }
    /// Start the next spill (the one before is written).
    fn add(&mut self, runs: Vec<Run>, piece: usize) {
        self.sink.out.with(|t| t.s.spills.push(Vec::new()));
        self.sink.merge(runs, FIRST, LAST, piece);
    }
}

impl Drop for Spill {
    fn drop(&mut self) {
        self.sink.group.wait();
        self.sink.out.with(|t| t.s.f = None);
        let _ = std::fs::remove_file(&self.path);
    }
}

/// The order cut into windows of about `size` bytes in memory, at starts of blocks.
fn windows(spills: &[Vec<Block>], size: u64) -> Vec<Cut> {
    let mut v: Vec<(Cut, u64)> = spills.iter().enumerate().flat_map(|(s, b)| b.iter().map(move |b| ((b.k, s as u32, b.first), b.raw as u64 + b.n as u64 * ENTRY))).collect();
    v.sort_unstable();
    let (mut out, mut sum) = (vec![FIRST], 0);
    for (c, n) in v {
        if sum + n > size && sum > 0 {
            out.push(c);
            sum = 0;
        }
        sum += n;
    }
    out.push(LAST);
    out
}

/// Read the blocks that hold records of `lo..hi`, in parts of about `part` bytes inflated: one read after another (a disk likes
/// that), inflated beside.
fn load(f: &File, spills: &[Vec<Block>], lo: Cut, hi: Cut, part: usize) -> Result<Vec<Run>> {
    struct Part {
        i: usize,
        rank: u32,
        base: u64,
        at: u64,
        z: usize,
        raw: usize,
    }
    let mut parts: Vec<Part> = Vec::new();
    for (s, b) in spills.iter().enumerate() {
        let place = |b: &Block| (b.k, s as u32, b.first);
        // the block before the first one past `lo` holds `lo` itself
        let of: Range<usize> = b.partition_point(|b| place(b) <= lo).saturating_sub(1)..b.partition_point(|b| place(b) < hi);
        let mut open = false;
        for b in b.get(of).unwrap_or_default() {
            match parts.last_mut().filter(|p| open && p.raw + b.raw as usize <= part) {
                Some(p) => {
                    p.z += b.z as usize;
                    p.raw += b.raw as usize;
                }
                None => parts.push(Part { i: parts.len(), rank: s as u32, base: b.first, at: b.at, z: b.z as usize, raw: b.raw as usize }),
            }
            open = true;
        }
    }
    let group = he_par::global().group();
    let got: Arc<Mutex<Vec<(usize, Result<Run>)>>> = Arc::default();
    let (g, to) = (group.clone(), got.clone());
    let read = Serial::new(&group, ORDER, "sort-read", f.try_clone()?, move |f: &mut File, p: Part| {
        let mut z = vec![0; p.z];
        let r = f.seek(SeekFrom::Start(p.at)).and_then(|_| f.read_exact(&mut z));
        let to = to.clone();
        g.spawn(NORMAL, "sort-load", move || {
            let run = r.and_then(|_| he_zip::gunzip(&z)).context("read the temporary file").and_then(|b| run_of(b, 0, p.rank, p.base));
            to.lock().unwrap().push((p.i, run));
        });
    });
    parts.into_iter().for_each(|p| read.send(p));
    group.wait();
    let got = std::mem::take(&mut *got.lock().unwrap());
    in_order(got)
}

fn in_order<K: Ord + Copy>(mut v: Vec<(K, Result<Run>)>) -> Result<Vec<Run>> {
    v.sort_unstable_by_key(|x| x.0);
    v.into_iter().map(|x| x.1).collect()
}

/// The batches read and not merged yet; their tables are made on the pool.
struct Held {
    group: Group,
    runs: Arc<Mutex<Vec<(u32, Result<Run>)>>>,
    size: Arc<AtomicU64>,
    records: Arc<AtomicU64>,
}

impl Held {
    fn add(&self, rank: u32, buf: Vec<u8>, at: usize) {
        self.size.fetch_add(buf.capacity() as u64, Ordering::Relaxed);
        let (runs, size, records) = (self.runs.clone(), self.size.clone(), self.records.clone());
        self.group.spawn(HIGH, "sort-index", move || {
            let r = run_of(buf, at, rank, 0);
            if let Ok(r) = &r {
                size.fetch_add(r.recs.len() as u64 * ENTRY, Ordering::Relaxed);
                records.fetch_add(r.recs.len() as u64, Ordering::Relaxed);
            }
            runs.lock().unwrap().push((rank, r));
        });
    }
    fn size(&self) -> u64 {
        self.size.load(Ordering::Relaxed)
    }
    /// The oldest runs, up to `most` bytes, and their size.
    fn take(&self, most: u64) -> Result<(Vec<Run>, u64)> {
        self.group.wait();
        let mut all = in_order(std::mem::take(&mut *self.runs.lock().unwrap()))?;
        let mut sum = 0;
        let n = all.iter().take_while(|r| { sum += r.size(); sum <= most }).count().max(1).min(all.len());
        let rest = all.split_off(n);
        let size = all.iter().map(Run::size).sum();
        self.size.fetch_sub(size, Ordering::Relaxed);
        self.runs.lock().unwrap().extend(rest.into_iter().map(|r| (r.rank, Ok(r))));
        Ok((all, size))
    }
}

/// The header's text with the order of the file in its first line.
fn sorted_header(text: &str) -> String {
    let (first, rest) = text.split_once('\n').unwrap_or((text, ""));
    if !first.starts_with("@HD") {
        return format!("@HD\tVN:1.6\tSO:coordinate\n{text}");
    }
    let kept: Vec<&str> = first.trim_end().split('\t').filter(|f| !["SO:", "GO:", "SS:"].iter().any(|t| f.starts_with(t))).collect();
    format!("{}\tSO:coordinate\n{rest}", kept.join("\t"))
}

/// Sort the BAM `path` by coordinate into `out`, with its index beside it.
pub fn sort(path: &Path, out: &Path, o: &SortOpts) -> Result<Done> {
    let r = work(path, out, o).with_context(|| path.display().to_string());
    if r.is_err() {
        let _ = std::fs::remove_file(beside(out, ".tmp"));
    }
    r
}

fn work(path: &Path, out: &Path, o: &SortOpts) -> Result<Done> {
    let (mem, width) = (o.mem.unwrap_or(u64::MAX), he_par::width() as u64);
    // batches of the reader and pieces of a merge in flight: each kind gets a twelfth of the memory, the runs half of it in two
    // parts (one merged while the other fills); the rest is for what is compressed, the tables of a merge and the allocator. A small file is cut finer, so that every thread gets some of it
    let room = 2 * width + 2;
    let file = std::fs::metadata(path)?.len();
    let batch = (mem / 12 / room).min(file / width).clamp(1 << 19, 32 << 20) as usize;
    let half = mem / 4;
    // a window reads a few blocks of every spill at least: smaller blocks when there will be many spills
    let spills = (4 * file / half.max(1)).max(1);
    let block = (half / (4 * spills)).clamp(64 << 10, 1 << 20) as usize;

    let held = Held { group: he_par::global().group(), runs: Arc::default(), size: Arc::default(), records: Arc::default() };
    let mut spill: Option<Spill> = None;
    let mut writing = 0;
    let mut input = BamStream::open(path, &StreamOpts { batch_bytes: batch })?;
    let head = std::mem::take(&mut input.header);
    let mut rank = 0;
    for b in input.by_ref() {
        let (buf, at) = b?.into_buf();
        held.add(rank, buf, at);
        rank += 1;
        let idle = spill.as_ref().is_some_and(|s| s.sink.group.idle());
        if held.size() + if idle { 0 } else { writing } < 2 * half && !(idle && held.size() >= half) {
            continue;
        }
        if let Some(s) = &spill {
            s.sink.wait()?;
            writing = 0;
        }
        if held.size() >= half {
            let s = match &mut spill {
                Some(s) => s,
                None => {
                    let name = out.file_name().context("the output has no file name")?;
                    let dir = o.tmp.as_deref().or(out.parent()).unwrap_or(Path::new(""));
                    spill.insert(Spill::new(beside(&dir.join(name), &format!(".{}.sort", std::process::id())), room, block)?)
                }
            };
            let (runs, size) = held.take(half)?;
            writing = size;
            s.add(runs, batch);
        }
    }
    drop(input);

    let level = o.level;
    let pack = move |runs: &[Run], v: &[Pick]| {
        let mut raw = Raw::with_capacity(v.iter().map(|p| p.len as usize).sum());
        v.iter().for_each(|p| raw.copy(bytes(runs, p)));
        raw.pack_at(level)
    };
    let to = (Some(BamOut::create(out, &sorted_header(&head.text), &head.refs)?), 0u64);
    let mut sink = Sink::new(to, room, pack, |(w, n): &mut (Option<BamOut>, u64), p: Piece| {
        *n += p.records();
        w.as_mut().unwrap().add(&p)
    });
    let mut done = Done { records: 0, spills: 0, spilled: 0, indexed: false };
    match &mut spill {
        None => sink.merge(held.take(u64::MAX)?.0, FIRST, LAST, batch),
        Some(s) => {
            s.sink.wait()?;
            while held.size() > 0 {
                s.add(held.take(half)?.0, batch);
                s.sink.wait()?;
            }
            let (f, parts, size) = s.sink.out.with(|t| (t.s.f.as_ref().unwrap().try_clone(), std::mem::take(&mut t.s.spills), t.s.size));
            let f = f?;
            (done.spills, done.spilled) = (parts.len(), size);
            for w in windows(&parts, half).windows(2) {
                let runs = load(&f, &parts, w[0], w[1], batch)?;
                sink.wait()?;
                sink.merge(runs, w[0], w[1], batch);
            }
        }
    }
    sink.wait()?;
    let (w, n) = sink.out.with(|t| (t.s.0.take(), t.s.1));
    done.records = held.records.load(Ordering::Relaxed);
    if n != done.records {
        bail!("{} records read, {n} written", done.records);
    }
    done.indexed = w.unwrap().finish()?;
    Ok(done)
}
