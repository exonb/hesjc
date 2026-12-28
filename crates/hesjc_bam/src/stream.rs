//! A BAM read in runs of whole records. he_zip inflates the BGZF blocks in parallel and hands out chunks in file order; the
//! framer here skips the header, completes the records that cross from one chunk into the next (a few bytes copied) and hands out
//! the rest of every chunk's records.
//!
//! Where a chunk's records start is known for sure only in order (after the chunk before), but their bytes are cheap to read
//! only while they are in the cache of the core that inflated them. So the start is guessed while the chunk is inflated (`look`,
//! after every member): the first offset where a few records in a row look whole; from it the records are walked as far as the
//! bytes go and (`stream_work`) worked at once. The framer knows the true start and takes the walk and the run only when the
//! guess was it (the walk from a true start is unique); else it works the chunk itself.
use crate::record::Record;
use crate::types::Guess;
pub use crate::types::{BamStream, Batch, BatchIter, Feed, Header, StreamOpts, Work};
use crate::types::{Ahead, Framer, Lead, Pending};
use anyhow::{anyhow, bail, Result};
use he_par::Group;
use std::io::Read;
use std::path::Path;
use std::sync::{Arc, Mutex};

impl Default for StreamOpts {
    fn default() -> Self {
        Self { batch_bytes: 8 << 20 }
    }
}

impl Batch {
    pub fn records(&self) -> BatchIter<'_> {
        BatchIter { buf: &self.c, off: self.start }
    }
    /// bytes of its records
    pub fn len(&self) -> usize {
        self.c.len() - self.start
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Its bytes, to keep, and where the first record starts; its place among the chunks in flight is free at once.
    pub(crate) fn into_buf(mut self) -> (Vec<u8>, usize) {
        (std::mem::take(&mut *self.c), self.start)
    }
}

impl<'a> Iterator for BatchIter<'a> {
    type Item = Record<'a>;
    #[inline]
    fn next(&mut self) -> Option<Record<'a>> {
        if self.off + 4 > self.buf.len() {
            return None;
        }
        let n = u32::from_le_bytes(self.buf[self.off..self.off + 4].try_into().unwrap()) as usize;
        let rec = &self.buf[self.off + 4..self.off + 4 + n];
        self.off += 4 + n;
        Some(Record(rec))
    }
}

/// The header of a BAM and its length in decompressed bytes (the records start after it).
pub(crate) fn read_header(path: &Path) -> Result<(Header, usize)> {
    let mut r = he_zip::reader(std::fs::File::open(path).map_err(|e| anyhow!("open {}: {e}", path.display()))?)?;
    let mut data = Vec::new();
    loop {
        let at = data.len();
        data.resize(at + (64 << 10), 0);
        let n = r.read(&mut data[at..])?;
        data.truncate(at + n);
        if let Some(x) = parse_header(&data)? {
            return Ok(x);
        }
        if n == 0 {
            bail!("{}: BAM ended before its header was complete", path.display());
        }
    }
}

/// The header of a BAM alone.
pub fn header(path: &Path) -> Result<Header> {
    Ok(read_header(path)?.0)
}

/// inflated bytes of a chunk before its first record is guessed (the guess looks at its first 128 KiB, `first_record`)
const GUESS_AT: usize = 1 << 18;

/// the inflated chunks of a BAM, each with the guess of where its records lie, made while it is inflated (`bytes`: the chunk so far)
fn look(n_ref: i32) -> impl Fn(&mut Guess, &[u8], bool) + Send + Sync + 'static {
    move |g, bytes, last| match g {
        Some((_, cut)) => *cut = whole(bytes, *cut),
        None if bytes.len() >= GUESS_AT || last => *g = first_record(bytes, n_ref).map(|s| (s, whole(bytes, s))),
        None => {}
    }
}

impl<W: Work> Default for Ahead<W> {
    fn default() -> Self {
        Ahead { start: None, tried: false, cut: 0, run: None, out: None }
    }
}

/// `look` that also works the records it walks (a run from the guessed start). The chunk that starts the file (the header) is not
/// worked ahead; a record whose fields do not fit its length gives the guess up.
fn look_work<W: Work>(n_ref: i32, w: Arc<W>) -> impl Fn(&mut Ahead<W>, &[u8], bool) + Send + Sync + 'static {
    let ahead = w.ahead();
    move |a, bytes, last| {
        if !a.tried {
            if bytes.len() < GUESS_AT && !last {
                return;
            }
            a.tried = true;
            a.start = first_record(bytes, n_ref);
            a.cut = a.start.unwrap_or(0);
            if ahead && a.start.is_some() && !bytes.starts_with(b"BAM\x01") {
                a.run = Some(w.begin());
            }
        }
        if a.start.is_none() {
            return;
        }
        let mut o = a.cut;
        while o + 4 <= bytes.len() {
            let n = u32::from_le_bytes(bytes[o..o + 4].try_into().unwrap()) as usize;
            if o + 4 + n > bytes.len() {
                break;
            }
            if let Some(r) = a.run.as_mut() {
                let rec = &bytes[o + 4..o + 4 + n];
                if !fits(rec) {
                    (a.start, a.run) = (None, None);
                    return;
                }
                w.record(r, Record(rec));
            }
            o += 4 + n;
        }
        a.cut = o;
        if last {
            a.out = a.run.take().map(|r| w.finish(r));
        }
    }
}

/// The fields of a record fit its length (a record read at a wrong start rarely does).
pub(crate) fn fits(r: &[u8]) -> bool {
    if r.len() < 32 {
        return false;
    }
    let l_seq = i32::from_le_bytes(r[16..20].try_into().unwrap());
    let n_cig = u16::from_le_bytes([r[12], r[13]]) as usize;
    l_seq >= 0 && 32 + r[8] as usize + 4 * n_cig + (l_seq as usize).div_ceil(2) + l_seq as usize <= r.len()
}

/// Read the BAM's header (here, at once), then stream its records into `w` as tasks of `group` (see `Work`). Returns the header.
/// The stream is over when the group is idle.
pub fn stream_work<W: Work>(path: &Path, opts: &StreamOpts, group: &Group, w: Arc<W>) -> Result<Header> {
    let (header, skip) = read_header(path)?;
    let lead = Mutex::new(Lead { skip, tail: Vec::new(), seq: 0, done: false, whole_places: w.whole_places() && !w.ahead(), w: w.clone(), group: group.clone() });
    he_zip::chunks_to(path, opts.batch_bytes.max(1 << 12), look_work(header.refs.len() as i32, w), group, move |c| {
        let mut l = lead.lock().unwrap();
        if l.done {
            return;
        }
        let r = match c {
            Ok(Some(c)) => l.take(c),
            Ok(None) => {
                l.done = true;
                l.end()
            }
            Err(e) => Err(e.into()),
        };
        if let Err(e) = r {
            l.done = true;
            l.w.fail(e);
        }
    })?;
    Ok(header)
}

impl<W: Work> Lead<W> {
    /// The next chunk in order: the records that crossed into it, then its own.
    fn take(&mut self, mut c: he_zip::Chunk<Ahead<W>>) -> Result<()> {
        let mut h = 0;
        if self.skip > 0 {
            if self.skip >= c.len() {
                self.skip -= c.len();
                return Ok(());
            }
            h = std::mem::take(&mut self.skip);
        } else if !self.tail.is_empty() {
            // the head of this chunk completes the records begun in the ones before
            loop {
                let cut = whole(&self.tail, 0);
                if cut == self.tail.len() {
                    break;
                }
                if h == c.len() {
                    // a record longer than the chunk: it goes on in the next
                    return Ok(());
                }
                let have = self.tail.len() - cut;
                let need = if have < 4 { 4 - have } else { 4 + u32::from_le_bytes(self.tail[cut..cut + 4].try_into().unwrap()) as usize - have };
                let take = need.min(c.len() - h);
                self.tail.extend_from_slice(&c[h..h + take]);
                h += take;
            }
            if self.whole_places {
                // the place the crossing records end with goes on as long as this chunk's records keep it
                let g = last_place(&self.tail, 0, self.tail.len());
                if g < self.tail.len() {
                    let key = place(&self.tail, g);
                    let mut o = h;
                    loop {
                        if o + 4 > c.len() || o + 4 + rec_len(&c, o) > c.len() {
                            // the place may go on in the next chunk
                            self.tail.extend_from_slice(&c[h..]);
                            return Ok(());
                        }
                        if place(&c, o) != key {
                            break;
                        }
                        o += 4 + rec_len(&c, o);
                    }
                    self.tail.extend_from_slice(&c[h..o]);
                    h = o;
                }
            }
            let t = std::mem::take(&mut self.tail);
            self.work(move |w| run_of(w, &t, 0, t.len()));
        }
        let a = std::mem::take(&mut c.look);
        let guessed = a.start == Some(h);
        let mut cut = if guessed { a.cut } else { whole(&c, h) };
        if self.whole_places {
            cut = last_place(&c, h, cut);
        }
        self.tail = c[cut..].to_vec();
        if cut > h {
            match a.out.filter(|_| guessed) {
                Some(out) => {
                    drop(c);
                    let (w, seq) = (self.w.clone(), self.next());
                    self.group.spawn(he_par::NORMAL, "bam-commit", move || w.commit(out, seq));
                }
                None => self.work(move |w| run_of(w, &c, h, cut)),
            }
        }
        Ok(())
    }

    /// The next run's number.
    fn next(&mut self) -> u64 {
        self.seq += 1;
        self.seq - 1
    }

    /// A run worked here (on a task), then committed.
    fn work(&mut self, run: impl FnOnce(&W) -> W::Out + Send + 'static) {
        let (w, seq) = (self.w.clone(), self.next());
        self.group.spawn(he_par::NORMAL, "bam-run", move || {
            let out = run(&w);
            w.commit(out, seq)
        });
    }

    /// The end of the file.
    fn end(&mut self) -> Result<()> {
        if self.skip > 0 {
            bail!("BAM ended inside its header");
        }
        if whole(&self.tail, 0) < self.tail.len() {
            bail!("BAM truncated inside a record");
        }
        if !self.tail.is_empty() {
            // the last place of the file (`whole_places`)
            let t = std::mem::take(&mut self.tail);
            self.work(move |w| run_of(w, &t, 0, t.len()));
        }
        Ok(())
    }
}

impl<W: Work> Feed<W> {
    pub fn new(group: &Group, w: Arc<W>) -> Feed<W> {
        let whole_places = w.whole_places() && !w.ahead();
        Feed { tail: Vec::new(), seq: 0, whole_places, w, group: group.clone(), flight: Default::default(), limit: 2 * group.pool().width() + 2 }
    }

    /// The next records in order: whole records, each `[u32 block_size][body]`.
    pub fn push(&mut self, buf: Vec<u8>) -> Result<()> {
        let mut b = if self.tail.is_empty() {
            buf
        } else {
            let mut t = std::mem::take(&mut self.tail);
            t.extend_from_slice(&buf);
            t
        };
        if whole(&b, 0) != b.len() {
            bail!("records handed to a scan end inside a record");
        }
        if self.whole_places {
            let cut = last_place(&b, 0, b.len());
            self.tail = b[cut..].to_vec();
            b.truncate(cut);
        }
        if !b.is_empty() {
            self.run(b);
        }
        Ok(())
    }

    /// The last records (a place held back); the runs end on the group's tasks.
    pub fn end(mut self) {
        let t = std::mem::take(&mut self.tail);
        if !t.is_empty() {
            self.run(t);
        }
    }

    fn run(&mut self, b: Vec<u8>) {
        use std::sync::atomic::Ordering::{AcqRel, Acquire};
        let (pool, f, limit) = (self.group.pool().clone(), self.flight.clone(), self.limit);
        pool.help_until(|| f.load(Acquire) < limit);
        f.fetch_add(1, AcqRel);
        let (w, seq) = (self.w.clone(), self.seq);
        self.seq += 1;
        self.group.spawn(he_par::NORMAL, "feed-run", move || {
            let out = run_of(&*w, &b, 0, b.len());
            w.commit(out, seq);
            f.fetch_sub(1, AcqRel);
            pool.wake();
        });
    }
}

/// The length of the record at `o` (after its length field).
fn rec_len(b: &[u8], o: usize) -> usize {
    u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize
}

/// (reference, start) of the whole record at `o`; None for an unplaced one.
fn place(b: &[u8], o: usize) -> Option<(i32, i32)> {
    let r = Record(&b[o + 4..o + 4 + rec_len(b, o)]);
    (r.ref_id() >= 0).then(|| (r.ref_id(), r.pos()))
}

/// Where the records of the last place of the whole records `b[from..to]` begin; `to` when the last record is unplaced.
fn last_place(b: &[u8], from: usize, to: usize) -> usize {
    let (mut o, mut at, mut key) = (from, to, None);
    while o < to {
        let k = place(b, o);
        if k.is_none() || k != key {
            at = o;
        }
        key = k;
        o += 4 + rec_len(b, o);
    }
    if key.is_none() {
        to
    } else {
        at
    }
}

/// The records of `b[from..to]` (whole ones) as one run.
fn run_of<W: Work>(w: &W, b: &[u8], from: usize, to: usize) -> W::Out {
    let mut r = w.begin();
    for rec in (BatchIter { buf: &b[..to], off: from }) {
        w.record(&mut r, rec);
    }
    w.finish(r)
}

impl BamStream {
    /// The stream on the process's pool, read as an iterator.
    pub fn open(path: impl AsRef<Path>, opts: &StreamOpts) -> Result<BamStream> {
        let p = path.as_ref();
        let (header, skip) = read_header(p)?;
        let c = he_zip::chunks_with(p, opts.batch_bytes.max(1 << 12), look(header.refs.len() as i32))?;
        Ok(BamStream { header, c, f: Framer { skip, prev: None, seq: 0 }, done: false })
    }
}

impl Iterator for BamStream {
    type Item = Result<Batch>;
    fn next(&mut self) -> Option<Result<Batch>> {
        while !self.done {
            let r = match self.c.next() {
                Some(Ok(c)) => self.f.take(c),
                Some(Err(e)) => Err(e.into()),
                None => {
                    self.done = true;
                    self.f.end()
                }
            };
            match r {
                Ok(Some(b)) => return Some(Ok(b)),
                Ok(None) => {}
                Err(e) => {
                    self.done = true;
                    return Some(Err(e));
                }
            }
        }
        None
    }
}

impl Framer {
    /// The next chunk in order: the batch it completes, if one.
    fn take(&mut self, mut d: he_zip::Chunk<Guess>) -> Result<Option<Batch>> {
        let mut h = 0;
        if self.skip > 0 {
            if self.skip >= d.len() {
                self.skip -= d.len();
                return Ok(None);
            }
            h = std::mem::take(&mut self.skip);
        } else if let Some(p) = self.prev.as_mut() {
            // the head of this chunk completes the last record of the one before
            while p.cut < p.c.len() && h < d.len() {
                let have = p.c.len() - p.cut;
                let need = if have < 4 { 4 - have } else { 4 + u32::from_le_bytes(p.c[p.cut..p.cut + 4].try_into().unwrap()) as usize - have };
                let take = need.min(d.len() - h);
                p.c.extend_from_slice(&d[h..h + take]);
                h += take;
                p.cut = whole(&p.c, p.cut);
            }
            if p.cut < p.c.len() {
                // a record longer than the chunk: it goes on in the next
                return Ok(None);
            }
        }
        let out = self.prev.take().and_then(|p| self.batch(p));
        let cut = match d.look {
            Some((s, c)) if s == h => c,
            _ => whole(&d, h),
        };
        d.look = None;
        self.prev = Some(Pending { c: d, start: h, cut });
        Ok(out)
    }

    /// The end of the file: the last batch.
    fn end(&mut self) -> Result<Option<Batch>> {
        if self.skip > 0 {
            bail!("BAM ended inside its header");
        }
        match self.prev.take() {
            Some(p) if p.cut != p.c.len() => Err(anyhow!("BAM truncated inside a record")),
            Some(p) => Ok(self.batch(p)),
            None => Ok(None),
        }
    }

    fn batch(&mut self, p: Pending) -> Option<Batch> {
        (p.cut > p.start).then(|| {
            self.seq += 1;
            Batch { seq: self.seq - 1, c: p.c, start: p.start }
        })
    }
}

/// The end of the whole records of `b` from `from` on.
fn whole(b: &[u8], from: usize) -> usize {
    let mut o = from;
    while o + 4 <= b.len() {
        let n = u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
        if o + 4 + n > b.len() {
            break;
        }
        o += 4 + n;
    }
    o
}

/// A record may start at `o`: its fixed fields fit its length (ids among the references, the name printable and ended by NUL).
fn plausible(b: &[u8], o: usize, n_ref: i32) -> bool {
    if o + 40 > b.len() {
        return false;
    }
    let at = |i: usize| u32::from_le_bytes(b[o + i..o + i + 4].try_into().unwrap());
    let bs = at(0) as usize;
    let (rid, pos, l_seq, mrid) = (at(4) as i32, at(8) as i32, at(20) as i32, at(24) as i32);
    let l_name = b[o + 12] as usize;
    let n_cig = u16::from_le_bytes([b[o + 16], b[o + 17]]) as usize;
    let id = |r: i32| (-1..n_ref).contains(&r);
    if bs < 32 || bs > 1 << 28 || l_name == 0 || l_seq < 0 || pos < -1 || !id(rid) || !id(mrid) {
        return false;
    }
    if 32 + l_name + 4 * n_cig + (l_seq as usize).div_ceil(2) + l_seq as usize > bs {
        return false;
    }
    let nul = o + 36 + l_name - 1;
    nul >= b.len() || (b[nul] == 0 && b[o + 36..nul].iter().all(|&c| c > b' ' && c < 0x7f))
}

/// The guess of a chunk's first record: the first offset where four records in a row (or all up to the chunk's end) look whole.
fn first_record(b: &[u8], n_ref: i32) -> Option<usize> {
    (0..b.len().min(1 << 17)).find(|&s| {
        let mut o = s;
        for _ in 0..4 {
            if o + 4 > b.len() {
                return true;
            }
            if !plausible(b, o, n_ref) {
                return false;
            }
            o += 4 + u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
        }
        true
    })
}

fn parse_header(b: &[u8]) -> Result<Option<(Header, usize)>> {
    if b.len() < 12 {
        return Ok(None);
    }
    if &b[..4] != b"BAM\x01" {
        return Err(anyhow!("not a BAM file (bad magic)"));
    }
    let l_text = u32::from_le_bytes(b[4..8].try_into().unwrap()) as usize;
    let mut o = 8 + l_text;
    if b.len() < o + 4 {
        return Ok(None);
    }
    let text = String::from_utf8_lossy(&b[8..8 + l_text]).trim_end_matches('\0').to_string();
    let n_ref = u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
    o += 4;
    let mut refs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        if b.len() < o + 4 {
            return Ok(None);
        }
        let l_name = u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
        if b.len() < o + 4 + l_name + 4 {
            return Ok(None);
        }
        let name = String::from_utf8_lossy(&b[o + 4..o + 4 + l_name - 1]).to_string();
        let len = u32::from_le_bytes(b[o + 4 + l_name..o + 8 + l_name].try_into().unwrap());
        refs.push((name, len));
        o += 8 + l_name;
    }
    Ok(Some((Header { text, refs }, o)))
}
