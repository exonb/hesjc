//! Writing a coordinate-sorted BAM file and its index (`.bai`) in one go. The records come in pieces (`Raw`), encoded and compressed
//! apart (`Raw::pack`) on any thread, and joined in order (`BamOut::add`): a piece starts a BGZF block of its own, so what the index
//! needs of it are offsets inside the piece until its place in the file is known.
use crate::record::{flag, Record};
use anyhow::{Context, Result};
use he_zip::{bgzf_block, Level, BGZF_BLOCK, BGZF_END};
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// The fixed fields of a record
#[derive(Clone, Copy, Debug, Default)]
pub struct Core {
    pub ref_id: i32,
    pub pos: i32,
    /// end on the reference, exclusive
    pub end: i32,
    pub mapq: u8,
    pub flag: u16,
    pub mate_ref: i32,
    pub mate_pos: i32,
    pub tlen: i32,
}

/// Records in the order of the file, not compressed yet
#[derive(Default)]
pub struct Raw {
    b: Vec<u8>,
    marks: Stretch,
}

/// What the index needs of a run of records, by reference in order; records without one come last
#[derive(Default)]
pub(crate) struct Stretch {
    pub(crate) refs: Vec<(i32, Marks)>,
    pub(crate) no_place: u64,
}

impl Stretch {
    fn of(&mut self, id: i32) -> &mut Marks {
        if self.refs.last().is_none_or(|x| x.0 != id) {
            self.refs.push((id, Marks::default()));
        }
        &mut self.refs.last_mut().unwrap().1
    }
    /// The record in bytes `from..to` of the run.
    pub(crate) fn see(&mut self, rec: Record<'_>, from: u64, to: u64) {
        if rec.ref_id() < 0 {
            self.no_place += 1;
            return;
        }
        let m = self.of(rec.ref_id());
        let s = rec.pos().max(0);
        let e = if rec.flag() & flag::UNMAPPED == 0 {
            m.n += 1;
            s + rec.ref_len().max(1) as i32
        } else {
            m.unmapped += 1;
            s + 1
        };
        m.see(bin(s, e), s, e, from, to);
    }
    fn records(&self) -> u64 {
        self.no_place + self.refs.iter().map(|x| x.1.n + x.1.unmapped).sum::<u64>()
    }
}

/// What the index needs of a run of records of one reference, in bytes from the start of the run
#[derive(Default)]
pub(crate) struct Marks {
    /// mapped records, and unmapped ones placed here
    pub(crate) n: u64,
    pub(crate) unmapped: u64,
    /// (bin, from, to)
    bins: Vec<(u32, u64, u64)>,
    /// the last chunk of a bin, and the bin seen last
    last: HashMap<u32, usize>,
    now: (u32, usize),
    /// (window of 16 kb, first record over it)
    windows: Vec<(u32, u64)>,
}

impl Marks {
    /// The record in bytes `from..to` lies on [s, e); the starts ascend.
    pub(crate) fn see(&mut self, bin: u32, s: i32, e: i32, from: u64, to: u64) {
        let i = if !self.bins.is_empty() && self.now.0 == bin { Some(self.now.1) } else { self.last.get(&bin).copied() };
        let i = match i {
            // chunks of a bin less than a block apart are read together anyway
            Some(i) if from - self.bins[i].2 < BGZF_BLOCK as u64 => {
                self.bins[i].2 = to;
                i
            }
            _ => {
                self.last.insert(bin, self.bins.len());
                self.bins.push((bin, from, to));
                self.bins.len() - 1
            }
        };
        self.now = (bin, i);
        // the windows seen reach without a gap from this start to the last one seen
        let (a, z) = (s as u32 >> 14, (e - 1).max(s) as u32 >> 14);
        let next = self.windows.last().map_or(a, |w| a.max(w.0 + 1));
        self.windows.extend((next..=z).map(|w| (w, from)));
    }
}

/// A compressed piece
pub struct Piece {
    z: Vec<u8>,
    /// where its BGZF blocks start in `z`, and its end
    blocks: Vec<u32>,
    /// its bytes before the compression
    size: u64,
    marks: Stretch,
}

impl Piece {
    pub fn records(&self) -> u64 {
        self.marks.records()
    }
}

/// The bin of [s, e) (SAM specification, 5.3)
pub(crate) fn bin(s: i32, e: i32) -> u32 {
    let (s, e) = (s as u32, (e - 1).max(s) as u32);
    [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)].iter().find(|x| s >> x.0 == e >> x.0).map_or(0, |x| x.1 + (s >> x.0))
}

impl Raw {
    pub fn with_capacity(bytes: usize) -> Raw {
        Raw { b: Vec::with_capacity(bytes), ..Default::default() }
    }
    /// A record as another file has it, its length field included.
    pub fn copy(&mut self, rec: &[u8]) {
        let from = self.b.len() as u64;
        self.b.extend_from_slice(rec);
        self.marks.see(Record(&rec[4..]), from, self.b.len() as u64);
    }
    pub fn len(&self) -> usize {
        self.b.len()
    }
    pub fn is_empty(&self) -> bool {
        self.b.is_empty()
    }
    /// One record; `tail`: its CIGAR, bases, qualities and tags as the file has them.
    pub fn push(&mut self, c: &Core, name: &[u8], n_cigar: u16, l_seq: u32, tail: &[u8]) {
        let (from, bin) = (self.b.len() as u64, bin(c.pos, c.end));
        let b = &mut self.b;
        b.extend_from_slice(&((32 + name.len() + 1 + tail.len()) as u32).to_le_bytes());
        b.extend_from_slice(&c.ref_id.to_le_bytes());
        b.extend_from_slice(&c.pos.to_le_bytes());
        b.extend_from_slice(&[name.len() as u8 + 1, c.mapq]);
        b.extend_from_slice(&(bin as u16).to_le_bytes());
        b.extend_from_slice(&n_cigar.to_le_bytes());
        b.extend_from_slice(&c.flag.to_le_bytes());
        b.extend_from_slice(&l_seq.to_le_bytes());
        b.extend_from_slice(&c.mate_ref.to_le_bytes());
        b.extend_from_slice(&c.mate_pos.to_le_bytes());
        b.extend_from_slice(&c.tlen.to_le_bytes());
        b.extend_from_slice(name);
        b.push(0);
        b.extend_from_slice(tail);
        let to = b.len() as u64;
        let m = self.marks.of(c.ref_id);
        m.n += 1;
        m.see(bin, c.pos, c.end, from, to);
    }
    pub fn pack(self) -> Piece {
        self.pack_at(Level::Fast)
    }
    pub fn pack_at(self, level: Level) -> Piece {
        let (mut z, mut blocks) = (Vec::with_capacity(self.b.len() / 4), vec![0]);
        for p in self.b.chunks(BGZF_BLOCK) {
            bgzf_block(p, level, &mut z);
            blocks.push(z.len() as u32);
        }
        Piece { z, blocks, size: self.b.len() as u64, marks: self.marks }
    }
}

/// The index of one reference
#[derive(Default)]
pub(crate) struct RefIndex {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    windows: Vec<u64>,
    n: u64,
    unmapped: u64,
    from: u64,
    to: u64,
}

impl RefIndex {
    /// The next records of the reference; `at`: the virtual offset of a byte of their run.
    pub(crate) fn add(&mut self, m: &Marks, at: impl Fn(u64) -> u64) {
        for &(bin, a, z) in &m.bins {
            if self.n + self.unmapped == 0 && self.to == 0 {
                self.from = at(a);
            }
            self.to = self.to.max(at(z));
            let v = self.bins.entry(bin).or_default();
            match v.last_mut() {
                // from the block the last one ends in
                Some(c) if at(a) >> 16 == c.1 >> 16 => c.1 = at(z),
                _ => v.push((at(a), at(z))),
            }
        }
        for &(w, a) in &m.windows {
            if self.windows.len() <= w as usize {
                self.windows.resize(w as usize + 1, 0);
            }
            if self.windows[w as usize] == 0 {
                self.windows[w as usize] = at(a);
            }
        }
        self.n += m.n;
        self.unmapped += m.unmapped;
    }
}

enum To {
    /// the file, under a temporary name until it is complete
    File(BufWriter<File>, PathBuf),
    /// a pipe: no index, which needs a file to point into
    Stream(Box<dyn Write + Send>),
}

impl To {
    fn put(&mut self, b: &[u8]) -> std::io::Result<()> {
        match self {
            To::File(w, _) => w.write_all(b),
            To::Stream(w) => w.write_all(b),
        }
    }
}

/// A BAM being written, to a file (it gets its name in `finish`) or to a stream.
pub struct BamOut {
    to: To,
    off: u64,
    refs: Vec<RefIndex>,
    /// records without a reference
    no_place: u64,
    /// a `.bai` cannot address a reference longer than 512 Mb
    indexed: bool,
}

pub(crate) fn beside(p: &Path, ext: &str) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(ext);
    s.into()
}

impl BamOut {
    /// `text`: the SAM header, its @SQ lines those of `refs`
    pub fn create(path: &Path, text: &str, refs: &[(String, u32)]) -> Result<BamOut> {
        let tmp = beside(path, ".tmp");
        let w = BufWriter::with_capacity(1 << 20, File::create(&tmp).with_context(|| tmp.display().to_string())?);
        Self::begin(To::File(w, path.into()), text, refs)
    }
    /// As `create`, the bytes going to `w` in order.
    pub fn stream(w: Box<dyn Write + Send>, text: &str, refs: &[(String, u32)]) -> Result<BamOut> {
        Self::begin(To::Stream(w), text, refs)
    }
    fn begin(mut to: To, text: &str, refs: &[(String, u32)]) -> Result<BamOut> {
        let mut h = b"BAM\x01".to_vec();
        h.extend_from_slice(&(text.len() as u32).to_le_bytes());
        h.extend_from_slice(text.as_bytes());
        h.extend_from_slice(&(refs.len() as u32).to_le_bytes());
        for (n, l) in refs {
            h.extend_from_slice(&(n.len() as u32 + 1).to_le_bytes());
            h.extend_from_slice(n.as_bytes());
            h.push(0);
            h.extend_from_slice(&l.to_le_bytes());
        }
        let mut z = Vec::new();
        h.chunks(BGZF_BLOCK).for_each(|p| bgzf_block(p, Level::Default, &mut z));
        to.put(&z)?;
        let indexed = matches!(to, To::File(..)) && refs.iter().all(|r| r.1 <= 1 << 29);
        Ok(BamOut { to, off: z.len() as u64, refs: refs.iter().map(|_| RefIndex::default()).collect(), no_place: 0, indexed })
    }
    /// The next piece.
    pub fn add(&mut self, p: &Piece) -> Result<()> {
        if p.size == 0 {
            return Ok(());
        }
        self.to.put(&p.z)?;
        if !self.indexed {
            return Ok(());
        }
        // a virtual offset: the block in the file and the byte inside it; the end of the piece is the start of the next block
        let at = |x: u64| if x == p.size { (self.off + p.z.len() as u64) << 16 } else { (self.off + p.blocks[(x / BGZF_BLOCK as u64) as usize] as u64) << 16 | x % BGZF_BLOCK as u64 };
        for (id, m) in &p.marks.refs {
            self.refs.get_mut(*id as usize).context("a record names a reference that the header does not have")?.add(m, at);
        }
        self.no_place += p.marks.no_place;
        self.off += p.z.len() as u64;
        Ok(())
    }
    /// End the file and write its index beside it; false without one (a stream, or a reference too long for it).
    pub fn finish(mut self) -> Result<bool> {
        self.to.put(&BGZF_END)?;
        let (w, path) = match self.to {
            To::File(w, path) => (w, path),
            To::Stream(mut w) => {
                w.flush()?;
                return Ok(false);
            }
        };
        w.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        let bai = beside(&path, ".bai");
        // an index of an earlier file of this name must not outlive it
        if bai.exists() {
            std::fs::remove_file(&bai)?;
        }
        std::fs::rename(beside(&path, ".tmp"), &path)?;
        if self.indexed {
            std::fs::write(&bai, index(&self.refs, self.no_place)).with_context(|| bai.display().to_string())?;
        }
        Ok(self.indexed)
    }
}

/// The bytes of a `.bai` (SAM specification, 5.2), with the pseudo-bin of the read counts; `no_place`: records without a reference
pub(crate) fn index(refs: &[RefIndex], no_place: u64) -> Vec<u8> {
    let mut b = b"BAI\x01".to_vec();
    let int = |b: &mut Vec<u8>, x: usize| b.extend_from_slice(&(x as u32).to_le_bytes());
    let long = |b: &mut Vec<u8>, x: u64| b.extend_from_slice(&x.to_le_bytes());
    int(&mut b, refs.len());
    for r in refs {
        int(&mut b, r.bins.len() + (r.n + r.unmapped > 0) as usize);
        for (bin, chunks) in &r.bins {
            int(&mut b, *bin as usize);
            int(&mut b, chunks.len());
            chunks.iter().flat_map(|c| [c.0, c.1]).for_each(|x| long(&mut b, x));
        }
        if r.n + r.unmapped > 0 {
            int(&mut b, 37450);
            int(&mut b, 2);
            [r.from, r.to, r.n, r.unmapped].into_iter().for_each(|x| long(&mut b, x));
        }
        int(&mut b, r.windows.len());
        // a window without a record points to the one before
        r.windows.iter().scan(0, |last, &w| { *last = if w > 0 { w } else { *last }; Some(*last) }).for_each(|x| long(&mut b, x));
    }
    long(&mut b, no_place);
    b
}
