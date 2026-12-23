//! The index (`.bai`) of a BAM file that has none. The records are read as the scan reads them (`stream_work`): every run makes
//! the marks of its own stretch, in bytes from its start; joined in order, a table of the BGZF blocks turns them into file offsets.
use crate::record::{flag, Record};
use crate::write::{beside, bin, index, Marks, RefIndex};
use crate::{stream_work, StreamOpts, Work};
use anyhow::{bail, ensure, Context, Result};
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex};

/// A run of records
#[derive(Default)]
struct Run {
    /// by reference, in order
    refs: Vec<(i32, Marks)>,
    bytes: u64,
    records: u64,
    no_place: u64,
    /// its first and its last place (records without a reference come last)
    first: Option<(u32, i32)>,
    last: (u32, i32),
    unsorted: bool,
}

#[derive(Default)]
struct Indexer {
    runs: Mutex<Vec<(u64, Run)>>,
    err: Mutex<Option<anyhow::Error>>,
}

impl Work for Indexer {
    type Run = Run;
    type Out = Run;
    fn begin(&self) -> Run {
        Run::default()
    }
    fn record(&self, r: &mut Run, rec: Record<'_>) {
        let (from, to) = (r.bytes, r.bytes + 4 + rec.0.len() as u64);
        r.bytes = to;
        r.records += 1;
        let here = (rec.ref_id() as u32, rec.pos());
        r.unsorted |= r.first.is_some() && here < r.last;
        r.first.get_or_insert(here);
        r.last = here;
        if rec.ref_id() < 0 {
            r.no_place += 1;
            return;
        }
        if r.refs.last().is_none_or(|x| x.0 != rec.ref_id()) {
            r.refs.push((rec.ref_id(), Marks::default()));
        }
        let m = &mut r.refs.last_mut().unwrap().1;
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
    fn finish(&self, r: Run) -> Run {
        r
    }
    fn commit(&self, r: Run, seq: u64) {
        self.runs.lock().unwrap().push((seq, r));
    }
    fn fail(&self, e: anyhow::Error) {
        self.err.lock().unwrap().get_or_insert(e);
    }
}

/// Where every BGZF block starts: in the inflated bytes and in the file; the end of both last.
fn blocks(path: &Path) -> Result<Vec<(u64, u64)>> {
    let mut f = std::fs::File::open(path)?;
    let size = f.metadata()?.len();
    let (mut v, mut raw, mut at) = (Vec::new(), 0u64, 0u64);
    // the size of a block stands in its header, that of its content at its end, right before the next header
    let mut h = [0u8; 22];
    f.read_exact(&mut h[4..])?;
    loop {
        ensure!(h[4..8] == [0x1f, 0x8b, 8, 4] && h[16..20] == [b'B', b'C', 2, 0], "not a BGZF file");
        v.push((raw, at));
        at += u16::from_le_bytes([h[20], h[21]]) as u64 + 1;
        ensure!(at <= size, "the file ends inside a block");
        f.seek(SeekFrom::Start(at - 4))?;
        let n = if at == size { 4 } else { 22 };
        f.read_exact(&mut h[..n]).context("the file ends inside a block")?;
        raw += u32::from_le_bytes(h[..4].try_into().unwrap()) as u64;
        if at == size {
            v.push((raw, at));
            return Ok(v);
        }
    }
}

/// Index `path` into `path`.bai; the number of its records.
pub fn write(path: &Path) -> Result<u64> {
    make(path).with_context(|| path.display().to_string())
}

fn make(path: &Path) -> Result<u64> {
    let ix = Arc::new(Indexer::default());
    let group = he_par::global().group();
    let head = stream_work(path, &StreamOpts::default(), &group, ix.clone())?;
    let table = blocks(path);
    group.wait();
    if let Some(e) = ix.err.lock().unwrap().take() {
        return Err(e);
    }
    let table = table?;
    ensure!(head.refs.iter().all(|r| r.1 <= 1 << 29), "a reference is longer than a .bai can hold (512 Mb)");
    let mut runs = std::mem::take(&mut *ix.runs.lock().unwrap());
    runs.sort_unstable_by_key(|r| r.0);
    let mut refs: Vec<RefIndex> = head.refs.iter().map(|_| RefIndex::default()).collect();
    let (mut n, mut no_place, mut last) = (0, 0, (0, i32::MIN));
    let mut start = crate::stream::read_header(path)?.1 as u64;
    for (_, r) in &runs {
        ensure!(!r.unsorted && r.first.is_none_or(|f| f >= last), "not sorted by coordinate");
        last = r.last;
        for (id, m) in &r.refs {
            let Some(x) = refs.get_mut(*id as usize) else { bail!("a record names a reference that the header does not have") };
            x.add(m, |b| {
                let b = start + b;
                // of blocks that start at one byte the first (all but the last of them are empty)
                let i = table.partition_point(|t| t.0 < b);
                let k = table[if table[i].0 == b { i } else { i - 1 }];
                k.1 << 16 | (b - k.0)
            });
        }
        (n, no_place, start) = (n + r.records, no_place + r.no_place, start + r.bytes);
    }
    let bai = beside(path, ".bai");
    std::fs::write(&bai, index(&refs, no_place)).with_context(|| bai.display().to_string())?;
    Ok(n)
}
