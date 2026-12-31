//! Coordinate sorting of BAM records with a memory budget. The sorted records go out raw, in order (`finish`): to a BAM file, to
//! the scan of a `.sjc`, or both.
//!
//! Records arrive in chunks (raw BAM records + (sort key, offset)). While the buffered bytes stay
//! under half the budget everything is sorted in memory; otherwise each half-budget buffer is sorted
//! and written to a temporary BGZF run file by a background thread (one at a time, so the buffer being
//! filled and the one being written together stay within the budget, and the caller never stalls on
//! it). A run is written as segments of SEG records, each compressed on its own and indexed (first
//! key, file offset), so the final merge splits the key space into ranges of about equal size and
//! merges the ranges in parallel, each reading only its segments of every run (the single-threaded
//! k-way merge was a third of a whole-sample run). Ties keep arrival order (chunk order, then offset;
//! across runs, run order; equal keys never span two ranges), so the output is the same either way.

use crate::bam;
use anyhow::{Context, Result};
use he_par::prelude::*;
use std::collections::BinaryHeap;
use std::io::Write;
use std::path::{Path, PathBuf};

/// records per independently compressed segment of a run
const SEG: usize = 4096;
/// bytes of the pieces `finish` hands out from memory (a scan batch)
const OUT: usize = 8 << 20;

/// a segment of a run: first key, file offset and length (compressed), raw bytes
#[derive(Clone, Copy)]
struct Seg {
    key: u64,
    off: u64,
    len: u64,
    raw: u64,
}

struct Run {
    path: PathBuf,
    segs: Vec<Seg>,
}

pub(crate) struct Sorter {
    budget: usize,
    prefix: PathBuf,
    bufs: Vec<Vec<u8>>,
    /// (key, chunk, offset)
    keys: Vec<(u64, u32, u32)>,
    bytes: usize,
    runs: Vec<Run>,
    /// the run being written in the background
    writing: Option<std::thread::JoinHandle<Result<Run>>>,
}

/// sort key of the record at buf[off]: (reference id, position + 1); unmapped (-1, -1) sort last
fn rec_key(buf: &[u8], off: usize) -> u64 {
    let r = i32::from_le_bytes(buf[off + 4..off + 8].try_into().unwrap());
    let p = i32::from_le_bytes(buf[off + 8..off + 12].try_into().unwrap());
    ((r as u32 as u64) << 32) | (p + 1) as u32 as u64
}

impl Sorter {
    pub(crate) fn new(budget: usize, prefix: &Path) -> Self {
        Sorter { budget, prefix: prefix.to_path_buf(), bufs: vec![], keys: vec![], bytes: 0, runs: vec![], writing: None }
    }

    pub(crate) fn push(&mut self, buf: Vec<u8>, keys: &[(u64, u32)]) -> Result<()> {
        let c = self.bufs.len() as u32;
        self.keys.extend(keys.iter().map(|&(k, off)| (k, c, off)));
        self.bytes += buf.len();
        self.bufs.push(buf);
        if self.bytes > self.budget / 2 {
            self.spill()?;
        }
        Ok(())
    }

    /// wait for the run being written
    fn settle(&mut self) -> Result<()> {
        if let Some(h) = self.writing.take() {
            self.runs.push(h.join().map_err(|_| anyhow::anyhow!("sort run writer panicked"))??);
        }
        Ok(())
    }

    fn spill(&mut self) -> Result<()> {
        if self.keys.is_empty() {
            return Ok(());
        }
        self.settle()?;
        let p = self.prefix.with_extension(format!("sort{}.tmp", self.runs.len()));
        // temporary runs are read once, by the merge: the fastest level (the output keeps its own)
        let (mut keys, bufs) = (std::mem::take(&mut self.keys), std::mem::take(&mut self.bufs));
        self.bytes = 0;
        self.writing = Some(std::thread::spawn(move || -> Result<Run> {
            let mut f = std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(&p).with_context(|| format!("creating {}", p.display()))?);
            let (mut segs, mut off) = (vec![], 0u64);
            for (key, raw, b) in sorted_segs(&mut keys, &bufs, |r| bam::compress(&r, he_zip::Level::Fastest)) {
                f.write_all(&b)?;
                segs.push(Seg { key, off, len: b.len() as u64, raw });
                off += b.len() as u64;
            }
            // a complete BGZF file: its reader (he_zip) checks the end-of-file marker
            f.write_all(&bam::EOF)?;
            f.flush()?;
            Ok(Run { path: p, segs })
        }));
        Ok(())
    }

    /// All records in coordinate order, handed to `out` in pieces of whole records (about `OUT` bytes or more).
    pub(crate) fn finish(mut self, out: &mut dyn FnMut(Vec<u8>) -> Result<()>) -> Result<()> {
        if self.runs.is_empty() && self.writing.is_none() {
            let segs = sorted_segs(&mut self.keys, &self.bufs, |r| r);
            self.bufs = vec![];
            let mut piece = Vec::with_capacity(OUT + (1 << 21));
            for (_, _, r) in segs {
                piece.extend_from_slice(&r);
                if piece.len() >= OUT {
                    out(std::mem::replace(&mut piece, Vec::with_capacity(OUT + (1 << 21))))?;
                }
            }
            if !piece.is_empty() {
                out(piece)?;
            }
            return Ok(());
        }
        let t0 = std::time::Instant::now();
        self.spill()?;
        self.settle()?;
        let t_last = t0.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        let files: Vec<std::fs::File> = self.runs.iter().map(|r| std::fs::File::open(&r.path).with_context(|| format!("opening {}", r.path.display()))).collect::<Result<_>>()?;
        // range bounds: segment first keys in key order, cut every `target` raw bytes (strictly rising keys)
        let mut firsts: Vec<(u64, u64)> = self.runs.iter().flat_map(|r| r.segs.iter().map(|s| (s.key, s.raw))).collect();
        firsts.sort_unstable();
        let total: u64 = firsts.iter().map(|x| x.1).sum();
        let w = he_par::width().max(1);
        let target = (total / (8 * w as u64)).clamp(16 << 20, (self.budget / (3 * w)).max(16 << 20) as u64);
        let mut bounds: Vec<u64> = vec![0];
        let mut acc = 0u64;
        for &(k, raw) in &firsts {
            if acc >= target && k > *bounds.last().unwrap() {
                bounds.push(k);
                acc = 0;
            }
            acc += raw;
        }
        let ranges: Vec<(u64, Option<u64>)> = (0..bounds.len()).map(|i| (bounds[i], bounds.get(i + 1).copied())).collect();
        let runs = &self.runs;
        // ranges in windows of the pool's width, handed out in order
        let mut told = t1;
        for (i, win) in ranges.chunks(w).enumerate() {
            if i == 0 || told.elapsed().as_secs() >= 5 {
                told = std::time::Instant::now();
                eprintln!("[align] all aligned; sorting and writing {:.0} GB, {}%", total as f64 / 1e9, 100 * i * w / ranges.len());
            }
            let parts: Vec<Result<Vec<u8>>> = he_par::map(win, |&(lo, hi)| merge_range(runs, &files, lo, hi));
            for p in parts {
                out(p?)?;
            }
        }
        drop(files);
        for r in &self.runs {
            let _ = std::fs::remove_file(&r.path);
        }
        eprintln!(
            "[align] sort: {} runs merged in {} ranges (last run {:.1}s, merge {:.1}s)",
            self.runs.len(),
            ranges.len(),
            t_last,
            t1.elapsed().as_secs_f64()
        );
        Ok(())
    }
}

/// read `len` bytes at `off`
fn read_at(f: &std::fs::File, off: u64, len: usize) -> std::io::Result<Vec<u8>> {
    let mut b = vec![0u8; len];
    let mut done = 0;
    while done < len {
        #[cfg(windows)]
        let n = std::os::windows::fs::FileExt::seek_read(f, &mut b[done..], off + done as u64)?;
        #[cfg(unix)]
        let n = std::os::unix::fs::FileExt::read_at(f, &mut b[done..], off + done as u64)?;
        if n == 0 {
            return Err(std::io::ErrorKind::UnexpectedEof.into());
        }
        done += n;
    }
    Ok(b)
}

/// The records of keys [lo, hi) of every run, merged (ties in run order). A run's
/// records of the range lie in its segments from the last one starting before lo up to the last one
/// starting before hi.
fn merge_range(runs: &[Run], files: &[std::fs::File], lo: u64, hi: Option<u64>) -> Result<Vec<u8>> {
    let inr = |k: u64| k >= lo && hi.is_none_or(|h| k < h);
    // per run: its records of the range (raw bytes, record offsets)
    let mut parts: Vec<(Vec<u8>, Vec<usize>)> = Vec::with_capacity(runs.len());
    for (r, f) in runs.iter().zip(files) {
        // a segment starting before lo may end with keys >= lo (one starting at lo has none before it)
        let s0 = r.segs.partition_point(|s| s.key < lo).saturating_sub(1);
        let s1 = hi.map_or(r.segs.len(), |h| r.segs.partition_point(|s| s.key < h));
        let (mut buf, mut offs) = (vec![], vec![]);
        if s0 < s1 {
            let (a, z) = (r.segs[s0].off, r.segs[s1 - 1].off + r.segs[s1 - 1].len);
            let raw = he_zip::gunzip(&read_at(f, a, (z - a) as usize)?)?;
            let mut o = 0;
            while o < raw.len() {
                let n = bam::rec_len(&raw, o);
                if inr(rec_key(&raw, o)) {
                    offs.push(buf.len());
                    buf.extend_from_slice(&raw[o..o + n]);
                }
                o += n;
            }
        }
        parts.push((buf, offs));
    }
    let mut heap = BinaryHeap::new();
    let mut at = vec![0usize; parts.len()];
    for (i, (b, o)) in parts.iter().enumerate() {
        if let Some(&x) = o.first() {
            heap.push(std::cmp::Reverse((rec_key(b, x), i)));
        }
    }
    let mut raw: Vec<u8> = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
    while let Some(std::cmp::Reverse((_, i))) = heap.pop() {
        let (b, o) = &parts[i];
        let x = o[at[i]];
        raw.extend_from_slice(&b[x..x + bam::rec_len(b, x)]);
        at[i] += 1;
        if let Some(&y) = o.get(at[i]) {
            heap.push(std::cmp::Reverse((rec_key(b, y), i)));
        }
    }
    Ok(raw)
}

/// sorted segments of buffered records (in parallel), each made into `f` of its records: (first key, raw bytes, f)
fn sorted_segs<T: Send>(keys: &mut [(u64, u32, u32)], bufs: &[Vec<u8>], f: impl Fn(Vec<u8>) -> T + Sync) -> Vec<(u64, u64, T)> {
    keys.par_sort_unstable();
    keys.par_chunks(SEG)
        .map(|seg| {
            let mut raw = Vec::with_capacity(seg.len() * 400);
            for &(_, c, off) in seg {
                let (b, off) = (&bufs[c as usize], off as usize);
                raw.extend_from_slice(&b[off..off + bam::rec_len(b, off)]);
            }
            (seg[0].0, raw.len() as u64, f(raw))
        })
        .collect()
}
