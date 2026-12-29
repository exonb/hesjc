//! Genome-wide splice-motif position tables.
//!
//! Four position sets (forward-strand coordinates):
//! - type 0 acceptor of a + gene: x with g[x-2..x] = "AG", keyed by bases after x
//! - type 1 acceptor of a - gene: x with g[x-2..x] = "AC", keyed by bases after x
//! - type 2 donor of a + gene:    y with g[y..y+2] = "GT", keyed by bases before y
//! - type 3 donor of a - gene:    y with g[y..y+2] = "CT", keyed by bases before y
//! x is the first base of the downstream exon, y the end (exclusive) of the upstream exon.
//! A position is kept when the 6 key bases plus the motif are inside one contig and free of N.
//! The same sets are stored three times, keyed by 2, 4 and 6 bases, so a prefix/suffix of any
//! length 1..=6 needs at most 4 buckets. Keys use the k-mer convention (first base high bits);
//! positions are sorted inside each bucket. Files: motif{k}.off, motif{k}.pos, and motif{k}.top, the first position of every
//! page of .pos: a bucket holds up to millions of positions, and a binary search over them misses the cache (and, mapped, the
//! page tables) at most of its steps; the pages' firsts stay in the cache, and the rest of the search is inside one page.

use crate::Index;
use anyhow::{Result, ensure};

use he_par::prelude::*;
use std::path::Path;

pub const KEY: usize = 6;
pub const KEYS: [usize; 3] = [2, 4, 6];
pub const NT: usize = 4;

/// positions in a page (4 KB)
const PAGE: usize = 1024;

fn nbits(ix: &Index) -> Result<Vec<u64>> {
    let len = ix.meta.genome_len as usize;
    let mut v = vec![0u64; len.div_ceil(64) + 1];
    for &(s, e) in ix.nruns() {
        for p in s as usize..e as usize {
            v[p >> 6] |= 1 << (p & 63);
        }
    }
    Ok(v)
}

/// (type, 6-base key) of every motif hit at position p.
#[inline]
fn hits_at(ix: &Index, p: usize, cstart: usize, cend: usize, nb: &[u64], out: &mut [(usize, u32); 2]) -> usize {
    let isn = |i: usize| (nb[i >> 6] >> (i & 63)) & 1 == 1;
    let b = |i: usize| ix.base(i);
    let mut k = 0;
    if p >= cstart + 2 && p + KEY <= cend && !(p - 2..p + KEY).any(isn) && b(p - 2) == 0 {
        let t = match b(p - 1) {
            2 => Some(0),
            1 => Some(1),
            _ => None,
        };
        if let Some(t) = t {
            out[k] = (t, (p..p + KEY).fold(0u32, |c, i| (c << 2) | b(i)));
            k += 1;
        }
    }
    if p >= cstart + KEY && p + 2 <= cend && !(p - KEY..p + 2).any(isn) && b(p + 1) == 3 {
        let t = match b(p) {
            2 => Some(2),
            1 => Some(3),
            _ => None,
        };
        if let Some(t) = t {
            out[k] = (t, (p - KEY..p).fold(0u32, |c, i| (c << 2) | b(i)));
            k += 1;
        }
    }
    k
}

/// 6-base key -> k-base key: acceptors keep the first k bases, donors the last k.
#[inline]
fn short_key(t: usize, key6: u32, k: usize) -> usize {
    if t < 2 { (key6 >> (2 * (KEY - k))) as usize } else { (key6 & ((1u32 << (2 * k)) - 1)) as usize }
}

/// The motif tables of an index (`tables_dir`).
pub fn build(index: &Path) -> Result<()> {
    let t0 = std::time::Instant::now();
    let ix = Index::open_genome(index)?;
    let nb = nbits(&ix)?;
    let dir = &crate::tables_dir(index);
    std::fs::create_dir_all(dir)?;
    let mut ranges = vec![];
    for c in &ix.meta.contigs {
        let (s, e) = (c.start as usize, (c.start + c.len) as usize);
        let mut a = s;
        while a < e {
            let b = (a + (1 << 24)).min(e);
            ranges.push((a, b, s, e));
            a = b;
        }
    }
    for k in KEYS {
        let nbk = 1usize << (2 * k);
        let nk = NT * nbk;
        let counts: Vec<Vec<u32>> = ranges
            .par()
            .map(|&(a, b, cs, ce)| {
                let mut c = vec![0u32; nk];
                let mut out = [(0usize, 0u32); 2];
                for p in a..b {
                    let nh = hits_at(&ix, p, cs, ce, &nb, &mut out);
                    for &(t, key) in &out[..nh] {
                        c[t * nbk + short_key(t, key, k)] += 1;
                    }
                }
                c
            })
            .collect();
        let mut off = vec![0u32; nk + 1];
        let mut start: Vec<Vec<u32>> = vec![vec![0; nk]; ranges.len()];
        let mut tot: u64 = 0;
        for b in 0..nk {
            off[b] = tot as u32;
            for r in 0..ranges.len() {
                start[r][b] = tot as u32;
                tot += counts[r][b] as u64;
            }
        }
        ensure!(tot < u32::MAX as u64, "too many motif positions");
        off[nk] = tot as u32;
        let mut pos = vec![0u32; tot as usize];
        let ptr = pos.as_mut_ptr() as usize;
        ranges.par().zip(start.into_par()).for_each(|(&(a, b, cs, ce), mut st)| {
            let mut out = [(0usize, 0u32); 2];
            for p in a..b {
                let nh = hits_at(&ix, p, cs, ce, &nb, &mut out);
                for &(t, key) in &out[..nh] {
                    let i = &mut st[t * nbk + short_key(t, key, k)];
                    // SAFETY: every (range, bucket) owns a disjoint slot interval.
                    unsafe { *(ptr as *mut u32).add(*i as usize) = p as u32 };
                    *i += 1;
                }
            }
        });
        crate::write_u32(&dir.join(format!("motif{k}.off")), &off)?;
        crate::write_u32(&dir.join(format!("motif{k}.pos")), &pos)?;
        crate::write_u32(&dir.join(format!("motif{k}.top")), &tops(&pos))?;
        let per: Vec<u64> = (0..NT).map(|t| (off[(t + 1) * nbk] - off[t * nbk]) as u64).collect();
        eprintln!(
            "[align motif] key {k}: acceptor+ {} acceptor- {} donor+ {} donor- {}, {:.1}s",
            per[0],
            per[1],
            per[2],
            per[3],
            t0.elapsed().as_secs_f64()
        );
    }
    for old in ["motif.off", "motif.pos"] {
        let _ = std::fs::remove_file(dir.join(old));
    }
    Ok(())
}

/// u32 table: the index file itself, or a filtered copy
enum Arr {
    S(crate::store::Store),
    V(Vec<u32>),
}

impl std::ops::Deref for Arr {
    type Target = [u32];
    fn deref(&self) -> &[u32] {
        match self {
            Arr::S(s) => u32s(s),
            Arr::V(v) => v,
        }
    }
}

struct Table {
    k: usize,
    off: Arr,
    pos: Arr,
    /// pos[i * PAGE]
    top: Vec<u32>,
}

fn tops(pos: &[u32]) -> Vec<u32> {
    he_par::map_range(pos.len().div_ceil(PAGE), |i| pos[i * PAGE])
}

/// The page firsts of a stored table: its .top file, made here when the index has none (or one of other positions).
fn stored_tops(dir: &Path, k: usize, pos: &[u32]) -> Vec<u32> {
    let path = dir.join(format!("motif{k}.top"));
    let n = pos.len().div_ceil(PAGE);
    if let Ok(b) = std::fs::read(&path)
        && b.len() == n * 4
    {
        let v: Vec<u32> = b.as_chunks::<4>().0.iter().map(|c| u32::from_le_bytes(*c)).collect();
        if (0..n).step_by(n / 64 + 1).all(|i| v[i] == pos[i * PAGE]) {
            return v;
        }
    }
    let v = tops(pos);
    // a read-only index is used as it is; a run beside this one sees a whole file or none
    let tmp = dir.join(format!("motif{k}.top.{}", std::process::id()));
    if crate::write_u32(&tmp, &v).is_err() || std::fs::rename(&tmp, &path).is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    v
}

impl Table {
    /// first index of [a, z), a sorted run of pos, whose position is >= x
    #[inline]
    fn lower(&self, a: usize, z: usize, x: u32) -> usize {
        // the pages that begin inside the run
        let (p0, p1) = (a / PAGE + 1, z.div_ceil(PAGE));
        let n = if p0 < p1 { self.top[p0..p1].partition_point(|&v| v < x) } else { 0 };
        let from = if n == 0 { a } else { (p0 - 1 + n) * PAGE };
        let to = ((p0 + n) * PAGE).min(z);
        from + self.pos[from..to].partition_point(|&v| v < x)
    }
    /// the positions of bucket `key` of type ty in [lo, hi]
    #[inline]
    fn range(&self, ty: usize, key: usize, lo: u32, hi: u32) -> &[u32] {
        let b = ty * (1 << (2 * self.k)) + key;
        let (a, z) = (self.off[b] as usize, self.off[b + 1] as usize);
        let i = self.lower(a, z, lo);
        // mostly few follow
        let near = (i + 16).min(z);
        let mut j = i + self.pos[i..near].iter().take_while(|&&v| v <= hi).count();
        if j == near && j < z {
            j = self.lower(j, z, hi + 1);
        }
        &self.pos[i..j]
    }
}

/// table restricted to positions with their bit set in `m` (read from plain mappings, so the
/// full files never become private memory)
fn filtered(k: usize, dir: &Path, m: &[u64]) -> Result<Table> {
    let so = crate::store::Store::map(&dir.join(format!("motif{k}.off")))?;
    let sp = crate::store::Store::map(&dir.join(format!("motif{k}.pos")))?;
    let (off, pos) = (u32s(&so), u32s(&sp));
    let nb = off.len() - 1;
    let inside = |x: u32| (m[x as usize >> 6] >> (x & 63)) & 1 == 1;
    let bucket = |b: usize| &pos[off[b] as usize..off[b + 1] as usize];
    let cnt: Vec<usize> = (0..nb).into_par().map(|b| bucket(b).iter().filter(|&&x| inside(x)).count()).collect();
    let mut noff = vec![0u32; nb + 1];
    for b in 0..nb {
        noff[b + 1] = noff[b] + cnt[b] as u32;
    }
    let mut npos = vec![0u32; noff[nb] as usize];
    let mut dst: Vec<&mut [u32]> = Vec::with_capacity(nb);
    let mut rest = &mut npos[..];
    for &c in &cnt {
        let (a, r) = std::mem::take(&mut rest).split_at_mut(c);
        dst.push(a);
        rest = r;
    }
    dst.into_par().enumerate().for_each(|(b, d)| {
        for (o, &x) in d.iter_mut().zip(bucket(b).iter().filter(|&&x| inside(x))) {
            *o = x;
        }
    });
    let top = tops(&npos);
    Ok(Table { k, off: Arr::V(noff), pos: Arr::V(npos), top })
}

pub struct Motif {
    tabs: Vec<Table>,
}

fn u32s(m: &[u8]) -> &[u32] {
    // SAFETY: files written as native little-endian u32 arrays; mmap is page aligned.
    unsafe { std::slice::from_raw_parts(m.as_ptr() as *const u32, m.len() / 4) }
}

impl Motif {
    /// With `keep` (inclusive genome intervals, e.g. gene spans), only positions inside them are
    /// kept: queries never leave the gene they search, so results do not change.
    pub fn open(dir: &Path, keep: Option<&[(u32, u32)]>, genome_len: u64) -> Result<Self> {
        let m = |n: String| -> Result<Arr> { Ok(Arr::S(crate::store::Store::open(&dir.join(n))?)) };
        let mask = keep.map(|sp| {
            let len = genome_len as usize;
            let mut sp: Vec<(usize, usize)> = sp.iter().map(|&(s, e)| (s as usize, (e as usize + 1).min(len))).collect();
            sp.sort_unstable();
            let mut v = vec![0u64; len / 64 + 1];
            let mut i = 0;
            while i < sp.len() {
                // merged half-open interval [s, e)
                let (s, mut e) = sp[i];
                i += 1;
                while i < sp.len() && sp[i].0 <= e {
                    e = e.max(sp[i].1);
                    i += 1;
                }
                let mut x = s;
                while x < e {
                    if x % 64 == 0 && x + 64 <= e {
                        v[x >> 6] = !0;
                        x += 64;
                    } else {
                        v[x >> 6] |= 1 << (x & 63);
                        x += 1;
                    }
                }
            }
            v
        });
        let mut tabs = vec![];
        for k in KEYS {
            let t = match &mask {
                None => {
                    let pos = m(format!("motif{k}.pos"))?;
                    Table { k, off: m(format!("motif{k}.off"))?, top: stored_tops(dir, k, &pos), pos }
                }
                Some(v) => filtered(k, dir, v)?,
            };
            ensure!(t.off.len() == NT * (1 << (2 * k)) + 1, "motif{k}.off size mismatch");
            tabs.push(t);
        }
        Ok(Motif { tabs })
    }
    /// positions held (all tables)
    pub fn positions(&self) -> usize {
        self.tabs.iter().map(|t| t.pos.len()).sum()
    }
    /// smallest table whose key covers pl bases
    fn table(&self, pl: usize) -> &Table {
        self.tabs.iter().find(|t| t.k >= pl).unwrap_or(self.tabs.last().unwrap())
    }
    /// Acceptor positions x in [lo, hi] of type ty (0 = +, 1 = -) whose first pl (<= 6) bases equal
    /// `prefix` (first base highest). f is called with each non-empty sorted slice.
    pub fn acceptors(&self, ty: usize, prefix: u32, pl: usize, lo: u32, hi: u32, mut f: impl FnMut(&[u32])) {
        let t = self.table(pl);
        let (pl, prefix) = if pl > t.k { (t.k, prefix >> (2 * (pl - t.k))) } else { (pl, prefix) };
        let sh = 2 * (t.k - pl);
        let base = (prefix as usize) << sh;
        for key in base..base + (1 << sh) {
            let s = t.range(ty, key, lo, hi);
            if !s.is_empty() {
                f(s);
            }
        }
    }
    /// Donor positions y in [lo, hi] of type ty (0 = +, 1 = -) whose last pl (<= 6) bases before y equal `suffix`.
    pub fn donors(&self, ty: usize, suffix: u32, pl: usize, lo: u32, hi: u32, mut f: impl FnMut(&[u32])) {
        let t = self.table(pl);
        let (pl, suffix) = if pl > t.k { (t.k, suffix & ((1u32 << (2 * t.k)) - 1)) } else { (pl, suffix) };
        for h in 0..1usize << (2 * (t.k - pl)) {
            let key = (h << (2 * pl)) | suffix as usize;
            let s = t.range(2 + ty, key, lo, hi);
            if !s.is_empty() {
                f(s);
            }
        }
    }
}
