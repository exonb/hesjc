//! Whole-genome minimizer index of 32-mers.
//!
//! Layout of an index directory:
//! - `genome.2bit`  forward strand, 2 bits per base (A0 C1 G2 T3, base i in byte i/4 at bits 2*(i%4)); N stored as A
//! - `nruns.u32`    pairs (start, end) of non-ACGT runs, global 0-based half-open
//! - `soft.u32`     pairs (start, end) of lowercase (soft-masked) runs
//! - `k16m.pos`     u32: for every valid 32-mer, the position of its minimizer (leftmost of its 17
//!   16-mers with the least `mkey`), deduplicated, grouped by 16-mer code, sorted inside each code
//! - `k16m.bits`    u64 words: unary bucket sizes; entry j (in code order) of code c is bit c + j, and
//!   the bit after the entries of each code is 0
//! - `k16m.base`    u32 x (4^16/64 + 1): entries before the first code of each block of 64 codes
//! - `k16m.heavy`   (code u32, count u32) sorted: whole-genome counts of the 16-mers occurring
//!   >= HEAVY_MIN times (minimizer order and the repeat guard of the seeding)
//! - `meta.yml` (older indexes have `meta.json`: still read)
//!
//! The minimizer depends on the bases of a 32-mer only, so a 32-mer of a read finds every equal valid
//! 32-mer of the genome through the bucket of its own minimizer: candidates are the stored positions
//! minus the minimizer offset, checked against the genome.
//!
//! A 16-mer (32-mer) at p is valid when it lies inside one contig and holds no N.
//! Only the forward strand is stored; query a read and its reverse complement.
#![allow(clippy::type_complexity, clippy::doc_lazy_continuation)]

pub mod annot;
pub mod cache;
pub mod classify;
pub mod genome;
pub mod loci;
pub mod search;
pub mod sorter;
pub mod bam;
pub mod pair;
pub mod count;
pub mod store;
pub mod trim;
pub mod reads;
pub mod map;
pub mod merge;
pub mod motif;
pub mod wmemo;

use anyhow::{Context, Result, ensure};
use he_par::prelude::*;
use std::{
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
    sync::atomic::{AtomicU32, Ordering::Relaxed},
    time::Instant,
};

pub const K: usize = 16;
pub const NCODE: usize = 1 << 32;

#[derive(Clone, Debug, Default, he_yml::Yml)]
pub struct Contig {
    pub name: String,
    pub start: u64,
    pub len: u64,
}

#[derive(Debug, Default, he_yml::Yml)]
pub struct Meta {
    pub k: usize,
    pub fasta: String,
    pub fasta_md5: String,
    pub fasta_bytes: u64,
    pub genome_len: u64,
    pub total_kmers: u64,
    pub contigs: Vec<Contig>,
    pub n_runs: usize,
    pub soft_runs: usize,
    pub seconds: Vec<(String, f64)>,
}

#[inline]
pub fn enc(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Reverse complement of a 16-mer code.
#[inline]
pub fn rc16(code: u32) -> u32 {
    let mut x = !code;
    x = ((x >> 2) & 0x3333_3333) | ((x & 0x3333_3333) << 2);
    x = ((x >> 4) & 0x0F0F_0F0F) | ((x & 0x0F0F_0F0F) << 4);
    x.swap_bytes()
}

/// Code of the first 16 bases of `s` (ACGT only), first base in the high bits.
pub fn code16(s: &[u8]) -> Option<u32> {
    if s.len() < K {
        return None;
    }
    let mut c = 0u32;
    for &b in &s[..K] {
        c = (c << 2) | enc(b)? as u32;
    }
    Some(c)
}

pub fn decode16(code: u32) -> String {
    (0..K)
        .map(|i| b"ACGT"[((code >> (2 * (K - 1 - i))) & 3) as usize] as char)
        .collect()
}

#[inline]
fn base(packed: &[u8], i: usize) -> u32 {
    ((packed[i >> 2] >> ((i & 3) * 2)) & 3) as u32
}

struct Parsed {
    packed: Vec<u8>,
    len: u64,
    contigs: Vec<Contig>,
    nruns: Vec<u32>,
    soft: Vec<u32>,
    md5: String,
    bytes: u64,
}

fn parse_fasta(path: &Path) -> Result<Parsed> {
    let mut f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let size = f.metadata()?.len();
    let mut packed: Vec<u8> = Vec::with_capacity((size / 4 + 16) as usize);
    let mut md5 = he_hash::Md5::new();
    let mut buf = vec![0u8; 16 << 20];
    let mut contigs: Vec<Contig> = vec![];
    let (mut nruns, mut soft) = (vec![], vec![]);
    let mut len: u64 = 0;
    let (mut in_header, mut line_start) = (false, true);
    let mut name = Vec::new();
    let (mut n_open, mut s_open): (Option<u64>, Option<u64>) = (None, None);
    let mut cur: u8 = 0;
    let mut bytes = 0u64;
    let close_runs = |pos: u64, n_open: &mut Option<u64>, s_open: &mut Option<u64>, nr: &mut Vec<u32>, sr: &mut Vec<u32>| {
        if let Some(s) = n_open.take() {
            nr.extend([s as u32, pos as u32]);
        }
        if let Some(s) = s_open.take() {
            sr.extend([s as u32, pos as u32]);
        }
    };
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        bytes += n as u64;
        md5.update(&buf[..n]);
        for &b in &buf[..n] {
            if b == b'\n' || b == b'\r' {
                if in_header && b == b'\n' {
                    in_header = false;
                    let nm = String::from_utf8_lossy(&name);
                    let nm = nm.split_whitespace().next().unwrap_or("").to_string();
                    contigs.push(Contig { name: nm, start: len, len: 0 });
                    name.clear();
                }
                line_start = true;
                continue;
            }
            if line_start && b == b'>' {
                close_runs(len, &mut n_open, &mut s_open, &mut nruns, &mut soft);
                if let Some(c) = contigs.last_mut() {
                    c.len = len - c.start;
                }
                in_header = true;
                line_start = false;
                continue;
            }
            line_start = false;
            if in_header {
                name.push(b);
                continue;
            }
            ensure!(!contigs.is_empty(), "sequence before first header");
            let code = match enc(b) {
                Some(c) => {
                    if let Some(s) = n_open.take() {
                        nruns.extend([s as u32, len as u32]);
                    }
                    c
                }
                None => {
                    if n_open.is_none() {
                        n_open = Some(len);
                    }
                    0
                }
            };
            if b.is_ascii_lowercase() {
                if s_open.is_none() {
                    s_open = Some(len);
                }
            } else if let Some(s) = s_open.take() {
                soft.extend([s as u32, len as u32]);
            }
            let sh = (len & 3) * 2;
            cur |= code << sh;
            if sh == 6 {
                packed.push(cur);
                cur = 0;
            }
            len += 1;
            ensure!(len < u32::MAX as u64, "genome longer than u32 positions");
        }
    }
    close_runs(len, &mut n_open, &mut s_open, &mut nruns, &mut soft);
    if let Some(c) = contigs.last_mut() {
        c.len = len - c.start;
    }
    if len & 3 != 0 {
        packed.push(cur);
    }
    packed.extend([0u8; 8]);
    Ok(Parsed { packed, len, contigs, nruns, soft, md5: md5.hex(), bytes })
}

/// valid[p] = 16-mer at p inside one contig and free of N.
fn valid_bits(len: u64, contigs: &[Contig], nruns: &[u32]) -> Vec<u64> {
    let words = (len as usize).div_ceil(64);
    let mut v = vec![u64::MAX; words];
    let clear = |v: &mut Vec<u64>, a: u64, b: u64| {
        let (mut i, b) = (a as usize, b.min(len) as usize);
        while i < b {
            if i % 64 == 0 && i + 64 <= b {
                v[i / 64] = 0;
                i += 64;
            } else {
                v[i / 64] &= !(1u64 << (i % 64));
                i += 1;
            }
        }
    };
    let km1 = (K - 1) as u64;
    for c in contigs {
        let end = c.start + c.len;
        clear(&mut v, end.saturating_sub(km1).max(c.start), end);
        if c.len < K as u64 {
            clear(&mut v, c.start, end);
        }
    }
    for r in nruns.chunks(2) {
        let (s, e) = (r[0] as u64, r[1] as u64);
        clear(&mut v, s.saturating_sub(km1), e);
    }
    // tail bits beyond len
    for i in len as usize..words * 64 {
        v[i / 64] &= !(1u64 << (i % 64));
    }
    v
}

#[inline]
fn is_valid(v: &[u64], p: usize) -> bool {
    (v[p >> 6] >> (p & 63)) & 1 == 1
}

fn as_atomic(s: &mut [u32]) -> &[AtomicU32] {
    // SAFETY: AtomicU32 has the same size and alignment as u32; the &mut borrow is exclusive.
    unsafe { &*(s as *mut [u32] as *const [AtomicU32]) }
}

fn ranges(len: usize) -> Vec<(usize, usize)> {
    let step = 1usize << 24;
    let last = len.saturating_sub(K - 1);
    (0..last).step_by(step).map(|a| (a, (a + step).min(last))).collect()
}

/// Calls f(p, code) for every valid 16-mer start p in [a, b).
#[inline]
fn for_kmers(packed: &[u8], valid: &[u64], a: usize, b: usize, mut f: impl FnMut(usize, u32)) {
    let mut code: u32 = 0;
    for i in a..a + K - 1 {
        code = (code << 2) | base(packed, i);
    }
    for p in a..b {
        code = (code << 2) | base(packed, p + K - 1);
        if is_valid(valid, p) {
            f(p, code);
        }
    }
}

fn write_u32(path: &Path, v: &[u32]) -> Result<()> {
    write_raw(path, v)
}

fn write_raw<T: Copy>(path: &Path, v: &[T]) -> Result<()> {
    // SAFETY: plain-old-data reinterpretation; little-endian hosts only (checked in build).
    let bytes = unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) };
    let mut w = BufWriter::with_capacity(64 << 20, File::create(path)?);
    w.write_all(bytes)?;
    w.flush()?;
    Ok(())
}

/// k16m.heavy holds the whole-genome count of every 16-mer occurring at least this often
pub const HEAVY_MIN: u32 = 1024;

/// position of the k-th (0-based) set bit of x; k < popcount(x)
#[inline]
fn select64(x: u64, mut k: u32) -> u32 {
    let mut sh = 0u32;
    loop {
        let c = ((x >> sh) & 0xff).count_ones();
        if k < c {
            break;
        }
        k -= c;
        sh += 8;
    }
    let mut b = (x >> sh) & 0xff;
    for _ in 0..k {
        b &= b - 1;
    }
    sh + b.trailing_zeros()
}

/// bit position of the k-th (0-based) zero at or after bit p
#[inline]
fn zero_after(bits: &[u64], p: usize, mut k: u32) -> usize {
    let mut w = p >> 6;
    let mut x = !bits[w] & (!0u64 << (p & 63));
    loop {
        let c = x.count_ones();
        if k < c {
            return (w << 6) + select64(x, k) as usize;
        }
        k -= c;
        w += 1;
        x = !bits[w];
    }
}

/// [start, end) in k16m.pos of the entries of code c
#[inline]
fn sbucket(base: &[u32], bits: &[u64], c: usize) -> (usize, usize) {
    let (blk, i) = (c >> 6, (c & 63) as u32);
    let p = (blk << 6) + base[blk] as usize;
    let s = if i == 0 { p } else { zero_after(bits, p, i - 1) + 1 };
    let e = zero_after(bits, s, 0);
    (s - c, e - c)
}

fn as_atomic64(s: &mut [u64]) -> &[std::sync::atomic::AtomicU64] {
    // SAFETY: AtomicU64 has the same size and alignment as u64 on x86_64; the &mut borrow is exclusive.
    unsafe { &*(s as *mut [u64] as *const [std::sync::atomic::AtomicU64]) }
}

/// murmur3 finalizer: a bijection of u32
#[inline]
fn mix32(mut h: u32) -> u32 {
    h ^= h >> 16;
    h = h.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 13;
    h = h.wrapping_mul(0xc2b2_ae35);
    h ^ (h >> 16)
}

/// Order of 16-mers for minimizers: rarer first (count known from HEAVY_MIN on, 0 below), then a hash
/// of the code. Distinct codes never tie, so the leftmost minimum of a 32-mer depends on its bases only.
#[inline]
pub fn mkey(count: u32, code: u32) -> u64 {
    ((count as u64) << 32) | mix32(code) as u64
}

/// whole-genome counts of the 16-mers occurring >= HEAVY_MIN times, sorted by code; written to k16m.heavy
fn heavy_counts(packed: &[u8], valid: &[u64], len: usize, out: &Path) -> Result<Vec<(u32, u32)>> {
    // 1/16 of the code space per pass (1 GB counters)
    let mut heavy: Vec<(u32, u32)> = vec![];
    for pass in 0..16u32 {
        let mut cnt = vec![0u32; 1 << 28];
        {
            let a = as_atomic(&mut cnt);
            ranges(len).par().for_each(|&(s, e)| {
                for_kmers(packed, valid, s, e, |_, c| {
                    if c >> 28 == pass {
                        a[(c & ((1 << 28) - 1)) as usize].fetch_add(1, Relaxed);
                    }
                })
            });
        }
        let h: Vec<(u32, u32)> =
            cnt.par().enumerate().filter(|x| *x.1 >= HEAVY_MIN).map(|(i, &n)| ((pass << 28) | i as u32, n)).collect();
        heavy.extend(h);
    }
    write_raw(&out.join("k16m.heavy"), &heavy)?;
    eprintln!("[align index] 16-mers occurring >= {HEAVY_MIN} times: {}", heavy.len());
    Ok(heavy)
}

/// k16m.{pos,bits,base}: the minimizer (leftmost least `mkey` of its 17 16-mers) of every valid 32-mer
fn build_mini(packed: &[u8], valid: &[u64], len: usize, out: &Path) -> Result<()> {
    let heavy: he_hash::AHashMap<u32, u32> = heavy_counts(packed, valid, len, out)?.into_iter().collect();
    let key = |c: u32| mkey(heavy.get(&c).copied().unwrap_or(0), c);
    let last = len.saturating_sub(K - 1);
    let parts: Vec<Vec<u64>> = ranges(len)
        .par()
        .map(|&(s, e)| {
            let mut v = Vec::with_capacity((e - s) / 8);
            let (mut keys, mut codes) = ([0u64; 32], [0u32; 32]);
            let mut code: u32 = (s..s + K - 1).fold(0, |c, i| (c << 2) | base(packed, i));
            let (mut run, mut m, mut prev) = (0usize, usize::MAX, usize::MAX);
            for q in s..(e + K).min(last) {
                code = (code << 2) | base(packed, q + K - 1);
                if !is_valid(valid, q) {
                    run = 0;
                    m = usize::MAX;
                    continue;
                }
                let k = key(code);
                keys[q & 31] = k;
                codes[q & 31] = code;
                run += 1;
                // the 32-mer at p = q - 16 is valid when its 17 16-mers are
                if run <= K {
                    continue;
                }
                let p = q - K;
                if m == usize::MAX || m < p {
                    m = p;
                    for i in p + 1..=q {
                        if keys[i & 31] < keys[m & 31] {
                            m = i;
                        }
                    }
                } else if k < keys[m & 31] {
                    m = q;
                }
                if m != prev {
                    v.push(((codes[m & 31] as u64) << 32) | m as u64);
                    prev = m;
                }
            }
            v
        })
        .collect();
    let mut ent: Vec<u64> = parts.concat();
    drop(parts);
    ent.par_sort_unstable();
    ent.dedup();
    // check: the minimizer of sampled valid 32-mers, found by brute force, is stored
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut checked = 0;
    while checked < 200_000 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let p = (x % (last - K) as u64) as usize;
        if !(p..=p + K).all(|q| is_valid(valid, q)) {
            continue;
        }
        let code_at = |q: usize| (0..K).fold(0u32, |c, i| (c << 2) | base(packed, q + i));
        let m = (p..=p + K).fold(p, |m, q| if key(code_at(q)) < key(code_at(m)) { q } else { m });
        ensure!(ent.binary_search(&(((code_at(m) as u64) << 32) | m as u64)).is_ok(), "minimizer index: 32-mer at {p} not covered");
        checked += 1;
    }
    eprintln!("[align index] minimizers: {} of {last} positions, {checked} 32-mers checked", ent.len());
    write_buckets(ent, out, "k16m")
}

/// Bucket files PREFIX.{pos,bits,base} of sorted entries (code << 32 | position).
fn write_buckets(ent: Vec<u64>, out: &Path, prefix: &str) -> Result<()> {
    let n = ent.len();
    ensure!(n < u32::MAX as usize, "too many minimizers for u32 offsets");
    let mut bits = vec![0u64; (NCODE + n) / 64 + 2];
    {
        let a = as_atomic64(&mut bits);
        ent.par().enumerate().for_each(|(j, &x)| {
            let b = (x >> 32) as usize + j;
            a[b >> 6].fetch_or(1u64 << (b & 63), Relaxed);
        });
    }
    let nblk = NCODE / 64;
    let mut base = vec![0u32; nblk + 1];
    base.par_chunks_mut(1 << 16).enumerate().for_each(|(ci, ch)| {
        let b0 = ci << 16;
        let mut j = ent.partition_point(|&x| ((x >> 32) as usize) < b0 * 64);
        for (k, slot) in ch.iter_mut().enumerate() {
            let lim = (b0 + k) * 64;
            while j < n && ((ent[j] >> 32) as usize) < lim {
                j += 1;
            }
            *slot = j as u32;
        }
    });
    let pos: Vec<u32> = ent.par().map(|&x| x as u32).collect();
    // check: the buckets of a sample of codes hold exactly their entries
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    for _ in 0..1_000_000 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let c = (x as u32) as usize;
        let lo = ent.partition_point(|&e| ((e >> 32) as usize) < c);
        let hi = ent.partition_point(|&e| ((e >> 32) as usize) <= c);
        ensure!(sbucket(&base, &bits, c) == (lo, hi), "{prefix}: bucket of {} inconsistent", decode16(c as u32));
    }
    eprintln!("[align index] {prefix}: {n} entries, check ok");
    drop(ent);
    write_raw(&out.join(format!("{prefix}.pos")), &pos)?;
    write_raw(&out.join(format!("{prefix}.bits")), &bits)?;
    write_raw(&out.join(format!("{prefix}.base")), &base)?;
    Ok(())
}

/// Build the index of `fasta` in `out`: 2-bit genome, N / soft-mask runs, minimizer table, meta.yml.
pub fn build(fasta: &Path, out: &Path) -> Result<()> {
    ensure!(cfg!(target_endian = "little"), "little-endian host required");
    std::fs::create_dir_all(out)?;
    let t0 = Instant::now();
    let mut secs: Vec<(String, f64)> = vec![];
    let mut lap = |name: &str, t: &mut Instant| {
        let s = t.elapsed().as_secs_f64();
        eprintln!("[align index] {name}: {s:.1}s (total {:.1}s)", t0.elapsed().as_secs_f64());
        secs.push((name.to_string(), s));
        *t = Instant::now();
    };
    let mut t = Instant::now();

    let p = parse_fasta(fasta)?;
    let len = p.len as usize;
    eprintln!("[align index] {} contigs, {} bases, {} N runs, {} soft runs", p.contigs.len(), len, p.nruns.len() / 2, p.soft.len() / 2);
    lap("parse_fasta", &mut t);

    let valid = valid_bits(p.len, &p.contigs, &p.nruns);
    let total: u64 = valid.par().map(|w| w.count_ones() as u64).sum();
    lap("valid_bits", &mut t);

    build_mini(&p.packed, &valid, len, out)?;
    lap("minimizers", &mut t);
    drop(valid);
    write_genome(&p, out)?;
    lap("write", &mut t);
    write_meta(fasta, p, total, secs, out)?;
    eprintln!("[align index] done in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn write_genome(p: &Parsed, out: &Path) -> Result<()> {
    std::fs::write(out.join("genome.2bit"), &p.packed)?;
    write_u32(&out.join("nruns.u32"), &p.nruns)?;
    write_u32(&out.join("soft.u32"), &p.soft)
}

fn write_meta(fasta: &Path, p: Parsed, total: u64, secs: Vec<(String, f64)>, out: &Path) -> Result<()> {
    let meta = Meta {
        k: K,
        fasta: fasta.display().to_string(),
        fasta_md5: p.md5,
        fasta_bytes: p.bytes,
        genome_len: p.len,
        total_kmers: total,
        contigs: p.contigs,
        n_runs: p.nruns.len() / 2,
        soft_runs: p.soft.len() / 2,
        seconds: secs,
    };
    std::fs::write(out.join("meta.yml"), he_yml::to_string(&meta)?)?;
    Ok(())
}

/// meta.yml of an index directory; meta.json of older indexes (JSON is YAML)
pub fn read_meta(dir: &Path) -> Result<Meta> {
    let p = [dir.join("meta.yml"), dir.join("meta.json")].into_iter().find(|p| p.exists()).with_context(|| format!("{}: no meta.yml", dir.display()))?;
    he_yml::from_slice(&std::fs::read(&p)?).with_context(|| format!("reading {}", p.display()))
}

/// The 16-mer table: minimizer positions in buckets, plus the counts of frequent 16-mers.
struct Kmers {
    base: store::Store,
    bits: store::Store,
    pos: store::Store,
    heavy: he_hash::AHashMap<u32, u32>,
}

/// Read-only index: genome plus (unless opened genome-only) the minimizer table.
pub struct Index {
    pub meta: Meta,
    genome: store::Store,
    km: Option<Kmers>,
}

impl Index {
    /// genome and minimizer table
    pub fn open(dir: &Path) -> Result<Self> {
        Self::open_with(dir, true)
    }
    /// genome only (motif building)
    pub fn open_genome(dir: &Path) -> Result<Self> {
        Self::open_with(dir, false)
    }
    fn open_with(dir: &Path, kmers: bool) -> Result<Self> {
        let meta = read_meta(dir)?;
        let map = |n: &str| -> Result<store::Store> {
            let p = dir.join(n);
            ensure!(p.exists(), "{} missing (build the index with `hesjc align index`)", p.display());
            store::Store::open(&p)
        };
        let km = if kmers {
            let (base, bits, pos) = (map("k16m.base")?, map("k16m.bits")?, map("k16m.pos")?);
            ensure!(base.len() == (NCODE / 64 + 1) * 4, "k16m.base size mismatch");
            ensure!(bits.len() == ((NCODE + pos.len() / 4) / 64 + 2) * 8, "k16m.bits size mismatch");
            let hp = dir.join("k16m.heavy");
            ensure!(hp.exists(), "{} missing (build the index with `hesjc align index`)", hp.display());
            let heavy = std::fs::read(&hp)?.chunks_exact(8).map(|b| (u32::from_le_bytes(b[..4].try_into().unwrap()), u32::from_le_bytes(b[4..].try_into().unwrap()))).collect();
            Some(Kmers { base, bits, pos, heavy })
        } else {
            None
        };
        Ok(Index { genome: map("genome.2bit")?, km, meta })
    }
    fn u32s(m: &[u8]) -> &[u32] {
        // SAFETY: files were written as native little-endian u32 arrays; mappings are page aligned.
        unsafe { std::slice::from_raw_parts(m.as_ptr() as *const u32, m.len() / 4) }
    }
    fn u64s(m: &[u8]) -> &[u64] {
        // SAFETY: as u32s.
        unsafe { std::slice::from_raw_parts(m.as_ptr() as *const u64, m.len() / 8) }
    }
    fn km(&self) -> &Kmers {
        self.km.as_ref().expect("index opened without its 16-mer table")
    }
    /// Sorted global positions where the forward 16-mer `code` is the minimizer of a valid 32-mer.
    pub fn hits(&self, code: u32) -> &[u32] {
        let k = self.km();
        let (s, e) = sbucket(Self::u32s(&k.base), Self::u64s(&k.bits), code as usize);
        &Self::u32s(&k.pos)[s..e]
    }
    /// Start the first load of the lookup of `code` (hint only; no effect on results).
    #[inline]
    pub fn prefetch_off(&self, code: u32) {
        prefetch(Self::u32s(&self.km().base).as_ptr().wrapping_add(code as usize >> 6) as *const u8);
    }
    /// Start the load of the bucket bits of `code` (its block base should be loaded).
    #[inline]
    pub fn prefetch_bits(&self, code: u32) {
        let k = self.km();
        let blk = code as usize >> 6;
        let p = (blk << 6) + Self::u32s(&k.base)[blk] as usize + (code as usize & 63);
        prefetch(Self::u64s(&k.bits).as_ptr().wrapping_add(p >> 6) as *const u8);
    }
    /// Whole-genome count of the 16-mer `code`: exact from HEAVY_MIN on, 0 below it.
    #[inline]
    pub fn count(&self, code: u32) -> u32 {
        self.km().heavy.get(&code).copied().unwrap_or(0)
    }
    /// Minimizer order key of the 16-mer `code`.
    #[inline]
    pub fn key(&self, code: u32) -> u64 {
        mkey(self.count(code), code)
    }
    /// Start the load of the genome word at g (hint only).
    #[inline]
    pub fn prefetch_word(&self, g: usize) {
        prefetch(self.genome.as_ptr().wrapping_add(g >> 2));
    }
    /// Start the load of the first positions of a hit list (hint only).
    #[inline]
    pub fn prefetch_hits(h: &[u32]) {
        if !h.is_empty() {
            prefetch(h.as_ptr() as *const u8);
            if h.len() > 16 {
                prefetch(h.as_ptr().wrapping_add(h.len() / 2) as *const u8);
            }
        }
    }
    /// raw 2-bit genome (for fingerprints)
    pub fn genome_bytes(&self) -> &[u8] {
        &self.genome
    }
    #[inline]
    pub fn base(&self, i: usize) -> u32 {
        base(&self.genome, i)
    }
    /// 32 bases starting at g packed into a u64, base g in the lowest 2 bits.
    #[inline]
    pub fn word(&self, g: usize) -> u64 {
        let b = g >> 2;
        if b + 16 <= self.genome.len() {
            let v = u128::from_le_bytes(self.genome[b..b + 16].try_into().unwrap());
            (v >> (2 * (g & 3))) as u64
        } else {
            (0..32).fold(0u64, |w, i| if g + i < self.genome.len() * 4 { w | ((base(&self.genome, g + i) as u64) << (2 * i)) } else { w })
        }
    }
    /// (contig index, 0-based offset) of a global position.
    pub fn locate(&self, g: u64) -> (usize, u64) {
        let cs = &self.meta.contigs;
        let i = cs.partition_point(|c| c.start <= g) - 1;
        (i, g - cs[i].start)
    }
    pub fn global(&self, contig: &str, p: u64) -> Option<u64> {
        self.meta.contigs.iter().find(|c| c.name == contig).filter(|c| p < c.len).map(|c| c.start + p)
    }
    pub fn seq(&self, g: u64, n: usize) -> String {
        (0..n).map(|i| b"ACGT"[self.base(g as usize + i) as usize] as char).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rc_roundtrip() {
        let c = code16(b"ACGTTGCAAACCCGGG").unwrap();
        assert_eq!(decode16(rc16(c)), "CCCGGGTTTGCAACGT");
        assert_eq!(rc16(rc16(c)), c);
    }
    #[test]
    fn valid_bits_edges() {
        let contigs = vec![Contig { name: "a".into(), start: 0, len: 40 }, Contig { name: "b".into(), start: 40, len: 10 }];
        let nruns = vec![20u32, 22];
        let v = valid_bits(50, &contigs, &nruns);
        let ok: Vec<usize> = (0..50).filter(|&p| is_valid(&v, p)).collect();
        // contig a: starts 0..=24 valid except those covering 20..22 -> 5..=21 invalid
        let expect: Vec<usize> = (0..=4).chain(22..=24).collect();
        assert_eq!(ok, expect);
    }
}

/// Software prefetch of the cache line holding p into all cache levels.
#[inline(always)]
pub fn prefetch(p: *const u8) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint; it never faults, whatever the address.
    #[allow(unused_unsafe)]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p as *const i8);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}
