//! Column codec of the blocks of the read tables: a column of n unsigned integers in the smallest of four forms (a tag byte first):
//!   0 all equal: the value (varint)
//!   1 varints
//!   2 bit-packed: the width (1 byte), then n values of that width, least significant bit first
//!   3 one value and its exceptions: the value (varint), a bitmap of n bits (set = exception), then the exceptions as a column
//!     (forms 0 - 2) of their count
//!   4, 5 Huffman (v9 and older, read only): 4 a dictionary of 2 - 256 values (k - 1, the values ascending as varint steps, code
//!     lengths of 4 bits, the codes); 5 buckets (a bitmap of the 76 symbols of `sym`, the code lengths of those used, the codes, each
//!     followed by its raw bits). Canonical codes of at most 11 bits, least significant bit first
//!   6 tANS over 2 - 256 distinct values, 7 tANS over the bucket symbols of `sym`: the value itself below 16, else its bit length
//!     (16 + length - 5) with the bits below the top one raw. A head of bits: table bits (4), k - 1 (8), the symbols ascending
//!     (the first, then the steps) each with its share of the table (Elias gamma; the last share is what remains), to a whole byte;
//!     then the values in up to 4 streams of equal runs (`LANES`; the byte lengths of all but the first as varints, the last stream
//!     first), each its first state, then per value its raw bits and the bits of the next state
//! tANS spends a fraction of a bit on a frequent value where a Huffman code needs a whole one. An empty column takes no bytes. Every
//! column of a block knows its length from the block, so none is stored.
use crate::types::Cur;
use anyhow::{bail, Result};
use std::sync::atomic::{AtomicBool, Ordering};

/// Write the entropy-coded forms (6, 7) where they are smaller (`set_compress`; on by default). The readers take every form, so a
/// file of either setting is the same format.
static COMPRESS: AtomicBool = AtomicBool::new(true);

/// Turn the entropy-coded forms of the written blocks on or off (process-wide, before tables are built).
pub fn set_compress(on: bool) {
    COMPRESS.store(on, Ordering::Relaxed);
}

fn vlen(mut x: u64) -> usize {
    let mut n = 1;
    while x >= 0x80 {
        x >>= 7;
        n += 1;
    }
    n
}

pub fn put_varint(b: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        b.push((v as u8) | 0x80);
        v >>= 7;
    }
    b.push(v as u8);
}

impl<'a> Cur<'a> {
    pub fn u64le(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    pub fn string(&mut self) -> Result<String> {
        let n = self.varint()? as usize;
        Ok(String::from_utf8_lossy(self.take(n)?).to_string())
    }
    pub fn new(b: &'a [u8]) -> Cur<'a> {
        Cur { b, p: 0 }
    }
    pub fn u8(&mut self) -> Result<u8> {
        let Some(&v) = self.b.get(self.p) else { bail!("sjc block: unexpected end") };
        self.p += 1;
        Ok(v)
    }
    pub fn varint(&mut self) -> Result<u64> {
        let (mut v, mut s) = (0u64, 0u32);
        loop {
            let x = self.u8()?;
            if s >= 64 {
                bail!("sjc block: varint too long");
            }
            v |= ((x & 0x7f) as u64) << s;
            if x & 0x80 == 0 {
                return Ok(v);
            }
            s += 7;
        }
    }
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let Some(x) = self.b.get(self.p..self.p + n) else { bail!("sjc block: unexpected end") };
        self.p += n;
        Ok(x)
    }
    pub fn done(&self) -> bool {
        self.p == self.b.len()
    }
}

fn width(v: &[u64]) -> u32 {
    v.iter().map(|&x| 64 - x.leading_zeros()).max().unwrap_or(0)
}

fn packed_len(n: usize, w: u32) -> usize {
    (n * w as usize).div_ceil(8)
}

/// size and form of the plain forms 0 - 2
fn plain(v: &[u64]) -> (usize, u8) {
    if v.iter().all(|&x| x == v[0]) {
        return (1 + vlen(v[0]), 0);
    }
    let var = 1 + v.iter().map(|&x| vlen(x)).sum::<usize>();
    let bits = 2 + packed_len(v.len(), width(v));
    if var <= bits {
        (var, 1)
    } else {
        (bits, 2)
    }
}

fn put_plain(b: &mut Vec<u8>, v: &[u64], form: u8) {
    b.push(form);
    match form {
        0 => put_varint(b, v[0]),
        1 => v.iter().for_each(|&x| put_varint(b, x)),
        _ => {
            let w = width(v);
            b.push(w as u8);
            let mut acc: u128 = 0;
            let mut have = 0u32;
            for &x in v {
                acc |= (x as u128) << have;
                have += w;
                while have >= 8 {
                    b.push(acc as u8);
                    acc >>= 8;
                    have -= 8;
                }
            }
            if have > 0 {
                b.push(acc as u8);
            }
        }
    }
}

/// Values of a long column coded together
const CHUNK: usize = 8192;

/// A column longer than a block of patterns, in chunks with a code of their own.
pub fn put_long(b: &mut Vec<u8>, v: &[u64]) {
    v.chunks(CHUNK).for_each(|c| put_col(b, c));
}
pub fn get_long(r: &mut Cur, n: usize) -> Result<Vec<u64>> {
    let mut v = Vec::new();
    while v.len() < n {
        v.extend(get_col(r, CHUNK.min(n - v.len()))?);
    }
    Ok(v)
}

/// The distinct values of a column with their counts, ascending
fn distinct(v: &[u64]) -> Vec<(u64, u64)> {
    let max = v.iter().copied().max().unwrap_or(0);
    if max < 4096 {
        let mut c = vec![0u32; max as usize + 1];
        v.iter().for_each(|&x| c[x as usize] += 1);
        return c.iter().enumerate().filter(|x| *x.1 > 0).map(|(i, &n)| (i as u64, n as u64)).collect();
    }
    let mut s = v.to_vec();
    s.sort_unstable();
    s.chunk_by(|a, b| a == b).map(|g| (g[0], g.len() as u64)).collect()
}

/// Append column `v` in its smallest form (the entropy-coded ones by their computed size).
pub fn put_col(b: &mut Vec<u8>, v: &[u64]) {
    if v.is_empty() {
        return;
    }
    let dv = distinct(v);
    let (sz, form) = plain(v);
    if dv.len() == 1 {
        return put_plain(b, v, form);
    }
    // form 3: the most frequent value and the column of the others
    let common = dv.iter().max_by_key(|x| (x.1, std::cmp::Reverse(x.0))).unwrap().0;
    let ex: Vec<u64> = v.iter().copied().filter(|&x| x != common).collect();
    let (esz, eform) = plain(&ex);
    let xsz = 1 + vlen(common) + v.len().div_ceil(8) + esz;
    if COMPRESS.load(Ordering::Relaxed) {
        let dict = (dv.len() <= 256).then(|| Model::new(dv, 0));
        let buckets = Model::of_buckets(v);
        let best = match dict {
            Some(d) if d.bytes <= buckets.bytes => d,
            _ => buckets,
        };
        if best.bytes < sz.min(xsz) {
            return put_tans(b, v, &best);
        }
    }
    if xsz >= sz {
        return put_plain(b, v, form);
    }
    b.push(3);
    put_varint(b, common);
    let mut bm = vec![0u8; v.len().div_ceil(8)];
    v.iter().enumerate().filter(|x| *x.1 != common).for_each(|(k, _)| bm[k / 8] |= 1 << (k % 8));
    b.extend_from_slice(&bm);
    put_plain(b, &ex, eform);
}

/// longest code of the Huffman forms
const MAXLEN: u32 = 11;
/// bucket symbols (forms 5, 7): 0 - 15, then bit lengths 5 - 64
const NSYM: usize = 76;

/// Bucket symbol of a value and the number of raw bits after it.
fn sym(x: u64) -> (usize, u32) {
    if x < 16 {
        (x as usize, 0)
    } else {
        let bl = 64 - x.leading_zeros();
        (16 + (bl - 5) as usize, bl - 1)
    }
}
/// Raw bits after a bucket symbol, and the value of the two.
fn raw_bits(s: usize) -> u32 {
    if s < 16 { 0 } else { (s - 16 + 5) as u32 - 1 }
}
fn bucket_val(s: usize, x: u64) -> u64 {
    if s < 16 { s as u64 } else { 1u64 << raw_bits(s) | x }
}

/// A tANS model of a column: the table bits, the symbols ascending with their shares of the 2^bits states, and the size of the
/// column coded with it. `buckets`: the symbols are those of `sym`.
struct Model {
    bits: u32,
    syms: Vec<(u64, u32)>,
    buckets: bool,
    bytes: usize,
}

/// Bits of an Elias gamma code
fn gamma_len(x: u64) -> u32 {
    2 * (63 - x.leading_zeros()) + 1
}

impl Model {
    /// from the distinct symbols with their counts, ascending; `raw`: the raw bits of the column
    fn new(freq: Vec<(u64, u64)>, raw: u64) -> Model {
        let n: u64 = freq.iter().map(|x| x.1).sum();
        // a table of about half the values, never less than two states a symbol
        let bits = (63 - n.leading_zeros()).clamp(6, 11).saturating_sub(1).max(65 - (freq.len() as u64).leading_zeros()).min(11);
        let t = 1i64 << bits;
        let mut syms: Vec<(u64, u32)> = freq.iter().map(|x| (x.0, ((x.1 * t as u64 + n / 2) / n).max(1) as u32)).collect();
        // the rounding is settled on the largest shares
        let mut over = syms.iter().map(|x| x.1 as i64).sum::<i64>() - t;
        while over != 0 {
            let m = syms.iter_mut().max_by_key(|x| x.1).unwrap();
            let d = if over < 0 { over } else { over.min((m.1 as i64 / 8).max(1)) };
            m.1 = (m.1 as i64 - d) as u32;
            over -= d;
        }
        let head: u32 = 12 + 1 + syms.windows(2).map(|w| gamma_len(w[1].0 - w[0].0)).sum::<u32>() + if syms[0].0 > 0 { gamma_len(syms[0].0) } else { 0 } + syms.iter().map(|x| gamma_len(x.1 as u64)).sum::<u32>();
        let body: f64 = freq.iter().zip(&syms).map(|(f, s)| f.1 as f64 * (bits as f64 - (s.1 as f64).log2())).sum();
        // about: the streams' states, lengths and last bytes come to 12 bytes at most
        let bytes = 8 + (head as f64 + bits as f64 + body + raw as f64) as usize / 8;
        Model { bits, syms, buckets: false, bytes }
    }
    fn of_buckets(v: &[u64]) -> Model {
        let (mut f, mut raw) = ([0u64; NSYM], 0u64);
        for &x in v {
            let (s, r) = sym(x);
            f[s] += 1;
            raw += r as u64;
        }
        Model { buckets: true, ..Model::new(f.iter().enumerate().filter(|x| *x.1 > 0).map(|(i, &c)| (i as u64, c)).collect(), raw) }
    }
}

/// The symbol (its number) of every state: each symbol's share strewn over the table with an odd step.
fn strew(bits: u32, share: impl Iterator<Item = u32>) -> Vec<u16> {
    let t = 1usize << bits;
    let step = (t >> 1) + (t >> 3) + 3;
    let mut at = vec![0u16; t];
    let mut p = 0;
    for (i, n) in share.enumerate() {
        for _ in 0..n {
            at[p] = i as u16;
            p = (p + step) & (t - 1);
        }
    }
    at
}

/// Forms 6, 7.
fn put_tans(b: &mut Vec<u8>, v: &[u64], m: &Model) {
    let t = 1u32 << m.bits;
    // the states of each symbol, in order: its occurrence k (from its share up) is state `to[from[s] + k]`
    let mut from = Vec::with_capacity(m.syms.len());
    let mut sum = 0u32;
    for x in &m.syms {
        from.push(sum);
        sum += x.1;
    }
    let mut to = vec![0u16; t as usize];
    let mut next = from.clone();
    for (st, &s) in strew(m.bits, m.syms.iter().map(|x| x.1)).iter().enumerate() {
        to[next[s as usize] as usize] = st as u16;
        next[s as usize] += 1;
    }
    // the number of a symbol: direct for small ones
    let small = m.syms.last().unwrap().0 < 4096;
    let mut num = vec![0u16; if small { m.syms.last().unwrap().0 as usize + 1 } else { 0 }];
    if small {
        m.syms.iter().enumerate().for_each(|(i, x)| num[x.0 as usize] = i as u16);
    }
    let number = |x: u64| if small { num[x as usize] as usize } else { m.syms.partition_point(|y| y.0 < x) };
    // one stream: from the last value to the first, the bits the reader takes to the state of the next value; then written forward
    let stream = |v: &[u64]| -> Vec<u8> {
        let mut out = vec![(0u16, 0u8); v.len()];
        let mut st = 0u32;
        for (i, &x) in v.iter().enumerate().rev() {
            let s = number(if m.buckets { sym(x).0 as u64 } else { x });
            let share = m.syms[s].1;
            if i + 1 == v.len() {
                st = to[from[s] as usize] as u32;
                continue;
            }
            let full = st + t;
            // bits to drop so that `full` falls into share .. 2 * share
            let mut w = m.bits - (31 - share.leading_zeros());
            if full >> w < share {
                w -= 1;
            }
            out[i] = ((full & ((1 << w) - 1)) as u16, w as u8);
            st = to[(from[s] + (full >> w) - share) as usize] as u32;
        }
        let mut b = Vec::with_capacity(v.len() / 2 + 8);
        let (mut acc, mut n) = (0u64, 0u32);
        put_raw(&mut b, &mut acc, &mut n, st as u64, m.bits);
        for (&x, &(y, w)) in v.iter().zip(&out) {
            if m.buckets {
                put_raw(&mut b, &mut acc, &mut n, x, sym(x).1);
            }
            put_raw(&mut b, &mut acc, &mut n, y as u64, w as u32);
        }
        end_bits(&mut b, acc, n);
        b
    };
    b.push(if m.buckets { 7 } else { 6 });
    let (mut acc, mut n) = (0u64, 0u32);
    let mut put = |x: u64, w: u32| put_raw(b, &mut acc, &mut n, x, w);
    put(m.bits as u64, 4);
    put(m.syms.len() as u64 - 1, 8);
    let gamma = |put: &mut dyn FnMut(u64, u32), x: u64| {
        let l = 63 - x.leading_zeros();
        put(0, l);
        put(1, 1);
        put(x, l);
    };
    put((m.syms[0].0 > 0) as u64, 1);
    for (i, x) in m.syms.iter().enumerate() {
        let step = if i == 0 { x.0 } else { x.0 - m.syms[i - 1].0 };
        if step > 0 {
            gamma(&mut put, step);
        }
        if i + 1 < m.syms.len() {
            gamma(&mut put, x.1 as u64);
        }
    }
    end_bits(b, acc, n);
    let parts: Vec<Vec<u8>> = v.chunks(lane_len(v.len())).map(stream).collect();
    parts[1..].iter().for_each(|p| put_varint(b, p.len() as u64));
    parts.iter().rev().for_each(|p| b.extend_from_slice(p));
}

/// Streams of a tANS column: its values in this many equal runs, read side by side (the reader's steps along one stream wait for
/// each other, those of several do not).
const LANES: usize = 4;
/// Values a stream of a column of `n`
fn lane_len(n: usize) -> usize {
    if n < 64 * LANES { n } else { n.div_ceil(LANES) }
}

/// The Elias gamma code at `pos`.
fn get_gamma(b: &[u8], pos: &mut usize) -> Result<u64> {
    let mut l = 0;
    while get_raw(b, pos, 1) == 0 {
        l += 1;
        if l > 63 {
            bail!("sjc block: bad number");
        }
    }
    Ok(1u64 << l | get_raw(b, pos, l))
}

/// Read `n` values of form 6 or 7 (`buckets`).
fn get_tans(r: &mut Cur, n: usize, buckets: bool, out: &mut Vec<u64>) -> Result<()> {
    let b = &r.b[r.p..];
    let mut pos = 0usize;
    let bits = get_raw(b, &mut pos, 4) as u32;
    let k = get_raw(b, &mut pos, 8) as usize + 1;
    if !(5..=11).contains(&bits) {
        bail!("sjc block: table bits {bits}");
    }
    let t = 1u32 << bits;
    let (mut syms, mut share) = (Vec::with_capacity(k), Vec::with_capacity(k));
    let mut x = if get_raw(b, &mut pos, 1) == 1 { get_gamma(b, &mut pos)? } else { 0 };
    let mut left = t as u64;
    for i in 0..k {
        if i > 0 {
            x = x.wrapping_add(get_gamma(b, &mut pos)?);
        }
        let s = if i + 1 < k { get_gamma(b, &mut pos)? } else { left };
        if s == 0 || s > left || (buckets && x as usize >= NSYM) {
            bail!("sjc block: bad table");
        }
        left -= s;
        syms.push(x);
        share.push(s as u32);
    }
    // state -> symbol number (16 bits), bits to the next state (4), its base (12)
    let mut next = share.clone();
    let table: Vec<u32> = strew(bits, share.iter().copied())
        .into_iter()
        .map(|s| {
            let y = next[s as usize];
            next[s as usize] += 1;
            let w = bits - (31 - y.leading_zeros());
            s as u32 | w << 16 | ((y << w) - t) << 20
        })
        .collect();
    // what a symbol gives: its value (a bucket's lowest) and the raw bits added to it
    let vals: Vec<(u64, u32)> = syms.iter().map(|&x| if buckets { (bucket_val(x as usize, 0), raw_bits(x as usize)) } else { (x, 0) }).collect();
    // one look (57 bits) holds the raw bits and the state's, but for the longest buckets
    let long = vals.iter().any(|x| x.1 > 46);
    r.p += pos.div_ceil(8);
    if r.p > r.b.len() {
        bail!("sjc block: unexpected end");
    }
    // the streams: the lengths of all but the first, then the last stream first
    let m = lane_len(n);
    let lanes = n.div_ceil(m);
    let mut len = [0usize; LANES];
    for l in &mut len[1..lanes] {
        *l = r.varint()? as usize;
    }
    let mut s = [Lane::default(); LANES];
    for i in (1..lanes).rev() {
        s[i] = Lane { b: r.take(len[i])?, pos: 0, st: 0, last: 0 };
    }
    s[0].b = &r.b[r.p..];
    s[..lanes].iter_mut().for_each(|l| l.st = get_raw(l.b, &mut l.pos, bits) as usize);
    let at = out.len();
    out.resize(at + n, 0);
    let o = &mut out[at..];
    let mut i = 0;
    if lanes == LANES && !long {
        // all streams abreast as far as the last, shorter one goes
        let (a, x) = o.split_at_mut(m);
        let (b, x) = x.split_at_mut(m);
        let (c, d) = x.split_at_mut(m);
        let [mut l0, mut l1, mut l2, mut l3] = s;
        for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
            *a = l0.step(&table, &vals);
            *b = l1.step(&table, &vals);
            *c = l2.step(&table, &vals);
            *d = l3.step(&table, &vals);
        }
        s = [l0, l1, l2, l3];
        i = n - (LANES - 1) * m;
    }
    for (k, l) in s[..lanes].iter_mut().enumerate() {
        for x in &mut o[k * m..n.min((k + 1) * m)][i.min(n - k * m)..] {
            *x = if long { l.step_long(&table, &vals) } else { l.step(&table, &vals) };
        }
        // the last value has no next state: the bits its state would take are not there
        l.pos -= l.last;
        if l.pos.div_ceil(8) > l.b.len() {
            bail!("sjc block: unexpected end");
        }
    }
    r.p += s[0].pos.div_ceil(8);
    Ok(())
}

/// A stream being read.
#[derive(Clone, Copy, Default)]
struct Lane<'a> {
    b: &'a [u8],
    pos: usize,
    st: usize,
    last: usize,
}

impl Lane<'_> {
    #[inline(always)]
    fn step(&mut self, table: &[u32], vals: &[(u64, u32)]) -> u64 {
        let e = table[self.st];
        let (x, raw) = vals[(e & 0xffff) as usize];
        let look = peek(self.b, self.pos);
        self.next(e, look >> raw);
        self.pos += raw as usize;
        x | (look & ((1 << raw) - 1))
    }
    /// to the next state, its bits the lowest of `look`
    #[inline(always)]
    fn next(&mut self, e: u32, look: u64) {
        self.last = (e >> 16 & 15) as usize;
        self.st = (e >> 20) as usize + (look as usize & ((1 << self.last) - 1));
        self.pos += self.last;
    }
    /// `step` with more raw bits than one look holds
    fn step_long(&mut self, table: &[u32], vals: &[(u64, u32)]) -> u64 {
        let e = table[self.st];
        let (x, raw) = vals[(e & 0xffff) as usize];
        let y = get_raw(self.b, &mut self.pos, raw);
        self.next(e, peek(self.b, self.pos));
        x | y
    }
}

/// Canonical codes of these lengths, bit-reversed (written and read least significant bit first).
fn codes(lens: &[u8]) -> Vec<u32> {
    let mut order: Vec<usize> = (0..lens.len()).filter(|&i| lens[i] > 0).collect();
    order.sort_unstable_by_key(|&i| (lens[i], i));
    let mut out = vec![0u32; lens.len()];
    let (mut code, mut prev) = (0u32, 0u8);
    for i in order {
        code <<= lens[i] - prev;
        prev = lens[i];
        out[i] = code.reverse_bits() >> (32 - lens[i] as u32);
        code += 1;
    }
    out
}

/// Decoding table of these lengths: entry (symbol << 4 | length) at every index whose low bits are the symbol's code.
fn table(lens: &[u8]) -> (Vec<u16>, u32) {
    let maxl = lens.iter().copied().max().unwrap_or(0) as u32;
    let mut t = vec![0u16; 1 << maxl];
    for (i, &c) in codes(lens).iter().enumerate() {
        let l = lens[i] as u32;
        if l > 0 {
            for k in 0..1usize << (maxl - l) {
                t[c as usize | k << l] = (i as u16) << 4 | l as u16;
            }
        }
    }
    (t, maxl)
}

/// Add `w` (<= 32) bits of `x` to the stream `(acc, n)` and move its whole bytes to `b`.
fn put_bits(b: &mut Vec<u8>, acc: &mut u64, n: &mut u32, x: u64, w: u32) {
    *acc |= (x & ((1u64 << w) - 1)) << *n;
    *n += w;
    while *n >= 8 {
        b.push(*acc as u8);
        *acc >>= 8;
        *n -= 8;
    }
}

fn put_raw(b: &mut Vec<u8>, acc: &mut u64, n: &mut u32, x: u64, w: u32) {
    if w > 32 {
        put_bits(b, acc, n, x, 32);
        put_bits(b, acc, n, x >> 32, w - 32);
    } else if w > 0 {
        put_bits(b, acc, n, x, w);
    }
}

fn end_bits(b: &mut Vec<u8>, acc: u64, n: u32) {
    if n > 0 {
        b.push(acc as u8);
    }
}

/// 57 or more bits of `b` from bit `pos` (zeros past the end).
fn peek(b: &[u8], pos: usize) -> u64 {
    let i = pos >> 3;
    let w = match b.get(i..i + 8) {
        Some(x) => u64::from_le_bytes(x.try_into().unwrap()),
        None => {
            let mut x = [0u8; 8];
            let t = &b[i.min(b.len())..];
            x[..t.len()].copy_from_slice(t);
            u64::from_le_bytes(x)
        }
    };
    w >> (pos & 7)
}

fn get_raw(b: &[u8], pos: &mut usize, w: u32) -> u64 {
    if w == 0 {
        return 0;
    }
    let lo = peek(b, *pos) & ((1u64 << w.min(32)) - 1);
    *pos += w.min(32) as usize;
    if w <= 32 {
        return lo;
    }
    let hi = peek(b, *pos) & ((1u64 << (w - 32)) - 1);
    *pos += (w - 32) as usize;
    lo | hi << 32
}

fn get_nibbles(r: &mut Cur, k: usize) -> Result<Vec<u8>> {
    let x = r.take(k.div_ceil(2))?;
    let l: Vec<u8> = (0..k).map(|i| (x[i / 2] >> (4 * (i % 2))) & 15).collect();
    if l.iter().any(|&v| v == 0 || v as u32 > MAXLEN) {
        bail!("sjc block: code length");
    }
    Ok(l)
}

/// The `n` codes of a Huffman form from the cursor, as symbols (each followed by `raw(symbol)` raw bits, returned with it).
fn get_codes(r: &mut Cur, lens: &[u8], n: usize, raw: impl Fn(usize) -> u32, out: &mut Vec<u64>, val: impl Fn(usize, u64) -> u64) -> Result<()> {
    let (t, maxl) = table(lens);
    let b = &r.b[r.p..];
    let mask = (1u64 << maxl) - 1;
    let mut pos = 0usize;
    for _ in 0..n {
        let e = t[(peek(b, pos) & mask) as usize];
        let l = (e & 15) as usize;
        if l == 0 {
            bail!("sjc block: bad code");
        }
        pos += l;
        let s = (e >> 4) as usize;
        let x = get_raw(b, &mut pos, raw(s));
        out.push(val(s, x));
    }
    if pos.div_ceil(8) > b.len() {
        bail!("sjc block: unexpected end");
    }
    r.p += pos.div_ceil(8);
    Ok(())
}

fn get_plain(r: &mut Cur, n: usize, form: u8, out: &mut Vec<u64>) -> Result<()> {
    match form {
        0 => {
            let x = r.varint()?;
            out.extend(std::iter::repeat_n(x, n));
        }
        1 => {
            for _ in 0..n {
                out.push(r.varint()?);
            }
        }
        2 => {
            let w = r.u8()? as u32;
            if w > 64 {
                bail!("sjc block: bit width {w}");
            }
            let bytes = r.take(packed_len(n, w))?;
            let mask: u128 = if w == 64 { u64::MAX as u128 } else { (1u128 << w) - 1 };
            let (mut acc, mut have, mut k) = (0u128, 0u32, 0usize);
            for _ in 0..n {
                while have < w {
                    acc |= (bytes[k] as u128) << have;
                    k += 1;
                    have += 8;
                }
                out.push((acc & mask) as u64);
                acc >>= w;
                have -= w;
            }
        }
        f => bail!("sjc block: column form {f}"),
    }
    Ok(())
}

/// Read a column of `n` values.
pub fn get_col(r: &mut Cur, n: usize) -> Result<Vec<u64>> {
    let mut out = Vec::with_capacity(n);
    if n == 0 {
        return Ok(out);
    }
    let form = r.u8()?;
    match form {
        3 => {}
        4 => {
            let k = r.u8()? as usize + 1;
            let mut dv = Vec::with_capacity(k);
            let mut x = r.varint()?;
            dv.push(x);
            for _ in 1..k {
                x = x.wrapping_add(r.varint()?);
                dv.push(x);
            }
            let lens = get_nibbles(r, k)?;
            get_codes(r, &lens, n, |_| 0, &mut out, |s, _| dv[s])?;
            return Ok(out);
        }
        5 => {
            let bm = r.take(NSYM.div_ceil(8))?;
            let syms: Vec<usize> = (0..NSYM).filter(|&i| bm[i / 8] & (1 << (i % 8)) != 0).collect();
            let l = get_nibbles(r, syms.len())?;
            let mut lens = vec![0u8; NSYM];
            syms.iter().zip(&l).for_each(|(&s, &x)| lens[s] = x);
            get_codes(r, &lens, n, raw_bits, &mut out, bucket_val)?;
            return Ok(out);
        }
        6 | 7 => {
            get_tans(r, n, form == 7, &mut out)?;
            return Ok(out);
        }
        _ => {
            get_plain(r, n, form, &mut out)?;
            return Ok(out);
        }
    }
    let m = r.varint()?;
    let bm = r.take(n.div_ceil(8))?;
    let ne = bm.iter().map(|x| x.count_ones() as usize).sum::<usize>();
    let ef = r.u8()?;
    let mut ex = Vec::with_capacity(ne);
    get_plain(r, ne, ef, &mut ex)?;
    let mut e = ex.into_iter();
    for k in 0..n {
        out.push(if bm[k / 8] & (1 << (k % 8)) != 0 { e.next().ok_or_else(|| anyhow::anyhow!("sjc block: exceptions"))? } else { m });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_form_reads_back() {
        let cols: Vec<Vec<u64>> = vec![
            vec![],
            vec![7; 100],
            (0..300).collect(),
            (0..50).map(|i| i * 1_000_003 % 977).collect(),
            (0..1000).map(|i| if i % 17 == 0 { 9000 + i } else { 1 }).collect(),
            vec![u64::MAX, 0, 1, u64::MAX >> 1],
            (0..64).map(|i| 1u64 << i).collect(),
            (0..2048).map(|i| [1, 1, 1, 2, 1, 3, 1, 150][i % 8] + if i % 97 == 0 { 40_000 } else { 0 }).collect(),
            (0..2048).map(|i| [150, 150, 150, 149, 150, 151, 150, 148][i % 8]).collect(),
            (0..3000u64).map(|i| (i * 2654435761) % 300).collect(),
            (0..2048u64).map(|i| if i % 5 == 0 { i * 1_000_000_007 } else { i % 7 }).collect(),
            (0..2048u64).map(|i| if i % 3 == 0 { u64::MAX - i } else { i % 4 }).collect(),
        ];
        for v in &cols {
            let mut b = vec![42u8];
            put_col(&mut b, v);
            b.push(43);
            let mut r = Cur::new(&b);
            assert_eq!(r.u8().unwrap(), 42);
            assert_eq!(&get_col(&mut r, v.len()).unwrap(), v);
            assert_eq!(r.u8().unwrap(), 43);
            assert!(r.done());
        }
    }

    /// The Huffman columns of older files: written by hand, no longer by this program
    #[test]
    fn huffman_forms_are_read() {
        // values 1, 2 with codes 0, 1; values 3 and 16 - 31 (4 raw bits) with codes 0, 1
        for (b, v) in [(vec![4u8, 1, 1, 1, 0x11, 0b0110], vec![1u64, 2, 2, 1]), (vec![5, 8, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0x11, 0b0110], vec![3, 17])] {
            let mut r = Cur::new(&b);
            assert_eq!(get_col(&mut r, v.len()).unwrap(), v);
            assert!(r.done());
        }
    }

    #[test]
    fn tans_forms_read_back() {
        let cols: Vec<Vec<u64>> = vec![
            (0..2048).map(|i| [1, 1, 1, 2, 1, 3, 1, 9][i % 8]).collect(),
            (0..500u64).map(|i| (i * 7919) % 256).collect(),
            (0..2048u64).map(|i| if i % 11 == 0 { 1 << (i % 64) } else { i % 3 }).collect(),
            (0..70_000u64).map(|i| (i % 500 == 0) as u64).collect(),
            (0..5000u64).map(|i| (i as f64).log2().floor() as u64 * 3 + (i % 2) * 1_000).collect(),
            vec![0, u64::MAX],
        ];
        for v in &cols {
            let d = distinct(v);
            let mut ms = vec![Model::of_buckets(v)];
            if d.len() <= 256 {
                ms.push(Model::new(d, 0));
            }
            for m in ms {
                let mut b = Vec::new();
                put_tans(&mut b, v, &m);
                assert!(b.len().abs_diff(m.bytes) <= 16 + v.len() / 400, "size {} guessed {}", b.len(), m.bytes);
                b.push(43);
                let mut r = Cur::new(&b);
                assert_eq!(&get_col(&mut r, v.len()).unwrap(), v);
                assert_eq!(r.u8().unwrap(), 43);
                assert!(r.done());
            }
        }
    }
}
