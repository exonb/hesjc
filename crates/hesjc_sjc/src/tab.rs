//! Compact pattern tables. The read tables of a sample hold tens of millions of sorted patterns; as plain `Vec<(Key, u32)>`
//! they cost 20-90 bytes each. `Tab` keeps them in blocks of at most `K::BLOCK` records of one reference, each block laid out
//! column by column (`Rec::put_block`, `col.rs`: about 2-3 bytes a pattern), so a block decodes on its own. The bytes are those
//! of the `.sjc` file: a table is read by copying them, written by copying them back. Consumers iterate (blocks decode lazily
//! and in parallel by block range).
//!
//! File mode (`Sjc::open`: a pass over one sample at a time, and the low-memory tier): the table stays in its `.sjc` file and only
//! the block index is resident; a block is read (a run of up to `READ_AHEAD` bytes at a time) and decoded when it is iterated.
use crate::types::{Blk, Bytes, Canon, Owner, Rec, Tab, TabBuilder};
use anyhow::{bail, Result};
use std::borrow::Cow;
use std::cell::RefCell;
use std::fmt;
use std::fs::File;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

/// bytes of consecutive blocks read at once in file mode
const READ_AHEAD: usize = 1 << 20;

thread_local! {
    /// file mode: (table id, file offset of the bytes, the bytes of consecutive blocks)
    static AHEAD: RefCell<(u64, u64, Vec<u8>)> = const { RefCell::new((0, 0, Vec::new())) };
}

#[cfg(unix)]
pub fn read_exact_at(f: &File, buf: &mut [u8], off: u64) -> std::io::Result<()> {
    use std::os::unix::fs::FileExt;
    f.read_exact_at(buf, off)
}

#[cfg(windows)]
pub fn read_exact_at(f: &File, mut buf: &mut [u8], mut off: u64) -> std::io::Result<()> {
    use std::os::windows::fs::FileExt;
    while !buf.is_empty() {
        let n = f.seek_read(buf, off)?;
        if n == 0 {
            return Err(std::io::ErrorKind::UnexpectedEof.into());
        }
        buf = &mut buf[n..];
        off += n as u64;
    }
    Ok(())
}

impl<K: Rec> Default for Tab<K> {
    fn default() -> Self {
        Tab { n: 0, data: Bytes::Mem(Arc::new(Vec::new())), blocks: Vec::new(), _k: PhantomData }
    }
}

impl<K: Rec> Clone for Tab<K> {
    fn clone(&self) -> Self {
        Tab { n: self.n, data: self.data.clone(), blocks: self.blocks.clone(), _k: PhantomData }
    }
}

impl<K: Rec> fmt::Debug for Tab<K> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Tab({} patterns, {} bytes{})", self.n, self.data_len(), if self.on_disk() { " on disk" } else { "" })
    }
}

/// Sorted records -> their blocks as `TabBuilder::push` cuts them (`K::BLOCK` records, a new block at each reference), encoded in
/// parallel: the bytes, the blocks (offsets from 0) and the records taken. `last` = no more records follow; otherwise a final block
/// that could still grow is left out.
fn put_blocks<K: Rec>(v: &[(K, u32)], last: bool) -> (Vec<u8>, Vec<Blk>, usize) {
    let mut cuts: Vec<(usize, usize)> = Vec::new();
    let mut s = 0;
    for i in 1..=v.len() {
        if i - s == K::BLOCK || (i < v.len() && v[i].0.ref_id() != v[s].0.ref_id()) || (i == v.len() && last) {
            cuts.push((s, i));
            s = i;
        }
    }
    let parts: Vec<(Vec<u8>, i64, i64)> = he_par::global().map(&cuts, |&(a, b)| {
            let mut d = Vec::new();
            K::put_block(&v[a..b], &mut d);
            let (lo, hi) = v[a..b].iter().fold((i64::MAX, i64::MIN), |m, (k, _)| {
                let (s, e) = k.span();
                (m.0.min(s), m.1.max(e))
            });
            (d, lo, hi)
        });
    let mut data = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
    let mut blocks = Vec::with_capacity(parts.len());
    for (&(a, b), (d, lo, hi)) in cuts.iter().zip(parts) {
        blocks.push(Blk { off: data.len() as u64, len: d.len(), n: b - a, ref_id: v[a].0.ref_id(), lo, hi });
        data.extend_from_slice(&d);
    }
    (data, blocks, s)
}

impl<K: Rec> Default for TabBuilder<K> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: Rec> TabBuilder<K> {
    pub fn new() -> Self {
        TabBuilder { data: Vec::new(), blocks: Vec::new(), n: 0, pending: Vec::with_capacity(K::BLOCK) }
    }
    pub fn push(&mut self, k: &K, cnt: u32) {
        if self.pending.len() == K::BLOCK || self.pending.last().is_some_and(|x| x.0.ref_id() != k.ref_id()) {
            self.flush();
        }
        self.pending.push((k.clone(), cnt));
    }
    fn flush(&mut self) {
        if self.pending.is_empty() {
            return;
        }
        let off = self.data.len();
        K::put_block(&self.pending, &mut self.data);
        let (lo, hi) = self.pending.iter().fold((i64::MAX, i64::MIN), |a, (k, _)| {
            let (s, e) = k.span();
            (a.0.min(s), a.1.max(e))
        });
        let n = self.pending.len();
        self.blocks.push(Blk { off: off as u64, len: self.data.len() - off, n, ref_id: self.pending[0].0.ref_id(), lo, hi });
        self.n += n;
        self.pending.clear();
    }
    /// Append records that follow the ones pushed so far in canonical order: the block left open is completed from their head,
    /// every block they complete is encoded at once (in parallel), the last incomplete one waits for more (`finish` writes it).
    /// The same blocks as `push` one by one; only the open block's records are copied.
    pub fn extend(&mut self, v: Vec<(K, u32)>) {
        let mut h = 0;
        if let Some(r) = self.pending.first().map(|x| x.0.ref_id()) {
            while h < v.len() && self.pending.len() < K::BLOCK && v[h].0.ref_id() == r {
                self.pending.push(v[h].clone());
                h += 1;
            }
            if h == v.len() && self.pending.len() < K::BLOCK {
                return;
            }
            self.flush();
        }
        let (data, blocks, used) = put_blocks(&v[h..], false);
        let base = self.data.len() as u64;
        self.data.extend_from_slice(&data);
        self.blocks.extend(blocks.into_iter().map(|b| Blk { off: b.off + base, ..b }));
        self.n += used;
        self.pending.extend_from_slice(&v[h + used..]);
    }
    pub fn finish(mut self) -> Tab<K> {
        self.flush();
        self.data.shrink_to_fit();
        Tab { n: self.n, data: Bytes::Mem(Arc::new(self.data)), blocks: self.blocks, _k: PhantomData }
    }
}

impl<K: Rec> Tab<K> {
    /// A table of a file: its blocks (offsets in the file). With `bytes` = the bytes of the blocks, read at once, the table is
    /// held in memory; otherwise it stays in the file `f`.
    pub fn from_blocks(blocks: Vec<Blk>, f: &Arc<File>, bytes: Option<Vec<u8>>) -> Tab<K> {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        let n = blocks.iter().map(|b| b.n).sum();
        let base = blocks.first().map_or(0, |b| b.off);
        let blocks = blocks.into_iter().map(|x| Blk { off: x.off - base, ..x }).collect();
        let data = match bytes {
            Some(b) => Bytes::Mem(Arc::new(b)),
            None => Bytes::File { id: NEXT.fetch_add(1, Ordering::Relaxed), f: f.clone(), base },
        };
        Tab { n, data, blocks, _k: PhantomData }
    }
    /// A table whose encoded blocks lie in memory owned elsewhere: block `b` is `owner[at + off .. at + off + len]` (offsets of
    /// `blocks` relative to `at`). No copy; the blocks are checked to lie inside the owner's bytes.
    pub fn from_shared(blocks: Vec<Blk>, owner: Owner, at: usize) -> Result<Tab<K>> {
        let size = (*owner).as_ref().len();
        if let Some(b) = blocks.iter().find(|b| (at as u64).checked_add(b.off).and_then(|x| x.checked_add(b.len as u64)).is_none_or(|e| e > size as u64)) {
            bail!("block at {} + {} ({} bytes) lies outside the {size} bytes it borrows", at, b.off, b.len);
        }
        let n = blocks.iter().map(|b| b.n).sum();
        Ok(Tab { n, data: Bytes::Shared { owner, at }, blocks, _k: PhantomData })
    }
    /// The in-memory bytes of block `k` (None for a table left in its file).
    fn mem(&self, k: &Blk) -> Option<&[u8]> {
        let (d, at): (&[u8], usize) = match &self.data {
            Bytes::Mem(d) => (d, 0),
            Bytes::Shared { owner, at } => ((**owner).as_ref(), *at),
            Bytes::File { .. } => return None,
        };
        let s = at + k.off as usize;
        Some(&d[s..s + k.len])
    }
    /// A table of sorted records: the blocks cut as `TabBuilder` cuts them (`K::BLOCK` records, a new block at each reference),
    /// encoded in parallel; the same bytes.
    pub fn from_slice(v: &[(K, u32)]) -> Tab<K> {
        let (data, blocks, n) = put_blocks(v, true);
        Tab { n, data: Bytes::Mem(Arc::new(data)), blocks, _k: PhantomData }
    }
    /// Fold every record, the blocks decoded in parallel: `f` adds a record to a partial result (`init` makes one), `merge` joins two.
    pub fn par_fold<A: Send>(&self, init: impl Fn() -> A + Sync + Send, f: impl Fn(&mut A, &K, u32) + Sync + Send, merge: impl Fn(A, A) -> A + Sync + Send) -> A {
        he_par::global()
            .map_pieces(self.nblocks(), |r| {
                let (mut a, mut buf) = (init(), Vec::new());
                for b in r {
                    buf.clear();
                    self.decode_block(b, &mut buf);
                    buf.iter().for_each(|(k, c)| f(&mut a, k, *c));
                }
                a
            })
            .into_iter()
            .reduce(&merge)
            .unwrap_or_else(&init)
    }
    pub fn len(&self) -> usize {
        self.n
    }
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }
    pub fn nblocks(&self) -> usize {
        self.blocks.len()
    }
    pub fn blocks(&self) -> &[Blk] {
        &self.blocks
    }
    /// Encoded bytes of the blocks (resident or in the file).
    pub fn data_len(&self) -> usize {
        self.blocks.iter().map(|b| b.len).sum()
    }
    pub fn on_disk(&self) -> bool {
        matches!(self.data, Bytes::File { .. })
    }
    /// Bytes held in memory (the blocks unless left in the file, and their index).
    pub fn heap_bytes(&self) -> usize {
        let d = if self.on_disk() { 0 } else { self.data_len() };
        d + self.blocks.len() * std::mem::size_of::<Blk>()
    }
    /// The bytes of block `b`.
    pub fn block_bytes(&self, b: usize) -> Cow<'_, [u8]> {
        let k = &self.blocks[b];
        if let Some(m) = self.mem(k) {
            return Cow::Borrowed(m);
        }
        let Bytes::File { f, base, .. } = &self.data else { unreachable!("a table not in memory is in its file") };
        let mut v = vec![0u8; k.len];
        read_exact_at(f, &mut v, base + k.off).expect("read a block of a .sjc file");
        Cow::Owned(v)
    }
    /// The records of block `b`, an error when they cannot be read (`decode_block` takes a stored table to be whole).
    pub fn try_block(&self, b: usize) -> Result<Vec<(K, u32)>> {
        let k = &self.blocks[b];
        let mut out = Vec::new();
        match &self.data {
            Bytes::File { f, base, .. } => {
                let mut v = vec![0u8; k.len];
                read_exact_at(f, &mut v, base + k.off)?;
                K::get_block(&v, k.n, k.ref_id, &mut out)?;
            }
            _ => K::get_block(&self.block_bytes(b), k.n, k.ref_id, &mut out)?,
        }
        Ok(out)
    }
    /// The same records, every block written anew in today's layout, in memory.
    pub fn recoded(&self) -> Tab<K> {
        let refs = self.blocks.last().map_or(0, |b| b.ref_id as usize + 1);
        Tab::concat(he_par::map_range(refs, |r| {
            let mut b = TabBuilder::new();
            self.iter_ref(r as u32).for_each(|(k, c)| b.push(&k, c));
            b.finish()
        }))
    }
    /// The blocks of reference `r` as a table over the same bytes.
    pub fn of_ref(&self, r: u32) -> Tab<K> {
        let (a, z) = (self.blocks.partition_point(|x| x.ref_id < r), self.blocks.partition_point(|x| x.ref_id <= r));
        let blocks = self.blocks[a..z].to_vec();
        Tab { n: blocks.iter().map(|b| b.n).sum(), data: self.data.clone(), blocks, _k: PhantomData }
    }
    /// Tables that follow each other in canonical order as one, held in memory.
    pub fn concat(parts: Vec<Tab<K>>) -> Tab<K> {
        let mut data = Vec::with_capacity(parts.iter().map(|t| t.data_len()).sum());
        let mut blocks = Vec::with_capacity(parts.iter().map(|t| t.nblocks()).sum());
        for t in &parts {
            for (b, k) in t.blocks.iter().enumerate() {
                blocks.push(Blk { off: data.len() as u64, ..*k });
                data.extend_from_slice(&t.block_bytes(b));
            }
        }
        Tab { n: parts.iter().map(|t| t.n).sum(), data: Bytes::Mem(Arc::new(data)), blocks, _k: PhantomData }
    }
    /// Decode block `b` into `out` (cleared first).
    pub fn decode_block(&self, b: usize, out: &mut Vec<(K, u32)>) {
        out.clear();
        let k = self.blocks[b];
        let get = |bytes: &[u8], out: &mut Vec<(K, u32)>| K::get_block(bytes, k.n, k.ref_id, out).expect("decode a block of a .sjc table");
        if let Some(m) = self.mem(&k) {
            return get(m, out);
        }
        match &self.data {
            Bytes::Mem(_) | Bytes::Shared { .. } => unreachable!("in-memory blocks are decoded above"),
            Bytes::File { id, f, base } => AHEAD.with(|c| {
                let mut a = c.borrow_mut();
                if !(a.0 == *id && a.1 <= k.off && k.off + k.len as u64 <= a.1 + a.2.len() as u64) {
                    // block b and the blocks right after it in the file, up to READ_AHEAD bytes
                    let (off, mut end, mut e) = (k.off, k.off + k.len as u64, b + 1);
                    while e < self.blocks.len() && self.blocks[e].off == end && (end + self.blocks[e].len as u64 - off) as usize <= READ_AHEAD {
                        end += self.blocks[e].len as u64;
                        e += 1;
                    }
                    a.2.resize((end - off) as usize, 0);
                    read_exact_at(f, &mut a.2, base + off).expect("read a block of a .sjc file");
                    (a.0, a.1) = (*id, off);
                }
                let at = (k.off - a.1) as usize;
                get(&a.2[at..at + k.len], out)
            }),
        }
    }
    /// The records, block by block.
    pub fn iter(&self) -> impl Iterator<Item = (K, u32)> + '_ {
        self.iter_blocks(0..self.blocks.len())
    }
    /// The records of blocks `bs`, in order.
    pub fn iter_blocks<'a>(&'a self, mut bs: impl Iterator<Item = usize> + 'a) -> impl Iterator<Item = (K, u32)> + 'a {
        // one buffer for all blocks, emptied from its end: a new one per block is large enough to go to the system each time
        let mut v = Vec::new();
        std::iter::from_fn(move || loop {
            if let Some(x) = v.pop() {
                return Some(x);
            }
            self.decode_block(bs.next()?, &mut v);
            v.reverse();
        })
    }
    /// The records of one reference, in table order.
    pub fn iter_ref(&self, r: u32) -> impl Iterator<Item = (K, u32)> + '_ {
        let b0 = self.blocks.partition_point(|x| x.ref_id < r);
        let b1 = self.blocks.partition_point(|x| x.ref_id <= r);
        self.iter_blocks(b0..b1)
    }
    /// The records of one reference in the blocks that overlap [lo, hi): all that overlap it, and some beside.
    pub fn iter_ref_in(&self, r: u32, lo: i64, hi: i64) -> impl Iterator<Item = (K, u32)> + '_ {
        let b0 = self.blocks.partition_point(|x| x.ref_id < r);
        let b1 = self.blocks.partition_point(|x| x.ref_id <= r);
        self.iter_blocks((b0..b1).filter(move |&b| self.blocks[b].lo < hi && self.blocks[b].hi > lo))
    }
    /// The records of one reference from `lo` on: the blocks whose records all end before `lo` are skipped (a region of a long
    /// reference without decoding what lies before it). Records that end before `lo` can still come, from the blocks read.
    pub fn iter_ref_from(&self, r: u32, lo: i64) -> impl Iterator<Item = (K, u32)> + '_ {
        let b0 = self.blocks.partition_point(|x| x.ref_id < r);
        let b1 = self.blocks.partition_point(|x| x.ref_id <= r);
        let first = (b0..b1).find(|&b| self.blocks[b].hi >= lo).unwrap_or(b1);
        self.iter_blocks(first..b1)
    }
    /// Contiguous block ranges of about equal size, for parallel scans.
    pub fn block_ranges(&self, parts: usize) -> Vec<(usize, usize)> {
        let nb = self.nblocks();
        if nb == 0 {
            return Vec::new();
        }
        let sz = nb.div_ceil(parts.max(1)).max(1);
        (0..nb).step_by(sz).map(|a| (a, (a + sz).min(nb))).collect()
    }
}

impl<K: Rec + Canon> Tab<K> {
    /// The table with other barcode ids: `rm[id]` for `id`, each new id once. No two patterns become one and only those that differ in
    /// nothing before the barcode change places, so every block keeps its number of records: runs of blocks are renumbered apart,
    /// in parallel, each looking into its neighbours for the rest of the patterns at its ends.
    pub fn renumbered(self, rm: &[u32]) -> Tab<K> {
        const RUN: usize = 16;
        let nb = self.nblocks();
        let parts = he_par::map_range(nb.div_ceil(RUN), |i| {
            let (a, z) = (i * RUN, ((i + 1) * RUN).min(nb));
            let (mut v, mut buf) = (Vec::new(), Vec::new());
            // the patterns before block a that go on in it, nearest block first
            let mut before: Vec<Vec<(K, u32)>> = Vec::new();
            self.decode_block(a, &mut v);
            for b in (0..a).rev() {
                self.decode_block(b, &mut buf);
                let from = buf.iter().rposition(|x| !x.0.same_pattern(&v[0].0)).map_or(0, |p| p + 1);
                let whole = from == 0;
                before.push(buf.split_off(from));
                if !whole {
                    break;
                }
            }
            let own = before.iter().map(Vec::len).sum::<usize>();
            let mut v: Vec<(K, u32)> = before.into_iter().rev().flatten().chain(v).collect();
            for b in a + 1..z {
                self.decode_block(b, &mut buf);
                v.append(&mut buf);
            }
            let end = v.len();
            for b in z..nb {
                self.decode_block(b, &mut buf);
                let n = buf.iter().position(|x| !x.0.same_pattern(&v[end - 1].0)).unwrap_or(buf.len());
                let whole = n == buf.len();
                v.extend(buf.drain(..n));
                if !whole {
                    break;
                }
            }
            v.iter_mut().for_each(|x| *x.0.bc_mut() = rm[*x.0.bc_mut() as usize]);
            v.chunk_by_mut(|x, y| x.0.same_pattern(&y.0)).filter(|g| g.len() > 1).for_each(|g| g.sort_unstable_by(|x, y| x.0.canon(&y.0)));
            put_blocks(&v[own..end], true)
        });
        let n = self.n;
        drop(self);
        let mut data = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
        let mut blocks = Vec::with_capacity(nb);
        for (d, b, _) in parts {
            blocks.extend(b.into_iter().map(|b| Blk { off: b.off + data.len() as u64, ..b }));
            data.extend_from_slice(&d);
        }
        Tab { n, data: Bytes::Mem(Arc::new(data)), blocks, _k: PhantomData }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{ExKey, SpKey};

    fn ex(r: u32, s: u32, c: u32) -> (ExKey, u32) {
        (ExKey { ref_id: r, ori: 1, flags: (s % 3) as u8, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: s, alen: 100 + s % 7, bc: 0, net: 0 }, c)
    }

    #[test]
    fn roundtrip_blocks_and_reference_ranges() {
        // three references, ~2.5 blocks each
        let mut v = Vec::new();
        for r in 0..3u32 {
            for i in 0..(ExKey::BLOCK as u32 * 5 / 2) {
                v.push(ex(r, i * 3, 1 + i % 5));
            }
        }
        let t = Tab::from_slice(&v);
        assert_eq!(t.len(), v.len());
        assert_eq!(t.nblocks(), 9);
        assert!(t.blocks().iter().all(|b| b.n <= ExKey::BLOCK && b.lo <= b.hi));
        assert_eq!(t.iter().collect::<Vec<_>>(), v);
        for r in 0..4u32 {
            let want: Vec<_> = v.iter().filter(|x| x.0.ref_id == r).cloned().collect();
            assert_eq!(t.iter_ref(r).collect::<Vec<_>>(), want, "reference {}", r);
        }
        let mut n = 0;
        let mut buf = Vec::new();
        for (a, b) in t.block_ranges(4) {
            for k in a..b {
                t.decode_block(k, &mut buf);
                n += buf.len();
            }
        }
        assert_eq!(n, v.len());
        assert!(Tab::<SpKey>::default().iter().next().is_none());
    }

    /// Renumbered in blocks = renumbered as a whole and sorted; patterns with more cells than several runs of blocks hold, too.
    #[test]
    fn renumbered_is_sorted_anew() {
        let cells = 40 * ExKey::BLOCK as u32;
        let rm: Vec<u32> = (0..=cells).map(|i| if i == 0 { 0 } else { ((i - 1) as u64 * 7919 % cells as u64) as u32 + 1 }).collect();
        let mut v: Vec<(ExKey, u32)> = Vec::new();
        for (s, n) in [(1, 5), (2, cells), (3, 9000), (7, 1), (8, 20_000)] {
            v.extend((0..n).map(|c| { let (mut k, _) = ex(s / 5, s * 6, 1); k.bc = c + 1; (k, 1 + c % 3) }));
        }
        let mut want = v.clone();
        want.iter_mut().for_each(|x| x.0.bc = rm[x.0.bc as usize]);
        want.sort_by(|a, b| a.0.canon(&b.0));
        let (got, want) = (Tab::from_slice(&v).renumbered(&rm), Tab::from_slice(&want));
        assert_eq!(got.iter().collect::<Vec<_>>(), want.iter().collect::<Vec<_>>());
        assert!((0..want.nblocks()).all(|b| got.block_bytes(b) == want.block_bytes(b)) && got.nblocks() == want.nblocks());
    }
}
