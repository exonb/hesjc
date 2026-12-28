//! The block index of a `.sjc`: the tables present, each its `table::*` code and its blocks (reference, records, offset, length,
//! lowest start, highest end - lowest start), then the metadata appended after the header's (0, or 1 + offset + length); the
//! index offset (u64) and the magic close the file. Readers follow the last trailer (`SjcFile::open`): files of older builds
//! may hold earlier indexes in the middle, from sections appended in place.
use crate::col::put_varint;
use crate::tab::read_exact_at;
use crate::types::{table, Blk, Cur, PairLinks, Rec, Sjc, SjcFile, Tab, DIRECT, MAGIC_PREFIX, VERSION};
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::sync::Arc;

/// The magic this build writes: `MAGIC_PREFIX`, then `VERSION`.
pub(crate) const MAGIC: [u8; 8] = {
    let mut m = [VERSION; 8];
    let mut i = 0;
    while i < 7 {
        m[i] = MAGIC_PREFIX[i];
        i += 1;
    }
    m
};

fn zz64(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}
fn unzz64(u: u64) -> i64 {
    (u >> 1) as i64 ^ -((u & 1) as i64)
}

/// The index entry of a table (its code and blocks), its bytes written after `out` (offsets from `base`, where `out` starts in
/// the file)
pub fn put_table<K: Rec>(code: u8, t: &Tab<K>, out: &mut Vec<u8>, base: u64) -> Vec<u8> {
    let mut e = vec![code];
    put_varint(&mut e, t.nblocks() as u64);
    for (b, k) in t.blocks.iter().enumerate() {
        let z = t.block_bytes(b);
        for v in [k.ref_id as u64, k.n as u64, base + out.len() as u64, z.len() as u64, zz64(k.lo), (k.hi - k.lo).max(0) as u64] {
            put_varint(&mut e, v);
        }
        out.extend_from_slice(&z);
    }
    e
}

/// The index entry of blocks already in the file
pub(crate) fn entry_of(code: u8, blocks: &[Blk]) -> Vec<u8> {
    let mut e = vec![code];
    put_varint(&mut e, blocks.len() as u64);
    for k in blocks {
        for v in [k.ref_id as u64, k.n as u64, k.off, k.len as u64, zz64(k.lo), (k.hi - k.lo).max(0) as u64] {
            put_varint(&mut e, v);
        }
    }
    e
}

/// The bytes of an index: its table entries, then the appended metadata
pub(crate) fn index_bytes(entries: &[Vec<u8>], meta: Option<(u64, usize)>) -> Vec<u8> {
    let mut idx = Vec::new();
    put_varint(&mut idx, entries.len() as u64);
    for e in entries {
        idx.extend_from_slice(e);
    }
    match meta {
        Some((o, l)) => {
            for v in [1, o, l as u64] {
                put_varint(&mut idx, v);
            }
        }
        None => put_varint(&mut idx, 0),
    }
    idx
}

/// A file of block tables: `magic` (its last byte the version), the header (its length before it), what `put` writes after it (giving
/// the index entry of each table), the index, its offset and the magic again. `.sjc`, `.ssjc` and `.lsjc`.
pub fn container(magic: &[u8; 8], head: &[u8], room: usize, put: impl FnOnce(&mut Vec<u8>) -> Vec<Vec<u8>>) -> Vec<u8> {
    let mut out = Vec::with_capacity(magic.len() * 2 + 12 + head.len() + room + 64 * 1024);
    out.extend_from_slice(magic);
    out.extend_from_slice(&(head.len() as u32).to_le_bytes());
    out.extend_from_slice(head);
    let e = put(&mut out);
    let io = out.len() as u64;
    out.extend_from_slice(&index_bytes(&e, None));
    out.extend_from_slice(&io.to_le_bytes());
    out.extend_from_slice(magic);
    out
}

impl SjcFile {
    /// `len` bytes at `off`
    pub fn at(&self, off: u64, len: usize) -> Result<Vec<u8>> {
        if off.checked_add(len as u64).is_none_or(|e| e > self.size) {
            bail!("sjc: {len} bytes at {off} lie outside the file");
        }
        let mut b = vec![0u8; len];
        read_exact_at(&self.f, &mut b, off)?;
        Ok(b)
    }
    /// Header and block index of a file of a version read as it is (`DIRECT..=VERSION`, the same magic at both ends).
    pub fn open(f: File) -> Result<SjcFile> {
        Self::open_as(f, MAGIC_PREFIX, DIRECT..=VERSION).context("not an .sjc file this program reads (hesjc file upgrade)")
    }
    /// Header and block index of a `container` of these versions
    pub fn open_as(f: File, prefix: &[u8; 7], versions: std::ops::RangeInclusive<u8>) -> Result<SjcFile> {
        let f = Arc::new(f);
        let size = f.metadata()?.len();
        let m = MAGIC.len() as u64;
        let mut x = SjcFile { f, size, head: Vec::new(), tables: Vec::new(), meta: None };
        if size < 2 * m + 12 {
            bail!("truncated file");
        }
        let head = x.at(0, m as usize)?;
        if head[..7] != prefix[..] || !versions.contains(&head[7]) || x.at(size - m, m as usize)? != head {
            bail!("no magic of v{}-v{} at both ends", versions.start(), versions.end());
        }
        let hl = u32::from_le_bytes(x.at(m, 4)?.try_into().unwrap()) as u64;
        x.head = x.at(m + 4, hl as usize)?;
        let io = u64::from_le_bytes(x.at(size - m - 8, 8)?.try_into().unwrap());
        let lo = m + 4 + hl;
        if io > size - m - 8 || io < lo {
            bail!("sjc: bad index offset");
        }
        let idx = x.at(io, (size - m - 8 - io) as usize)?;
        let mut r = Cur::new(&idx);
        for _ in 0..r.varint()? {
            let code = r.u8()?;
            let n = r.varint()? as usize;
            if n > idx.len() {
                bail!("sjc: bad block index");
            }
            let mut t: Vec<Blk> = Vec::with_capacity(n);
            for _ in 0..n {
                let (ref_id, n, off, len) = (r.varint()? as u32, r.varint()? as usize, r.varint()?, r.varint()? as usize);
                let a = unzz64(r.varint()?);
                let e = a + r.varint()? as i64;
                if off < lo || off.checked_add(len as u64).is_none_or(|e| e > io) {
                    bail!("sjc: bad block index");
                }
                t.push(Blk { off, len, n, ref_id, lo: a, hi: e });
            }
            x.tables.push((code, t));
        }
        if r.varint()? == 1 {
            x.meta = Some((r.varint()?, r.varint()? as usize));
        }
        Ok(x)
    }
    /// The blocks of table `code`, if the file has it
    pub fn blocks(&self, code: u8) -> Option<&[Blk]> {
        self.tables.iter().find(|t| t.0 == code).map(|t| &t.1[..])
    }
    /// Table `code` (empty when absent): left in the file (`lazy`) or read into memory
    pub fn table<K: Rec>(&self, code: u8, lazy: bool) -> Result<Tab<K>> {
        let b = self.blocks(code).unwrap_or(&[]).to_vec();
        let bytes = match (lazy, b.first(), b.last()) {
            (false, Some(a), Some(e)) => Some(self.at(a.off, (e.off + e.len as u64 - a.off) as usize)?),
            _ => None,
        };
        Ok(Tab::from_blocks(b, &self.f, bytes))
    }
    /// The pair links, in memory (empty in a file without them)
    pub(crate) fn pair_links(&self) -> Result<PairLinks> {
        let b = self.blocks(table::PAIR_LINKS).unwrap_or(&[]);
        let (Some(a), Some(e)) = (b.first(), b.last()) else { return Ok(PairLinks::default()) };
        let data = self.at(a.off, (e.off + e.len as u64).saturating_sub(a.off) as usize)?;
        let blocks: Vec<Blk> = b.iter().map(|x| Blk { off: x.off.wrapping_sub(a.off), ..*x }).collect();
        if blocks.iter().any(|x| x.off.checked_add(x.len as u64).is_none_or(|e| e > data.len() as u64)) {
            bail!("sjc: bad block index");
        }
        Ok(PairLinks { blocks, data: Arc::new(data) })
    }
    /// The metadata: appended, else the header's
    pub(crate) fn meta(&self) -> Result<String> {
        match self.meta {
            Some((a, l)) => Ok(String::from_utf8(self.at(a, l)?)?),
            None => Ok(Sjc::decode_header(&self.head, false)?.meta),
        }
    }
}
