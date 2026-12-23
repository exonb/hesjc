//! The files before the current version, read into today's `Sjc`:
//!   * v4: one zlib stream of the header fields and the four tables (records, `records.rs`)
//!   * v5: a deflated header, then one deflated block of records per (table, reference), the index and the trailer
//!   * v6: today's blocks (`Rec::get_block`), an index without block spans; v7: the spans, the allele and link blocks always in
//!     the index, appended metadata and the pair section after it
use crate::records;
use crate::types::OldFile;
use anyhow::{anyhow, bail, Result};
use hesjc_sjc::tab::read_exact_at;
use hesjc_sjc::{AlleleSpec, BcMeta, Blk, Cur, ExKey, Link, Rec, Site, Sjc, SpKey, Tab, TabBuilder};
use hesjc_util::util::codec;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

fn at(f: &File, off: u64, len: usize) -> Result<Vec<u8>> {
    let mut b = vec![0u8; len];
    read_exact_at(f, &mut b, off)?;
    Ok(b)
}

/// A v4 file (its bytes).
pub fn v4(z: &[u8]) -> Result<Sjc> {
    let b = codec::inflate(&z[8..])?;
    let mut r = Cur::new(&b);
    let mut s = Sjc::get_fields(&mut r)?;
    let sp = |r: &mut Cur| -> Result<Tab<SpKey>> {
        let n = r.varint()? as usize;
        records::table(n, |st| records::sp(r, st, 0, false))
    };
    s.splice = sp(&mut r)?;
    let ex = |r: &mut Cur| -> Result<Tab<ExKey>> {
        let n = r.varint()? as usize;
        records::table(n, |st| records::ex(r, st, 0, false))
    };
    s.exon = ex(&mut r)?;
    s.fsplice = sp(&mut r)?;
    s.fexon = ex(&mut r)?;
    Ok(s)
}

/// A v5 file: header and block index (head and tail of the file), then the blocks, inflated in parallel a window at a time.
pub fn v5(path: &Path) -> Result<Sjc> {
    let f = File::open(path)?;
    let size = f.metadata()?.len();
    let m = 8u64;
    if size < m + 4 + 16 {
        bail!("sjc v5: truncated file");
    }
    let hl = u32::from_le_bytes(at(&f, m, 4)?.try_into().unwrap()) as usize;
    let h = codec::inflate(&at(&f, m + 4, hl)?)?;
    let io = u64::from_le_bytes(at(&f, size - m - 8, 8)?.try_into().unwrap());
    if io > size - m - 8 {
        bail!("sjc v5: bad index offset");
    }
    let idx = at(&f, io, (size - m - 8 - io) as usize)?;
    let mut hr = Cur::new(&h);
    let mut s = Sjc::get_fields(&mut hr)?;
    // files of the first v5 builds end after the fields
    let (strand, lay) = (|| -> Result<(Option<(u64, u64)>, u64)> { Ok((Some((hr.varint()?, hr.varint()?)), hr.varint()?)) })().unwrap_or((None, 0));
    s.strand_hdr = strand;
    s.pair_info = lay >= 2;
    s.build = hr.varint().unwrap_or(0) as u32;
    let _min_reader = hr.varint().unwrap_or(0);
    let with_bc = lay >= 3;
    if with_bc {
        s.bc = Some(BcMeta::get(&mut hr, false)?);
    }
    let klay = (lay >= 1) as u8;
    let mut ir = Cur::new(&idx);
    // (n, offset, length) of every block, table by table
    let mut tabs: Vec<Vec<(usize, u64, usize)>> = Vec::new();
    for _ in 0..4 {
        let n = ir.varint()? as usize;
        let mut v = Vec::with_capacity(n);
        for _ in 0..n {
            let (_r, k, o, l) = (ir.varint()?, ir.varint()? as usize, ir.varint()?, ir.varint()? as usize);
            if o + l as u64 > io {
                bail!("sjc v5: block out of range");
            }
            v.push((k, o, l));
        }
        tabs.push(v);
    }
    fn load<K: Rec + Send>(f: &File, blocks: &[(usize, u64, usize)], one: fn(&mut Cur, &mut (u32, u32), u8, bool) -> Result<(K, u32)>, klay: u8, with_bc: bool) -> Result<Tab<K>> {
        let win = he_par::width().clamp(2, 16);
        let mut out = TabBuilder::new();
        // a window of blocks inflated and decoded in parallel, then appended (its complete blocks encoded in parallel)
        for w in blocks.chunks(win) {
            let recs: Vec<Vec<(K, u32)>> = he_par::map(w, |&(n, o, l)| -> Result<Vec<(K, u32)>> {
                let raw = codec::inflate(&at(f, o, l)?)?;
                let mut r = Cur::new(&raw);
                let mut st = (u32::MAX, 0);
                (0..n).map(|_| one(&mut r, &mut st, klay, with_bc)).collect()
            })
            .into_iter()
            .collect::<Result<_>>()?;
            out.extend(recs.concat());
        }
        Ok(out.finish())
    }
    s.splice = load(&f, &tabs[0], records::sp, klay, with_bc)?;
    s.exon = load(&f, &tabs[1], records::ex, klay, with_bc)?;
    s.fsplice = load(&f, &tabs[2], records::sp, klay, with_bc)?;
    s.fexon = load(&f, &tabs[3], records::ex, klay, with_bc)?;
    Ok(s)
}

/// Header and index of a v6 / v7 file.
pub fn open67(path: &Path, v: u8) -> Result<OldFile> {
    let f = Arc::new(File::open(path)?);
    let size = f.metadata()?.len();
    let m = 8u64;
    if size < 2 * m + 12 {
        bail!("sjc: truncated file");
    }
    let hl = u32::from_le_bytes(at(&f, m, 4)?.try_into().unwrap()) as u64;
    let head = at(&f, m + 4, hl as usize)?;
    let io = u64::from_le_bytes(at(&f, size - m - 8, 8)?.try_into().unwrap());
    let lo = m + 4 + hl;
    if io > size - m - 8 || io < lo {
        bail!("sjc: bad index offset");
    }
    let idx = at(&f, io, (size - m - 8 - io) as usize)?;
    let mut ir = Cur::new(&idx);
    let blocks = |ir: &mut Cur, spans: bool| -> Result<Vec<Blk>> {
        let n = ir.varint()? as usize;
        let mut t = Vec::with_capacity(n);
        for _ in 0..n {
            let (ref_id, n, off, len) = (ir.varint()? as u32, ir.varint()? as usize, ir.varint()?, ir.varint()? as usize);
            let (lo_, hi_) = if spans {
                let u = ir.varint()?;
                let a = (u >> 1) as i64 ^ -((u & 1) as i64);
                (a, a + ir.varint()? as i64)
            } else {
                (0, 0)
            };
            if off < lo || off + len as u64 > io {
                bail!("sjc: bad block index");
            }
            t.push(Blk { off, len, n, ref_id, lo: lo_, hi: hi_ });
        }
        Ok(t)
    };
    let mut tables = Vec::with_capacity(6);
    for _ in 0..4 {
        tables.push(blocks(&mut ir, v >= 7)?);
    }
    // v6 files without alleles end after the tables
    let alleles = if v < 7 && ir.done() { Vec::new() } else { blocks(&mut ir, false)? };
    let links = if v < 7 && ir.done() { Vec::new() } else { blocks(&mut ir, false)? };
    let mut meta = None;
    if v >= 7 {
        if ir.varint()? == 1 {
            meta = Some((ir.varint()?, ir.varint()? as usize));
        }
        if !ir.done() && ir.varint()? == 1 {
            tables.push(blocks(&mut ir, true)?);
            tables.push(blocks(&mut ir, true)?);
        }
    }
    Ok(OldFile { v, f, head, tables, alleles, links, meta })
}

/// The records of blocks of a v6 / v7 file, as a table of today (blocks of today's size, spans computed)
fn table67<K: Rec + Send>(x: &OldFile, blocks: &[Blk]) -> Result<Tab<K>> {
    let parts: Vec<Vec<(K, u32)>> = he_par::map(blocks, |b| -> Result<Vec<(K, u32)>> {
            let mut v = Vec::with_capacity(b.n);
            K::get_block(&at(&x.f, b.off, b.len)?, b.n, b.ref_id, &mut v)?;
            Ok(v)
        })
        .into_iter()
        .collect::<Result<_>>()?;
    // re-cut into today's blocks, encoded in parallel
    Ok(Tab::from_slice(&parts.concat()))
}

/// A v6 / v7 file.
pub fn v67(path: &Path, v: u8) -> Result<Sjc> {
    let x = open67(path, v)?;
    let mut r = Cur::new(&x.head);
    let mut s = Sjc::get_fields(&mut r)?;
    s.strand_hdr = Some((r.varint()?, r.varint()?));
    let lay = r.varint()?;
    s.pair_info = lay & 1 != 0;
    s.indel_info = lay & 4 != 0;
    s.build = r.varint()? as u32;
    let _min_reader = r.varint()?;
    if lay & 2 != 0 {
        s.bc = Some(BcMeta::get(&mut r, false)?);
    }
    s.meta = r.string()?;
    if let Some((a, l)) = x.meta {
        s.meta = String::from_utf8(at(&x.f, a, l)?)?;
    }
    // the allele rules (then the number of sites), and 1 + the number of links
    let spec = if !r.done() && r.varint()? == 1 {
        let fasta = r.string()?;
        let ref_fp = r.u64le()?;
        let (min_q, trim) = (r.u8()?, r.u8()?);
        let (min_alt, bases, mismatches, _sites) = (r.varint()? as u32, r.varint()?, r.varint()?, r.varint()?);
        Some(AlleleSpec { fasta, ref_fp, min_q, trim, min_alt, bases, mismatches })
    } else {
        None
    };
    s.splice = table67(&x, &x.tables[0])?;
    s.exon = table67(&x, &x.tables[1])?;
    s.fsplice = table67(&x, &x.tables[2])?;
    s.fexon = table67(&x, &x.tables[3])?;
    if x.tables.len() == 6 {
        (s.pairs, s.fpair_ex, s.fpair_info) = (table67::<SpKey>(&x, &x.tables[4])?.into(), table67(&x, &x.tables[5])?, true);
    }
    if let Some(spec) = spec {
        s.alleles = Some((spec, table67::<Site>(&x, &x.alleles)?));
        if !x.links.is_empty() {
            s.links = Some(table67::<Link>(&x, &x.links)?);
        }
    }
    Ok(s)
}

/// A file of any version before the current one, into memory.
pub fn old(path: &Path) -> Result<Sjc> {
    let r = match Sjc::version(path) {
        Some(v @ (6 | 7)) => v67(path, v),
        Some(5) => v5(path),
        Some(4) => v4(&std::fs::read(path)?),
        Some(v) => Err(anyhow!("an .sjc v{v}: no upgrade from it")),
        None => Err(anyhow!("not an .sjc file")),
    };
    r.map_err(|e| anyhow!("{}: {e}", path.display()))
}
