//! Reading bigWig files (UCSC bbi format, version 3 and later): the chromosome list and the data values of a region, through the
//! chromosome B+ tree and the R tree of the full-resolution data. Zoom levels and summaries are not needed here; `bigwig_write` writes. Both
//! byte orders; data blocks zlib-compressed or not (header `uncompressBufSize`); sections of bedGraph, varStep and fixedStep items.
use anyhow::{anyhow, bail, Context, Result};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

pub(crate) const BIGWIG_MAGIC: u32 = 0x888F_FC26;
pub(crate) const CHROM_TREE_MAGIC: u32 = 0x78CA_8C91;
pub(crate) const R_TREE_MAGIC: u32 = 0x2468_ACE0;

#[derive(Clone, Debug, PartialEq)]
pub struct Chrom {
    pub name: String,
    pub id: u32,
    pub length: u32,
}

/// one data value over [start, end)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Value {
    pub start: u32,
    pub end: u32,
    pub value: f32,
}

pub struct BigWig {
    path: PathBuf,
    f: File,
    /// big-endian file
    be: bool,
    chroms: Vec<Chrom>,
    index: u64,
    compressed: bool,
}

/// little / big endian numbers of a byte slice
#[derive(Clone, Copy)]
struct Rd<'a> {
    b: &'a [u8],
    be: bool,
}
impl Rd<'_> {
    fn u16(&self, o: usize) -> u16 {
        let x = [self.b[o], self.b[o + 1]];
        if self.be { u16::from_be_bytes(x) } else { u16::from_le_bytes(x) }
    }
    fn u32(&self, o: usize) -> u32 {
        let x: [u8; 4] = self.b[o..o + 4].try_into().unwrap();
        if self.be { u32::from_be_bytes(x) } else { u32::from_le_bytes(x) }
    }
    fn u64(&self, o: usize) -> u64 {
        let x: [u8; 8] = self.b[o..o + 8].try_into().unwrap();
        if self.be { u64::from_be_bytes(x) } else { u64::from_le_bytes(x) }
    }
    fn f32(&self, o: usize) -> f32 {
        f32::from_bits(self.u32(o))
    }
}

impl BigWig {
    pub fn open(path: &Path) -> Result<BigWig> {
        let mut f = File::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut h = [0u8; 64];
        f.read_exact(&mut h).with_context(|| format!("{}: no bigWig header", path.display()))?;
        let be = match (u32::from_le_bytes(h[0..4].try_into().unwrap()), u32::from_be_bytes(h[0..4].try_into().unwrap())) {
            (BIGWIG_MAGIC, _) => false,
            (_, BIGWIG_MAGIC) => true,
            _ => bail!("{}: not a bigWig file", path.display()),
        };
        let r = Rd { b: &h, be };
        if r.u16(4) < 3 {
            bail!("{}: bigWig version {} (3 or later is read)", path.display(), r.u16(4));
        }
        let mut bw = BigWig { path: path.to_path_buf(), f, be, chroms: Vec::new(), index: r.u64(24), compressed: r.u32(52) > 0 };
        bw.chroms = bw.chrom_tree(r.u64(8))?;
        Ok(bw)
    }

    pub fn chroms(&self) -> &[Chrom] {
        &self.chroms
    }

    fn read_at(&mut self, off: u64, n: usize) -> Result<Vec<u8>> {
        let mut v = vec![0u8; n];
        self.f.seek(SeekFrom::Start(off))?;
        self.f.read_exact(&mut v).with_context(|| format!("{}: {} bytes at {}", self.path.display(), n, off))?;
        Ok(v)
    }

    /// every chromosome of the B+ tree
    fn chrom_tree(&mut self, off: u64) -> Result<Vec<Chrom>> {
        let h = self.read_at(off, 32)?;
        let r = Rd { b: &h, be: self.be };
        if r.u32(0) != CHROM_TREE_MAGIC {
            bail!("{}: bad chromosome tree", self.path.display());
        }
        let (key, val) = (r.u32(8) as usize, r.u32(12) as usize);
        let mut out = Vec::new();
        let mut stack = vec![off + 32];
        while let Some(node) = stack.pop() {
            let nh = self.read_at(node, 4)?;
            let (leaf, n) = (nh[0] == 1, Rd { b: &nh, be: self.be }.u16(2) as usize);
            let item = key + if leaf { val } else { 8 };
            let b = self.read_at(node + 4, n * item)?;
            let r = Rd { b: &b, be: self.be };
            let mut kids = Vec::new();
            for i in 0..n {
                let o = i * item;
                if leaf {
                    let name = String::from_utf8_lossy(&b[o..o + key]).trim_end_matches('\0').to_string();
                    out.push(Chrom { name, id: r.u32(o + key), length: r.u32(o + key + 4) });
                } else {
                    kids.push(r.u64(o + key));
                }
            }
            // children in order: the stack takes the last first
            stack.extend(kids.into_iter().rev());
        }
        Ok(out)
    }

    /// the data blocks (offset, size) whose R tree range overlaps [start, end) of chromosome `id`, in file order
    fn blocks(&mut self, id: u32, start: u32, end: u32) -> Result<Vec<(u64, u64)>> {
        let h = self.read_at(self.index, 48)?;
        if (Rd { b: &h, be: self.be }).u32(0) != R_TREE_MAGIC {
            bail!("{}: bad data index", self.path.display());
        }
        // UCSC cirTreeOverlaps: (id, start) < (end chrom, end base) and (id, end) > (start chrom, start base)
        let over = |sc: u32, sb: u32, ec: u32, eb: u32| (id, start) < (ec, eb) && (id, end) > (sc, sb);
        let mut out = Vec::new();
        let mut stack = vec![self.index + 48];
        while let Some(node) = stack.pop() {
            let nh = self.read_at(node, 4)?;
            let (leaf, n) = (nh[0] == 1, Rd { b: &nh, be: self.be }.u16(2) as usize);
            let item = if leaf { 32 } else { 24 };
            let b = self.read_at(node + 4, n * item)?;
            let r = Rd { b: &b, be: self.be };
            for i in 0..n {
                let o = i * item;
                if over(r.u32(o), r.u32(o + 4), r.u32(o + 8), r.u32(o + 12)) {
                    if leaf {
                        out.push((r.u64(o + 16), r.u64(o + 24)));
                    } else {
                        stack.push(r.u64(o + 16));
                    }
                }
            }
        }
        out.sort_unstable();
        Ok(out)
    }

    /// the values of chromosome `chrom` that overlap [start, end), in file order, cut to the region
    pub fn values(&mut self, chrom: &str, start: u32, end: u32) -> Result<Vec<Value>> {
        let id = self.chroms.iter().find(|c| c.name == chrom).map(|c| c.id).ok_or_else(|| anyhow!("{}: no chromosome {chrom}", self.path.display()))?;
        let mut out = Vec::new();
        for (off, size) in self.blocks(id, start, end)? {
            let raw = self.read_at(off, size as usize)?;
            let data = if self.compressed {
                he_zip::unzlib(&raw).with_context(|| format!("{}: data block at {off}", self.path.display()))?
            } else {
                raw
            };
            sections(&data, self.be, id, start, end, &mut out).with_context(|| format!("{}: data block at {off}", self.path.display()))?;
        }
        Ok(out)
    }
}

/// the sections of one data block: 24-byte header (chrom, start, end, step, span, type, reserved, item count), then the items
fn sections(d: &[u8], be: bool, id: u32, start: u32, end: u32, out: &mut Vec<Value>) -> Result<()> {
    let r = Rd { b: d, be };
    let mut o = 0;
    while o + 24 <= d.len() {
        let (chrom, s0, step, span, kind, n) = (r.u32(o), r.u32(o + 4), r.u32(o + 12), r.u32(o + 16), d[o + 20], r.u16(o + 22) as usize);
        o += 24;
        let size = match kind {
            1 => 12,
            2 => 8,
            3 => 4,
            k => bail!("section type {k}"),
        };
        if o + n * size > d.len() {
            bail!("section of {n} items past the block end");
        }
        for i in 0..n {
            let p = o + i * size;
            let v = match kind {
                1 => Value { start: r.u32(p), end: r.u32(p + 4), value: r.f32(p + 8) },
                2 => Value { start: r.u32(p), end: r.u32(p) + span, value: r.f32(p + 4) },
                _ => {
                    let a = s0 + i as u32 * step;
                    Value { start: a, end: a + span, value: r.f32(p) }
                }
            };
            if chrom == id && v.end > start && v.start < end {
                out.push(Value { start: v.start.max(start), end: v.end.min(end), value: v.value });
            }
        }
        o += n * size;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a small bigWig: two chromosomes, one data block per section kind, written as the format lays it out (little endian)
    fn write(path: &Path, compressed: bool) {
        let le32 = |v: &mut Vec<u8>, x: u32| v.extend_from_slice(&x.to_le_bytes());
        let le64 = |v: &mut Vec<u8>, x: u64| v.extend_from_slice(&x.to_le_bytes());
        // sections: (chrom id, start, end, step, span, kind, items)
        let secs: Vec<(u32, u32, u32, u32, u32, u8, Vec<(u32, u32, f32)>)> = vec![
            (0, 10, 40, 0, 0, 1, vec![(10, 20, 1.5), (25, 40, 3.0)]),
            (0, 100, 130, 0, 10, 2, vec![(100, 0, 2.0), (120, 0, 4.0)]),
            (1, 50, 80, 10, 5, 3, vec![(0, 0, 7.0), (0, 0, 8.0), (0, 0, 9.0)]),
        ];
        let blocks: Vec<Vec<u8>> = secs
            .iter()
            .map(|(c, s, e, step, span, k, items)| {
                let mut b = Vec::new();
                for x in [*c, *s, *e, *step, *span] {
                    le32(&mut b, x);
                }
                b.extend_from_slice(&[*k, 0]);
                b.extend_from_slice(&(items.len() as u16).to_le_bytes());
                for &(a, z, v) in items {
                    match k {
                        1 => {
                            le32(&mut b, a);
                            le32(&mut b, z);
                        }
                        2 => le32(&mut b, a),
                        _ => {}
                    }
                    le32(&mut b, v.to_bits());
                }
                if compressed {
                    he_zip::zlib(&b)
                } else {
                    b
                }
            })
            .collect();
        let mut f = vec![0u8; 64];
        // chromosome tree: one leaf with chr1 (300 bp), chr2 (200 bp)
        let ct = f.len() as u64;
        for x in [CHROM_TREE_MAGIC, 2, 4, 8] {
            le32(&mut f, x);
        }
        le64(&mut f, 2);
        le64(&mut f, 0);
        f.extend_from_slice(&[1, 0]);
        f.extend_from_slice(&2u16.to_le_bytes());
        for (name, id, len) in [("chr1", 0u32, 300u32), ("chr2", 1, 200)] {
            f.extend_from_slice(name.as_bytes());
            le32(&mut f, id);
            le32(&mut f, len);
        }
        // data blocks
        let data = f.len() as u64;
        le32(&mut f, secs.len() as u32);
        let mut offs = Vec::new();
        for b in &blocks {
            offs.push((f.len() as u64, b.len() as u64));
            f.extend_from_slice(b);
        }
        // R tree: a root (not a leaf) with one child leaf holding the three blocks
        let idx = f.len() as u64;
        le32(&mut f, R_TREE_MAGIC);
        le32(&mut f, 256);
        le64(&mut f, 3);
        for x in [0, 10, 1, 80] {
            le32(&mut f, x);
        }
        le64(&mut f, 0);
        le32(&mut f, 1);
        le32(&mut f, 0);
        let leaf = f.len() as u64 + 4 + 24;
        f.extend_from_slice(&[0, 0]);
        f.extend_from_slice(&1u16.to_le_bytes());
        for x in [0, 10, 1, 80] {
            le32(&mut f, x);
        }
        le64(&mut f, leaf);
        f.extend_from_slice(&[1, 0]);
        f.extend_from_slice(&3u16.to_le_bytes());
        for ((c, s, e, ..), (o, n)) in secs.iter().zip(&offs) {
            for x in [*c, *s, *c, *e] {
                le32(&mut f, x);
            }
            le64(&mut f, *o);
            le64(&mut f, *n);
        }
        // header
        let mut h = Vec::new();
        le32(&mut h, BIGWIG_MAGIC);
        h.extend_from_slice(&4u16.to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes());
        le64(&mut h, ct);
        le64(&mut h, data);
        le64(&mut h, idx);
        h.extend_from_slice(&0u16.to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes());
        le64(&mut h, 0);
        le64(&mut h, 0);
        le32(&mut h, if compressed { 4096 } else { 0 });
        le64(&mut h, 0);
        f[..64].copy_from_slice(&h);
        std::fs::write(path, f).unwrap();
    }

    #[test]
    fn reads_every_section_kind() {
        for compressed in [false, true] {
            let p = std::env::temp_dir().join(format!("hesjc_r3_bigwig_{compressed}.bw"));
            write(&p, compressed);
            let mut bw = BigWig::open(&p).unwrap();
            assert_eq!(bw.chroms(), &[Chrom { name: "chr1".into(), id: 0, length: 300 }, Chrom { name: "chr2".into(), id: 1, length: 200 }]);
            let v = |start, end, value| Value { start, end, value };
            assert_eq!(bw.values("chr1", 0, 300).unwrap(), vec![v(10, 20, 1.5), v(25, 40, 3.0), v(100, 110, 2.0), v(120, 130, 4.0)]);
            assert_eq!(bw.values("chr2", 0, 200).unwrap(), vec![v(50, 55, 7.0), v(60, 65, 8.0), v(70, 75, 9.0)]);
            // a region: the values overlapping it, cut to it
            assert_eq!(bw.values("chr1", 15, 105).unwrap(), vec![v(15, 20, 1.5), v(25, 40, 3.0), v(100, 105, 2.0)]);
            assert!(bw.values("chrX", 0, 10).is_err());
            std::fs::remove_file(&p).ok();
        }
    }
}
