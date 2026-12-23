//! Writing bigWig files (UCSC bbi format, version 4, little endian): the values as compressed bedGraph sections, the summaries of the
//! zoom levels, and the trees that find both.
//!
//! The parts in file order: header, zoom headers, summary of all values, chromosome tree, values and their R tree, then the records and
//! the R tree of every zoom level. Chromosomes are numbered in the order of their names, as the tree of names needs them.
use crate::bigwig::{Value, BIGWIG_MAGIC, CHROM_TREE_MAGIC, R_TREE_MAGIC};
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

/// Children of a tree node.
const FAN: usize = 256;
/// Values of a section, and records of a block of a zoom level.
const ITEMS: usize = 1024;
/// The coarsest zoom level still has this many bins on the longest chromosome: readers take the coarsest level that fits a bin of theirs,
/// and with only a few bins its edges would show in the means.
const VIEW: u32 = 1000;
/// Zoom levels at most; each covers four times the bases of the one before.
const ZOOMS: usize = 10;

/// What a bin of a zoom level keeps of its values.
#[derive(Clone, Copy)]
struct Sum {
    start: u32,
    end: u32,
    /// bases with a value
    n: u64,
    min: f32,
    max: f32,
    sum: f64,
    sq: f64,
}

impl Sum {
    fn of(start: u32, end: u32, n: u64, v: f32) -> Sum {
        let (b, x) = (n as f64, v as f64);
        Sum { start, end, n, min: v, max: v, sum: b * x, sq: b * x * x }
    }

    fn add(&mut self, o: &Sum) {
        self.n += o.n;
        self.min = self.min.min(o.min);
        self.max = self.max.max(o.max);
        self.sum += o.sum;
        self.sq += o.sq;
    }
}

/// A compressed block of the file and the range (chromosome, start, chromosome, end) it covers.
struct Block {
    range: [u32; 4],
    raw: usize,
    data: Vec<u8>,
}

fn block(range: [u32; 4], raw: Vec<u8>) -> Block {
    Block { range, raw: raw.len(), data: he_zip::zlib(&raw) }
}

fn put32(b: &mut Vec<u8>, v: &[u32]) {
    v.iter().for_each(|x| b.extend_from_slice(&x.to_le_bytes()));
}

fn put64(b: &mut Vec<u8>, v: &[u64]) {
    v.iter().for_each(|x| b.extend_from_slice(&x.to_le_bytes()));
}

/// The values of a chromosome as bedGraph sections.
fn sections(id: u32, v: &[Value]) -> Vec<Block> {
    v.chunks(ITEMS)
        .map(|c| {
            let (s, e) = (c[0].start, c[c.len() - 1].end);
            let mut b = Vec::with_capacity(24 + 12 * c.len());
            put32(&mut b, &[id, s, e, 0, 0]);
            b.extend_from_slice(&[1, 0]);
            b.extend_from_slice(&(c.len() as u16).to_le_bytes());
            c.iter().for_each(|x| put32(&mut b, &[x.start, x.end, x.value.to_bits()]));
            block([id, s, id, e], b)
        })
        .collect()
}

/// The records of a chromosome at one zoom level.
fn records(id: u32, v: &[Sum]) -> Vec<Block> {
    v.chunks(ITEMS)
        .map(|c| {
            let mut b = Vec::with_capacity(32 * c.len());
            for r in c {
                put32(&mut b, &[id, r.start, r.end, r.n as u32, r.min.to_bits(), r.max.to_bits(), (r.sum as f32).to_bits(), (r.sq as f32).to_bits()]);
            }
            block([id, c[0].start, id, c[c.len() - 1].end], b)
        })
        .collect()
}

/// Add `s` to the bin of `size` bases it lies in; the bins come in order.
fn push(out: &mut Vec<Sum>, s: Sum, size: u32, len: u32) {
    let start = s.start / size * size;
    match out.last_mut() {
        Some(l) if l.start == start => l.add(&s),
        _ => out.push(Sum { start, end: start.saturating_add(size).min(len), ..s }),
    }
}

/// The bins with values of a chromosome of `len` bases, for every bin size.
fn zoom(v: &[Value], sizes: &[u32], len: u32) -> Vec<Vec<Sum>> {
    let mut levels: Vec<Vec<Sum>> = Vec::with_capacity(sizes.len());
    for (i, &size) in sizes.iter().enumerate() {
        let mut out = Vec::new();
        if i == 0 {
            for x in v {
                let mut s = x.start;
                while s < x.end {
                    let e = (s / size + 1).saturating_mul(size).min(x.end);
                    push(&mut out, Sum::of(s, e, (e - s) as u64, x.value), size, len);
                    s = e;
                }
            }
        } else {
            levels[i - 1].iter().for_each(|&s| push(&mut out, s, size, len));
        }
        levels.push(out);
    }
    levels
}

/// A search tree over sorted `items` (key, bytes of its leaf entry) that starts at file position `at`: root first, leaves last. `join`:
/// the key of a node from those of its entries; `link`: the entry of a child node at a position.
fn tree<K>(at: u64, items: &[(K, Vec<u8>)], join: impl Fn(&[&K]) -> K, link: impl Fn(&K, u64) -> Vec<u8>) -> Vec<u8> {
    if items.is_empty() {
        return vec![1, 0, 0, 0];
    }
    let node = |leaf: bool, n: usize| [leaf as u8, 0, n as u8, (n >> 8) as u8];
    // keys of the nodes of every level, leaves first
    let mut keys: Vec<Vec<K>> = vec![items.chunks(FAN).map(|c| join(&c.iter().map(|x| &x.0).collect::<Vec<_>>())).collect()];
    while keys[keys.len() - 1].len() > 1 {
        let up = keys[keys.len() - 1].chunks(FAN).map(|c| join(&c.iter().collect::<Vec<_>>())).collect();
        keys.push(up);
    }
    let entry = link(&keys[0][0], 0).len();
    let mut out = Vec::new();
    for l in (1..keys.len()).rev() {
        // the children follow this level: the first at `next`
        let mut next = at + (out.len() + 4 * keys[l].len() + entry * keys[l - 1].len()) as u64;
        for c in keys[l - 1].chunks(FAN).enumerate() {
            out.extend_from_slice(&node(false, c.1.len()));
            for (j, k) in c.1.iter().enumerate() {
                out.extend(link(k, next));
                let i = c.0 * FAN + j;
                next += 4 + if l == 1 {
                    items[i * FAN..items.len().min((i + 1) * FAN)].iter().map(|x| x.1.len()).sum::<usize>()
                } else {
                    entry * (keys[l - 2].len() - i * FAN).min(FAN)
                } as u64;
            }
        }
    }
    for c in items.chunks(FAN) {
        out.extend_from_slice(&node(true, c.len()));
        c.iter().for_each(|x| out.extend_from_slice(&x.1));
    }
    out
}

/// The file being written and the position in it.
struct Out {
    w: BufWriter<File>,
    at: u64,
}

impl Out {
    fn put(&mut self, b: &[u8]) -> Result<()> {
        self.w.write_all(b)?;
        self.at += b.len() as u64;
        Ok(())
    }

    /// The blocks with their number in front, then their R tree; the positions of both.
    fn indexed(&mut self, blocks: &[&Block], count: u32) -> Result<(u64, u64)> {
        let data = self.at;
        self.put(&count.to_le_bytes())?;
        let mut items = Vec::with_capacity(blocks.len());
        for b in blocks {
            let mut e = Vec::with_capacity(32);
            put32(&mut e, &b.range);
            put64(&mut e, &[self.at, b.data.len() as u64]);
            items.push((b.range, e));
            self.put(&b.data)?;
        }
        let (index, end) = (self.at, self.at);
        let join = |k: &[&[u32; 4]]| {
            let e = k.iter().map(|r| (r[2], r[3])).max().unwrap_or((0, 0));
            [k[0][0], k[0][1], e.0, e.1]
        };
        let all = if items.is_empty() { [0; 4] } else { join(&items.iter().map(|x| &x.0).collect::<Vec<_>>()) };
        let mut h = Vec::with_capacity(48);
        put32(&mut h, &[R_TREE_MAGIC, FAN as u32]);
        put64(&mut h, &[items.len() as u64]);
        put32(&mut h, &all);
        put64(&mut h, &[end]);
        put32(&mut h, &[1, 0]);
        self.put(&h)?;
        let t = tree(self.at, &items, join, |r, at| {
            let mut e = Vec::with_capacity(24);
            put32(&mut e, r);
            put64(&mut e, &[at]);
            e
        });
        self.put(&t)?;
        Ok((data, index))
    }
}

/// Write `path`: the chromosomes (name, length) and, for each, its values in order, without overlaps.
pub fn write(path: &Path, chroms: &[(String, u32)], values: &[Vec<Value>]) -> Result<()> {
    let mut order: Vec<usize> = (0..chroms.len()).collect();
    order.sort_by(|&a, &b| chroms[a].0.as_bytes().cmp(chroms[b].0.as_bytes()));
    // the first zoom level: ten values a bin
    let (n, bases) = values.iter().flatten().fold((0u64, 0u64), |s, v| (s.0 + 1, s.1 + (v.end - v.start) as u64));
    let longest = chroms.iter().map(|c| c.1).max().unwrap_or(0);
    let first = (10 * bases / n.max(1)).clamp(10, 1 << 20) as u32;
    let sizes: Vec<u32> = std::iter::successors(Some(first), |s| s.checked_mul(4)).take(ZOOMS).take_while(|&s| n > 0 && s < longest / VIEW).collect();

    let ids: Vec<(u32, usize)> = order.iter().enumerate().map(|(i, &c)| (i as u32, c)).collect();
    let parts = he_par::map(&ids, |&(id, c)| {
        let z = zoom(&values[c], &sizes, chroms[c].1);
        let zb: Vec<(usize, Vec<Block>)> = z.iter().map(|l| (l.len(), records(id, l))).collect();
        (sections(id, &values[c]), zb)
    });
    let total = values.iter().flatten().map(|v| Sum::of(v.start, v.end, (v.end - v.start) as u64, v.value)).reduce(|mut a, b| {
        a.add(&b);
        a
    });
    let raw = parts.iter().flat_map(|p| p.0.iter().chain(p.1.iter().flat_map(|z| &z.1))).map(|b| b.raw).max().unwrap_or(0);

    let f = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut o = Out { w: BufWriter::with_capacity(1 << 20, f), at: 0 };
    o.put(&vec![0; 64 + 24 * sizes.len()])?;
    let summary = o.at;
    let mut b = Vec::new();
    let t = total.unwrap_or(Sum { start: 0, end: 0, n: 0, min: 0.0, max: 0.0, sum: 0.0, sq: 0.0 });
    put64(&mut b, &[t.n, (t.min as f64).to_bits(), (t.max as f64).to_bits(), t.sum.to_bits(), t.sq.to_bits()]);
    o.put(&b)?;

    let names = o.at;
    let key = order.iter().map(|&c| chroms[c].0.len()).max().unwrap_or(1);
    let pad = |s: &[u8]| {
        let mut k = s.to_vec();
        k.resize(key, 0);
        k
    };
    let mut h = Vec::new();
    put32(&mut h, &[CHROM_TREE_MAGIC, FAN as u32, key as u32, 8]);
    put64(&mut h, &[ids.len() as u64, 0]);
    o.put(&h)?;
    let items: Vec<(Vec<u8>, Vec<u8>)> = ids
        .iter()
        .map(|&(id, c)| {
            let k = pad(chroms[c].0.as_bytes());
            let mut e = k.clone();
            put32(&mut e, &[id, chroms[c].1]);
            (k, e)
        })
        .collect();
    let t = tree(o.at, &items, |k| k[0].clone(), |k, at| [&k[..], &at.to_le_bytes()].concat());
    o.put(&t)?;

    let blocks: Vec<&Block> = parts.iter().flat_map(|p| &p.0).collect();
    let (data, index) = o.indexed(&blocks, blocks.len() as u32)?;
    let mut zooms = Vec::new();
    for (l, &size) in sizes.iter().enumerate() {
        let blocks: Vec<&Block> = parts.iter().flat_map(|p| &p.1[l].1).collect();
        let (d, i) = o.indexed(&blocks, parts.iter().map(|p| p.1[l].0).sum::<usize>() as u32)?;
        put32(&mut zooms, &[size, 0]);
        put64(&mut zooms, &[d, i]);
    }
    // the magic number once more: the file is complete
    o.put(&BIGWIG_MAGIC.to_le_bytes())?;

    let mut h = Vec::with_capacity(64);
    put32(&mut h, &[BIGWIG_MAGIC]);
    h.extend_from_slice(&4u16.to_le_bytes());
    h.extend_from_slice(&(sizes.len() as u16).to_le_bytes());
    put64(&mut h, &[names, data, index]);
    put32(&mut h, &[0]);
    put64(&mut h, &[0, summary]);
    put32(&mut h, &[raw as u32]);
    put64(&mut h, &[0]);
    h.extend_from_slice(&zooms);
    o.w.seek(SeekFrom::Start(0))?;
    o.w.write_all(&h)?;
    o.w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigwig::BigWig;

    /// Enough chromosomes and values for two levels in both trees; one chromosome has none.
    #[test]
    fn reads_back() {
        let chroms: Vec<(String, u32)> = (0..300).map(|i| (format!("c{i}"), if i == 7 { 4_000_000 } else { 1000 })).collect();
        let values: Vec<Vec<Value>> = (0..300u32)
            .map(|i| match i {
                3 => Vec::new(),
                7 => (0..300_000).map(|j| Value { start: 13 * j, end: 13 * j + 5 + j % 8, value: (j % 97) as f32 }).collect(),
                _ => vec![Value { start: i, end: 990, value: i as f32 }],
            })
            .collect();
        let p = std::env::temp_dir().join("hesjc_r3_bigwig_write.bw");
        write(&p, &chroms, &values).unwrap();
        let mut bw = BigWig::open(&p).unwrap();
        assert_eq!(bw.chroms().len(), 300);
        for (c, v) in chroms.iter().zip(&values) {
            assert_eq!(&bw.values(&c.0, 0, c.1).unwrap(), v);
        }
        let cut = bw.values("c7", 2_600_002, 2_600_015).unwrap();
        assert_eq!((cut[0].start, cut[cut.len() - 1].end), (2_600_002, 2_600_015));
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn zoom_keeps_the_sums() {
        let v = [Value { start: 5, end: 25, value: 2.0 }, Value { start: 38, end: 41, value: 4.0 }];
        let z = zoom(&v, &[10, 40], 100);
        assert_eq!(z[0].iter().map(|s| (s.start, s.end, s.n)).collect::<Vec<_>>(), [(0, 10, 5), (10, 20, 10), (20, 30, 5), (30, 40, 2), (40, 50, 1)]);
        assert_eq!(z[1].iter().map(|s| (s.start, s.end, s.n, s.sum, s.max)).collect::<Vec<_>>(), [(0, 40, 22, 48.0, 4.0), (40, 80, 1, 4.0, 4.0)]);
    }
}
