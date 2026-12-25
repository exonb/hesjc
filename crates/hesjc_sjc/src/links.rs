//! Allele links: an optional part of an allele scan (`snp_links`), stored after the allele table.
//! At every kept allele site, the reads of each mate-level pattern whose base there is not the reference base: (site, base,
//! pattern, reads), base 0..3 = A C G T, quality >= `min_q`. The other reads of a pattern at a site follow from the pattern
//! table: reads of the pattern covering the site (inside a block, `trim` bases from both block ends) less its linked reads there.
//! Those are the reference reads and the bases of low quality or N (a few percent, not recorded: they are everywhere and would
//! cost more than the links; their share does not depend on the pattern, so a test of pattern against allele stays valid).
//!
//! What is recorded is what makes that difference hold:
//! - every alignment that goes into the mate-level tables, whatever its flags (the reader picks the patterns it counts);
//! - not alignments with an insertion or deletion (`flags::INDEL`): their blocks do not show where the bases were trimmed;
//! - a pattern is the mate-level key without the bits set at pair resolution (`flags::MERGED`, `flags::INCONS`): a reader adds
//!   the table counts of the keys that differ only there.
//!
//! The allele table counts bases differently (NH = 1, primary, not duplicate, overlapping mates once), so the linked reads at a
//! site are not a part of its allele counts.
use crate::col::{get_long, put_long, put_varint};
use crate::types::{qual, Canon, Cur, LKey, Link, Rec};
use anyhow::{bail, Result};
use hesjc_util::util::codec;

impl Canon for Link {
    fn canon(&self, o: &Self) -> std::cmp::Ordering {
        (self.ref_id, self.pos, self.base).cmp(&(o.ref_id, o.pos, o.base)).then_with(|| self.key.cmp(&o.key))
    }
    fn lead(&self) -> (u32, u32) {
        (self.ref_id, self.pos)
    }
    fn same_pattern(&self, o: &Self) -> bool {
        let (a, b) = (&self.key, &o.key);
        (self.lead(), self.base, a.ori, a.xs, a.flags, a.pair, a.qual, a.clip) == (o.lead(), o.base, b.ori, b.xs, b.flags, b.pair, b.qual, b.clip) && a.blocks == b.blocks
    }
    fn bc_mut(&mut self) -> &mut u32 {
        &mut self.key.bc
    }
}

/// The columns of a block with barcodes, after a 1 byte: the sites (their number; position steps, links less one), then of the links the
/// base, ori + xs + flags + pair + qual as one number, clip, barcode, reads, first start before the position, junctions, last block's
/// length; of the junctions 0 = that of the spliced link before in the same place, else 1 with the length of the block before it and
/// its own.
fn put_cells(v: &[(Link, u32)], out: &mut Vec<u8>) {
    let mut col = |c: Vec<u64>| put_long(out, &c);
    let sites: Vec<&[(Link, u32)]> = v.chunk_by(|a, b| a.0.pos == b.0.pos).collect();
    let mut last = 0u32;
    col(vec![sites.len() as u64]);
    col(sites.iter().map(|s| (s[0].0.pos - std::mem::replace(&mut last, s[0].0.pos)) as u64).collect());
    col(sites.iter().map(|s| s.len() as u64 - 1).collect());
    col(v.iter().map(|x| x.0.base as u64).collect());
    col(v.iter().map(|x| &x.0.key).map(|k| u32::from_le_bytes([k.ori, k.xs, k.flags, qual::pack(k.pair, k.qual)]) as u64).collect());
    col(v.iter().map(|x| x.0.key.clip as u64).collect());
    col(v.iter().map(|x| x.0.key.bc as u64).collect());
    col(v.iter().map(|x| x.1 as u64).collect());
    col(v.iter().map(|x| (x.0.pos - x.0.key.blocks[0].0) as u64).collect());
    col(v.iter().map(|x| x.0.key.blocks.len() as u64 - 1).collect());
    col(v.iter().map(|x| x.0.key.blocks[x.0.key.blocks.len() - 1]).map(|b| (b.1 - b.0) as u64).collect());
    let (mut new, mut lens, mut gaps, mut before) = (Vec::new(), Vec::new(), Vec::new(), &[][..]);
    for b in v.iter().map(|x| &x.0.key.blocks[..]).filter(|b| b.len() > 1) {
        for (i, w) in b.windows(2).enumerate() {
            let same = before.get(i..i + 2).is_some_and(|p: &[(u32, u32)]| (p[0].1, p[1].0) == (w[0].1, w[1].0));
            new.push(!same as u64);
            if !same {
                lens.push((w[0].1 - w[0].0) as u64);
                gaps.push((w[1].0 - w[0].1) as u64);
            }
        }
        before = b;
    }
    [new, lens, gaps].into_iter().for_each(col);
}

fn get_cells(z: &[u8], n: usize, ref_id: u32, out: &mut Vec<(Link, u32)>) -> Result<()> {
    let r = &mut Cur::new(z);
    let ns = get_long(r, 1)?[0] as usize;
    if ns > n {
        bail!("sjc links: bad number of sites");
    }
    let (step, more) = (get_long(r, ns)?, get_long(r, ns)?);
    let (base, marks, clip, bc, reads) = (get_long(r, n)?, get_long(r, n)?, get_long(r, n)?, get_long(r, n)?, get_long(r, n)?);
    let (back, nj, tail) = (get_long(r, n)?, get_long(r, n)?, get_long(r, n)?);
    let sum = |v: &[u64], a: u64| v.iter().try_fold(a, |a, &x| a.checked_add(x));
    let all = sum(&nj, 0).filter(|&x| x <= u32::MAX as u64);
    let (Some(all), true, true) = (all, sum(&more, ns as u64) == Some(n as u64), base.iter().all(|&b| b < 4)) else { bail!("sjc links: bad block") };
    let new = get_long(r, all as usize)?;
    let k = new.iter().filter(|&&x| x > 0).count();
    let (lens, gaps) = (get_long(r, k)?, get_long(r, k)?);
    if !r.done() {
        bail!("sjc links: bad block");
    }
    let (mut new, mut fresh) = (new.into_iter(), lens.into_iter().zip(gaps));
    let (mut i, mut pos, at) = (0, 0u32, out.len());
    // the last spliced link
    let mut before: Option<usize> = None;
    for s in 0..ns {
        pos = pos.wrapping_add(step[s] as u32);
        for _ in 0..=more[s] {
            let mut blocks = Vec::with_capacity(nj[i] as usize + 1);
            let mut start = pos.wrapping_sub(back[i] as u32);
            for j in 0..nj[i] as usize {
                let (end, next) = if new.next() == Some(0) {
                    match before.map(|b| &out[b].0.key.blocks).and_then(|b: &Vec<(u32, u32)>| b.get(j..j + 2)) {
                        Some(p) => (p[0].1, p[1].0),
                        None => bail!("sjc links: a junction of no link before"),
                    }
                } else {
                    let (l, g) = fresh.next().unwrap_or_default();
                    let end = start.wrapping_add(l as u32);
                    (end, end.wrapping_add(g as u32))
                };
                blocks.push((start, end));
                start = next;
            }
            blocks.push((start, start.wrapping_add(tail[i] as u32)));
            let [ori, xs, flags, pq] = (marks[i] as u32).to_le_bytes();
            let (pair, qual) = qual::unpack(pq);
            if blocks.len() > 1 {
                before = Some(at + i);
            }
            out.push((Link { ref_id, pos, base: base[i] as u8, key: LKey { ori, xs, flags, pair, qual, clip: clip[i] as u16, blocks, bc: bc[i] as u32 } }, reads[i] as u32));
            i += 1;
        }
    }
    Ok(())
}

/// with barcodes: `put_cells`; without, rows: position delta, base, ori, xs, flags, pair + qual (`qual::pack`), clip, blocks (count, first start before the position, then lengths and
/// gaps), reads; deflated
impl Rec for Link {
    const BLOCK: usize = 1 << 16;
    fn ref_id(&self) -> u32 {
        self.ref_id
    }
    fn span(&self) -> (i64, i64) {
        (self.pos as i64, self.pos as i64 + 1)
    }
    fn put_block(v: &[(Link, u32)], out: &mut Vec<u8>) {
        if v.iter().any(|x| x.0.key.bc != 0) {
            out.push(1);
            return put_cells(v, out);
        }
        let mut b = Vec::with_capacity(v.len() * 16);
        let mut last = 0u32;
        for (x, n) in v {
            put_varint(&mut b, (x.pos - last) as u64);
            last = x.pos;
            let k = &x.key;
            b.extend_from_slice(&[x.base, k.ori, k.xs, k.flags, qual::pack(k.pair, k.qual)]);
            put_varint(&mut b, k.clip as u64);
            put_varint(&mut b, k.blocks.len() as u64);
            let s0 = k.blocks.first().map_or(x.pos, |y| y.0);
            assert!(s0 <= x.pos, "sjc links: a pattern starting after its site");
            put_varint(&mut b, (x.pos - s0) as u64);
            let mut end = s0;
            for (i, y) in k.blocks.iter().enumerate() {
                if i > 0 {
                    put_varint(&mut b, (y.0 - end) as u64);
                }
                put_varint(&mut b, (y.1 - y.0) as u64);
                end = y.1;
            }
            put_varint(&mut b, *n as u64);
        }
        out.extend_from_slice(&codec::deflate(&b).expect("deflate a link block"));
    }
    fn get_block(z: &[u8], n: usize, ref_id: u32, out: &mut Vec<(Link, u32)>) -> Result<()> {
        // (a deflated block starts with 0x78)
        if z.first() == Some(&1) {
            return get_cells(&z[1..], n, ref_id, out);
        }
        let b = codec::inflate(z)?;
        let mut r = Cur::new(&b);
        let mut pos = 0u32;
        for _ in 0..n {
            pos += r.varint()? as u32;
            let base = r.u8()?;
            if base > 3 {
                bail!("sjc links: bad base");
            }
            let (ori, xs, flags, (pair, qual)) = (r.u8()?, r.u8()?, r.u8()?, qual::unpack(r.u8()?));
            let clip = r.varint()? as u16;
            let nb = r.varint()? as usize;
            if nb > b.len() {
                bail!("sjc links: bad block count");
            }
            let mut blocks = Vec::with_capacity(nb);
            let mut end = pos - r.varint()? as u32;
            for i in 0..nb {
                if i > 0 {
                    end += r.varint()? as u32;
                }
                let s = end;
                end = s + r.varint()? as u32;
                blocks.push((s, end));
            }
            out.push((Link { ref_id, pos, base, key: LKey { ori, xs, flags, pair, qual, clip, blocks, bc: 0 } }, r.varint()? as u32));
        }
        Ok(())
    }
}

/// Covered by a pattern at `pos` under the link rule: inside a block, `trim` bases from both of its ends.
pub fn covers(blocks: &[(u32, u32)], pos: u32, trim: u32) -> bool {
    blocks.iter().any(|&(s, e)| e - s > 2 * trim && pos >= s + trim && pos < e - trim)
}
