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
use crate::col::put_varint;
use crate::types::{qual, Cur, LKey, Link, Rec};
use anyhow::{bail, Result};
use hesjc_util::util::codec;

/// rows: position delta, base, ori, xs, flags, pair + qual (`qual::pack`), clip, blocks (count, first start before the position, then lengths and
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
            out.push((Link { ref_id, pos, base, key: LKey { ori, xs, flags, pair, qual, clip, blocks } }, r.varint()? as u32));
        }
        Ok(())
    }
}

/// Covered by a pattern at `pos` under the link rule: inside a block, `trim` bases from both of its ends.
pub fn covers(blocks: &[(u32, u32)], pos: u32, trim: u32) -> bool {
    blocks.iter().any(|&(s, e)| e - s > 2 * trim && pos >= s + trim && pos < e - trim)
}
