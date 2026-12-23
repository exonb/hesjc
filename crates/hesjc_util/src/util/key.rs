//! Content keys of sites, junctions and shapes: u64 hashes of the canonical content, the same in every program, run and
//! dataset. Inside a file entities refer to each other by row number; the key is their identity across files.
//!
//! The mix is frozen (seedless, wyhash style): changing a constant or the word order changes every key.
//! Expected colliding pairs for n keys are about n^2 / 2^65; tables are sort-deduplicated, so a collision shows up as
//! equal adjacent keys with different content.

const P0: u64 = 0xa076_1d64_78bd_642f;
const P1: u64 = 0xe703_7ed1_a0b4_28db;
const P2: u64 = 0x8ebc_6af0_9c88_c6e3;

const SITE: u64 = 1;
const JUNCTION: u64 = 2;
const SHAPE: u64 = 3;
const PATH: u64 = 0x10;
const STEP_JUNCTION: u64 = 0x11;
const STEP_SEGMENT: u64 = 0x12;
const STEP_RETAINED: u64 = 0x13;

#[inline]
fn mix(a: u64, b: u64) -> u64 {
    let r = (a as u128).wrapping_mul(b as u128);
    (r as u64) ^ ((r >> 64) as u64)
}

/// Streaming hash over u64 words.
#[derive(Clone, Copy)]
pub struct Hasher {
    h: u64,
    n: u64,
}

impl Hasher {
    pub fn new(tag: u64) -> Hasher {
        Hasher { h: mix(tag ^ P0, P1), n: 0 }
    }
    #[inline]
    pub fn word(mut self, w: u64) -> Hasher {
        self.h = mix(self.h ^ w ^ P1, self.n.wrapping_add(P2) ^ P0);
        self.n += 1;
        self
    }
    pub fn finish(self) -> u64 {
        mix(self.h ^ P2, self.n ^ P1)
    }
}

/// Word of a chromosome name, normalised as in sjc (`chr` prefix): the name's bytes, 8 per word.
pub fn chrom(name: &str) -> u64 {
    let n = crate::util::fmt::norm_chrom(name);
    n.as_bytes().chunks(8).fold(Hasher::new(0), |h, c| {
        let mut b = [0u8; 8];
        b[..c.len()].copy_from_slice(c);
        h.word(u64::from_le_bytes(b))
    }).word(n.len() as u64).finish()
}

#[inline]
fn place(chrom: u64, strand: u8) -> Hasher {
    Hasher::new(0).word(chrom).word(strand as u64)
}

/// Site: a cut position of a strand (its sides, intron start or end, are attributes, not identity).
pub fn site(chrom: u64, strand: u8, pos: i64) -> u64 {
    place(chrom, strand).word(SITE).word(pos as u64).finish()
}

/// Junction [js, je): the intron, 0-based half-open.
pub fn junction(chrom: u64, strand: u8, js: i64, je: i64) -> u64 {
    place(chrom, strand).word(JUNCTION).word(js as u64).word(je as u64).finish()
}

/// Shape: the canonical paths (trimmed, sorted), fed in order: `path()` before each path, then its steps in genomic order.
#[derive(Clone, Copy)]
pub struct Shape(Hasher);

impl Shape {
    pub fn new(chrom: u64, strand: u8) -> Shape {
        Shape(place(chrom, strand).word(SHAPE))
    }
    pub fn path(self) -> Shape {
        Shape(self.0.word(PATH))
    }
    pub fn junction(self, js: i64, je: i64) -> Shape {
        Shape(self.0.word(STEP_JUNCTION).word(js as u64).word(je as u64))
    }
    pub fn segment(self, s: i64, e: i64) -> Shape {
        Shape(self.0.word(STEP_SEGMENT).word(s as u64).word(e as u64))
    }
    /// a retained intron [s, e)
    pub fn retained(self, s: i64, e: i64) -> Shape {
        Shape(self.0.word(STEP_RETAINED).word(s as u64).word(e as u64))
    }
    pub fn finish(self) -> u64 {
        self.0.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_separate_kind_order_and_name_form() {
        let c = chrom("1");
        assert_eq!(c, chrom("chr1"));
        assert_ne!(c, chrom("chr10"));
        assert_ne!(junction(c, b'+', 100, 200), junction(c, b'-', 100, 200));
        assert_ne!(junction(c, b'+', 100, 200), junction(c, b'+', 200, 100));
        let a = Shape::new(c, b'+').path().junction(1, 2).path().segment(1, 2).finish();
        let b = Shape::new(c, b'+').path().segment(1, 2).path().junction(1, 2).finish();
        let d = Shape::new(c, b'+').path().junction(1, 2).segment(1, 2).finish();
        assert!(a != b && a != d && b != d);
    }
}
