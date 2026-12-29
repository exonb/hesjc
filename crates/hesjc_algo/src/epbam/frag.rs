//! Fragments of one reference taken from a `.sjc`.
//! EPBAM / SGSeq count *fragments* (a pair of mates is one fragment, its exonic part is the union of the mates'
//! blocks, its introns are the introns of either mate) and give a spliced fragment the strand of its XS tag;
//! unspliced fragments and spliced ones without XS belong to both strands. The `.sjc` fragment tables
//! (overlapping mates merged) plus the unmerged mate patterns are exactly this view.
use crate::indexer::sjc::{flags, Level, LibType, ReadPolicy, Sjc};

/// SGSeq read selection: secondary alignments are dropped, everything else is used (no NH, duplicate or
/// proper-pair filter), the library strand type is not used.
pub fn policy() -> ReadPolicy {
    ReadPolicy { level: Level::Fragment, allow: flags::INDEL | flags::MULTI | flags::CLIPPED | flags::SUPPL | flags::INCONS, read_length: None, lib: LibType::Unstranded, pair_deny: 0, qual_deny: 0 }
}

/// Shortest gap between two blocks that counts as an intron (R-EP-F2).
pub const MIN_INTRON: i32 = 20;

/// One fragment pattern: blocks `blk[b0 .. b0 + nb]`, `n` identical fragments, `xs` strand tag (0 none, 1 '+', 2 '-').
#[derive(Clone, Copy, Debug)]
pub struct Fr {
    pub s: i32,
    pub e: i32,
    pub n: u32,
    pub xs: u8,
    pub b0: u32,
    pub nb: u16,
    /// both mates carry >= 2 junctions: EventPointer ignores the introns of such a pair (exon coverage stays) [R-EP-F2]
    pub noj: bool,
}

#[derive(Default)]
pub struct Frags {
    pub fr: Vec<Fr>,
    pub blk: Vec<(i32, i32)>,
    /// running maximum of `e` (fragments are sorted by `s`): the first fragment that can overlap position `a`
    /// is the first one with `pmax > a`
    pmax: Vec<i32>,
}

impl Frags {
    pub fn from_sjc(sjc: &Sjc, r: u32, pol: &ReadPolicy) -> Frags {
        let mut f = Frags::default();
        for t in pol.exon_tables(sjc) {
            for (k, c) in t.iter_ref(r) {
                if pol.exon(&k).is_none() {
                    continue;
                }
                let b0 = f.blk.len() as u32;
                f.blk.push((k.start0 as i32, k.end0() as i32));
                f.fr.push(Fr { s: k.start0 as i32, e: k.end0() as i32, n: c, xs: 0, b0, nb: 1, noj: false });
            }
        }
        for t in pol.splice_tables(sjc) {
            for (k, c) in t.iter_ref(r) {
                if pol.splice(&k).is_none() {
                    continue;
                }
                let b0 = f.blk.len() as u32;
                // gaps shorter than MIN_INTRON are deletions, not splice junctions (SGSeq counts N operations only)
                let mut nb = 0u16;
                for (a, b) in k.block_iter() {
                    let (a, b) = (a as i32, b as i32);
                    match f.blk.last_mut() {
                        Some(l) if nb > 0 && a - l.1 < MIN_INTRON => l.1 = b,
                        _ => {
                            f.blk.push((a, b));
                            nb += 1;
                        }
                    }
                }
                f.fr.push(Fr { s: k.start0() as i32, e: k.end0() as i32, n: c, xs: k.xs, b0, nb, noj: k.flags & flags::INCONS != 0 });
            }
        }
        f.fr.sort_unstable_by_key(|x| (x.s, x.e, x.b0));
        let mut m = i32::MIN;
        f.pmax = f.fr.iter().map(|x| { m = m.max(x.e); m }).collect();
        f
    }

    pub fn blocks(&self, f: &Fr) -> &[(i32, i32)] {
        &self.blk[f.b0 as usize..f.b0 as usize + f.nb as usize]
    }

    /// Index of the first fragment that may overlap a position >= `a`.
    pub fn first_from(&self, a: i32) -> usize {
        self.pmax.partition_point(|&m| m <= a)
    }

    /// Fragments usable for strand code `st` (1 '+', 2 '-') that overlap [a, b), by index.
    pub fn window(&self, a: i32, b: i32, st: u8) -> impl Iterator<Item = &Fr> + '_ {
        let i0 = self.first_from(a);
        self.fr[i0..].iter().take_while(move |x| x.s < b).filter(move |x| x.e > a && (x.xs == 0 || x.xs == st))
    }

    /// Introns of a fragment as EventPointer sees them (none when `noj`).
    pub fn introns<'a>(&'a self, x: &Fr) -> impl Iterator<Item = (i32, i32)> + 'a {
        let bl: &'a [(i32, i32)] = if x.noj { &[] } else { self.blocks(x) };
        introns(bl)
    }

    pub fn is_empty(&self) -> bool {
        self.fr.is_empty()
    }
}

/// Introns of a fragment = gaps between consecutive blocks.
pub fn introns<'a>(bl: &'a [(i32, i32)]) -> impl Iterator<Item = (i32, i32)> + 'a {
    bl.windows(2).map(|w| (w[0].1, w[1].0))
}

#[inline]
pub fn st_ok(x: &Fr, st: u8) -> bool {
    x.xs == 0 || x.xs == st
}

/// Piecewise constant coverage (only covered positions), segments sorted and disjoint.
#[derive(Default, Clone)]
pub struct Cov {
    pub seg: Vec<(i32, i32, u32)>,
}

impl Cov {
    pub fn of(f: &Frags, st: u8) -> Cov {
        let mut ev: Vec<(i32, i64)> = Vec::with_capacity(f.blk.len() * 2);
        for x in f.fr.iter().filter(|x| st_ok(x, st)) {
            for &(a, b) in f.blocks(x) {
                ev.push((a, x.n as i64));
                ev.push((b, -(x.n as i64)));
            }
        }
        ev.sort_unstable_by_key(|e| e.0);
        let mut seg = Vec::new();
        let (mut cur, mut pos) = (0i64, 0i32);
        let mut i = 0;
        while i < ev.len() {
            let p = ev[i].0;
            if cur > 0 && p > pos {
                seg.push((pos, p, cur as u32));
            }
            while i < ev.len() && ev[i].0 == p {
                cur += ev[i].1;
                i += 1;
            }
            pos = p;
        }
        Cov { seg }
    }

    /// Regions with coverage >= `lower` (adjacent covered segments are joined).
    pub fn islands(&self, lower: u32) -> Vec<(i32, i32)> {
        let mut out: Vec<(i32, i32)> = Vec::new();
        for &(a, b, c) in &self.seg {
            if c < lower {
                continue;
            }
            match out.last_mut() {
                Some(l) if l.1 == a => l.1 = b,
                _ => out.push((a, b)),
            }
        }
        out
    }

    /// Minimum coverage over [a, b) (0 if a position is uncovered).
    pub fn min_over(&self, a: i32, b: i32) -> u32 {
        let mut i = self.seg.partition_point(|s| s.1 <= a);
        let mut pos = a;
        let mut m = u32::MAX;
        while pos < b {
            match self.seg.get(i) {
                Some(&(s, e, c)) if s <= pos => {
                    m = m.min(c);
                    pos = e;
                    i += 1;
                }
                _ => return 0,
            }
        }
        if m == u32::MAX { 0 } else { m }
    }
}
