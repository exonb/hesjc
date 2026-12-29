//! New introns judged by all the reads that have them.
use super::Hit;
use super::dp::{EXT, MAT, MIS, OPEN};
use crate::bam::{OP_I, OP_M, OP_N};
use crate::genome::Ref;
use crate::loci::Annot;

/// what the exon piece on either side of an intron scores in a read that is evidence for it: 20 bases that match
const SIDE: i32 = 40;
/// Introns whose ends both lie this close are read for one another after an error at the junction, up to the next motif; the lesser
/// one needs 1 / `SHARE` of the reads of the greater. (One not accepted stays a new intron at its cost.)
pub const NEAR: u32 = 30;
const SHARE: u32 = 20;

/// What the reads say of an intron.
#[derive(Clone, Copy, Default)]
pub struct Ev {
    pub n: u32,
    /// one that has a single place and is good on either side: where it starts and ends
    good: Option<(u32, u32)>,
    /// and another that starts or ends elsewhere, so not a PCR copy of it
    two: bool,
}

impl Ev {
    fn add(&mut self, o: Ev) {
        self.n += o.n;
        self.two |= o.two || matches!((self.good, o.good), (Some(a), Some(b)) if a != b);
        self.good = self.good.or(o.good);
    }
}

/// introns (start, end)
pub type Seen = he_hash::AHashMap<(u32, u32), Ev>;

pub fn merge(a: &mut Seen, b: Seen) {
    b.into_iter().for_each(|(k, x)| a.entry(k).or_default().add(x));
}

/// The introns of an alignment; `q`: the read as aligned. The side of an intron is all of the read up to the next new intron: known
/// introns between are no doubt, and the exon beside may be a short one.
pub fn see(r: &Ref, an: &Annot, q: &[u8], h: &Hit, seen: &mut Seen) {
    let (mut i, mut g, mut sum) = (h.clip[0] as usize, h.g, 0);
    // the new intron before this side, and whether its left side is good
    let mut last: Option<((u32, u32), bool)> = None;
    let mut put = |k: (u32, u32), good: bool| seen.entry(k).or_default().add(Ev { n: 1, good: (good && h.near == 1).then_some((h.g, h.end)), two: false });
    for &c in &h.ops {
        let (op, n) = (c & 15, c >> 4);
        match op {
            OP_N if an.is_intron(g, g + n) => put((g, g + n), false),
            OP_N => {
                if let Some((k, left)) = last {
                    put(k, left && sum >= SIDE);
                }
                last = Some(((g, g + n), sum >= SIDE));
                sum = 0;
            }
            OP_M => sum += (0..n).map(|t| if q[i + t as usize] == r.b(g + t) { MAT } else { MIS }).sum::<i32>(),
            _ => sum += OPEN + EXT * n as i32,
        }
        i += if matches!(op, OP_M | OP_I) { n as usize } else { 0 };
        g += if op == OP_I { 0 } else { n };
    }
    if let Some((k, left)) = last {
        put(k, left && sum >= SIDE);
    }
}

/// the strand (+) of an intron by its motif: GT-AG, GC-AG, AT-AC
fn plus(r: &Ref, e: u32, a: u32) -> Option<bool> {
    match [r.b(e), r.b(e + 1), r.b(a - 2), r.b(a - 1)] {
        [2, 3 | 1, 0, 2] | [0, 3, 0, 1] => Some(true),
        [1, 3, 0 | 2, 1] | [2, 3, 0, 3] => Some(false),
        _ => None,
    }
}

/// The new introns the reads bear out: (start, end, + strand), sorted. Two reads have to show one that are no copies of each other.
pub fn accept(r: &Ref, an: &Annot, seen: &Seen) -> Vec<(u32, u32, bool)> {
    let mut v: Vec<((u32, u32), Ev)> = seen.iter().map(|(&k, &x)| (k, x)).collect();
    v.sort_unstable_by_key(|x| x.0);
    let beside = |i: usize| {
        let (e, a) = v[i].0;
        let near = move |x: &&((u32, u32), Ev)| x.0.0.abs_diff(e) <= NEAR;
        v[..i].iter().rev().take_while(near).chain(v[i + 1..].iter().take_while(near)).filter(|x| x.0.1.abs_diff(a) <= NEAR).map(|x| x.1.n).max().unwrap_or(0)
    };
    (0..v.len())
        .filter(|&i| v[i].1.two && !an.is_intron(v[i].0.0, v[i].0.1) && v[i].1.n * SHARE >= beside(i))
        .filter_map(|i| plus(r, v[i].0.0, v[i].0.1).map(|s| (v[i].0.0, v[i].0.1, s)))
        .collect()
}

/// The known introns next to which a new one of a read or two is an error, sorted.
pub fn strong(an: &Annot, seen: &Seen) -> Vec<(u32, u32)> {
    let mut v: Vec<(u32, u32)> = seen.iter().filter(|x| x.1.n >= SHARE && an.is_known(x.0.0, x.0.1)).map(|x| *x.0).collect();
    v.sort_unstable();
    v
}
