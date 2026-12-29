//! One affine alignment kernel for everything a long read needs: between anchors (global), beside an intron and past the
//! outer anchors (one end free), through an exon entered from a junction (`init`: the score of having used i bases of
//! the read before it).

pub const MAT: i32 = 2;
pub const MIS: i32 = -4;
/// a gap of k bases costs OPEN + k EXT
pub const OPEN: i32 = -4;
pub const EXT: i32 = -2;
pub const NEG: i32 = i32::MIN / 4;

/// ops of a path, as BAM codes
pub type Ops = Vec<(u32, u32)>;

pub fn push(o: &mut Ops, op: u32, n: u32) {
    match o.last_mut() {
        _ if n == 0 => {}
        Some(l) if l.0 == op => l.1 += n,
        _ => o.push((op, n)),
    }
}

use crate::bam::{OP_D, OP_I, OP_M};

/// Scores and directions of the cells (i bases of q, j of t) with lo <= j - i <= hi.
#[derive(Default)]
pub struct Dp {
    h: Vec<i32>,
    /// bits 0-1: from the diagonal, a deletion, an insertion, the start; bit 2 / 3: the deletion / insertion here extends one
    dir: Vec<u8>,
    ins: Vec<i32>,
    lo: isize,
    w: usize,
    /// rows filled, columns
    n: usize,
    m: usize,
}

impl Dp {
    /// Fill the band and return its best cell (score, i, j). `init`: the read may enter column 0 at row i with score init[i]
    /// (else only at (0, 0) with 0). Rows stop when their best is `drop` below the best so far.
    pub fn fill(&mut self, q: &[u8], t: &[u8], lo: isize, hi: isize, init: Option<&[i32]>, drop: i32) -> (i32, usize, usize) {
        let (n, m) = (q.len(), t.len());
        let (lo, hi) = (lo.max(-(n as isize)), hi.min(m as isize));
        let w = (hi - lo + 1).max(1) as usize;
        (self.lo, self.w, self.n, self.m) = (lo, w, 0, m);
        self.h.clear();
        self.h.resize((n + 1) * w, NEG);
        self.dir.clear();
        self.dir.resize((n + 1) * w, 3);
        self.ins.clear();
        self.ins.resize(w + 1, NEG);
        let mut best = (NEG, 0, 0);
        for i in 0..=n {
            let (ja, jb) = ((i as isize + lo).max(0), (i as isize + hi).min(m as isize));
            // the band has not reached column 0 yet
            if jb < 0 {
                continue;
            }
            if ja > jb {
                break;
            }
            let (above, row) = self.h.split_at_mut(i * w);
            let up: &[i32] = if i == 0 { &[] } else { &above[(i - 1) * w..] };
            let row = &mut row[..w];
            let dirs = &mut self.dir[i * w..(i + 1) * w];
            let k0 = (ja - i as isize - lo) as usize;
            let (mut del, mut left, mut top) = (NEG, NEG, NEG);
            for (k, j) in (k0..).zip(ja as usize..=jb as usize) {
                // deletion from the left cell
                let (open, ext) = (left + OPEN, del);
                let dx = ext > open;
                del = open.max(ext) + EXT;
                // insertion from the cell above
                let (mut ix, mut inx) = (NEG, false);
                if i > 0 {
                    let (open, ext) = (up.get(k + 1).copied().unwrap_or(NEG) + OPEN, self.ins[k + 1]);
                    inx = ext > open;
                    ix = open.max(ext) + EXT;
                }
                self.ins[k] = ix;
                let (mut h, mut d) = match (i, j) {
                    (_, 0) => match init {
                        Some(v) => (v[i], 3),
                        None => (if i == 0 { 0 } else { NEG }, 3),
                    },
                    (0, _) => (NEG, 0),
                    _ => (up[k] + if q[i - 1] == t[j - 1] { MAT } else { MIS }, 0),
                };
                if del > h {
                    (h, d) = (del, 1);
                }
                if ix > h {
                    (h, d) = (ix, 2);
                }
                row[k] = h;
                dirs[k] = d | (dx as u8) << 2 | (inx as u8) << 3;
                left = h;
                if h > top {
                    top = h;
                    if h > best.0 {
                        best = (h, i, j);
                    }
                }
            }
            self.n = i;
            if top < best.0 - drop {
                break;
            }
        }
        best
    }
    fn at(&self, i: usize, j: usize) -> Option<usize> {
        let k = j as isize - i as isize - self.lo;
        (i <= self.n && j <= self.m && k >= 0 && (k as usize) < self.w).then(|| i * self.w + k as usize)
    }
    pub fn get(&self, i: usize, j: usize) -> i32 {
        self.at(i, j).map_or(NEG, |x| self.h[x])
    }
    /// the columns of row i inside the band
    pub fn cols(&self, i: usize) -> std::ops::Range<usize> {
        let a = (i as isize + self.lo).max(0) as usize;
        a..((i as isize + self.lo + self.w as isize).max(0) as usize).min(self.m + 1).max(a)
    }
    /// The path that ends in (i, j), last op first, appended to `o`; the row it entered at.
    pub fn trace(&self, mut i: usize, mut j: usize, o: &mut Ops) -> usize {
        let mut st = 0;
        while let Some(x) = self.at(i, j) {
            let d = self.dir[x];
            match st {
                0 => match d & 3 {
                    0 => {
                        push(o, OP_M, 1);
                        i -= 1;
                        j -= 1;
                    }
                    3 => return i,
                    y => st = y,
                },
                1 => {
                    push(o, OP_D, 1);
                    j -= 1;
                    st = d >> 2 & 1;
                }
                _ => {
                    push(o, OP_I, 1);
                    i -= 1;
                    st = (d >> 3 & 1) * 2;
                }
            }
        }
        unreachable!("a path leaves the band")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// the ops of a path give its score back
    #[test]
    fn trace_scores() {
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let mut d = Dp::default();
        for _ in 0..20_000 {
            let t: Vec<u8> = (0..20 + rnd(60)).map(|_| rnd(4) as u8).collect();
            let mut q = vec![];
            for &b in &t {
                match rnd(12) {
                    0 => {}
                    1 => q.extend([b, rnd(4) as u8]),
                    2 => q.push(rnd(4) as u8),
                    _ => q.push(b),
                }
            }
            let entry: Option<Vec<i32>> = (rnd(2) == 0).then(|| (0..=q.len()).map(|_| rnd(20) as i32).collect());
            let hi = if entry.is_some() { rnd(40) as isize - 10 } else { 30 };
            let (s, i, j) = d.fill(&q, &t, -30, hi, entry.as_deref(), 1 << 20);
            let mut o = vec![];
            let i0 = d.trace(i, j, &mut o);
            let (mut a, mut b, mut sc) = (i, j, entry.as_ref().map_or(0, |v| v[i0]));
            for (op, n) in o {
                match op {
                    OP_M => (0..n).for_each(|_| {
                        (a, b) = (a - 1, b - 1);
                        sc += if q[a] == t[b] { MAT } else { MIS };
                    }),
                    OP_I => (a, sc) = (a - n as usize, sc + OPEN + n as i32 * EXT),
                    _ => (b, sc) = (b - n as usize, sc + OPEN + n as i32 * EXT),
                }
            }
            assert_eq!((a, b, sc), (i0, 0, s));
        }
    }
}
