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
    /// rows of `stride` cells: the band, then cells of NEG, so that eight may be read from any cell of the band and the next
    h: Vec<i32>,
    /// bits 0-1: from the diagonal, a deletion, an insertion, the start; bit 2 / 3: the deletion / insertion here extends one
    dir: Vec<u8>,
    ins: Vec<i32>,
    /// by column: its base of t (none for column 0), then eight bytes more
    t: Vec<u8>,
    lo: isize,
    w: usize,
    stride: usize,
    /// rows filled, columns
    n: usize,
    m: usize,
}

/// cells done at once
const LANES: usize = 8;

/// A row: `cells` of them from the first of each slice on. `q`: its base; `t`: those of the columns; `up`: the row above, from the cell on the diagonal of the first; `ins`: the insertions
/// of the row above from the same place, those of this row after; `first`: the score of column 0 when the row starts there.
struct Row<'a> {
    cells: usize,
    q: u8,
    t: &'a [u8],
    up: &'a [i32],
    ins: &'a mut [i32],
    h: &'a mut [i32],
    dir: &'a mut [u8],
    first: Option<i32>,
}

/// The cells one by one; the best score of the row.
fn row(r: Row) -> i32 {
    let (mut del, mut left, mut top) = (NEG, NEG, NEG);
    for k in 0..r.cells {
        // deletion from the left cell
        let (open, ext) = (left + OPEN, del);
        let dx = ext > open;
        del = open.max(ext) + EXT;
        // insertion from the cell above
        let (open, ext) = (r.up[k + 1] + OPEN, r.ins[k + 1]);
        let inx = ext > open;
        let ix = open.max(ext) + EXT;
        r.ins[k] = ix;
        let (mut h, mut d) = match r.first {
            Some(x) if k == 0 => (x, 3),
            _ => (r.up[k] + if r.q == r.t[k] { MAT } else { MIS }, 0),
        };
        if del > h {
            (h, d) = (del, 1);
        }
        if ix > h {
            (h, d) = (ix, 2);
        }
        r.h[k] = h;
        r.dir[k] = d | (dx as u8) << 2 | (inx as u8) << 3;
        left = h;
        top = top.max(h);
    }
    top
}

/// `row`, eight cells at once, the same in every cell. A deletion comes from the best cell to its left less what its length costs: a running
/// maximum, in three steps within a vector. It never pays to open one from a cell that is one, so the maximum over the
/// cells without their deletions is that over the cells.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn row_avx2(r: Row) -> i32 {
    use std::arch::x86_64::*;
    let n = r.cells;
    let need = n.next_multiple_of(LANES);
    assert!(r.t.len() >= need && r.up.len() > need && r.ins.len() > need && r.h.len() >= need && r.dir.len() >= need);
    let c = |x: i32| _mm256_set1_epi32(x);
    let (neg, open, ext) = (c(NEG), c(OPEN), c(EXT));
    let (by1, by2) = (_mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6), _mm256_setr_epi32(6, 7, 0, 1, 2, 3, 4, 5));
    let none = c(i32::MIN / 2);
    let bytes = _mm256_set1_epi32(0x0c08_0400);
    let q = c(r.q as i32);
    // the last cell of the vector before: its score without and with its deletion, its deletion; in lane 0
    let (mut hn0, mut h0, mut del0) = (neg, neg, neg);
    let mut top = neg;
    let mut k = 0;
    while k < n {
        // SAFETY: k + 8 <= need, and the slices hold need cells (up, ins one more), as asserted
        let (up, up1, ins1, t) = unsafe {
            (
                _mm256_loadu_si256(r.up.as_ptr().add(k) as *const __m256i),
                _mm256_loadu_si256(r.up.as_ptr().add(k + 1) as *const __m256i),
                _mm256_loadu_si256(r.ins.as_ptr().add(k + 1) as *const __m256i),
                _mm256_cvtepu8_epi32(_mm_loadl_epi64(r.t.as_ptr().add(k) as *const __m128i)),
            )
        };
        let io = _mm256_add_epi32(up1, open);
        let inx = _mm256_cmpgt_epi32(ins1, io);
        let ix = _mm256_add_epi32(_mm256_max_epi32(io, ins1), ext);
        let mut hd = _mm256_add_epi32(up, _mm256_blendv_epi8(c(MIS), c(MAT), _mm256_cmpeq_epi32(t, q)));
        let mut d = _mm256_setzero_si256();
        if let (0, Some(x)) = (k, r.first) {
            hd = _mm256_blend_epi32::<1>(hd, c(x));
            d = _mm256_blend_epi32::<1>(d, c(3));
        }
        let hn = _mm256_max_epi32(hd, ix);
        let last = _mm256_permutevar8x32_epi32(hn, by1);
        // the deletions: opened from the cell to the left, or going on
        let mut del = _mm256_add_epi32(_mm256_blend_epi32::<1>(last, hn0), _mm256_add_epi32(open, ext));
        del = _mm256_max_epi32(del, _mm256_blend_epi32::<1>(none, _mm256_add_epi32(del0, ext)));
        del = _mm256_max_epi32(del, _mm256_add_epi32(_mm256_blend_epi32::<1>(_mm256_permutevar8x32_epi32(del, by1), none), ext));
        del = _mm256_max_epi32(del, _mm256_add_epi32(_mm256_blend_epi32::<3>(_mm256_permutevar8x32_epi32(del, by2), none), c(2 * EXT)));
        del = _mm256_max_epi32(del, _mm256_add_epi32(_mm256_permute2x128_si256::<0x02>(del, none), c(4 * EXT)));
        let hm = _mm256_max_epi32(hd, del);
        let from_ins = _mm256_cmpgt_epi32(ix, hm);
        d = _mm256_blendv_epi8(d, c(1), _mm256_cmpgt_epi32(del, hd));
        d = _mm256_blendv_epi8(d, c(2), from_ins);
        let mut h = _mm256_max_epi32(hm, ix);
        let (hl, dl) = (_mm256_permutevar8x32_epi32(h, by1), _mm256_permutevar8x32_epi32(del, by1));
        let dx = _mm256_cmpgt_epi32(_mm256_blend_epi32::<1>(dl, del0), _mm256_add_epi32(_mm256_blend_epi32::<1>(hl, h0), open));
        d = _mm256_or_si256(d, _mm256_or_si256(_mm256_and_si256(dx, c(4)), _mm256_and_si256(inx, c(8))));
        (hn0, h0, del0) = (last, hl, dl);
        let mut ix = ix;
        if n - k < LANES {
            let out = _mm256_cmpgt_epi32(_mm256_setr_epi32(1, 2, 3, 4, 5, 6, 7, 8), c((n - k) as i32));
            h = _mm256_blendv_epi8(h, neg, out);
            ix = _mm256_blendv_epi8(ix, neg, out);
        }
        top = _mm256_max_epi32(top, h);
        let d = _mm256_shuffle_epi8(d, bytes);
        let d = _mm256_permutevar8x32_epi32(d, _mm256_setr_epi32(0, 4, 0, 0, 0, 0, 0, 0));
        // SAFETY: as above
        unsafe {
            _mm256_storeu_si256(r.h.as_mut_ptr().add(k) as *mut __m256i, h);
            _mm256_storeu_si256(r.ins.as_mut_ptr().add(k) as *mut __m256i, ix);
            _mm_storel_epi64(r.dir.as_mut_ptr().add(k) as *mut __m128i, _mm256_castsi256_si128(d));
        }
        k += LANES;
    }
    let mut v = [0; LANES];
    // SAFETY: v holds eight
    unsafe { _mm256_storeu_si256(v.as_mut_ptr() as *mut __m256i, top) };
    v.into_iter().max().unwrap()
}

/// the greatest a[k] + b[k] and the first k that has it
fn best_sum(a: &[i32], b: &[i32]) -> (i32, usize) {
    a.iter().zip(b).enumerate().fold((i32::MIN, 0), |m, (k, (x, y))| if x + y > m.0 { (x + y, k) } else { m })
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn best_sum_avx2(a: &[i32], b: &[i32]) -> (i32, usize) {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let whole = n - n % LANES;
    let mut best = _mm256_set1_epi32(i32::MIN);
    let mut at = _mm256_setzero_si256();
    let mut k = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    for i in (0..whole).step_by(LANES) {
        // SAFETY: i + 8 <= n
        let x = unsafe { _mm256_add_epi32(_mm256_loadu_si256(a.as_ptr().add(i) as *const __m256i), _mm256_loadu_si256(b.as_ptr().add(i) as *const __m256i)) };
        let m = _mm256_cmpgt_epi32(x, best);
        best = _mm256_max_epi32(best, x);
        at = _mm256_blendv_epi8(at, k, m);
        k = _mm256_add_epi32(k, _mm256_set1_epi32(LANES as i32));
    }
    let (mut v, mut p) = ([0i32; LANES], [0i32; LANES]);
    // SAFETY: both hold eight
    unsafe {
        _mm256_storeu_si256(v.as_mut_ptr() as *mut __m256i, best);
        _mm256_storeu_si256(p.as_mut_ptr() as *mut __m256i, at);
    }
    let m = v.into_iter().zip(p).max_by_key(|x| (x.0, std::cmp::Reverse(x.1))).map_or((i32::MIN, 0), |x| (x.0, x.1 as usize));
    (whole..n).fold(m, |m, k| if a[k] + b[k] > m.0 { (a[k] + b[k], k) } else { m })
}

fn avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    return std::arch::is_x86_feature_detected!("avx2");
    #[cfg(not(target_arch = "x86_64"))]
    false
}

impl Dp {
    /// Fill the band and return its best cell (score, i, j). `init`: the read may enter column 0 at row i with score init[i]
    /// (else only at (0, 0) with 0). Rows stop when their best is `drop` below the best so far.
    pub fn fill(&mut self, q: &[u8], t: &[u8], lo: isize, hi: isize, init: Option<&[i32]>, drop: i32) -> (i32, usize, usize) {
        self.fill_by(avx2(), q, t, lo, hi, init, drop)
    }
    #[allow(clippy::too_many_arguments)]
    fn fill_by(&mut self, simd: bool, q: &[u8], t: &[u8], lo: isize, hi: isize, init: Option<&[i32]>, drop: i32) -> (i32, usize, usize) {
        let (n, m) = (q.len(), t.len());
        let (lo, hi) = (lo.max(-(n as isize)), hi.min(m as isize));
        let w = (hi - lo + 1).max(1) as usize;
        let stride = w + LANES + 1;
        (self.lo, self.w, self.stride, self.n, self.m) = (lo, w, stride, 0, m);
        // rows are written whole, so what an earlier fill left does not matter
        if self.h.len() < (n + 1) * stride {
            self.h.resize((n + 1) * stride, NEG);
            self.dir.resize((n + 1) * stride, 3);
        }
        self.ins.clear();
        self.ins.resize(stride + LANES, NEG);
        self.t.clear();
        self.t.push(u8::MAX);
        self.t.extend_from_slice(t);
        self.t.resize(m + 1 + LANES, u8::MAX);
        let mut best = (NEG, 0, 0);
        for i in 0..=n {
            let (ja, jb) = ((i as isize + lo).max(0), (i as isize + hi).min(m as isize));
            if ja > jb && jb >= 0 {
                break;
            }
            let (above, h) = self.h.split_at_mut(i * stride);
            let h = &mut h[..stride];
            let dir = &mut self.dir[i * stride..(i + 1) * stride];
            // the band has not reached column 0 yet
            if jb < 0 {
                h.fill(NEG);
                dir.fill(3);
                continue;
            }
            let k0 = (ja - i as isize - lo) as usize;
            let cells = (jb - ja) as usize + 1;
            h[..k0].fill(NEG);
            h[k0 + cells..].fill(NEG);
            dir[..k0].fill(3);
            dir[k0 + cells..].fill(3);
            let first = (ja == 0).then(|| init.map_or(if i == 0 { 0 } else { NEG }, |v| v[i]));
            let top = if i == 0 {
                // no row above: the start, and deletions from it
                let (mut del, mut left, mut top) = (NEG, NEG, NEG);
                for k in 0..cells {
                    let dx = del > left + OPEN;
                    del = del.max(left + OPEN) + EXT;
                    let (mut x, mut d) = match first {
                        Some(x) if k == 0 => (x, 3),
                        _ => (NEG, 0),
                    };
                    if del > x {
                        (x, d) = (del, 1);
                    }
                    h[k0 + k] = x;
                    dir[k0 + k] = d | (dx as u8) << 2;
                    left = x;
                    top = top.max(x);
                }
                top
            } else {
                let r = Row { cells, q: q[i - 1], t: &self.t[ja as usize..], up: &above[(i - 1) * stride + k0..], ins: &mut self.ins[k0..], h: &mut h[k0..], dir: &mut dir[k0..], first };
                #[cfg(target_arch = "x86_64")]
                // SAFETY: `simd` says the CPU has AVX2
                let top = if simd { unsafe { row_avx2(r) } } else { row(r) };
                #[cfg(not(target_arch = "x86_64"))]
                let top = row(r);
                top
            };
            let _ = simd;
            if top > best.0 {
                let k = h[k0..k0 + cells].iter().position(|&x| x == top).unwrap();
                best = (top, i, ja as usize + k);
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
        (i <= self.n && j <= self.m && k >= 0 && (k as usize) < self.w).then(|| i * self.stride + k as usize)
    }
    pub fn get(&self, i: usize, j: usize) -> i32 {
        self.at(i, j).map_or(NEG, |x| self.h[x])
    }
    /// The best cell of row i with what its column costs: score, column (the first of equal ones); None: the band has no column there.
    pub fn best_col(&self, i: usize, cost: &[i32]) -> Option<(i32, usize)> {
        let a = (i as isize + self.lo).max(0) as usize;
        let b = ((i as isize + self.lo + self.w as isize).max(0) as usize).min(self.m + 1);
        let x = self.at(i, a).filter(|_| a < b)?;
        let (h, cost) = (&self.h[x..x + b - a], &cost[a..b]);
        #[cfg(target_arch = "x86_64")]
        if avx2() {
            // SAFETY: the CPU has AVX2
            let (s, k) = unsafe { best_sum_avx2(h, cost) };
            return Some((s, a + k));
        }
        let (s, k) = best_sum(h, cost);
        Some((s, a + k))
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
    /// the vectors give what the cells one by one give
    #[test]
    fn simd_is_scalar() {
        if !avx2() {
            return;
        }
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let (mut a, mut b) = (Dp::default(), Dp::default());
        for _ in 0..20_000 {
            let t: Vec<u8> = (0..rnd(70)).map(|_| rnd(4) as u8).collect();
            let mut q: Vec<u8> = t.iter().filter_map(|&b| [Some(b), Some(b), Some(b), None, Some(rnd(4) as u8)][rnd(5) as usize]).collect();
            q.extend((0..rnd(9)).map(|_| rnd(4) as u8));
            let init: Option<Vec<i32>> = (rnd(2) == 0).then(|| (0..=q.len()).map(|_| if rnd(3) == 0 { NEG } else { rnd(60) as i32 - 20 }).collect());
            let (lo, hi) = (-(rnd(40) as isize), rnd(40) as isize);
            let drop = [1 << 20, 12][rnd(2) as usize];
            let r = a.fill_by(false, &q, &t, lo, hi, init.as_deref(), drop);
            assert_eq!(r, b.fill_by(true, &q, &t, lo, hi, init.as_deref(), drop));
            assert_eq!((a.n, a.w, a.stride), (b.n, b.w, b.stride));
            let z = (a.n + 1) * a.stride;
            assert_eq!(a.h[..z], b.h[..z]);
            for i in 0..=a.n {
                for j in (0..=t.len()).filter(|&j| a.at(i, j).is_some()) {
                    assert_eq!(a.dir[a.at(i, j).unwrap()], b.dir[b.at(i, j).unwrap()]);
                }
            }
            let cost: Vec<i32> = (0..=t.len()).map(|_| [0, -5, -9, NEG][rnd(4) as usize]).collect();
            for i in 0..=a.n {
                let all = (0..=t.len()).filter(|&j| a.at(i, j).is_some()).map(|j| (a.get(i, j) + cost[j], j)).max_by_key(|x| (x.0, std::cmp::Reverse(x.1)));
                assert_eq!(b.best_col(i, &cost), all);
            }
        }
    }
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
