//! Piecewise-constant coverage functions built from `.sjc` blocks.
use crate::indexer::sjc::{ReadPolicy, Sjc};

/// fragment level, primary unique alignments, any strand.
pub fn cov_policy() -> ReadPolicy {
    ReadPolicy::coverage()
}

/// Coverage of one sample on one chromosome.
/// `depth[k]` holds on `[pos[k], pos[k+1])`; `cum[k]` = integral of the depth up to `pos[k]`. Positions and depths are whole
/// non-negative numbers (read counts on a chromosome): kept as u32, they read back as the same f64 (16 bytes a breakpoint, not 24).
#[derive(Default, Clone)]
pub struct CovFn {
    pos: Vec<u32>,
    depth: Vec<u32>,
    cum: Vec<f64>,
}

fn pos32(p: i64) -> u32 {
    u32::try_from(p).expect("coverage position within 0 .. 2^32")
}

fn depth32(d: i64) -> u32 {
    u32::try_from(d).expect("coverage depth within 0 .. 2^32 (a block ends before it starts?)")
}

impl CovFn {
    fn p(&self, k: usize) -> i64 {
        self.pos[k] as i64
    }
    fn d(&self, k: usize) -> f64 {
        self.depth[k] as f64
    }
    /// first breakpoint after `x`
    fn after(&self, x: i64) -> usize {
        self.pos.partition_point(|&p| (p as i64) <= x)
    }
    /// Build from (start, end, count) blocks.
    pub fn from_blocks(mut ev: Vec<(i64, i64)>) -> CovFn {
        ev.sort_unstable_by_key(|x| x.0);
        let mut pos: Vec<u32> = Vec::with_capacity(ev.len() / 2 + 1);
        let mut depth: Vec<u32> = Vec::with_capacity(ev.len() / 2 + 1);
        let mut d: i64 = 0;
        let mut i = 0;
        while i < ev.len() {
            let p = ev[i].0;
            while i < ev.len() && ev[i].0 == p {
                d += ev[i].1;
                i += 1;
            }
            pos.push(pos32(p));
            depth.push(depth32(d));
        }
        CovFn::with_cum(pos, depth)
    }
    /// Coverage of sample `s` on reference `r`; same function as `from_blocks(sample_blocks(..))` with half
    /// the transient memory (block starts and ends as separate (position, count) lists).
    pub fn of_sample(s: &Sjc, r: u32, pol: &ReadPolicy) -> CovFn {
        CovFn::of_sample_strand(s, r, pol, None)
    }
    /// As `of_sample`, only the reads of transcripts on strand `want` (b'+' / b'-') under the library type of `pol`; reads whose strand is
    /// unknown (unstranded library, failed strand check) are left out. `None`: every read the policy accepts.
    pub fn of_sample_strand(s: &Sjc, r: u32, pol: &ReadPolicy, want: Option<u8>) -> CovFn {
        CovFn::of_region(s, r, pol, want, (i64::MIN, i64::MAX))
    }
    /// As `of_sample_strand`, right within `on` alone: the table blocks beside it are not read.
    pub fn of_region(s: &Sjc, r: u32, pol: &ReadPolicy, want: Option<u8>, on: (i64, i64)) -> CovFn {
        let mut up: Vec<(u32, u32)> = Vec::new();
        let mut down: Vec<(u32, u32)> = Vec::new();
        for t in pol.splice_tables(s) {
            for (k, c) in t.iter_ref_in(r, on.0, on.1) {
                match pol.splice(&k) {
                    None => continue,
                    Some(st) if want.is_some() && st != want => continue,
                    _ => {}
                }
                for (a, b) in k.block_iter() {
                    if b > a {
                        up.push((a as u32, c));
                        down.push((b as u32, c));
                    }
                }
            }
        }
        for t in pol.exon_tables(s) {
            for (k, c) in t.iter_ref_in(r, on.0, on.1) {
                match pol.exon(&k) {
                    None => continue,
                    Some(st) if want.is_some() && st != want => continue,
                    _ => {}
                }
                up.push((k.start0, c));
                down.push((k.end0() as u32, c));
            }
        }
        up.sort_unstable_by_key(|x| x.0);
        down.sort_unstable_by_key(|x| x.0);
        let n = up.len() + down.len();
        let mut pos: Vec<u32> = Vec::with_capacity(n / 2 + 1);
        let mut depth: Vec<u32> = Vec::with_capacity(n / 2 + 1);
        let (mut i, mut j, mut d) = (0usize, 0usize, 0i64);
        while i < up.len() || j < down.len() {
            let p = match (up.get(i), down.get(j)) {
                (Some(a), Some(b)) => a.0.min(b.0),
                (Some(a), None) => a.0,
                (None, Some(b)) => b.0,
                (None, None) => unreachable!(),
            };
            while i < up.len() && up[i].0 == p {
                d += up[i].1 as i64;
                i += 1;
            }
            while j < down.len() && down[j].0 == p {
                d -= down[j].1 as i64;
                j += 1;
            }
            pos.push(p);
            depth.push(depth32(d));
        }
        drop((up, down));
        pos.shrink_to_fit();
        depth.shrink_to_fit();
        CovFn::with_cum(pos, depth)
    }
    /// the integrals at the breakpoints (the same f64 arithmetic as on f64 positions and depths)
    fn with_cum(pos: Vec<u32>, depth: Vec<u32>) -> CovFn {
        let mut cum = vec![0.0; pos.len()];
        for k in 1..pos.len() {
            cum[k] = cum[k - 1] + depth[k - 1] as f64 * (pos[k] as i64 - pos[k - 1] as i64) as f64;
        }
        CovFn { pos, depth, cum }
    }
    /// Integral of the depth over (-inf, x).
    fn integral(&self, x: i64) -> f64 {
        let k = self.after(x);
        if k == 0 {
            return 0.0;
        }
        let k = k - 1;
        self.cum[k] + self.d(k) * (x - self.p(k)) as f64
    }
    /// Sum of the depth over [a, b).
    pub fn sum(&self, a: i64, b: i64) -> f64 {
        if b <= a {
            0.0
        } else {
            self.integral(b) - self.integral(a)
        }
    }
    pub fn mean(&self, a: i64, b: i64) -> f64 {
        if b <= a {
            f64::NAN
        } else {
            self.sum(a, b) / (b - a) as f64
        }
    }
    /// Stretches of constant depth (start, end, depth) over [a, b), depth 0 left out.
    pub fn runs(&self, a: i64, b: i64) -> Vec<(i64, i64, f64)> {
        let mut out = Vec::new();
        if b <= a || self.pos.is_empty() {
            return out;
        }
        let mut k = self.after(a);
        let mut x = a;
        let mut d = if k == 0 { 0.0 } else { self.d(k - 1) };
        while x < b {
            let next = if k < self.pos.len() { self.p(k).min(b) } else { b };
            if d != 0.0 && next > x {
                out.push((x, next, d));
            }
            x = next;
            if k < self.pos.len() && self.p(k) == x {
                d = self.d(k);
                k += 1;
            }
        }
        out
    }
    /// Per-base depth over [a, b), added to `out` with weight `w`.
    pub fn add_profile(&self, a: i64, b: i64, w: f64, out: &mut [f64]) {
        if b <= a || self.pos.is_empty() {
            return;
        }
        let mut k = self.after(a);
        let mut x = a;
        let mut d = if k == 0 { 0.0 } else { self.d(k - 1) };
        while x < b {
            let next = if k < self.pos.len() { self.p(k).min(b) } else { b };
            if d != 0.0 {
                for y in x..next {
                    out[(y - a) as usize] += d * w;
                }
            }
            x = next;
            if k < self.pos.len() && self.p(k) == x {
                d = self.d(k);
                k += 1;
            }
        }
    }
}

/// The positions where the sum of `ev` is not zero, ascending, with that sum; `f` says whether to go on. Reads come nearly in order,
/// so dealing the events to stretches of 4096 bases and adding them up there takes the place of a sort (whole chromosomes: several
/// times faster).
fn changes(ev: &[(u32, i32)], mut f: impl FnMut(u32, i64) -> bool) {
    const BITS: u32 = 12;
    let Some(first) = ev.iter().map(|e| e.0 >> BITS).min() else { return };
    let of = |p: u32| ((p >> BITS) - first) as usize;
    let n = ev.iter().map(|e| of(e.0)).max().unwrap_or(0) + 1;
    // to[k]: where stretch k begins; after dealing, where it ends
    let mut to = vec![0usize; n + 1];
    ev.iter().for_each(|e| to[of(e.0) + 1] += 1);
    (0..n).for_each(|k| to[k + 1] += to[k]);
    let mut dealt = vec![(0u32, 0i32); ev.len()];
    for e in ev {
        let k = &mut to[of(e.0)];
        dealt[*k] = *e;
        *k += 1;
    }
    let (mut sum, mut used) = (vec![0i64; 1 << BITS], [0u64; 1 << (BITS - 6)]);
    let mut a = 0;
    for (k, &z) in to[..n].iter().enumerate() {
        for &(p, c) in &dealt[a..z] {
            let i = p as usize & ((1 << BITS) - 1);
            sum[i] += c as i64;
            used[i >> 6] |= 1 << (i & 63);
        }
        if a < z {
            for (q, word) in used.iter_mut().enumerate() {
                let mut left = std::mem::take(word);
                while left != 0 {
                    let i = q << 6 | left.trailing_zeros() as usize;
                    left &= left - 1;
                    let by = std::mem::take(&mut sum[i]);
                    if by != 0 && !f(((k as u32 + first) << BITS) + i as u32, by) {
                        return;
                    }
                }
            }
        }
        a = z;
    }
}

/// The stretches of constant depth above 0 (start, end, depth) that the changes `ev` make inside the windows `win` (sorted, apart from
/// each other), cut at their edges, in order; `f` says whether to go on.
pub fn runs_in(ev: &[(u32, i32)], win: &[(i64, i64)], mut f: impl FnMut(i64, i64, i64) -> bool) {
    let (mut w, mut d, mut from) = (0, 0i64, 0i64);
    changes(ev, |at, by| {
        let before = d;
        d += by;
        // the run [from, at) ends here
        let run = std::mem::replace(&mut from, at as i64);
        if before == 0 {
            return true;
        }
        while w < win.len() && win[w].1 <= run {
            w += 1;
        }
        win[w..].iter().take_while(|y| y.0 < at as i64).all(|y| f(y.0.max(run), y.1.min(at as i64), before))
    });
}

/// Signed block boundaries of one sample on reference `r` under the coverage policy.
pub fn sample_blocks(s: &Sjc, r: u32, pol: &ReadPolicy) -> Vec<(i64, i64)> {
    let mut ev: Vec<(i64, i64)> = Vec::new();
    for t in pol.splice_tables(s) {
        for (k, c) in t.iter_ref(r) {
            if pol.splice(&k).is_none() {
                continue;
            }
            for (a, b) in k.block_iter() {
                if b > a {
                    ev.push((a, c as i64));
                    ev.push((b, -(c as i64)));
                }
            }
        }
    }
    for t in pol.exon_tables(s) {
        for (k, c) in t.iter_ref(r) {
            if pol.exon(&k).is_none() {
                continue;
            }
            ev.push((k.start0 as i64, c as i64));
            ev.push((k.end0(), -(c as i64)));
        }
    }
    ev
}

/// Total aligned bases of a sample under the coverage policy (size factor input).
pub fn sample_bases(s: &Sjc, pol: &ReadPolicy) -> f64 {
    let a: f64 = pol.iter_splice(s).map(|(k, c, _)| c as f64 * k.block_iter().map(|b| (b.1 - b.0) as f64).sum::<f64>()).sum();
    let b: f64 = pol.iter_exon(s).map(|(k, c, _)| c as f64 * k.alen as f64).sum();
    a + b
}

/// Sorted, merged intervals with point / overlap queries.
#[derive(Default, Clone)]
pub struct Mask {
    iv: Vec<(i64, i64)>,
}

impl Mask {
    pub fn new(mut v: Vec<(i64, i64)>) -> Mask {
        v.sort_unstable();
        let mut iv: Vec<(i64, i64)> = Vec::with_capacity(v.len());
        for (s, e) in v {
            match iv.last_mut() {
                Some(l) if s <= l.1 => l.1 = l.1.max(e),
                _ => iv.push((s, e)),
            }
        }
        Mask { iv }
    }
    /// The sorted, merged intervals.
    pub fn intervals(&self) -> &[(i64, i64)] {
        &self.iv
    }
    pub fn contains(&self, x: i64) -> bool {
        let k = self.iv.partition_point(|iv| iv.1 <= x);
        k < self.iv.len() && self.iv[k].0 <= x
    }
    /// The end and the start of the interval over `x` (`x` itself: none)
    pub fn end_over(&self, x: i64) -> i64 {
        self.iv.get(self.iv.partition_point(|iv| iv.1 <= x)).filter(|iv| iv.0 <= x).map_or(x, |iv| iv.1)
    }
    pub fn start_over(&self, x: i64) -> i64 {
        self.iv.get(self.iv.partition_point(|iv| iv.1 <= x)).filter(|iv| iv.0 <= x).map_or(x, |iv| iv.0)
    }
    /// Intervals intersecting [a, b), clipped.
    pub fn within(&self, a: i64, b: i64) -> impl Iterator<Item = (i64, i64)> + '_ {
        let k = self.iv.partition_point(|iv| iv.1 <= a);
        self.iv[k..].iter().take_while(move |iv| iv.0 < b).map(move |iv| (iv.0.max(a), iv.1.min(b)))
    }
    pub fn overlaps(&self, a: i64, b: i64) -> bool {
        self.within(a, b).next().is_some()
    }
    /// Sum and length of `f` over the parts of [a, b) outside the mask.
    pub fn outside(&self, f: &CovFn, a: i64, b: i64) -> (f64, i64) {
        if b <= a {
            return (0.0, 0);
        }
        let mut s = f.sum(a, b);
        let mut l = b - a;
        for (x, y) in self.within(a, b) {
            s -= f.sum(x, y);
            l -= y - x;
        }
        (s, l)
    }
}
