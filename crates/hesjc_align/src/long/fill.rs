//! A chain of anchors made an alignment, base by base.
//!
//! - Between anchors a short way apart: global alignment.
//! - Across an intron: the read is aligned from the left anchor rightwards and from the right anchor leftwards; for every
//!   split of the read the best donor beside the one and the best acceptor beside the other are known, so the best split
//!   and sites come out of one pass over the splits. Annotated sites are free, others pay for the motif they have.
//! - An exon too short for an anchor shows as a poor split. Then the annotated exons in between are tried: the read enters
//!   an exon at any split with the score it has there, so any number of them is passed in genome order.
//! - Past the outer anchors: extension with a free end, going on through annotated introns where that gains enough.
//!
//! The two strands of the transcript are scored apart over the whole read (a donor of one is no donor of the other) and the
//! better one, with what the read's own ends say, gives the junctions.
use super::chain::{Chain, DEL_MAX};
use super::dp::{Dp, EXT, MAT, MIS, NEG, OPEN, Ops, push};
use crate::K;
use crate::bam::{OP_D, OP_I, OP_M, OP_N};
use crate::genome::{Ref, mask, pack};
use crate::loci::Annot;

/// cost of a site that is not annotated: GT / AG, GC, any other
const SITE: [i32; 3] = [-5, -9, -14];
/// both sites known as one intron: annotated, or shown by the first pass
const KNOWN: i32 = 2;
/// A new intron costs this many times log2(room) beside its sites. A piece of the read is found somewhere in L bases by chance when it
/// carries log2(L) bits, a matched base (score 2) carries 2; the rest is for the rarity of long introns and the copies of a repeat, each
/// with its own surroundings to find a piece in. The room is the intron's length. In the first pass, which is to see all there may
/// be, it is less for sites near annotated ones: a true site 3 bases from one gains a read no more than an indel costs, 10.
const FAR: f32 = 1.5;
/// Second pass: a new intron with both ends by those of a known one that has the reads, and not accepted beside it, is that one with an
/// error at the junction.
const SHIFTED: i32 = -60;
/// How near both ends have to be for that. Wider than the 30 bases of `found::accept`: a read kept from a site 20 bases off
/// would go to the next motif, 40 bases off. One that two reads show is accepted and so known.
const BESIDE: u32 = 100;
/// a new exon without an anchor is looked for in introns up to this long
const SCAN: u32 = 20_000;
/// an annotated exon passed without an anchor
const EXON: i32 = -6;
/// what going on through an annotated intron at an end must gain
const JUMP: i32 = 8;
/// the transcript's strand as the read's primers and tail give it
const PRIOR: i32 = 6;
const INTRON_MIN: u32 = 20;
/// a new one shorter than this is bases the read lacks: a deletion
const INTRON_NEW: u32 = 50;
/// longest end aligned in full against the exons past it
const TAIL: usize = 150;

/// What the alignment reads: the genome, the annotated sites (`Annot`) and introns by either side.
pub struct Cx<'a> {
    pub r: &'a Ref<'a>,
    pub an: &'a Annot,
    /// (start, end) and (end, start) of the annotated introns, sorted
    by_l: Vec<(u32, u32)>,
    by_r: Vec<(u32, u32)>,
    /// the second pass: known introns with many reads in the first, sorted
    strong: Option<Vec<(u32, u32)>>,
}

pub struct Aln {
    pub score: i32,
    pub rc: bool,
    /// bases of the read (as aligned, reversed when `rc`) before and after the alignment
    pub clip: [usize; 2],
    pub g: u32,
    pub end: u32,
    pub ops: Ops,
    /// the transcript's strand on the genome: 0 +, 1 -
    pub strand: Option<u8>,
    /// it has an annotated intron
    pub known: bool,
}

#[derive(Default)]
pub struct Work {
    l: Dp,
    r: Dp,
    ex: Vec<Dp>,
    t: Vec<u8>,
    u: Vec<u8>,
}

thread_local!(static SPARE: std::cell::RefCell<Vec<Dp>> = const { std::cell::RefCell::new(vec![]) });
/// A `Dp` of this thread's, given back when dropped: `tail` needs one per intron it has gone through.
struct Spare(Dp);

impl Spare {
    fn take() -> Self {
        Spare(SPARE.with_borrow_mut(|v| v.pop()).unwrap_or_default())
    }
}
impl std::ops::Deref for Spare {
    type Target = Dp;
    fn deref(&self) -> &Dp {
        &self.0
    }
}
impl std::ops::DerefMut for Spare {
    fn deref_mut(&mut self) -> &mut Dp {
        &mut self.0
    }
}
impl Drop for Spare {
    fn drop(&mut self) {
        SPARE.with_borrow_mut(|v| v.push(std::mem::take(&mut self.0)))
    }
}

/// a strong intron has both ends by those of e..z
fn shifted(v: &[(u32, u32)], e: u32, z: u32) -> bool {
    let i = v.partition_point(|x| x.0 + BESIDE < e);
    v[i..].iter().take_while(|x| x.0 <= e + BESIDE).any(|x| x.1.abs_diff(z) <= BESIDE)
}

/// what a new intron found in a room of n bases costs beside its sites
fn far(n: u32) -> i32 {
    -(FAR * (n as f32 + 1.0).log2()) as i32
}

fn rev(s: &[u8]) -> Vec<u8> {
    s.iter().rev().copied().collect()
}

impl<'a> Cx<'a> {
    pub fn new(r: &'a Ref<'a>, an: &'a Annot, strong: Option<Vec<(u32, u32)>>) -> Self {
        let mut by_l: Vec<(u32, u32)> = an.introns.iter().chain(&an.found).map(|&x| ((x >> 32) as u32, x as u32)).collect();
        let mut by_r: Vec<(u32, u32)> = by_l.iter().map(|&(e, a)| (a, e)).collect();
        by_l.sort_unstable();
        by_r.sort_unstable();
        Cx { r, an, by_l, by_r, strong }
    }
    /// up to n bases from g on (`fwd`) or before g going left, not past the contig or into N
    fn bases(&self, g: u32, n: usize, fwd: bool, t: &mut Vec<u8>) {
        t.clear();
        if fwd {
            let n = n.min(self.r.fwd_limit(g).saturating_sub(g) as usize) as u32;
            t.extend((0..n).map(|i| self.r.b(g + i)));
        } else {
            let n = n.min((g - self.r.bwd_limit(g)) as usize) as u32;
            t.extend((1..=n).map(|i| self.r.b(g - i)));
        }
    }
    /// strands (bit 0 +, bit 1 -) of the genes with an intron start (`left`) or end at p
    fn known(&self, p: u32, left: bool) -> u8 {
        let t = if left { &self.an.lsites } else { &self.an.rsites };
        t.from(p).iter().take_while(|x| x.0 == p).fold(0, |m, x| m | if self.an.genes[x.1 as usize].plus { 1 } else { 2 })
    }
    /// cost of an intron starting / ending at p, for either strand
    fn site(&self, p: u32, left: bool) -> [i32; 2] {
        if p < 2 || p + 1 >= self.r.len {
            return [SITE[2]; 2];
        }
        let k = self.known(p, left);
        let (x, y) = if left { (self.r.b(p), self.r.b(p + 1)) } else { (self.r.b(p - 2), self.r.b(p - 1)) };
        // + donor GT / GC, + acceptor AG; on - they read CT (acceptor) and AC / GC (donor)
        let motif = match (left, x, y) {
            (true, 2, 3) => [0, 2],
            (true, 2, 1) => [1, 2],
            (true, 1, 3) => [2, 0],
            (false, 0, 2) => [0, 2],
            (false, 0, 1) => [2, 0],
            (false, 2, 1) => [2, 1],
            _ => [2, 2],
        };
        std::array::from_fn(|s| if k >> s & 1 == 1 { 0 } else { SITE[motif[s]] })
    }
    /// what an intron e..z costs beside its sites
    fn pair(&self, e: u32, z: u32, s: usize) -> i32 {
        if self.an.is_known(e, z) {
            return KNOWN;
        }
        // two sites of one gene: an exon skipped, a new pairing
        let one = |&&(_, g): &&(u32, u32)| self.an.genes[g as usize].plus == (s == 0) && self.an.is_r(g, z);
        if self.an.lsites.from(e).iter().take_while(|x| x.0 == e).any(|x| one(&x)) {
            return 0;
        }
        match &self.strong {
            None => far((self.an.lsites.gap(e) as u64 + 1).saturating_mul(self.an.rsites.gap(z) as u64 + 1).min((z - e) as u64) as u32),
            Some(v) if shifted(v, e, z) => SHIFTED,
            _ => far(z - e),
        }
    }
    /// The best part of a path that starts at base p of q and at g: an outer piece that does not earn the intron before it is left off.
    /// Its ops, where it starts (q, g) and ends, its score.
    fn best_part(&self, q: &[u8], (mut p, mut g): (usize, u32), ops: &[(u32, u32)], s: usize) -> (std::ops::Range<usize>, (usize, u32), (usize, u32), i32) {
        let (mut sum, mut from) = (0, (0, p, g));
        let mut best = (0..0, (p, g), (p, g), NEG);
        for (k, &(op, n)) in ops.iter().enumerate() {
            match op {
                OP_M => {
                    let same = (0..n).filter(|&i| q[p + i as usize] == self.r.b(g + i)).count() as i32;
                    sum += MAT * same + MIS * (n as i32 - same);
                }
                OP_N => {
                    sum += self.site(g, true)[s] + self.site(g + n, false)[s] + self.pair(g, g + n, s);
                    if sum <= 0 {
                        (sum, from) = (0, (k + 1, p, g + n));
                    }
                }
                _ => sum += OPEN + EXT * n as i32,
            }
            p += if matches!(op, OP_M | OP_I) { n as usize } else { 0 };
            g += if op == OP_I { 0 } else { n };
            if op == OP_M && sum > best.3 {
                best = (from.0..k + 1, (from.1, from.2), (p, g), sum);
            }
        }
        best
    }
    /// annotated introns that start (`fwd`) or end at p, as the far sides, of a strand
    fn far(&self, p: u32, fwd: bool, strand: Option<u8>) -> impl Iterator<Item = u32> + '_ {
        let t = if fwd { &self.by_l } else { &self.by_r };
        let i = t.partition_point(|x| x.0 < p);
        t[i..]
            .iter()
            .take_while(move |x| x.0 == p)
            .map(|x| x.1)
            .filter(move |&f| strand.is_none_or(|s| (self.known(p, fwd) & self.known(f, !fwd)) >> s & 1 == 1))
    }

    /// q between genome ge and gs, an intron in it: per strand the score and the path
    fn bridge(&self, q: &[u8], ge: u32, gs: u32, w: &mut Work) -> [(i32, Ops); 2] {
        let n = q.len();
        let bw = (6 + n / 10).min(40);
        self.bases(ge, n + bw, true, &mut w.t);
        self.bases(gs, n + bw, false, &mut w.u);
        let qr = rev(q);
        w.l.fill(q, &w.t, -(bw as isize), bw as isize, None, i32::MAX / 4);
        w.r.fill(&qr, &w.u, -(bw as isize), bw as isize, None, i32::MAX / 4);
        // best cell of each row with its site, per strand: read bases used -> (score, genome bases used)
        let ends = |d: &Dp, cost: &[[i32; 2]], s: usize| -> Vec<(i32, usize)> {
            let cost: Vec<i32> = cost.iter().map(|c| c[s]).collect();
            (0..=n).map(|i| d.best_col(i, &cost).unwrap_or((NEG, 0))).collect()
        };
        let don: Vec<[i32; 2]> = (0..=w.t.len()).map(|j| self.site(ge + j as u32, true)).collect();
        let acc: Vec<[i32; 2]> = (0..=w.u.len()).map(|j| self.site(gs - j as u32, false)).collect();
        // what a site is worth depends on the other one: beside the best cell of a row the best at a known site is kept
        let known = |cost: &[[i32; 2]]| -> Vec<[i32; 2]> { cost.iter().map(|c| c.map(|x| if x == 0 { 0 } else { NEG })).collect() };
        let (kdon, kacc) = (known(&don), known(&acc));
        let simple = [0, 1].map(|s| {
            let (l, r) = ([ends(&w.l, &don, s), ends(&w.l, &kdon, s)], [ends(&w.r, &acc, s), ends(&w.r, &kacc, s)]);
            // score, bases of the read left of the intron, bases of the genome taken on either side
            let mut best = (NEG, 0, 0, 0);
            for i in 0..=n {
                for (u, v) in [(1, 1), (0, 1), (1, 0), (0, 0)] {
                    let ((a, jl), (b, jr)) = (l[u][i], r[v][n - i]);
                    let (e, z) = (ge + jl as u32, gs - jr as u32);
                    // the pair adds KNOWN at most
                    if z < e + INTRON_MIN || a + b + KNOWN <= best.0 {
                        continue;
                    }
                    let x = a + b + self.pair(e, z, s);
                    if x > best.0 {
                        best = (x, i, jl, jr);
                    }
                }
            }
            best
        });
        // an exon left out costs the better strand its bases and an insertion; a loss below this is errors
        let poor = simple[0].0.max(simple[1].0) < MAT * n as i32 - 16;
        let mut s = 0;
        // to an exon in between, a new site has its intron to pay for as well
        let new = |cost: &[[i32; 2]]| -> Vec<[i32; 2]> { cost.iter().map(|c| c.map(|x| if x == 0 { 0 } else { x + far(gs - ge) })).collect() };
        let (don, acc) = if poor { (new(&don), new(&acc)) } else { (don, acc) };
        simple.map(|best| {
            s += 1;
            if poor {
                let (l, r) = (ends(&w.l, &don, s - 1), ends(&w.r, &acc, s - 1));
                if let Some(x) = self.exons(q, ge, gs, s - 1, best.0, &l, &r, &w.l, &w.r, &mut w.ex) {
                    return x;
                }
            }
            if best.0 <= NEG / 2 {
                return (NEG, vec![]);
            }
            let (_, i, jl, jr) = best;
            let mut o = vec![];
            w.l.trace(i, jl, &mut o);
            o.reverse();
            push(&mut o, OP_N, gs - jr as u32 - ge - jl as u32);
            let mut b = vec![];
            w.r.trace(n - i, jr, &mut b);
            b.into_iter().for_each(|(op, k)| push(&mut o, op, k));
            (best.0, o)
        })
    }

    /// Exons with a new site between the anchors, with what their new sites and introns cost: both sites known or of the common motif,
    /// the first and the last 8 bases in the read (`words`). The clean reads find them, the second pass the others.
    fn new_exons(&self, n: usize, ge: u32, gs: u32, s: usize, words: &[u64; 1024], v: &mut Vec<(u32, u32, i32)>) {
        if gs - ge > SCAN {
            return;
        }
        let has = |p: u32| {
            let x = (self.r.ix.word(p as usize) & mask(8)) as usize;
            words[x >> 6] >> (x & 63) & 1 == 1
        };
        for a in (ge + INTRON_MIN..(gs - INTRON_MIN).saturating_sub(8)).filter(|&a| has(a)) {
            let x = self.site(a, false)[s];
            if x < SITE[0] {
                continue;
            }
            for e in (a + 8..=(a + n as u32 + 3).min(a + 100).min(gs - INTRON_MIN)).filter(|&e| has(e - 8)) {
                let y = self.site(e, true)[s];
                if y >= SITE[0] && (x, y) != (0, 0) {
                    let cost = |site: i32, room: u32| if site == 0 { 0 } else { site + far(room) };
                    v.push((a, e, cost(x, a - ge) + cost(y, gs - e)));
                }
            }
        }
    }

    /// The bridge through exons of strand `s` that lie between, annotated or new, when that beats `min`.
    #[allow(clippy::too_many_arguments)]
    fn exons(&self, q: &[u8], ge: u32, gs: u32, s: usize, min: i32, l: &[(i32, usize)], r: &[(i32, usize)], ld: &Dp, rd: &Dp, ex: &mut Vec<Dp>) -> Option<(i32, Ops)> {
        const EXONS: usize = 40;
        let n = q.len();
        // an exon from an intron end to the next intron starts, not longer than the read's piece, of a gene over both anchors
        let mut v: Vec<(u32, u32, i32)> = vec![];
        for &(a, gene) in self.an.rsites.from(ge + INTRON_MIN).iter().take_while(|x| x.0 + INTRON_MIN < gs) {
            let of = &self.an.genes[gene as usize];
            if of.plus != (s == 0) || of.start > ge || of.end < gs {
                continue;
            }
            let near = self.an.lsites.from(a + 1).iter().take_while(|x| x.0 <= a + n as u32 + 10 && x.0 + INTRON_MIN <= gs);
            v.extend(near.filter(|x| x.1 == gene).map(|x| (a, x.0, 0)));
        }
        v.sort_unstable();
        v.dedup();
        // an exon the read passes shares a k-mer with it, longer for a longer exon (one of 30 bases has a clean 8-mer 14 times in 15);
        // below 6 bases it is aligned whatever it is
        let words = [6, 7, 8].map(|k| {
            let mut b = [0u64; 1024];
            q.windows(k).map(|x| pack(x) as usize).for_each(|x| b[x >> 6] |= 1 << (x & 63));
            b
        });
        v.retain(|&(a, e, _)| {
            let n = (e - a) as usize;
            let (k, b) = match n {
                0..6 => return true,
                6..16 => (6, &words[0]),
                16..30 => (7, &words[1]),
                _ => (8, &words[2]),
            };
            (0..=n - k).step_by(33 - k).any(|p| {
                let w = self.r.ix.word(a as usize + p);
                (0..(33 - k).min(n - k - p + 1)).any(|i| {
                    let x = (w >> (2 * i) & mask(k)) as usize;
                    b[x >> 6] >> (x & 63) & 1 == 1
                })
            })
        });
        if v.len() > EXONS {
            return None;
        }
        let old = v.len();
        self.new_exons(n, ge, gs, s, &words[2], &mut v);
        if v.len() > EXONS {
            v.truncate(old);
        }
        if v.is_empty() {
            return None;
        }
        v.sort_unstable();
        if ex.len() < v.len() {
            ex.resize_with(v.len(), Dp::default);
        }
        // from[k][i]: where the read came from into exon k with i bases used (an earlier exon, or the left anchor)
        let mut from: Vec<Vec<Option<usize>>> = vec![];
        let (mut best, mut t) = ((min, 0, 0), vec![]);
        for (k, &(a, e, cost)) in v.iter().enumerate() {
            let (init, src): (Vec<i32>, Vec<Option<usize>>) = (0..=n)
                .map(|i| {
                    let start = if ge + l[i].1 as u32 + INTRON_MIN <= a { l[i].0 } else { NEG };
                    (0..k).filter(|&p| v[p].1 + INTRON_MIN <= a).fold((start, None), |b, p| {
                        let x = ex[p].get(i, (v[p].1 - v[p].0) as usize);
                        if x > b.0 { (x, Some(p)) } else { b }
                    })
                })
                .map(|(x, p)| ((x + EXON + cost).max(NEG), p))
                .unzip();
            from.push(src);
            self.bases(a, (e - a) as usize, true, &mut t);
            if t.len() < (e - a) as usize {
                continue;
            }
            ex[k].fill(q, &t, -(n as isize), t.len() as isize, Some(&init), i32::MAX / 4);
            for i in 0..=n {
                let x = ex[k].get(i, t.len()).saturating_add(r[n - i].0);
                if x > best.0 && e + INTRON_MIN <= gs - r[n - i].1 as u32 {
                    best = (x, k, i);
                }
            }
        }
        if best.0 == min {
            return None;
        }
        // backwards: the exons, then the left piece
        let (mut k, mut i) = (best.1, best.2);
        let mut o = vec![];
        push(&mut o, OP_N, gs - r[n - i].1 as u32 - v[k].1);
        loop {
            let i0 = ex[k].trace(i, (v[k].1 - v[k].0) as usize, &mut o);
            i = i0;
            match from[k][i0] {
                Some(p) => {
                    push(&mut o, OP_N, v[k].0 - v[p].1);
                    k = p;
                }
                None => {
                    push(&mut o, OP_N, v[k].0 - ge - l[i0].1 as u32);
                    ld.trace(i0, l[i0].1, &mut o);
                    break;
                }
            }
        }
        o.reverse();
        let mut b = vec![];
        rd.trace(n - best.2, r[n - best.2].1, &mut b);
        b.into_iter().for_each(|(op, c)| push(&mut o, op, c));
        Some((best.0, o))
    }

    /// The read's end q (from the anchor outwards) on the genome from g outwards and through annotated introns, entered with
    /// `init[i]` after i bases: best score, ops outwards, the row of entry.
    fn tail(&self, q: &[u8], g: u32, fwd: bool, strand: Option<u8>, init: &[i32], depth: usize) -> (i32, Ops, usize) {
        let n = q.len();
        let (mut d, mut t) = (Spare::take(), vec![]);
        self.bases(g, n + 8 + n / 8, fwd, &mut t);
        // a band beside the rows where entering is worth something
        let (max, bw) = (init.iter().max().unwrap() - 24, (8 + n / 8) as isize);
        let row = |i: Option<usize>| i.unwrap_or(0) as isize;
        let (i0, i1) = (row(init.iter().position(|&x| x >= max)), row(init.iter().rposition(|&x| x >= max)));
        let top = d.fill(q, &t, -i1 - bw, bw - i0, Some(init), i32::MAX / 4);
        let mut best = (top.0, vec![], 0);
        best.2 = d.trace(top.1, top.2, &mut best.1);
        best.1.reverse();
        if depth == 0 || n < top.1 + 4 {
            return best;
        }
        let sites = {
            let tab = if fwd { &self.by_l } else { &self.by_r };
            let (a, z) = if fwd { (g, g + t.len() as u32) } else { (g - t.len() as u32, g) };
            let i = tab.partition_point(|x| x.0 < a);
            let mut v: Vec<u32> = tab[i..].iter().take_while(|x| x.0 <= z).map(|x| x.0).collect();
            v.dedup();
            v
        };
        for p in sites {
            let j = if fwd { p - g } else { g - p } as usize;
            let next: Vec<i32> = (0..=n).map(|i| d.get(i, j)).collect();
            if next.iter().enumerate().map(|(i, x)| x + MAT * (n - i) as i32).max().unwrap() < best.0 + JUMP {
                continue;
            }
            for f in self.far(p, fwd, strand).take(12) {
                let (x, o, i0) = self.tail(q, f, fwd, strand, &next, depth - 1);
                if x >= best.0 + JUMP && i0 <= n && !o.is_empty() {
                    let mut a = vec![];
                    let i1 = d.trace(i0, j, &mut a);
                    a.reverse();
                    push(&mut a, OP_N, p.abs_diff(f));
                    o.into_iter().for_each(|(op, c)| push(&mut a, op, c));
                    best = (x, a, i1);
                }
            }
        }
        best
    }

    /// The read's end past its outer anchor: score, ops outwards.
    fn end(&self, q: &[u8], g: u32, fwd: bool, strand: Option<u8>, w: &mut Work) -> (i32, Ops) {
        if q.is_empty() {
            return (0, vec![]);
        }
        let (mut at, mut gp, mut sc, mut out) = (0usize, g, 0, vec![]);
        if q.len() > TAIL {
            // a long end: banded first, its last 20 bases taken back for the search of a junction
            let bw = (8 + q.len() / 20).min(60) as isize;
            self.bases(g, q.len() + bw as usize, fwd, &mut w.t);
            let (_, i, j) = w.l.fill(q, &w.t, -bw, bw, None, 60);
            let mut o = vec![];
            w.l.trace(i, j, &mut o);
            // o is last op first
            let (mut i, mut j, mut back) = (i, j, 20u32);
            let mut k = 0;
            while k < o.len() && back > 0 {
                let c = if o[k].0 == OP_M { o[k].1.min(back) } else { o[k].1 };
                if o[k].0 != OP_D {
                    i -= c as usize;
                    back = back.saturating_sub(c);
                }
                if o[k].0 != OP_I {
                    j -= c as usize;
                }
                o[k].1 -= c;
                k += (o[k].1 == 0) as usize;
            }
            // a gap is not left open at the cut
            while k < o.len() && o[k].0 != OP_M {
                if o[k].0 == OP_I { i -= o[k].1 as usize } else { j -= o[k].1 as usize }
                k += 1;
            }
            out = o[k..].iter().rev().copied().collect();
            (at, sc) = (i, w.l.get(i, j));
            gp = if fwd { g + j as u32 } else { g - j as u32 };
        }
        let q = &q[at..q.len().min(at + TAIL)];
        let mut init = vec![NEG; q.len() + 1];
        init[0] = 0;
        let (x, o, _) = self.tail(q, gp, fwd, strand, &init, 3);
        o.into_iter().for_each(|(op, c)| push(&mut out, op, c));
        (sc + x, out)
    }

    /// The alignment of a chain; `q`: the read as the chain has it (reversed when `rc`); `sense`: it is in the transcript's sense.
    pub fn align(&self, q: &[u8], c: &Chain, sense: bool, w: &mut Work) -> Option<Aln> {
        // anchors of one diagonal that touch are one block; one that overlaps the block before it on another diagonal is cut
        let mut v: Vec<(u32, u32, u32)> = vec![];
        for &(g, p) in &c.a {
            let k = K as u32;
            match v.last_mut() {
                Some(l) if g - l.0 == p - l.1 && p <= l.1 + l.2 => l.2 = p + k - l.1,
                Some(l) => {
                    let o = (l.1 + l.2).saturating_sub(p).max((l.0 + l.2).saturating_sub(g));
                    if o + 8 <= k {
                        v.push((g + o, p + o, k - o));
                    }
                }
                None => v.push((g, p, k)),
            }
        }
        let mut ops: [Ops; 2] = [vec![], vec![]];
        let mut score = [0i32; 2];
        let mut spliced = false;
        let both = |ops: &mut [Ops; 2], score: &mut [i32; 2], x: i32, o: &[(u32, u32)]| {
            for s in 0..2 {
                score[s] += x;
                o.iter().for_each(|&(op, n)| push(&mut ops[s], op, n));
            }
        };
        let first = v[0];
        let mut cur = v[0];
        for &nx in &v[1..] {
            let mut nx = nx;
            let (dq, dg) = (nx.1 - cur.1 - cur.2, nx.0 - cur.0 - cur.2);
            if dg <= dq + DEL_MAX {
                both(&mut ops, &mut score, MAT * cur.2 as i32, &[(OP_M, cur.2)]);
                let (a, z) = ((cur.1 + cur.2) as usize, nx.1 as usize);
                let ge = cur.0 + cur.2;
                if dq == dg && self.r.fwd0(&q[..z], a, ge) >= dq as usize {
                    both(&mut ops, &mut score, MAT * dq as i32, &[(OP_M, dq)]);
                } else {
                    let (d, bw) = (dg as isize - dq as isize, (5 + dq.max(dg) as isize / 10).min(50));
                    if (dq as usize + 1) * (d.unsigned_abs() + 2 * bw as usize) > 4 << 20 {
                        return None;
                    }
                    self.bases(ge, dg as usize, true, &mut w.t);
                    if w.t.len() < dg as usize {
                        return None;
                    }
                    w.l.fill(&q[a..z], &w.t, d.min(0) - bw, d.max(0) + bw, None, i32::MAX / 4);
                    let mut o = vec![];
                    w.l.trace(dq as usize, dg as usize, &mut o);
                    o.reverse();
                    both(&mut ops, &mut score, w.l.get(dq as usize, dg as usize), &o);
                }
            } else {
                // an anchor may run into the intron by chance: its last bases are open again
                let (bl, br) = ((cur.2 / 2).min(10), (nx.2 / 2).min(10));
                cur.2 -= bl;
                nx = (nx.0 + br, nx.1 + br, nx.2 - br);
                both(&mut ops, &mut score, MAT * cur.2 as i32, &[(OP_M, cur.2)]);
                if (nx.1 - cur.1 - cur.2) as usize > 4000 {
                    return None;
                }
                let x = self.bridge(&q[(cur.1 + cur.2) as usize..nx.1 as usize], cur.0 + cur.2, nx.0, w);
                spliced = true;
                for (s, (y, o)) in x.into_iter().enumerate() {
                    score[s] = (score[s] + y).max(NEG);
                    o.into_iter().for_each(|(op, n)| push(&mut ops[s], op, n));
                }
            }
            cur = nx;
        }
        both(&mut ops, &mut score, MAT * cur.2 as i32, &[(OP_M, cur.2)]);
        // the strand: junctions, and the read's own sense (+ when the read is not reversed)
        let own = sense.then_some(c.rc as u8);
        let mut x = score;
        if let Some(s) = own {
            x[s as usize] += PRIOR;
        }
        let strand = match (spliced, x[0].cmp(&x[1])) {
            (true, std::cmp::Ordering::Greater) => Some(0),
            (true, std::cmp::Ordering::Less) => Some(1),
            _ => own,
        };
        let s = strand.unwrap_or(0) as usize;
        if score[s] <= NEG / 2 {
            return None;
        }
        let (part, (a, ga), (z, gz), score) = self.best_part(q, (first.1 as usize, first.0), &ops[s], s);
        let mut core: Ops = ops[s][part].to_vec();
        let (mut a, mut ga, mut z, mut gz, mut score) = (a, ga, z, gz, score);
        // the outer anchors too may run into an intron by chance: their last bases are open again
        let same = |i: usize, g: u32, n: u32| (0..n).map(|t| if q[i + t as usize] == self.r.b(g + t) { MAT } else { MIS }).sum::<i32>();
        if let Some(x) = core.first_mut().filter(|x| x.0 == OP_M) {
            let k = (x.1 / 2).min(10);
            score -= same(a, ga, k);
            x.1 -= k;
            (a, ga) = (a + k as usize, ga + k);
        }
        if let Some(x) = core.last_mut().filter(|x| x.0 == OP_M) {
            let k = (x.1 / 2).min(10);
            (z, gz) = (z - k as usize, gz - k);
            score -= same(z, gz, k);
            x.1 -= k;
        }
        let strand = if core.iter().any(|x| x.0 == OP_N) { strand } else { own };
        let (xl, ol) = self.end(&rev(&q[..a]), ga, false, strand, w);
        let (xr, or) = self.end(&q[z..], gz, true, strand, w);
        let mut o: Ops = vec![];
        ol.iter().rev().for_each(|&(op, n)| push(&mut o, op, n));
        core.iter().chain(&or).for_each(|&(op, n)| push(&mut o, op, n));
        let used = |o: &Ops, f: &[u32]| o.iter().filter(|x| f.contains(&x.0)).map(|x| x.1).sum::<u32>();
        let g = ga - used(&ol, &[OP_M, OP_D, OP_N]);
        let clip = [a - used(&ol, &[OP_M, OP_I]) as usize, q.len() - z - used(&or, &[OP_M, OP_I]) as usize];
        let mut p = g;
        for x in o.iter_mut() {
            let e = p;
            p += if x.0 == OP_I { 0 } else { x.1 };
            if x.0 == OP_N && x.1 < INTRON_NEW && !self.an.is_known(e, p) {
                x.0 = OP_D;
            }
        }
        let strand = if o.iter().any(|x| x.0 == OP_N) { strand } else { own };
        // an unspliced chain may still have found the strand by a junction at its end
        let strand = strand.or_else(|| self.strand_of(g, &o));
        let mut p = g;
        let known = o.iter().any(|&(op, n)| {
            let e = p;
            p += if op == OP_I { 0 } else { n };
            op == OP_N && self.an.is_intron(e, p)
        });
        Some(Aln { known, score: score + xl + xr, rc: c.rc, clip, g, end: g + used(&o, &[OP_M, OP_D, OP_N]), ops: o, strand })
    }

    /// the strand of the first annotated intron of an alignment
    fn strand_of(&self, g: u32, o: &Ops) -> Option<u8> {
        let mut p = g;
        for &(op, n) in o {
            if op == OP_N {
                return match self.known(p, true) & self.known(p + n, false) {
                    1 => Some(0),
                    2 => Some(1),
                    _ => None,
                };
            }
            p += if op == OP_I { 0 } else { n };
        }
        None
    }
}
