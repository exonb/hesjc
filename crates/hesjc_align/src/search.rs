//! L0 exact mapper: every read is explained by exact genome segments only (no mismatch, no clip).
//!
//! An explanation is a list of blocks in genome order, all junctions inside one gene G:
//! - every junction needs at least one annotated end:
//!   annotated intron start -> annotated intron end, annotated start -> novel acceptor,
//!   novel donor -> annotated intron end; or, with no annotated end, a novel donor -> novel acceptor
//!   onto another seeded block of the read (both sides anchored by independent exact 32-mer matches).
//!   Novel ends must carry the splice motif of G's strand (+: GT..AG, -: CT..AC on the forward
//!   strand). Introns >= MIN_INTRON.
//! - a single block (contiguous match) needs no annotation.
//! A microexon is an internal block with a novel end and length <= max_me.
//! - a terminal block (first or last) shorter than END_MIN next to a junction is clipped
//!   (`clip_short_ends`); next to a junction with an unannotated end it must be >= ANCHOR nt
//!   (`short_end`), shorter tails are clipped in the tolerant tier instead.
//!
//! Search: 32-mer windows (two adjacent 16-mers intersected) at stride 8 anchor a block that
//! fully contains a window; from each anchor all left/right continuations are enumerated.
//! Explanations whose blocks are all shorter than 39 nt cannot be anchored.
//! Reads without an exact explanation go to the tolerant tier (see map_read); with --snp, sample
//! variants learnt from that tier are accepted as matches in a second pass (Ref::var).


use crate::genome::*;
use crate::loci::*;
use crate::wmemo::Hits;
use crate::{Index, K, motif::Motif};

pub const MIN_INTRON: u32 = 20;
/// longest deletion (a longer genome gap is an intron) and insertion of the tolerant tier (--indel)
pub const MAX_DEL: usize = MIN_INTRON as usize - 1;
pub const MAX_INS: usize = 10;

/// Consecutive blocks joined by a junction (intron); otherwise by a deletion (genome gap < MIN_INTRON)
/// or an insertion (gap in the read). A junction may carry inserted bases too (`ins`: `ins_r`, annotated introns only).
#[inline]
pub fn is_jx(a: &Block, b: &Block) -> bool {
    b.g >= a.g + a.len as u32 + MIN_INTRON
}

/// read bases between two consecutive blocks
#[inline]
pub fn ins(a: &Block, b: &Block) -> usize {
    (b.q - a.q - a.len) as usize
}

/// any deletion or insertion between the blocks
pub fn has_indel(b: &[Block]) -> bool {
    b.windows(2).any(|w| !is_jx(&w[0], &w[1]) || ins(&w[0], &w[1]) > 0)
}

/// inserted bases at a junction (`Ctx::ins_r`)
fn jx_ins(b: &[Block]) -> bool {
    b.windows(2).any(|w| is_jx(&w[0], &w[1]) && ins(&w[0], &w[1]) > 0)
}

/// STAR's penalty of the indels: open 2 + 2 per base; inserted bases are not aligned either
pub fn indel_pen(b: &[Block]) -> usize {
    b.windows(2)
        .map(|w| {
            let ins = ins(&w[0], &w[1]);
            let del = if is_jx(&w[0], &w[1]) { 0 } else { (w[1].g - w[0].g - w[0].len as u32) as usize };
            if ins + del > 0 { 2 + 2 * (ins + del) + ins } else { 0 }
        })
        .sum()
}

/// Indels moved to their leftmost equivalent place (inside a repeat of the read or genome), so that
/// anchors on either side give one explanation (one at a junction stays there). Returns the read position of the first indel.
fn left_align(r: &Ref, s: &[u8], b: &mut [Block]) -> Option<u16> {
    left_align_ix(r.ix, s, b)
}
pub(crate) fn left_align_ix(ix: &Index, s: &[u8], b: &mut [Block]) -> Option<u16> {
    let mut first = None;
    for i in 1..b.len() {
        if is_jx(&b[i - 1], &b[i]) {
            if ins(&b[i - 1], &b[i]) > 0 {
                first = first.or(Some(b[i].q));
            }
            continue;
        }
        // the last base of the block before moves to the block after (a deletion or insertion shifts
        // one to the left) when the read base before the block after equals the genome base before it
        while b[i - 1].len > 1 && s[b[i].q as usize - 1] as u32 == ix.base(b[i].g as usize - 1) {
            b[i - 1].len -= 1;
            b[i].q -= 1;
            b[i].g -= 1;
            b[i].len += 1;
        }
        first = first.or(Some(b[i].q));
    }
    first
}
pub const STRIDE: usize = 8;
pub const W: usize = 32;
/// tolerant tier: exact bases required on both sides of a mismatch inside its block, and minimum
/// length of a block next to a clipped end
pub const E: usize = 8;
/// A mismatch near a read end needs only this many exact bases after it (E is for mismatches near a
/// junction, whose place they would make ambiguous): with t bases after it, the end is the genome with
/// one error (odds ~ e) or something else that matches by chance (~ 4^-t); STAR extends from t = 2 on
/// (+1 / -1 scores). E at read ends clipped 2-8 nt ends that STAR aligns with one mismatch.
pub const MM_TAIL: usize = 2;
/// mismatches per mate (all of them) that end extension may reach, as the loose tier
pub const EXT_MM: usize = 5;
const SK: usize = crate::motif::KEY;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Block {
    pub q: u16,
    pub len: u16,
    pub g: u32,
    /// number of equivalent genome placements of this (terminal, <= 6 nt) block; g is the lowest
    pub alts: u32,
}

#[derive(Clone, Debug)]
pub(crate) struct Part {
    pub(crate) q: usize, // q_s for left parts, q_e for right parts
    pub(crate) blocks: Vec<Block>,
    pub(crate) gene: Option<u32>,
    /// read position of the mismatch used in this part (tolerant tier)
    pub(crate) mm: Option<u16>,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Expl {
    pub rc: bool,
    /// cover read [blocks[0].q, end of last block); the rest is clipped (tolerant tier)
    pub blocks: Vec<Block>,
    pub gene: Option<u32>,
    /// read position (oriented read) of the one mismatch (of the search tiers)
    pub mm: Option<u16>,
    /// mismatches added by extending clipped ends (`extend_ends`), besides `mm`
    pub xmm: u8,
}

pub struct Cfg {
    pub max_me: usize,
    pub max_expl: usize,
    pub max_hits: usize,
    pub max_work: usize,
    /// decoy: novel splice sites must carry the motif of the opposite strand (impossible splicing)
    pub decoy: bool,
    /// tolerant tier for reads without an exact explanation
    pub tol: bool,
    /// tolerant tier: the one edit may also be a deletion (< MIN_INTRON) or an insertion (<= MAX_INS)
    pub indel: bool,
    /// loose tier for mates the exact and tolerant tiers leave unmapped (`loose`)
    pub loose: bool,
}

/// match length of two 16-base codes from the first base (high bits)
#[inline]
pub(crate) fn lead(a: u32, b: u32) -> usize {
    let x = a ^ b;
    if x == 0 { 16 } else { (x.leading_zeros() / 2) as usize }
}
/// match length of two 16-base codes from the last base (low bits)
#[inline]
pub(crate) fn trail(a: u32, b: u32) -> usize {
    let x = a ^ b;
    if x == 0 { 16 } else { (x.trailing_zeros() / 2) as usize }
}

/// a junction target inside a block: (read position, site, gene, annotated)
type Target = (usize, u32, u32, bool);
/// an annotated site a block may continue from: (site, exact bases, bases through one mismatch, edit budget left)
type Kept = (u32, usize, usize, u8);

pub(crate) struct Ctx<'a> {
    pub(crate) r: &'a Ref<'a>,
    pub(crate) an: &'a Annot,
    pub(crate) mo: &'a Motif,
    pub(crate) cfg: &'a Cfg,
    pub(crate) s: &'a [u8],
    /// fc[i] = code of s[i..i+16] (zero padded), bc[i] = code of s[i-16..i] (zero padded)
    pub(crate) fc: &'a [u32],
    pub(crate) bc: &'a [u32],
    pub(crate) work: usize,
    pub(crate) overflow: bool,
    /// the genes over a block: (start, end, gene, strand of its motifs is +)
    gbuf: Vec<(u32, u32, u32, bool)>,
    /// free buffers of the running `right` / `left` calls (they recurse)
    ubufs: Vec<Vec<u32>>,
    kbufs: Vec<Vec<Kept>>,
    tbufs: Vec<Vec<Target>>,
    /// tolerant tier: clipped ends allowed (at most maxclip bases in total per end)
    pub(crate) tier: bool,
    pub(crate) maxclip: usize,
    /// seeded blocks of this strand: a novel donor may join a novel acceptor only on one of them
    pub(crate) mems: &'a Mems,
    /// the microexon tier's own pass: new exons shorter than the motif key (ME_MIN..SK nt) are looked up too
    pub(crate) short: bool,
}

/// shortest new microexon the microexon tier looks up with a short key (shorter ones fit almost anywhere)
const ME_MIN: usize = 3;

impl Ctx<'_> {
    fn ubuf(&mut self) -> Vec<u32> {
        self.ubufs.pop().unwrap_or_default()
    }
    fn free(&mut self, mut v: Vec<u32>) {
        v.clear();
        self.ubufs.push(v);
    }
    /// strand whose motif novel sites of gene gi must carry (flipped in decoy mode)
    #[inline]
    pub(crate) fn mplus(&self, gi: u32) -> bool {
        self.an.genes[gi as usize].plus != self.cfg.decoy
    }
    pub(crate) fn bump(&mut self, n: usize) -> bool {
        self.work += n;
        if self.work > self.cfg.max_work {
            self.overflow = true;
        }
        self.overflow
    }
    /// exact match length of s[q..] at genome a, using the 16-base site code first
    #[inline]
    pub(crate) fn fwd_site(&self, q: usize, a: u32, code: u32, valid: u8) -> usize {
        let n = self.s.len() - q;
        let l = lead(self.fc[q], code).min(valid as usize).min(n);
        if l == 16 && n > 16 {
            16 + self.r.fwd(self.s, q + 16, a + 16)
        } else if !self.r.var.is_empty() && l < n {
            self.r.fwd(self.s, q, a)
        } else {
            l
        }
    }
    /// exact match length of s[..q] backwards ending at genome e, using the site code first
    #[inline]
    pub(crate) fn bwd_site(&self, q: usize, e: u32, code: u32, valid: u8) -> usize {
        let l = trail(self.bc[q], code).min(valid as usize).min(q);
        if l == 16 && q > 16 {
            16 + self.r.bwd(self.s, q - 16, e - 16)
        } else if !self.r.var.is_empty() && l < q {
            self.r.bwd(self.s, q, e)
        } else {
            l
        }
    }
    /// Can a block of gene gi on diagonal d end at some read position in [from, to] (to < n) with a
    /// junction? Needs an annotated intron start of gi or a donor motif of gi's strand there.
    pub(crate) fn cont_r(&self, gi: u32, d: i64, from: usize, to: usize) -> bool {
        let plus = self.mplus(gi);
        let st = &self.an.sites[gi as usize];
        let (lo, hi) = ((d + from as i64) as u32, (d + to as i64) as u32);
        let i = st.l.partition_point(|&e| e < lo);
        if i < st.l.len() && st.l[i] <= hi {
            return true;
        }
        self.r.has_motif(lo, hi, true, plus)
    }
    /// Can a block start at some read position in [from, to] (from >= 1) after a junction?
    pub(crate) fn cont_l(&self, gi: u32, d: i64, from: usize, to: usize) -> bool {
        let plus = self.mplus(gi);
        let st = &self.an.sites[gi as usize];
        let (lo, hi) = ((d + from as i64) as u32, (d + to as i64) as u32);
        let i = st.r.partition_point(|&a| a < lo);
        if i < st.r.len() && st.r[i] <= hi {
            return true;
        }
        self.r.has_motif(lo, hi, false, plus)
    }
    /// can an annotated site of gene gi take the read on after a junction at q (`Keys`; true when the keys do not tell)
    #[inline]
    fn key_r(&self, gi: u32, q: usize) -> bool {
        self.s.len() - q < 4 || key_in(&self.an.keys[gi as usize].r, (self.fc[q] >> 24) as u8) || !self.r.var.is_empty()
    }
    /// ... before a junction at q
    #[inline]
    fn key_l(&self, gi: u32, q: usize) -> bool {
        q < 4 || key_in(&self.an.keys[gi as usize].l, self.bc[q] as u8) || !self.r.var.is_empty()
    }
    /// The novel sites (motif: donors or acceptors) at genome lo..=hi of a block on diagonal d, for `gene` or every gene there,
    /// after the annotated ones of the same stretch, which `out` holds: those something may follow (an annotated site by its
    /// key, or for a donor another seeded block further on in the gene).
    fn novel_sites(&mut self, d: i64, gene: Option<u32>, lo: u32, hi: u32, donor: bool, out: &mut Vec<Target>) {
        let an = self.an;
        let mut gs = std::mem::take(&mut self.gbuf);
        gs.clear();
        match gene {
            Some(gi) => {
                let g = &an.genes[gi as usize];
                gs.push((g.start, g.end, gi, self.mplus(gi)));
            }
            None => gs.extend(an.genes_over(lo, hi).map(|g| (g.start, g.end, g.gene, g.plus != self.cfg.decoy))),
        }
        let known = out.len();
        // the next seeded block an intron away
        let next = if donor { self.mems.get(self.mems.partition_point(|m| m.0.0 < d + MIN_INTRON as i64)).map(|m| m.0.0) } else { None };
        if !gs.is_empty() {
            self.r.motifs(lo, hi, donor, |p, plus| {
                for &(s, e, gi, x) in &gs {
                    let q = (p as i64 - d) as usize;
                    if x == plus
                        && s <= p
                        && p < e
                        && if donor { self.key_r(gi, q) || next.is_some_and(|d2| d2 + (q as i64) < e as i64) } else { self.key_l(gi, q) }
                        && !out[..known].iter().any(|t| t.1 == p && t.2 == gi)
                    {
                        out.push((q, p, gi, false));
                    }
                }
            });
        }
        self.gbuf = gs;
    }
    /// Is it certain that no junction at read positions from..=to of a block on diagonal d leads anywhere (to its right: a donor;
    /// else to its left: an acceptor), so that `right` / `left` of an exact block that ends inside the read would give nothing?
    /// Of the hundreds of blocks of a repeat read nearly all are, and this tells it for five in six of them from the genes'
    /// spans, the block's own bases and a key bit per motif, at a fifth of the enumeration's cost. False: to be enumerated.
    fn stuck(&self, d: i64, from: usize, to: usize, right: bool) -> bool {
        if from > to {
            return true;
        }
        let an = self.an;
        let (lo, hi) = ((d + from as i64) as u32, (d + to as i64) as u32);
        if !an.locus_any(lo, hi) {
            return true;
        }
        if (if right { &an.lsites } else { &an.rsites }).from(lo).first().is_some_and(|x| x.0 <= hi) {
            return false;
        }
        let genes = an.bins(lo, hi);
        // the read's next seeded block an intron away
        let next = if right { self.mems.get(self.mems.partition_point(|m| m.0.0 < d + MIN_INTRON as i64)).map_or(i64::MAX, |m| m.0.0) } else { i64::MAX };
        let mut open = false;
        self.r.motifs(lo, hi, right, |p, plus| {
            let q = (p as i64 - d) as usize;
            open = open
                || genes.iter().any(|g| {
                    (g.plus != self.cfg.decoy) == plus
                        && g.start <= p
                        && p < g.end
                        && if right { self.key_r(g.gene, q) || next.saturating_add(q as i64) < g.end as i64 } else { self.key_l(g.gene, q) }
                });
        });
        !open
    }
    pub(crate) fn prefix(&self, q: usize) -> (u32, usize) {
        let pl = SK.min(self.s.len() - q);
        (self.s[q..q + pl].iter().fold(0u32, |c, &b| (c << 2) | b as u32), pl)
    }
    pub(crate) fn suffix(&self, q: usize) -> (u32, usize) {
        let pl = SK.min(q);
        (self.s[q - pl..q].iter().fold(0u32, |c, &b| (c << 2) | b as u32), pl)
    }

    /// One-mismatch reach to the right of an exact match s[q..q+m0] at genome g (m0 if not allowed):
    /// the mismatch needs >= E exact bases before it and may not sit on a barrier.
    pub(crate) fn ext_r(&self, q: usize, g: u32, m0: usize) -> usize {
        if q + m0 >= self.s.len() || m0 < E {
            return m0;
        }
        let p = g + m0 as u32;
        if p >= self.r.fwd_limit(g) {
            return m0;
        }
        m0 + 1 + self.r.fwd(self.s, q + m0 + 1, p + 1)
    }
    /// One-mismatch reach to the left of an exact match s[q-m0..q] ending at genome e.
    pub(crate) fn ext_l(&self, q: usize, e: u32, m0: usize) -> usize {
        if m0 >= q || m0 < E {
            return m0;
        }
        let p = e - m0 as u32 - 1;
        if p < self.r.bwd_limit(e) {
            return m0;
        }
        m0 + 1 + self.r.bwd(self.s, q - m0 - 1, p)
    }
    /// One mismatch right after the m0 exact bases that follow an annotated junction (both its sites annotated, so the mismatch
    /// cannot move it): the reach through it, when >= E exact bases follow, or the rest of the read does and the block is >= ANCHOR.
    /// A variant next to a junction otherwise leaves the read clipped at the junction (75 nt reads: a third of the alt reads of
    /// heterozygous sites near junctions were lost against STAR).
    pub(crate) fn near_r(&self, q: usize, a: u32, m0: usize) -> Option<usize> {
        let n = self.s.len();
        let p = a + m0 as u32;
        if q + m0 >= n || p >= self.r.fwd_limit(a) {
            return None;
        }
        let t = self.r.fwd(self.s, q + m0 + 1, p + 1);
        let m1 = m0 + 1 + t;
        (t >= E || (q + m1 >= n && n - q >= ANCHOR)).then_some(m1)
    }
    /// `near_r` to the left of an annotated junction at read q, genome end e.
    pub(crate) fn near_l(&self, q: usize, e: u32, m0: usize) -> Option<usize> {
        if m0 >= q {
            return None;
        }
        let p = e - m0 as u32 - 1;
        if p < self.r.bwd_limit(e) {
            return None;
        }
        let t = self.r.bwd(self.s, q - m0 - 1, p);
        let m1 = m0 + 1 + t;
        (t >= E || (m1 >= q && q >= ANCHOR)).then_some(m1)
    }
    /// Inserted bases right at an annotated intron that starts at e (read q): the continuations after them, each from an exact
    /// match of >= ANCHOR bases of the exon that intron leads to. As for a mismatch there (`near_r`) the annotation fixes the
    /// junction, so no exact bases are asked for between it and the insertion (`indels_r` wants E); without this such a read
    /// was clipped at the junction, or placed whole on a processed pseudogene (Rpl35a: an A more in the 6 A before a junction).
    /// Its lookups (at most MAX_INS) do not count as work: a block that reaches the cap must not do so for them.
    fn ins_r(&mut self, e: u32, q: usize, gi: u32, depth: usize, out: &mut Vec<Part>) {
        let (n, an) = (self.s.len(), self.an);
        let st = &an.sites[gi as usize];
        for k in 1..=MAX_INS {
            let q1 = q + k;
            if q1 + ANCHOR > n {
                break;
            }
            let code = self.fc[q1];
            let cand = st.rk.runs((code >> 24) as u8, false, e + MIN_INTRON, u32::MAX);
            for x in cand.iter().filter(|x| x.valid as usize >= ANCHOR && lead(code, x.code) >= ANCHOR && an.is_intron(e, x.p)) {
                let m = self.fwd_site(q1, x.p, x.code, x.valid);
                for p in self.right(x.p as i64 - q1 as i64, q1 + m, q1 + m, q1, q1 + ANCHOR, Some(gi), depth + 1, 0) {
                    let mut bl = vec![Block { q: q1 as u16, len: (p.q - q1) as u16, g: x.p, alts: 1 }];
                    bl.extend(p.blocks);
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: Some(q as u16) });
                }
            }
        }
    }
    /// `ins_r` before an annotated intron that ends at a (read q).
    fn ins_l(&mut self, a: u32, q: usize, gi: u32, depth: usize, out: &mut Vec<Part>) {
        let an = self.an;
        let st = &an.sites[gi as usize];
        for k in 1..=MAX_INS {
            if q < k + ANCHOR {
                break;
            }
            let q1 = q - k;
            let code = self.bc[q1];
            let cand = st.lk.runs(code as u8, false, 0, (a + 1).saturating_sub(MIN_INTRON));
            for x in cand.iter().filter(|x| x.valid as usize >= ANCHOR && trail(code, x.code) >= ANCHOR && an.is_intron(x.p, a)) {
                let m = self.bwd_site(q1, x.p, x.code, x.valid);
                let d = x.p as i64 - q1 as i64;
                for p in self.left(d, q1 - m, q1 - m, q1, q1 - ANCHOR, Some(gi), depth + 1, 0) {
                    let mut bl = p.blocks;
                    bl.push(Block { q: p.q as u16, len: (q1 - p.q) as u16, g: (d + p.q as i64) as u32, alts: 1 });
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: Some(q as u16) });
                }
            }
        }
    }
    /// tolerant tier: may a block of length >= blen end at qe with the rest of the read clipped
    pub(crate) fn clip_r(&self, qe: usize, blen: usize) -> bool {
        self.tier && blen >= E && self.s.len() - qe <= self.maxclip
    }
    /// tolerant tier: may a block of length >= blen start at qs with the read before it clipped
    pub(crate) fn clip_l(&self, qs: usize, blen: usize) -> bool {
        self.tier && blen >= E && qs <= self.maxclip
    }

    /// --indel: continuations after a deletion or an insertion at rr, where the block on diagonal d stops
    /// matching (the edit budget; >= E exact bases on both sides).
    fn indels_r(&mut self, d: i64, rr: usize, gene: Option<u32>, depth: usize, out: &mut Vec<Part>) {
        if self.bump(MAX_DEL + MAX_INS) {
            return;
        }
        let n = self.s.len();
        let g0 = (d + rr as i64) as u32;
        let lim = self.r.fwd_limit(g0 - 1);
        for k in 1..=MAX_DEL {
            let g = g0 + k as u32;
            if g >= lim {
                break;
            }
            let m = self.r.fwd(self.s, rr, g);
            if m < E || g + m as u32 > lim {
                continue;
            }
            for p in self.right(d + k as i64, rr + m, rr + m, rr, rr + E, gene, depth + 1, 0) {
                let mut bl = vec![Block { q: rr as u16, len: (p.q - rr) as u16, g, alts: 1 }];
                bl.extend(p.blocks);
                out.push(Part { q: rr, blocks: bl, gene: p.gene, mm: Some(rr as u16) });
            }
        }
        for k in 1..=MAX_INS {
            if rr + k + E > n {
                break;
            }
            let m = self.r.fwd(self.s, rr + k, g0);
            if m < E {
                continue;
            }
            for p in self.right(d - k as i64, rr + k + m, rr + k + m, rr + k, rr + k + E, gene, depth + 1, 0) {
                let mut bl = vec![Block { q: (rr + k) as u16, len: (p.q - rr - k) as u16, g: g0, alts: 1 }];
                bl.extend(p.blocks);
                out.push(Part { q: rr, blocks: bl, gene: p.gene, mm: Some(rr as u16) });
            }
        }
    }

    /// --indel: continuations before a deletion or an insertion ending at rl, where the block on
    /// diagonal d stops matching going left.
    fn indels_l(&mut self, d: i64, rl: usize, gene: Option<u32>, depth: usize, out: &mut Vec<Part>) {
        if self.bump(MAX_DEL + MAX_INS) {
            return;
        }
        let g0 = (d + rl as i64) as u32;
        let lim = self.r.bwd_limit(g0 + 1);
        for k in 1..=MAX_DEL {
            let Some(ge) = g0.checked_sub(k as u32) else { break };
            if ge <= lim {
                break;
            }
            let m = self.r.bwd(self.s, rl, ge);
            if m < E || ge - (m as u32) < lim {
                continue;
            }
            for p in self.left(d - k as i64, rl - m, rl - m, rl, rl - E, gene, depth + 1, 0) {
                let mut bl = p.blocks;
                bl.push(Block { q: p.q as u16, len: (rl - p.q) as u16, g: (d - k as i64 + p.q as i64) as u32, alts: 1 });
                out.push(Part { q: rl, blocks: bl, gene: p.gene, mm: Some((rl - 1) as u16) });
            }
        }
        for k in 1..=MAX_INS {
            if rl < k + E {
                break;
            }
            let m = self.r.bwd(self.s, rl - k, g0);
            if m < E || g0 - (m as u32) < lim {
                continue;
            }
            for p in self.left(d + k as i64, rl - k - m, rl - k - m, rl - k, rl - k - E, gene, depth + 1, 0) {
                let mut bl = p.blocks;
                bl.push(Block { q: p.q as u16, len: (rl - k - p.q) as u16, g: (d + k as i64 + p.q as i64) as u32, alts: 1 });
                out.push(Part { q: rl, blocks: bl, gene: p.gene, mm: Some((rl - 1) as u16) });
            }
        }
    }

    /// Continuations to the right of a block on diagonal d that matches exactly up to read position rr
    /// and, with budget b = 1, through one mismatch (at rr) up to rr1. The block starts at or before
    /// qs and ends at q_e in [min_end, reach]. Outside the tolerant tier rr1 = rr, b = 0.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn right(&mut self, d: i64, rr: usize, rr1: usize, qs: usize, min_end: usize, gene: Option<u32>, depth: usize, b: u8) -> Vec<Part> {
        let n = self.s.len();
        let mut out = vec![];
        // b = 2: the block follows an annotated junction (`near_r`), its mismatch needs no E bases before it
        let (lax, b) = (b == 2, b.min(1));
        // the mismatch at rr is usable: >= E exact bases before it inside this block
        let mm_ok = b > 0 && rr < n && rr1 > rr && (rr >= qs + E || lax);
        if rr == n {
            out.push(Part { q: n, blocks: vec![], gene, mm: None });
        } else if mm_ok && rr1 == n && n - rr > MM_TAIL {
            out.push(Part { q: n, blocks: vec![], gene, mm: Some(rr as u16) });
        }
        if self.tier {
            if rr < n && rr >= min_end && self.clip_r(rr, rr - qs) {
                out.push(Part { q: rr, blocks: vec![], gene, mm: None });
            }
            if mm_ok && rr1 < n && rr1 - rr > E && rr1 >= min_end && self.clip_r(rr1, rr1 - qs) {
                out.push(Part { q: rr1, blocks: vec![], gene, mm: Some(rr as u16) });
            }
        }
        if self.tier && self.cfg.indel && b > 0 && rr < n && rr >= qs + E && depth <= 10 && !self.overflow {
            self.indels_r(d, rr, gene, depth, &mut out);
        }
        let reach = if mm_ok { rr1 } else { rr };
        if depth > 10 || self.overflow || min_end >= n || min_end > reach {
            return out;
        }
        let hi_q = reach.min(n - 1);
        // (a) annotated intron starts inside [min_end, hi_q]
        let (lo, hi) = ((d + min_end as i64) as u32, (d + hi_q as i64) as u32);
        if !self.an.junction_room(gene, lo, hi) {
            return out;
        }
        let mut targets = self.tbufs.pop().unwrap_or_default();
        for &(e, gi) in self.an.lsites.from(lo).iter().take_while(|x| x.0 <= hi) {
            if gene.is_none_or(|g| g == gi) {
                targets.push(((e as i64 - d) as usize, e, gi, true));
            }
        }
        // (b) novel donors (motif) inside the block, for genes covering them
        self.novel_sites(d, gene, lo, hi, true, &mut targets);
        for (q, e, gi, ann) in targets.drain(..) {
            // a junction after the mismatch uses the budget: >= E exact bases between them
            let (b2, mm_here) = if q > rr {
                if !mm_ok || q - rr - 1 < E {
                    continue;
                }
                (0u8, Some(rr as u16))
            } else {
                (b, None)
            };
            let g = &self.an.genes[gi as usize];
            let (plus, gend) = (g.plus != self.cfg.decoy, g.end);
            // annotated acceptors
            let an = self.an;
            let st = &an.sites[gi as usize];
            let fi = self.cfg.decoy as usize;
            // candidates: a full tail match or a match reaching the next possible junction needs >= 4
            // matching bases unless the site is in the always-examined list (a mismatch is >= E > 4
            // bases into a block, so the 4-base key is exact in the tolerant tier too)
            // both sites annotated in the tolerant tier: the mismatch may sit in the key (`near_r`), its 12 neighbours are keys too
            let lax = b2 > 0 && ann;
            let from = e + MIN_INTRON;
            let (cand, work) = if n - q < 4 {
                (st.rk.all(), st.r.len() - st.r.partition_point(|&a| a < from))
            } else if !lax && !self.key_r(gi, q) {
                (Runs::none(), 0)
            } else {
                let c = st.rk.runs((self.fc[q] >> 24) as u8, lax, from, u32::MAX);
                let work = c.len();
                (c, work)
            };
            if self.bump(work) {
                return out;
            }
            let mut kept = self.kbufs.pop().unwrap_or_default();
            for &Site { p: a, code: c, valid: v, next } in cand.iter() {
                if a < from {
                    continue;
                }
                let m0 = self.fwd_site(q, a, c, v);
                let (m1, bb) = match (b2 > 0, lax && m0 < E) {
                    (false, _) => (m0, 0),
                    (true, true) => self.near_r(q, a, m0).map_or((m0, b2), |m1| (m1, 2)),
                    (true, false) => (self.ext_r(q, a, m0), b2),
                };
                if m1 == 0 {
                    continue;
                }
                let useful = q + m1 >= n || next[fi] as usize <= m1 || self.clip_r(q + m0, m0) || (m1 > m0 && self.clip_r(q + m1, m1));
                if !useful {
                    continue;
                }
                kept.push((a, m0, m1, bb));
            }
            // by position, whatever the table's order: a mate with more explanations than the cap keeps the first
            kept.sort_unstable();
            for (a, m0, m1, bb) in kept.drain(..) {
                for p in self.right(a as i64 - q as i64, q + m0, q + m1, q, q + 1, Some(gi), depth + 1, bb) {
                    let mut bl = p.blocks;
                    bl.insert(0, Block { q: q as u16, len: (p.q - q) as u16, g: a, alts: 1 });
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                }
            }
            self.kbufs.push(kept);
            if ann && self.tier && self.cfg.indel && b2 > 0 && q >= qs + E {
                self.ins_r(e, q, gi, depth, &mut out);
            }
            // novel donor -> novel acceptor: only onto another seeded block of the read (an exact match
            // of >= W bases found independently, >= ANCHOR of it after the junction), so both sides are
            // anchored and no short tail is placed by chance: exons the annotation lacks on both sides
            // (chains of novel exons, alternative first / last exons reached from a novel site)
            // (sites annotated in an overlapping gene are not novel: that gene explains them)
            if !ann {
                // the block before the novel donor keeps >= ANCHOR bases too
                if q < qs + ANCHOR || an.any_l(e) {
                    continue;
                }
                // mems are sorted by diagonal: only those whose acceptor falls inside [e + MIN_INTRON, gene end)
                let (d_lo, d_hi) = (d + MIN_INTRON as i64, gend as i64 - q as i64);
                let k0 = self.mems.partition_point(|m| m.0.0 < d_lo);
                let k1 = k0 + self.mems[k0..].partition_point(|m| m.0.0 < d_hi);
                if self.bump(k1 - k0) {
                    return out;
                }
                for k in k0..k1 {
                    let ((d2, rl2), (rr2, _, _)) = self.mems[k];
                    if rl2 > q || rr2 < q + ANCHOR {
                        continue;
                    }
                    let a = (d2 + q as i64) as u32;
                    if a >= gend || self.r.b(a - 2) != 0 || self.r.b(a - 1) != if plus { 2 } else { 1 } || an.any_r(a) {
                        continue;
                    }
                    let m0 = rr2 - q;
                    let m1 = if b2 > 0 { self.ext_r(q, a, m0) } else { m0 };
                    // the seeded block keeps >= ANCHOR bases before any further junction
                    for p in self.right(d2, q + m0, q + m1, q, q + ANCHOR, Some(gi), depth + 1, b2) {
                        let mut bl = p.blocks;
                        bl.insert(0, Block { q: q as u16, len: (p.q - q) as u16, g: a, alts: 1 });
                        out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                    }
                }
                continue;
            }
            let (pre, pl) = self.prefix(q);
            let (lo, hi) = (e + MIN_INTRON, gend.saturating_sub(1));
            if lo > hi {
                continue;
            }
            let mut xs = self.ubuf();
            let mut cnt = 0usize;
            self.mo.acceptors(if plus { 0 } else { 1 }, pre, pl, lo, hi, |s| {
                cnt += s.len();
                if cnt <= self.cfg.max_work {
                    xs.extend_from_slice(s);
                }
            });
            if self.bump(cnt) {
                return out;
            }
            if pl == n - q {
                // the whole tail (<= 6 nt) is inside the key: it would be a terminal block shorter than
                // ANCHOR after a novel acceptor, which short_end rejects
                continue;
            }
            for x in xs.drain(..) {
                if self.an.is_r(gi, x) {
                    continue; // annotated: handled above
                }
                let m0 = self.r.fwd(self.s, q, x);
                if m0 < pl {
                    continue;
                }
                let m1 = if b2 > 0 { self.ext_r(q, x, m0) } else { m0 };
                let useful = q + m1 >= n
                    || self.cont_r(gi, x as i64 - q as i64, q + 1, q + m1)
                    || self.clip_r(q + m0, m0)
                    || (m1 > m0 && self.clip_r(q + m1, m1));
                if !useful {
                    continue;
                }
                for p in self.right(x as i64 - q as i64, q + m0, q + m1, q, q + 1, Some(gi), depth + 1, b2) {
                    let mut bl = p.blocks;
                    bl.insert(0, Block { q: q as u16, len: (p.q - q) as u16, g: x, alts: 1 });
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                }
                if self.overflow {
                    return out;
                }
            }
            self.free(xs);
            // microexon tier: a new k-nt exon (ME_MIN <= k < SK) right after this annotated donor, keyed by its
            // own k bases, with the gene's donor motif right after it (the 6-base key above also holds bases of
            // the next exon, which the genome after a short exon does not continue)
            // only on a path that is still exact, and only inside the annotated intron that starts here (up to
            // the gene's next annotated exon start: a new exon inside an annotated intron)
            if self.short
                && (!self.tier || b2 > 0)
                && let Some(&na) = st.r.get(st.r.partition_point(|&a| a < from))
            {
                for k in ME_MIN..SK.min(n - q) {
                    let hk = na.saturating_sub(MIN_INTRON + k as u32).min(hi);
                    if lo > hk {
                        break;
                    }
                    let pre = self.s[q..q + k].iter().fold(0u32, |c, &v| (c << 2) | v as u32);
                    let mut xs: Vec<u32> = vec![];
                    let mut cnt = 0usize;
                    self.mo.acceptors(if plus { 0 } else { 1 }, pre, k, lo, hk, |v| {
                        cnt += v.len();
                        if cnt <= self.cfg.max_work {
                            xs.extend_from_slice(v);
                        }
                    });
                    if self.bump(cnt) {
                        return out;
                    }
                    for x in xs {
                        let y = x + k as u32;
                        if self.an.is_r(gi, x) || self.r.b(y) != if plus { 2 } else { 1 } || self.r.b(y + 1) != 3 {
                            continue;
                        }
                        for p in self.right(x as i64 - q as i64, q + k, q + k, q, q + k, Some(gi), depth + 1, 0) {
                            let mut bl = p.blocks;
                            bl.insert(0, Block { q: q as u16, len: (p.q - q) as u16, g: x, alts: 1 });
                            out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                        }
                        if self.overflow {
                            return out;
                        }
                    }
                }
            }
        }
        self.tbufs.push(targets);
        out
    }

    /// Continuations to the left of a block on diagonal d that matches exactly down to read position
    /// rl and, with budget b = 1, through one mismatch (at rl - 1) down to rl1. The block ends at or
    /// after qe and starts at q_s in [reach, max_start].
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn left(&mut self, d: i64, rl: usize, rl1: usize, qe: usize, max_start: usize, gene: Option<u32>, depth: usize, b: u8) -> Vec<Part> {
        let mut out = vec![];
        // b = 2: the block precedes an annotated junction (`near_l`), its mismatch needs no E bases after it
        let (lax, b) = (b == 2, b.min(1));
        // the mismatch at rl - 1 is usable: >= E exact bases after it inside this block
        let mm_ok = b > 0 && rl > 0 && rl1 < rl && (qe >= rl + E || lax);
        if rl == 0 {
            out.push(Part { q: 0, blocks: vec![], gene, mm: None });
        } else if mm_ok && rl1 == 0 && rl > MM_TAIL {
            out.push(Part { q: 0, blocks: vec![], gene, mm: Some((rl - 1) as u16) });
        }
        if self.tier {
            if rl > 0 && rl <= max_start && self.clip_l(rl, qe - rl) {
                out.push(Part { q: rl, blocks: vec![], gene, mm: None });
            }
            if mm_ok && rl1 > 0 && rl - 1 - rl1 >= E && rl1 <= max_start && self.clip_l(rl1, qe - rl1) {
                out.push(Part { q: rl1, blocks: vec![], gene, mm: Some((rl - 1) as u16) });
            }
        }
        if self.tier && self.cfg.indel && b > 0 && rl > 0 && qe >= rl + E && depth <= 10 && !self.overflow {
            self.indels_l(d, rl, gene, depth, &mut out);
        }
        let reach = if mm_ok { rl1 } else { rl };
        let lo_q = reach.max(1);
        if depth > 10 || self.overflow || lo_q > max_start {
            return out;
        }
        let (lo, hi) = ((d + lo_q as i64) as u32, (d + max_start as i64) as u32);
        if !self.an.junction_room(gene, lo, hi) {
            return out;
        }
        let mut targets = self.tbufs.pop().unwrap_or_default();
        for &(a, gi) in self.an.rsites.from(lo).iter().take_while(|x| x.0 <= hi) {
            if gene.is_none_or(|g| g == gi) {
                targets.push(((a as i64 - d) as usize, a, gi, true));
            }
        }
        // novel acceptors (motif before a) inside the block
        self.novel_sites(d, gene, lo, hi, false, &mut targets);
        for (q, a, gi, ann) in targets.drain(..) {
            // a junction before the mismatch uses the budget: >= E exact bases between them
            let (b2, mm_here) = if q < rl {
                if !mm_ok || rl - 1 - q < E {
                    continue;
                }
                (0u8, Some((rl - 1) as u16))
            } else {
                (b, None)
            };
            let g = &self.an.genes[gi as usize];
            let (plus, gstart) = (g.plus != self.cfg.decoy, g.start);
            let an = self.an;
            let st = &an.sites[gi as usize];
            let fi = self.cfg.decoy as usize;
            let lax = b2 > 0 && ann;
            // intron starts below `to`
            let to = (a + 1).saturating_sub(MIN_INTRON);
            let (cand, work) = if q < 4 {
                (st.lk.all(), st.l.partition_point(|&e| e < to))
            } else if !lax && !self.key_l(gi, q) {
                (Runs::none(), 0)
            } else {
                let c = st.lk.runs((self.bc[q] & 0xFF) as u8, lax, 0, to);
                let work = c.len();
                (c, work)
            };
            if self.bump(work) {
                return out;
            }
            let mut kept = self.kbufs.pop().unwrap_or_default();
            for &Site { p: e, code: c, valid: v, next } in cand.iter() {
                if e >= to {
                    continue;
                }
                let ml0 = self.bwd_site(q, e, c, v);
                let (ml1, bb) = match (b2 > 0, lax && ml0 < E) {
                    (false, _) => (ml0, 0),
                    (true, true) => self.near_l(q, e, ml0).map_or((ml0, b2), |m1| (m1, 2)),
                    (true, false) => (self.ext_l(q, e, ml0), b2),
                };
                if ml1 == 0 {
                    continue;
                }
                let useful = ml1 >= q || next[fi] as usize <= ml1 || self.clip_l(q - ml0, ml0) || (ml1 > ml0 && self.clip_l(q - ml1, ml1));
                if !useful {
                    continue;
                }
                kept.push((e, ml0, ml1, bb));
            }
            kept.sort_unstable();
            for (e, ml0, ml1, bb) in kept.drain(..) {
                for p in self.left(e as i64 - q as i64, q - ml0, q - ml1, q, q - 1, Some(gi), depth + 1, bb) {
                    let mut bl = p.blocks;
                    bl.push(Block { q: p.q as u16, len: (q - p.q) as u16, g: (e as i64 - q as i64 + p.q as i64) as u32, alts: 1 });
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                }
            }
            self.kbufs.push(kept);
            if !ann {
                continue;
            }
            if self.tier && self.cfg.indel && b2 > 0 && qe >= q + E {
                self.ins_l(a, q, gi, depth, &mut out);
            }
            let (suf, pl) = self.suffix(q);
            let hi = a.saturating_sub(MIN_INTRON);
            if gstart > hi {
                continue;
            }
            let mut ys = self.ubuf();
            let mut cnt = 0usize;
            self.mo.donors(if plus { 0 } else { 1 }, suf, pl, gstart, hi, |s| {
                cnt += s.len();
                if cnt <= self.cfg.max_work {
                    ys.extend_from_slice(s);
                }
            });
            if self.bump(cnt) {
                return out;
            }
            if pl == q {
                // the whole head (<= 6 nt) before a novel donor: rejected by short_end
                continue;
            }
            for y in ys.drain(..) {
                if self.an.is_l(gi, y) {
                    continue;
                }
                let ml0 = self.r.bwd(self.s, q, y);
                if ml0 < pl {
                    continue;
                }
                let ml1 = if b2 > 0 { self.ext_l(q, y, ml0) } else { ml0 };
                let useful = ml1 >= q
                    || self.cont_l(gi, y as i64 - q as i64, q - ml1, q - 1)
                    || self.clip_l(q - ml0, ml0)
                    || (ml1 > ml0 && self.clip_l(q - ml1, ml1));
                if !useful {
                    continue;
                }
                for p in self.left(y as i64 - q as i64, q - ml0, q - ml1, q, q - 1, Some(gi), depth + 1, b2) {
                    let mut bl = p.blocks;
                    bl.push(Block { q: p.q as u16, len: (q - p.q) as u16, g: (y as i64 - q as i64 + p.q as i64) as u32, alts: 1 });
                    out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                }
                if self.overflow {
                    return out;
                }
            }
            self.free(ys);
            // microexon tier, mirrored: a new k-nt exon right before this annotated acceptor, with the gene's
            // acceptor motif right before it
            if self.short
                && (!self.tier || b2 > 0)
                && let Some(&pe) = st.l[..st.l.partition_point(|&e| e < to)].last()
            {
                for k in ME_MIN..SK.min(q) {
                    let lk = (pe + MIN_INTRON + k as u32).max(gstart);
                    if lk > hi {
                        break;
                    }
                    let suf = self.s[q - k..q].iter().fold(0u32, |c, &v| (c << 2) | v as u32);
                    let mut ys: Vec<u32> = vec![];
                    let mut cnt = 0usize;
                    self.mo.donors(if plus { 0 } else { 1 }, suf, k, lk, hi, |v| {
                        cnt += v.len();
                        if cnt <= self.cfg.max_work {
                            ys.extend_from_slice(v);
                        }
                    });
                    if self.bump(cnt) {
                        return out;
                    }
                    for y in ys {
                        let x = y - k as u32;
                        if self.an.is_l(gi, y) || self.r.b(x - 2) != 0 || self.r.b(x - 1) != if plus { 2 } else { 1 } {
                            continue;
                        }
                        let d = y as i64 - q as i64;
                        for p in self.left(d, q - k, q - k, q, q - k, Some(gi), depth + 1, 0) {
                            let mut bl = p.blocks;
                            bl.push(Block { q: p.q as u16, len: (q - p.q) as u16, g: (d + p.q as i64) as u32, alts: 1 });
                            out.push(Part { q, blocks: bl, gene: Some(gi), mm: mm_here.or(p.mm) });
                        }
                        if self.overflow {
                            return out;
                        }
                    }
                }
            }
        }
        self.tbufs.push(targets);
        out
    }
}

#[derive(Debug, Default)]
pub struct MateResult {
    pub expl: Vec<Expl>,
    pub overflow: bool,
    pub repeat_skipped: bool,
    pub has_n: bool,
    pub short: bool,
    /// explanations come from the tolerant tier (one mismatch and/or clipped ends)
    pub tier: bool,
    /// explanations come from the loose tier (up to LOOSE_MM mismatches)
    pub loose: bool,
    /// ... and from its wide part (up to WIDE_MM mismatches, an indel)
    pub wide: bool,
    /// read length
    pub n: u16,
}

pub(crate) fn codes(s: &[u8]) -> (Vec<u32>, Vec<u32>) {
    let n = s.len();
    let at = |i: usize| if i < n { s[i] as u32 } else { 0 };
    let mut fc = Vec::with_capacity(n + 1);
    let mut c = (0..16).fold(0u32, |c, k| (c << 2) | at(k));
    fc.push(c);
    for i in 1..=n {
        c = (c << 2) | at(i + 15);
        fc.push(c);
    }
    let mut bc = Vec::with_capacity(n + 1);
    let mut c = 0u32;
    bc.push(c);
    for &b in s {
        c = (c << 2) | b as u32;
        bc.push(c);
    }
    (fc, bc)
}

/// phase timers (ns): seeding+extension, left/right enumeration, everything
pub static T_SEED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static T_ENUM: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Tiers: exact (L0) first; only when that finds nothing (and the read is not capped),
/// the tolerant tier: one mismatch (>= E exact bases on both sides inside its block) and/or clipped
/// ends, at least 66% of the read aligned; only the least penalised explanations are kept
/// (penalty 2 per mismatch + clipped bases, those within 1 of the best). A read with exactly one N
/// goes straight to the tolerant tier: the N matches any base (coded as A; a mismatch found at the N is
/// no mismatch, so a placement is not preferred where the genome happens to read A).
pub fn map_read(r: &Ref, an: &Annot, mo: &Motif, cfg: &Cfg, seq: &[u8]) -> MateResult {
    map_read_on(r, an, mo, cfg, seq, None)
}

/// `map_read`, its first seeds given (`seed(r, cfg, s, false)` of the encoded read, found on the device: `gpu::map_batch`)
pub(crate) fn map_read_on(r: &Ref, an: &Annot, mo: &Motif, cfg: &Cfg, seq: &[u8], first: Option<Seeds>) -> MateResult {
    let nn = seq.iter().filter(|&&b| crate::enc(b).is_none()).count();
    let npos = seq.iter().position(|&b| crate::enc(b).is_none());
    let s: Vec<u8> = seq.iter().map(|&b| crate::enc(b).unwrap_or(0)).collect();
    let n = s.len() as u16;
    if nn > 1 || (nn == 1 && !cfg.tol) {
        return MateResult { has_n: true, n, ..Default::default() };
    }
    if s.len() < W {
        return MateResult { short: true, n, ..Default::default() };
    }
    // the seeds (anchored exact blocks) are shared by all tiers
    let mut sd = first.unwrap_or_else(|| seed(r, cfg, &s, false));
    // no window tells anything: a repeat, placed (if at all) next to the other mate (pair.rs). A read with some skipped windows
    // is mapped from the others: every exact placement of the whole read holds all its windows, the telling ones included
    if sd.repeat_skipped && sd.mems.iter().all(|m| m.is_empty()) {
        return MateResult { repeat_skipped: true, n, ..Default::default() };
    }
    // new microexons (exact, strict, see me_strict) are their own tier: taken only when the read has no other
    // exact explanation and no clean one-mismatch one (one mismatch is far likelier than a new canonical exon
    // that fits by chance inside an intron), before clipped tolerant explanations
    let is_me = |e: &Expl| novel_me(an, e.gene, &e.blocks, cfg.max_me);
    let mut me: Vec<Expl> = vec![];
    if nn == 0 {
        let mut r0 = enumerate(r, an, mo, cfg, &s, &sd, false, None, false);
        let plain;
        (me, plain) = std::mem::take(&mut r0.expl).into_iter().partition(is_me);
        r0.expl = plain;
        let chains = !r0.expl.is_empty() && r0.expl.iter().all(|e| weak_blocks(e) > 0);
        if chains && cfg.tol && !r0.overflow {
            // only fragment chains: let the tolerant tier compete; both sets are kept and pairing
            // scores each weak block like a mismatch
            let t = enumerate(r, an, mo, cfg, &s, &sd, true, None, false);
            if t.expl.is_empty() {
                return MateResult { n, ..r0 };
            }
            let mut expl = r0.expl;
            expl.extend(t.expl);
            expl.sort();
            expl.dedup();
            let overflow = t.overflow | cap_expl(an, &mut expl, cfg.max_expl);
            return MateResult { expl, overflow, repeat_skipped: r0.repeat_skipped, tier: true, n, ..Default::default() };
        }
        if !r0.expl.is_empty() || r0.overflow {
            return MateResult { n, ..r0 };
        }
    }
    // one more pass for the rest: the tolerant tier and, on its paths that are still exact, the microexon
    // tier's lookups of exons shorter than the motif key (one enumeration instead of three)
    let mut t = enumerate(r, an, mo, cfg, &s, &sd, cfg.tol, npos, true);
    // a window's length or more is left open: exact stretches may lie between the seeded windows (a junction and a variant in a 75 nt
    // read leave 32-38 nt), so once more from every window. Only these reads pay for it
    if cfg.tol && !t.overflow && t.expl.iter().all(|e| open(&e.blocks, s.len()) >= W) {
        sd = seed(r, cfg, &s, true);
        t = enumerate(r, an, mo, cfg, &s, &sd, cfg.tol, npos, true);
    }
    let (m1, tol): (Vec<Expl>, Vec<Expl>) = std::mem::take(&mut t.expl).into_iter().partition(is_me);
    me.extend(m1);
    me.sort();
    me.dedup();
    let clean = tol.iter().any(|e| e.mm.is_some() as u8 + e.xmm == 1 && whole(&e.blocks, s.len()) && !has_indel(&e.blocks));
    if !me.is_empty() && !clean {
        return MateResult { expl: me, n, ..t };
    }
    t.expl = tol;
    if t.expl.is_empty() && !t.overflow && cfg.tol && cfg.loose {
        let mut expl = loose(r, an, cfg, &s, &sd);
        let mut wide_tier = false;
        if expl.is_empty() {
            let vt = votes(r, s.len(), &sd);
            expl = far(r, an, cfg, &s, &sd, &vt);
            if expl.is_empty() {
                expl = wide(r, an, cfg, &s, &sd, &vt);
                wide_tier = true;
            }
        }
        if !expl.is_empty() {
            return MateResult { expl, tier: true, loose: true, wide: wide_tier, n, ..t };
        }
    }
    MateResult { n, tier: cfg.tol, ..t }
}

/// mapped share (%) of a mate (tolerant and loose tiers) and of a pair (pairing): STAR's 66% is of the
/// pair (outFilterMatchNminOverLread), so one mate may be mostly clipped (a read into the poly(A) tail,
/// Actb in WT_1) when the other maps whole; single mates (single-end, --unpaired) need PAIR_MAP
pub const MATE_MAP: usize = 32;
pub const PAIR_MAP: usize = 66;

/// loose tier: mismatches allowed per mate (STAR: 10 per pair, outFilterMismatchNmax)
pub const LOOSE_MM: usize = 5;
/// loose tier: seed diagonals tried per strand (inside gene loci first, longer seeds first)
const LOOSE_DIAG: usize = 8;
/// loose tier: a splice may lie this far past the end of the best ungapped segment (mismatches just
/// before the junction end the segment early)
const LOOSE_LOOK: usize = 8;

/// Loose tier, for a mate the exact and tolerant tiers leave without explanation: on each seed diagonal
/// the best +1/-2 ungapped segment, continued through annotated introns (at most 3 per side) when that
/// raises the score; >= MATE_MAP% mapped, <= LOOSE_MM mismatches, explanations within 1 of the best score.
/// It reuses the seeds, so a mate without any 32-mer window match costs nothing, and runs only for
/// mates left unmapped (no second pass over all reads). No novel junctions, no microexons.
fn loose(r: &Ref, an: &Annot, cfg: &Cfg, s: &[u8], sd: &Seeds) -> Vec<Expl> {
    let diags = std::array::from_fn(|si| {
        let mut v: Vec<(bool, std::cmp::Reverse<usize>, i64)> =
            sd.mems[si].iter().map(|&((d, rl), (rr, _, _))| (!an.in_locus((d + rl as i64) as u32), std::cmp::Reverse(rr - rl), d)).collect();
        v.sort_unstable();
        v.into_iter().map(|x| x.2).collect()
    });
    loose_diags(r, an, cfg, s, sd, &diags)
}

/// far tier: a candidate diagonal needs this many 16-mers of the mate on it; 16-mers stored at more places than FAR_HITS
/// (repeats; a random 16-mer has ~0.1) cast no vote
const FAR_VOTES: usize = 2;
const FAR_HITS: usize = 64;

/// 16-mer votes of each strand, by diagonal: (diagonal, votes, first and last read position voting)
pub(crate) type Votes = [Vec<(i64, u16, u16, u16)>; 2];

/// every 16-mer of both strands looked up among the index minimizers (those stored at <= FAR_HITS places)
fn votes(r: &Ref, n: usize, sd: &Seeds) -> Votes {
    std::array::from_fn(|si| {
        let fc = &sd.strands[si].0;
        let mut v: Vec<(i64, u16)> = vec![];
        for (i, &c) in fc[..=n - K].iter().enumerate() {
            let h = r.ix.hits(c);
            if h.len() <= FAR_HITS {
                v.extend(h.iter().map(|&g| (g as i64 - i as i64, i as u16)));
            }
        }
        v.sort_unstable();
        v.chunk_by(|a, b| a.0 == b.0).map(|g| (g[0].0, g.len() as u16, g[0].1, g[g.len() - 1].1)).collect()
    })
}

/// Far tier, for a mate the loose tier leaves unexplained because none of its 32-mers is exact (a variant every < 32 nt:
/// HLA and other divergent alleles): the diagonals hit by >= FAR_VOTES 16-mers (two exact stretches, or one of ~24 nt and
/// more) are scored as in the loose tier, with its limits. A random 16-mer hit lands on a given diagonal with odds ~1e-9,
/// so two on one are not chance.
fn far(r: &Ref, an: &Annot, cfg: &Cfg, s: &[u8], sd: &Seeds, vt: &Votes) -> Vec<Expl> {
    let n = s.len() as i64;
    let diags = std::array::from_fn(|si| {
        let mut c: Vec<(std::cmp::Reverse<u16>, bool, i64)> = vt[si]
            .iter()
            .filter(|x| x.1 as usize >= FAR_VOTES)
            .map(|x| (std::cmp::Reverse(x.1), !an.in_locus((x.0 + n / 2).max(0) as u32), x.0))
            .collect();
        c.sort_unstable();
        c.into_iter().map(|x| x.2).collect()
    });
    loose_diags(r, an, cfg, s, sd, &diags)
}

/// wide tier: longest indel joining two voted diagonals, and mismatches allowed per mate. STAR allows 10 per pair
/// (outFilterMismatchNmax), so pairing holds a pair with a loose or wide mate to WIDE_MM in total
pub const WIDE_GAP: i64 = MAX_INS as i64;
pub const WIDE_MM: usize = 2 * LOOSE_MM;

/// Wide tier, last, for a mate no other tier explains (a divergent allele with more than LOOSE_MM variants in a mate, or an
/// indel among them): on the voted diagonals ungapped with up to WIDE_MM mismatches, and on two voted diagonals at most
/// WIDE_GAP apart (the left one voted by read positions before the right one's) the best pair of local segments joined by
/// the indel, kept when it scores more than either segment alone; then through annotated introns as the loose tier.
fn wide(r: &Ref, an: &Annot, cfg: &Cfg, s: &[u8], sd: &Seeds, vt: &Votes) -> Vec<Expl> {
    let n = s.len();
    let min_map = (n * MATE_MAP).div_ceil(100);
    let mut out: Vec<(i32, Expl)> = vec![];
    let mut gs: Vec<u32> = vec![];
    for (si, (rc, q)) in [(false, s), (true, &sd.rcs[..])].into_iter().enumerate() {
        let v = &vt[si];
        let mut c: Vec<(u16, i64, i64)> = vec![];
        for (i, x) in v.iter().enumerate() {
            c.push((x.1, x.0, x.0));
            for y in v[i + 1..].iter().take_while(|y| y.0 - x.0 <= WIDE_GAP) {
                if x.2 < y.3 {
                    c.push((x.1 + y.1, x.0, y.0));
                }
                if y.2 < x.3 {
                    c.push((x.1 + y.1, y.0, x.0));
                }
            }
        }
        c.retain(|x| x.0 as usize >= FAR_VOTES);
        c.sort_unstable_by_key(|x| (std::cmp::Reverse(x.0), x.1, x.2));
        for &(_, d1, d2) in c.iter().take(LOOSE_DIAG) {
            let Some((e, mapped, mm)) = wide_on(r.ix, an, q, rc, d1, d2, &mut gs) else { continue };
            if mapped < min_map || mm > WIDE_MM {
                continue;
            }
            out.push((mate_score(an, &e) - 2 * mm as i32, e));
        }
    }
    keep_best(out, cfg)
}

/// wide tier (and mate rescue) on diagonals d1 (left) and d2 (right; d1 == d2: ungapped): the explanation, its aligned bases and
/// mismatches
pub(crate) fn wide_on(ix: &Index, an: &Annot, q: &[u8], rc: bool, d1: i64, d2: i64, gs: &mut Vec<u32>) -> Option<(Expl, usize, usize)> {
    if d1 == d2 {
        return loose_on(ix, an, q, rc, d1, gs);
    }
    let lm = Lm { ix, q, n: q.len() };
    let n = q.len();
    // d2 > d1: a deletion of k genome bases at read position i; d2 < d1: an insertion of k read bases [i, i + k)
    let k = (d2 - d1).unsigned_abs() as usize;
    let ins = if d2 < d1 { k } else { 0 };
    let (l, rt) = (lm.ending(d1), lm.starting(d2));
    let single = l.iter().chain(&rt).map(|x| x.0).max().unwrap_or(0);
    let pen = (2 + 2 * k + ins) as i32;
    let mut top: Option<(i32, usize)> = None;
    for i in END_MIN..=n.saturating_sub(ins + END_MIN) {
        let sc = l[i].0 + rt[i + ins].0;
        if l[i].0 > 0 && rt[i + ins].0 > 0 && top.is_none_or(|t| sc > t.0) {
            top = Some((sc, i));
        }
    }
    let (sc, i) = top?;
    if sc - pen <= single {
        return None;
    }
    let (a, j, z) = (l[i].1, i + ins, rt[i + ins].1);
    let mut b = vec![
        Block { q: a as u16, len: (i - a) as u16, g: (d1 + a as i64) as u32, alts: 1 },
        Block { q: j as u16, len: (z - j) as u16, g: (d2 + j as i64) as u32, alts: 1 },
    ];
    left_align_ix(ix, q, &mut b);
    if b[0].len == 0 {
        return None;
    }
    let mut gene = None;
    for _ in 0..3 {
        if !lm.hop_r(an, &mut b, &mut gene, gs) {
            break;
        }
    }
    for _ in 0..3 {
        if !lm.hop_l(an, &mut b, &mut gene, gs) {
            break;
        }
    }
    let (mapped, mm) = lm.count(&b);
    let jx = b.windows(2).any(|w| is_jx(&w[0], &w[1]));
    Some((Expl { rc, gene: if jx { gene } else { None }, blocks: b, mm: None, xmm: 0 }, mapped, mm))
}

/// explanations within 1 of the best score, canonical, at most max_expl
fn keep_best(out: Vec<(i32, Expl)>, cfg: &Cfg) -> Vec<Expl> {
    let Some(best) = out.iter().map(|x| x.0).max() else { return vec![] };
    let mut v: Vec<Expl> = out.into_iter().filter(|x| x.0 >= best - 1).map(|x| x.1).collect();
    v.sort();
    v.dedup();
    v.truncate(cfg.max_expl);
    v
}

/// the loose scoring on the candidate diagonals of each strand (in order, the first LOOSE_DIAG distinct ones)
fn loose_diags(r: &Ref, an: &Annot, cfg: &Cfg, s: &[u8], sd: &Seeds, diags: &[Vec<i64>; 2]) -> Vec<Expl> {
    let n = s.len();
    let min_map = (n * MATE_MAP).div_ceil(100);
    let mut out: Vec<(i32, Expl)> = vec![];
    let mut gs: Vec<u32> = vec![];
    for (si, (rc, q)) in [(false, s), (true, &sd.rcs[..])].into_iter().enumerate() {
        let mut done: Vec<i64> = vec![];
        for &d in &diags[si] {
            if done.contains(&d) {
                continue;
            }
            if done.len() == LOOSE_DIAG {
                break;
            }
            done.push(d);
            let Some((e, mapped, mm)) = loose_on(r.ix, an, q, rc, d, &mut gs) else { continue };
            if mapped < min_map || mm > LOOSE_MM {
                continue;
            }
            let sc = mate_score(an, &e) - 2 * mm as i32;
            out.push((sc, e));
        }
    }
    keep_best(out, cfg)
}

/// The best +1 / -2 ungapped segment of the oriented read q (`rc`: of the reverse strand; codes 0..3, 4 never matches) on
/// diagonal d, continued through annotated introns (at most 3 per side) while that raises the score: the explanation, its
/// aligned bases and mismatches. The loose tier runs it on seed diagonals, mate rescue on diagonals next to the other mate.
pub(crate) fn loose_on(ix: &Index, an: &Annot, q: &[u8], rc: bool, d: i64, gs: &mut Vec<u32>) -> Option<(Expl, usize, usize)> {
    let lm = Lm { ix, q, n: q.len() };
    let (a, z) = lm.best(d, 0, q.len())?;
    let mut b = vec![Block { q: a as u16, len: (z - a) as u16, g: (d + a as i64) as u32, alts: 1 }];
    let mut gene = None;
    for _ in 0..3 {
        if !lm.hop_r(an, &mut b, &mut gene, gs) {
            break;
        }
    }
    for _ in 0..3 {
        if !lm.hop_l(an, &mut b, &mut gene, gs) {
            break;
        }
    }
    let (mapped, mm) = lm.count(&b);
    Some((Expl { rc, gene: if b.len() > 1 { gene } else { None }, blocks: b, mm: None, xmm: 0 }, mapped, mm))
}

/// ungapped scoring of an oriented read against the genome (loose tier)
struct Lm<'a> {
    ix: &'a Index,
    q: &'a [u8],
    n: usize,
}

impl Lm<'_> {
    /// +1 / -2 of read position i on diagonal d; -1000 outside the contig of the diagonal's middle
    fn sc(&self, d: i64, i: usize, (cs, ce): (i64, i64)) -> i32 {
        let g = d + i as i64;
        if g < cs || g >= ce {
            -1000
        } else if self.q[i] as u32 == self.ix.base(g as usize) {
            1
        } else {
            -2
        }
    }
    fn contig(&self, d: i64, i: usize) -> (i64, i64) {
        let g = (d + i as i64).max(0) as u64;
        let c = &self.ix.meta.contigs[self.ix.locate(g).0];
        (c.start as i64, (c.start + c.len) as i64)
    }
    /// best segment of read [lo, hi) on diagonal d
    fn best(&self, d: i64, lo: usize, hi: usize) -> Option<(usize, usize)> {
        let ct = self.contig(d, (lo + hi) / 2);
        let (mut cur, mut st, mut top) = (0i32, lo, None::<(i32, usize, usize)>);
        for i in lo..hi {
            if cur <= 0 {
                cur = 0;
                st = i;
            }
            cur += self.sc(d, i, ct);
            if cur > 0 && top.is_none_or(|t| cur > t.0) {
                top = Some((cur, st, i + 1));
            }
        }
        top.map(|t| (t.1, t.2))
    }
    /// score of read [lo, hi) on d, and the best (score, end) of read [lo, e) over e in (lo, n]
    fn sum(&self, d: i64, lo: usize, hi: usize) -> i32 {
        let ct = self.contig(d, lo);
        (lo..hi).map(|i| self.sc(d, i, ct)).sum()
    }
    fn prefix(&self, d: i64, lo: usize) -> (i32, usize) {
        let ct = self.contig(d, lo);
        let (mut cur, mut top) = (0i32, (i32::MIN, lo));
        for i in lo..self.n {
            cur += self.sc(d, i, ct);
            if cur > top.0 {
                top = (cur, i + 1);
            }
        }
        top
    }
    fn suffix(&self, d: i64, hi: usize) -> (i32, usize) {
        let ct = self.contig(d, hi.saturating_sub(1));
        let (mut cur, mut top) = (0i32, (i32::MIN, hi));
        for i in (0..hi).rev() {
            cur += self.sc(d, i, ct);
            if cur > top.0 {
                top = (cur, i);
            }
        }
        top
    }
    /// per read position i (0..=n) the best score of a segment of read [st, i) on d (<= 0: none) and st
    fn ending(&self, d: i64) -> Vec<(i32, usize)> {
        let ct = self.contig(d, self.n / 2);
        let mut v = Vec::with_capacity(self.n + 1);
        v.push((0, 0));
        let (mut cur, mut st) = (0i32, 0);
        for i in 0..self.n {
            if cur <= 0 {
                cur = 0;
                st = i;
            }
            cur += self.sc(d, i, ct);
            v.push((cur, st));
        }
        v
    }
    /// per read position j (0..=n) the best score of a segment of read [j, en) on d (<= 0: none) and en
    fn starting(&self, d: i64) -> Vec<(i32, usize)> {
        let ct = self.contig(d, self.n / 2);
        let mut v = vec![(0, self.n); self.n + 1];
        let (mut cur, mut en) = (0i32, self.n);
        for j in (0..self.n).rev() {
            if cur <= 0 {
                cur = 0;
                en = j + 1;
            }
            cur += self.sc(d, j, ct);
            v[j] = (cur, en);
        }
        v
    }
    /// continue the last block through an annotated intron starting near its end, if that scores more
    fn hop_r(&self, an: &Annot, b: &mut Vec<Block>, gene: &mut Option<u32>, gs: &mut Vec<u32>) -> bool {
        let x = b[b.len() - 1];
        let (qa, qz) = (x.q as usize, x.q as usize + x.len as usize);
        if qz + END_MIN > self.n {
            return false;
        }
        let d = x.g as i64 - qa as i64;
        let (lo, hi) = (qa + END_MIN, (qz + LOOSE_LOOK).min(self.n - END_MIN));
        if lo > hi {
            return false;
        }
        let base = self.sum(d, qa, qz);
        let mut top: Option<(i32, usize, u32, usize, u32)> = None;
        an.genes_at((d + qz as i64 - 1) as u32, gs);
        for &gi in gs.iter() {
            if gene.is_some_and(|g| g != gi) {
                continue;
            }
            let st = &an.sites[gi as usize];
            let (e0, e1) = ((d + lo as i64) as u32, (d + hi as i64) as u32);
            for &e in &st.l[st.l.partition_point(|&v| v < e0)..st.l.partition_point(|&v| v <= e1)] {
                let qe = (e as i64 - d) as usize;
                for &a2 in &st.r[st.r.partition_point(|&v| v < e + MIN_INTRON as u32)..] {
                    if !an.is_intron(e, a2) {
                        continue;
                    }
                    let (ps, pe) = self.prefix(a2 as i64 - qe as i64, qe);
                    let sc = self.sum(d, qa, qe) + ps;
                    if pe >= qe + END_MIN && sc > base && top.is_none_or(|t| sc > t.0) {
                        top = Some((sc, qe, a2, pe, gi));
                    }
                }
            }
        }
        let Some((_, qe, a2, pe, gi)) = top else { return false };
        let l = b.len() - 1;
        b[l].len = (qe - qa) as u16;
        b.push(Block { q: qe as u16, len: (pe - qe) as u16, g: a2, alts: 1 });
        *gene = Some(gi);
        true
    }
    /// continue the first block leftwards through an annotated intron ending near its start
    fn hop_l(&self, an: &Annot, b: &mut Vec<Block>, gene: &mut Option<u32>, gs: &mut Vec<u32>) -> bool {
        let x = b[0];
        let (qa, qz) = (x.q as usize, x.q as usize + x.len as usize);
        if qa < END_MIN {
            return false;
        }
        let d = x.g as i64 - qa as i64;
        let (lo, hi) = (qa.saturating_sub(LOOSE_LOOK).max(END_MIN), qz - END_MIN);
        if lo > hi {
            return false;
        }
        let base = self.sum(d, qa, qz);
        let mut top: Option<(i32, usize, u32, usize, u32)> = None;
        an.genes_at((d + qa as i64) as u32, gs);
        for &gi in gs.iter() {
            if gene.is_some_and(|g| g != gi) {
                continue;
            }
            let st = &an.sites[gi as usize];
            let (a0, a1) = ((d + lo as i64) as u32, (d + hi as i64) as u32);
            for &a in &st.r[st.r.partition_point(|&v| v < a0)..st.r.partition_point(|&v| v <= a1)] {
                let qa2 = (a as i64 - d) as usize;
                for &e in &st.l[..st.l.partition_point(|&v| v + MIN_INTRON as u32 <= a)] {
                    if !an.is_intron(e, a) {
                        continue;
                    }
                    let (ps, ps0) = self.suffix(e as i64 - qa2 as i64, qa2);
                    let sc = self.sum(d, qa2, qz) + ps;
                    if ps0 + END_MIN <= qa2 && sc > base && top.is_none_or(|t| sc > t.0) {
                        top = Some((sc, qa2, e, ps0, gi));
                    }
                }
            }
        }
        let Some((_, qa2, e, ps0, gi)) = top else { return false };
        b[0] = Block { q: qa2 as u16, len: (qz - qa2) as u16, g: (d + qa2 as i64) as u32, alts: 1 };
        b.insert(0, Block { q: ps0 as u16, len: (qa2 - ps0) as u16, g: e - (qa2 - ps0) as u32, alts: 1 });
        *gene = Some(gi);
        true
    }
    /// mapped bases and mismatches of an explanation
    fn count(&self, b: &[Block]) -> (usize, usize) {
        let mm = b.iter().map(|x| (0..x.len as usize).filter(|&k| self.q[x.q as usize + k] as u32 != self.ix.base(x.g as usize + k)).count()).sum();
        (b.iter().map(|x| x.len as usize).sum(), mm)
    }
}

/// MEMs of one strand, sorted by (diagonal, exact left end): (exact right end, latest window start, earliest window end)
pub(crate) type Mems = Vec<((i64, usize), (usize, usize, usize))>;

/// Anchored exact blocks of both strands of an encoded read.
pub(crate) struct Seeds {
    pub(crate) rcs: Vec<u8>,
    pub(crate) strands: [(Vec<u32>, Vec<u32>); 2],
    pub(crate) mems: [Mems; 2],
    pub(crate) repeat_skipped: bool,
}

/// Read position of the minimizer of the window at w: leftmost least key among the 16-mers w..=w+16.
#[inline]
fn minimizer(keys: &[u64], w: usize) -> usize {
    (w..=w + K).fold(w, |m, q| if keys[q] < keys[m] { q } else { m })
}

/// Appends the positions g of the valid genome 32-mers equal to the window w of s, ascending, from the
/// list h of its minimizer (at read position m); stops once more than max are found.
#[inline]
fn win_hits(r: &Ref, s: &[u8], w: usize, m: usize, h: &[u32], max: usize, out: &mut Vec<u32>) {
    // an equal genome 32-mer has its minimizer at the same offset
    let o = (m - w) as u32;
    let rw = pack(&s[w..w + W]);
    for (i, &x) in h.iter().enumerate() {
        // each candidate is a random place of the genome
        if let Some(&y) = h.get(i + 24) {
            r.ix.prefetch_word(y as usize);
        }
        if x >= o {
            let g = x - o;
            if r.ix.word(g as usize) == rw && r.fwd_limit(g) >= g + W as u32 {
                out.push(g);
                if out.len() > max {
                    return;
                }
            }
        }
    }
}

/// For every 32-mer of s (codes 0..3): its offset and the positions of the equal valid genome 32-mers.
pub fn find32(r: &Ref, s: &[u8]) -> Vec<(usize, Vec<u32>)> {
    if s.len() < W {
        return vec![];
    }
    let (fc, _) = codes(s);
    let keys: Vec<u64> = fc[..=s.len() - K].iter().map(|&c| r.ix.key(c)).collect();
    (0..=s.len() - W)
        .map(|w| {
            let m = minimizer(&keys, w);
            let mut v = vec![];
            win_hits(r, s, w, m, r.ix.hits(fc[m]), usize::MAX - 1, &mut v);
            (w, v)
        })
        .collect()
}

/// The exact blocks of the read holding a 32-mer of it found in the index: from every STRIDE-th window (any exact stretch of
/// >= W + STRIDE - 1 bases), with `dense` from every window (any stretch of >= W).
pub(crate) fn seed(r: &Ref, cfg: &Cfg, s: &[u8], dense: bool) -> Seeds {
    let t_seed = std::time::Instant::now();
    let rcs: Vec<u8> = s.iter().rev().map(|&b| 3 - b).collect();
    let n = s.len();
    let mut wins: Vec<usize> = (0..=n - W).step_by(if dense { 1 } else { STRIDE }).collect();
    if *wins.last().unwrap() != n - W {
        wins.push(n - W);
    }
    let strands: [(Vec<u32>, Vec<u32>); 2] = [s, &rcs[..]].map(codes);
    // per window of both strands: the read position of its minimizer and that 16-mer's list; all
    // index loads are started before any is used, so their memory latencies overlap
    let ms: Vec<usize> = strands
        .iter()
        .flat_map(|(fc, _)| {
            let keys: Vec<u64> = fc[..=n - K].iter().map(|&c| r.ix.key(c)).collect();
            wins.iter().map(move |&w| minimizer(&keys, w)).collect::<Vec<_>>()
        })
        .collect();
    let code = |i: usize, m: usize| strands[i / wins.len()].0[m];
    for (i, &m) in ms.iter().enumerate() {
        r.ix.prefetch_off(code(i, m));
    }
    for (i, &m) in ms.iter().enumerate() {
        r.ix.prefetch_bits(code(i, m));
    }
    let mhits: Vec<(usize, &[u32])> = ms
        .iter()
        .enumerate()
        .map(|(i, &m)| {
            let h = r.ix.hits(code(i, m));
            Index::prefetch_hits(h);
            (m, h)
        })
        .collect();
    for (i, &(m, h)) in mhits.iter().enumerate() {
        let o = (m - wins[i % wins.len()]) as u32;
        for &x in h.iter().take(4).filter(|&&x| x >= o) {
            r.ix.prefetch_word((x - o) as usize);
        }
    }
    let mut repeat_skipped = false;
    let mut out: [Mems; 2] = Default::default();
    let mut hits: Vec<u32> = vec![];
    for (si, s) in [s, &rcs[..]].into_iter().enumerate() {
        let mems = &mut out[si];
        // the blocks a later window may still lie in, by diagonal: (diagonal, right end, index in mems). A window's hits ascend,
        // so do their diagonals, and the two lists are merged (a repeat read has up to max_hits hits in every window)
        let (mut act, mut next): (Vec<(i64, usize, u32)>, Vec<(i64, usize, u32)>) = (vec![], vec![]);
        for (wi, &w) in wins.iter().enumerate() {
            hits.clear();
            let fc = &strands[si].0;
            let (m, h) = mhits[si * wins.len() + wi];
            // repeat guard
            if r.ix.count(fc[w]).min(r.ix.count(fc[w + K])) as usize > 64 * cfg.max_hits {
                repeat_skipped = true;
                continue;
            }
            // windows of repeat families: their result is kept for the reads that follow (each
            // candidate costs a random genome load)
            let costly = h.len() * 16 >= crate::wmemo::COST_MIN;
            let key = ((fc[w] as u64) << 32) | fc[w + K] as u64;
            match if costly { r.wmemo.get(key) } else { None } {
                Some(Hits::Over) => {
                    repeat_skipped = true;
                    continue;
                }
                Some(Hits::List(v)) => hits.extend_from_slice(&v),
                None => {
                    win_hits(r, s, w, m, h, cfg.max_hits, &mut hits);
                    if costly {
                        r.wmemo.put(key, if hits.len() > cfg.max_hits { Hits::Over } else { Hits::List(hits.as_slice().into()) });
                    }
                }
            }
            if hits.len() > cfg.max_hits {
                repeat_skipped = true;
                continue;
            }
            debug_assert!(hits.is_sorted());
            next.clear();
            let mut old = act.iter().copied().peekable();
            for &h in &hits {
                let d = h as i64 - w as i64;
                while let Some(x) = old.next_if(|x| x.0 < d) {
                    next.push(x);
                }
                // a block already found on this diagonal covering the window (it holds an earlier one, so it starts before it):
                // only widen its window range
                match old.next_if(|x| x.0 == d) {
                    Some(x) if w + W <= x.1 => {
                        let e = &mut mems[x.2 as usize].1;
                        e.1 = e.1.max(w);
                        e.2 = e.2.min(w + W);
                        next.push(x);
                    }
                    _ => {
                        let rl = w - r.bwd(s, w, h);
                        let rr = w + W + r.fwd(s, w + W, h + W as u32);
                        next.push((d, rr, mems.len() as u32));
                        mems.push(((d, rl), (rr, w, w + W)));
                    }
                }
            }
            next.extend(old);
            // later windows end past this one
            next.retain(|x| x.1 > w + W);
            std::mem::swap(&mut act, &mut next);
        }
        // a block is found once (the maximal exact block holding a window), so the keys are distinct
        // (each window's new ones ascend: a sort that merges runs)
        mems.sort_by_key(|x| x.0);
    }
    T_SEED.fetch_add(t_seed.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    Seeds { rcs, strands, mems: out, repeat_skipped }
}

/// `npos`: the read's one N (forward coordinate), which matches any base.
#[allow(clippy::too_many_arguments)]
pub(crate) fn enumerate(r: &Ref, an: &Annot, mo: &Motif, cfg: &Cfg, s: &[u8], sd: &Seeds, tier: bool, npos: Option<usize>, short: bool) -> MateResult {
    let t_enum = std::time::Instant::now();
    let mut res = MateResult { repeat_skipped: sd.repeat_skipped, ..Default::default() };
    let mut all: Vec<Expl> = vec![];
    // (rc, blocks, mismatch) -> smallest gene id seen for it
    let mut seen: std::collections::BTreeMap<(bool, Vec<Block>, Option<u16>), Option<u32>> = Default::default();
    // those with inserted bases at a junction apart, under a cap of their own: exons with tandem repeats give many, all worse
    // than what the read has without them, and in `seen` they would use up its cap
    let mut seen_ins = seen.clone();
    let rcs = &sd.rcs;
    let n = s.len();
    let min_map = (n * MATE_MAP).div_ceil(100);
    let mut lim = cfg.max_expl;
    // reach[a]: how far (forward read coordinates) an exact block of either strand that starts at or before a goes
    let on_read = |si: usize, a: usize, z: usize| if si == 0 { (a, z) } else { (n - z, n - a) };
    let mut reach = vec![0usize; n + 1];
    for (si, m) in sd.mems.iter().enumerate() {
        for &((_, rl), (rr, _, _)) in m {
            let (a, z) = on_read(si, rl, rr);
            reach[a] = reach[a].max(z);
        }
    }
    for a in 1..=n {
        reach[a] = reach[a].max(reach[a - 1]);
    }
    for (si, (is_rc, s)) in [(false, s), (true, &rcs[..])].into_iter().enumerate() {
        let (fc, bc) = &sd.strands[si];
        let mems = &sd.mems[si];
        let nq = npos.map(|p| if is_rc { n - 1 - p } else { p });
        let full = mems.iter().filter(|(k, v)| k.1 == 0 && v.0 == n).count();
        let capped = seen.len() + full > lim;
        if capped {
            // more contiguous exact placements than the cap (processed pseudogenes, repeats): all kept
            // without extension, and only partial blocks inside gene loci are extended, as a spliced
            // placement through an annotated intron outscores them all (Gapdh: its spliced mates were
            // lost behind 32+ exact pseudogene copies, STAR maps them to the gene)
            res.overflow = true;
            for &((d, _), _) in mems.iter().filter(|(k, v)| k.1 == 0 && v.0 == n) {
                let blocks = vec![Block { q: 0, len: n as u16, g: d as u32, alts: 1 }];
                seen.entry((is_rc, blocks, None)).or_insert(None);
            }
            lim = seen.len() + cfg.max_expl;
        }
        // best candidates first, so that the cap drops the worst: blocks inside gene loci (only they can
        // splice, an annotated intron outscores any contiguous copy), then longer blocks. In genome order
        // the cap was reached on pseudogene copies of the first contigs (Gapdh's own placement on chr6
        // never enumerated).
        // Exact tier: `stuck` settles most blocks before that. One that ends inside the read needs a junction there; one side of
        // it (or of a whole placement) where nothing leads on is that end of the read alone.
        let mut cx = Ctx { r, an, mo, cfg, s, fc, bc, work: 0, overflow: false, gbuf: vec![], ubufs: vec![], kbufs: vec![], tbufs: vec![], tier, maxclip: n - min_map, mems, short };
        let mut order: Vec<(bool, std::cmp::Reverse<usize>, usize, [bool; 2])> = vec![];
        for (i, &((d, rl), (rr, max_start, min_end))) in mems.iter().enumerate() {
            let outside = !an.in_locus((d + rl as i64) as u32);
            if capped && ((rl == 0 && rr == n) || outside) {
                continue;
            }
            // a block inside a longer one of another place: this copy has a mismatch where that one has none. Where it does better
            // the read has a block of it that reaches past the longer one, and it is enumerated from there. Not next to an annotated
            // site: the exon beyond it may hold too few bases of the read for a block of its own (a processed pseudogene holds both)
            let (a, z) = on_read(si, rl, rr);
            if (reach[a] > z || (a > 0 && reach[a - 1] >= z)) && !an.site_in(d.max(0) as u32, (d + n as i64) as u32) {
                continue;
            }
            let mut ends = [false; 2];
            if !tier {
                ends[0] = cx.stuck(d, rl.max(1), max_start, false);
                if ends[0] && rl > 0 {
                    continue;
                }
                ends[1] = cx.stuck(d, min_end, rr.min(n - 1), true);
                if ends[1] && rr < n {
                    continue;
                }
            }
            order.push((outside, std::cmp::Reverse(rr - rl), i, ends));
        }
        order.sort_unstable();
        for &(_, _, i, ends) in &order {
            let ((d, rl), (rr, max_start, min_end)) = mems[i];
            if seen.len() > lim {
                res.overflow = true;
                break;
            }
            if ends == [true; 2] {
                // the whole read here, and nothing else through this block
                seen.entry((is_rc, vec![Block { q: 0, len: n as u16, g: d as u32, alts: 1 }], None)).or_insert(None);
                res.overflow |= seen.len() > lim;
                continue;
            }
            (cx.work, cx.overflow) = (0, false);
            // one-mismatch reach of the anchored block itself (tolerant tier)
            let (rl1, rr1) = if tier {
                let (gs, ge) = ((d + rl as i64) as u32, (d + rr as i64) as u32);
                let rl1 = if rl > 0 && gs > r.bwd_limit(ge) { rl - 1 - r.bwd(s, rl - 1, gs - 1) } else { rl };
                let rr1 = if rr < n && ge < r.fwd_limit(gs) { rr + 1 + r.fwd(s, rr + 1, ge + 1) } else { rr };
                (rl1, rr1)
            } else {
                (rl, rr)
            };
            let b = tier as u8;
            // an explanation needs both sides: first the one that ends inside the read, which must find a junction, and the
            // other only when it did (of a repeat's hundreds of blocks nearly all end there)
            let end = |q: usize| vec![Part { q, blocks: vec![], gene: None, mm: None }];
            let (ls, rs);
            if ends[0] {
                (ls, rs) = (end(0), cx.right(d, rr, rr1, max_start, min_end, None, 0, b));
            } else if ends[1] {
                (ls, rs) = (cx.left(d, rl, rl1, min_end, max_start, None, 0, b), end(n));
            } else if rl == 0 && rr < n {
                rs = cx.right(d, rr, rr1, max_start, min_end, None, 0, b);
                ls = if rs.is_empty() { vec![] } else { cx.left(d, rl, rl1, min_end, max_start, None, 0, b) };
            } else {
                ls = cx.left(d, rl, rl1, min_end, max_start, None, 0, b);
                rs = if ls.is_empty() { vec![] } else { cx.right(d, rr, rr1, max_start, min_end, None, 0, b) };
            }
            res.overflow |= cx.overflow;
            'outer: for l in &ls {
                for rp in &rs {
                    if l.q >= rp.q || (l.mm.is_some() && rp.mm.is_some()) {
                        continue;
                    }
                    let gene = match (l.gene, rp.gene) {
                        (Some(a), Some(b)) if a != b => continue,
                        (a, b) => a.or(b),
                    };
                    let mut blocks = l.blocks.clone();
                    blocks.push(Block { q: l.q as u16, len: (rp.q - l.q) as u16, g: (d + l.q as i64) as u32, alts: 1 });
                    blocks.extend(rp.blocks.iter().copied());
                    let mut mm = l.mm.or(rp.mm);
                    if tier && cfg.indel {
                        mm = left_align(r, s, &mut blocks).or(mm);
                    }
                    if mm.is_some() && mm.map(usize::from) == nq {
                        mm = None;
                    }
                    clip_short_ends(&mut blocks);
                    let g = if blocks.len() == 1 { None } else { gene };
                    if short_end(an, g, &blocks) || short_chain(&blocks) || absorbed_block(r, an, g, &blocks, cfg.max_me, s, nq) {
                        continue;
                    }
                    // a new microexon only from the exact tier and only under its strict conditions
                    if novel_me(an, g, &blocks, cfg.max_me) && (mm.is_some() || (tier && !short) || !me_strict(r, an, cfg, s, g, &blocks, n)) {
                        continue;
                    }
                    if tier && jx_ins(&blocks) {
                        if seen_ins.len() <= cfg.max_expl {
                            let slot = seen_ins.entry((is_rc, blocks, mm)).or_insert(g);
                            *slot = (*slot).min(g);
                        }
                        continue;
                    }
                    let slot = seen.entry((is_rc, blocks, mm)).or_insert(g);
                    if g < *slot {
                        *slot = g;
                    }
                    if seen.len() > lim {
                        res.overflow = true;
                        break 'outer;
                    }
                }
            }
        }
    }
    let ins_full = seen_ins.len() > cfg.max_expl;
    all.extend(seen.into_iter().chain(seen_ins).map(|((rc, blocks, mm), gene)| {
        Expl { rc, blocks, gene, mm, xmm: 0 }
    }));
    if tier {
        // the fused pass's microexons (exact) are a tier of their own, outside the penalty selection
        let me: Vec<Expl> = if short {
            let (m, rest): (Vec<Expl>, Vec<Expl>) = std::mem::take(&mut all).into_iter().partition(|e| novel_me(an, e.gene, &e.blocks, cfg.max_me));
            all = rest;
            m
        } else {
            vec![]
        };
        let span = |e: &Expl| {
            let l = e.blocks[e.blocks.len() - 1];
            (e.blocks[0].q as usize, l.q as usize + l.len as usize)
        };
        let pen = |e: &Expl| {
            let (a, z) = span(e);
            let edit = if has_indel(&e.blocks) { indel_pen(&e.blocks) } else { 2 * e.mm.is_some() as usize };
            edit + a + (n - z)
        };
        all.retain(|e| {
            let (a, z) = span(e);
            z - a >= min_map
        });
        if let Some(best) = all.iter().map(pen).min() {
            all.retain(|e| pen(e) <= best + 1);
        }
        res.overflow |= ins_full && all.iter().any(|e| jx_ins(&e.blocks));
        for e in &mut all {
            extend_ends(r, if e.rc { &rcs[..] } else { s }, e);
        }
        all.extend(me);
        all.sort();
        all.dedup();
    }
    res.overflow |= cap_expl(an, &mut all, cfg.max_expl);
    res.expl = all;
    T_ENUM.fetch_add(t_enum.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    res
}

/// STAR's genomic-length penalty: min(0, ceil(-0.25 * log2(span) - 0.5))
pub fn span_pen(l: u32) -> i32 {
    (((l.max(1) as f64).log2() * -0.25 - 0.5).ceil() as i32).min(0)
}

/// Score of one mate's explanation as pairing scores its alignment (aligned bases, -2 per mismatch,
/// weak block and indel penalty, +2 per annotated intron, span penalty), before the reference check.
pub fn mate_score(an: &Annot, e: &Expl) -> i32 {
    let b = &e.blocks;
    let l = b[b.len() - 1];
    let aligned: i32 = b.iter().map(|x| x.len as i32).sum();
    let ann = b.windows(2).filter(|w| is_jx(&w[0], &w[1]) && an.is_intron(w[0].g + w[0].len as u32, w[1].g)).count() as i32;
    aligned - 2 * (e.mm.is_some() as i32 + e.xmm as i32 + weak_blocks(e) as i32) - indel_pen(b) as i32 + 2 * ann + span_pen(l.g + l.len as u32 - b[0].g)
}

/// Canonical order; over max, the max best-scoring explanations are kept (ties in canonical order).
/// Returns whether some were dropped.
fn cap_expl(an: &Annot, v: &mut Vec<Expl>, max: usize) -> bool {
    v.sort();
    if v.len() <= max {
        return false;
    }
    v.sort_by_cached_key(|e| std::cmp::Reverse(mate_score(an, e)));
    v.truncate(max);
    v.sort();
    true
}

/// minimum length of a block next to a microexon for it to count as evidence (and of the neighbour
/// of a short internal block for the explanation not to be a fragment chain)
pub const ANCHOR: usize = 12;

/// minimum terminal block (first or last) next to any junction, annotated ones included (STAR's
/// alignSJDBoverhangMin): a 1-2 nt tail fits the start of the next annotated exon by chance (1/4, 1/16),
/// and the annotated-intron bonus of the score then beat the tail running on into the intron (WT_1 of
/// mm_AG_24M: 3.5k annotated junctions, 82k reads, held up only by 1-2 nt ends; none of them in STAR).
/// Such a tail is clipped, not the explanation dropped: dropping it left reads of genes with processed
/// pseudogenes (Rpl37a) only the contiguous pseudogene copy, and their pairs unmapped.
pub const END_MIN: usize = 3;

/// Expected number of chance placements of a k-nt block between two exons `span` bases apart: positions
/// with both splice motifs (1/16 each) whose k bases match (4^-k). A k-nt block between two exons reads
/// the same as a k-nt insertion at their junction, so for one read a short block in a long intron is
/// weak evidence. Reported per locus in me.tsv, not used as a filter: chance placements scatter over
/// reads, a real microexon repeats; a per-read cut would drop real 3-6 nt microexons of long introns.
pub fn me_chance(k: usize, span: u32) -> f64 {
    span as f64 / 256.0 * 0.25f64.powi(k as i32)
}

/// An internal block <= max_me with a novel end (between two junctions) that its neighbours absorb
/// (`absorbed`): the explanation is dropped; a single junction or the tolerant tier explains the read.
fn absorbed_block(r: &Ref, an: &Annot, gene: Option<u32>, b: &[Block], max_me: usize, s: &[u8], nq: Option<usize>) -> bool {
    let Some(gi) = gene else { return false };
    (1..b.len().saturating_sub(1)).any(|i| {
        let (p, x, nx) = (&b[i - 1], &b[i], &b[i + 1]);
        (x.len as usize) <= max_me
            && is_jx(p, x)
            && is_jx(x, nx)
            && (!an.is_r(gi, x.g) || !an.is_l(gi, x.g + x.len as u32))
            && absorbed(r, s, nq, p, x, nx)
    })
}

/// The read's bases of x continue p to the right (j of them) and nx to the left (the other k - j): the
/// read is one junction from p + j to nx - (k - j), a shifted splice site (NAGNAG-like), not a k-nt exon.
/// One junction is the simpler explanation; WT_1 (mm_AG_24M) had Ehd2 4 nt (10 mates) of this kind.
/// Read bases, not the genome under x: a tolerant mismatch or the N (`nq`, any base) may sit in x
/// (Inmt 3 nt: the N read as A fitted 44 nt downstream, the next base was C).
fn absorbed(r: &Ref, s: &[u8], nq: Option<usize>, p: &Block, x: &Block, nx: &Block) -> bool {
    let (k, q, pe) = (x.len as usize, x.q as usize, p.g + p.len as u32);
    let m = |i: usize, g: u32| Some(i) == nq || s[i] == r.ix.base(g as usize) as u8;
    let a = (0..k).take_while(|&i| m(q + i, pe + i as u32)).count();
    a + (0..k - a).take_while(|&i| m(q + k - 1 - i, nx.g - 1 - i as u32)).count() >= k
}

/// Clip terminal blocks shorter than END_MIN next to a junction (their bases become clipped ends).
fn clip_short_ends(b: &mut Vec<Block>) {
    while b.len() > 1 && (b[0].len as usize) < END_MIN && is_jx(&b[0], &b[1]) {
        b.remove(0);
    }
    while b.len() > 1 && (b[b.len() - 1].len as usize) < END_MIN && is_jx(&b[b.len() - 2], &b[b.len() - 1]) {
        b.pop();
    }
}

/// A terminal block shorter than ANCHOR next to a junction with an unannotated end (a novel donor or
/// acceptor of gene gi). Such a tail fits some motif position of the gene by
/// chance: a k-nt tail matches about one in 4^k of the thousands of acceptors / donors of a gene,
/// so a sequencing error, a variant or an unannotated end near the read end turned into a novel
/// junction (GSE275835: 1.2 M junctions in the BAMs that were in no SJ.out.tab, 54% single-read,
/// read ends at <= 2 positions, 89% kept one real end). The read is clipped there in the tolerant tier
/// instead, as STAR soft-clips short overhangs. Junctions between annotated sites (annotated introns
/// and new combinations of annotated sites) keep tails from END_MIN on (shorter ones: clip_short_ends).
pub fn short_end(an: &Annot, gene: Option<u32>, b: &[Block]) -> bool {
    let n = b.len();
    let Some(gi) = gene else { return false };
    if n < 2 {
        return false;
    }
    let novel = |x: &Block, y: &Block| is_jx(x, y) && (!an.is_l(gi, x.g + x.len as u32) || !an.is_r(gi, y.g));
    ((b[0].len as usize) < ANCHOR && novel(&b[0], &b[1])) || ((b[n - 1].len as usize) < ANCHOR && novel(&b[n - 2], &b[n - 1]))
}

/// STAR's end extension for the tolerant tier's clipped ends: each clipped end is extended along the genome
/// (contiguous, no junction) to its best +1 / -1 score, while the mate keeps <= EXT_MM mismatches. A clip
/// that only the one-edit budget forced (a second mismatch, a mismatch next to a junction) becomes aligned
/// bases with their mismatches; a clip over sequence that is not there (adapter, poly(A), an unannotated
/// junction) stays, as its score falls.
fn extend_ends(r: &Ref, s: &[u8], e: &mut Expl) {
    let n = s.len();
    let mut budget = EXT_MM.saturating_sub(e.mm.is_some() as usize);
    // returns (bases, mismatches) of the best extension from read q / genome g in direction dir
    let best = |q: usize, g: u32, len: usize, fwd: bool, budget: usize| {
        let (mut sc, mut top, mut mm, mut top_mm, mut i) = (0i32, (0i32, 0usize), 0usize, 0usize, 0usize);
        while i < len {
            let (qi, gi) = if fwd { (q + i, g + i as u32) } else { (q - 1 - i, g - 1 - i as u32) };
            if s[qi] == r.ix.base(gi as usize) as u8 {
                sc += 1;
            } else {
                mm += 1;
                if mm > budget {
                    break;
                }
                sc -= 1;
            }
            i += 1;
            if sc > top.0 {
                top = (sc, i);
                top_mm = mm;
            }
        }
        (top.1, top_mm)
    };
    let l = *e.blocks.last().unwrap();
    let (q, g) = (l.q as usize + l.len as usize, l.g + l.len as u32);
    if q < n {
        let room = ((r.fwd_limit(l.g) - g) as usize).min(n - q);
        let (k, m) = best(q, g, room, true, budget);
        if k > 0 {
            e.blocks.last_mut().unwrap().len += k as u16;
            e.xmm += m as u8;
            budget -= m;
        }
    }
    let f = e.blocks[0];
    if f.q > 0 {
        let room = ((f.g - r.bwd_limit(f.g)) as usize).min(f.q as usize);
        let (k, m) = best(f.q as usize, f.g, room, false, budget);
        if k > 0 {
            let b = &mut e.blocks[0];
            b.q -= k as u16;
            b.g -= k as u32;
            b.len += k as u16;
            e.xmm += m as u8;
        }
    }
}

/// Bases of the read outside the blocks (its clipped ends).
fn open(b: &[Block], n: usize) -> usize {
    let l = b[b.len() - 1];
    b[0].q as usize + n - (l.q as usize + l.len as usize)
}

/// The blocks cover the whole read (no clipped end).
fn whole(b: &[Block], n: usize) -> bool {
    let l = b[b.len() - 1];
    b[0].q == 0 && l.q as usize + l.len as usize == n
}

/// An internal block of at most max_me nt between two junctions with a site that is not annotated for
/// the gene (any such block outside genes): a new microexon. Annotated microexons are ordinary exons of
/// every tier (mismatches allowed); new ones only come from the microexon tier.
pub fn novel_me(an: &Annot, gene: Option<u32>, b: &[Block], max_me: usize) -> bool {
    (1..b.len().saturating_sub(1)).any(|i| {
        let x = &b[i];
        (x.len as usize) <= max_me
            && is_jx(&b[i - 1], x)
            && is_jx(x, &b[i + 1])
            && gene.is_none_or(|gi| !an.is_r(gi, x.g) || !an.is_l(gi, x.g + x.len as u32))
    })
}

/// The microexon tier's conditions, all of them: the read exact and whole (no mismatch, indel or clip;
/// the caller checks the mismatch); each new microexon with >= ANCHOR read bases on both sides, between
/// an annotated exon end and an annotated exon start of the gene (a new exon inside an annotated intron),
/// and a canonical acceptor AG before it and donor GT after it on the gene's strand; and its bases do not
/// continue the neighbours with one mismatch (`near_absorbed`).
fn me_strict(r: &Ref, an: &Annot, cfg: &Cfg, s: &[u8], gene: Option<u32>, b: &[Block], n: usize) -> bool {
    let Some(gi) = gene else { return false };
    if !whole(b, n) || has_indel(b) {
        return false;
    }
    let plus = an.genes[gi as usize].plus != cfg.decoy;
    (1..b.len() - 1).all(|i| {
        let (p, x, nx) = (&b[i - 1], &b[i], &b[i + 1]);
        let (q, k, e) = (x.q as usize, x.len as usize, x.g + x.len as u32);
        if k > cfg.max_me || !is_jx(p, x) || !is_jx(x, nx) || (an.is_r(gi, x.g) && an.is_l(gi, e)) {
            return true;
        }
        q >= ANCHOR
            && n - q - k >= ANCHOR
            && an.is_l(gi, p.g + p.len as u32)
            && an.is_r(gi, nx.g)
            && r.b(x.g - 2) == 0
            && r.b(x.g - 1) == if plus { 2 } else { 1 }
            && r.b(e) == if plus { 2 } else { 1 }
            && r.b(e + 1) == 3
            && !near_absorbed(r, an, gi, plus, s, p, x, nx)
    })
}

/// `absorbed` with one mismatch: the read's bases of x continue p (the first j) and nx (the rest) with at
/// most one mismatch, and that one junction p + j -> nx - (k - j) is one the aligner takes (each end
/// annotated or with the gene's motif, at least one annotated). The read is then one junction and one
/// mismatch, which the tolerant tier may not find (its mismatch needs E exact bases beside it, here it
/// sits next to the junction). Lrrc39 5 nt, Ndufa9 4 nt (WT_1): STAR aligns those reads with that one
/// mismatch. Without the validity check, 3-4 nt microexons were refused by chance continuations
/// (spike-in: a random 3 nt continues a neighbour with <= 1 mismatch in ~60% of reads).
#[allow(clippy::too_many_arguments)]
fn near_absorbed(r: &Ref, an: &Annot, gi: u32, plus: bool, s: &[u8], p: &Block, x: &Block, nx: &Block) -> bool {
    let (k, q, pe) = (x.len as usize, x.q as usize, p.g + p.len as u32);
    let ne = |i: usize, g: u32| (s[q + i] != r.ix.base(g as usize) as u8) as usize;
    let valid = |j: usize| {
        let (y, a) = (pe + j as u32, nx.g - (k - j) as u32);
        let (ly, ra) = (an.is_l(gi, y), an.is_r(gi, a));
        let dm = r.b(y) == if plus { 2 } else { 1 } && r.b(y + 1) == 3;
        let am = r.b(a - 2) == 0 && r.b(a - 1) == if plus { 2 } else { 1 };
        (ly || ra) && (ly || dm) && (ra || am) && a >= y + MIN_INTRON
    };
    // mismatches of x[..j] continuing p and of x[j..] continuing nx, for every split j
    let right: usize = (0..k).map(|i| ne(i, nx.g - (k - i) as u32)).sum();
    (0..=k)
        .scan((0, right), |(l, r_), j| {
            let v = *l + *r_;
            if j < k {
                *l += ne(j, pe + j as u32);
                *r_ -= ne(j, nx.g - (k - j) as u32);
            }
            Some((j, v))
        })
        .any(|(j, m)| m <= 1 && valid(j))
}

/// A read end made of two or more pieces shorter than ANCHOR joined by junctions (a 1 nt block and a
/// 3 nt tail, both at annotated sites of Eef1a1's many models): a few end bases fit such a chain
/// somewhere by chance, as for `short_end`, annotated or not. The read is clipped or takes a mismatch
/// there in the tolerant tier, as STAR does.
fn short_chain(b: &[Block]) -> bool {
    let n = b.len();
    let short = |x: &Block| (x.len as usize) < ANCHOR;
    n >= 3
        && ((short(&b[0]) && short(&b[1]) && is_jx(&b[0], &b[1]) && is_jx(&b[1], &b[2]))
            || (short(&b[n - 1]) && short(&b[n - 2]) && is_jx(&b[n - 2], &b[n - 1]) && is_jx(&b[n - 3], &b[n - 2])))
}

/// Internal blocks shorter than ANCHOR with a neighbour also shorter than ANCHOR: chains of short
/// pieces stitched through motif positions, which can "explain" almost any unmatched stretch.
pub fn weak_blocks(e: &Expl) -> usize {
    let b = &e.blocks;
    (1..b.len().saturating_sub(1))
        .filter(|&i| is_jx(&b[i - 1], &b[i]) && is_jx(&b[i], &b[i + 1]))
        .filter(|&i| (b[i].len as usize) < ANCHOR && ((b[i - 1].len as usize) < ANCHOR || (b[i + 1].len as usize) < ANCHOR))
        .count()
}
