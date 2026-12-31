//! Mate pairing and BAM records, following STAR's conventions where the two meet.
//!
//! - Alignment of one mate = one explanation (blocks + N gaps, clipped ends as S).
//! - Score (STAR-like): aligned bases - 2 per mismatch against the reference + 2 per annotated
//!   intron + genomic-length penalty min(0, ceil(-0.25 * log2(span) - 0.5)).
//! - Proper pair: same contig, opposite strands, the forward mate neither starts after nor ends after
//!   the reverse mate (ends taken with their soft-clipped bases), span <= MAX_SPAN, both mates cover
//!   exactly the same bases where both align, and together >= PAIR_MAP% of the two mates are aligned
//!   (STAR's 66% is of the pair: one mate may be mostly clipped); an inner end that breaks this by fewer
//!   than END_MIN bases is soft-clipped instead (a 1-2 nt tail past the other mate's splice is chance).
//!   Proper pairs are used whenever one exists. A single mate (or single-end read) needs PAIR_MAP% alone.
//! - Mate rescue: a mate without a proper partner (no explanation, none pairing, or only clipped pairs) is looked for next to each alignment of the other
//!   mate (opposite strand, within RESCUE_WIN downstream of a forward mate / upstream of a reverse
//!   one): best +1/-2 local segment, or two joined by an indel (`wide_on`), continued through annotated introns, covering >= 66%
//!   of the mate, the pair with <= WIDE_MM mismatches (STAR's outFilterMismatchNmax), unique within the window. Rescued alignments carry rs:A:Y.
//! - Per locus (same contig and strand, overlapping span) only the best alignment is kept (ties:
//!   fewer novel introns, fewer blocks, genome order); loci within 1 of the best score are reported.
//!   NH = number of loci; more than max_multi loci -> unmapped (uT:A:3), as STAR.
//! - MAPQ: 255 unique, 3 for 2 loci, 1 for 3-4, 0 otherwise.
//! - A pair without a proper pair is unmapped (uT:A:1, not counted), as STAR (whose pair must cover
//!   66% of both mates); with `unpaired`, its mates are written as single alignments (no 0x2 flag)
//!   and a lone mapped mate is counted; unmapped mates are written too (placed at the mapped mate, or unplaced).
//! - Tags (all by default; `minimal` keeps NH HI AS nM XS): NM MD jM jI (STAR layout), and
//!   ml mate label, me shared microexons, ty explanation type of this alignment, tl tier
//!   (e exact, m mismatch, c clipped, b both), gn gene id, nl distinct loci and ne explanations of
//!   the mate, pt pairing (P proper, S other mate unmapped, D discordant), pa:A:Y capped result,
//!   sv learnt variant bases used, rs:A:Y rescued, wb weak blocks (fragment chain), uT unmapped reason.
//! - Score: each weak block (map::weak_blocks) costs 2, like a mismatch.
//! - Single-end reads (records_se): no pairing flags (0x1 / 0x2 / 0x8 / 0x20 / 0x40 / 0x80), no
//!   mate fields, no rescue; loci and scores as a lone mate; pt:A:U.
//! - Single-end reads (records_se): no pairing flags (0x1 / 0x2 / 0x8 / 0x20 / 0x40 / 0x80), no
//!   mate fields, no rescue; loci and scores as a lone mate; pt:A:U.

use crate::Index;
use crate::bam::{self, OP_D, OP_I, OP_M, OP_N, OP_S, Rec};
use crate::loci::Annot;
use crate::search::{Expl, MateResult, is_jx, span_pen};
use crate::count::{Hit, PairSum};

pub const MAX_SPAN: u32 = 589_824;
pub const RESCUE_WIN: u32 = 1000;

pub struct Ctx<'a> {
    pub ix: &'a Index,
    pub an: &'a Annot,
    pub max_multi: usize,
    pub max_me: usize,
    /// learnt / supplied sample variants (position -> accepted read bases)
    pub var: &'a he_hash::AHashMap<u32, u8>,
    pub minimal: bool,
    /// write mates without a proper partner as single alignments; false: the pair is unmapped (uT:A:1)
    pub unpaired: bool,
}

pub struct MateIn<'a> {
    pub seq: &'a [u8],
    pub qual: &'a [u8],
    pub m: &'a MateResult,
    pub label: &'a str,
    pub sh: &'a str,
}

struct Aln {
    rc: bool,
    ci: usize,
    /// global coordinates
    start: u32,
    end: u32,
    blocks: Vec<(u32, u32)>,
    gene: Option<u32>,
    ann: i32,
    novel: i32,
    /// STAR-like base score: aligned bases - 2 * mismatches (against the reference)
    n: i32,
    /// mismatches against the reference (N included) and without N (STAR nM)
    nm: i32,
    nm_non: i32,
    clip: (u32, u32),
    md: String,
    sv: i32,
    ty: &'static str,
    rescued: bool,
    loose: bool,
    /// weak blocks (fragment chain pieces), scored like mismatches
    weak: i32,
    /// self-check: more mismatches against the genome (variants excluded) than the explanation allows
    bad: bool,
    /// the explanation it was made from (pairing may clip its inner end)
    src: Expl,
}

fn aln_of(c: &Ctx, e: &Expl, mate: &MateIn, rescued: bool, loose: bool) -> Aln {
    let blocks: Vec<(u32, u32)> = e.blocks.iter().map(|b| (b.g, b.len as u32)).collect();
    let (mut ann, mut novel) = (0, 0);
    for w in e.blocks.windows(2).filter(|w| is_jx(&w[0], &w[1])) {
        if c.an.is_intron(w[0].g + w[0].len as u32, w[1].g) {
            ann += 1;
        } else {
            novel += 1;
        }
    }
    let last = blocks[blocks.len() - 1];
    let rl = mate.seq.len();
    // oriented read base codes (None for N)
    let rb = |i: usize| -> Option<u8> {
        if e.rc { crate::enc(mate.seq[rl - 1 - i]).map(|x| 3 - x) } else { crate::enc(mate.seq[i]) }
    };
    let (mut nm, mut nm_non, mut sv) = (0, 0, 0);
    let mut md = String::new();
    let mut run = 0;
    for (bi, b) in e.blocks.iter().enumerate() {
        if bi > 0 {
            // an indel: NM counts its bases, MD the deleted reference bases (a junction may carry inserted ones)
            let p = e.blocks[bi - 1];
            let del = if is_jx(&p, b) { 0 } else { b.g - p.g - p.len as u32 };
            nm += crate::search::ins(&p, b) as i32 + del as i32;
            if del > 0 && !c.minimal {
                md.push_str(&run.to_string());
                md.push('^');
                md.extend((p.g + p.len as u32..b.g).map(|x| b"ACGT"[c.ix.base(x as usize) as usize] as char));
                run = 0;
            }
        }
        for k in 0..b.len as usize {
            let p = b.g + k as u32;
            let refb = c.ix.base(p as usize) as u8;
            match rb(b.q as usize + k) {
                Some(x) if x == refb => run += 1,
                x => {
                    nm += 1;
                    if let Some(x) = x {
                        nm_non += 1;
                        if c.var.get(&p).is_some_and(|&m| (m >> x) & 1 == 1) {
                            sv += 1;
                        }
                    }
                    if !c.minimal {
                        md.push_str(&run.to_string());
                        md.push(b"ACGT"[refb as usize] as char);
                    }
                    run = 0;
                }
            }
        }
    }
    if !c.minimal {
        md.push_str(&run.to_string());
    }
    let aligned: i32 = blocks.iter().map(|b| b.1 as i32).sum();
    let lb = e.blocks[e.blocks.len() - 1];
    let clip = (e.blocks[0].q as u32, (rl - (lb.q + lb.len) as usize) as u32);
    Aln {
        rc: e.rc,
        ci: c.ix.locate(blocks[0].0 as u64).0,
        start: blocks[0].0,
        end: last.0 + last.1,
        blocks,
        gene: e.gene,
        ann,
        novel,
        n: aligned - 2 * nm_non - 2 * crate::search::weak_blocks(e) as i32 - crate::search::indel_pen(&e.blocks) as i32,
        nm,
        nm_non,
        clip,
        md,
        sv,
        ty: crate::classify::expl_type(c.an, e, c.max_me),
        rescued,
        loose,
        weak: crate::search::weak_blocks(e) as i32,
        bad: nm_non - sv > e.mm.is_some() as i32 + e.xmm as i32 + if rescued { crate::search::WIDE_MM as i32 } else { 0 } + if loose { (if mate.m.wide { crate::search::WIDE_MM } else { crate::search::LOOSE_MM }) as i32 } else { 0 },
        src: e.clone(),
    }
}

/// The alignment with t bases of its genome-right (right) or genome-left end clipped.
fn trim_aln(c: &Ctx, a: &Aln, mate: &MateIn, t: u32, right: bool) -> Aln {
    let mut e = a.src.clone();
    let (lo, hi) = if right {
        let b = e.blocks.last_mut().unwrap();
        b.len -= t as u16;
        (b.q + b.len, b.q + b.len + t as u16)
    } else {
        let b = &mut e.blocks[0];
        let q0 = b.q;
        b.q += t as u16;
        b.g += t;
        b.len -= t as u16;
        (q0, q0 + t as u16)
    };
    if e.mm.is_some_and(|m| lo <= m && m < hi) {
        e.mm = None;
    }
    aln_of(c, &e, mate, a.rescued, a.loose)
}

/// genome intervals of the blocks inside [lo, hi), touching ones merged (an insertion leaves none)
fn clip(b: &[(u32, u32)], lo: u32, hi: u32) -> Vec<(u32, u32)> {
    let mut v: Vec<(u32, u32)> = vec![];
    for &(g, l) in b {
        let (s, e) = (g.max(lo), (g + l).min(hi));
        if s < e {
            match v.last_mut() {
                Some(x) if x.1 == s => x.1 = e,
                _ => v.push((s, e)),
            }
        }
    }
    v
}

/// blocks with t bases of the genome-right (right) or genome-left end removed; None if the end block is
/// not longer than t
fn trim_blocks(b: &[(u32, u32)], t: u32, right: bool) -> Option<Vec<(u32, u32)>> {
    let mut v = b.to_vec();
    let x = if right { v.last_mut().unwrap() } else { &mut v[0] };
    if x.1 <= t {
        return None;
    }
    x.1 -= t;
    if !right {
        x.0 += t;
    }
    Some(v)
}

fn proper(f: &[(u32, u32)], r: &[(u32, u32)], fc: (u32, u32), rc: (u32, u32)) -> bool {
    let (fs, fe) = (f[0].0, f[f.len() - 1].0 + f[f.len() - 1].1);
    let (rs, re) = (r[0].0, r[r.len() - 1].0 + r[r.len() - 1].1);
    // ends with their soft-clipped bases: a clipped end (errors in the first bases of a mate) may stop
    // short of the other mate's aligned end, as STAR allows
    let ext = |s: u32, e: u32, c: (u32, u32)| (s.saturating_sub(c.0), e + c.1);
    let ((fsx, fex), (rsx, rex)) = (ext(fs, fe, fc), ext(rs, re, rc));
    if fsx > rsx || fex > rex || fs > re || re - fs > MAX_SPAN {
        return false;
    }
    let (lo, hi) = (rs, fe.min(re));
    lo >= hi || clip(f, lo, hi) == clip(r, lo, hi)
}

/// aligned bases of an alignment
fn mapped(a: &Aln) -> u32 {
    a.blocks.iter().map(|b| b.1).sum()
}

/// a mate alone (single-end, a single mate) must map PAIR_MAP% of its length
fn whole(a: &Aln, len: usize) -> bool {
    100 * mapped(a) >= crate::search::PAIR_MAP as u32 * len as u32
}

/// Bases (of a, of b) to clip at their inner ends (forward mate: right, reverse mate: left) for a proper
/// pair, the fewest first; None: no proper pair. An inner end of fewer than END_MIN bases past where the
/// other mate splices tells nothing (a 1-2 nt tail fits the intron or the next exon by chance), so it is
/// clipped rather than let it break the pair.
fn compatible(a: &Aln, b: &Aln) -> Option<(u32, u32)> {
    if a.rc == b.rc || a.ci != b.ci {
        return None;
    }
    let fa = !a.rc;
    let (f, r) = if fa { (a, b) } else { (b, a) };
    if proper(&f.blocks, &r.blocks, f.clip, r.clip) {
        return Some((0, 0));
    }
    let m = crate::search::END_MIN as u32;
    let mut ts: Vec<(u32, u32)> = (0..m).flat_map(|x| (0..m).map(move |y| (x, y))).filter(|&t| t != (0, 0)).collect();
    ts.sort_by_key(|&(x, y)| (x + y, x.max(y)));
    for (tf, tr) in ts {
        let (Some(fb), Some(rb)) = (trim_blocks(&f.blocks, tf, true), trim_blocks(&r.blocks, tr, false)) else { continue };
        if proper(&fb, &rb, (f.clip.0, f.clip.1 + tf), (r.clip.0 + tr, r.clip.1)) {
            return Some(if fa { (tf, tr) } else { (tr, tf) });
        }
    }
    None
}

/// Placement of a mate next to an alignment of the other mate (see module doc).
fn rescue(c: &Ctx, anchor: &Aln, mate: &MateIn) -> Option<Expl> {
    let n = mate.seq.len();
    if n < 32 {
        return None;
    }
    let rc = !anchor.rc;
    // oriented read codes, 4 for N (never matches)
    let q: Vec<u8> = (0..n)
        .map(|i| if rc { crate::enc(mate.seq[n - 1 - i]).map_or(4, |x| 3 - x) } else { crate::enc(mate.seq[i]).unwrap_or(4) })
        .collect();
    let ct = &c.ix.meta.contigs[anchor.ci];
    let (cs, ce) = (ct.start as u32, (ct.start + ct.len) as u32);
    let (ws, we) = if !anchor.rc {
        (anchor.start, (anchor.start + RESCUE_WIN + n as u32).min(ce))
    } else {
        (anchor.end.saturating_sub(RESCUE_WIN + n as u32).max(cs), anchor.end)
    };
    if we < ws + 12 {
        return None;
    }
    // 12-mers of the window
    let mut wk: Vec<(u32, u32)> = Vec::with_capacity((we - ws) as usize);
    let mut code = 0u32;
    for p in ws..we {
        code = ((code << 2) | c.ix.base(p as usize)) & 0xFF_FFFF;
        if p >= ws + 11 {
            wk.push((code, p - 11));
        }
    }
    wk.sort_unstable();
    let mut diags: Vec<i64> = vec![];
    for i in (0..=n - 12).step_by(4) {
        if q[i..i + 12].contains(&4) {
            continue;
        }
        let k = q[i..i + 12].iter().fold(0u32, |a, &b| (a << 2) | b as u32);
        let j = wk.partition_point(|x| x.0 < k);
        for &(_, p) in wk[j..].iter().take_while(|x| x.0 == k) {
            diags.push(p as i64 - i as i64);
        }
    }
    diags.sort_unstable();
    diags.dedup();
    // the pair's mismatches as STAR counts them, at most WIDE_MM
    let budget = (crate::search::WIDE_MM as i32 - anchor.nm_non).max(0) as usize;
    let min_map = (n * 66).div_ceil(100);
    // the read's bases equal to the genome's on a diagonal: without a junction no placement on it matches more, and a chance
    // diagonal has a quarter of them. Next to an annotated site (a junction may lead elsewhere) or the genome's start: all
    let words: Vec<u64> = q.chunks(32).map(|x| x.iter().rev().fold(0, |w, &b| (w << 2) | (b & 3) as u64)).collect();
    let same = |d: i64| -> usize {
        if d < 0 || c.an.site_in(d as u32, (d + n as i64) as u32) {
            return n;
        }
        let miss: u32 = words
            .iter()
            .enumerate()
            .map(|(i, &w)| {
                let x = w ^ c.ix.word(d as usize + 32 * i);
                let k = (n - 32 * i).min(32);
                ((x | (x >> 1)) & 0x5555_5555_5555_5555 & (!0 >> (64 - 2 * k))).count_ones()
            })
            .sum();
        n - miss as usize
    };
    let eq: Vec<usize> = diags.iter().map(|&d| same(d)).collect();
    let need = min_map.saturating_sub(budget);
    // ungapped on each diagonal, and two diagonals joined by an indel (left one first)
    let mut cand: Vec<(i64, i64)> = vec![];
    for (i, &d) in diags.iter().enumerate() {
        if eq[i] >= need {
            cand.push((d, d));
        }
        for (&d2, &e2) in diags[i + 1..].iter().zip(&eq[i + 1..]).take_while(|x| x.0 - d <= crate::search::WIDE_GAP) {
            if eq[i] + e2 >= need {
                cand.extend([(d, d2), (d2, d)]);
            }
        }
    }
    // on each diagonal the best ungapped segment, continued through annotated introns (`loose_on`): a mate that crosses a junction
    // and carries a variant has no exact 32-mer to seed from, but its mate places it
    let mut best: Option<(i32, Expl)> = None;
    let mut tie = false;
    let mut gs = vec![];
    for &(d1, d2) in &cand {
        let Some((e, mapped, mm)) = crate::search::wide_on(c.ix, c.an, &q, rc, d1, d2, &mut gs) else { continue };
        if mapped < min_map || mm > budget || e.blocks[0].g < cs || e.blocks.last().map_or(0, |x| x.g + x.len as u32) > ce {
            continue;
        }
        let sc = crate::search::mate_score(c.an, &e) - 2 * mm as i32;
        match &best {
            Some(b) if sc < b.0 => {}
            Some(b) if sc == b.0 => tie |= b.1.blocks != e.blocks,
            _ => {
                best = Some((sc, e));
                tie = false;
            }
        }
    }
    let (_, mut e) = best.filter(|_| !tie)?;
    e.gene = e.gene.or(anchor.gene);
    Some(e)
}

fn rescue_all(c: &Ctx, from: &[Aln], mate: &MateIn) -> Vec<Aln> {
    let mut got: Vec<Aln> = vec![];
    for x in from {
        if let Some(e) = rescue(c, x, mate) {
            let y = aln_of(c, &e, mate, true, false);
            if compatible(x, &y) == Some((0, 0)) && !got.iter().any(|g| g.start == y.start && g.blocks == y.blocks) {
                got.push(y);
            }
        }
    }
    got
}

struct Cand<T> {
    score: i32,
    novel: i32,
    nb: usize,
    ci: usize,
    rc: bool,
    start: u32,
    end: u32,
    x: T,
}

/// Best alignment per locus, loci within 1 of the best score, best first.
/// None when more than max_multi loci.
fn select<T: Copy + Ord>(mut v: Vec<Cand<T>>, max_multi: usize) -> Option<Vec<Cand<T>>> {
    v.sort_by(|a, b| b.score.cmp(&a.score).then(a.novel.cmp(&b.novel)).then(a.nb.cmp(&b.nb)).then(a.x.cmp(&b.x)));
    let mut reps: Vec<Cand<T>> = vec![];
    for c in v {
        if reps.iter().any(|r| r.ci == c.ci && r.rc == c.rc && r.start < c.end && c.start < r.end) {
            continue;
        }
        reps.push(c);
    }
    if let Some(best) = reps.first().map(|r| r.score) {
        reps.retain(|r| r.score >= best - 1);
    }
    (reps.len() <= max_multi).then_some(reps)
}

fn mapq(nh: usize) -> u8 {
    match nh {
        1 => 255,
        2 => 3,
        3 | 4 => 1,
        _ => 0,
    }
}

fn cigar(a: &Aln) -> Vec<u32> {
    let b = &a.src.blocks;
    let mut v = Vec::with_capacity(b.len() * 2 + 2);
    if a.clip.0 > 0 {
        v.push((a.clip.0 << 4) | OP_S);
    }
    for (i, x) in b.iter().enumerate() {
        if i > 0 {
            let p = b[i - 1];
            let (gg, qg) = (x.g - p.g - p.len as u32, (x.q - p.q - p.len) as u32);
            if qg > 0 {
                v.push((qg << 4) | OP_I);
            }
            if gg > 0 {
                v.push((gg << 4) | if is_jx(&p, x) { OP_N } else { OP_D });
            }
        }
        v.push(((x.len as u32) << 4) | OP_M);
    }
    if a.clip.1 > 0 {
        v.push((a.clip.1 << 4) | OP_S);
    }
    v
}

/// STAR intron motif code of the intron [e, a): 1 GT/AG, 2 CT/AC, 3 GC/AG, 4 CT/GC, 5 AT/AC, 6 GT/AT
pub fn motif(ix: &Index, e: u32, a: u32) -> i8 {
    let b = |p: u32| ix.base(p as usize);
    match (b(e), b(e + 1), b(a - 2), b(a - 1)) {
        (2, 3, 0, 2) => 1,
        (1, 3, 0, 1) => 2,
        (2, 1, 0, 2) => 3,
        (1, 3, 2, 1) => 4,
        (0, 3, 0, 1) => 5,
        (2, 3, 0, 3) => 6,
        _ => 0,
    }
}

struct W<'a, 'b> {
    c: &'a Ctx<'a>,
    /// false: single-end records (no pairing flags or mate fields)
    paired: bool,
    name: &'a str,
    out: &'b mut Vec<u8>,
    keys: &'b mut Vec<(u64, u32)>,
    /// every record ends with these tags (`solo`)
    end: &'a [u8],
}

impl W<'_, '_> {
    fn pos(&self, g: u32) -> (i32, i32) {
        let (ci, p) = self.c.ix.locate(g as u64);
        (ci as i32, p as i32)
    }
    #[allow(clippy::too_many_arguments)]
    fn rec(&mut self, mate: &MateIn, first: bool, flag: u16, at: (i32, i32), cig: &[u32], mq: u8, next: (i32, i32), tlen: i32, rev: bool, tags: &[u8]) {
        let flag = if self.paired { flag | 0x1 | if first { 0x40 } else { 0x80 } } else { flag };
        let next = if self.paired { next } else { (-1, -1) };
        let key = ((at.0 as u32 as u64) << 32) | (at.1 + 1) as u32 as u64;
        self.keys.push((key, self.out.len() as u32));
        let with;
        let tags = if self.end.is_empty() {
            tags
        } else {
            with = [tags, self.end].concat();
            &with[..]
        };
        bam::put(
            self.out,
            &Rec {
                name: self.name,
                flag,
                ref_id: at.0,
                pos: at.1,
                mapq: mq,
                cigar: cig,
                next_ref: next.0,
                next_pos: next.1,
                tlen,
                seq: mate.seq,
                qual: mate.qual,
                rev,
                tags,
            },
        );
    }
    fn tags(&self, mate: &MateIn, a: &Aln, nh: usize, hi: usize, score: i32, pt: u8) -> Vec<u8> {
        let c = self.c;
        let mut t = Vec::with_capacity(160);
        bam::tag_int(&mut t, b"NH", nh as i64);
        bam::tag_int(&mut t, b"HI", hi as i64);
        bam::tag_int(&mut t, b"AS", score as i64);
        bam::tag_int(&mut t, b"nM", a.nm_non as i64);
        if a.src.blocks.windows(2).any(|w| is_jx(&w[0], &w[1]))
            && let Some(gi) = a.gene
        {
            bam::tag_char(&mut t, b"XS", if c.an.genes[gi as usize].plus { b'+' } else { b'-' });
        }
        if c.minimal {
            return t;
        }
        bam::tag_int(&mut t, b"NM", a.nm as i64);
        bam::tag_str(&mut t, b"MD", &a.md);
        // STAR jM / jI: motif (+20 annotated) and 1-based intron start / end per junction, -1 if none
        let (mut jm, mut ji): (Vec<i8>, Vec<i32>) = (vec![], vec![]);
        for w in a.src.blocks.windows(2).filter(|w| is_jx(&w[0], &w[1])) {
            let (e, s) = (w[0].g + w[0].len as u32, w[1].g);
            jm.push(motif(c.ix, e, s) + if c.an.is_intron(e, s) { 20 } else { 0 });
            ji.push(c.ix.locate(e as u64).1 as i32 + 1);
            ji.push(c.ix.locate(s as u64).1 as i32);
        }
        if jm.is_empty() {
            jm.push(-1);
            ji.push(-1);
        }
        bam::tag_arr_i8(&mut t, b"jM", &jm);
        bam::tag_arr_i32(&mut t, b"jI", &ji);
        bam::tag_str(&mut t, b"ty", a.ty);
        if a.weak > 0 {
            bam::tag_int(&mut t, b"wb", a.weak as i64);
        }
        let tl = match (a.nm > 0, a.clip != (0, 0)) {
            (false, false) => b'e',
            (true, false) => b'm',
            (false, true) => b'c',
            (true, true) => b'b',
        };
        bam::tag_char(&mut t, b"tl", tl);
        if let Some(gi) = a.gene {
            bam::tag_str(&mut t, b"gn", &c.an.genes[gi as usize].id);
        }
        bam::tag_char(&mut t, b"pt", pt);
        if a.sv > 0 {
            bam::tag_int(&mut t, b"sv", a.sv as i64);
        }
        if a.rescued {
            bam::tag_char(&mut t, b"rs", b'Y');
        }
        self.mate_tags(mate, &mut t);
        t
    }
    fn mate_tags(&self, mate: &MateIn, t: &mut Vec<u8>) {
        if self.c.minimal {
            return;
        }
        bam::tag_str(t, b"ml", mate.label);
        if !mate.sh.is_empty() && mate.sh != "." {
            bam::tag_str(t, b"me", mate.sh);
        }
        bam::tag_int(t, b"nl", crate::classify::core_loci(mate.m) as i64);
        bam::tag_int(t, b"ne", mate.m.expl.len() as i64);
        if mate.m.overflow || mate.m.repeat_skipped {
            bam::tag_char(t, b"pa", b'Y');
        }
    }
    fn unmapped(&mut self, mate: &MateIn, first: bool, at: (i32, i32), mate_flag: u16, ut: u8) {
        let mut t = vec![];
        bam::tag_int(&mut t, b"NH", 0);
        self.mate_tags(mate, &mut t);
        bam::tag_char(&mut t, b"uT", ut);
        self.rec(mate, first, 0x4 | mate_flag, at, &[], 0, at, 0, false, &t);
    }
}

/// All records of one read pair, appended to out; keys get (sort key, offset in out).
/// The reported loci are returned for counting (none for unmapped, too many loci, discordant).
pub fn records(c: &Ctx, name: &str, m1: &MateIn, m2: &MateIn, out: &mut Vec<u8>, keys: &mut Vec<(u64, u32)>) -> PairSum {
    let mut sum = PairSum::default();
    let mut a1: Vec<Aln> = m1.m.expl.iter().map(|e| aln_of(c, e, m1, false, m1.m.loose)).collect();
    let mut a2: Vec<Aln> = m2.m.expl.iter().map(|e| aln_of(c, e, m2, false, m2.m.loose)).collect();
    let proper = |a1: &[Aln], a2: &[Aln]| {
        let mut pairs: Vec<(usize, usize, u32, u32)> = vec![];
        for (i, x) in a1.iter().enumerate() {
            for (j, y) in a2.iter().enumerate() {
                if let Some((t1, t2)) = compatible(x, y)
                    && 100 * (mapped(x) + mapped(y)) >= crate::search::PAIR_MAP as u32 * (m1.seq.len() + m2.seq.len()) as u32
                    && (!(x.loose || y.loose) || x.nm_non + y.nm_non <= crate::search::WIDE_MM as i32)
                {
                    pairs.push((i, j, t1, t2));
                }
            }
        }
        pairs
    };
    let mut pairs = proper(&a1, &a2);
    // mate rescue next to the alignments of the other mate: when one mate has none, when the two make no proper pair, or when every
    // proper pair clips a mate (a junction plus a variant near it leaves a mate clipped, or placed on a pseudogene copy)
    let (n1, n2) = (m1.seq.len(), m2.seq.len());
    let clipped = !pairs.is_empty() && pairs.iter().all(|p| !whole(&a1[p.0], n1) || !whole(&a2[p.1], n2));
    if (pairs.is_empty() || clipped) && a1.len() <= c.max_multi && a2.len() <= c.max_multi {
        let (r2, r1) = (rescue_all(c, &a1, m2), rescue_all(c, &a2, m1));
        let add = |a: &mut Vec<Aln>, r: Vec<Aln>| {
            for y in r {
                if !a.iter().any(|x| x.start == y.start && x.blocks == y.blocks) {
                    a.push(y);
                }
            }
        };
        if !r1.is_empty() || !r2.is_empty() {
            add(&mut a1, r1);
            add(&mut a2, r2);
            pairs = proper(&a1, &a2);
        }
    }
    sum.viol = a1.iter().chain(&a2).filter(|a| a.bad).count() as u32;
    let mut w = W { c, paired: true, name, out, keys, end: &[] };
    // pairs that need clipped inner ends get their own clipped alignments
    for p in pairs.iter_mut() {
        if p.2 > 0 {
            let t = trim_aln(c, &a1[p.0], m1, p.2, !a1[p.0].rc);
            a1.push(t);
            p.0 = a1.len() - 1;
        }
        if p.3 > 0 {
            let t = trim_aln(c, &a2[p.1], m2, p.3, !a2[p.1].rc);
            a2.push(t);
            p.1 = a2.len() - 1;
        }
    }
    let pc: Vec<Cand<(usize, usize)>> = pairs
        .iter()
        .map(|&(i, j, _, _)| {
            let (x, y) = (&a1[i], &a2[j]);
            let (s, e) = (x.start.min(y.start), x.end.max(y.end));
            Cand {
                score: x.n + y.n + 2 * (x.ann + y.ann) + span_pen(e - s),
                novel: x.novel + y.novel,
                nb: x.blocks.len() + y.blocks.len(),
                ci: x.ci,
                rc: x.rc,
                start: s,
                end: e,
                x: (i, j),
            }
        })
        .collect();
    if !pc.is_empty() {
        let Some(sel) = select(pc, c.max_multi) else {
            w.unmapped(m1, true, (-1, -1), 0x8, b'3');
            w.unmapped(m2, false, (-1, -1), 0x8, b'3');
            return sum;
        };
        let nh = sel.len();
        for (k, cd) in sel.iter().enumerate() {
            let (x, y) = (&a1[cd.x.0], &a2[cd.x.1]);
            let (px, py) = (w.pos(x.start), w.pos(y.start));
            let span = (cd.end - cd.start) as i32;
            let tl = if x.start <= y.start { span } else { -span };
            let sec = if k > 0 { 0x100 } else { 0 };
            let t1 = w.tags(m1, x, nh, k + 1, cd.score, b'P');
            let t2 = w.tags(m2, y, nh, k + 1, cd.score, b'P');
            let f1 = 0x2 | sec | if x.rc { 0x10 } else { 0 } | if y.rc { 0x20 } else { 0 };
            let f2 = 0x2 | sec | if y.rc { 0x10 } else { 0 } | if x.rc { 0x20 } else { 0 };
            w.rec(m1, true, f1, px, &cigar(x), mapq(nh), py, tl, x.rc, &t1);
            w.rec(m2, false, f2, py, &cigar(y), mapq(nh), px, -tl, y.rc, &t2);
            sum.hits.push(Hit { m1: Some(x.blocks.clone()), m2: Some(y.blocks.clone()), r1_minus: x.rc });
        }
        return sum;
    }
    // single mates
    let single = |a: &[Aln], len: usize| -> Option<Vec<Cand<usize>>> {
        let v = a
            .iter()
            .enumerate()
            .filter(|(_, x)| whole(x, len))
            .map(|(i, x)| Cand {
                score: x.n + 2 * x.ann + span_pen(x.end - x.start),
                novel: x.novel,
                nb: x.blocks.len(),
                ci: x.ci,
                rc: x.rc,
                start: x.start,
                end: x.end,
                x: i,
            })
            .collect();
        select(v, c.max_multi)
    };
    let (s1, s2) = (single(&a1, m1.seq.len()), single(&a2, m2.seq.len()));
    let too1 = s1.is_none();
    let too2 = s2.is_none();
    let s1 = s1.unwrap_or_default();
    let s2 = s2.unwrap_or_default();
    let prim = |s: &[Cand<usize>], a: &[Aln], w: &W| s.first().map(|cd| (w.pos(a[cd.x].start), a[cd.x].rc));
    let (p1, p2) = (prim(&s1, &a1, &w), prim(&s2, &a2, &w));
    if !c.unpaired && (p1.is_some() || p2.is_some()) {
        w.unmapped(m1, true, (-1, -1), 0x8, b'1');
        w.unmapped(m2, false, (-1, -1), 0x8, b'1');
        return sum;
    }
    for (first, mate, s, a, other) in [(true, m1, &s1, &a1, p2), (false, m2, &s2, &a2, p1)] {
        let nh = s.len();
        for (k, cd) in s.iter().enumerate() {
            let x = &a[cd.x];
            let at = w.pos(x.start);
            let t = w.tags(mate, x, nh, k + 1, cd.score, if other.is_some() { b'D' } else { b'S' });
            let sec = if k > 0 { 0x100 } else { 0 };
            let rv = if x.rc { 0x10 } else { 0 };
            let (f, next) = match other {
                Some((op, orc)) => (sec | rv | if orc { 0x20 } else { 0 }, op),
                None => (sec | rv | 0x8, at),
            };
            w.rec(mate, first, f, at, &cigar(x), mapq(nh), next, 0, x.rc, &t);
            // one mate aligned, the other not: counted from that mate (discordant pairs are not)
            if other.is_none() {
                let b = Some(x.blocks.clone());
                sum.hits.push(if first { Hit { m1: b, m2: None, r1_minus: x.rc } } else { Hit { m1: None, m2: b, r1_minus: !x.rc } });
            }
        }
    }
    // unmapped mates: placed at the mapped mate's primary alignment
    let ut = |too: bool, other: Option<((i32, i32), bool)>| if too { b'3' } else if other.is_some() { b'4' } else { b'0' };
    if p1.is_none() {
        let (at, mf) = match p2 {
            Some((p, rc)) => (p, if rc { 0x20 } else { 0 }),
            None => ((-1, -1), 0x8),
        };
        w.unmapped(m1, true, at, mf, ut(too1, p2));
    }
    if p2.is_none() {
        let (at, mf) = match p1 {
            Some((p, rc)) => (p, if rc { 0x20 } else { 0 }),
            None => ((-1, -1), 0x8),
        };
        w.unmapped(m2, false, at, mf, ut(too2, p1));
    }
    sum
}

/// All records of one single-end read (see module doc); the reported loci are returned for counting. `cell`: of a single-cell
/// library, with the tags the records end with (its gene is put there) and the molecules of the chunk.
#[allow(clippy::type_complexity)]
pub fn records_se(c: &Ctx, name: &str, m: &MateIn, out: &mut Vec<u8>, keys: &mut Vec<(u64, u32)>, cell: Option<(&crate::solo::Solo, &[u8], &mut crate::solo::Mols)>) -> PairSum {
    let mut sum = PairSum::default();
    let a: Vec<Aln> = m.m.expl.iter().map(|e| aln_of(c, e, m, false, m.m.loose)).collect();
    sum.viol = a.iter().filter(|x| x.bad).count() as u32;
    let v = a
        .iter()
        .enumerate()
        .filter(|(_, x)| whole(x, m.seq.len()))
        .map(|(i, x)| Cand {
            score: x.n + 2 * x.ann + span_pen(x.end - x.start),
            novel: x.novel,
            nb: x.blocks.len(),
            ci: x.ci,
            rc: x.rc,
            start: x.start,
            end: x.end,
            x: i,
        })
        .collect();
    let mut sel = select(v, c.max_multi);
    let mut end = vec![];
    // a cell's read on one gene only is unique whatever its places (MAPQ 255, as Cell Ranger): its primary is the one there
    let mut on_gene = false;
    if let Some((solo, tags, mols)) = cell {
        end = tags.to_vec();
        if let Some(s) = &mut sel
            && let Some((i, g)) = crate::solo::gene(c.an, s.iter().map(|x| (&a[x.x].blocks[..], a[x.x].rc)))
        {
            solo.on_gene(&mut end, g, mols);
            s[..=i].rotate_right(1);
            on_gene = true;
        }
    }
    let mut w = W { c, paired: false, name, out, keys, end: &end };
    let Some(sel) = sel else {
        w.unmapped(m, true, (-1, -1), 0, b'3');
        return sum;
    };
    if sel.is_empty() {
        w.unmapped(m, true, (-1, -1), 0, b'0');
        return sum;
    }
    let nh = sel.len();
    for (k, cd) in sel.iter().enumerate() {
        let x = &a[cd.x];
        let at = w.pos(x.start);
        let t = w.tags(m, x, nh, k + 1, cd.score, b'U');
        let f = if k > 0 { 0x100 } else { 0 } | if x.rc { 0x10 } else { 0 };
        let mq = if on_gene && k == 0 { 255 } else { mapq(nh) };
        w.rec(m, true, f, at, &cigar(x), mq, (-1, -1), 0, x.rc, &t);
        sum.hits.push(Hit { m1: Some(x.blocks.clone()), m2: None, r1_minus: x.rc });
    }
    sum
}
