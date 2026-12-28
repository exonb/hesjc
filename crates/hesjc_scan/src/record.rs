//! One BAM record: its CIGAR into aligned blocks and indels, its flags and outcomes, then into the tables as a mate or held for
//! its partner. [S-4, S-5]
use crate::types::{Blocks, Frag, Local, ScanOpts};
use hesjc_sjc::{flags, outcome, pair, qual, tail, Indel, LKey};
use hesjc_bam::record::{flag, Aux, CIGAR_D, CIGAR_EQ, CIGAR_H, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X};
use hesjc_bam::Record;
use crate::{pair::*, tables::*};

/// Orientation code stored in .sjc:
///   0 = strand check impossible (e.g. both mates same direction)
///   1 = '+' under the fr-firststrand rule
///   2 = '-' under the fr-firststrand rule
/// Single-end vs paired is decided per record by the PAIRED flag (0x1).
pub fn ori_code(flag: u16) -> u8 {
    use hesjc_bam::record::flag as f;
    let rev = flag & f::REVERSE != 0;
    if flag & f::PAIRED == 0 {
        return if rev { 1 } else { 2 };
    }
    let mrev = flag & f::MATE_REVERSE != 0;
    let first = flag & f::READ1 != 0;
    let second = flag & f::READ2 != 0;
    if !((rev ^ mrev) && (first ^ second)) {
        return 0;
    }
    if first {
        if rev {
            1
        } else {
            2
        }
    } else if rev {
        2
    } else {
        1
    }
}

/// CIGAR -> (leading+trailing clip, leading clip, has I/D, net indel bases), the blocks into `blocks`; None when the CIGAR is not
/// usable.
pub(crate) fn parse_cigar(cig: &[(u8, u32)], pos: u32, blocks: &mut Vec<(u32, u32)>, cuts: &mut Vec<(u16, u16, i16)>) -> Option<(u32, u32, bool, i16)> {
    let mut i = 0;
    let mut clip = 0u32;
    while i < cig.len() && (cig[i].0 == CIGAR_S || cig[i].0 == CIGAR_H) {
        clip += cig[i].1;
        i += 1;
    }
    let lclip = clip;
    let mut j = cig.len();
    while j > i && (cig[j - 1].0 == CIGAR_S || cig[j - 1].0 == CIGAR_H) {
        clip += cig[j - 1].1;
        j -= 1;
    }
    if i >= j {
        return None;
    }
    blocks.clear();
    cuts.clear();
    let mut indel = false;
    let mut cur = pos;
    let mut bstart: Option<u32> = None;
    // aligned bases since the last insertion / deletion / junction; inserted - deleted bases so far; the junction whose
    // right anchor is still running
    let (mut run, mut net, mut open) = (0u32, 0i32, false);
    let sat = |v: u32| v.min(u16::MAX as u32) as u16;
    for &(op, len) in &cig[i..j] {
        match op {
            // M/=/X and D extend the current reference block, I does not consume reference
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                bstart.get_or_insert(cur);
                cur += len;
                run += len;
            }
            CIGAR_D => {
                indel = true;
                bstart?; // a deletion before any aligned base
                cur += len;
                if open {
                    cuts.last_mut().unwrap().1 = sat(run);
                    open = false;
                }
                run = 0;
                net -= len as i32;
            }
            CIGAR_I => {
                indel = true;
                if open {
                    cuts.last_mut().unwrap().1 = sat(run);
                    open = false;
                }
                run = 0;
                net += len as i32;
            }
            CIGAR_N => {
                let s = bstart.take()?; // N without a preceding block
                if cur > s {
                    blocks.push((s, cur));
                }
                if open {
                    cuts.last_mut().unwrap().1 = sat(run);
                }
                cuts.push((sat(run), 0, net.clamp(i16::MIN as i32, i16::MAX as i32) as i16));
                open = true;
                run = 0;
                cur += len;
            }
            _ => return None,
        }
    }
    let s = bstart?; // ends with N
    if cur <= s {
        return None;
    }
    if open {
        cuts.last_mut().unwrap().1 = sat(run);
    }
    blocks.push((s, cur));
    if !indel {
        cuts.clear();
    }
    Some((clip, lclip, indel, net.clamp(i16::MIN as i32, i16::MAX as i32) as i16))
}

/// Shortest soft clip read as a poly(A) tail, and the bases next to the alignment that are looked at
const TAIL_MIN: usize = 6;
const TAIL_LOOK: usize = 20;

/// The soft clip at the end of a CIGAR the iterator starts from (inside a hard clip there)
fn soft_len<'a>(mut it: impl Iterator<Item = &'a (u8, u32)>) -> usize {
    it.find(|x| x.0 != CIGAR_H).filter(|x| x.0 == CIGAR_S).map_or(0, |x| x.1 as usize)
}

/// The `tail` bits of a record: its soft clip after the alignment a run of A, before it a run of T (on the reference). Of the
/// clipped bases next to the alignment, at most `TAIL_LOOK`, all but one in ten (at least one) are the base.
fn tails(rec: &Record, cig: &[(u8, u32)]) -> u8 {
    let (sl, sr) = (soft_len(cig.iter()), soft_len(cig.iter().rev()));
    // a run of `code` (4-bit BAM base) over read positions `at`
    let run = |at: &mut dyn Iterator<Item = usize>, code: u8| {
        let (mut k, mut hit) = (0usize, 0usize);
        for i in at {
            k += 1;
            hit += (rec.base4(i) == code) as usize;
        }
        k >= TAIL_MIN && k - hit <= (k / 10).max(1)
    };
    let n = rec.l_seq();
    let mut t = 0;
    if sr >= TAIL_MIN && sr <= n && run(&mut (n - sr..n).take(TAIL_LOOK), 1) {
        t |= tail::A_RIGHT;
    }
    if sl >= TAIL_MIN && sl <= n && run(&mut (0..sl).rev().take(TAIL_LOOK), 8) {
        t |= tail::T_LEFT;
    }
    t
}

/// The read has one place, and the strand of its transcript (0 none, 1 '+', 2 '-'), as minimap2 tells them: `NH` when there, else
/// MAPQ > 0; `ts`, which is relative to the read, so a read aligned reversed flips it, else `XS`.
fn place_strand_long(rec: &Record) -> (bool, u8) {
    let (one, xs) = nh_xs(rec);
    let rev = rec.flag() & flag::REVERSE != 0;
    let ts = match rec.aux(*b"ts") {
        Some(Aux::Char(b'+')) => 1 + rev as u8,
        Some(Aux::Char(b'-')) => 2 - rev as u8,
        _ => xs,
    };
    (if rec.aux(*b"NH").is_some() { one } else { rec.mapq() > 0 }, ts)
}

/// NH is 1, and the XS strand (0 none, 1 '+', 2 '-'): one pass over the tags.
pub(crate) fn nh_xs(rec: &Record) -> (bool, u8) {
    let (mut nh, mut xs) = (None, None);
    for (t, v) in rec.auxs() {
        match &t {
            b"NH" => _ = nh.get_or_insert(v),
            b"XS" => _ = xs.get_or_insert(v),
            _ => {}
        }
        if nh.is_some() && xs.is_some() {
            break;
        }
    }
    let one = match nh {
        Some(Aux::Int(v)) => v == 1,
        Some(Aux::Float(f)) => f == 1.0,
        _ => false,
    };
    let xs = match xs {
        Some(Aux::Char(b'+')) => 1,
        Some(Aux::Char(b'-')) => 2,
        _ => 0,
    };
    (one, xs)
}

/// Process one record. `first`: (ref_id, pos) of the first record of the batch. [S-1..S-7, S-M4]
pub(crate) fn process(rec: Record, opts: &ScanOpts, lc: &mut Local, first: (i32, i32)) {
    lc.stats.n_records += 1;
    let fl = rec.flag();
    if fl & flag::PAIRED != 0 {
        lc.stats.n_paired += 1;
    }
    if fl & flag::UNMAPPED != 0 || rec.ref_id() < 0 {
        lc.stats.outcomes[outcome::UNMAPPED] += 1;
        return;
    }
    lc.cig.clear();
    lc.cig.extend(rec.cigar());
    let pos = rec.pos().max(0) as u32;
    let (clip, lclip, indel, net) = match parse_cigar(&lc.cig, pos, &mut lc.blocks, &mut lc.cuts) {
        Some(x) => x,
        None => {
            lc.stats.outcomes[outcome::NOT_EXPECTED_CIGAR] += 1;
            return;
        }
    };
    let mut fg = 0u8;
    if indel {
        fg |= flags::INDEL;
    }
    let (nh_one, xs) = if opts.long { place_strand_long(&rec) } else { nh_xs(&rec) };
    if !nh_one {
        fg |= flags::MULTI;
    }
    if fl & flag::PAIRED != 0 && fl & flag::PROPER_PAIR == 0 {
        fg |= flags::NONPROPER;
    }
    if fl & flag::SECONDARY != 0 {
        fg |= flags::SECONDARY;
    }
    if fl & flag::SUPPLEMENTARY != 0 {
        fg |= flags::SUPPL;
    }
    if clip > 0 {
        fg |= flags::CLIPPED;
    }
    // paired-end facts of this mate
    let mut pb = 0u8;
    if fl & flag::PAIRED != 0 {
        if fl & flag::MATE_UNMAPPED != 0 {
            pb |= pair::MATE_UNMAPPED;
        } else if rec.mate_ref_id() != rec.ref_id() {
            pb |= pair::MATE_OTHER_REF;
        }
    }
    // quality marks of this alignment
    let mut qb = qual::of_mapq(rec.mapq());
    if fl & flag::DUP != 0 {
        qb |= qual::DUP;
    }
    if fl & flag::QCFAIL != 0 {
        qb |= qual::QCFAIL;
    }
    // rMATS-style outcome (reporting only), in rMATS' decision order
    let o = if indel {
        outcome::NOT_EXPECTED_CIGAR
    } else if clip > 0 {
        outcome::CLIPPED
    } else if fg & flags::NONPROPER != 0 {
        outcome::NOT_PAIRED
    } else if fg & flags::MULTI != 0 {
        outcome::NOT_NH_1
    } else {
        outcome::USED
    };
    lc.stats.outcomes[o] += 1;
    if indel {
        lc.stats.outcomes[outcome::INDEL] += 1;
    }
    if fg & flags::SECONDARY != 0 {
        lc.stats.outcomes[outcome::SECONDARY] += 1;
    }
    if fg & flags::SUPPL != 0 {
        lc.stats.outcomes[outcome::SUPPL] += 1;
    }
    if fg & (flags::MULTI | flags::SUPPL) == flags::MULTI && lc.mode.multi {
        // every place of a multi-mapped read, its mates by the left one's start (`Sjc::multi`)
        let same = fl & flag::PAIRED != 0 && fl & flag::MATE_UNMAPPED == 0 && rec.mate_ref_id() == rec.ref_id();
        let key = if same { pos.min(rec.mate_pos().max(0) as u32) } else { pos };
        lc.multi.push((name_hash(rec.name()), rec.ref_id() as u32, key, (fl & flag::READ2 != 0) as u8, ori_code(fl), lc.blocks.clone()));
    }
    if fg & flags::SECONDARY != 0 && (lc.blocks.len() == 1 || opts.long) {
        // an unspliced secondary alignment is not kept: the primary of a multi-mapped read is (flags::MULTI); counted in the
        // outcomes only. Spliced ones stay: regtools (LeafCutter) counts their junctions
        return;
    }
    let mut f = Frag {
        ref_id: rec.ref_id() as u32,
        ori: ori_code(fl),
        xs,
        flags: fg,
        pair: pb,
        qual: qb,
        clip: clip.min((u16::MAX - 1) as u32) as u16,
        lclip: lclip.min((u16::MAX - 1) as u32) as u16,
        tail: if clip > 0 { tails(&rec, &lc.cig) } else { 0 },
        blocks: Blocks::from(&lc.blocks[..]),
        bc: 0,
        ind: if indel { Some(Box::new(Indel { net, cut: lc.cuts.clone() })) } else { None },
    };
    if let Some(bo) = &opts.bc {
        // barcode (STARsolo writes "-" for reads without a valid one)
        match rec.aux(bo.tag) {
            Some(Aux::Str(b)) if !b.is_empty() && b != b"-" => {
                f.bc = lc.ids.as_ref().expect("a barcode scan has ids").id(b, &mut lc.bc_cache);
                lc.n_off_list += (f.bc == 0) as u64;
            }
            _ => lc.n_no_bc += 1,
        }
        if f.bc == 0 {
            alleles(&rec, lc, &f);
            add_mate_or_pair(rec, opts, lc, first, f, pos, fl, fg);
            return;
        }
        if bo.umi_dedup {
            if let Some(Aux::Str(u)) = bo.umi_tag.and_then(|t| rec.aux(t)) {
                if u != b"-" {
                    // molecule = barcode + UMI + alignment (+ mate), seen again in this batch = PCR duplicate; its copies share a
                    // place, and a batch of a UMI scan holds whole places (`Work::whole_places`)
                    let mut h = 0xcbf29ce484222325u64;
                    let mut mix = |x: u64| h = (h ^ x).wrapping_mul(0x100000001b3).rotate_left(23);
                    mix(f.bc as u64);
                    u.iter().for_each(|&c| mix(c as u64));
                    mix(f.ref_id as u64);
                    mix(((fl & flag::READ1 != 0) as u64) | ((f.ori as u64) << 1));
                    f.blocks.iter().for_each(|b| {
                        mix(b.0 as u64);
                        mix(b.1 as u64)
                    });
                    if !lc.seen.insert(h) {
                        lc.n_umi_dup += 1;
                        return;
                    }
                    // MAPQ 255 is a unique place even with NH > 1: Cell Ranger gives it to a read on the exons of one gene only
                    let unique = fg & flags::MULTI == 0 || rec.mapq() == 255;
                    if (unique || opts.long) && fg & (flags::SECONDARY | flags::SUPPL) == 0 {
                        use std::hash::Hasher;
                        let mut h = he_hash::AHasher::default();
                        h.write(u);
                        h.write_u64((f.bc as u64) << 32 | f.ref_id as u64);
                        if opts.long {
                            lc.mols.push((h.finish(), f.clone()));
                        } else {
                            h.write_u8(f.ori);
                            lc.mols.push((h.finish(), Frag { flags: f.flags & !flags::MULTI, ..f.clone() }));
                        }
                    }
                }
            }
        }
    }
    alleles(&rec, lc, &f);
    add_mate_or_pair(rec, opts, lc, first, f, pos, fl, fg);
}

/// The bases of a record counted and, unless it has an insertion or deletion, linked to its pattern as `add` keys it, without the
/// bits pair resolution sets.
fn alleles(rec: &Record, lc: &mut Local, f: &Frag) {
    let Some(a) = lc.al.as_mut() else { return };
    a.add(rec, &lc.cig, f.bc);
    if a.linking() && f.flags & flags::INDEL == 0 {
        a.link(rec, &lc.cig, f.ref_id, || LKey { ori: f.ori, xs: if f.blocks.len() > 1 { f.xs } else { 0 }, flags: f.flags, pair: f.pair, qual: f.qual, clip: f.clip, blocks: f.blocks.to_vec(), bc: f.bc });
    }
}

/// A hash of a read name, eight bytes at a time (with the mates' starts in `MateKey`, it tells pairs apart).
pub(crate) fn name_hash(name: &[u8]) -> u64 {
    use std::hash::Hasher;
    let mut h = he_hash::AHasher::default();
    h.write(name);
    h.finish()
}

/// Pair resolution / table insert of one usable alignment (tail of `process`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_mate_or_pair(rec: Record, opts: &ScanOpts, lc: &mut Local, first: (i32, i32), f: Frag, pos: u32, fl: u16, fg: u8) {

    // merge candidates: clean proper pairs on one chromosome (all of them with the pair section)
    let clean = fg & (flags::NONPROPER | flags::SECONDARY | flags::SUPPL) == 0;
    if opts.mate_merge && clean && fl & flag::PAIRED != 0 && fl & flag::MATE_UNMAPPED == 0 && rec.mate_ref_id() == rec.ref_id() {
        let mpos = rec.mate_pos().max(0) as u32;
        let end = f.blocks.last().map(|b| b.1).unwrap_or(pos);
        let (h, r) = (name_hash(rec.name()), rec.ref_id() as u32);
        // a right mate finds its partner under (its partner's start, its own)
        if let Some(other) = lc.pending.remove(&(h, r, mpos, pos)) {
            resolve_pair(&mut lc.t, &mut lc.stats, &other, &f, lc.mode);
            return;
        }
        let is_left = mpos > pos || (mpos == pos && fl & flag::READ1 != 0);
        if (is_left && (end > mpos || lc.mode.pairs)) || mpos == pos {
            // the partner follows (same batch or a later one)
            // two alignments of one read with the same starts: the earlier one stays alone
            if let Some(old) = lc.pending.insert((h, r, pos, mpos), f) {
                add_mate(&mut lc.t, &old, lc.mode);
            }
            return;
        }
        if mpos < pos && rec.ref_id() == first.0 && (mpos as i32) <= first.1 {
            // the partner may be waiting in an earlier batch
            lc.unresolved.push(((h, r, mpos, pos), f));
            return;
        }
    }
    add_mate(&mut lc.t, &f, lc.mode);
}
