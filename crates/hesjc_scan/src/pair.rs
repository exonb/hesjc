//! Mate pairs: merged into one fragment when they overlap and agree, else (with the pair section) once as the union of their
//! blocks. [S-M1 - S-M3]
use crate::types::{AsmStage, Blocks, Frag, Loose, MateKey, Mode, Mol, MolKey, Pairer, Part, Tables};
use he_hash::AHashMap;
use hesjc_sjc::{flags, outcome, ScanStats, MERGED_CLIP};
use crate::tables::*;
use std::collections::{BTreeMap, BTreeSet};

impl Pairer {
    /// pairer `k` of `np`
    pub(crate) fn new(mode: Mode, asm: AsmStage, k: usize, np: usize) -> Pairer {
        Pairer { t: Tables::default(), st: ScanStats::default(), held: AHashMap::default(), starts: BTreeMap::new(), due: BTreeSet::new(), mols: AHashMap::default(), next: 0, k, np, n: 0, mode, asm }
    }
    /// its part of batch `seq` to the assembler
    fn send(&mut self, seq: u64, bound: Option<(u32, u32)>) {
        let i = seq * (self.np as u64 + 1) + 1 + self.k as u64;
        self.asm.send(i, Part { seq, pairer: true, bound, counts: tables__counts(&mut self.t) });
    }
}

/// A held mate's key: (name, reference, its start, its partner's). It is let go.
fn unhold(p: &mut Pairer, k: &MateKey) {
    p.due.remove(&((k.1, k.3), *k));
    let e = p.starts.get_mut(&(k.1, k.2)).expect("held start");
    *e -= 1;
    if *e == 0 {
        p.starts.remove(&(k.1, k.2));
    }
}

/// One batch's loose mates: a right mate takes its held partner from an earlier batch (else it stays alone), a held mate waits for
/// its partner (another held mate with the same key meets it at once); a held mate whose partner's position lies before the
/// start of this batch stays alone (its partner was dropped before pairing, e.g. by its CIGAR).
fn take(p: &mut Pairer, l: Loose) {
    p.n += l.rights.len() + l.held.len();
    let mode = p.mode;
    while let Some(&(_, k)) = p.due.first().filter(|x| x.0 < l.start) {
        unhold(p, &k);
        if let Some(o) = p.held.remove(&k) {
            add_mate(&mut p.t, &o, mode);
        }
    }
    for (k, f) in l.rights {
        match p.held.remove(&k) {
            Some(o) => {
                unhold(p, &k);
                resolve_pair(&mut p.t, &mut p.st, &o, &f, mode)
            }
            None => add_mate(&mut p.t, &f, mode),
        }
    }
    for (k, f) in l.held {
        match p.held.remove(&k) {
            Some(o) => {
                unhold(p, &k);
                resolve_pair(&mut p.t, &mut p.st, &o, &f, mode)
            }
            None => {
                *p.starts.entry((k.1, k.2)).or_insert(0) += 1;
                p.due.insert(((k.1, k.3), k));
                p.held.insert(k, f);
            }
        }
    }
}

/// A read this far past the end of a molecule starts another one: beyond the introns a molecule's reads are apart by, near enough
/// that two molecules of a cell with one UMI hardly ever meet.
const MOL_GAP: u32 = 100_000;

/// The reads of one batch with a UMI: each joins its molecule (the reads of one barcode, UMI and strand near each other: the copies
/// of a molecule are cut at different places after amplification, so its reads lie along the transcript); the molecules this batch
/// starts too far past are counted. A molecule goes once into the pair section: the union of its reads' blocks; of long reads the
/// one with the most junctions, then the most aligned bases, as it is. Returns the first start of those still open.
fn take_mols(p: &mut Pairer, start: (u32, u32), v: Vec<(MolKey, Frag)>) -> Option<(u32, u32)> {
    let long = p.mode.long;
    let size = |f: &Frag| (f.blocks.len(), f.blocks.iter().map(|b| b.1 - b.0).sum::<u32>());
    let t = &mut p.t;
    p.mols.retain(|_, m| {
        let open = m.f.ref_id == start.0 && start.1 <= m.end.saturating_add(MOL_GAP);
        if !open {
            add(t, PAIRS, &m.f, &m.f.blocks, 0);
        }
        open
    });
    for (k, f) in v {
        let end = f.blocks.last().map_or(0, |b| b.1);
        match p.mols.get_mut(&k) {
            Some(m) if f.blocks[0].0 <= m.end.saturating_add(MOL_GAP) => {
                m.end = m.end.max(end);
                if !long {
                    let blocks = union(&m.f.blocks, &f.blocks);
                    m.f = Frag { blocks, ..pair_frag(&m.f, &f, false) };
                } else if size(&f) > size(&m.f) {
                    m.f = f;
                }
            }
            _ => {
                let one = if long { f } else { Frag { blocks: f.blocks.clone(), ..pair_frag(&f, &f, false) } };
                if let Some(m) = p.mols.insert(k, Mol { f: one, end }) {
                    add(t, PAIRS, &m.f, &m.f.blocks, 0);
                }
            }
        }
    }
    p.mols.values().map(|m| (m.f.ref_id, m.f.blocks[0].0)).min()
}

/// The pairer stage (`Pairer`, the read names hashed to it): the batches in file order; after each its patterns go to the assembler
/// with the first start still held (no pattern it makes later leads before it).
pub(crate) fn pair_batch(p: &mut Pairer, mut l: Loose) {
    let seq = l.seq;
    let open = take_mols(p, l.start, std::mem::take(&mut l.mols));
    take(p, l);
    let bound = p.starts.keys().next().copied().into_iter().chain(open).min();
    p.send(seq, bound);
    p.next = seq + 1;
}

/// The end of the scan (after the stage's `flush`: a failed scan leaves gaps among the batches): what is still held stays alone;
/// the last part goes to the assembler.
pub(crate) fn pair_finish(p: &mut Pairer) {
    let mode = p.mode;
    for f in std::mem::take(&mut p.held).into_values() {
        add_mate(&mut p.t, &f, mode);
    }
    take_mols(p, (u32::MAX, 0), Vec::new());
    p.starts.clear();
    p.due.clear();
    p.send(p.next, None);
}

/// The blocks of two mates (each sorted) as one sorted list, overlapping or touching blocks joined.
pub fn union_blocks(a: &[(u32, u32)], b: &[(u32, u32)]) -> Vec<(u32, u32)> {
    union(a, b).to_vec()
}

fn union(a: &[(u32, u32)], b: &[(u32, u32)]) -> Blocks {
    let mut out = Blocks::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let x = if j == b.len() || (i < a.len() && a[i] <= b[j]) {
            i += 1;
            a[i - 1]
        } else {
            j += 1;
            b[j - 1]
        };
        match out.last_mut() {
            Some(l) if x.0 <= l.1 => l.1 = l.1.max(x.1),
            _ => out.push(x),
        }
    }
    out
}

/// The gaps between a mate's blocks (its junctions).
fn gaps(v: &[(u32, u32)]) -> impl Iterator<Item = (u32, u32)> + '_ {
    v.windows(2).map(|w| (w[0].1, w[1].0))
}

/// A gap of `a` covered by aligned bases of `b`.
fn covers(a: &[(u32, u32)], b: &[(u32, u32)]) -> bool {
    gaps(a).any(|g| b.iter().any(|x| x.0 < g.1 && x.1 > g.0))
}

/// Union of the blocks of two mates; None when they contradict each other or do not form a
/// connected fragment (every gap of the union has to be a junction of one of the mates).
pub fn merge_blocks(a: &[(u32, u32)], b: &[(u32, u32)]) -> Option<Blocks> {
    if contradict(a, b) {
        return None;
    }
    let out = union(a, b);
    if gaps(&out).any(|g| !gaps(a).any(|x| x == g) && !gaps(b).any(|x| x == g)) {
        return None;
    }
    Some(out)
}

/// One pattern for both mates of a pair (merged fragment or unmerged pair): their flags that hold for the pair, `incons` added;
/// the strands combined; no read length (`MERGED_CLIP`: read-length filters do not apply) and no indels.
pub(crate) fn pair_frag(a: &Frag, b: &Frag, incons: bool) -> Frag {
    Frag {
        ref_id: a.ref_id,
        ori: if a.ori == b.ori { a.ori } else { 0 },
        xs: if a.xs == b.xs || b.xs == 0 { a.xs } else if a.xs == 0 { b.xs } else { 0 },
        flags: ((a.flags | b.flags) & (flags::INDEL | flags::CLIPPED | flags::MULTI)) | if incons { flags::INCONS } else { 0 },
        pair: 0,
        qual: a.qual | b.qual,
        clip: MERGED_CLIP,
        lclip: 0,
        tail: a.tail | b.tail,
        blocks: Blocks::default(),
        bc: a.bc,
        ind: None,
    }
}

/// The scan without the pair section resolves this pair: it holds the left mate for its partner only when the mates overlap
/// (or start together); the other pairs stay two plain mates. Kept with `pairs` too, so that the four read tables do not
/// depend on it.
pub(crate) fn overlap_pair(a: &Frag, b: &Frag) -> bool {
    let (l, r) = if a.blocks[0].0 <= b.blocks[0].0 { (a, b) } else { (b, a) };
    l.blocks[0].0 == r.blocks[0].0 || l.blocks.last().map_or(0, |x| x.1) > r.blocks[0].0
}

/// Resolve a mate pair: merged fragment + both mates tagged MERGED, or both mates alone. With the pair section (`mode.pairs`)
/// a pair on one reference that is not merged also goes once into it: the union of the mates' blocks, `fpair` when it has
/// gaps (junctions or the unread insert), `fpair_ex` when it is one stretch (e.g. mates that contradict each other), so a
/// pair-level reader counts every pair once, as DEXSeq's counter does.
pub(crate) fn resolve_pair(t: &mut Tables, stats: &mut ScanStats, a: &Frag, b: &Frag, mode: Mode) {
    let same_ref = a.ref_id == b.ref_id;
    let resolved = same_ref && overlap_pair(a, b);
    if resolved {
        if let Some(m) = merge_blocks(&a.blocks, &b.blocks) {
            if !mode.only_pairs {
                // INCONS on a fragment: both mates carry >= 2 junctions (EPBAM ignores the introns of the pair)
                let f = pair_frag(a, b, nj(&a.blocks) >= 2 && nj(&b.blocks) >= 2);
                add(t, FRAGS, &f, &m, 0);
                add_mate_as(t, a, flags::MERGED, mode);
                add_mate_as(t, b, flags::MERGED, mode);
            }
            stats.outcomes[outcome::MATE_MERGED] += 1;
            return;
        }
    }
    let incons = same_ref && (contradict(&a.blocks, &b.blocks) || (nj(&a.blocks) >= 2 && nj(&b.blocks) >= 2));
    if mode.pairs && same_ref {
        add(t, PAIRS, &pair_frag(a, b, incons), &union(&a.blocks, &b.blocks), 0);
    }
    let or = if resolved && incons { flags::INCONS } else { 0 };
    add_mate_as(t, a, or, mode);
    add_mate_as(t, b, or, mode);
}

/// Number of junctions (gaps between blocks) of a mate.
pub(crate) fn nj(b: &[(u32, u32)]) -> usize {
    b.len().saturating_sub(1)
}

/// One mate has an intron that the other mate covers with aligned bases (the pair is inconsistent).
pub(crate) fn contradict(a: &[(u32, u32)], b: &[(u32, u32)]) -> bool {
    covers(a, b) || covers(b, a)
}
