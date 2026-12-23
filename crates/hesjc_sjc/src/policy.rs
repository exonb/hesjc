//! Read policies: which patterns of a `.sjc` a view uses.
//! The scan keeps everything; each view selects with a policy, so changing a policy never
//! needs a rescan.
use crate::strand::read_strand;
use crate::types::{flags, ExKey, Level, LibType, ReadPolicy, Rec, RefRegions, Sjc, SpKey, Tab};

impl ReadPolicy {
    /// rMATS compatible: NH = 1, proper pair, no indel, optional clipping. [R-C-0]
    pub fn rmats(lib: LibType, read_length: Option<i64>, allow_clipping: bool, corrected: bool) -> ReadPolicy {
        let mut allow = if allow_clipping { flags::CLIPPED } else { 0 };
        if corrected {
            allow |= flags::INDEL;
        }
        ReadPolicy { level: if corrected { Level::Fragment } else { Level::Mate }, allow, read_length, lib, pair_deny: 0, qual_deny: 0 }
    }
    /// Existence of a junction (fusion structure gate): any uniquely aligned spliced read (NH = 1), whatever its length, clipping,
    /// indels or pairing; no multi-mapped, secondary or supplementary alignment (they place reads on paralogous sites).
    pub fn existence(lib: LibType) -> ReadPolicy {
        ReadPolicy { level: Level::Mate, allow: flags::INDEL | flags::NONPROPER | flags::CLIPPED, read_length: None, lib, pair_deny: 0, qual_deny: 0 }
    }
    /// regtools `junctions extract`: every mapped alignment except supplementary ones (secondary inclusion: `with_secondary`;
    /// the `.sjc` keeps the spliced secondary alignments, the ones that count here). [R-LC-J1]
    pub fn regtools(lib: LibType, with_secondary: bool, corrected: bool) -> ReadPolicy {
        let mut allow = flags::INDEL | flags::MULTI | flags::NONPROPER | flags::CLIPPED;
        if with_secondary {
            allow |= flags::SECONDARY;
        }
        ReadPolicy { level: if corrected { Level::Fragment } else { Level::Mate }, allow, read_length: None, lib, pair_deny: 0, qual_deny: 0 }
    }
    /// Unique fragments: merged mate pairs count once, unique primary alignments, indels / clipping / non-proper pairs allowed.
    pub fn unique_fragments(lib: LibType) -> ReadPolicy {
        ReadPolicy { level: Level::Fragment, allow: flags::INDEL | flags::NONPROPER | flags::CLIPPED, read_length: None, lib, pair_deny: 0, qual_deny: 0 }
    }

    /// Unique pairs (`Level::Pair`): every pair once, the flags of `unique_fragments`. The policy does not look at the file:
    /// callers check `Sjc::has_pairs` (and rescan with pairs / run `hesjc scan pairs`, or take another level) before using it.
    pub fn unique_pairs(lib: LibType) -> ReadPolicy {
        ReadPolicy { level: Level::Pair, ..Self::unique_fragments(lib) }
    }

    /// `f`: flags of the pattern; `merged_pattern`: a pattern of both mates (fragment or pair section)
    fn flags_ok(&self, f: u8, merged_pattern: bool) -> bool {
        // a mate counted through its fragment
        if !merged_pattern && self.level != Level::Mate && f & flags::MERGED != 0 {
            return false;
        }
        // INCONS: ignored unless the policy lists it in `allow` (then such mates are rejected)
        if !merged_pattern && f & flags::INCONS != 0 && self.allow & flags::INCONS != 0 {
            return false;
        }
        (f & !flags::MERGED & !flags::INCONS) & !self.allow == 0
    }

    /// Strand requirement of an accepted splice pattern, or None when rejected.
    /// Inner `None` = usable for either strand.
    pub fn splice(&self, k: &SpKey) -> Option<Option<u8>> {
        if !self.flags_ok(k.flags, k.merged()) || k.pair & self.pair_deny != 0 || k.qual & self.qual_deny != 0 {
            return None;
        }
        if let Some(rl) = self.read_length {
            if !k.len_ok(rl) {
                return None;
            }
        }
        read_strand(k.ori, self.lib).ok()
    }

    pub fn exon(&self, k: &ExKey) -> Option<Option<u8>> {
        if !self.flags_ok(k.flags, k.merged()) || k.pair & self.pair_deny != 0 || k.qual & self.qual_deny != 0 {
            return None;
        }
        if let Some(rl) = self.read_length {
            if !k.len_ok(rl) {
                return None;
            }
        }
        read_strand(k.ori, self.lib).ok()
    }

    /// The splice tables a policy reads: mate level, plus the fragment table for `Fragment`; the fragment and pair tables for
    /// `Pair`.
    pub fn splice_tables<'a>(&self, s: &'a Sjc) -> Vec<&'a Tab<SpKey>> {
        match self.level {
            Level::Mate => vec![&s.splice],
            Level::Fragment => vec![&s.splice, &s.fsplice],
            Level::Pair => vec![&s.fsplice, s.fpair()],
        }
    }
    /// `splice_tables` of one reference: for tasks that take a reference each (of the pairs only those are made).
    pub fn splice_tables_of(&self, s: &Sjc, r: u32) -> Vec<Tab<SpKey>> {
        match self.level {
            Level::Mate => vec![s.splice.of_ref(r)],
            Level::Fragment => vec![s.splice.of_ref(r), s.fsplice.of_ref(r)],
            Level::Pair => vec![s.fsplice.of_ref(r), s.fpair_of(r)],
        }
    }
    pub fn exon_tables<'a>(&self, s: &'a Sjc) -> Vec<&'a Tab<ExKey>> {
        match self.level {
            Level::Mate => vec![&s.exon],
            Level::Fragment => vec![&s.exon, &s.fexon],
            Level::Pair => vec![&s.fexon, &s.fpair_ex],
        }
    }

    /// Iterate accepted splice patterns: (key, count, strand requirement).
    pub fn iter_splice<'a>(&'a self, s: &'a Sjc) -> impl Iterator<Item = (SpKey, u32, Option<u8>)> + 'a {
        self.splice_tables(s).into_iter().flat_map(|t| t.iter()).filter_map(move |(k, c)| self.splice(&k).map(|st| (k, c, st)))
    }
    /// The accepted splice patterns of one sample, scanned in parallel: the tables are cut into block ranges (about `parts` per
    /// table), each range folds its patterns into its own accumulator from `init`; the accumulators come back in table order.
    /// Parallel within a sample, so a scan is not limited to one core per sample.
    pub fn par_fold_splice<A: Send>(&self, s: &Sjc, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &SpKey, u32, Option<u8>) + Sync) -> Vec<A> {
        let ranges: Vec<(&Tab<SpKey>, usize, usize)> = self.splice_tables(s).into_iter().flat_map(|t| t.block_ranges(parts).into_iter().map(move |(a, b)| (t, a, b))).collect();
        he_par::map(&ranges, |&(t, b0, b1)| {
                let mut acc = init();
                let mut buf = Vec::new();
                for b in b0..b1 {
                    t.decode_block(b, &mut buf);
                    for (k, c) in &buf {
                        if let Some(st) = self.splice(k) {
                            f(&mut acc, k, *c, st);
                        }
                    }
                }
                acc
            })
    }
    /// `par_fold_splice` over the blocks overlapping `reg` only (a block whose patterns all lie outside the regions, by its span in
    /// the block index, is not decoded). The patterns of the blocks read are all passed on: the caller keeps those it wants.
    pub fn par_fold_splice_in<A: Send>(&self, s: &Sjc, reg: &RefRegions, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &SpKey, u32, Option<u8>) + Sync) -> Vec<A> {
        fold_blocks_in(&self.splice_tables(s), reg, parts, init, |acc, k, c| {
            if let Some(st) = self.splice(k) {
                f(acc, k, c, st);
            }
        })
    }
    /// `par_fold_exon` over the blocks overlapping `reg` only (`par_fold_splice_in`).
    pub fn par_fold_exon_in<A: Send>(&self, s: &Sjc, reg: &RefRegions, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &ExKey, u32, Option<u8>) + Sync) -> Vec<A> {
        fold_blocks_in(&self.exon_tables(s), reg, parts, init, |acc, k, c| {
            if let Some(st) = self.exon(k) {
                f(acc, k, c, st);
            }
        })
    }
    /// `par_fold_splice` for the accepted exon (unspliced) patterns.
    pub fn par_fold_exon<A: Send>(&self, s: &Sjc, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &ExKey, u32, Option<u8>) + Sync) -> Vec<A> {
        let ranges: Vec<(&Tab<ExKey>, usize, usize)> = self.exon_tables(s).into_iter().flat_map(|t| t.block_ranges(parts).into_iter().map(move |(a, b)| (t, a, b))).collect();
        he_par::map(&ranges, |&(t, b0, b1)| {
                let mut acc = init();
                let mut buf = Vec::new();
                for b in b0..b1 {
                    t.decode_block(b, &mut buf);
                    for (k, c) in &buf {
                        if let Some(st) = self.exon(k) {
                            f(&mut acc, k, *c, st);
                        }
                    }
                }
                acc
            })
    }
    pub fn iter_exon<'a>(&'a self, s: &'a Sjc) -> impl Iterator<Item = (ExKey, u32, Option<u8>)> + 'a {
        self.exon_tables(s).into_iter().flat_map(|t| t.iter()).filter_map(move |(k, c)| self.exon(&k).map(|st| (k, c, st)))
    }
}

/// The blocks of `tables` that overlap `reg` (by their spans), folded in about `parts` parallel ranges
fn fold_blocks_in<K: Rec + Sync + Send, A: Send>(tables: &[&Tab<K>], reg: &RefRegions, parts: usize, init: impl Fn() -> A + Sync, f: impl Fn(&mut A, &K, u32) + Sync) -> Vec<A> {
    let sel: Vec<(usize, usize)> = tables.iter().enumerate().flat_map(|(ti, t)| t.blocks().iter().enumerate().filter(|(_, b)| reg.hits(b.ref_id, b.lo, b.hi)).map(move |(b, _)| (ti, b))).collect();
    if sel.is_empty() {
        return Vec::new();
    }
    let sz = sel.len().div_ceil(parts.max(1)).max(1);
    let chunks: Vec<&[(usize, usize)]> = sel.chunks(sz).collect();
    he_par::map(&chunks, |chunk| {
            let mut acc = init();
            let mut buf = Vec::new();
            for &(ti, b) in chunk.iter() {
                tables[ti].decode_block(b, &mut buf);
                for (k, c) in &buf {
                    f(&mut acc, k, *c);
                }
            }
            acc
    })
}
