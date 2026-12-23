//! `flagstat` and `idxstats`: header counts where they are exact, else a fold over the primary alignments at mate level.
use super::primary;
use super::types::{Flagstat, Tally};
use crate::indexer::sjc::{flags, outcome, pair, qual, Sjc};

impl Tally {
    fn add(&mut self, flag: u8, mate: u8, ql: u8, n: u32) {
        let when = |on: bool| if on { n as u64 } else { 0 };
        self.primary += n as u64;
        self.multi += when(flag & flags::MULTI != 0);
        self.nonproper += when(flag & flags::NONPROPER != 0);
        self.duplicate += when(ql & qual::DUP != 0);
        self.mate_unmapped += when(mate & pair::MATE_UNMAPPED != 0);
        self.mate_other_ref += when(mate & pair::MATE_OTHER_REF != 0);
    }
    fn join(&mut self, o: &Tally) {
        self.primary += o.primary;
        self.multi += o.multi;
        self.nonproper += o.nonproper;
        self.duplicate += o.duplicate;
        self.mate_unmapped += o.mate_unmapped;
        self.mate_other_ref += o.mate_other_ref;
    }
}

/// The primary alignments of a sample by reference.
pub fn tally(s: &Sjc) -> Vec<Tally> {
    let (pol, parts) = (primary(), he_par::width());
    let none = || vec![Tally::default(); s.refs.len()];
    let mut all = pol.par_fold_splice(s, parts, none, |a, k, c, _| a[k.ref_id as usize].add(k.flags, k.pair, k.qual, c));
    all.extend(pol.par_fold_exon(s, parts, none, |a, k, c, _| a[k.ref_id as usize].add(k.flags, k.pair, k.qual, c)));
    all.iter().fold(none(), |mut a, p| {
        a.iter_mut().zip(p).for_each(|(x, y)| x.join(y));
        a
    })
}

/// Mapped records whose CIGAR the scan could not use: counted in the header, not stored.
pub fn unusable(s: &Sjc) -> u64 {
    // every stored alignment with an indel counts as an unexpected CIGAR too (the order of rMATS's outcomes)
    s.stats.outcomes[outcome::NOT_EXPECTED_CIGAR].saturating_sub(s.stats.outcomes[outcome::INDEL])
}

pub fn flagstat(s: &Sjc) -> Flagstat {
    let mut t = Tally::default();
    tally(s).iter().for_each(|x| t.join(x));
    let o = &s.stats.outcomes;
    let (records, secondary, supplementary) = (s.stats.n_records, o[outcome::SECONDARY], o[outcome::SUPPL]);
    let primary = records.saturating_sub(secondary + supplementary);
    // the flag "paired" is counted over all records and not stored with a pattern: it tells the primary ones only when all records or
    // none have it
    let paired = match s.stats.n_paired {
        0 => Some(0),
        n if n == records => Some(primary),
        _ => None,
    };
    let of_pairs = |n: u64| match paired {
        Some(0) => Some(0),
        Some(_) if s.pair_info => Some(n),
        _ => None,
    };
    Flagstat {
        records,
        primary,
        secondary,
        supplementary,
        mapped: records - o[outcome::UNMAPPED].min(records),
        primary_mapped: primary.saturating_sub(o[outcome::UNMAPPED]),
        duplicates: s.qual_info.then_some(t.duplicate),
        paired,
        properly_paired: of_pairs(t.primary - t.nonproper),
        both_mates_mapped: of_pairs(t.primary - t.mate_unmapped),
        singletons: s.pair_info.then_some(t.mate_unmapped),
        mate_other_ref: s.pair_info.then_some(t.mate_other_ref),
        multi: t.multi,
    }
}
