//! Junction admission: which junctions of the reads are features of the loci. A junction the annotation
//! holds (`jcdb`) is kept on any read; one it does not hold needs its own evidence, more the less of it the annotation knows (a new
//! pair of known sites, one new site, two new sites). A mild base filter against noise: the decision layer keeps its own rules.
//!
//! The rules read only per-junction statistics (`JStat`), so short-read scans (`.sjc`) and long-read scans (`.lsjc`) share them with
//! their own presets (`JunctionFilter::short_reads`, `JunctionFilter::long_reads`).
//!
//! Three levels of evidence, by what the caller gives (`locus::sjcs__loci`): the reads alone (no annotation: every junction is new
//! with no known site); + the annotation (`jcdb`: what it knows of each junction); + the genome (a fasta: the splice motif of each new
//! junction). The genome adds two rules: a new junction whose motif is canonical (GT-AG, GC-AG, AT-AC) only when read on the other
//! strand is on the wrong strand (a strand leak or a mis-assigned strand: dropped); one canonical on neither strand needs the stricter
//! `noncanonical` evidence (most are alignment artifacts; the minor non-canonical introns that are real carry many reads).

/// The splice motif of a junction (with a genome; `Unknown` without).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Motif {
    Unknown,
    /// canonical on its own strand
    Canonical,
    /// canonical only when read on the other strand
    OtherStrand,
    /// canonical on neither strand
    NonCanonical,
}

/// What the annotation knows of a junction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Known {
    /// the junction itself is annotated
    Annotated,
    /// both sites annotated, the pair is new (e.g. a skip of annotated exons)
    Pair,
    /// one site annotated
    OneSite,
    /// neither site annotated
    NoSite,
}

/// The evidence of a junction over the samples of a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JStat {
    pub known: Known,
    /// reads (observations) over every sample
    pub reads: f64,
    /// samples with at least one read
    pub samples: u32,
    /// distinct read offsets at the junction (a stack of duplicates has one)
    pub positions: u32,
    /// its reads over the reads of every junction at the busier of its two sites
    pub share: f64,
    /// reads of the same intron on the other strand (stranded libraries; 0 otherwise)
    pub other_strand: f64,
    pub motif: Motif,
    /// the sample with the most reads of the junction: its reads and its distinct offsets (the single-sample rule `JunctionFilter::one`)
    pub one: (f64, u32),
    /// that sample's share: the junction's reads in it over the reads of every junction at the busier of its two sites in it (only
    /// filled with the single-sample rule; 0 otherwise)
    pub one_share: f64,
}

/// The evidence a new junction needs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rule {
    pub min_reads: f64,
    pub min_positions: u32,
    pub min_samples: u32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionFilter {
    pub pair: Rule,
    pub one_site: Rule,
    pub no_site: Rule,
    /// a new junction holds at least this share of its busier site (0 = no rule)
    pub min_share: f64,
    /// a new junction whose two ends lie within this many bases of a stronger junction's ends (annotated, or >= `wobble_fold` x its
    /// reads) is an alignment shift of it (0 = no rule; long reads)
    pub wobble: i64,
    pub wobble_fold: f64,
    /// stranded libraries: a new junction whose intron has at least this many times its reads on the other strand is that junction
    /// leaked to this strand (a highly expressed gene, its antisense reads; 0 = no rule)
    pub leak_fold: f64,
    /// with a genome: a new junction canonical only on the other strand is dropped
    pub motif_strand: bool,
    /// with a genome: the evidence a new junction canonical on neither strand needs (on top of its class's rule)
    pub noncanonical: Rule,
    /// a second way in, the same for every sample (label-free): a new junction short of its class's reads, offsets or samples is kept
    /// when one sample alone holds `min_reads` at `min_positions` offsets (and twice that for one canonical on neither strand); the
    /// other rules (share, leak, motif strand, wobble) stay. A junction of one sample (a private event of one case) is then not lost to
    /// the pooled rule. None = off (the group runs: their junctions are shared by the groups)
    pub one: Option<Rule>,
}

/// Why a junction is left out.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Drop {
    Reads,
    Positions,
    Samples,
    Share,
    Wobble,
    Leak,
    MotifStrand,
}

impl Drop {
    pub fn name(self) -> &'static str {
        match self {
            Drop::Reads => "reads",
            Drop::Positions => "positions",
            Drop::Samples => "samples",
            Drop::Share => "share",
            Drop::Wobble => "wobble",
            Drop::Leak => "strand_leak",
            Drop::MotifStrand => "motif_other_strand",
        }
    }
}

impl JunctionFilter {
    /// Short reads: a new pair of known sites needs 2 reads at 2 offsets; one new site 3 reads at 2 offsets in 2 samples; two new sites
    /// 5 reads at 3 offsets in 2 samples; every new junction >= 0.2% of its busier site.
    pub fn short_reads() -> JunctionFilter {
        JunctionFilter {
            pair: Rule { min_reads: 2.0, min_positions: 2, min_samples: 1 },
            one_site: Rule { min_reads: 3.0, min_positions: 2, min_samples: 2 },
            no_site: Rule { min_reads: 5.0, min_positions: 3, min_samples: 2 },
            min_share: 0.002,
            wobble: 0,
            wobble_fold: 0.0,
            leak_fold: 10.0,
            motif_strand: true,
            noncanonical: Rule { min_reads: 10.0, min_positions: 4, min_samples: 2 },
            one: None,
        }
    }
    /// Long reads: one read spans a molecule, so offsets say little (one needed); more reads, and a new junction within 8 bases of a
    /// stronger one is taken for its alignment shift.
    pub fn long_reads() -> JunctionFilter {
        JunctionFilter {
            pair: Rule { min_reads: 2.0, min_positions: 1, min_samples: 1 },
            one_site: Rule { min_reads: 3.0, min_positions: 1, min_samples: 1 },
            no_site: Rule { min_reads: 5.0, min_positions: 1, min_samples: 1 },
            min_share: 0.005,
            wobble: 8,
            wobble_fold: 2.0,
            leak_fold: 10.0,
            motif_strand: true,
            noncanonical: Rule { min_reads: 10.0, min_positions: 1, min_samples: 2 },
            one: None,
        }
    }
    /// No rule: every junction with a read.
    pub fn none() -> JunctionFilter {
        let r = Rule { min_reads: 0.0, min_positions: 0, min_samples: 0 };
        JunctionFilter { pair: r, one_site: r, no_site: r, min_share: 0.0, wobble: 0, wobble_fold: 0.0, leak_fold: 0.0, motif_strand: false, noncanonical: r, one: None }
    }

    /// The rules of one junction alone (the wobble rule needs its neighbours: `wobble`).
    pub fn check(&self, s: &JStat) -> Option<Drop> {
        let mut r = match s.known {
            Known::Annotated => return None,
            Known::Pair => self.pair,
            Known::OneSite => self.one_site,
            Known::NoSite => self.no_site,
        };
        match s.motif {
            Motif::OtherStrand if self.motif_strand => return Some(Drop::MotifStrand),
            Motif::NonCanonical => {
                r = Rule { min_reads: r.min_reads.max(self.noncanonical.min_reads), min_positions: r.min_positions.max(self.noncanonical.min_positions), min_samples: r.min_samples.max(self.noncanonical.min_samples) };
            }
            _ => {}
        }
        if self.leak_fold > 0.0 && s.other_strand >= self.leak_fold * s.reads.max(1.0) {
            return Some(Drop::Leak);
        }
        let short = if s.reads < r.min_reads {
            Some(Drop::Reads)
        } else if s.positions < r.min_positions {
            Some(Drop::Positions)
        } else if s.samples < r.min_samples {
            Some(Drop::Samples)
        } else {
            None
        };
        let one_ok = self.one.is_some_and(|o| {
            let k = if s.motif == Motif::NonCanonical { 2.0 } else { 1.0 };
            s.one.0 >= k * o.min_reads && s.one.1 as f64 >= k * o.min_positions as f64
        });
        // with the single-sample rule the share is also read in that sample: a private junction is not diluted by the samples
        // that lack it (pooled, its share falls with every sample added)
        let share = if self.one.is_some() { s.share.max(s.one_share) } else { s.share };
        if short.is_some() && !one_ok {
            short
        } else if self.min_share > 0.0 && share < self.min_share {
            Some(Drop::Share)
        } else {
            None
        }
    }

    /// The wobble rule over the junctions of one chromosome and strand, `j` = (js, je, reads, annotated) sorted by js: true for a new
    /// junction whose ends both lie within `wobble` bases of a stronger junction's (annotated, or >= `wobble_fold` x its reads).
    pub fn wobble(&self, j: &[(i64, i64, f64, bool)]) -> Vec<bool> {
        let mut out = vec![false; j.len()];
        if self.wobble <= 0 {
            return out;
        }
        let w = self.wobble;
        for (k, &(s, e, r, ann)) in j.iter().enumerate() {
            if ann {
                continue;
            }
            let from = j.partition_point(|x| x.0 < s - w);
            for (i, x) in j.iter().enumerate().skip(from) {
                if x.0 > s + w {
                    break;
                }
                if i == k || (x.0 == s && x.1 == e) {
                    continue;
                }
                if (x.1 - e).abs() <= w && (x.3 || x.2 >= self.wobble_fold * r) {
                    out[k] = true;
                    break;
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn st(known: Known, reads: f64, samples: u32, positions: u32, share: f64) -> JStat {
        JStat { known, reads, samples, positions, share, other_strand: 0.0, motif: Motif::Unknown, one: (reads, positions), one_share: share }
    }

    #[test]
    fn annotated_junctions_stay_on_one_read() {
        assert_eq!(JunctionFilter::short_reads().check(&st(Known::Annotated, 1.0, 1, 1, 0.0)), None);
    }

    #[test]
    fn new_junctions_need_more_the_less_is_known() {
        let f = JunctionFilter::short_reads();
        assert_eq!(f.check(&st(Known::Pair, 2.0, 1, 2, 0.1)), None);
        assert_eq!(f.check(&st(Known::OneSite, 3.0, 1, 2, 0.1)), Some(Drop::Samples));
        assert_eq!(f.check(&st(Known::NoSite, 20.0, 3, 1, 0.1)), Some(Drop::Positions));
        assert_eq!(f.check(&st(Known::NoSite, 5.0, 2, 3, 0.1)), None);
        assert_eq!(f.check(&st(Known::Pair, 30.0, 3, 9, 0.001)), Some(Drop::Share));
    }

    #[test]
    fn a_private_junction_keeps_its_own_share() {
        // one sample holds the new site at 46% of its site; pooled over many samples that lack it the share is 0.08%
        let mut s = st(Known::OneSite, 114.0, 1, 60, 0.0008);
        s.one_share = 0.46;
        let mut f = JunctionFilter::short_reads();
        assert_eq!(f.check(&s), Some(Drop::Samples));
        f.one = Some(Rule { min_reads: 5.0, min_positions: 3, min_samples: 1 });
        assert_eq!(f.check(&s), None);
        // without a share in its own sample either, it still goes
        s.one_share = 0.001;
        assert_eq!(f.check(&s), Some(Drop::Share));
    }

    #[test]
    fn long_reads_drop_a_shifted_copy() {
        let f = JunctionFilter::long_reads();
        // annotated (1000, 2000); a new one 3 bp off with few reads; a new one far away
        let j = vec![(997, 2000, 4.0, false), (1000, 2000, 50.0, true), (5000, 6000, 4.0, false)];
        assert_eq!(f.wobble(&j), vec![true, false, false]);
        assert_eq!(JunctionFilter::short_reads().wobble(&j), vec![false, false, false]);
    }

    #[test]
    fn a_copy_on_the_other_strand_is_a_leak() {
        let f = JunctionFilter::short_reads();
        let mut s = st(Known::Pair, 200.0, 3, 40, 0.5);
        assert_eq!(f.check(&s), None);
        s.other_strand = 5000.0;
        assert_eq!(f.check(&s), Some(Drop::Leak));
        s.known = Known::Annotated;
        assert_eq!(f.check(&s), None);
    }

    #[test]
    fn the_motif_drops_the_wrong_strand_and_asks_more_of_a_noncanonical() {
        let f = JunctionFilter::short_reads();
        let mut s = st(Known::Pair, 6.0, 2, 3, 0.5);
        s.motif = Motif::Canonical;
        assert_eq!(f.check(&s), None);
        s.motif = Motif::OtherStrand;
        assert_eq!(f.check(&s), Some(Drop::MotifStrand));
        s.motif = Motif::NonCanonical;
        assert_eq!(f.check(&s), Some(Drop::Reads));
        s.known = Known::Annotated;
        assert_eq!(f.check(&s), None);
    }

    #[test]
    fn one_sample_alone_can_admit_a_new_junction() {
        let mut f = JunctionFilter::short_reads();
        // a new site read 6 times at 3 offsets, all in one sample: the pooled rule asks for 2 samples
        let mut s = st(Known::OneSite, 6.0, 1, 3, 0.1);
        assert_eq!(f.check(&s), Some(Drop::Samples));
        f.one = Some(Rule { min_reads: 5.0, min_positions: 3, min_samples: 1 });
        assert_eq!(f.check(&s), None);
        s.one = (4.0, 3);
        assert_eq!(f.check(&s), Some(Drop::Samples));
        // the share rule stays
        s = st(Known::OneSite, 6.0, 1, 3, 0.001);
        assert_eq!(f.check(&s), Some(Drop::Share));
    }
}
