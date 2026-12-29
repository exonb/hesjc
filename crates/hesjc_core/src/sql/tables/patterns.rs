//! The views of the read patterns: `junctions`, `reads`, `depth`. A unit is one chromosome of one sample: each of its blocks that can
//! matter is decoded once.
use super::{columns, over, records, strand};
use crate::indexer::sjc::{strand_of, ReadPolicy};
use crate::sql::types::*;

pub(super) mod junctions {
    use super::*;

    columns! {
        SAMPLE Text "sample" "name of the file"
        CHROM Text "chrom" "chromosome, as the file names it"
        START Int "start" "first base of the intron (0-based)"
        END Int "end" "end of the intron (exclusive)"
        STRAND Text "strand" "+ or -: what most of its reads show (splice motif, else the library type); . when they do not"
        READS Int "reads" "fragments with this junction"
        LENGTH Int "length" "end - start"
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) {
        let (p, pol) = (&x.set.samples[u.s], ReadPolicy::coverage());
        let chrom = &p.sjc.refs[u.r].0;
        let Some(at) = x.at(chrom) else { return };
        // fragments: all, on +, on -
        let mut got: he_hash::AHashMap<(u32, u32), [u64; 3]> = Default::default();
        for t in pol.splice_tables(&p.sjc) {
            for (k, c) in records(x, t, u.r, &at, f.want).filter(|r| pol.splice(&r.0).is_some()) {
                let st = strand_of(k.xs, k.ori, p.lib);
                for &(a, b) in k.j.iter().filter(|j| x.reaches(&at, j.0 as i64, j.1 as i64)) {
                    let n = got.entry((a, b)).or_default();
                    n[0] += c as u64;
                    match st {
                        b'+' => n[1] += c as u64,
                        b'-' => n[2] += c as u64,
                        _ => {}
                    }
                }
            }
        }
        let mut v: Vec<_> = got.into_iter().collect();
        v.sort_unstable();
        for ((a, b), n) in v {
            let more = f.take(|c| match c {
                SAMPLE => Val::Str(&p.name),
                CHROM => Val::Str(chrom),
                START => Val::Int(a as i64),
                END => Val::Int(b as i64),
                STRAND => strand(match n[1].cmp(&n[2]) {
                    std::cmp::Ordering::Greater => b'+',
                    std::cmp::Ordering::Less => b'-',
                    _ => b'.',
                }),
                READS => Val::Int(n[0] as i64),
                LENGTH => Val::Int(b as i64 - a as i64),
                _ => unreachable!("a column of the table"),
            });
            if !more {
                return;
            }
        }
    }
}

pub(super) mod reads {
    use super::*;
    use crate::indexer::sjc::{flags, pair, qual, tail, ExKey, SpKey};

    columns! {
        SAMPLE Text "sample" "name of the file"
        CHROM Text "chrom" "chromosome, as the file names it"
        START Int "start" "first aligned base (0-based)"
        END Int "end" "end of the alignment (exclusive)"
        INTRONS Text "introns" "its introns as start-end;start-end; empty: unspliced"
        JUNCTIONS Int "junctions" "number of introns"
        STRAND Text "strand" "+ or - by the splice motif, else by the library type of the sample; . unknown"
        READS Int "reads" "fragments with this pattern and these marks"
        MERGED Int "merged" "1: a merged pair of overlapping mates, 0: one read"
        MULTI Int "multi" "1: multi-mapped"
        SECONDARY Int "secondary" "1: a secondary alignment (only spliced ones are stored)"
        SUPPL Int "supplementary" "1: a supplementary alignment"
        NONPROPER Int "nonproper" "1: a paired read, not in a proper pair"
        INDEL Int "indel" "1: with an insertion or deletion"
        CLIPPED Int "clipped" "1: with clipped bases"
        INCONS Int "inconsistent" "1: the mates contradict each other"
        MATE_UNMAPPED Int "mate_unmapped" "1: the mate is unmapped (empty: not recorded)"
        MATE_OTHER Int "mate_other_ref" "1: the mate lies on another chromosome (empty: not recorded)"
        DUP Int "duplicate" "1: marked as a duplicate in the BAM file (empty: not recorded)"
        QCFAIL Int "qcfail" "1: marked as failing quality checks (empty: not recorded)"
        MAPQ Int "mapq" "mapping quality is at least 30, 10, 1 or 0 (empty: not recorded)"
        CLIP_BEFORE Int "clip_before" "clipped bases before the alignment (empty: not recorded, or a merged pair)"
        CLIP_AFTER Int "clip_after" "clipped bases after the alignment (empty: not recorded, or a merged pair)"
        POLY_A Int "poly_a" "1: the soft clip after the alignment is a run of A (a '+' poly(A) tail; of a merged pair: of a mate) (empty: not recorded)"
        POLY_T Int "poly_t" "1: the soft clip before the alignment is a run of T (a '-' poly(A) tail; of a merged pair: of a mate) (empty: not recorded)"
    }

    /// a pattern of either kind
    struct Read {
        start: i64,
        end: i64,
        j: Vec<(u32, u32)>,
        /// xs, ori, flags, pair, qual
        marks: [u8; 5],
        /// clip, lclip, tail
        clip: (u16, u16, u8),
        merged: bool,
        n: u32,
    }

    fn of_spliced((k, n): (SpKey, u32)) -> Read {
        Read { start: k.start0(), end: k.end0(), marks: [k.xs, k.ori, k.flags, k.pair, k.qual], clip: (k.clip, k.lclip, k.tail), merged: k.merged(), j: k.j.to_vec(), n }
    }
    fn of_exon((k, n): (ExKey, u32)) -> Read {
        Read { start: k.start0 as i64, end: k.end0(), marks: [0, k.ori, k.flags, k.pair, k.qual], clip: (k.clip, k.lclip, k.tail), merged: k.merged(), j: Vec::new(), n }
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) {
        let p = &x.set.samples[u.s];
        let (s, chrom) = (&p.sjc, &p.sjc.refs[u.r].0);
        let Some(at) = x.at(chrom) else { return };
        let val = |r: &Read, c: usize| {
            let [xs, ori, fl, pr, ql] = r.marks;
            let bit = |b: u8, m: u8| Val::Int((b & m != 0) as i64);
            let known = |is: bool, v: Val<'s>| if is { v } else { Val::Null };
            match c {
                SAMPLE => Val::Str(&p.name),
                CHROM => Val::Str(chrom),
                START => Val::Int(r.start),
                END => Val::Int(r.end),
                INTRONS if r.j.is_empty() => Val::Null,
                INTRONS => Val::Text(r.j.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(";").into()),
                JUNCTIONS => Val::Int(r.j.len() as i64),
                STRAND => strand(strand_of(xs, ori, p.lib)),
                READS => Val::Int(r.n as i64),
                MERGED => Val::Int(r.merged as i64),
                MULTI => bit(fl, flags::MULTI),
                SECONDARY => bit(fl, flags::SECONDARY),
                SUPPL => bit(fl, flags::SUPPL),
                NONPROPER => bit(fl, flags::NONPROPER),
                INDEL => bit(fl, flags::INDEL),
                CLIPPED => bit(fl, flags::CLIPPED),
                INCONS => bit(fl, flags::INCONS),
                MATE_UNMAPPED => known(s.pair_info, bit(pr, pair::MATE_UNMAPPED)),
                MATE_OTHER => known(s.pair_info, bit(pr, pair::MATE_OTHER_REF)),
                DUP => known(s.qual_info, bit(ql, qual::DUP)),
                QCFAIL => known(s.qual_info, bit(ql, qual::QCFAIL)),
                MAPQ => known(s.qual_info, Val::Int([(qual::MAPQ_LT1, 0), (qual::MAPQ_LT10, 1), (qual::MAPQ_LT30, 10)].iter().find(|m| ql & m.0 != 0).map_or(30, |m| m.1))),
                CLIP_BEFORE => known(s.clip_info && !r.merged, Val::Int(r.clip.1 as i64)),
                CLIP_AFTER => known(s.clip_info && !r.merged, Val::Int(r.clip.0.saturating_sub(r.clip.1) as i64)),
                POLY_A => known(s.clip_info, bit(r.clip.2, tail::A_RIGHT)),
                POLY_T => known(s.clip_info, bit(r.clip.2, tail::T_LEFT)),
                _ => unreachable!("a column of the table"),
            }
        };
        // a mate of a merged pair is in the fragment tables
        let mate = |fl: u8| fl & flags::MERGED == 0;
        let all = records(x, &s.splice, u.r, &at, f.want).filter(|r| mate(r.0.flags)).chain(records(x, &s.fsplice, u.r, &at, f.want)).map(of_spliced);
        let all = all.chain(records(x, &s.exon, u.r, &at, f.want).filter(|r| mate(r.0.flags)).chain(records(x, &s.fexon, u.r, &at, f.want)).map(of_exon)).filter(|r| over(&at, r.start, r.end));
        if x.q.grouped() || !x.q.order.is_empty() {
            for r in all {
                f.take(|c| val(&r, c));
            }
        } else {
            // four tables, one genome order
            let (mut v, cap): (Vec<Read>, usize) = (Vec::new(), f.want.cap);
            for r in all.filter(|r| f.passes(&|c| val(r, c))) {
                v.push(r);
                // with a limit only the first rows are held
                if v.len() / 2 >= cap.max(4096) {
                    v.sort_by_key(|r| (r.start, r.end));
                    v.truncate(cap);
                }
            }
            v.sort_by_key(|r| (r.start, r.end));
            v.iter().all(|r| f.take(|c| val(r, c)));
        }
    }
}

pub(super) mod depth {
    use super::*;
    use crate::feat::cov::runs_in;
    use crate::query::Places;

    columns! {
        SAMPLE Text "sample" "name of the file"
        CHROM Text "chrom" "chromosome, as the file names it"
        START Int "start" "first base of the run (0-based)"
        END Int "end" "end of the run (exclusive)"
        DEPTH Int "depth" "fragments with an aligned base at each position of the run"
        LENGTH Int "length" "end - start"
        BASES Int "bases" "depth x length"
    }

    /// The bases inside every condition's places: sorted, apart from each other
    fn windows(at: &[&Places]) -> Vec<(i64, i64)> {
        let mut out = vec![(0, i64::MAX)];
        for p in at {
            let mut w: Vec<(i64, i64)> = Vec::new();
            for &(a, b, _) in &p.at {
                match w.last_mut() {
                    Some(l) if a <= l.1 => l.1 = l.1.max(b),
                    _ => w.push((a, b)),
                }
            }
            out = out.iter().flat_map(|&(a, b)| w.iter().map(move |&(c, d)| (a.max(c), b.min(d))).filter(|x| x.0 < x.1)).collect();
        }
        out
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) {
        let (p, pol) = (&x.set.samples[u.s], ReadPolicy::coverage());
        let (s, chrom) = (&p.sjc, &p.sjc.refs[u.r].0);
        let Some(at) = x.at(chrom) else { return };
        let win = windows(&at);
        // changes of the depth
        let mut ev: Vec<(u32, i32)> = Vec::new();
        let mut add = |a: i64, b: i64, c: u32| {
            if a < b && win.get(win.partition_point(|w| w.1 <= a)).is_some_and(|w| w.0 < b) {
                ev.extend([(a as u32, c as i32), (b as u32, -(c as i32))]);
            }
        };
        for t in pol.splice_tables(s) {
            records(x, t, u.r, &at, f.want).filter(|r| pol.splice(&r.0).is_some()).for_each(|(k, c)| k.block_iter().for_each(|(a, b)| add(a, b, c)));
        }
        for t in pol.exon_tables(s) {
            records(x, t, u.r, &at, f.want).filter(|r| pol.exon(&r.0).is_some()).for_each(|(k, c)| add(k.start0 as i64, k.end0(), c));
        }
        runs_in(&ev, &win, |a, b, d| {
            f.take(|c| match c {
                SAMPLE => Val::Str(&p.name),
                CHROM => Val::Str(chrom),
                START => Val::Int(a),
                END => Val::Int(b),
                DEPTH => Val::Int(d),
                LENGTH => Val::Int(b - a),
                BASES => Val::Int(d * (b - a)),
                _ => unreachable!("a column of the table"),
            })
        });
    }
}
