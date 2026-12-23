//! Building the loci: the admitted junctions (`admit`) grouped by shared splice sites (`juncs__loci`), and the index that finds
//! the features a read touches.
use crate::indexer::jcdb::JcDb;
use crate::jmat::StrandMode;
use he_hash::{AHashMap, AHashSet};
use super::filter::{self, *};
use super::types::*;

/// Union-find over junction indices.
pub(crate) fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Junctions (chrom, strand, js, je), sorted -> loci (no patterns yet): connected by a shared left end or a shared right end.
pub(crate) fn juncs__loci(juncs: &[(u32, u8, i64, i64)]) -> Vec<Locus> {
    let n = juncs.len();
    let mut par: Vec<usize> = (0..n).collect();
    let join = |a: usize, b: usize, par: &mut Vec<usize>| {
        let (ra, rb) = (find(par, a), find(par, b));
        if ra != rb {
            par[ra.max(rb)] = ra.min(rb);
        }
    };
    for end in 0..2 {
        let mut first: AHashMap<(u32, u8, i64), usize> = AHashMap::new();
        for (k, &(c, s, js, je)) in juncs.iter().enumerate() {
            let pos = if end == 0 { js } else { je };
            match first.get(&(c, s, pos)) {
                Some(&f) => join(f, k, &mut par),
                None => {
                    first.insert((c, s, pos), k);
                }
            }
        }
    }
    let mut by_root: AHashMap<usize, usize> = AHashMap::new();
    let mut loci: Vec<Locus> = Vec::new();
    for k in 0..n {
        let r = find(&mut par, k);
        let li = *by_root.entry(r).or_insert_with(|| {
            loci.push(Locus { chrom: juncs[k].0, strand: juncs[k].1, juncs: Vec::new(), sites: Vec::new(), patterns: Vec::new() });
            loci.len() - 1
        });
        loci[li].juncs.push((juncs[k].2, juncs[k].3));
    }
    for l in &mut loci {
        l.juncs.sort_unstable();
        l.sites = l.juncs.iter().flat_map(|&(a, b)| [a, b]).collect();
        l.sites.sort_unstable();
        l.sites.dedup();
    }
    loci.sort_by_key(|l| (l.chrom, l.strand, l.juncs[0]));
    loci
}

impl Index {
    pub(crate) fn new(loci: &[Locus]) -> Index {
        let mut junc = AHashMap::new();
        let mut sites: AHashMap<(u32, u8), Vec<(i64, u32, u32)>> = AHashMap::new();
        let mut strands: AHashMap<u32, Vec<u8>> = AHashMap::new();
        for (li, l) in loci.iter().enumerate() {
            for (k, &(a, b)) in l.juncs.iter().enumerate() {
                junc.insert((l.chrom, l.strand, a, b), (li as u32, k as u32));
            }
            let v = sites.entry((l.chrom, l.strand)).or_default();
            for (k, &p) in l.sites.iter().enumerate() {
                v.push((p, li as u32, (l.juncs.len() + k) as u32));
            }
            let s = strands.entry(l.chrom).or_default();
            if !s.contains(&l.strand) {
                s.push(l.strand);
            }
        }
        for v in sites.values_mut() {
            v.sort_unstable();
        }
        Index { junc, sites, strands }
    }
    /// sites crossed by block [s, e) with `a` bases on both sides: positions p with s + a <= p <= e - a
    pub(crate) fn crossed(&self, chrom: u32, strand: u8, s: i64, e: i64, a: i64, out: &mut Vec<(u32, u32)>) {
        let Some(v) = self.sites.get(&(chrom, strand)) else { return };
        let (lo, hi) = (s + a, e - a);
        if lo > hi {
            return;
        }
        let from = v.partition_point(|x| x.0 < lo);
        for x in &v[from..] {
            if x.0 > hi {
                break;
            }
            out.push((x.1, x.2));
        }
    }
}

/// Per-read anchor rule of junction `i` of `n` (as `jmat`): a block between two junctions of the read is exempt.
pub(crate) fn anchors_ok(anchor: i64, i: usize, n: usize, la: i64, ra: i64) -> bool {
    (la >= anchor || i > 0) && (ra >= anchor || i + 1 < n)
}

/// The strand of a junction of a read, as `sjcs__jmat` gives it (library, else XS, else annotation, else '?' / '.').
pub(crate) fn junc_strand(req: Option<u8>, xs: u8, mode: StrandMode, ann: impl Fn() -> Option<u8>) -> u8 {
    match req {
        Some(st) => st,
        None => match mode {
            StrandMode::Library => b'.',
            StrandMode::Xs | StrandMode::XsThenAnnot => match xs {
                1 => b'+',
                2 => b'-',
                _ => (if mode == StrandMode::XsThenAnnot { ann() } else { None }).unwrap_or(b'?'),
            },
        },
    }
}

/// The admission of every junction of the table (`JunctionFilter`): its reads, samples and read offsets from the table (the offsets of a
/// junction over both strands), its share of its busier site, what the annotation knows of it; the wobble rule per chromosome and strand.
pub(crate) fn admit(t: &crate::jmat::JuncTable, db_cid: &[Option<u32>], db: Option<&JcDb>, genome: Option<&crate::indexer::jcdb::fasta::Fasta>, p: &LocusParams) -> (Vec<bool>, Admitted, AHashSet<(u32, u8, i64, i64)>) {
    let jm = &t.m;
    let n = jm.juncs.len();
    let ns = jm.samples.len();
    let a = &p.admit;
    // read offsets per junction (chrom, js, je) over both strands: one bit per offset 0..511, over every sample
    let mut bits: AHashMap<(u32, i64, i64), [u64; 8]> = AHashMap::new();
    for (j, b) in jm.juncs.iter().zip(&t.pos) {
        let e = bits.entry((j.chrom, j.js, j.je)).or_insert([0; 8]);
        (0..8).for_each(|i| e[i] |= b[i]);
    }
    assert!(a.one.is_none() || t.pos_n.len() == n * ns, "the single-sample rule needs the offsets per sample (Offsets::PerSample)");
    // reads at every site (chrom, strand, position, end)
    let reads: Vec<f64> = (0..n).map(|i| jm.total_all(i) as f64).collect();
    let mut site: AHashMap<(u32, u8, i64, u8), f64> = AHashMap::new();
    for (i, j) in jm.juncs.iter().enumerate() {
        *site.entry((j.chrom, j.strand, j.js, 0)).or_insert(0.0) += reads[i];
        *site.entry((j.chrom, j.strand, j.je, 1)).or_insert(0.0) += reads[i];
    }
    let known = |i: usize| -> Known {
        let j = &jm.juncs[i];
        let (Some(db), Some(cid)) = (db, db_cid[j.chrom as usize]) else { return Known::NoSite };
        let st = if j.strand == b'+' || j.strand == b'-' { j.strand } else { b'.' };
        match db.classify(cid, j.js, j.je, st) {
            crate::indexer::jcdb::JClass::Annotated => Known::Annotated,
            crate::indexer::jcdb::JClass::NovelPair => Known::Pair,
            crate::indexer::jcdb::JClass::NovelDonor | crate::indexer::jcdb::JClass::NovelAcceptor => Known::OneSite,
            crate::indexer::jcdb::JClass::NovelBoth => Known::NoSite,
        }
    };
    // the single-sample rule: the junctions at every site (the share in one sample)
    let mut at_site: AHashMap<(u32, u8, i64, u8), Vec<usize>> = AHashMap::new();
    if a.one.is_some() {
        for (i, j) in jm.juncs.iter().enumerate() {
            at_site.entry((j.chrom, j.strand, j.js, 0)).or_default().push(i);
            at_site.entry((j.chrom, j.strand, j.je, 1)).or_default().push(i);
        }
    }
    let kn: Vec<Known> = he_par::map_range(n, known);
    // the splice motif of every new junction (with a genome): canonical on its strand, on the other only, on neither
    let motif: Vec<filter::Motif> = he_par::map_range(n, |i| {
            let (Some(fa), false) = (genome, kn[i] == Known::Annotated) else { return filter::Motif::Unknown };
            let j = &jm.juncs[i];
            let chrom = &jm.chroms[j.chrom as usize];
            let can = |st: u8| fa.motif(chrom, j.js, j.je, st).is_some_and(|m| crate::indexer::jcdb::fasta::canonical(&m));
            let (plus, minus) = (can(b'+'), can(b'-'));
            match j.strand {
                b'+' | b'-' => {
                    let (own, other) = if j.strand == b'+' { (plus, minus) } else { (minus, plus) };
                    if own {
                        filter::Motif::Canonical
                    } else if other {
                        filter::Motif::OtherStrand
                    } else {
                        filter::Motif::NonCanonical
                    }
                }
                _ if plus || minus => filter::Motif::Canonical,
                _ => filter::Motif::NonCanonical,
            }
        });
    // stranded libraries: the reads of every intron per strand (the other strand's copy of a junction is its leak)
    let stranded = !matches!(p.policy.lib, crate::indexer::sjc::LibType::Unstranded);
    let by_strand: AHashMap<(u32, u8, i64, i64), f64> = if stranded { jm.juncs.iter().enumerate().map(|(i, j)| ((j.chrom, j.strand, j.js, j.je), reads[i])).collect() } else { AHashMap::new() };
    let other = |j: &crate::jmat::Junc| -> f64 {
        let o = match j.strand {
            b'+' => b'-',
            b'-' => b'+',
            _ => return 0.0,
        };
        by_strand.get(&(j.chrom, o, j.js, j.je)).copied().unwrap_or(0.0)
    };
    let mut why: Vec<Option<filter::Drop>> = he_par::map_range(n, |i| {
            let j = &jm.juncs[i];
            let busy = site[&(j.chrom, j.strand, j.js, 0)].max(site[&(j.chrom, j.strand, j.je, 1)]);
            let top = if a.one.is_none() {
                None
            } else {
                let row = jm.row(i);
                (0..row.len()).max_by_key(|&c| row[c]).map(|b| (b, row[b] as f64))
            };
            let one_share = match top {
                Some((b, r)) if r > 0.0 => {
                    let at = |k: (u32, u8, i64, u8)| at_site.get(&k).map_or(0.0, |v| v.iter().map(|&x| jm.row(x)[b] as f64).sum::<f64>());
                    let bb = at((j.chrom, j.strand, j.js, 0)).max(at((j.chrom, j.strand, j.je, 1)));
                    if bb > 0.0 { r / bb } else { 0.0 }
                }
                _ => 0.0,
            };
            let st = JStat {
                known: kn[i],
                reads: reads[i],
                samples: jm.row(i).iter().filter(|&&c| c > 0).count() as u32,
                positions: bits.get(&(j.chrom, j.js, j.je)).map_or(0, |b| b.iter().map(|x| x.count_ones()).sum()),
                share: if busy > 0.0 { reads[i] / busy } else { 0.0 },
                other_strand: other(j),
                motif: motif[i],
                one: match top {
                    None => (0.0, 0),
                    Some((b, r)) => (r, t.pos_n[i * ns + b] as u32),
                },
                one_share,
            };
            a.check(&st)
        });
    if a.wobble > 0 {
        // the matrix is sorted by (chrom, strand, js, je): runs of one chromosome and strand
        let mut s = 0;
        while s < n {
            let mut e = s;
            while e < n && (jm.juncs[e].chrom, jm.juncs[e].strand) == (jm.juncs[s].chrom, jm.juncs[s].strand) {
                e += 1;
            }
            let run: Vec<(i64, i64, f64, bool)> = (s..e).map(|i| (jm.juncs[i].js, jm.juncs[i].je, reads[i], kn[i] == Known::Annotated)).collect();
            for (k, w) in a.wobble(&run).into_iter().enumerate() {
                if w && why[s + k].is_none() {
                    why[s + k] = Some(filter::Drop::Wobble);
                }
            }
            s = e;
        }
    }
    let mut ad = Admitted { junctions: n, level: if genome.is_some() { "reads+annotation+genome" } else if db.is_some() { "reads+annotation" } else { "reads" }, ..Default::default() };
    ad.noncanonical = motif.iter().filter(|m| **m == filter::Motif::NonCanonical).count();
    let mut by: AHashMap<&'static str, usize> = AHashMap::new();
    for (i, w) in why.iter().enumerate() {
        match w {
            None => {
                ad.kept += 1;
                if kn[i] == Known::Annotated {
                    ad.annotated += 1;
                }
            }
            Some(d) => *by.entry(d.name()).or_insert(0) += 1,
        }
    }
    ad.dropped = by.into_iter().collect();
    ad.dropped.sort();
    // a junction left out for its motif (canonical only on the other strand) is that strand's: its reads are moved there (`flip`)
    let flip: AHashSet<(u32, u8, i64, i64)> = why
        .iter()
        .enumerate()
        .filter(|(_, w)| **w == Some(filter::Drop::MotifStrand))
        .map(|(i, _)| {
            let j = &jm.juncs[i];
            (j.chrom, j.strand, j.js, j.je)
        })
        .collect();
    ad.restranded = flip.len();
    (why.iter().map(|w| w.is_none()).collect(), ad, flip)
}
