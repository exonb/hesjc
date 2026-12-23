//! `vgtf`: the raw annotation GTF plus novel exons confirmed twice (long-read chains x accumulated short-read evidence `nsjc`) and the
//! novel transcripts the long reads fix completely. A stand-alone workflow, never run by the main analysis, which only
//! reads the result as trusted annotation. Naming:
//! - exon `NOVELEX<chrom>_<start>` (1-based start), gene = the annotated gene, symbol = its old symbol;
//! - transcript `NOVELTX<chrom>_<start of every novel exon, joined by _>`, name `novel-<symbol>-001` (numbered per gene);
//! - a novel exon without a determinable transcript is written as an `exon` line without `transcript_id`.
use crate::annot::Annot;
use crate::assign::{novel_id, Assignment, UKey};
use crate::filter::{filter, FChain, FilterOpts};
use crate::count::CovOf;
use crate::reads::{mean_depth, Ends, Reads};
use he_hash::AHashMap;
use anyhow::{anyhow, Context, Result};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct VgtfOpts {
    /// reads (all samples) whose chain holds the novel exon with both flanking junctions
    pub min_exon_reads: f64,
    /// reads of one chain for a novel transcript
    pub min_tx_reads: f64,
    /// the exon candidate of the short-read evidence needs both junctions in one study or a coverage peak
    pub need_nsjc_strong: bool,
    /// independent long-read studies (of the evidence store) that show the exon
    pub min_exon_studies: usize,
    /// third evidence: an nsjc candidate with both junctions in one study whose coverage in the long reads (all samples) is a peak is a novel exon
    /// without any chain reads
    pub use_coverage: bool,
    /// peak: mean depth inside the exon >= this, and >= `cov_fold` x the 200 bp on each side
    pub cov_min_depth: f64,
    pub cov_fold: f64,
}

impl Default for VgtfOpts {
    fn default() -> Self {
        VgtfOpts { min_exon_reads: 3.0, min_tx_reads: 3.0, need_nsjc_strong: false, min_exon_studies: 1, use_coverage: false, cov_min_depth: 5.0, cov_fold: 10.0 }
    }
}

/// A row of the candidate table of `hesjc novel`.
#[derive(Clone, Debug)]
pub struct Cand {
    pub strand: u8,
    pub same_study: bool,
    pub peak: bool,
    /// coverage peak on the candidate's own strand (stranded libraries of the store); None = strand unknown
    pub peak_s: Option<bool>,
    pub left_reads: u64,
    pub right_reads: u64,
    pub left_samples: u32,
    pub right_samples: u32,
    pub n_studies: usize,
}

/// (chromosome id of the annotation, start 0-based, end) -> candidate
pub fn read_candidates(path: &Path, an: &Annot) -> Result<AHashMap<(u32, i64, i64), Cand>> {
    let f = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut lines = BufReader::new(f).lines();
    let head = lines.next().ok_or_else(|| anyhow!("{}: empty", path.display()))??;
    // `hesjc novel` writes CSV, its predecessor `nsjc` wrote TSV
    let (sep, join) = if head.contains('\t') { ('\t', ',') } else { (',', ';') };
    let col: AHashMap<&str, usize> = head.split(sep).enumerate().map(|(i, c)| (c, i)).collect();
    let g = |n: &str| col.get(n).copied().ok_or_else(|| anyhow!("{}: no column {}", path.display(), n));
    let (ic, is, ia, ib, iss, ip, lr, rr, ls, rsm, lst, rst) = (g("chrom")?, g("strand")?, g("start")?, g("end")?, g("same_study")?, g("peak")?, g("left_reads")?, g("right_reads")?, g("left_samples")?, g("right_samples")?, g("left_studies")?, g("right_studies")?);
    let ips = col.get("peak_stranded").copied();
    let mut m = AHashMap::new();
    for l in lines {
        let l = l?;
        let f: Vec<&str> = l.split(sep).collect();
        if f.len() <= rst {
            continue;
        }
        let Some(cid) = an.cid_of(f[ic]) else { continue };
        let mut st: Vec<&str> = f[lst].split(join).chain(f[rst].split(join)).filter(|x| !x.is_empty()).collect();
        st.sort_unstable();
        st.dedup();
        m.insert(
            (cid, f[ia].parse::<i64>()?, f[ib].parse::<i64>()?),
            Cand { strand: f[is].as_bytes()[0], same_study: f[iss] == "1", peak: f[ip] == "1", peak_s: ips.and_then(|i| f.get(i)).and_then(|x| match *x { "1" => Some(true), "0" => Some(false), _ => None }), left_reads: f[lr].parse()?, right_reads: f[rr].parse()?, left_samples: f[ls].parse()?, right_samples: f[rsm].parse()?, n_studies: st.len() },
        );
    }
    Ok(m)
}

/// Gene of a chain: the strand-compatible gene overlapping it that holds most of its junctions.
pub(crate) fn chain_gene(an: &Annot, cid: u32, strand: u8, j: &[(i64, i64)]) -> Option<u32> {
    let (s, e) = (j[0].0, j.last().unwrap().1);
    let ok = |gs: u8| strand == 0 || (strand == 1 && gs == b'+') || (strand == 2 && gs == b'-');
    let mut best: Option<(usize, i64, u32)> = None;
    for g in an.genes_overlapping(cid, s, e) {
        let ge = &an.genes[g as usize];
        if !ok(ge.strand) {
            continue;
        }
        let sc = j.iter().filter(|x| ge.units.iter().any(|u| u.chain.contains(x))).count();
        let key = (sc, -(ge.end - ge.start), g);
        if best.map_or(true, |b| (key.0, key.1) > (b.0, b.1)) {
            best = Some(key);
        }
    }
    best.map(|b| b.2)
}

#[derive(Clone, Debug)]
pub struct NovelEx {
    pub cid: u32,
    pub start: i64,
    pub end: i64,
    pub gene: u32,
    pub reads: f64,
    pub cand: Cand,
    pub id: String,
    pub lr_studies: usize,
    pub lr_samples: usize,
    /// summed mean depth inside the exon over the samples, and against its 200 bp flanks
    pub cov_depth: f64,
    pub cov_fold: f64,
    /// "chain" (reads with both junctions), "coverage" (nsjc candidate + coverage peak only)
    pub evidence: &'static str,
}

#[derive(Clone, Debug)]
pub struct NovelTx {
    pub gene: u32,
    pub exons: Vec<(i64, i64)>,
    pub reads: f64,
    pub id: String,
    pub name: String,
    /// evidence of the left / right terminal exon end: "annotation" or "peak"
    pub end_src: (&'static str, &'static str),
}

#[derive(Default)]
pub struct Vgtf {
    pub exons: Vec<NovelEx>,
    pub txs: Vec<NovelTx>,
    pub summary: String,
}

/// The value held by more than half of the (weighted) annotated transcripts; None when no value has a majority.
fn major(v: impl Iterator<Item = (i64, usize)>) -> Option<i64> {
    let mut m: AHashMap<i64, usize> = AHashMap::new();
    let mut tot = 0usize;
    for (x, w) in v {
        *m.entry(x).or_default() += w;
        tot += w;
    }
    m.into_iter().filter(|x| x.1 * 2 > tot).map(|x| x.0).next()
}

struct Pre {
    gene: u32,
    j: Vec<(i64, i64)>,
    mid: Vec<(i64, i64)>,
    first: Option<i64>,
    last: Option<i64>,
    reads: f64,
    id: String,
    ends: Vec<Ends>,
}

/// Terminal exon end from the ends of the chain's `n` reads:
/// the annotated majority end when a read reaches it (within 20 bp) = "annotation"; else the heaviest 15 bp cluster of read ends when it holds
/// >= 3 reads and >= 40 % of the chain's reads (its weighted median) = "peak"; else undetermined.
fn resolve_end(ends: &[Ends], n: f64, ann: Option<i64>, left: bool) -> Option<(i64, &'static str)> {
    let mut v: Vec<(i64, u32)> = ends.iter().map(|e| (if left { e.0 } else { e.1 } as i64, e.2)).collect();
    v.sort_unstable();
    let ext = if left { v.first() } else { v.last() }?.0;
    if let Some(a) = ann {
        if (left && ext <= a + 20) || (!left && ext >= a - 20) {
            return Some((a, "annotation"));
        }
    }
    let (p, c) = peak(&v)?;
    (c >= 3 && c as f64 >= 0.4 * n).then_some((p, "peak"))
}

/// Of sorted (position, reads): the weighted median of the 15 bp with the most reads, and their reads.
pub(crate) fn peak(v: &[(i64, u32)]) -> Option<(i64, u32)> {
    let (mut best, mut bi, mut bj) = (0u32, 0usize, 0usize);
    let mut hi = 0usize;
    let mut acc = 0u32;
    for lo in 0..v.len() {
        while hi < v.len() && v[hi].0 - v[lo].0 <= 15 {
            acc += v[hi].1;
            hi += 1;
        }
        if acc > best {
            best = acc;
            bi = lo;
            bj = hi;
        }
        acc -= v[lo].1;
    }
    let mut c = 0u32;
    v[bi..bj].iter().find(|x| { c += x.1; c * 2 >= best }).map(|x| (x.0, best))
}

/// The novel intron chains counted as transcripts in any of these samples, as GTF: ends where most reads of the chain (all samples)
/// start and stop. Returns their number.
pub fn write_novel(an: &Annot, v: &[(Vec<FChain>, Assignment)], w: &mut impl Write) -> Result<usize> {
    let mut m: BTreeMap<&UKey, (f64, Vec<Ends>)> = v.iter().flat_map(|x| &x.1.units).filter(|x| !x.1.annot).map(|x| (x.0, Default::default())).collect();
    for (chains, a) in v {
        for (c, p) in chains.iter().zip(&a.placed) {
            // a chain below the least reads in this sample is not placed: it counts where it is
            if let [(k, _)] = p.as_slice() {
                if let Some(x) = m.get_mut(k).filter(|_| k.1.len() == c.j.len()) {
                    x.0 += c.n;
                    x.1.extend(&c.ends);
                }
            }
        }
    }
    for (k, (n, ends)) in &m {
        let g = &an.genes[k.0 as usize];
        let at = |f: fn(&Ends) -> u32| {
            let mut v: Vec<(i64, u32)> = ends.iter().map(|e| (f(e) as i64, e.2)).collect();
            v.sort_unstable();
            peak(&v).map_or(0, |x| x.0)
        };
        let (s, e) = (at(|e| e.0), at(|e| e.1));
        let mut line = |kind: &str, a: i64, b: i64, more: &str| writeln!(w, "{}\thesjc\t{kind}\t{}\t{b}\t.\t{}\t.\tgene_id \"{}\"; transcript_id \"{}\"; gene_name \"{}\";{more}", an.chroms[g.cid as usize], a + 1, g.strand as char, g.id, novel_id(an, k), g.name);
        line("transcript", s, e, &format!(" reads \"{n:.0}\";"))?;
        let starts = std::iter::once(s).chain(k.1.iter().map(|x| x.1 as i64));
        let stops = k.1.iter().map(|x| x.0 as i64).chain([e]);
        for (i, (a, b)) in starts.zip(stops).enumerate() {
            let i = if g.strand == b'-' { k.1.len() + 1 - i } else { i + 1 };
            line("exon", a, b, &format!(" exon_number \"{i}\";"))?;
        }
    }
    Ok(m.len())
}

/// Long-read samples (+ candidates of the short-read evidence) -> novel exons / transcripts.
pub fn build(lsjcs: &[Reads], an: &Annot, cands: &AHashMap<(u32, i64, i64), Cand>, fo: &FilterOpts, o: &VgtfOpts) -> Result<Vgtf> {
    // all samples pooled, then the junction filter once (evidence of every sample counts together)
    let pooled = Reads::pool(lsjcs)?;
    let f = filter(&pooled, an, fo);
    let mut summary = f.report.text(&pooled.sample);
    let mut chains: AHashMap<(u32, u8, Vec<(i64, i64)>), f64> = AHashMap::new();
    let mut endinfo: AHashMap<(u32, u8, Vec<(i64, i64)>), Vec<Ends>> = AHashMap::new();
    for c in f.chains {
        let key = (c.cid, c.strand, c.j);
        chains.insert(key.clone(), c.n);
        endinfo.insert(key, c.ends);
    }
    // exons seen between two junctions of a chain
    let mut seen: AHashMap<(u32, i64, i64), (f64, AHashMap<u32, f64>)> = AHashMap::new();
    let mut chain_list: Vec<(&(u32, u8, Vec<(i64, i64)>), f64, Option<u32>)> = Vec::new();
    for (k, &n) in &chains {
        let g = chain_gene(an, k.0, k.1, &k.2);
        chain_list.push((k, n, g));
        let Some(g) = g else { continue };
        for w in k.2.windows(2) {
            let (s, e) = (w[0].1, w[1].0);
            if e <= s || an.genes[g as usize].exons.binary_search(&(s, e)).is_ok() {
                continue;
            }
            let ent = seen.entry((k.0, s, e)).or_default();
            ent.0 += n;
            *ent.1.entry(g).or_default() += n;
        }
    }
    let n_lr_novel = seen.values().filter(|v| v.0 >= o.min_exon_reads).count();
    let mut exons: Vec<NovelEx> = Vec::new();
    let mut by_key: AHashMap<(u32, i64, i64), usize> = AHashMap::new();
    let mut strand_skip = 0usize;
    let mut weak = 0usize;
    for (&(cid, s, e), (n, gm)) in &seen {
        if *n < o.min_exon_reads {
            continue;
        }
        let Some(c) = cands.get(&(cid, s, e)) else { continue };
        if o.need_nsjc_strong && !(c.same_study || c.peak_s.unwrap_or(c.peak)) {
            weak += 1;
            continue;
        }
        let g = gm.iter().max_by(|a, b| a.1.partial_cmp(b.1).unwrap().then(b.0.cmp(a.0))).map(|x| *x.0).unwrap();
        let ge = &an.genes[g as usize];
        if c.strand != b'.' && c.strand != ge.strand {
            strand_skip += 1;
            continue;
        }
        let id = format!("NOVELEX{}_{}", an.chroms[cid as usize], s + 1);
        by_key.insert((cid, s, e), exons.len());
        exons.push(NovelEx { cid, start: s, end: e, gene: g, reads: *n, cand: c.clone(), id, lr_studies: 0, lr_samples: 0, cov_depth: 0.0, cov_fold: 0.0, evidence: "chain" });
    }
    // coverage of every sample at the exons / candidates
    let cov: Vec<_> = lsjcs.iter().map(|l| l.coverage(1)).collect();
    let covmaps: Vec<CovOf> = lsjcs.iter().zip(&cov).map(|(l, c)| CovOf::new(l, c, an)).collect();
    let peak_of = |m: &CovOf, cid: u32, s: i64, e: i64| -> (f64, f64) {
        let Some(runs) = m.all.get(&cid) else { return (0.0, 0.0) };
        let din = mean_depth(runs, s, e);
        let bg = (mean_depth(runs, s - 200, s) + mean_depth(runs, e, e + 200)) / 2.0;
        (din, (din + 0.5) / (bg + 0.5))
    };
    let mut n_cov_only = 0usize;
    let mut n_anti = 0usize;
    if o.use_coverage {
        for (&(cid, s, e), c) in cands {
            if by_key.contains_key(&(cid, s, e)) || !c.same_study || seen.contains_key(&(cid, s, e)) && seen[&(cid, s, e)].0 >= o.min_exon_reads {
                continue;
            }
            let (mut din, mut bgsum) = (0.0, 0.0);
            for m in &covmaps {
                let (d, f) = peak_of(m, cid, s, e);
                din += d;
                bgsum += if f > 0.0 { (d + 0.5) / f - 0.5 } else { 0.0 };
            }
            let fold = (din + 0.5) / (bgsum + 0.5);
            if din < o.cov_min_depth || fold < o.cov_fold {
                continue;
            }
            // gene: contains the exon, strand agrees; the smallest such
            let g = an.genes_overlapping(cid, s, e).into_iter().filter(|&g| {
                let ge = &an.genes[g as usize];
                ge.start <= s && ge.end >= e && (c.strand == b'.' || c.strand == ge.strand)
            }).min_by_key(|&g| an.genes[g as usize].end - an.genes[g as usize].start);
            let Some(g) = g else { continue };
            // the coverage must be the gene's: no annotated gene on the other strand over the exon, spliced reads there not mostly antisense
            let gs = an.genes[g as usize].strand;
            if an.genes_overlapping(cid, s, e).into_iter().any(|o| an.genes[o as usize].strand != gs && an.genes[o as usize].strand != b'.') {
                n_anti += 1;
                continue;
            }
            let (mut ss, mut sa) = (0.0, 0.0);
            for m in &covmaps {
                let (x, y) = crate::count::spliced_depths(&m.spliced, cid, gs, s, e);
                ss += x;
                sa += y;
            }
            if sa > ss && sa >= 3.0 {
                n_anti += 1;
                continue;
            }
            by_key.insert((cid, s, e), exons.len());
            let id = format!("NOVELEX{}_{}", an.chroms[cid as usize], s + 1);
            exons.push(NovelEx { cid, start: s, end: e, gene: g, reads: 0.0, cand: c.clone(), id, lr_studies: 0, lr_samples: 0, cov_depth: din, cov_fold: fold, evidence: "coverage" });
            n_cov_only += 1;
        }
    }
    exons.sort_by(|a, b| (a.cid, a.start, a.end).cmp(&(b.cid, b.start, b.end)));
    by_key.clear();
    for (i, x) in exons.iter().enumerate() {
        by_key.insert((x.cid, x.start, x.end), i);
    }
    // independent evidence: in how many samples / studies of the store each exon is seen
    {
        let mut st: Vec<(he_hash::AHashSet<&str>, he_hash::AHashSet<usize>)> = vec![Default::default(); exons.len()];
        for (li, l) in lsjcs.iter().enumerate() {
            let cids: Vec<Option<u32>> = l.refs.iter().map(|r| an.cid_of(&r.0)).collect();
            let study = if l.study.is_empty() { l.sample.as_str() } else { l.study.as_str() };
            for x in &l.chains {
                let k = &x.key;
                let Some(cid) = cids.get(k.ref_id as usize).copied().flatten() else { continue };
                for w in k.j.windows(2) {
                    if let Some(&i) = by_key.get(&(cid, w[0].1 as i64, w[1].0 as i64)) {
                        st[i].0.insert(study);
                        st[i].1.insert(li);
                    }
                }
            }
        }
        for (li, l) in lsjcs.iter().enumerate() {
            let study = if l.study.is_empty() { l.sample.as_str() } else { l.study.as_str() };
            for (i, x) in exons.iter().enumerate() {
                let (d, f) = peak_of(&covmaps[li], x.cid, x.start, x.end);
                if d >= 3.0 && f >= o.cov_fold {
                    st[i].0.insert(study);
                    st[i].1.insert(li);
                }
            }
        }
        for x in exons.iter_mut() {
            if x.evidence == "chain" {
                let (mut din, mut bg) = (0.0, 0.0);
                for m in &covmaps {
                    let (d, f) = peak_of(m, x.cid, x.start, x.end);
                    din += d;
                    bg += if f > 0.0 { (d + 0.5) / f - 0.5 } else { 0.0 };
                }
                x.cov_depth = din;
                x.cov_fold = (din + 0.5) / (bg + 0.5);
            }
        }
        for (i, x) in exons.iter_mut().enumerate() {
            x.lr_studies = st[i].0.len();
            x.lr_samples = st[i].1.len();
        }
        let before = exons.len();
        exons.retain(|x| x.lr_studies >= o.min_exon_studies);
        if exons.len() != before {
            by_key.clear();
            for (i, x) in exons.iter().enumerate() {
                by_key.insert((x.cid, x.start, x.end), i);
            }
        }
    }
    // transcripts: chains whose every internal exon is annotated or an accepted novel exon, with ends = the majority terminal exon of the annotated transcripts at the same end junction
    let mut pre: Vec<Pre> = Vec::new();
    let mut skipped_ends = 0usize;
    let (mut d_low, mut d_other, mut d_gene, mut d_none) = (0usize, 0usize, 0usize, 0usize);
    for (k, n, g) in &chain_list {
        let Some(g) = *g else { continue };
        let j = &k.2;
        if j.len() < 2 || !j.windows(2).any(|w| by_key.contains_key(&(k.0, w[0].1, w[1].0))) {
            d_none += 1;
            continue;
        }
        if *n < o.min_tx_reads {
            d_low += 1;
            continue;
        }
        let ge = &an.genes[g as usize];
        let mut novel: Vec<usize> = Vec::new();
        let mut ok = true;
        let mut mid: Vec<(i64, i64)> = Vec::new();
        for w in j.windows(2) {
            let ex = (w[0].1, w[1].0);
            if ge.exons.binary_search(&ex).is_ok() {
                mid.push(ex);
            } else if let Some(&i) = by_key.get(&(k.0, ex.0, ex.1)) {
                if exons[i].gene != g {
                    d_gene += 1;
                    ok = false;
                    break;
                }
                novel.push(i);
                mid.push(ex);
            } else {
                d_other += 1;
                ok = false;
                break;
            }
        }
        if !ok || novel.is_empty() {
            continue;
        }
        let first = {
            let from_units = major(ge.units.iter().filter_map(|u| u.chain.iter().position(|x| *x == j[0]).map(|p| (u.exons[p].0, u.tx.len()))));
            from_units.or_else(|| major(ge.units.iter().flat_map(|u| u.exons.iter().filter(|x| x.1 == j[0].0).map(|x| (x.0, u.tx.len())))))
        };
        let last = {
            let l = *j.last().unwrap();
            let from_units = major(ge.units.iter().filter_map(|u| u.chain.iter().position(|x| *x == l).map(|p| (u.exons[p + 1].1, u.tx.len()))));
            from_units.or_else(|| major(ge.units.iter().flat_map(|u| u.exons.iter().filter(|x| x.0 == l.1).map(|x| (x.1, u.tx.len())))))
        };
        let chrom = &an.chroms[k.0 as usize];
        let starts: Vec<String> = novel.iter().map(|&i| (exons[i].start + 1).to_string()).collect();
        pre.push(Pre { gene: g, j: j.clone(), mid, first, last, reads: *n, id: format!("NOVELTX{}_{}", chrom, starts.join("_")), ends: endinfo[*k].clone() });
    }
    // terminal exons from the ends of the reads
    let mut txs: Vec<NovelTx> = Vec::new();
    for p in &pre {
        let fs = resolve_end(&p.ends, p.reads, p.first, true);
        let le = resolve_end(&p.ends, p.reads, p.last, false);
        let (Some((fs, sl)), Some((le, sr))) = (fs, le) else {
            skipped_ends += 1;
            continue;
        };
        if fs >= p.j[0].0 || le <= p.j.last().unwrap().1 {
            skipped_ends += 1;
            continue;
        }
        let mut ex = vec![(fs, p.j[0].0)];
        ex.extend(p.mid.iter().copied());
        ex.push((p.j.last().unwrap().1, le));
        txs.push(NovelTx { gene: p.gene, exons: ex, reads: p.reads, id: p.id.clone(), name: String::new(), end_src: (sl, sr) });
    }
    // deterministic ids / names
    txs.sort_by(|a, b| (a.gene, std::cmp::Reverse((a.reads * 1000.0) as i64), &a.exons).cmp(&(b.gene, std::cmp::Reverse((b.reads * 1000.0) as i64), &b.exons)));
    let mut used: AHashMap<String, u32> = AHashMap::new();
    let mut num: AHashMap<u32, u32> = AHashMap::new();
    for t in txs.iter_mut() {
        let c = used.entry(t.id.clone()).or_default();
        *c += 1;
        if *c > 1 {
            t.id = format!("{}_{}", t.id, c);
        }
        let k = num.entry(t.gene).or_default();
        *k += 1;
        t.name = format!("novel-{}-{:03}", an.genes[t.gene as usize].name, k);
    }
    let _ = writeln!(summary, "chains holding a confirmed novel exon: not enough reads for a transcript {}, another exon unconfirmed {}, exon of another gene {}", d_low, d_other, d_gene);
    let _ = d_none;
    let in_tx: he_hash::AHashSet<(u32, i64, i64)> = txs.iter().flat_map(|t| t.exons.iter().map(move |e| (an.genes[t.gene as usize].cid, e.0, e.1))).collect();
    let n_in_tx = exons.iter().filter(|x| in_tx.contains(&(x.cid, x.start, x.end))).count();
    let _ = writeln!(
        summary,
        "novel exons seen in long-read chains (>= {} reads): {}; nsjc candidates: {}; confirmed by both: {} ({} strand conflicts, {} weak nsjc; {} by coverage peak + nsjc without chain reads; {} candidates dropped as antisense); in a determined novel transcript: {}; transcripts: {} ({} chains skipped: terminal exon undetermined; ends: {} from annotation, {} from read-end peaks)",
        o.min_exon_reads,
        n_lr_novel,
        cands.len(),
        exons.len(),
        strand_skip,
        weak,
        n_cov_only,
        n_anti,
        n_in_tx,
        txs.len(),
        skipped_ends,
        txs.iter().map(|t| (t.end_src.0 == "annotation") as usize + (t.end_src.1 == "annotation") as usize).sum::<usize>(),
        txs.iter().map(|t| (t.end_src.0 == "peak") as usize + (t.end_src.1 == "peak") as usize).sum::<usize>()
    );
    Ok(Vgtf { exons, txs, summary })
}

fn attrs(an: &Annot, g: u32) -> String {
    let ge = &an.genes[g as usize];
    format!("gene_id \"{}\"; gene_name \"{}\"; gene_source \"hesjc_lr\"; gene_biotype \"{}\";", ge.id, ge.name, ge.biotype)
}

/// raw GTF verbatim + novel lines
pub fn write(raw: &Path, v: &Vgtf, an: &Annot, out: &Path) -> Result<()> {
    let mut w = BufWriter::new(std::fs::File::create(out)?);
    let mut r = BufReader::with_capacity(1 << 20, std::fs::File::open(raw)?);
    std::io::copy(&mut r, &mut w)?;
    // make sure the original ended with a newline: re-open the tail
    {
        use std::io::{Read, Seek, SeekFrom};
        let mut f = std::fs::File::open(raw)?;
        let len = f.metadata()?.len();
        if len > 0 {
            f.seek(SeekFrom::Start(len - 1))?;
            let mut b = [0u8; 1];
            f.read_exact(&mut b)?;
            if b[0] != b'\n' {
                w.write_all(b"\n")?;
            }
        }
    }
    writeln!(w, "#!vgtf: novel exons confirmed by long reads and accumulated short-read evidence; lines below are additions")?;
    let in_tx: he_hash::AHashSet<(u32, i64, i64)> = v.txs.iter().flat_map(|t| t.exons.iter().map(move |e| (an.genes[t.gene as usize].cid, e.0, e.1))).collect();
    let novel: AHashMap<(u32, i64, i64), &NovelEx> = v.exons.iter().map(|x| ((x.cid, x.start, x.end), x)).collect();
    let sup = |x: &NovelEx| format!("novel_exon \"true\"; lr_reads \"{:.0}\"; lr_evidence \"{}\"; lr_cov_depth \"{:.1}\"; lr_cov_fold \"{:.1}\"; lr_studies \"{}\"; lr_samples \"{}\"; nsjc_studies \"{}\"; nsjc_samples \"{}\";", x.reads, x.evidence, x.cov_depth, x.cov_fold, x.lr_studies, x.lr_samples, x.cand.n_studies, x.cand.left_samples.max(x.cand.right_samples));
    // novel transcripts (grouped by chromosome order of genes through BTreeMap)
    let mut by_gene: BTreeMap<(u32, i64, u32), Vec<&NovelTx>> = BTreeMap::new();
    for t in &v.txs {
        let g = &an.genes[t.gene as usize];
        by_gene.entry((g.cid, g.start, t.gene)).or_default().push(t);
    }
    for ((cid, _, g), ts) in &by_gene {
        let ge = &an.genes[*g as usize];
        let chrom = &an.chroms[*cid as usize];
        for t in ts {
            let (s, e) = (t.exons[0].0, t.exons.last().unwrap().1);
            writeln!(w, "{}\thesjc_lr\ttranscript\t{}\t{}\t.\t{}\t.\t{} transcript_id \"{}\"; transcript_name \"{}\"; transcript_source \"hesjc_lr\"; lr_reads \"{:.0}\"; end_left \"{}\"; end_right \"{}\";", chrom, s + 1, e, ge.strand as char, attrs(an, *g), t.id, t.name, t.reads, t.end_src.0, t.end_src.1)?;
            let n = t.exons.len();
            let order: Vec<usize> = if ge.strand == b'-' { (0..n).rev().collect() } else { (0..n).collect() };
            for (rank, &i) in order.iter().enumerate() {
                let (xs, xe) = t.exons[i];
                let (eid, extra) = match novel.get(&(*cid, xs, xe)) {
                    Some(x) => (x.id.clone(), sup(x)),
                    None => (an.exon_id.get(&(*cid, xs, xe)).cloned().unwrap_or_default(), String::new()),
                };
                let eidattr = if eid.is_empty() { String::new() } else { format!(" exon_id \"{}\";", eid) };
                writeln!(w, "{}\thesjc_lr\texon\t{}\t{}\t.\t{}\t.\t{} transcript_id \"{}\"; exon_number \"{}\";{} transcript_name \"{}\"; {}", chrom, xs + 1, xe, ge.strand as char, attrs(an, *g), t.id, rank + 1, eidattr, t.name, extra)?;
            }
        }
    }
    // novel exons with no determinable transcript
    for x in &v.exons {
        if in_tx.contains(&(x.cid, x.start, x.end)) {
            continue;
        }
        let ge = &an.genes[x.gene as usize];
        writeln!(w, "{}\thesjc_lr\texon\t{}\t{}\t.\t{}\t.\t{} exon_id \"{}\"; {}", an.chroms[x.cid as usize], x.start + 1, x.end, ge.strand as char, attrs(an, x.gene), x.id, sup(x))?;
    }
    w.flush()?;
    Ok(())
}

/// one row per novel exon
pub fn write_report(v: &Vgtf, an: &Annot, out: &Path) -> Result<()> {
    let in_tx: he_hash::AHashSet<(u32, i64, i64)> = v.txs.iter().flat_map(|t| t.exons.iter().map(move |e| (an.genes[t.gene as usize].cid, e.0, e.1))).collect();
    let mut s = String::from("exon_id\tchrom\tstart\tend\tstrand\tgene_id\tgene\tlr_reads\tlr_evidence\tcov_depth\tcov_fold\tlr_studies\tlr_samples\tnsjc_same_study\tnsjc_peak\tnsjc_studies\tnsjc_samples_left\tnsjc_samples_right\tnsjc_reads_left\tnsjc_reads_right\tin_novel_tx\n");
    for x in &v.exons {
        let g = &an.genes[x.gene as usize];
        let c = &x.cand;
        let _ = writeln!(s, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.0}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x.id, an.chroms[x.cid as usize], x.start + 1, x.end, g.strand as char, g.id, g.name, x.reads, x.evidence, x.cov_depth, x.cov_fold, x.lr_studies, x.lr_samples, c.same_study as u8, c.peak as u8, c.n_studies, c.left_samples, c.right_samples, c.left_reads, c.right_reads, in_tx.contains(&(x.cid, x.start, x.end)) as u8);
    }
    std::fs::write(out, s)?;
    Ok(())
}
