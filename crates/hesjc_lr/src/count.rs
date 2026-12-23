//! Counts from `.lsjc`: gene counts (featureCounts-like: every primary read once; spliced reads through their intron chain, unspliced reads
//! through the overlap of their span with the exons) and the transcript-unit counts of the cascade, for any number of samples.
use crate::annot::Annot;
use crate::assign::{Assignment, UKey};
use crate::reads::{mean_depth, Coverage, Reads, Run};
use he_hash::{AHashMap, AHashSet};
use std::fmt::Write as _;

#[derive(Clone, Debug)]
pub struct CountOpts {
    /// read strand against the gene: "unstranded", "forward" (read = gene strand) or "reverse"
    pub strand: String,
    /// bp of an unspliced read that must overlap the exons of the gene
    pub min_overlap: i64,
}

impl Default for CountOpts {
    fn default() -> Self {
        CountOpts { strand: "unstranded".into(), min_overlap: 20 }
    }
}

#[derive(Default)]
pub struct GeneCounts {
    /// per gene: reads by their intron chain, unspliced reads by exon overlap
    pub spliced: Vec<f64>,
    pub unspliced: Vec<f64>,
    pub unassigned_spliced: f64,
    pub ambiguous_unspliced: f64,
    /// unspliced reads in no gene, or in genes without exon overlap (introns / flanks)
    pub no_feature_unspliced: f64,
    /// unspliced reads of single genes: alignment strand equal / opposite to the gene strand (library orientation)
    pub same_strand: f64,
    pub opp_strand: f64,
}

impl GeneCounts {
    pub fn total(&self, g: usize) -> f64 {
        self.spliced[g] + self.unspliced[g]
    }
    pub fn text(&self, sample: &str) -> String {
        let a: f64 = self.spliced.iter().sum();
        let b: f64 = self.unspliced.iter().sum();
        format!("[{}] gene counts: spliced {:.0}, unspliced {:.0}; not counted: spliced without gene {:.0}, unspliced ambiguous {:.0}, unspliced outside exons {:.0}; unspliced reads of single genes on the gene strand {:.1}%\n", sample, a, b, self.unassigned_spliced, self.ambiguous_unspliced, self.no_feature_unspliced, 100.0 * self.same_strand / (self.same_strand + self.opp_strand).max(1.0))
    }
}

fn exon_overlap(exons: &[(i64, i64)], a: i64, b: i64) -> i64 {
    let mut iv: Vec<(i64, i64)> = exons.iter().take_while(|x| x.0 < b).filter(|x| x.1 > a).map(|x| (x.0.max(a), x.1.min(b))).collect();
    iv.sort_unstable();
    let (mut tot, mut end) = (0i64, i64::MIN);
    for (s, e) in iv {
        let s = s.max(end);
        if e > s {
            tot += e - s;
            end = e;
        }
    }
    tot
}

/// Where the reads of an entry of the file go: a gene, more than one, none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum At {
    Gene(u32),
    Many,
    None,
}

/// The gene of every chain and of every unspliced span of the file (`Reads::chains`, `Reads::spans`).
pub fn genes_of(l: &Reads, an: &Annot, o: &CountOpts) -> (Vec<At>, Vec<At>) {
    let cids: Vec<Option<u32>> = l.refs.iter().map(|r| an.cid_of(&r.0)).collect();
    let cid = |r: u32| cids.get(r as usize).copied().flatten();
    let chains = he_par::map(&l.chains, |x| {
        let k = &x.key;
        let j: Vec<(i64, i64)> = k.j.iter().map(|&(a, b)| (a as i64, b as i64)).collect();
        cid(k.ref_id)
            .and_then(|c| match an.flipped(c, k.strand, &j) {
                Some((s, j)) => crate::vgtf::chain_gene(an, c, s, &j),
                None => crate::vgtf::chain_gene(an, c, k.strand, &j),
            })
            .map_or(At::None, At::Gene)
    });
    let reads = he_par::map(&l.spans, |(k, _)| {
        let Some(c) = cid(k.ref_id) else { return At::None };
        let (a, b) = (k.start as i64, k.end as i64);
        let mut hit = At::None;
        for g in an.genes_overlapping(c, a, b) {
            let ge = &an.genes[g as usize];
            let ok = match o.strand.as_str() {
                "forward" => (k.strand == 1) == (ge.strand == b'+'),
                "reverse" => (k.strand == 1) != (ge.strand == b'+'),
                _ => true,
            };
            if ok && exon_overlap(&ge.exons, a, b) >= o.min_overlap {
                if hit != At::None {
                    return At::Many;
                }
                hit = At::Gene(g);
            }
        }
        hit
    });
    (chains, reads)
}

pub fn gene_counts(l: &Reads, an: &Annot, o: &CountOpts) -> GeneCounts {
    let n = an.genes.len();
    let mut c = GeneCounts { spliced: vec![0.0; n], unspliced: vec![0.0; n], ..Default::default() };
    let (chains, reads) = genes_of(l, an, o);
    for (x, at) in l.chains.iter().zip(&chains) {
        match at {
            At::Gene(g) => c.spliced[*g as usize] += x.n as f64,
            _ => c.unassigned_spliced += x.n as f64,
        }
    }
    for ((k, cnt), at) in l.spans.iter().zip(&reads) {
        let w = *cnt as f64;
        match at {
            At::None => c.no_feature_unspliced += w,
            At::Many => c.ambiguous_unspliced += w,
            At::Gene(g) => {
                c.unspliced[*g as usize] += w;
                if (k.strand == 1) == (an.genes[*g as usize].strand == b'+') {
                    c.same_strand += w;
                } else {
                    c.opp_strand += w;
                }
            }
        }
    }
    c
}

/// genes x samples: `<sample>` = total count; the spliced / unspliced split in `<sample>_spliced` / `<sample>_unspliced`
pub fn gene_matrix(an: &Annot, names: &[String], cs: &[GeneCounts]) -> String {
    let mut s = String::from("gene_id,gene,chrom,strand,exon_bp");
    for n in names {
        let _ = write!(s, ",{n},{n}_spliced,{n}_unspliced");
    }
    s.push('\n');
    for (g, ge) in an.genes.iter().enumerate() {
        if cs.iter().all(|c| c.total(g) == 0.0) {
            continue;
        }
        let bp = exon_overlap(&ge.exons, i64::MIN, i64::MAX);
        let _ = write!(s, "{},{},{},{},{}", ge.id, ge.name, an.chroms[ge.cid as usize], ge.strand as char, bp);
        for c in cs {
            let _ = write!(s, ",{:.0},{:.0},{:.0}", c.total(g), c.spliced[g], c.unspliced[g]);
        }
        s.push('\n');
    }
    s
}

/// isoform units x samples (reads placed by the chain + shared partial chains)
pub fn tx_matrix(an: &Annot, names: &[String], asg: &[Assignment]) -> String {
    let mut keys: Vec<&UKey> = asg.iter().flat_map(|a| a.units.keys()).collect::<AHashSet<_>>().into_iter().collect();
    keys.sort_unstable();
    let mut s = String::from("gene_id,gene,chrom,strand,unit,novel,chain");
    for n in names {
        let _ = write!(s, ",{n},{n}_tx,{n}_txj");
    }
    s.push('\n');
    let mut first: AHashMap<&UKey, (&str, bool)> = AHashMap::new();
    for a in asg {
        for (k, u) in &a.units {
            first.entry(k).or_insert((u.tx.as_str(), !u.annot));
        }
    }
    for k in keys {
        let g = &an.genes[k.0 as usize];
        let chrom = &an.chroms[g.cid as usize];
        let chain = k.1.iter().map(|x| format!("{}:{}-{}", chrom, x.0, x.1)).collect::<Vec<_>>().join(",");
        let (tx, novel) = first[k];
        let tx = if novel { crate::assign::novel_id(an, k) } else { tx.to_string() };
        let _ = write!(s, "{},{},{},{},{},{},\"{}\"", g.id, g.name, chrom, g.strand as char, tx, novel, chain);
        for a in asg {
            let (x, y) = a.units.get(k).map_or((0.0, 0.0), |u| (u.n_tx, u.n_txj));
            let _ = write!(s, ",{:.2},{:.2},{:.2}", x + y, x, y);
        }
        s.push('\n');
    }
    s
}

/// What the unspliced reads are (by their span and the best gene they overlap).
#[derive(Default, Clone, Debug)]
pub struct UnsplicedClasses {
    /// inside the exons of a gene (a single-exon transcript, or a read within one exon)
    pub exonic: f64,
    /// overlaps exons by >= min_overlap and extends more than 32 bp beyond them (retained intron, pre-mRNA, unannotated exon end)
    pub exon_intron: f64,
    /// inside a gene's span without exon overlap (intron)
    pub intronic: f64,
    /// no gene, but one within 2 kb (unannotated 3' / 5' extension, read-through)
    pub gene_flank: f64,
    pub intergenic: f64,
}

/// A retained-intron candidate: an annotated intron covered by unspliced reads with >= 20 bp of exon on both sides
/// (key: chromosome id, intron start, intron end, gene).
pub type RiKey = (u32, i64, i64, u32);

pub struct UnsplicedReport {
    pub classes: UnsplicedClasses,
    pub covering: AHashMap<RiKey, f64>,
}

pub fn unspliced_report(l: &Reads, an: &Annot, o: &CountOpts) -> UnsplicedReport {
    let mut introns: Vec<Vec<(i64, i64)>> = an.genes.iter().map(|g| { let mut v: Vec<(i64, i64)> = g.units.iter().flat_map(|u| u.chain.iter().copied()).collect(); v.sort_unstable(); v.dedup(); v }).collect();
    introns.shrink_to_fit();
    let cids: Vec<Option<u32>> = l.refs.iter().map(|r| an.cid_of(&r.0)).collect();
    let mut cl = UnsplicedClasses::default();
    let mut cov: AHashMap<RiKey, f64> = AHashMap::new();
    for (k, cnt) in &l.spans {
        let w = *cnt as f64;
        let Some(cid) = cids.get(k.ref_id as usize).copied().flatten() else {
            cl.intergenic += w;
            continue;
        };
        let (a, b) = (k.start as i64, k.end as i64);
        let mut best: Option<(i64, u32)> = None;
        for g in an.genes_overlapping(cid, a, b) {
            let ge = &an.genes[g as usize];
            let ok = match o.strand.as_str() {
                "forward" => (k.strand == 1) == (ge.strand == b'+'),
                "reverse" => (k.strand == 1) != (ge.strand == b'+'),
                _ => true,
            };
            if !ok {
                continue;
            }
            let ov = exon_overlap(&ge.exons, a, b);
            if best.map_or(true, |x| ov > x.0) {
                best = Some((ov, g));
            }
            // retained-intron coverage: both flanks >= 20 bp
            let iv = &introns[g as usize];
            let lo = iv.partition_point(|x| x.0 < a + 20);
            for &(js, je) in &iv[lo..] {
                if je + 20 > b {
                    if js > b {
                        break;
                    }
                    continue;
                }
                *cov.entry((cid, js, je, g)).or_default() += w;
            }
        }
        match best {
            None => {
                if an.genes_overlapping(cid, a - 2000, b + 2000).is_empty() {
                    cl.intergenic += w
                } else {
                    cl.gene_flank += w
                }
            }
            Some((ov, _)) if ov >= o.min_overlap => {
                if (b - a) - ov > 32 {
                    cl.exon_intron += w
                } else {
                    cl.exonic += w
                }
            }
            Some(_) => cl.intronic += w,
        }
    }
    UnsplicedReport { classes: cl, covering: cov }
}

impl UnsplicedClasses {
    pub fn text(&self, sample: &str) -> String {
        let t = (self.exonic + self.exon_intron + self.intronic + self.gene_flank + self.intergenic).max(1.0);
        let p = |x: f64| 100.0 * x / t;
        format!("[{}] unspliced reads {:.0}: inside exons {:.1}%, exon + intron (retained intron / pre-mRNA / unannotated end) {:.1}%, intronic {:.1}%, within 2 kb of a gene {:.1}%, intergenic {:.1}%\n", sample, t, p(self.exonic), p(self.exon_intron), p(self.intronic), p(self.gene_flank), p(self.intergenic))
    }
}

/// Retained-intron candidates of all samples: reads covering the intron with exon flanks against the spliced reads of its junction.
pub fn ri_table(an: &Annot, names: &[String], ls: &[&Reads], reps: &[UnsplicedReport], min_reads: f64) -> String {
    let mut keys: AHashSet<RiKey> = AHashSet::new();
    for r in reps {
        keys.extend(r.covering.iter().filter(|x| *x.1 >= min_reads).map(|x| *x.0));
    }
    let mut keys: Vec<RiKey> = keys.into_iter().collect();
    keys.sort_unstable();
    let spl: Vec<AHashMap<(u32, i64, i64), f64>> = ls
        .iter()
        .map(|l| {
            let cids: Vec<Option<u32>> = l.refs.iter().map(|r| an.cid_of(&r.0)).collect();
            let mut m: AHashMap<(u32, i64, i64), f64> = AHashMap::new();
            for (k, c) in &l.juncs {
                if let Some(cid) = cids.get(k.0 as usize).copied().flatten() {
                    *m.entry((cid, k.1 as i64, k.2 as i64)).or_default() += c.all as f64;
                }
            }
            m
        })
        .collect();
    let mut s = String::from("gene_id,gene,chrom,strand,intron_start,intron_end,length,antisense_gene");
    for n in names {
        let _ = write!(s, ",{n}_retained,{n}_spliced,{n}_ri_ratio");
    }
    s.push('\n');
    for k in keys {
        let g = &an.genes[k.3 as usize];
        let _ = write!(s, "{},{},{},{},{},{},{}", g.id, g.name, an.chroms[k.0 as usize], g.strand as char, k.1, k.2, k.2 - k.1);
        for (i, r) in reps.iter().enumerate() {
            let ret = r.covering.get(&k).copied().unwrap_or(0.0);
            let sp = spl[i].get(&(k.0, k.1, k.2)).copied().unwrap_or(0.0);
            let _ = write!(s, ",{:.0},{:.0},{:.4}", ret, sp, if ret + sp > 0.0 { ret / (ret + sp) } else { f64::NAN });
        }
        s.push('\n');
    }
    s
}

// -------------------------------------------------------------------------------------------------------------------
// coverage (peaks inside gene loci, `Reads::coverage`)
// -------------------------------------------------------------------------------------------------------------------

/// Annotated intron: coverage inside it against the exons next to it.
#[derive(Clone, Debug)]
pub struct IntronCov {
    pub gene: u32,
    pub cid: u32,
    pub js: i64,
    pub je: u32,
    /// mean depth of the intron without 20 bp at both ends, and of the weaker flank (60 bp of exon next to the junction)
    pub inside: f64,
    pub flank: f64,
    /// an annotated gene on the other strand overlaps the intron: the (unstranded) coverage may be its
    pub antisense: Option<u32>,
}

/// A coverage plateau inside the introns of a gene (outside every annotated exon of it): an unannotated exon, a retained part, pre-mRNA.
#[derive(Clone, Debug)]
pub struct IntronPeak {
    pub gene: u32,
    pub cid: u32,
    pub start: i64,
    pub end: i64,
    pub depth: f64,
    pub background: f64,
    /// as in `IntronCov`
    pub antisense: Option<u32>,
    /// mean depth of the spliced reads (known strand) on the gene's strand / the other strand over the peak
    pub spl_sense: f64,
    pub spl_anti: f64,
}

/// The coverage of a sample by the chromosomes of the annotation.
pub struct CovOf<'a> {
    pub all: AHashMap<u32, &'a [Run]>,
    /// of the spliced reads, per strand (1 '+', 2 '-')
    pub spliced: AHashMap<(u32, u8), &'a [Run]>,
}

impl<'a> CovOf<'a> {
    pub fn new(l: &Reads, c: &'a Coverage, an: &Annot) -> CovOf<'a> {
        let cid = |r: u32| an.cid_of(&l.refs[r as usize].0);
        CovOf { all: c.all.iter().filter_map(|(r, v)| Some((cid(*r)?, v.as_slice()))).collect(), spliced: c.spliced.iter().filter_map(|((r, s), v)| Some(((cid(*r)?, *s), v.as_slice()))).collect() }
    }
}

/// (sense, antisense) mean depth of the spliced reads over [a, b) for a gene on `strand`
pub fn spliced_depths(cov_s: &AHashMap<(u32, u8), &[Run]>, cid: u32, strand: u8, a: i64, b: i64) -> (f64, f64) {
    let (sense, anti) = if strand == b'-' { (2u8, 1u8) } else { (1u8, 2u8) };
    let f = |s: u8| cov_s.get(&(cid, s)).map_or(0.0, |r| mean_depth(r, a, b));
    (f(sense), f(anti))
}

pub fn intron_coverage(cov: &CovOf, an: &Annot) -> Vec<IntronCov> {
    let mut out = Vec::new();
    for (gi, g) in an.genes.iter().enumerate() {
        let Some(runs) = cov.all.get(&g.cid) else { continue };
        let mut ints: Vec<(i64, i64)> = g.units.iter().flat_map(|u| u.chain.iter().copied()).collect();
        ints.sort_unstable();
        ints.dedup();
        for (js, je) in ints {
            // an intron that holds an exon of another isoform is not a pure intron: its coverage says nothing about retention
            if je - js < 80 || g.exons.iter().any(|x| x.0 < je - 20 && x.1 > js + 20) {
                continue;
            }
            let inside = mean_depth(runs, js + 20, je - 20);
            let (a, b) = (mean_depth(runs, js - 60, js - 5), mean_depth(runs, je + 5, je + 60));
            let antisense = an.genes_overlapping(g.cid, js, je).into_iter().find(|&o| an.genes[o as usize].strand != g.strand && an.genes[o as usize].strand != b'.');
            out.push(IntronCov { gene: gi as u32, cid: g.cid, js, je: je as u32, inside, flank: a.min(b), antisense });
        }
    }
    out
}

pub fn intron_peaks(cov: &CovOf, an: &Annot, min_len: i64, max_len: i64, min_fold: f64) -> Vec<IntronPeak> {
    let mut out = Vec::new();
    for (gi, g) in an.genes.iter().enumerate() {
        let Some(runs) = cov.all.get(&g.cid) else { continue };
        // merged exons of the gene -> intron regions
        let mut ex = g.exons.clone();
        ex.sort_unstable();
        let mut merged: Vec<(i64, i64)> = Vec::new();
        for (s, e) in ex {
            match merged.last_mut() {
                Some(m) if s <= m.1 => m.1 = m.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        for w in merged.windows(2) {
            let (a, b) = (w[0].1, w[1].0);
            if b - a < min_len {
                continue;
            }
            // plateaus: runs of the region joined over gaps <= 10 bp
            let k = runs.partition_point(|r| (r.1 as i64) <= a);
            let mut cur: Option<(i64, i64)> = None;
            let mut plateaus: Vec<(i64, i64)> = Vec::new();
            for r in runs[k..].iter().take_while(|r| (r.0 as i64) < b) {
                let (s, e) = ((r.0 as i64).max(a), (r.1 as i64).min(b));
                match cur {
                    Some(c) if s - c.1 <= 10 => cur = Some((c.0, e)),
                    Some(c) => {
                        plateaus.push(c);
                        cur = Some((s, e));
                    }
                    None => cur = Some((s, e)),
                }
            }
            plateaus.extend(cur);
            for (s, e) in plateaus {
                if e - s < min_len || e - s > max_len {
                    continue;
                }
                let depth = mean_depth(runs, s, e);
                let (ba, bb) = ((s - 200).max(a), (e + 200).min(b));
                let bg_len = (s - ba) + (bb - e);
                let bg = if bg_len > 0 { (mean_depth(runs, ba, s) * (s - ba) as f64 + mean_depth(runs, e, bb) * (bb - e) as f64) / bg_len as f64 } else { 0.0 };
                if (depth + 0.5) / (bg + 0.5) >= min_fold {
                    let antisense = an.genes_overlapping(g.cid, s, e).into_iter().find(|&o| an.genes[o as usize].strand != g.strand && an.genes[o as usize].strand != b'.');
                    let (spl_sense, spl_anti) = spliced_depths(&cov.spliced, g.cid, g.strand, s, e);
                    out.push(IntronPeak { gene: gi as u32, cid: g.cid, start: s, end: e, depth, background: bg, antisense, spl_sense, spl_anti });
                }
            }
        }
    }
    out
}

/// introns x samples: coverage inside / next to it and the ratio; only introns with a ratio >= `min_ratio` and flank depth >= `min_flank` in some sample
pub fn ri_cov_table(an: &Annot, names: &[String], cov: &[Vec<IntronCov>], min_ratio: f64, min_flank: f64) -> String {
    type K = (u32, u32, i64, u32);
    let mut m: AHashMap<K, Vec<Option<(f64, f64)>>> = AHashMap::new();
    let mut anti: AHashMap<K, u32> = AHashMap::new();
    for (i, v) in cov.iter().enumerate() {
        for c in v {
            let e = m.entry((c.gene, c.cid, c.js, c.je)).or_insert_with(|| vec![None; cov.len()]);
            e[i] = Some((c.inside, c.flank));
            if let Some(a) = c.antisense {
                anti.insert((c.gene, c.cid, c.js, c.je), a);
            }
        }
    }
    let mut keys: Vec<K> = m.iter().filter(|(_, v)| v.iter().flatten().any(|&(i, f)| f >= min_flank && i / f >= min_ratio)).map(|(k, _)| *k).collect();
    keys.sort_unstable();
    let mut s = String::from("gene_id,gene,chrom,strand,intron_start,intron_end,length");
    for n in names {
        let _ = write!(s, ",{n}_inside,{n}_flank,{n}_ratio");
    }
    s.push('\n');
    for k in keys {
        let g = &an.genes[k.0 as usize];
        let _ = write!(s, "{},{},{},{},{},{},{},{}", g.id, g.name, an.chroms[k.1 as usize], g.strand as char, k.2, k.3, k.3 as i64 - k.2, anti.get(&k).map_or("NA".to_string(), |&a| an.genes[a as usize].name.clone()));
        for x in &m[&k] {
            match x {
                Some((i, f)) => {
                    let _ = write!(s, ",{:.1},{:.1},{:.3}", i, f, if *f > 0.0 { i / f } else { f64::NAN });
                }
                None => s.push_str(",NA,NA,NA"),
            }
        }
        s.push('\n');
    }
    s
}

pub fn peak_table(an: &Annot, names: &[String], peaks: &[Vec<IntronPeak>]) -> String {
    let mut s = String::from("sample,gene_id,gene,biotype,chrom,strand,start,end,length,depth,background,fold,antisense_gene,spliced_sense,spliced_antisense\n");
    for (n, v) in names.iter().zip(peaks) {
        for p in v {
            let g = &an.genes[p.gene as usize];
            let _ = writeln!(s, "{},{},{},{},{},{},{},{},{},{:.1},{:.1},{:.1},{},{:.1},{:.1}", n, g.id, g.name, g.biotype, an.chroms[p.cid as usize], g.strand as char, p.start + 1, p.end, p.end - p.start, p.depth, p.background, (p.depth + 0.5) / (p.background + 0.5), p.antisense.map_or("NA".to_string(), |a| an.genes[a as usize].name.clone()), p.spl_sense, p.spl_anti);
        }
    }
    s
}
