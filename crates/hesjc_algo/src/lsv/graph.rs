//! The splice graph of a gene, and the local splicing variations in it.
use super::EvParams;
use crate::indexer::jcdb::JcDb;
use crate::jmat::JuncMatrix;
use he_par::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Exon {
    pub s: i64,
    pub e: i64,
    pub annotated: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Junction,
    Intron,
}

/// The intron [js, je) between the exons `left` and `right` (genomic order): spliced out, or retained.
#[derive(Clone, Debug)]
pub struct Edge {
    pub kind: Kind,
    pub js: i64,
    pub je: i64,
    pub left: usize,
    pub right: usize,
    pub annotated: bool,
    /// read often enough (`EvParams::seen`)
    pub seen: bool,
    /// per sample; intron: the mean of its two ends
    pub reads: Vec<u32>,
}

#[derive(Clone, Debug)]
pub struct SgGene {
    /// index into `JcDb::genes`
    pub gene: u32,
    pub cid: u32,
    pub strand: u8,
    pub exons: Vec<Exon>,
    pub edges: Vec<Edge>,
}

/// The edges that leave (`s`, source) or enter (`t`, target) an exon in the direction of transcription.
#[derive(Clone, Debug)]
pub struct Lsv {
    /// index into the genes of the graph
    pub gene: usize,
    pub side: char,
    pub exon: usize,
    pub edges: Vec<usize>,
}

/// The junctions of a gene: (js, je) and the reads of every sample, sorted.
pub type GeneJuncs = Vec<((i64, i64), Vec<u32>)>;

/// The junctions inside every gene, on its strand or without one.
pub fn jmat__genes(db: &JcDb, m: &JuncMatrix) -> Vec<GeneJuncs> {
    let cid: Vec<Option<u32>> = m.chroms.iter().map(|c| db.chrom_id(c)).collect();
    let rows: Vec<usize> = (0..m.juncs.len()).collect();
    let mut hits: Vec<(u32, (i64, i64), usize)> = rows
        .par()
        .flat_map(|&i| {
            let j = &m.juncs[i];
            let strand = matches!(j.strand, b'+' | b'-').then_some(j.strand);
            let of = |c: u32| db.genes_containing(c, j.js - 1, j.je + 1, strand).into_iter().map(|g| (g, (j.js, j.je), i)).collect::<Vec<_>>();
            cid[j.chrom as usize].map(of).unwrap_or_default().into_iter()
        })
        .collect();
    hits.par_sort_unstable();
    let mut out: Vec<GeneJuncs> = vec![Vec::new(); db.genes.len()];
    for (g, at, i) in hits {
        let v = &mut out[g as usize];
        match v.last_mut() {
            // the same junction with and without a strand
            Some(x) if x.0 == at => x.1.iter_mut().zip(m.row(i)).for_each(|(a, b)| *a += b),
            _ => v.push((at, m.row(i).to_vec())),
        }
    }
    out
}

/// The exons of a gene as disjoint intervals: overlapping exons are one. An exon that runs over an intron of the gene retains it:
/// it counts without that intron, so that a retained intron does not join its two neighbours.
pub fn exons_of(exons: &[(i64, i64)], introns: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut v: Vec<(i64, i64)> = Vec::new();
    for &(s, e) in exons {
        let mut cur = s;
        // sorted by start
        for &(a, b) in introns.iter().filter(|x| s < x.0 && x.1 < e) {
            if a > cur {
                v.push((cur, a));
            }
            cur = cur.max(b);
        }
        v.push((cur, e));
    }
    v.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::new();
    for (s, e) in v {
        match out.last_mut() {
            Some(x) if s < x.1 => x.1 = x.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// The exon with the base `pos` (disjoint exons, sorted).
fn at(exons: &[Exon], pos: i64) -> Option<usize> {
    let i = exons.partition_point(|x| x.e <= pos);
    (i < exons.len() && exons[i].s <= pos).then_some(i)
}

/// Give every splice site an exon. `starts` / `ends`: the first and last bases of exons that the junctions need, sorted.
fn cover(exons: &mut Vec<Exon>, starts: &[i64], ends: &[i64], p: &EvParams) {
    let put = |exons: &mut Vec<Exon>, s: i64, e: i64| {
        let i = exons.partition_point(|x| x.s < s);
        exons.insert(i, Exon { s, e, annotated: false });
    };
    // from the nearest site to the exon outwards, so that an extension covers the sites between
    for &a in starts.iter().rev() {
        if at(exons, a).is_some() {
            continue;
        }
        let next = exons.partition_point(|x| x.s <= a);
        // an unannotated exon: from this start to the first unannotated end before the next exon
        let limit = exons.get(next).map_or(i64::MAX, |x| x.s).min(a + p.max_denovo_exon);
        let end = ends.get(ends.partition_point(|&d| d < a)).copied().filter(|&d| d < limit);
        match (exons.get_mut(next), end) {
            (_, Some(d)) => put(exons, a, d + 1),
            (Some(x), None) if x.s - a <= p.max_extension => x.s = a,
            _ => put(exons, a, a + 1),
        }
    }
    for &d in ends {
        if at(exons, d).is_some() {
            continue;
        }
        let next = exons.partition_point(|x| x.s <= d);
        match next.checked_sub(1) {
            Some(k) if d + 1 - exons[k].e <= p.max_extension => exons[k].e = d + 1,
            _ => put(exons, d, d + 1),
        }
    }
}

/// The exons and junctions of a gene: every annotated junction, and the others that are read often enough. A junction that only another
/// gene is annotated with is left to that gene.
pub fn gene__graph(db: &JcDb, gene: u32, mut juncs: GeneJuncs, n: usize, p: &EvParams) -> SgGene {
    let g = &db.genes[gene as usize];
    let introns = g.introns();
    let known = |j: &(i64, i64)| introns.binary_search(j).is_ok();
    let cid = db.gene_cid(gene);
    juncs.retain(|(j, r)| known(j) || p.seen(r, false) && db.junction_mask(cid, j.0, j.1) == 0);
    for &j in &introns {
        if let Err(i) = juncs.binary_search_by_key(&j, |x| x.0) {
            juncs.insert(i, (j, vec![0; n]));
        }
    }
    let mut exons: Vec<Exon> = exons_of(&g.exons, &introns).into_iter().map(|(s, e)| Exon { s, e, annotated: true }).collect();
    let sites = |f: fn(&(i64, i64)) -> i64| {
        let mut v: Vec<i64> = juncs.iter().map(|x| f(&x.0)).collect();
        v.sort_unstable();
        v.dedup();
        v.retain(|&x| at(&exons, x).is_none());
        v
    };
    let (starts, ends) = (sites(|j| j.1), sites(|j| j.0 - 1));
    cover(&mut exons, &starts, &ends, p);
    let edges = juncs
        .into_iter()
        .filter_map(|((js, je), reads)| {
            let (left, right) = (at(&exons, js - 1)?, at(&exons, je)?);
            let annotated = known(&(js, je));
            (left < right).then(|| Edge { kind: Kind::Junction, js, je, left, right, annotated, seen: p.seen(&reads, annotated), reads })
        })
        .collect();
    SgGene { gene, cid, strand: g.strand, exons, edges }
}

/// An intron between two neighbouring exons that may be retained.
#[derive(Clone, Copy, Debug)]
pub struct Gap {
    pub gene: usize,
    /// the exon before it; the other one is `left + 1`
    pub left: usize,
    pub cid: u32,
    pub strand: u8,
    pub js: i64,
    pub je: i64,
    pub annotated: bool,
}

/// The gaps between annotated exons. One that ends inside an exon of another gene is left out unless the annotation retains it: the
/// reads there are those of the exon.
pub fn gaps(db: &JcDb, genes: &[SgGene], p: &EvParams) -> Vec<Gap> {
    let idx: Vec<usize> = (0..genes.len()).collect();
    idx.par()
        .flat_map(|&gene| {
            let g = &genes[gene];
            let own = &db.genes[g.gene as usize];
            let foreign = |pos: i64| {
                db.genes_overlapping(g.cid, pos, pos + 1).into_iter().any(|o| {
                    let x = &db.genes[o as usize];
                    o != g.gene && (p.lib == crate::indexer::sjc::LibType::Unstranded || x.strand == g.strand) && x.exons.iter().any(|e| e.0 <= pos && pos < e.1)
                })
            };
            let one = |left: usize| {
                let (a, b) = (g.exons[left], g.exons[left + 1]);
                let (js, je) = (a.e, b.s);
                let annotated = own.gap_retained(js, je);
                let ok = a.annotated && b.annotated && je - js >= 2 * p.anchor && (annotated || !(foreign(js) || foreign(je - 1)));
                ok.then_some(Gap { gene, left, cid: g.cid, strand: g.strand, js, je, annotated })
            };
            (0..g.exons.len().saturating_sub(1)).filter_map(one).collect::<Vec<_>>().into_iter()
        })
        .collect()
}

/// The gaps as edges: the annotated ones, and those with enough reads across both ends. `reads[gap]`: per sample, at each end.
pub fn add_introns(genes: &mut [SgGene], gaps: Vec<Gap>, reads: Vec<Vec<[u32; 2]>>, p: &EvParams) {
    for (x, r) in gaps.into_iter().zip(reads) {
        let low: Vec<u32> = r.iter().map(|v| v[0].min(v[1])).collect();
        let seen = p.seen(&low, x.annotated);
        if seen || x.annotated {
            let reads = r.iter().map(|v| (v[0] + v[1]).div_ceil(2)).collect();
            genes[x.gene].edges.push(Edge { kind: Kind::Intron, js: x.js, je: x.je, left: x.left, right: x.left + 1, annotated: x.annotated, seen, reads });
        }
    }
}

/// The variations of a gene: two or more edges on one side of an exon, one of them read often enough. A set of edges that lies within
/// another one adds nothing and is left out (of two equal sets the source stays).
pub fn gene__lsvs(gene: usize, g: &SgGene) -> Vec<Lsv> {
    let mut v: Vec<Lsv> = Vec::new();
    for exon in 0..g.exons.len() {
        for side in ['s', 't'] {
            let leaves_right = (side == 's') == (g.strand != b'-');
            let edges: Vec<usize> = (0..g.edges.len()).filter(|&k| exon == if leaves_right { g.edges[k].left } else { g.edges[k].right }).collect();
            if edges.len() >= 2 && edges.iter().any(|&k| g.edges[k].seen) {
                v.push(Lsv { gene, side, exon, edges });
            }
        }
    }
    let within = |a: &Lsv, b: &Lsv| a.edges.iter().all(|k| b.edges.contains(k)) && (a.edges.len() < b.edges.len() || (a.side == 't' && b.side == 's'));
    let keep: Vec<bool> = v.iter().map(|a| !v.iter().any(|b| within(a, b))).collect();
    let mut k = keep.iter();
    v.retain(|_| *k.next().expect("one flag per variation"));
    v
}
