//! What the reads of a gene say about its transcripts: whole, short of one end, or another chain; and which of its exons occur
//! together in one read. cDNA reads often stop before the 5' end, so a read short of an end is never counted as evidence of a short
//! transcript unless it has all introns of one. The ends of the annotation are often not those used in a tissue: an end is also
//! where the reads with all introns of the transcript pile up.
use crate::annot::{Annot, Gene, Unit};
use crate::compare::bh;
use crate::filter::{FChain, Filtered};
use crate::reads::Ends;
use crate::vgtf::{chain_gene, peak};
use he_hash::AHashMap;
use hesjc_core::feat::evcount::fisher;
use std::fmt::Write as _;

#[derive(Clone, Debug)]
pub struct SupportOpts {
    /// a read reaches an end of a transcript when it stops at most this many bases short of it, or of the end the reads show
    pub end_tol: i64,
    /// bases a read may run past an exon edge into the intron and still fit
    pub over: i64,
    /// exon pairs found by the program: reads with, and reads without, each of the two exons
    pub min_reads: f64,
    /// ... and the least share of the reads that reach past both its edges (an exon edge misplaced in a few reads is no exon)
    pub min_share: f64,
}

impl Default for SupportOpts {
    fn default() -> Self {
        SupportOpts { end_tol: 50, over: 10, min_reads: 5.0, min_share: 0.05 }
    }
}

/// How a read relates to a transcript it fits.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Fit {
    /// all introns, both ends reached
    Full,
    /// all introns, an end not reached
    Introns,
    /// the introns from some point on to the 3' end
    Short5,
    /// the introns from the 5' end up to some point
    Short3,
    Internal,
}

impl Fit {
    pub const ALL: [Fit; 5] = [Fit::Full, Fit::Introns, Fit::Short5, Fit::Short3, Fit::Internal];

    pub fn name(self) -> &'static str {
        ["full_length", "all_introns", "short_5", "short_3", "internal"][self as usize]
    }
}

#[derive(Clone, Copy)]
struct Tx<'a> {
    id: &'a str,
    chain: &'a [(i64, i64)],
    start: i64,
    end: i64,
    /// the lower and upper end the reads show
    seen: [Option<i64>; 2],
}

/// The 15 bp where most of the reads with the introns `j` start (or stop), if at least 40% and three of them do.
fn seen(chains: &[&FChain], j: &[(i64, i64)]) -> [Option<i64>; 2] {
    let of: Vec<&Ends> = chains.iter().filter(|c| c.j == j).flat_map(|c| &c.ends).collect();
    let n: u32 = of.iter().map(|e| e.2).sum();
    [|e: &Ends| e.0, |e: &Ends| e.1].map(|at| {
        let mut v: Vec<(i64, u32)> = of.iter().map(|e| (at(e) as i64, e.2)).collect();
        v.sort_unstable();
        peak(&v).filter(|p| p.1 >= 3 && p.1 as f64 >= 0.4 * n as f64).map(|p| p.0)
    })
}

/// The spliced transcripts of a gene.
fn txs<'a>(g: &'a Gene, chains: &[&FChain]) -> Vec<Tx<'a>> {
    let of_unit = |u: &'a Unit| {
        let seen = seen(chains, &u.chain);
        u.tx.iter().zip(&u.ends).map(move |(id, e)| Tx { id, chain: &u.chain, start: e.0, end: e.1, seen })
    };
    g.units.iter().filter(|u| !u.chain.is_empty()).flat_map(of_unit).collect()
}

/// A read (introns `j`, from `s` to `e`) on a transcript: its fit, and how far it stops short of the 5' and 3' end (negative: past it).
/// None: it is of another transcript.
fn fit(j: &[(i64, i64)], s: i64, e: i64, t: &Tx, minus: bool, o: &SupportOpts) -> Option<(Fit, i64, i64)> {
    let i = t.chain.iter().position(|x| *x == j[0])?;
    let k = i + j.len();
    if t.chain.get(i..k)? != j {
        return None;
    }
    let (left, right) = (i == 0, k == t.chain.len());
    // the outer blocks stay in their exons where the transcript goes on
    if (!left && s < t.chain[i - 1].1 - o.over) || (!right && e > t.chain[k].0 + o.over) {
        return None;
    }
    let (gl, gr) = (s - t.start, t.end - e);
    let ((g5, g3), (at5, at3)) = if minus { ((gr, gl), (right, left)) } else { ((gl, gr), (left, right)) };
    let reached = |gap: i64, seen: Option<i64>| gap <= o.end_tol || seen.is_some_and(|x| x <= o.end_tol);
    let whole = reached(gl, t.seen[0].map(|p| s - p)) && reached(gr, t.seen[1].map(|p| p - e));
    let f = match (at5, at3) {
        (true, true) if whole => Fit::Full,
        (true, true) => Fit::Introns,
        (false, true) => Fit::Short5,
        (true, false) => Fit::Short3,
        (false, false) => Fit::Internal,
    };
    Some((f, g5, g3))
}

fn median(v: &mut [(i64, u32)]) -> String {
    v.sort_unstable();
    let n: u64 = v.iter().map(|x| x.1 as u64).sum();
    let mut c = 0;
    v.iter().find(|x| { c += x.1 as u64; 2 * c >= n }).map(|x| x.0.to_string()).unwrap_or_default()
}

/// The spliced reads of each of these genes (kept chains, each to the one gene that has most of its introns).
pub fn of_genes<'a>(f: &'a Filtered, an: &Annot, genes: &[u32]) -> Vec<Vec<&'a FChain>> {
    let at: AHashMap<u32, usize> = genes.iter().enumerate().map(|(i, g)| (*g, i)).collect();
    let near = |c: &FChain| genes.iter().any(|&g| { let g = &an.genes[g as usize]; g.cid == c.cid && g.start < c.j[c.j.len() - 1].1 && g.end > c.j[0].0 });
    let mut v = vec![Vec::new(); genes.len()];
    for c in f.chains.iter().filter(|c| near(c)) {
        if let Some(&i) = chain_gene(an, c.cid, c.strand, &c.j).and_then(|g| at.get(&g)) {
            v[i].push(c);
        }
    }
    v
}

pub const TX_HEAD: &str = "sample,gene_id,gene,transcript,introns,full_length,all_introns,short_5,short_3,internal,only_this,median_short_of_5,median_short_of_3,end5_of_reads,end3_of_reads\n";
pub const READ_HEAD: &str = "sample,gene_id,gene,chrom,strand,start,end,reads,introns,class,transcripts\n";
pub const PAIR_HEAD: &str = "sample,gene,first,second,both,first_only,second_only,neither,log2_or,p,q\n";

/// Per transcript the reads by fit; `all_introns` are those short of an end, `only_this` the reads that fit no other transcript of the
/// gene; the medians are over the reads with all introns, against the annotated ends; then the ends these reads show. `keep`: whether to write a transcript with so many reads.
pub fn tx_rows(sample: &str, g: &Gene, chains: &[&FChain], keep: impl Fn(&str, u64) -> bool, o: &SupportOpts) -> String {
    let t = txs(g, chains);
    let mut n = vec![([0u64; 5], 0u64, Vec::new(), Vec::new()); t.len()];
    for c in chains {
        for &(s, e, r) in &c.ends {
            let hits: Vec<(usize, (Fit, i64, i64))> = t.iter().enumerate().filter_map(|(i, t)| Some((i, fit(&c.j, s as i64, e as i64, t, g.strand == b'-', o)?))).collect();
            for &(i, (f, g5, g3)) in &hits {
                let x = &mut n[i];
                x.0[f as usize] += r as u64;
                x.1 += if hits.len() == 1 { r as u64 } else { 0 };
                if f <= Fit::Introns {
                    x.2.push((g5, r));
                    x.3.push((g3, r));
                }
            }
        }
    }
    let mut out = String::new();
    for (t, (n, only, mut g5, mut g3)) in t.iter().zip(n).filter(|x| keep(x.0.id, x.1.0.iter().sum())) {
        let [a, b, c, d, e] = n;
        let at = |upper: bool| t.seen[upper as usize].map(|x| x.to_string()).unwrap_or_default();
        let _ = writeln!(out, "{sample},{},{},{},{},{a},{b},{c},{d},{e},{only},{},{},{},{}", g.id, g.name, t.id, t.chain.len(), median(&mut g5), median(&mut g3), at(g.strand == b'-'), at(g.strand != b'-'));
    }
    out
}

/// Every read shape of the gene: introns, ends, reads, its best fit and the transcripts it has that fit with (`novel_chain`: none).
pub fn read_rows(sample: &str, an: &Annot, g: &Gene, chains: &[&FChain], o: &SupportOpts) -> String {
    let t = txs(g, chains);
    let chrom = &an.chroms[g.cid as usize];
    let mut out = String::new();
    for c in chains {
        let introns = c.j.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(";");
        for &(s, e, r) in &c.ends {
            let hits: Vec<(Fit, &str)> = t.iter().filter_map(|t| Some((fit(&c.j, s as i64, e as i64, t, g.strand == b'-', o)?.0, t.id))).collect();
            let best = hits.iter().map(|x| x.0).min();
            let ids: Vec<&str> = hits.iter().filter(|x| Some(x.0) == best).map(|x| x.1).collect();
            let _ = writeln!(out, "{sample},{},{},{chrom},{},{s},{e},{r},{introns},{},{}", g.id, g.name, g.strand as char, best.map_or("novel_chain", Fit::name), ids.join(";"));
        }
    }
    out
}

/// Whether a chain has the exon between two of its introns (Some(true)), skips it (Some(false)), or does not tell.
fn has(j: &[(i64, i64)], x: (i64, i64)) -> Option<bool> {
    if j.windows(2).any(|w| (w[0].1, w[1].0) == x) {
        return Some(true);
    }
    j.iter().any(|i| i.0 <= x.0 && i.1 >= x.1).then_some(false)
}

pub struct Pair {
    pub a: (i64, i64),
    pub b: (i64, i64),
    /// both, first only, second only, neither
    pub n: [f64; 4],
}

pub fn pair(chains: &[&FChain], a: (i64, i64), b: (i64, i64)) -> Pair {
    let mut n = [0.0; 4];
    for c in chains {
        if let (Some(x), Some(y)) = (has(&c.j, a), has(&c.j, b)) {
            n[2 * !x as usize + !y as usize] += c.n;
        }
    }
    Pair { a, b, n }
}

/// Every two exons of these chains that are both with and without in enough reads that tell both, first = 5' of the two.
pub fn pairs(chains: &[&FChain], minus: bool, o: &SupportOpts) -> Vec<Pair> {
    let mut ex: Vec<(i64, i64)> = chains.iter().flat_map(|c| c.j.windows(2).map(|w| (w[0].1, w[1].0))).collect();
    ex.sort_unstable();
    ex.dedup();
    ex.retain(|&x| {
        let (mut n, mut all) = ([0.0; 2], 0.0);
        for c in chains.iter().filter(|c| c.j[0].0 <= x.0 && c.j[c.j.len() - 1].1 >= x.1) {
            all += c.n;
            if let Some(h) = has(&c.j, x) {
                n[h as usize] += c.n;
            }
        }
        n[0].min(n[1]) >= o.min_reads.max(o.min_share * all)
    });
    let mut v = Vec::new();
    for (i, &a) in ex.iter().enumerate() {
        for &b in ex[i + 1..].iter().filter(|b| b.0 >= a.1) {
            let p = if minus { pair(chains, b, a) } else { pair(chains, a, b) };
            let [n11, n10, n01, n00] = p.n;
            if [n11 + n10, n01 + n00, n11 + n01, n10 + n00].iter().all(|&m| m >= o.min_reads) {
                v.push(p);
            }
        }
    }
    v
}

/// Rows of exon pairs, q over the pairs given (Benjamini-Hochberg).
pub fn pair_rows(sample: &str, v: &[(String, String, Pair)]) -> String {
    let p: Vec<f64> = v.iter().map(|x| { let n = x.2.n.map(|y| y.round() as u64); fisher(n[0], n[1], n[2], n[3]) }).collect();
    let q = bh(&p);
    let mut out = String::new();
    for (i, (gene, chrom, x)) in v.iter().enumerate() {
        let [a, b, c, d] = x.n;
        let or = ((a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5))).log2();
        let _ = writeln!(out, "{sample},{gene},{chrom}:{}-{},{chrom}:{}-{},{a:.0},{b:.0},{c:.0},{d:.0},{or:.3},{:.3e},{:.3e}", x.a.0, x.a.1, x.b.0, x.b.1, p[i], q[i]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_and_pairs() {
        let o = SupportOpts::default();
        let long = [(200, 300), (400, 500), (600, 700)];
        let t = Tx { id: "T", chain: &long, start: 100, end: 900, seen: [None; 2] };
        let f = |j: &[(i64, i64)], s, e, minus| fit(j, s, e, &t, minus, &o);
        assert_eq!(f(&long, 120, 880, false), Some((Fit::Full, 20, 20)));
        assert_eq!(f(&long, 180, 880, false).unwrap().0, Fit::Introns);
        assert_eq!(fit(&long, 180, 880, &Tx { seen: [Some(170), None], ..t }, false, &o).unwrap().0, Fit::Full);
        assert_eq!(f(&long[1..], 310, 880, false).unwrap().0, Fit::Short5);
        assert_eq!(f(&long[1..], 310, 880, true).unwrap().0, Fit::Short3);
        assert_eq!(f(&long[1..2], 310, 590, false).unwrap().0, Fit::Internal);
        // starts in the intron before: another transcript
        assert_eq!(f(&long[1..], 250, 880, false), None);
        assert_eq!(f(&[(200, 500)], 120, 590, false), None);
        let c = |j: &[(i64, i64)], n| FChain { cid: 0, strand: 1, j: j.to_vec(), n, ends: vec![] };
        let v = [c(&long, 9.0), c(&[(200, 700)], 7.0), c(&[(200, 500), (600, 700)], 1.0), c(&long[1..], 50.0)];
        let v: Vec<&FChain> = v.iter().collect();
        let p = pairs(&v, false, &o);
        assert_eq!((p.len(), p[0].a, p[0].b, p[0].n), (1, (300, 400), (500, 600), [9.0, 0.0, 1.0, 7.0]));
    }
}
