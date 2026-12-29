//! Reading-frame consequences of splice junctions, propagated over a gene's splice graph.
//!
//! The graph holds every annotated exon and intron of the gene (all biotypes) plus optional novel exons and junctions,
//! so a junction gets a label from the gene's coding frame even when no transcript model contains it. Work is done in
//! transcript orientation ("oriented" coordinates: genomic on '+', negated on '-', so 5' -> 3' is ascending).
//!
//! - reference frame: the codon position of every base covered by a verified CDS (ATG at the start, the first in-frame
//!   stop at the annotated end); a base can carry several when coding transcripts use different frames.
//! - forward pass: translation states reaching the start of every exon, from the annotated start codons over all paths,
//!   including the distance travelled since an annotated stop (3' UTR) or the fact that a premature stop was passed.
//! - junction: the states at its donor; a state on the reference frame there is followed through the acceptor until it is
//!   back on the reference frame over a whole exon (no consequence), meets a stop codon (PTC; NMD by the distance to the
//!   last downstream junction on each path) or runs off a 3' end. A stop inside the donor exon's sequence beyond the
//!   reference (a longer exon from an alternative 5' splice site) is charged to that donor.
pub mod novel;
pub mod output;
#[cfg(test)]
mod tests;

use hesjc_core::indexer::jcdb::fasta::Fasta;
use hesjc_core::indexer::jcdb::gtf::bio;
use hesjc_core::indexer::jcdb::{Gene, JcDb};
use he_hash::AHashMap;

/// a retained intron is read at most this far for a stop codon
const RI_MAX: i64 = 5000;

#[derive(Clone, Debug)]
pub struct NmdParams {
    /// a stop codon this far (nt) or more upstream of the last exon junction triggers NMD
    pub nmd_distance: i64,
    /// a novel splice site outside every exon extends the nearest exon by at most this much
    pub max_ext: i64,
    /// take the 3' end of every transcript as a real end. Off: an exon without any junction after it whose 3' end lies inside a
    /// longer exon that does have one (a transcript fragment cut short) continues as that longer exon
    pub fragment_ends: bool,
}

impl Default for NmdParams {
    fn default() -> Self {
        NmdParams { nmd_distance: 50, max_ext: 1000, fragment_ends: false }
    }
}

/// Genomic sequence source (upper case, forward strand).
pub trait SeqSrc: Sync {
    fn seq(&self, chrom: &str, s: i64, e: i64) -> Option<Vec<u8>>;
}

impl SeqSrc for Fasta {
    fn seq(&self, chrom: &str, s: i64, e: i64) -> Option<Vec<u8>> {
        self.fetch(chrom, s, e)
    }
}

/// Novel structures of one gene, genomic 0-based half-open exons and introns (js, je).
#[derive(Clone, Debug, Default)]
pub struct Extra {
    pub exons: Vec<(i64, i64)>,
    pub junctions: Vec<(i64, i64)>,
}

/// Outcome bits of following a translation state downstream.
pub mod oc {
    /// premature stop, NMD on some path
    pub const PTC_NMD: u16 = 1;
    /// premature stop, escaping NMD on some path
    pub const PTC_ESC: u16 = 2;
    /// annotated stop codon, no junction beyond the NMD distance on some path
    pub const NORM_OK: u16 = 4;
    /// annotated stop codon with a junction beyond the NMD distance (3' UTR intron) on some path
    pub const NORM_EJC: u16 = 8;
    /// no stop before a 3' end
    pub const NONSTOP: u16 = 16;
    /// back on the reference frame
    pub const REJOIN: u16 = 32;
    /// the premature stop lies inside the reference coding region (read in another frame)
    pub const IN_REF: u16 = 64;
    /// the premature stop lies outside the reference coding region (inserted / non-coding sequence)
    pub const IN_NONREF: u16 = 128;
    pub const PTC: u16 = PTC_NMD | PTC_ESC;

    pub fn letters(m: u16) -> String {
        let names = [(PTC_NMD, "ptc_nmd"), (PTC_ESC, "ptc_escape"), (NORM_OK, "stop"), (NORM_EJC, "stop_ejc"), (NONSTOP, "nonstop"), (REJOIN, "rejoin"), (IN_REF, "in_ref"), (IN_NONREF, "in_nonref")];
        let v: Vec<&str> = names.iter().filter(|(b, _)| m & b != 0).map(|x| x.1).collect();
        if v.is_empty() {
            "NA".into()
        } else {
            v.join("|")
        }
    }

    /// NMD call of one state's outcome
    pub fn call(m: u16) -> &'static str {
        if m & PTC_NMD != 0 && m & (PTC_ESC | REJOIN | NORM_OK | NONSTOP) == 0 {
            "nmd"
        } else if m & PTC_NMD != 0 {
            "nmd_partial"
        } else if m & PTC_ESC != 0 {
            "escape"
        } else {
            "none"
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Out {
    pub mask: u16,
    /// distance (nt) from the entry point to the end of the stop codon, over the paths that stop (negative: before it)
    pub dmin: i64,
    pub dmax: i64,
    /// distance (nt) from the end of a premature stop codon to the last downstream junction over the paths (-1: stop in the last exon)
    pub emin: i64,
    pub emax: i64,
    /// length of the exon holding the premature stop codon, over the paths
    pub xmin: i64,
    pub xmax: i64,
}

impl Out {
    fn none() -> Out {
        Out { mask: 0, dmin: i64::MAX, dmax: i64::MIN, emin: i64::MAX, emax: i64::MIN, xmin: i64::MAX, xmax: i64::MIN }
    }
    fn of(mask: u16, d: Option<i64>) -> Out {
        match d {
            Some(d) => Out { mask, dmin: d, dmax: d, ..Out::none() },
            None => Out { mask, ..Out::none() },
        }
    }
    fn merge(&mut self, o: Out) {
        self.mask |= o.mask;
        self.dmin = self.dmin.min(o.dmin);
        self.dmax = self.dmax.max(o.dmax);
        self.emin = self.emin.min(o.emin);
        self.emax = self.emax.max(o.emax);
        self.xmin = self.xmin.min(o.xmin);
        self.xmax = self.xmax.max(o.xmax);
    }
    fn shift(mut self, by: i64) -> Out {
        if self.dmin != i64::MAX {
            self.dmin += by;
            self.dmax += by;
        }
        self
    }
    pub fn dist(&self) -> Option<(i64, i64)> {
        (self.dmin != i64::MAX).then_some((self.dmin, self.dmax))
    }
    pub fn ejc(&self) -> Option<(i64, i64)> {
        (self.emin != i64::MAX).then_some((self.emin, self.emax))
    }
    fn with_ejc(mut self, (lo, hi): (i64, i64)) -> Out {
        self.emin = lo;
        self.emax = hi;
        self
    }
    fn with_xlen(mut self, len: i64) -> Out {
        self.xmin = len;
        self.xmax = len;
        self
    }
    pub fn xlen(&self) -> Option<(i64, i64)> {
        (self.xmin != i64::MAX).then_some((self.xmin, self.xmax))
    }
}

/// Translation state: `p` bases of the current codon read (0..2), held in `a`, `b`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct St {
    pub p: u8,
    a: u8,
    b: u8,
}

const ST0: St = St { p: 0, a: 0, b: 0 };

enum Tr {
    /// index (in the slice) of the last base of the stop codon
    Stop(usize),
    Run(St),
}

fn is_stop(c: &[u8; 3]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

fn translate(st: St, seq: &[u8]) -> Tr {
    let mut c = [st.a, st.b, 0u8];
    let mut k = st.p as usize;
    for (i, &x) in seq.iter().enumerate() {
        c[k] = x;
        k += 1;
        if k == 3 {
            if is_stop(&c) {
                return Tr::Stop(i);
            }
            k = 0;
        }
    }
    Tr::Run(St { p: k as u8, a: if k >= 1 { c[0] } else { 0 }, b: if k >= 2 { c[1] } else { 0 } })
}

/// Entry state of an exon.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Ent {
    /// before any start codon
    Pre,
    T(St),
    /// after an annotated stop codon: distance from its end, capped at the NMD distance
    Post(u16),
    /// after a premature stop codon
    PostPtc,
}

fn orient(minus: bool, (s, e): (i64, i64)) -> (i64, i64) {
    if minus {
        (-e, -s)
    } else {
        (s, e)
    }
}

/// Genomic base of an oriented base.
fn base_back(minus: bool, x: i64) -> i64 {
    if minus {
        -x - 1
    } else {
        x
    }
}

pub fn revcomp(v: &[u8]) -> Vec<u8> {
    crate::poison::consequence::revcomp(v)
}

/// Sequence of an oriented interval, read in transcript orientation.
fn oriented_seq(src: &dyn SeqSrc, chrom: &str, minus: bool, iv: (i64, i64)) -> Option<Vec<u8>> {
    let (s, e) = orient(minus, iv);
    if e <= s {
        return Some(Vec::new());
    }
    let v = src.seq(chrom, s, e)?;
    if v.len() != (e - s) as usize {
        return None;
    }
    Some(if minus { revcomp(&v) } else { v })
}

struct Node {
    s: i64,
    e: i64,
    seq: Vec<u8>,
    succ: Vec<u32>,
    can_end: bool,
    first: bool,
    /// a cut-short end: continues as this longer exon
    alias: Option<u32>,
}

/// Reference frame of a gene from its verified coding transcripts.
#[derive(Default)]
struct RefMap {
    /// oriented [s, e), the codon position of s and its offset in the CDS
    seg: Vec<(i64, i64, u8, i64)>,
    starts: Vec<i64>,
    /// oriented position of the last base of each annotated stop codon
    stops_last: Vec<i64>,
    verified: Vec<bool>,
}

impl RefMap {
    /// codon positions (bit mask) of an oriented base
    fn at(&self, x: i64) -> u8 {
        let mut m = 0u8;
        for &(s, e, p, _) in &self.seg {
            if s <= x && x < e {
                m |= 1 << ((p as i64 + x - s) % 3);
            }
        }
        m
    }
    /// CDS offset of the oriented base `x` read at codon position `p` (the smallest over the coding transcripts)
    fn offset_at(&self, x: i64, p: u8) -> Option<i64> {
        self.seg.iter().filter(|&&(s, e, ph, _)| s <= x && x < e && (ph as i64 + x - s) % 3 == p as i64).map(|&(s, _, _, o)| o + x - s).min()
    }
    /// states (bit mask of `p`) that are on the reference frame right after the base `x`
    fn after(&self, x: i64) -> u8 {
        let m = self.at(x);
        ((m << 1) | (m >> 2)) & 7
    }
    /// any reference base in [x, e)
    fn any_in(&self, x: i64, e: i64) -> bool {
        self.seg.iter().any(|&(s, e2, _, _)| s < e && x < e2)
    }
    fn normal(&self, x: i64) -> bool {
        self.stops_last.binary_search(&x).is_ok()
    }
}

/// Oriented exons of transcript `t` as node indices.
fn tx_nodes(g: &Gene, t: usize, node_of: &[u32]) -> Vec<u32> {
    let mut v: Vec<u32> = g.txs[t].iter().map(|&x| node_of[x as usize]).collect();
    if g.strand == b'-' {
        v.reverse();
    }
    v
}

/// Concatenated sequence of a node path and the oriented position of every base.
struct Path {
    seq: Vec<u8>,
    pos: Vec<i64>,
    /// offset of the first base of every exon
    starts: Vec<usize>,
}

impl Path {
    fn of(nodes: &[Node], ids: &[u32]) -> Path {
        let mut p = Path { seq: Vec::new(), pos: Vec::new(), starts: Vec::new() };
        for &i in ids {
            let n = &nodes[i as usize];
            p.starts.push(p.seq.len());
            p.seq.extend_from_slice(&n.seq);
            p.pos.extend(n.s..n.e);
        }
        p
    }
    fn offset(&self, x: i64) -> Option<usize> {
        self.pos.iter().position(|&y| y == x)
    }
}

/// The forward-strand sequence of a gene's stretch, read once: the graph's many reads (exons, donors, retained introns) are slices
/// of it instead of a read of the genome each; a read outside it goes to the genome.
struct SpanSrc<'a> {
    src: &'a dyn SeqSrc,
    chrom: String,
    s: i64,
    seq: Vec<u8>,
}

impl<'a> SpanSrc<'a> {
    /// [lo, hi) widened by `margin` on each side (the margin dropped when the chromosome ends inside it; nothing kept when even
    /// [lo, hi) cannot be read)
    fn new(src: &'a dyn SeqSrc, chrom: &str, lo: i64, hi: i64, margin: i64) -> SpanSrc<'a> {
        let wide = (lo - margin).max(0);
        let (s, seq) = match src.seq(chrom, wide, hi + margin) {
            Some(v) => (wide, v),
            None => src.seq(chrom, lo, hi).map_or((0, Vec::new()), |v| (lo, v)),
        };
        SpanSrc { src, chrom: chrom.to_string(), s, seq }
    }
}

impl SeqSrc for SpanSrc<'_> {
    fn seq(&self, chrom: &str, s: i64, e: i64) -> Option<Vec<u8>> {
        let (a, b) = (s - self.s, e - self.s);
        if chrom == self.chrom && a >= 0 && b <= self.seq.len() as i64 && a <= b {
            Some(self.seq[a as usize..b as usize].to_vec())
        } else {
            self.src.seq(chrom, s, e)
        }
    }
}

pub struct Graph<'a> {
    pub gene: usize,
    g: &'a Gene,
    minus: bool,
    nodes: Vec<Node>,
    node_of: Vec<u32>,
    refm: RefMap,
    ent: Vec<Vec<Ent>>,
    tail: Vec<(i64, i64)>,
    p: NmdParams,
    /// oriented junctions to evaluate, and whether annotated
    junctions: Vec<((i64, i64), bool)>,
    chrom: String,
    src: SpanSrc<'a>,
}

#[derive(Clone, Debug)]
pub struct JRow {
    pub gene: usize,
    pub js: i64,
    pub je: i64,
    pub annotated: bool,
    pub n_coding: u32,
    pub n_nmd: u32,
    /// translation contexts at the donor: cds, offframe, after_ptc, utr3, utr5, unreached
    pub donor: String,
    pub frame: String,
    pub mechanism: String,
    pub nmd: &'static str,
    pub on: Out,
    pub off: Out,
    /// distance from an annotated stop codon to the junction over the paths reaching it after one, (min, max) capped at the NMD distance
    pub utr3: Option<(i64, i64)>,
    pub basis: &'static str,
    /// a splice site outside every exon, handled by extending the nearest exon
    pub ext: bool,
    /// the intron retained (read through) by the on-frame states at the donor
    pub ri: Out,
    pub ri_nmd: &'static str,
    /// distance (nt) from the start codon to the end of the premature stop: the junction's / the retained intron's
    pub start: Option<(i64, i64)>,
    pub ri_start: Option<(i64, i64)>,
}

#[derive(Clone, Debug)]
pub struct TxRow {
    pub gene: usize,
    pub tx: usize,
    pub biotype: u8,
    pub n_exons: usize,
    /// own (its CDS start is an ATG), gene (first verified start codon of the gene on its path), none
    pub start: &'static str,
    /// genomic 0-based last base of the stop codon
    pub stop: Option<i64>,
    pub stop_normal: bool,
    /// distance from the stop codon end to the last exon junction
    pub dist_last: Option<i64>,
    pub nmd_rule: bool,
    pub mechanism: &'static str,
    /// genomic intron (js, je) and the frame change there
    pub trigger: Option<(i64, i64)>,
    pub trigger_frame: &'static str,
}

#[derive(Default)]
pub struct GeneNmd {
    pub status: &'static str,
    pub junctions: Vec<JRow>,
    pub txs: Vec<TxRow>,
}

type Memo = AHashMap<(u32, St), Out>;

/// What reaches a donor site.
#[derive(Default)]
struct Donor {
    states: Vec<St>,
    pre: bool,
    post: Vec<i64>,
    after_ptc: bool,
    /// premature stops of on-frame states in the donor exon's sequence beyond the reference (oriented last base)
    ext_ptc: Vec<(i64, Option<i64>, i64)>,
    /// states that entered the exon on the frame and reach a donor beyond the reference: a longer exon made by this donor
    ext_states: Vec<St>,
    /// the exon of an extension holds a whole annotated intron
    ext_ri: bool,
}

impl<'a> Graph<'a> {
    /// Build the gene's graph; Err with the reason when the gene is left out.
    pub fn build(db: &'a JcDb, gi: usize, extra: &Extra, src: &'a dyn SeqSrc, p: &NmdParams) -> Result<Graph<'a>, &'static str> {
        let g = &db.genes[gi];
        if !g.tx_bio.iter().any(|&b| b == bio::CODING) {
            return Err("noncoding");
        }
        let chrom = g.chrom.to_string();
        if matches!(chrom.as_str(), "chrM" | "chrMT") {
            return Err("mitochondrial");
        }
        let minus = g.strand == b'-';
        // the gene's stretch with its novel structures, and room for a retained intron or an extended exon read past it
        let (mut lo, mut hi) = g.span();
        for &(a, b) in extra.exons.iter().chain(&extra.junctions) {
            (lo, hi) = (lo.min(a), hi.max(b));
        }
        let src = SpanSrc::new(src, &chrom, lo, hi, RI_MAX + p.max_ext.max(0) + 3);
        // nodes: annotated + novel exons, oriented, unique, sorted
        let mut iv: Vec<(i64, i64)> = g.exons.iter().map(|&x| orient(minus, x)).collect();
        iv.extend(extra.exons.iter().map(|&x| orient(minus, x)));
        iv.sort_unstable();
        iv.dedup();
        let mut nodes = Vec::with_capacity(iv.len());
        for &(s, e) in &iv {
            let seq = oriented_seq(&src, &chrom, minus, (s, e)).ok_or("no_sequence")?;
            nodes.push(Node { s, e, seq, succ: Vec::new(), can_end: false, first: false, alias: None });
        }
        let node_of: Vec<u32> = g.exons.iter().map(|&x| iv.binary_search(&orient(minus, x)).unwrap() as u32).collect();
        let mut by_end: AHashMap<i64, Vec<u32>> = AHashMap::new();
        let mut by_start: AHashMap<i64, Vec<u32>> = AHashMap::new();
        for (i, n) in nodes.iter().enumerate() {
            by_end.entry(n.e).or_default().push(i as u32);
            by_start.entry(n.s).or_default().push(i as u32);
        }
        // junctions: annotated introns of the gene, then novel ones
        let mut junctions: Vec<((i64, i64), bool)> = g.introns().into_iter().map(|j| (orient(minus, j), true)).collect();
        let (s0, e0) = g.span();
        for &j in &extra.junctions {
            if j.0 >= s0 && j.1 <= e0 {
                junctions.push((orient(minus, j), false));
            }
        }
        junctions.sort_unstable();
        junctions.dedup_by(|b, a| {
            if a.0 == b.0 {
                a.1 |= b.1;
                true
            } else {
                false
            }
        });
        let mut has_pred = vec![false; nodes.len()];
        for &((d, a), _) in &junctions {
            if let (Some(us), Some(vs)) = (by_end.get(&d), by_start.get(&a)) {
                for &u in us {
                    for &v in vs {
                        nodes[u as usize].succ.push(v);
                        has_pred[v as usize] = true;
                    }
                }
            }
        }
        for n in nodes.iter_mut() {
            n.succ.sort_unstable();
            n.succ.dedup();
        }
        for t in 0..g.txs.len() {
            let ids = tx_nodes(g, t, &node_of);
            if let Some(&f) = ids.first() {
                nodes[f as usize].first = true;
            }
            // a real 3' end: the last exon of a coding transcript whose CDS ends inside it with room for the stop codon (a CDS running to the
            // end of the last exon marks a transcript cut short at its 3' end)
            if g.tx_bio.get(t) == Some(&bio::CODING) {
                if let (Some(&l), Some(c)) = (ids.last(), g.tx_cds.get(t).copied().flatten()) {
                    let (_, c1) = orient(minus, c);
                    let n = &nodes[l as usize];
                    if n.s <= c1 && c1 + 3 <= n.e {
                        nodes[l as usize].can_end = true;
                    }
                }
            }
        }
        // cut-short ends: no junction after the exon, its 3' end inside a longer exon that has one, not the last exon of a coding transcript
        if !p.fragment_ends {
            for v in 0..nodes.len() {
                if !nodes[v].succ.is_empty() || nodes[v].can_end {
                    continue;
                }
                let (vs, ve) = (nodes[v].s, nodes[v].e);
                nodes[v].alias = (0..nodes.len()).find(|&m| m != v && nodes[m].s <= vs && ve < nodes[m].e && !nodes[m].succ.is_empty()).map(|m| m as u32);
            }
        }
        for (i, n) in nodes.iter_mut().enumerate() {
            if n.succ.is_empty() && n.alias.is_none() {
                n.can_end = true;
            }
            if !has_pred[i] {
                n.first = true;
            }
        }
        let mut gr = Graph { gene: gi, g, minus, nodes, node_of, refm: RefMap::default(), ent: Vec::new(), tail: Vec::new(), p: p.clone(), junctions, chrom, src };
        gr.refm = gr.reference();
        gr.forward();
        gr.tails();
        Ok(gr)
    }

    fn cap(&self) -> i64 {
        self.p.nmd_distance.clamp(0, u16::MAX as i64)
    }

    fn cds_oriented(&self, t: usize) -> Option<(i64, i64)> {
        self.g.tx_cds.get(t).copied().flatten().map(|c| orient(self.minus, c))
    }

    /// Reference frame from the coding transcripts whose ORF verifies.
    fn reference(&self) -> RefMap {
        let mut r = RefMap { verified: vec![false; self.g.txs.len()], ..Default::default() };
        for t in 0..self.g.txs.len() {
            if self.g.tx_bio.get(t) != Some(&bio::CODING) {
                continue;
            }
            let Some((c0, c1)) = self.cds_oriented(t) else { continue };
            let ids = tx_nodes(self.g, t, &self.node_of);
            let path = Path::of(&self.nodes, &ids);
            let (Some(o0), Some(o1)) = (path.offset(c0), path.offset(c1 - 1)) else { continue };
            let o1 = o1 + 1;
            if path.seq.get(o0..o0 + 3) != Some(&b"ATG"[..]) {
                continue;
            }
            let Tr::Stop(last) = translate(ST0, &path.seq[o0..]) else { continue };
            let stop_end = o0 + last + 1;
            if stop_end != o1 && stop_end != o1 + 3 {
                continue;
            }
            r.verified[t] = true;
            r.starts.push(c0);
            r.stops_last.push(path.pos[stop_end - 1]);
            // reference stretches over [o0, stop_end), one per exon
            for (k, &st) in path.starts.iter().enumerate() {
                let en = path.starts.get(k + 1).copied().unwrap_or(path.seq.len());
                let (a, b) = (st.max(o0), en.min(stop_end));
                if a < b {
                    r.seg.push((path.pos[a], path.pos[b - 1] + 1, ((a - o0) % 3) as u8, (a - o0) as i64));
                }
            }
        }
        r.seg.sort_unstable();
        r.seg.dedup();
        // other annotated start codons (NMD / unverified coding transcripts) that lie on the reference frame
        for t in 0..self.g.txs.len() {
            if r.verified[t] || !matches!(self.g.tx_bio.get(t), Some(&bio::CODING) | Some(&bio::NMD)) {
                continue;
            }
            let Some((c0, _)) = self.cds_oriented(t) else { continue };
            if r.at(c0) & 1 == 0 {
                continue;
            }
            let path = Path::of(&self.nodes, &tx_nodes(self.g, t, &self.node_of));
            if path.offset(c0).is_some_and(|o| path.seq.get(o..o + 3) == Some(&b"ATG"[..])) {
                r.starts.push(c0);
            }
        }
        for v in [&mut r.starts, &mut r.stops_last] {
            v.sort_unstable();
            v.dedup();
        }
        r
    }

    fn starts_in(&self, s: i64, e: i64) -> impl Iterator<Item = i64> + '_ {
        let k = self.refm.starts.partition_point(|&c| c < s);
        self.refm.starts[k..].iter().copied().take_while(move |&c| c < e)
    }

    /// The state after a stop codon whose last base is at oriented `x`, `e` = end of the sequence read.
    fn after_stop(&self, x: i64, e: i64) -> Ent {
        if self.refm.normal(x) {
            Ent::Post((e - (x + 1)).min(self.cap()) as u16)
        } else {
            Ent::PostPtc
        }
    }

    /// States at the end of `seq` (oriented start `s`) for the given entry states.
    fn through(&self, s: i64, seq: &[u8], ents: &[Ent]) -> Vec<Ent> {
        let e = s + seq.len() as i64;
        let mut out = Vec::new();
        for &x in ents {
            match x {
                Ent::Pre => {
                    // a scanning ribosome starts at the annotated start codons it passes
                    if self.starts_in(s, e).next().is_none() {
                        out.push(Ent::Pre);
                    }
                    for c in self.starts_in(s, e) {
                        out.push(match translate(ST0, &seq[(c - s) as usize..]) {
                            Tr::Run(st) => Ent::T(st),
                            Tr::Stop(i) => self.after_stop(c + i as i64, e),
                        });
                    }
                }
                Ent::T(st) => out.push(match translate(st, seq) {
                    Tr::Run(st) => Ent::T(st),
                    Tr::Stop(i) => self.after_stop(s + i as i64, e),
                }),
                Ent::Post(d) => out.push(Ent::Post((d as i64 + e - s).min(self.cap()) as u16)),
                Ent::PostPtc => out.push(Ent::PostPtc),
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Entry states of every exon from the transcript starts. [forward pass]
    fn forward(&mut self) {
        let n = self.nodes.len();
        let mut ent: Vec<Vec<Ent>> = vec![Vec::new(); n];
        for v in 0..n {
            if self.nodes[v].first {
                ent[v].push(Ent::Pre);
            }
            ent[v].sort_unstable();
            ent[v].dedup();
            let outs = self.through(self.nodes[v].s, &self.nodes[v].seq, &ent[v]);
            for k in 0..self.nodes[v].succ.len() {
                let w = self.nodes[v].succ[k] as usize;
                ent[w].extend_from_slice(&outs);
            }
        }
        self.ent = ent;
    }

    /// Distance from an exon's start to the last junction, (min, max) over the paths from it.
    fn tails(&mut self) {
        let n = self.nodes.len();
        let mut t = vec![(0i64, 0i64); n];
        // a cut-short exon takes the tail of its longer exon, which can itself lie downstream of later aliases: a few passes
        let passes = if self.nodes.iter().any(|x| x.alias.is_some()) { 3 } else { 1 };
        for _ in 0..passes {
            for v in (0..n).rev() {
                let nd = &self.nodes[v];
                let len = nd.e - nd.s;
                let (mut lo, mut hi) = if nd.can_end { (0, 0) } else { (i64::MAX, i64::MIN) };
                for &w in &nd.succ {
                    lo = lo.min(len.saturating_add(t[w as usize].0));
                    hi = hi.max(len.saturating_add(t[w as usize].1));
                }
                if let Some(m) = nd.alias {
                    let off = nd.s - self.nodes[m as usize].s;
                    lo = lo.min(t[m as usize].0.saturating_sub(off));
                    hi = hi.max(t[m as usize].1.saturating_sub(off));
                }
                t[v] = (lo, hi);
            }
        }
        self.tail = t;
    }

    /// The longer exon a cut-short exon continues as, and how much further its end lies.
    fn cont(&self, v: usize) -> Option<(usize, i64)> {
        self.nodes[v].alias.map(|m| (m as usize, self.nodes[m as usize].e - self.nodes[v].e))
    }

    /// Can a stop `rem` nt before the end of exon `v` (or before a junction leaving it) trigger NMD / escape it?
    fn nmd_after(&self, v: usize, rem: i64) -> (bool, bool) {
        if let Some((m, off)) = self.cont(v) {
            return self.nmd_after(m, rem + off);
        }
        let nd = &self.nodes[v];
        let t = self.p.nmd_distance;
        let mut esc = nd.can_end;
        let mut nmd = false;
        for &w in &nd.succ {
            let (lo, hi) = self.tail[w as usize];
            nmd |= rem + hi >= t;
            esc |= rem + lo < t;
        }
        (nmd, esc)
    }

    /// Distance from a stop `rem` nt before the end of exon `v` to the last junction, (min, max) over the paths; -1 = no junction after it.
    fn ejc_range(&self, v: usize, rem: i64) -> (i64, i64) {
        if let Some((m, off)) = self.cont(v) {
            return self.ejc_range(m, rem + off);
        }
        let nd = &self.nodes[v];
        let (mut lo, mut hi) = if nd.can_end { (-1, -1) } else { (i64::MAX, i64::MIN) };
        for &w in &nd.succ {
            let (a, b) = self.tail[w as usize];
            lo = lo.min(rem + a);
            hi = hi.max(rem + b);
        }
        (lo, hi)
    }

    /// Outcome of a stop codon whose last base is at oriented `x` in exon `v`, `entry` = oriented entry point.
    fn stop_out(&self, v: usize, x: i64, entry: i64) -> Out {
        let (nmd, esc) = self.nmd_after(v, self.nodes[v].e - (x + 1));
        let mut m = 0u16;
        if self.refm.normal(x) {
            if nmd {
                m |= oc::NORM_EJC;
            }
            if esc {
                m |= oc::NORM_OK;
            }
        } else {
            if nmd {
                m |= oc::PTC_NMD;
            }
            if esc {
                m |= oc::PTC_ESC;
            }
            m |= if self.refm.at(x) != 0 { oc::IN_REF } else { oc::IN_NONREF };
            return Out::of(m, Some(x + 1 - entry)).with_ejc(self.ejc_range(v, self.nodes[v].e - (x + 1))).with_xlen(self.nodes[v].e - self.nodes[v].s);
        }
        Out::of(m, Some(x + 1 - entry))
    }

    /// Follow state `st` entering at oriented `pos0` over `seq` (which runs to the end of exon `v`), then downstream.
    fn run(&self, memo: &mut Memo, seq: &[u8], pos0: i64, v: usize, st: St) -> Out {
        if self.refm.at(pos0) & (1 << st.p) != 0 {
            // on the reference frame: only the codon across the junction can still differ
            let k = ((3 - st.p) % 3) as usize;
            if k > 0 && k <= seq.len() {
                if let Tr::Stop(i) = translate(st, &seq[..k]) {
                    return self.stop_out(v, pos0 + i as i64, pos0);
                }
            }
            // what a longer variant of this exon does beyond the reference is charged to its own donor
            return Out::of(oc::REJOIN, None);
        }
        match translate(st, seq) {
            Tr::Stop(i) => self.stop_out(v, pos0 + i as i64, pos0),
            Tr::Run(s2) => {
                let len = seq.len() as i64;
                let mut o = Out::none();
                if self.nodes[v].can_end {
                    o.mask |= oc::NONSTOP;
                }
                for k in 0..self.nodes[v].succ.len() {
                    let w = self.nodes[v].succ[k];
                    o.merge(self.enter(memo, w, s2).shift(len));
                }
                if let Some((m, _)) = self.cont(v) {
                    let nm = &self.nodes[m];
                    let e = self.nodes[v].e;
                    o.merge(self.run(memo, &nm.seq[(e - nm.s) as usize..], e, m, s2).shift(len));
                }
                o
            }
        }
    }

    fn enter(&self, memo: &mut Memo, w: u32, st: St) -> Out {
        if let Some(o) = memo.get(&(w, st)) {
            return *o;
        }
        let nd = &self.nodes[w as usize];
        let o = self.run(memo, &nd.seq, nd.s, w as usize, st);
        memo.insert((w, st), o);
        o
    }

    /// Sequence of the oriented interval [s, e).
    fn fetch(&self, s: i64, e: i64) -> Option<Vec<u8>> {
        oriented_seq(&self.src, &self.chrom, self.minus, (s, e))
    }

    /// What reaches the donor `d` through exon `u` (its sequence up to `d` in `prefix`).
    fn donor(&self, u: usize, prefix: &[u8], d: i64, out: &mut Donor) {
        let s = self.nodes[u].s;
        let cap = self.cap();
        // the donor lies beyond the reference (but the exon starts on it)
        let beyond = self.refm.at(d - 1) == 0 && self.refm.at(s) != 0;
        // `off`: CDS offset of the stop codon's end
        let stop = |x: i64, on: bool, off: Option<i64>, out: &mut Donor| {
            if self.refm.normal(x) {
                out.post.push((d - (x + 1)).min(cap));
            } else if on && !self.refm.any_in(x - 2, d) {
                // the stop and everything after it up to the donor lie beyond the reference: a longer exon made by this donor
                out.ext_ptc.push((x, off, d - s));
                out.ext_ri |= self.junctions.iter().any(|&((a, b), ann)| ann && s < a && b <= d);
            } else {
                out.after_ptc = true;
            }
        };
        for &x in &self.ent[u] {
            match x {
                Ent::Pre => {
                    out.pre |= self.starts_in(s, d).next().is_none();
                    for c in self.starts_in(s, d) {
                        match translate(ST0, &prefix[(c - s) as usize..]) {
                            Tr::Run(st) => {
                                out.states.push(st);
                                if beyond {
                                    out.ext_states.push(st);
                                }
                            }
                            Tr::Stop(i) => stop(c + i as i64, true, Some(i as i64 + 1), out),
                        }
                    }
                }
                Ent::T(st) => {
                    let on = self.refm.at(s) & (1 << st.p) != 0;
                    match translate(st, prefix) {
                        Tr::Run(st) => {
                            out.states.push(st);
                            if on && beyond {
                                out.ext_states.push(st);
                            }
                        }
                        Tr::Stop(i) => stop(s + i as i64, on, self.refm.offset_at(s, st.p).map(|o| o + i as i64 + 1), out),
                    }
                }
                Ent::Post(dd) => out.post.push((dd as i64 + d - s).min(cap)),
                Ent::PostPtc => out.after_ptc = true,
            }
        }
    }

    /// Evaluate one oriented junction.
    fn junction(&self, memo: &mut Memo, (d, a): (i64, i64), annotated: bool, coding_j: &AHashMap<(i64, i64), (u32, u32, bool)>) -> JRow {
        let mut ext = false;
        let t = self.p.nmd_distance;
        // donor side: exons containing the donor, else the nearest one upstream extended into the intron
        let mut dn = Donor::default();
        let mut found = false;
        for (i, n) in self.nodes.iter().enumerate() {
            if n.s < d && d <= n.e {
                self.donor(i, &n.seq[..(d - n.s) as usize], d, &mut dn);
                found = true;
            }
        }
        if !found {
            if let Some((i, n)) = self.nodes.iter().enumerate().filter(|(_, n)| n.e < d && d - n.e <= self.p.max_ext).max_by_key(|(_, n)| n.e) {
                if let Some(x) = self.fetch(n.e, d) {
                    let mut s = n.seq.clone();
                    s.extend(x);
                    self.donor(i, &s, d, &mut dn);
                    ext = true;
                }
            }
        }
        dn.states.sort_unstable();
        dn.states.dedup();
        dn.ext_ptc.sort_unstable();
        dn.ext_ptc.dedup();
        dn.ext_states.sort_unstable();
        dn.ext_states.dedup();
        // acceptor side: exons containing the acceptor, else the nearest one downstream extended into the intron
        let mut accs: Vec<(usize, Vec<u8>)> = Vec::new();
        for (i, n) in self.nodes.iter().enumerate() {
            if n.s <= a && a < n.e {
                accs.push((i, n.seq[(a - n.s) as usize..].to_vec()));
            }
        }
        if accs.is_empty() {
            if let Some((i, n)) = self.nodes.iter().enumerate().filter(|(_, n)| n.s > a && n.s - a <= self.p.max_ext).min_by_key(|(_, n)| n.s) {
                if let Some(mut x) = self.fetch(a, n.s) {
                    x.extend_from_slice(&n.seq);
                    accs.push((i, x));
                    ext = true;
                }
            }
        }
        let on_mask = self.refm.after(d - 1);
        let ra = self.refm.at(a);
        let (mut on, mut off) = (Out::none(), Out::none());
        // distance from the start codon to the end of the premature stop, (min, max)
        let mut start: Option<(i64, i64)> = None;
        let widen = |acc: &mut Option<(i64, i64)>, lo: i64, hi: i64| {
            *acc = Some(acc.map_or((lo, hi), |(a, b)| (a.min(lo), b.max(hi))));
        };
        // CDS length read before the donor by a state on the frame there
        let before = |p: u8| self.refm.offset_at(d - 1, (p + 2) % 3).map(|o| o + 1);
        let mut frames: Vec<String> = Vec::new();
        let mut mechs: Vec<&'static str> = Vec::new();
        let mut calls: Vec<&'static str> = Vec::new();
        for &st in &dn.states {
            let mut o = Out::none();
            for (v, seq) in &accs {
                o.merge(self.run(memo, seq, a, *v, st));
            }
            let ext = dn.ext_states.binary_search(&st).is_ok();
            if on_mask & (1 << st.p) == 0 && !ext {
                off.merge(o);
                continue;
            }
            on.merge(o);
            if let (Some(b), Some((lo, hi)), true) = (before(st.p), o.dist(), o.mask & oc::PTC != 0) {
                widen(&mut start, b + lo, b + hi);
            }
            let frame = if ra & (1 << st.p) != 0 {
                "in_frame".to_string()
            } else if ra != 0 {
                let r = (0..3u8).find(|r| ra & (1 << r) != 0).unwrap();
                format!("shift+{}", (st.p + 3 - r) % 3)
            } else {
                "to_noncoding".to_string()
            };
            let m = o.mask;
            let ptc = m & oc::PTC != 0;
            match frame.as_str() {
                "in_frame" => mechs.push(if ptc { if m & oc::IN_NONREF != 0 { "inserted_ptc" } else { "junction_codon_ptc" } } else { "none" }),
                "to_noncoding" => {
                    if ptc && m & oc::IN_NONREF != 0 {
                        mechs.push("inserted_ptc");
                    }
                    if ptc && m & oc::IN_REF != 0 {
                        mechs.push("frameshift");
                    }
                    if !ptc {
                        mechs.push(if m & oc::REJOIN != 0 || m & oc::NORM_OK != 0 { "inframe_insertion" } else if m & oc::NONSTOP != 0 { "nonstop" } else { "unresolved" });
                    }
                }
                _ => mechs.push(if ptc { "frameshift" } else if m & (oc::REJOIN | oc::NORM_OK) != 0 { "frameshift_restored" } else if m & oc::NONSTOP != 0 { "nonstop" } else { "unresolved" }),
            }
            if ext {
                if mechs.last() == Some(&"none") {
                    *mechs.last_mut().unwrap() = "inframe_insertion";
                }
                frames.push(format!("donor_extension+{}", frame));
            } else {
                frames.push(frame);
            }
            calls.push(oc::call(m));
        }
        // premature stops in the donor exon beyond the reference: the longer exon this donor makes carries them
        for &(x, off_x, xlen) in &dn.ext_ptc {
            if let Some(o) = off_x {
                widen(&mut start, o, o);
            }
            let rem = d - (x + 1);
            let (mut nmd, mut esc) = (rem >= t, false);
            let (mut lo, mut hi) = (i64::MAX, i64::MIN);
            for (v, seq) in &accs {
                let (n2, e2) = self.nmd_after(*v, rem + seq.len() as i64);
                nmd |= n2;
                esc |= rem < t && e2;
                let (a2, b2) = self.ejc_range(*v, rem + seq.len() as i64);
                lo = lo.min(if a2 < 0 { rem } else { a2 });
                hi = hi.max(if b2 < 0 { rem } else { b2 });
            }
            let m = (if nmd { oc::PTC_NMD } else { 0 }) | (if esc { oc::PTC_ESC } else { 0 }) | oc::IN_NONREF;
            on.merge(Out::of(m, Some(x + 1 - d)).with_ejc((lo, hi)).with_xlen(xlen));
            // the donor's exon holds a whole annotated intron: an intron retained in it, not a plain longer exon
            let ri = dn.ext_ri;
            frames.push(if ri { "donor_extension_ri".into() } else { "donor_extension".into() });
            mechs.push("inserted_ptc");
            calls.push(oc::call(m));
        }
        // the intron retained: the on-frame states read on through it into the acceptor exon
        let mut ri = Out::none();
        let mut ri_start: Option<(i64, i64)> = None;
        let mut ri_calls: Vec<&'static str> = Vec::new();
        let ilen = a - d;
        let chunk = ilen.min(RI_MAX);
        let iseq = if dn.states.iter().any(|st| on_mask & (1 << st.p) != 0) { self.fetch(d, d + chunk) } else { None };
        if let Some(iseq) = iseq {
            for &st in dn.states.iter().filter(|st| on_mask & (1 << st.p) != 0) {
                let mut o = Out::none();
                match translate(st, &iseq) {
                    Tr::Stop(i) => {
                        for (v, _) in &accs {
                            o.merge(self.stop_out(*v, d + i as i64, d));
                        }
                    }
                    Tr::Run(s2) if chunk == ilen => {
                        for (v, seq) in &accs {
                            o.merge(self.run(memo, seq, a, *v, s2).shift(ilen));
                        }
                    }
                    Tr::Run(_) => o.mask |= oc::NONSTOP,
                }
                if let (Some(b), Some((lo, hi)), true) = (before(st.p), o.dist(), o.mask & oc::PTC != 0) {
                    widen(&mut ri_start, b + lo, b + hi);
                }
                ri.merge(o);
                ri_calls.push(oc::call(o.mask));
            }
        }
        ri_calls.sort_unstable();
        ri_calls.dedup();
        let ri_nmd = match ri_calls.as_slice() {
            [] => "NA",
            [one] => one,
            many if many.contains(&"none") => "frame_dependent",
            _ => "nmd_partial",
        };
        frames.sort_unstable();
        frames.dedup();
        mechs.sort_unstable();
        mechs.dedup();
        calls.sort_unstable();
        calls.dedup();
        dn.post.sort_unstable();
        let utr3 = (!dn.post.is_empty()).then(|| (dn.post[0], *dn.post.last().unwrap()));
        let n_on = calls.len();
        let mut ctx: Vec<&str> = Vec::new();
        if n_on > 0 {
            ctx.push("cds");
        }
        if dn.states.iter().any(|st| on_mask & (1 << st.p) == 0 && dn.ext_states.binary_search(st).is_err()) {
            ctx.push("offframe");
        }
        if dn.after_ptc {
            ctx.push("after_ptc");
        }
        if utr3.is_some() {
            ctx.push("utr3");
        }
        if dn.pre {
            ctx.push("utr5");
        }
        let nmd = match calls.as_slice() {
            [] => {
                if utr3.is_some_and(|u| u.1 >= t) {
                    mechs.push("utr3_ejc");
                    "utr3_ejc"
                } else {
                    "NA"
                }
            }
            [one] => one,
            many if many.contains(&"none") => "frame_dependent",
            _ => "nmd_partial",
        };
        // also downstream of an annotated stop on other paths: a 3' UTR intron there
        let nmd = if !calls.is_empty() && utr3.is_some_and(|u| u.1 >= t) {
            mechs.push("utr3_ejc");
            if nmd == "none" {
                "utr3_partial"
            } else {
                nmd
            }
        } else {
            nmd
        };
        let (js, je) = orient(self.minus, (d, a));
        let (nc, nn, ver) = coding_j.get(&(js, je)).copied().unwrap_or((0, 0, false));
        let basis = if ver {
            "coding_tx"
        } else if n_on > 0 {
            "graph"
        } else if !dn.states.is_empty() || dn.after_ptc {
            "offframe_only"
        } else if self.refm.seg.is_empty() {
            "no_verified_cds"
        } else if dn.pre || utr3.is_some() {
            "utr"
        } else {
            "unreached"
        };
        let join = |v: &[&str]| if v.is_empty() { "NA".to_string() } else { v.join("|") };
        JRow {
            gene: self.gene,
            js,
            je,
            annotated,
            n_coding: nc,
            n_nmd: nn,
            donor: if ctx.is_empty() { "unreached".into() } else { ctx.join("|") },
            frame: if frames.is_empty() { "NA".into() } else { frames.join("|") },
            mechanism: join(&mechs),
            nmd,
            on,
            off,
            utr3,
            basis,
            ext,
            ri,
            ri_nmd,
            start,
            ri_start,
        }
    }

    /// Translate one annotated transcript along its own path and find what decides its stop codon.
    fn transcript(&self, t: usize) -> TxRow {
        let g = self.g;
        let ids = tx_nodes(g, t, &self.node_of);
        let path = Path::of(&self.nodes, &ids);
        let mut row = TxRow { gene: self.gene, tx: t, biotype: g.tx_bio.get(t).copied().unwrap_or(bio::OTHER), n_exons: ids.len(), start: "none", stop: None, stop_normal: false, dist_last: None, nmd_rule: false, mechanism: "no_start", trigger: None, trigger_frame: "NA" };
        let own = self.cds_oriented(t).and_then(|(c0, _)| path.offset(c0)).filter(|&o| path.seq.get(o..o + 3) == Some(&b"ATG"[..]));
        let o0 = match own {
            Some(o) => {
                row.start = "own";
                o
            }
            None => match path.pos.iter().position(|x| self.refm.starts.binary_search(x).is_ok()) {
                Some(o) => {
                    row.start = "gene";
                    o
                }
                None => return row,
            },
        };
        // the junction (index of the exon it enters; 0 = the start codon itself) that began the current off-reference run
        let jkey = |j: usize| orient(self.minus, (path.pos[path.starts[j] - 1] + 1, path.pos[path.starts[j]]));
        let r0 = self.refm.at(path.pos[o0]);
        let mut run: Option<(usize, &'static str)> = if r0 & 1 != 0 {
            None
        } else if r0 != 0 {
            Some((0, "start_offframe"))
        } else {
            Some((0, "start_noncoding"))
        };
        let mut st = ST0;
        let mut k = path.starts.partition_point(|&s| s <= o0) - 1;
        let mut from = o0;
        loop {
            let end = path.starts.get(k + 1).copied().unwrap_or(path.seq.len());
            match translate(st, &path.seq[from..end]) {
                Tr::Stop(i) => {
                    let last = from + i;
                    let x = path.pos[last];
                    row.stop = Some(base_back(self.minus, x));
                    row.stop_normal = self.refm.normal(x);
                    let lastj = *path.starts.last().unwrap();
                    let dist = lastj as i64 - (last as i64 + 1);
                    row.dist_last = Some(dist);
                    row.nmd_rule = dist >= self.p.nmd_distance;
                    match run {
                        _ if row.stop_normal => {
                            row.mechanism = if row.nmd_rule { "utr3_ejc" } else { "none" };
                            if row.nmd_rule {
                                // first junction at the NMD distance or more past the stop
                                if let Some(j) = (1..path.starts.len()).find(|&j| path.starts[j] as i64 - (last as i64 + 1) >= self.p.nmd_distance) {
                                    row.trigger = Some(jkey(j));
                                    row.trigger_frame = "utr3";
                                }
                            }
                        }
                        Some((0, kind)) => {
                            row.mechanism = "alt_start";
                            row.trigger_frame = kind;
                        }
                        Some((j, kind)) => {
                            row.trigger = Some(jkey(j));
                            row.trigger_frame = kind;
                            row.mechanism = if kind == "to_noncoding" && self.refm.at(x) == 0 { "inserted_ptc" } else { "frameshift" };
                        }
                        None if self.refm.at(x) == 0 => {
                            // on the frame until the sequence left the reference inside this exon. Nothing of the reference between the
                            // stop and the exon's donor: the exon is longer than the coding one, its donor decides; otherwise an intron
                            // retained inside the exon
                            let dpos = path.pos[path.starts.get(k + 1).copied().unwrap_or(path.seq.len()) - 1] + 1;
                            if self.refm.any_in(x - 2, dpos) {
                                row.mechanism = "retained_intron_ptc";
                                row.trigger_frame = "intron_retention";
                                // the annotated intron of the gene the stop lies in
                                row.trigger = self.junctions.iter().filter(|&&((a, b), ann)| ann && a <= x && x < b).min_by_key(|&&((a, b), _)| b - a).map(|&(j, _)| orient(self.minus, j));
                            } else {
                                row.mechanism = "inserted_ptc";
                                if k + 1 < path.starts.len() {
                                    row.trigger = Some(jkey(k + 1));
                                    row.trigger_frame = "donor_extension";
                                }
                            }
                        }
                        None => row.mechanism = "ref_frame_stop",
                    }
                    return row;
                }
                Tr::Run(s2) => {
                    st = s2;
                    if k + 1 >= path.starts.len() {
                        row.mechanism = "nonstop";
                        if let Some((j, kind)) = run {
                            if j > 0 {
                                row.trigger = Some(jkey(j));
                            }
                            row.trigger_frame = kind;
                        }
                        return row;
                    }
                    let j = k + 1;
                    let (dpos, apos) = (path.pos[path.starts[j] - 1], path.pos[path.starts[j]]);
                    let on_d = self.refm.after(dpos) & (1 << st.p) != 0;
                    let ra = self.refm.at(apos);
                    if ra & (1 << st.p) != 0 {
                        run = None;
                    } else if on_d {
                        run = Some((j, if ra != 0 { "shift" } else { "to_noncoding" }));
                    } else if run.is_none() {
                        // on the frame into this exon, its donor beyond the reference: a longer exon
                        run = Some((j, "donor_extension"));
                    }
                    k = j;
                    from = path.starts[j];
                }
            }
        }
    }

    /// All rows of the gene.
    pub fn evaluate(&self) -> GeneNmd {
        let mut coding_j: AHashMap<(i64, i64), (u32, u32, bool)> = AHashMap::new();
        for (t, tx) in self.g.txs.iter().enumerate() {
            let b = self.g.tx_bio.get(t).copied().unwrap_or(bio::OTHER);
            let cds = self.g.tx_cds.get(t).copied().flatten();
            for w in tx.windows(2) {
                let j = (self.g.exons[w[0] as usize].1, self.g.exons[w[1] as usize].0);
                let e = coding_j.entry(j).or_default();
                if b == bio::CODING {
                    e.0 += 1;
                    // inside the CDS of a verified coding transcript
                    e.2 |= self.refm.verified[t] && cds.is_some_and(|(lo, hi)| lo < j.0 && j.1 < hi);
                } else if b == bio::NMD {
                    e.1 += 1;
                }
            }
        }
        let mut memo = Memo::new();
        let junctions = self.junctions.iter().map(|&(j, ann)| self.junction(&mut memo, j, ann, &coding_j)).collect();
        let txs = (0..self.g.txs.len()).filter(|&t| matches!(self.g.tx_bio.get(t), Some(&bio::CODING) | Some(&bio::NMD))).map(|t| self.transcript(t)).collect();
        GeneNmd { status: if self.refm.seg.is_empty() { "no_verified_cds" } else { "ok" }, junctions, txs }
    }
}

/// Stage: annotation (+ novel structures per gene) -> frame rows of every coding gene.
pub fn genes__nmd(db: &JcDb, extra: &std::collections::HashMap<usize, Extra>, src: &dyn SeqSrc, p: &NmdParams, only_chrom: Option<&str>) -> Vec<(usize, GeneNmd)> {
    let none = Extra::default();
    let genes: Vec<usize> = (0..db.genes.len()).filter(|&gi| only_chrom.is_none_or(|c| db.genes[gi].chrom.name() == c)).collect();
    he_par::map(&genes, |&gi| {
        let r = match Graph::build(db, gi, extra.get(&gi).unwrap_or(&none), src, p) {
            Ok(g) => g.evaluate(),
            Err(s) => GeneNmd { status: s, ..Default::default() },
        };
        (gi, r)
    })
}
