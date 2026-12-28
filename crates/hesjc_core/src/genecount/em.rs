//! Transcript EM counting kernel (equivalence-class EM / VBEM, method of Patro et al. 2017, Nat Methods; Bray et al. 2016), from `.sjc`:
//!   * Each record (a fragment-merged pair counts 1, an unmerged mate of a pair 1/2, a single-end read 1; the same read rule as
//!     est_count) is matched to the annotated transcripts it is **compatible** with: every aligned block lies in one exon of the
//!     transcript, the splices between blocks are exactly introns of the transcript (adjacent exons), only the two outer ends may
//!     reach `TOL` bases beyond an exon; strand as the library requires. The compatible set = the equivalence class.
//!   * EM per sample: n_t <- sum_c N_c * (alpha_t / l_t) / sum_{u in c} (alpha_u / l_u), l = effective length (conditional expectation
//!     over the fragment length distribution, as in salmon).
//!   * Output: gene count = sum of its transcripts' n_t (reads on overlapping genes are shared by the EM instead of dropped); gene mean
//!     length = TPM-weighted effective transcript length (tximport's avgTxLength, for the length offset of the GLM).
//! The fragment length distribution comes from merged pairs (merged only when the mates touch, so long inserts are under-represented;
//! the log gives the merged share and the mean); with too few merged fragments salmon's default N(250, 25) is used. Multi-mapping
//! alignments (NH > 1) enter when `multi` is on (default). A file with the places of its multi-mapped reads (`Sjc::multi`) gives each
//! such read once, compatible with the transcripts of all its places (salmon's and RSEM's treatment: the unique reads of the
//! places decide the split, places that no read tells apart share alike); without it a read counts at its primary alignment.
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{flags, Level, LibType, ReadPolicy, Sjc};
use he_hash::AHashMap as HashMap;

const TOL: i64 = 3;
const FLD_MAX: usize = 1000;

pub struct TxIndex {
    pub tx_gene: Vec<u32>,
    pub tx_exons: Vec<Vec<(i64, i64)>>,
    pub tx_len: Vec<f64>,
    /// gene -> its transcripts
    pub gene_tx: Vec<Vec<u32>>,
    /// gene -> its exons (unique) and, per exon, the transcripts that use it
    pub gene_exons: Vec<Vec<(i64, i64)>>,
    /// longest exon of the gene (bounds the backward scan from a read's start)
    pub gene_maxlen: Vec<i64>,
    pub exon_tx: Vec<Vec<Vec<u32>>>,
    /// gene -> intron (end of exon, start of next exon) -> transcripts with that intron, sorted
    pub intron_tx: Vec<HashMap<(i64, i64), Vec<u32>>>,
}

pub fn tx_index(db: &JcDb) -> TxIndex {
    let ng = db.genes.len();
    let mut ix = TxIndex {
        tx_gene: Vec::new(),
        tx_exons: Vec::new(),
        tx_len: Vec::new(),
        gene_tx: vec![Vec::new(); ng],
        gene_exons: db.genes.iter().map(|g| g.exons.clone()).collect(),
        gene_maxlen: db.genes.iter().map(|g| g.exons.iter().map(|e| e.1 - e.0).max().unwrap_or(0)).collect(),
        exon_tx: db.genes.iter().map(|g| vec![Vec::new(); g.exons.len()]).collect(),
        intron_tx: vec![HashMap::default(); ng],
    };
    for (gi, g) in db.genes.iter().enumerate() {
        for t in &g.txs {
            let id = ix.tx_gene.len() as u32;
            for &e in t {
                ix.exon_tx[gi][e as usize].push(id);
            }
            let mut ex: Vec<(i64, i64)> = t.iter().map(|&e| g.exons[e as usize]).collect();
            ex.sort_unstable();
            for w in ex.windows(2) {
                ix.intron_tx[gi].entry((w[0].1, w[1].0)).or_default().push(id);
            }
            ix.tx_len.push(ex.iter().map(|x| (x.1 - x.0) as f64).sum());
            ix.tx_exons.push(ex);
            ix.tx_gene.push(gi as u32);
            ix.gene_tx[gi].push(id);
        }
    }
    ix
}

/// Are the aligned blocks of a fragment compatible with one transcript?
fn fits(b: &[(i64, i64)], ex: &[(i64, i64)]) -> bool {
    let nb = b.len();
    let mut k = ex.partition_point(|x| x.1 <= b[0].0);
    for i in 0..nb {
        if k >= ex.len() {
            return false;
        }
        let (s, e) = ex[k];
        let ok_s = if i == 0 { b[i].0 >= s - TOL } else { b[i].0 == s };
        let ok_e = if i == nb - 1 { b[i].1 <= e + TOL } else { b[i].1 == e };
        if !(ok_s && ok_e && b[i].0 < e && b[i].1 > s) {
            return false;
        }
        k += 1;
    }
    true
}

struct Acc {
    classes: HashMap<Vec<u32>, f64>,
    fld: Vec<f64>,
    merged: f64,
    mates: f64,
    unassigned: f64,
    /// multi-mapping reads at their primary alignments: classes, fragments. Secondary alignments are not used: the `.sjc` keeps
    /// only the spliced ones (v8), and a part of a read's alignments would bias its share among them
    mclasses: HashMap<Vec<u32>, f64>,
    m_frag: f64,
    sc: Scratch,
}

impl Acc {
    fn new() -> Acc {
        Acc { classes: HashMap::default(), fld: vec![0.0; FLD_MAX + 1], merged: 0.0, mates: 0.0, unassigned: 0.0, mclasses: HashMap::default(), m_frag: 0.0, sc: Scratch::default() }
    }
    fn merge(&mut self, o: Acc) {
        for (k, v) in o.classes {
            *self.classes.entry(k).or_default() += v;
        }
        for (a, b) in self.fld.iter_mut().zip(o.fld) {
            *a += b;
        }
        self.merged += o.merged;
        self.mates += o.mates;
        self.unassigned += o.unassigned;
        for (k, v) in o.mclasses {
            *self.mclasses.entry(k).or_default() += v;
        }
        self.m_frag += o.m_frag;
    }
}

pub struct SampleTx {
    /// per gene, summed over its transcripts as soon as the sample is done (the transcript values are not kept: 3 x the transcripts
    /// per sample): fragments, TPM, TPM x effective length, and the mean effective length of its transcripts
    pub gene_n: Vec<f64>,
    pub gene_tpm: Vec<f64>,
    pub gene_tl: Vec<f64>,
    pub gene_eff: Vec<f64>,
    pub assigned: f64,
    pub unassigned: f64,
    pub merged_frac: f64,
    pub fld_mean: f64,
    pub fld_default: bool,
    pub iters: usize,
    pub n_classes: usize,
    /// multi-mapping fragments (primary alignments)
    pub multi_frag: f64,
}

fn intersect(a: &mut Vec<u32>, b: &[u32]) {
    a.retain(|x| b.binary_search(x).is_ok());
}

/// The buffers of one worker's classification: the genes of a pattern, the candidate transcripts, the class (no allocation per pattern).
#[derive(Default)]
struct Scratch {
    genes: Vec<u32>,
    cand: Vec<u32>,
    out: Vec<u32>,
}

/// The transcripts compatible with a pattern (sorted), into `sc.out`.
fn classify(db: &JcDb, ix: &TxIndex, cid: u32, blocks: &[(i64, i64)], req: Option<u8>, sc: &mut Scratch) {
    let Scratch { genes, cand, out } = sc;
    out.clear();
    let nb = blocks.len();
    db.genes_overlapping_into(cid, blocks[0].0, blocks[nb - 1].1, genes);
    for &g in genes.iter() {
        let gi = g as usize;
        if req.map_or(false, |st| st != db.genes[gi].strand) {
            continue;
        }
        if nb == 1 {
            // one block: the transcripts of every exon that holds it (outer ends may overhang TOL)
            let (bs, be) = blocks[0];
            // exons are sorted by start (jcdb): the holders start in [be - TOL - maxlen, bs + TOL]
            let ex = &ix.gene_exons[gi];
            let hi = ex.partition_point(|x| x.0 <= bs + TOL);
            let lo_s = be - TOL - ix.gene_maxlen[gi];
            let mut k = hi;
            while k > 0 {
                k -= 1;
                let (s, e) = ex[k];
                if s < lo_s {
                    break;
                }
                if bs >= s - TOL && be <= e + TOL && bs < e && be > s {
                    out.extend_from_slice(&ix.exon_tx[gi][k]);
                }
            }
        } else {
            // spliced: transcripts having every junction as an intron, then the full check on those few
            cand.clear();
            for (k, w) in blocks.windows(2).enumerate() {
                match ix.intron_tx[gi].get(&(w[0].1, w[1].0)) {
                    None => {
                        cand.clear();
                        break;
                    }
                    Some(v) if k == 0 => cand.extend_from_slice(v),
                    Some(v) => intersect(cand, v),
                }
                if cand.is_empty() {
                    break;
                }
            }
            out.extend(cand.iter().copied().filter(|&t| fits(blocks, &ix.tx_exons[t as usize])));
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// `w` fragments to class `cls` (a new class is allocated once, not per pattern).
fn add_class(m: &mut HashMap<Vec<u32>, f64>, cls: &[u32], w: f64) {
    match m.get_mut(cls) {
        Some(v) => *v += w,
        None => {
            m.insert(cls.to_vec(), w);
        }
    }
}

fn eff_lengths(fld: &[f64], len: &[f64]) -> Vec<f64> {
    // cumulative sums for Σ_{l<=L} p(l) and Σ_{l<=L} p(l)·l
    let mut c0 = vec![0.0; fld.len()];
    let mut c1 = vec![0.0; fld.len()];
    for l in 1..fld.len() {
        c0[l] = c0[l - 1] + fld[l];
        c1[l] = c1[l - 1] + fld[l] * l as f64;
    }
    len.iter()
        .map(|&lt| {
            let l = (lt as usize).min(fld.len() - 1);
            if c0[l] <= 0.0 {
                return lt;
            }
            let e = (lt + 1.0) - c1[l] / c0[l];
            if e >= 1.0 { e } else { lt }
        })
        .collect()
}

/// EM of one connected set of transcripts (classes refer to local transcript indices)
fn digamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 6.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    r + x.ln() - 0.5 / x - f * (1.0 / 12.0 - f * (1.0 / 120.0 - f * (1.0 / 252.0 - f * (1.0 / 240.0 - f / 132.0))))
}

/// VBEM Dirichlet prior per transcript (flat 0.01, the usual default; Patro et al. 2017); 0 = plain EM
pub static VB_PRIOR: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

fn em_local(cls: &[(&[u32], f64)], eff: &[f64], init: f64) -> (Vec<f64>, usize) {
    let prior = f64::from_bits(VB_PRIOR.load(std::sync::atomic::Ordering::Relaxed));
    let nt = eff.len();
    let mut a = vec![0.0; nt];
    if prior > 0.0 {
        // uniform start over the whole sample (total fragments / transcripts); VBEM has several optima, so the start matters
        a.iter_mut().for_each(|v| *v = init);
    } else {
        for (s, c) in cls {
            let k = s.len() as f64;
            for &t in s.iter() {
                a[t as usize] += c / k;
            }
        }
    }
    if nt == 1 {
        let tot: f64 = cls.iter().map(|c| c.1).sum();
        return (vec![tot], 0);
    }
    let mut w = vec![0.0; nt];
    let mut nx = vec![0.0; nt];
    let mut it = 0;
    while it < 10000 {
        it += 1;
        for t in 0..nt {
            // EM: alpha / l;  VBEM (salmon default): exp(digamma(alpha + prior * l)) / l (the common normaliser cancels inside a class)
            w[t] = if prior > 0.0 { digamma(a[t] + prior).exp() / eff[t] } else { a[t] / eff[t] };
            nx[t] = 0.0;
        }
        for (s, c) in cls {
            if s.len() == 1 {
                nx[s[0] as usize] += c;
                continue;
            }
            let z: f64 = s.iter().map(|&t| w[t as usize]).sum();
            if z > 0.0 {
                let f = c / z;
                for &t in s.iter() {
                    nx[t as usize] += f * w[t as usize];
                }
            }
        }
        // salmon: relative change < 0.01 for every transcript above a small count
        let mut conv = true;
        for t in 0..nt {
            if nx[t] > 1e-2 && (nx[t] - a[t]).abs() / nx[t] > 1e-2 {
                conv = false;
            }
            a[t] = nx[t];
        }
        if conv && it >= 50 {
            break;
        }
    }
    for v in a.iter_mut() {
        if *v < 1e-8 {
            *v = 0.0;
        }
    }
    (a, it)
}

/// transcripts linked by shared classes form independent components; EM per component, in parallel. Returns (counts, max iterations)
fn em(classes: &[(Vec<u32>, f64)], eff: &[f64], ntx: usize) -> (Vec<f64>, usize) {
    let init = classes.iter().map(|c| c.1).sum::<f64>() / ntx.max(1) as f64;
    // union-find over transcripts
    let mut par: Vec<u32> = (0..ntx as u32).collect();
    fn find(p: &mut [u32], mut x: u32) -> u32 {
        while p[x as usize] != x {
            p[x as usize] = p[p[x as usize] as usize];
            x = p[x as usize];
        }
        x
    }
    for (s, _) in classes {
        let r0 = find(&mut par, s[0]);
        for &t in &s[1..] {
            let r = find(&mut par, t);
            if r != r0 {
                par[r as usize] = r0;
            }
        }
    }
    let mut comp_of: HashMap<u32, usize> = HashMap::default();
    let mut comps: Vec<Vec<usize>> = Vec::new(); // class indices per component
    for (ci, (s, _)) in classes.iter().enumerate() {
        let r = find(&mut par, s[0]);
        let k = *comp_of.entry(r).or_insert_with(|| {
            comps.push(Vec::new());
            comps.len() - 1
        });
        comps[k].push(ci);
    }
    let res: Vec<(Vec<(u32, f64)>, usize)> = he_par::map(&comps, |cl| {
            let mut gl: Vec<u32> = cl.iter().flat_map(|&c| classes[c].0.iter().copied()).collect();
            gl.sort_unstable();
            gl.dedup();
            let loc: Vec<Vec<u32>> = cl.iter().map(|&c| classes[c].0.iter().map(|t| gl.binary_search(t).unwrap() as u32).collect()).collect();
            let cls: Vec<(&[u32], f64)> = cl.iter().zip(&loc).map(|(&c, l)| (l.as_slice(), classes[c].1)).collect();
            let e: Vec<f64> = gl.iter().map(|&t| eff[t as usize]).collect();
            let (a, it) = em_local(&cls, &e, init);
            (gl.into_iter().zip(a).collect(), it)
        });
    let mut out = vec![0.0; ntx];
    let mut mx = 0;
    for (v, it) in res {
        mx = mx.max(it);
        for (t, a) in v {
            out[t as usize] = a;
        }
    }
    (out, mx)
}

pub fn sample_tx(db: &JcDb, ix: &TxIndex, s: &Sjc, lib: LibType, multi: bool) -> SampleTx {
    let allow = flags::INDEL | flags::NONPROPER | flags::CLIPPED | if multi { flags::MULTI } else { 0 };
    let pol = ReadPolicy { level: Level::Fragment, allow, read_length: None, lib, pair_deny: 0, qual_deny: 0 };
    let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| db.chrom_id(nm)).collect();
    let paired = s.paired;
    let sets = s.multi.as_ref().filter(|_| multi);
    let add = |acc: &mut Acc, ref_id: u32, fl: u8, merged: bool, blocks: &[(i64, i64)], c: u32, req: Option<u8>| {
        let w = c as f64 * if paired && !merged { 0.5 } else { 1.0 };
        if fl & flags::MULTI != 0 && sets.is_some() {
            return;
        }
        if fl & flags::MULTI != 0 {
            acc.m_frag += w;
            if let Some(cid) = cids.get(ref_id as usize).copied().flatten() {
                classify(db, ix, cid, blocks, req, &mut acc.sc);
                if !acc.sc.out.is_empty() {
                    add_class(&mut acc.mclasses, &acc.sc.out, w);
                }
            }
            return;
        }
        if paired {
            if merged {
                acc.merged += c as f64;
            } else {
                acc.mates += c as f64;
            }
        }
        match cids.get(ref_id as usize).copied().flatten() {
            Some(cid) => classify(db, ix, cid, blocks, req, &mut acc.sc),
            None => acc.sc.out.clear(),
        }
        if acc.sc.out.is_empty() {
            acc.unassigned += w;
            return;
        }
        if merged {
            let fl: i64 = blocks.iter().map(|b| b.1 - b.0).sum();
            if (fl as usize) <= FLD_MAX {
                acc.fld[fl as usize] += c as f64;
            }
        }
        add_class(&mut acc.classes, &acc.sc.out, w);
    };
    let parts = 64;
    let mut acc = Acc::new();
    let (sp, ex) = he_par::stage("count classes", || (pol.par_fold_splice(s, parts, Acc::new, |acc, k, c, req| add(acc, k.ref_id, k.flags, k.merged(), &k.blocks(), c, req)),
        pol.par_fold_exon(s, parts, Acc::new, |acc, k, c, req| add(acc, k.ref_id, k.flags, k.merged(), &[(k.start0 as i64, k.end0())], c, req))));
    for a in sp.into_iter().chain(ex) {
        acc.merge(a);
    }
    // the multi-mapped reads by their sets of places: compatible with a transcript at any place (both mates there)
    for set in sets.into_iter().flatten() {
        let w = set.n as f64;
        acc.m_frag += w;
        let mut cls: Vec<u32> = vec![];
        for p in &set.places {
            let (Some(cid), Ok(req)) = (cids.get(p.ref_id as usize).copied().flatten(), hesjc_sjc::read_strand(p.ori, lib)) else { continue };
            let blocks = |m: &[(u32, u32)]| m.iter().map(|b| (b.0 as i64, b.1 as i64)).collect::<Vec<_>>();
            classify(db, ix, cid, &blocks(&p.mates[0]), req, &mut acc.sc);
            let mut a = std::mem::take(&mut acc.sc.out);
            if !p.mates[1].is_empty() {
                classify(db, ix, cid, &blocks(&p.mates[1]), req, &mut acc.sc);
                intersect(&mut a, &acc.sc.out);
            }
            cls.extend_from_slice(&a);
            acc.sc.out = a;
        }
        cls.sort_unstable();
        cls.dedup();
        if cls.is_empty() {
            acc.unassigned += w;
        } else {
            add_class(&mut acc.mclasses, &cls, w);
        }
    }
    let unassigned = acc.unassigned;
    let pairs = acc.merged + acc.mates / 2.0;
    let merged_frac = if pairs > 0.0 { acc.merged / pairs } else { 0.0 };
    let nfld: f64 = acc.fld.iter().sum();
    let fld_default = nfld < 10000.0;
    let fld: Vec<f64> = if fld_default {
        // salmon default: N(250, 25)
        (0..=FLD_MAX).map(|l| if l == 0 { 0.0 } else { (-0.5 * ((l as f64 - 250.0) / 25.0).powi(2)).exp() }).collect()
    } else {
        acc.fld.clone()
    };
    let tot: f64 = fld.iter().sum();
    let fld_mean = fld.iter().enumerate().map(|(l, p)| l as f64 * p).sum::<f64>() / tot;
    let eff = eff_lengths(&fld, &ix.tx_len);
    // multi-mapping reads: one fragment each, at their primary alignment
    let m_frag = acc.m_frag;
    let mut cl = acc.classes;
    for (k, v) in acc.mclasses {
        *cl.entry(k).or_default() += v;
    }
    // in a fixed order: the hash map's order changes from process to process (random seeds), and the sums of the EM with it
    let mut classes: Vec<(Vec<u32>, f64)> = cl.into_iter().collect();
    classes.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let n_classes = classes.len();
    let assigned: f64 = classes.iter().map(|c| c.1).sum();
    let (n, iters) = he_par::stage("count em", || em(&classes, &eff, ix.tx_len.len()));
    let rate: Vec<f64> = n.iter().zip(&eff).map(|(a, e)| a / e).collect();
    let rs: f64 = rate.iter().sum();
    let tpm: Vec<f64> = rate.iter().map(|r| if rs > 0.0 { r / rs * 1e6 } else { 0.0 }).collect();
    let ng = ix.gene_tx.len();
    let (mut gene_n, mut gene_tpm, mut gene_tl, mut gene_eff) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
    for (g, ts) in ix.gene_tx.iter().enumerate() {
        let (mut c, mut tw, mut tl) = (0.0, 0.0, 0.0);
        for &t in ts {
            let t = t as usize;
            c += n[t];
            tw += tpm[t];
            tl += tpm[t] * eff[t];
        }
        (gene_n[g], gene_tpm[g], gene_tl[g]) = (c, tw, tl);
        if !ts.is_empty() {
            gene_eff[g] = ts.iter().map(|&t| eff[t as usize]).sum::<f64>() / ts.len() as f64;
        }
    }
    SampleTx { gene_n, gene_tpm, gene_tl, gene_eff, assigned, unassigned, merged_frac, fld_mean, fld_default, iters, n_classes, multi_frag: m_frag }
}

/// Gene counts (n x m, column-major) and gene mean lengths (tximport avgTxLength: TPM-weighted effective length; for a sample where
/// the gene is not expressed, the mean over the other samples; not expressed anywhere, the mean effective length of its transcripts)
pub fn gene_level(db: &JcDb, ix: &TxIndex, st: &[SampleTx]) -> (Vec<f64>, Vec<f64>) {
    let n = db.genes.len();
    let m = st.len();
    let mut cnt = vec![0.0; n * m];
    let mut len = vec![f64::NAN; n * m];
    for (j, s) in st.iter().enumerate() {
        for g in 0..n {
            let (c, tw, tl) = (s.gene_n[g], s.gene_tpm[g], s.gene_tl[g]);
            cnt[g + n * j] = c;
            if tw > 0.0 {
                len[g + n * j] = tl / tw;
            }
        }
    }
    for g in 0..n {
        let have: Vec<f64> = (0..m).map(|j| len[g + n * j]).filter(|v| !v.is_nan()).collect();
        let fill = if !have.is_empty() {
            have.iter().sum::<f64>() / have.len() as f64
        } else {
            let ts = &ix.gene_tx[g];
            if ts.is_empty() {
                1.0
            } else {
                (0..m).map(|j| st[j].gene_eff[g]).sum::<f64>() / m as f64
            }
        };
        for j in 0..m {
            if len[g + n * j].is_nan() {
                len[g + n * j] = fill;
            }
        }
    }
    (cnt, len)
}


#[cfg(test)]
mod tests {
    use super::fits;
    #[test]
    fn compat_rules() {
        let ex = [(100, 200), (300, 400), (500, 600)];
        assert!(fits(&[(120, 180)], &ex));
        assert!(fits(&[(98, 150)], &ex)); // 2 bp overhang at the outer start
        assert!(!fits(&[(150, 250)], &ex)); // into the intron
        assert!(fits(&[(150, 200), (300, 350)], &ex));
        assert!(!fits(&[(150, 200), (500, 550)], &ex)); // skips exon 2: not this transcript's intron
        assert!(!fits(&[(150, 199), (300, 350)], &ex)); // junction at the wrong place
        assert!(fits(&[(150, 200), (300, 400), (500, 520)], &ex));
    }
}
