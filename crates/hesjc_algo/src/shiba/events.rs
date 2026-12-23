//! `jcdb__sbevents`: Shiba's eight event types from an annotation (`gtf2event.py`).
//! Internal coordinates are Shiba's 1-based closed ones: exon `(start, end)`, intron `(upstream exon end, downstream exon start)`.
use crate::indexer::jcdb::{Gene, JcDb};
use super::EvParams;
use crate::rules;
use he_hash::{AHashMap, AHashSet};
use he_par::prelude::*;

pub type Ex = (i64, i64);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Se,
    Five,
    Three,
    Mxe,
    Ri,
    Mse,
    Afe,
    Ale,
}

/// Output order of the original tool.
pub const KINDS: [Kind; 8] = [Kind::Se, Kind::Five, Kind::Three, Kind::Mxe, Kind::Ri, Kind::Mse, Kind::Afe, Kind::Ale];

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Se => "SE",
            Kind::Five => "FIVE",
            Kind::Three => "THREE",
            Kind::Mxe => "MXE",
            Kind::Ri => "RI",
            Kind::Mse => "MSE",
            Kind::Afe => "AFE",
            Kind::Ale => "ALE",
        }
    }
    pub fn idx(self) -> usize {
        KINDS.iter().position(|&k| k == self).unwrap()
    }
}

/// One event. `ex` / `ix` are the exon and intron fields in the column order of the original tool
/// (SE: ex=[[exon]], ix=[[a],[b],[c]]; FIVE/THREE: ex=[[a],[b]], ix=[[a],[b]]; MXE: ex=[[a],[b]], ix=[[a1],[a2],[b1],[b2]];
/// RI: ex=[[a],[b],[c]], ix=[[intron]]; MSE: ex=[exons], ix=[inclusion introns.., exclusion intron];
/// AFE/ALE: ex=[exons a, exons b], ix=[introns a, introns b]).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, he_rec::Bin)]
pub struct SbEvent {
    pub gene: u32,
    pub ex: Vec<Vec<Ex>>,
    pub ix: Vec<Vec<Ex>>,
}

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct SbEvents {
    /// per kind (`Kind::idx`), in event-id order (event id = `<KIND>_<position + 1>`)
    pub ev: [Vec<SbEvent>; 8],
}

impl SbEvents {
    /// Shiba's position id of event `i` of kind `k` (the original tool's text, made from the event).
    pub fn pos_id(&self, db: &JcDb, k: usize, i: usize) -> String {
        pos_id(db.genes[self.ev[k][i].gene as usize].chrom, KINDS[k], &self.ev[k][i])
    }
}

/// Shiba's position id of an event of kind `k` on `chrom`: the original tool's text, from the event's exon and intron fields.
pub fn pos_id(chrom: impl std::fmt::Display, k: Kind, e: &SbEvent) -> String {
    let iv = |x: Ex| format!("{}-{}", x.0, x.1);
    let ivs = |v: &[Ex]| v.iter().map(|&x| iv(x)).collect::<Vec<_>>().join(";");
    match k {
        Kind::Se => format!("SE@{chrom}@{}@{}", iv(e.ex[0][0]), iv(e.ix[2][0])),
        Kind::Mse => format!("MSE@{chrom}@{}@{}", ivs(&e.ex[0]), iv(*e.ix[0].last().expect("the exclusion intron"))),
        Kind::Five | Kind::Three => format!("{}@{chrom}@{}@{}", k.name(), iv(e.ix[0][0]), iv(e.ix[1][0])),
        Kind::Mxe => format!("MXE@{chrom}@{}@{}@{}@{}", e.ix[0][0].0, iv(e.ex[0][0]), iv(e.ex[1][0]), e.ix[1][0].1),
        Kind::Ri => format!("RI@{chrom}@{}", iv(e.ix[0][0])),
        Kind::Afe | Kind::Ale => format!("{}@{chrom}@{}@{}", k.name(), ivs(&e.ix[0]), ivs(&e.ix[1])),
    }
}



fn sorted_dedup(m: &mut AHashMap<i64, Vec<i64>>) {
    for v in m.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
}

/// Per-gene lookup tables of `gtf()` in the original.
struct Ctx {
    plus: bool,
    /// exon start -> ends, exon end -> starts
    start_dic: AHashMap<i64, Vec<i64>>,
    end_dic: AHashMap<i64, Vec<i64>>,
    /// intron start (upstream exon end) -> intron ends (downstream exon starts); and the reverse
    isd: AHashMap<i64, Vec<i64>>,
    ied: AHashMap<i64, Vec<i64>>,
    introns: AHashSet<Ex>,
    exons: Vec<Ex>,
    exset: AHashSet<Ex>,
    /// distinct transcripts: exons ascending
    txe: Vec<Vec<Ex>>,
    txi: Vec<AHashSet<Ex>>,
    txs: Vec<AHashSet<Ex>>,
}

impl Ctx {
    fn new(g: &Gene) -> Option<Ctx> {
        if g.txs.len() < 2 {
            return None;
        }
        let ex1: Vec<Ex> = g.exons.iter().map(|&(s, e)| (s + 1, e)).collect();
        let mut seen: AHashSet<Vec<u32>> = AHashSet::new();
        let mut txe: Vec<Vec<Ex>> = Vec::new();
        for t in &g.txs {
            if seen.insert(t.clone()) {
                txe.push(t.iter().map(|&i| ex1[i as usize]).collect());
            }
        }
        let mut c = Ctx {
            plus: g.strand == b'+',
            start_dic: AHashMap::new(),
            end_dic: AHashMap::new(),
            isd: AHashMap::new(),
            ied: AHashMap::new(),
            introns: AHashSet::new(),
            exons: Vec::new(),
            exset: AHashSet::new(),
            txi: Vec::new(),
            txs: Vec::new(),
            txe: Vec::new(),
        };
        for t in &txe {
            let mut is = AHashSet::new();
            for (k, &(s, e)) in t.iter().enumerate() {
                c.start_dic.entry(s).or_default().push(e);
                c.end_dic.entry(e).or_default().push(s);
                c.exset.insert((s, e));
                if k > 0 {
                    let a = t[k - 1].1;
                    c.isd.entry(a).or_default().push(s);
                    c.ied.entry(s).or_default().push(a);
                    c.introns.insert((a, s));
                    is.insert((a, s));
                }
            }
            c.txi.push(is);
            c.txs.push(t.iter().cloned().collect());
        }
        if c.introns.is_empty() {
            return None;
        }
        sorted_dedup(&mut c.start_dic);
        sorted_dedup(&mut c.end_dic);
        sorted_dedup(&mut c.isd);
        sorted_dedup(&mut c.ied);
        let mut ex: Vec<Ex> = c.exset.iter().cloned().collect();
        ex.sort_unstable();
        c.exons = ex;
        c.txe = txe;
        Some(c)
    }
}

/// The Shiba-like context as the model of the shared rules (1-based exon starts throughout).
impl rules::Model for Ctx {
    fn has_exon(&self, e: Ex) -> bool {
        self.exset.contains(&e)
    }
    fn has_intron(&self, i: Ex) -> bool {
        self.introns.contains(&i)
    }
    fn tx_has_both(&self, a: Ex, b: Ex) -> bool {
        self.txs.iter().any(|t| t.contains(&a) && t.contains(&b))
    }
}

fn se(c: &Ctx, gi: u32, out: &mut Vec<SbEvent>) {
    for &x in &c.exons {
        let (Some(x1s), Some(y2s)) = (c.ied.get(&x.0), c.isd.get(&x.1)) else { continue };
        for &x1 in x1s {
            for &y2 in y2s {
                if c.introns.contains(&(x1, y2)) {
                    out.push(SbEvent {
                        gene: gi,
                        ex: vec![vec![x]],
                        ix: vec![vec![(x1, x.0)], vec![(x.1, y2)], vec![(x1, y2)]],
                    });
                }
            }
        }
    }
}

fn mse(c: &Ctx, gi: u32, max_n: usize, out: &mut Vec<SbEvent>) {
    for t in &c.txe {
        let l = t.len();
        for n in 2..=max_n {
            if l < n + 2 {
                break;
            }
            for i in 0..=(l - n - 2) {
                let j = i + n + 1;
                let exc = (t[i].1, t[j].0);
                if !c.introns.contains(&exc) {
                    continue;
                }
                let exons: Vec<Ex> = t[i + 1..=i + n].to_vec();
                let mut ix: Vec<Ex> = (i..=i + n).map(|k| (t[k].1, t[k + 1].0)).collect();
                ix.push(exc);
                out.push(SbEvent { gene: gi, ex: vec![exons], ix: vec![ix] });
            }
        }
    }
}

/// FIVE / THREE: `five` selects the type; the dictionary and the intron table depend on the strand. [R-SB-E3]
fn five_three(c: &Ctx, gi: u32, five: bool, out: &mut Vec<SbEvent>) {
    // values are exon ends (use the intron-start table) when FIVE on '+' or THREE on '-'
    let end_variant = five == c.plus;
    let dic = if end_variant { &c.start_dic } else { &c.end_dic };
    let tab = if end_variant { &c.isd } else { &c.ied };
    let mut keys: Vec<&i64> = dic.keys().collect();
    keys.sort_unstable();
    for &con in keys {
        let alt = &dic[&con];
        if alt.len() < 2 {
            continue;
        }
        for ai in 0..alt.len() {
            for aj in ai + 1..alt.len() {
                let (lo, hi) = (alt[ai].min(alt[aj]), alt[ai].max(alt[aj]));
                let (Some(ti), Some(tj)) = (tab.get(&lo), tab.get(&hi)) else { continue };
                for &s in ti.iter().filter(|s| tj.contains(s)) {
                    // [rules::alt35] the two forms of one exon; exon_a = the long form
                    let (u, v) = if end_variant { ((con, lo), (con, hi)) } else { ((lo, con), (hi, con)) };
                    let Some((is_five, exon_a, exon_b)) = rules::alt35(if c.plus { b'+' } else { b'-' }, u, v) else { continue };
                    if is_five != five {
                        continue;
                    }
                    let (ia, ib) = if end_variant { ((exon_a.1, s), (exon_b.1, s)) } else { ((s, exon_a.0), (s, exon_b.0)) };
                    out.push(SbEvent {
                        gene: gi,
                        ex: vec![vec![exon_a], vec![exon_b]],
                        ix: vec![vec![ia], vec![ib]],
                    });
                }
            }
        }
    }
}

fn mxe(c: &Ctx, gi: u32, out: &mut Vec<SbEvent>) {
    let cand: Vec<Ex> = c.exons.iter().cloned().filter(|e| c.ied.contains_key(&e.0) && c.isd.contains_key(&e.1)).collect();
    for (k1, &a) in cand.iter().enumerate() {
        for &b in &cand[k1 + 1..] {
            if !(a.1 < b.0) || c.exset.contains(&(a.0, b.1)) {
                continue;
            }
            if c.introns.contains(&(a.1, b.0)) {
                continue;
            }
            let (pa, pb) = (&c.ied[&a.0], &c.ied[&b.0]);
            let (qa, qb) = (&c.isd[&a.1], &c.isd[&b.1]);
            let ps: Vec<i64> = pa.iter().cloned().filter(|p| pb.contains(p)).collect();
            let qs: Vec<i64> = qa.iter().cloned().filter(|q| qb.contains(q)).collect();
            if ps.is_empty() || qs.is_empty() || c.txs.iter().any(|t| t.contains(&a) && t.contains(&b)) {
                continue;
            }
            for &p in &ps {
                for &q in &qs {
                    // [rules::mxe] R-SB-E4 (the transcript support below is the Shiba-like annotation requirement)
                    if !rules::mxe(c, a, b, p, q) {
                        continue;
                    }
                    let (a1, a2, b1, b2) = ((p, a.0), (a.1, q), (p, b.0), (b.1, q));
                    let aset: Vec<usize> = (0..c.txi.len()).filter(|&t| c.txi[t].contains(&a1) && c.txi[t].contains(&a2)).collect();
                    let bset: Vec<usize> = (0..c.txi.len()).filter(|&t| c.txi[t].contains(&b1) && c.txi[t].contains(&b2)).collect();
                    if aset.is_empty() || bset.is_empty() || (aset.len() == 1 && bset.len() == 1 && aset[0] == bset[0]) {
                        continue;
                    }
                    out.push(SbEvent {
                        gene: gi,
                        ex: vec![vec![a], vec![b]],
                        ix: vec![vec![a1], vec![a2], vec![b1], vec![b2]],
                    });
                }
            }
        }
    }
}

fn ri(c: &Ctx, gi: u32, out: &mut Vec<SbEvent>) {
    for &(a, b) in &c.introns {
        let (Some(starts), Some(ends)) = (c.end_dic.get(&a), c.start_dic.get(&b)) else { continue };
        for &s1 in starts {
            for &e2 in ends {
                let (ea, eb, ec) = ((s1, a), (b, e2), (s1, e2));
                if rules::ri_exon(|e| c.exset.contains(&e), ea, eb) == Some(ec) && c.txs.iter().any(|t| t.contains(&ea) && t.contains(&eb)) {
                    out.push(SbEvent { gene: gi, ex: vec![vec![ea], vec![eb], vec![ec]], ix: vec![vec![(a, b)]] });
                }
            }
        }
    }
}

/// Exons of a transcript from its terminal exon inward (AFE: first exon first; ALE: last exon first). [R-SB-E6]
fn walk(t: &[Ex], asc: bool) -> Vec<Ex> {
    if asc {
        t.to_vec()
    } else {
        t.iter().rev().cloned().collect()
    }
}

fn wintron(prev: Ex, cur: Ex, asc: bool) -> Ex {
    if asc {
        (prev.1, cur.0)
    } else {
        (cur.1, prev.0)
    }
}

fn afe_ale(c: &Ctx, gi: u32, first: bool, out: &mut Vec<SbEvent>) {
    // AFE on '+' and ALE on '-' walk the genome upwards
    let asc = first == c.plus;
    let walks: Vec<Vec<Ex>> = c.txe.iter().filter(|t| t.len() >= 2).map(|t| walk(t, asc)).collect();
    if walks.len() < 2 {
        return;
    }
    // introns not touching the terminal exon, of every transcript
    let mut inner: AHashSet<Ex> = AHashSet::new();
    for w in &walks {
        for i in 2..w.len() {
            inner.insert(wintron(w[i - 1], w[i], asc));
        }
    }
    let wsets: Vec<AHashSet<Ex>> = walks.iter().map(|w| w[1..].iter().cloned().collect()).collect();
    for i in 0..walks.len() {
        for j in i + 1..walks.len() {
            let (f1, f2) = (walks[i][0], walks[j][0]);
            // [rules::terminal_shift] same-direction shift; the distal transcript is the lower one when walking upwards
            let Some(i_distal) = rules::terminal_shift(asc, f1, f2) else { continue };
            let (d, p) = if i_distal { (i, j) } else { (j, i) };
            let Some(shared) = walks[d][1..].iter().find(|e| wsets[p].contains(e)).cloned() else { continue };
            let build = |w: &[Ex]| -> (Vec<Ex>, Vec<Ex>) {
                let (mut exs, mut ixs) = (vec![w[0]], Vec::new());
                for k in 1..w.len() {
                    ixs.push(wintron(w[k - 1], w[k], asc));
                    if w[k] == shared {
                        break;
                    }
                    exs.push(w[k]);
                }
                (exs, ixs)
            };
            let (ea, ia) = build(&walks[d]);
            let (eb, ib) = build(&walks[p]);
            if inner.contains(&ia[0]) || inner.contains(&ib[0]) {
                continue;
            }
            if rules::exons_connected(c, &ea, &eb) || ia.iter().any(|x| ib.contains(x)) {
                continue;
            }
            out.push(SbEvent { gene: gi, ex: vec![ea, eb], ix: vec![ia, ib] });
        }
    }
}

fn gene_events(db: &JcDb, gi: u32, p: &EvParams) -> [Vec<SbEvent>; 8] {
    let mut r: [Vec<SbEvent>; 8] = Default::default();
    let Some(c) = Ctx::new(&db.genes[gi as usize]) else { return r };
    se(&c, gi, &mut r[Kind::Se.idx()]);
    five_three(&c, gi, true, &mut r[Kind::Five.idx()]);
    five_three(&c, gi, false, &mut r[Kind::Three.idx()]);
    mxe(&c, gi, &mut r[Kind::Mxe.idx()]);
    ri(&c, gi, &mut r[Kind::Ri.idx()]);
    mse(&c, gi, p.max_mse, &mut r[Kind::Mse.idx()]);
    afe_ale(&c, gi, true, &mut r[Kind::Afe.idx()]);
    afe_ale(&c, gi, false, &mut r[Kind::Ale.idx()]);
    r
}

/// Stage: annotation -> events of the eight types, deduplicated by `pos_id` and numbered. [R-SB-E1..E7]
pub fn jcdb__sbevents(db: &JcDb, p: &EvParams) -> SbEvents {
    let mut per_gene: Vec<[Vec<SbEvent>; 8]> = (0..db.genes.len() as u32).into_par().map(|gi| gene_events(db, gi, p)).collect();
    let mut res = SbEvents::default();
    for k in 0..8 {
        // moved out of the per-gene lists (a copy held every event twice: the transient peak of the view)
        let mut v: Vec<SbEvent> = per_gene.iter_mut().flat_map(|g| std::mem::take(&mut g[k])).collect();
        let cid = |e: &SbEvent| db.gene_cid(e.gene);
        v.par_sort_unstable_by(|a, b| cid(a).cmp(&cid(b)).then_with(|| a.ex.cmp(&b.ex)).then_with(|| a.ix.cmp(&b.ix)).then_with(|| a.gene.cmp(&b.gene)));
        // the first event of every position id (in the order above); the ids are made for this only
        let ids: Vec<String> = v.par().map(|e| pos_id(db.genes[e.gene as usize].chrom, KINDS[k], e)).collect();
        let mut by_id: Vec<u32> = (0..v.len() as u32).collect();
        by_id.par_sort_by(|&a, &b| ids[a as usize].cmp(&ids[b as usize]).then(a.cmp(&b)));
        let mut keep = vec![false; v.len()];
        for (n, &i) in by_id.iter().enumerate() {
            keep[i as usize] = n == 0 || ids[by_id[n - 1] as usize] != ids[i as usize];
        }
        drop(ids);
        let mut it = keep.iter();
        v.retain(|_| *it.next().unwrap());
        res.ev[k] = v;
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gene(strand: u8, exons: &[(i64, i64)], txs: &[&[u32]]) -> Gene {
        let mut g = Gene::default();
        g.chrom = "chr1".into();
        g.strand = strand;
        g.exons = exons.to_vec();
        g.txs = txs.iter().map(|t| t.to_vec()).collect();
        g
    }

    #[test]
    fn se_ri_five() {
        // exons (0-based half-open): A 100-200, B 300-400, C 500-600, B2 300-450 (alt 5' ss when '+')
        let g = gene(b'+', &[(100, 200), (300, 400), (300, 450), (500, 600)], &[&[0, 1, 3], &[0, 3], &[0, 2, 3]]);
        let c = Ctx::new(&g).unwrap();
        let mut v = Vec::new();
        se(&c, 0, &mut v);
        assert_eq!(v.len(), 2);
        assert!(v.iter().any(|e| pos_id("chr1", Kind::Se, e) == "SE@chr1@301-400@200-501"));
        let mut f = Vec::new();
        five_three(&c, 0, true, &mut f);
        assert_eq!(f.len(), 1);
        assert_eq!(f[0].ix, vec![vec![(450, 501)], vec![(400, 501)]]);
        assert_eq!(f[0].ex, vec![vec![(301, 450)], vec![(301, 400)]]);
    }
}
