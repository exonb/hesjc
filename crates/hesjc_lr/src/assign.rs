//! The evidence cascade (devdoc/SPEC_LR.md §1): read chain -> isoform unit (`tx`), then partial chains shared among confident units
//! (`tx_junction`), the rest stays junction evidence.
use crate::annot::Annot;
use crate::filter::{FChain, Filtered};
use he_hash::AHashMap;

#[derive(Clone, Debug)]
pub struct AssignOpts {
    /// a novel (not annotated) intron chain becomes an isoform unit with at least this many reads
    pub min_novel: f64,
    pub em_iter: usize,
}

impl Default for AssignOpts {
    fn default() -> Self {
        AssignOpts { min_novel: 3.0, em_iter: 30 }
    }
}

/// (gene index, intron chain)
pub type UKey = (u32, Vec<(u32, u32)>);

/// Name of a novel isoform unit; from its chain, so the same in every sample and run.
pub fn novel_id(an: &Annot, k: &UKey) -> String {
    let h = k.1.iter().flat_map(|x| [x.0, x.1]).flat_map(u32::to_le_bytes).fold(0x811c_9dc5u32, |h, b| (h ^ b as u32).wrapping_mul(0x0100_0193));
    format!("{}.novel_{h:08x}", an.genes[k.0 as usize].id)
}

#[derive(Clone, Debug, Default)]
pub struct UC {
    pub annot: bool,
    pub tx: String,
    pub n_tx: f64,
    pub n_txj: f64,
}

#[derive(Default)]
pub struct Assignment {
    pub units: AHashMap<UKey, UC>,
    /// per kept chain (`Filtered::chains`) the units its reads went to and their shares (empty: junction level)
    pub placed: Vec<Vec<(UKey, f64)>>,
    /// junction reads that no level above could place
    pub resid_junc: AHashMap<(u32, i64, i64), f64>,
    pub n_total: f64,
    pub n_tx_annot: f64,
    pub n_tx_novel: f64,
    pub n_txj: f64,
    pub n_resid: f64,
}

impl Assignment {
    pub fn text(&self, sample: &str) -> String {
        let p = |x: f64| 100.0 * x / self.n_total.max(1.0);
        format!(
            "[{}] reads after filter {:.0}: tx annotated {:.0} ({:.1}%), tx novel chain {:.0} ({:.1}%), tx_junction {:.0} ({:.1}%), junction level {:.0} ({:.1}%); isoform units {}\n",
            sample,
            self.n_total,
            self.n_tx_annot,
            p(self.n_tx_annot),
            self.n_tx_novel,
            p(self.n_tx_novel),
            self.n_txj,
            p(self.n_txj),
            self.n_resid,
            p(self.n_resid),
            self.units.len()
        )
    }
}

fn conv(j: &[(i64, i64)]) -> Vec<(u32, u32)> {
    j.iter().map(|&(a, b)| (a as u32, b as u32)).collect()
}

fn strand_ok(ts: u8, gs: u8) -> bool {
    ts == 0 || (ts == 1 && gs == b'+') || (ts == 2 && gs == b'-')
}

enum Fate {
    Fsm(UKey, usize),
    Novel(UKey),
    Ism(Vec<UKey>),
    Resid,
}

fn decide(c: &FChain, an: &Annot, o: &AssignOpts) -> Fate {
    let s = c.j[0].0;
    let e = c.j.last().unwrap().1;
    let cands: Vec<u32> = an.genes_overlapping(c.cid, s, e).into_iter().filter(|&g| strand_ok(c.strand, an.genes[g as usize].strand)).collect();
    if cands.is_empty() {
        return Fate::Resid;
    }
    for &g in &cands {
        for (ui, u) in an.genes[g as usize].units.iter().enumerate() {
            if u.chain == c.j {
                return Fate::Fsm((g, conv(&c.j)), ui);
            }
        }
    }
    let mut ism = Vec::new();
    for &g in &cands {
        for u in &an.genes[g as usize].units {
            if u.chain.len() > c.j.len() && u.chain.windows(c.j.len()).any(|w| w == c.j.as_slice()) {
                ism.push((g, conv(&u.chain)));
            }
        }
    }
    if !ism.is_empty() {
        return Fate::Ism(ism);
    }
    // novel chain: the gene that holds most of its junctions
    let score = |g: u32| c.j.iter().filter(|x| an.genes[g as usize].units.iter().any(|u| u.chain.contains(x))).count();
    let (mut best, mut bs) = (cands[0], score(cands[0]));
    for &g in &cands[1..] {
        let s = score(g);
        if s > bs {
            best = g;
            bs = s;
        }
    }
    if c.n >= o.min_novel && (bs > 0 || cands.len() == 1) {
        Fate::Novel((best, conv(&c.j)))
    } else {
        Fate::Resid
    }
}

pub fn assign(f: &Filtered, an: &Annot, o: &AssignOpts) -> Assignment {
    let mut a = Assignment { placed: vec![Vec::new(); f.chains.len()], ..Default::default() };
    let mut ism: Vec<(usize, Vec<UKey>)> = Vec::new();
    let mut resid: Vec<usize> = Vec::new();
    for (ci, c) in f.chains.iter().enumerate() {
        a.n_total += c.n;
        match decide(c, an, o) {
            Fate::Fsm(k, ui) => {
                let name = an.genes[k.0 as usize].units[ui].tx.join("|");
                a.placed[ci].push((k.clone(), 1.0));
                let u = a.units.entry(k).or_insert_with(|| UC { annot: true, tx: name, ..Default::default() });
                u.n_tx += c.n;
                a.n_tx_annot += c.n;
            }
            Fate::Novel(k) => {
                a.placed[ci].push((k.clone(), 1.0));
                let u = a.units.entry(k).or_insert_with(|| UC { annot: false, tx: "novel".into(), ..Default::default() });
                u.n_tx += c.n;
                a.n_tx_novel += c.n;
            }
            Fate::Ism(v) => ism.push((ci, v)),
            Fate::Resid => resid.push(ci),
        }
    }
    // tx_junction: partial chains shared among the units with confident reads
    let ukeys: Vec<UKey> = a.units.iter().filter(|x| x.1.n_tx > 0.0).map(|x| x.0.clone()).collect();
    let ix: AHashMap<&UKey, usize> = ukeys.iter().enumerate().map(|(i, k)| (k, i)).collect();
    let base: Vec<f64> = ukeys.iter().map(|k| a.units[k].n_tx).collect();
    let mut reads: Vec<(usize, Vec<usize>)> = Vec::new();
    for (ci, v) in ism {
        let m: Vec<usize> = v.iter().filter_map(|k| ix.get(k).copied()).collect();
        if m.is_empty() {
            resid.push(ci);
        } else {
            reads.push((ci, m));
        }
    }
    let mut theta = base.clone();
    let mut add = vec![0.0f64; base.len()];
    for _ in 0..o.em_iter {
        add.iter_mut().for_each(|x| *x = 0.0);
        for (ci, m) in &reads {
            let n = f.chains[*ci].n;
            let s: f64 = m.iter().map(|&i| theta[i]).sum();
            for &i in m {
                add[i] += n * theta[i] / s;
            }
        }
        for i in 0..theta.len() {
            theta[i] = base[i] + add[i];
        }
    }
    for (ci, m) in &reads {
        let s: f64 = m.iter().map(|&i| theta[i]).sum();
        a.placed[*ci].extend(m.iter().map(|&i| (ukeys[i].clone(), theta[i] / s)));
    }
    for (i, k) in ukeys.iter().enumerate() {
        a.units.get_mut(k).unwrap().n_txj = add[i];
        a.n_txj += add[i];
    }
    for ci in resid {
        let c = &f.chains[ci];
        a.n_resid += c.n;
        for &(js, je) in &c.j {
            *a.resid_junc.entry((c.cid, js, je)).or_default() += c.n;
        }
    }
    a
}
