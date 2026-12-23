//! Noise handling of long-read junctions (devdoc/SPEC_LR.md §3): snapping of mis-placed alignments to annotated junctions, then
//! class-specific support thresholds (annotated / novel pair / one-sided / two-sided).
use crate::annot::{Annot, JClass};
use crate::reads::{Ends, Reads};
use he_hash::{AHashMap, AHashSet};

#[derive(Clone, Debug)]
pub struct FilterOpts {
    pub min_annotated: u32,
    pub min_pair: u32,
    pub min_one: u32,
    pub min_two: u32,
    /// min share of the clean reads at the (annotated) site of a one-sided / at either site of a two-sided junction
    pub min_share: f64,
    pub snap_win: i64,
    pub snap_ratio: f64,
}

impl Default for FilterOpts {
    fn default() -> Self {
        FilterOpts { min_annotated: 2, min_pair: 3, min_one: 5, min_two: 10, min_share: 0.02, snap_win: 6, snap_ratio: 3.0 }
    }
}

#[derive(Clone, Debug)]
pub struct FChain {
    pub cid: u32,
    pub strand: u8,
    pub j: Vec<(i64, i64)>,
    pub n: f64,
    /// where the reads start and end
    pub ends: Vec<Ends>,
}

#[derive(Clone, Debug, Default)]
pub struct ClassStat {
    pub junc_total: u64,
    pub junc_kept: u64,
    pub reads_total: f64,
    pub reads_kept: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Report {
    pub spliced: f64,
    pub noise: f64,
    pub unknown_ref: f64,
    pub snapped_junc: u64,
    pub snapped_reads: f64,
    /// reads the aligner put on the wrong strand (`Annot::flipped`)
    pub flipped: f64,
    pub classes: [ClassStat; 4],
}

pub const CLASSES: [JClass; 4] = [JClass::Annotated, JClass::NovelPair, JClass::OneSided, JClass::TwoSided];

fn cix(c: JClass) -> usize {
    CLASSES.iter().position(|&x| x == c).unwrap()
}

impl Report {
    pub fn text(&self, sample: &str) -> String {
        let mut s = format!(
            "[{}] spliced reads {:.0}; removed as noise {:.0} ({:.1}%), unknown reference {:.0}; snapped to annotated junctions: {} junctions, {:.0} reads; moved to the other strand {:.0} reads\n",
            sample,
            self.spliced,
            self.noise,
            100.0 * self.noise / self.spliced.max(1.0),
            self.unknown_ref,
            self.snapped_junc,
            self.snapped_reads,
            self.flipped
        );
        for (i, c) in CLASSES.iter().enumerate() {
            let k = &self.classes[i];
            s += &format!("    {:<11} junctions {:>8} -> kept {:>8}; reads {:>10.0} -> kept {:>10.0}\n", c.name(), k.junc_total, k.junc_kept, k.reads_total, k.reads_kept);
        }
        s
    }
}

pub struct Filtered {
    pub chains: Vec<FChain>,
    /// the kept chain of every chain of the file (`Reads::chains`; None: noise)
    pub of: Vec<Option<u32>>,
    /// junction -> reads (from the kept chains)
    pub junc: AHashMap<(u32, i64, i64), f64>,
    pub report: Report,
}

pub fn filter(l: &Reads, an: &Annot, o: &FilterOpts) -> Filtered {
    let cid_of: Vec<Option<u32>> = l.refs.iter().map(|(n, _)| an.cid_of(n)).collect();
    let mut rep = Report::default();
    // junction table: (reads, clean)
    let mut jt: AHashMap<(u32, i64, i64), (f64, f64)> = AHashMap::new();
    for (k, c) in &l.juncs {
        let Some(cid) = cid_of.get(k.0 as usize).copied().flatten() else { continue };
        let e = jt.entry((cid, k.1 as i64, k.2 as i64)).or_default();
        e.0 += c.all as f64;
        e.1 += c.clean as f64;
    }
    // snapping
    let mut map: AHashMap<(u32, i64, i64), (i64, i64)> = AHashMap::new();
    for (&(cid, js, je), &(p, _)) in &jt {
        if an.classify(cid, js, je, 0) == JClass::Annotated {
            continue;
        }
        if let Some((s2, e2)) = an.snap(cid, js, je, o.snap_win) {
            if let Some(&(p2, _)) = jt.get(&(cid, s2, e2)) {
                if p2 >= o.snap_ratio * p {
                    map.insert((cid, js, je), (s2, e2));
                    rep.snapped_junc += 1;
                    rep.snapped_reads += p;
                }
            }
        }
    }
    let mut jt2: AHashMap<(u32, i64, i64), (f64, f64)> = AHashMap::new();
    for (&(cid, js, je), &(p, c)) in &jt {
        let t = map.get(&(cid, js, je)).copied().unwrap_or((js, je));
        let e = jt2.entry((cid, t.0, t.1)).or_default();
        e.0 += p;
        e.1 += c;
    }
    // site totals (clean reads)
    let mut left: AHashMap<(u32, i64), f64> = AHashMap::new();
    let mut right: AHashMap<(u32, i64), f64> = AHashMap::new();
    for (&(cid, js, je), &(_, c)) in &jt2 {
        *left.entry((cid, js)).or_default() += c;
        *right.entry((cid, je)).or_default() += c;
    }
    let share = |c: f64, tot: f64| if tot > 0.0 { c / tot } else { 0.0 };
    let mut kept: AHashSet<(u32, i64, i64)> = AHashSet::new();
    for (&(cid, js, je), &(p, c)) in &jt2 {
        let cl = an.classify(cid, js, je, 0);
        let (ls, rs) = (share(c, left[&(cid, js)]), share(c, right[&(cid, je)]));
        let ok = match cl {
            JClass::Annotated => c >= o.min_annotated as f64,
            JClass::NovelPair => c >= o.min_pair as f64,
            JClass::OneSided => {
                let s = if an.left.contains_key(&(cid, js)) { ls } else { rs };
                c >= o.min_one as f64 && s >= o.min_share
            }
            JClass::TwoSided => c >= o.min_two as f64 && ls.max(rs) >= o.min_share,
        };
        let st = &mut rep.classes[cix(cl)];
        st.junc_total += 1;
        st.reads_total += p;
        if ok {
            st.junc_kept += 1;
            st.reads_kept += p;
            kept.insert((cid, js, je));
        }
    }
    // chains
    type Acc = (f64, Vec<Ends>);
    type Key = (u32, u8, Vec<(i64, i64)>);
    let mut cm: AHashMap<Key, Acc> = AHashMap::new();
    let mut keys: Vec<Option<Key>> = vec![None; l.chains.len()];
    for (i, c) in l.chains.iter().enumerate() {
        let (k, n) = (&c.key, c.n as f64);
        rep.spliced += n;
        let Some(cid) = cid_of.get(k.ref_id as usize).copied().flatten() else {
            rep.unknown_ref += n;
            rep.noise += n;
            continue;
        };
        let mut j = Vec::with_capacity(k.j.len());
        let mut ok = true;
        let raw: Vec<(i64, i64)> = k.j.iter().map(|&(a, b)| (a as i64, b as i64)).collect();
        let flip = an.flipped(cid, k.strand, &raw);
        rep.flipped += if flip.is_some() { n } else { 0.0 };
        let (strand, raw) = flip.unwrap_or((k.strand, raw));
        for (js, je) in raw {
            let t = map.get(&(cid, js, je)).copied().unwrap_or((js, je));
            if !kept.contains(&(cid, t.0, t.1)) {
                ok = false;
                break;
            }
            j.push(t);
        }
        if !ok {
            rep.noise += n;
            continue;
        }
        keys[i] = Some((cid, strand, j.clone()));
        let a = cm.entry((cid, strand, j)).or_default();
        a.0 += n;
        a.1.extend(&c.ends);
    }
    let mut chains: Vec<FChain> = cm.into_iter().map(|((cid, strand, j), (n, ends))| FChain { cid, strand, j, n, ends }).collect();
    chains.sort_unstable_by(|a, b| (a.cid, &a.j, a.strand).cmp(&(b.cid, &b.j, b.strand)));
    let mut junc: AHashMap<(u32, i64, i64), f64> = AHashMap::new();
    for c in &chains {
        for &(js, je) in &c.j {
            *junc.entry((c.cid, js, je)).or_default() += c.n;
        }
    }
    let at: AHashMap<(u32, u8, &[(i64, i64)]), u32> = chains.iter().enumerate().map(|(i, c)| ((c.cid, c.strand, c.j.as_slice()), i as u32)).collect();
    let of = keys.iter().map(|k| k.as_ref().map(|k| at[&(k.0, k.1, k.2.as_slice())])).collect();
    Filtered { chains, of, junc, report: rep }
}
