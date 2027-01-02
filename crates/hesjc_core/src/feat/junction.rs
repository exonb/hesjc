//! Junction features: intronic background, noise ratio, splice-site steps.
use super::evidence::JEvidence;
use super::{ChromCov, FeatParams, Masks};
use crate::indexer::jcdb::JcDb;

#[derive(Clone, Debug, he_rec::Bin)]
pub struct JFeat {
    pub cid: u32,
    pub js: i64,
    pub je: i64,
    /// '+', '-' or '.'
    pub strand: u8,
    pub ev: JEvidence,
    /// per-sample intronic background depth, NaN when the intron is too short
    pub bg: Vec<f32>,
    /// per-sample intronic depth without the exon mask
    pub ir: Vec<f32>,
    ///
    pub jratio: f64,
    /// left (js) and right (je) site steps
    pub step_l: f64,
    pub step_r: f64,
    ///
    pub noise_like: bool,
    pub annotated: bool,
}

/// Strand of a junction: annotation, else the single strand of the genes containing it.
pub fn junction_strand(db: &JcDb, cid: u32, js: i64, je: i64) -> u8 {
    if let Some(s) = db.annotated_strand(cid, js, je) {
        return s;
    }
    let g = db.genes_containing(cid, js, je, None);
    let mut st = g.iter().map(|&x| db.genes[x as usize].strand);
    match st.next() {
        Some(a) if st.all(|b| b == a) => a,
        _ => b'.',
    }
}

/// Features of some junctions of one chromosome (`strands`: `junction_strand` of each). [FT-J1..FT-J6]
pub fn juncs__jfeat(db: &JcDb, cid: u32, juncs: &[((i64, i64), JEvidence)], strands: &[u8], cc: &ChromCov, m: &Masks, p: &FeatParams) -> Vec<JFeat> {
    let w = p.site_win;
    he_par::map_range(juncs.len(), |i| {
            let ((js, je), ref ev) = juncs[i];
            let strand = strands[i];
            let annotated = db.junction_mask(cid, js, je) != 0;
            let mut bg: Vec<f32> = Vec::with_capacity(cc.f.len());
            let mut irv: Vec<f32> = Vec::with_capacity(cc.f.len());
            let (mut ol, mut il, mut or, mut ir, mut bgs) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let mut any_bg = false;
            for (f, &sf) in cc.f.iter().zip(cc.sf) {
                //
                let (s, l) = m.all.outside(f, js + w, je - w);
                if l >= 50 {
                    let b = s / l as f64;
                    bg.push(b as f32);
                    bgs += b;
                    any_bg = true;
                } else {
                    bg.push(f32::NAN);
                }
                //
                let (a, b) = if je - js > 2 * w + 10 { (js + w, je - w) } else { (js, je) };
                irv.push(f.mean(a, b) as f32);
                // [FT-J2, FT-J3]
                ol += f.mean(js - w, js) / sf;
                il += f.mean(js, (js + w).min(je)) / sf;
                or += f.mean(je, je + w) / sf;
                ir += f.mean((je - w).max(js), je) / sf;
            }
            let jratio = if any_bg { ev.reads / (ev.reads + bgs) } else { f64::NAN };
            JFeat {
                cid,
                js,
                je,
                strand,
                ev: ev.clone(),
                bg,
                ir: irv,
                jratio,
                step_l: (ol + 1.0) / (il + 1.0),
                step_r: (or + 1.0) / (ir + 1.0),
                noise_like: !annotated && jratio.is_finite() && jratio < p.noise_ratio,
                annotated,
            }
        })
        .into_iter()
        .collect()
}
