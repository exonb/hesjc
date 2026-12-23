//! The cells of a plan and what the annotation says about them: kind, the other strand, the role in the used transcripts, the
//! main transcript's exon, trunk.
use super::types::*;
use crate::indexer::jcdb::gtf::Gene;
use crate::indexer::jcdb::JcDb;
use std::collections::HashMap;

/// The cells: per gene, consecutive cuts inside its span on its strand; each gene's cell range. `anti` from the annotation (an
/// exon of the other strand over the cell)
pub fn plan_cells(db: &JcDb, genes: &[u32], strands: &Strands) -> (Vec<Cell>, Vec<(usize, usize)>) {
    let exons = merged_exons(db);
    let mut cells: Vec<Cell> = Vec::new();
    let mut gene_cells: Vec<(usize, usize)> = Vec::with_capacity(genes.len());
    for (gi, &g) in genes.iter().enumerate() {
        let gg = &db.genes[g as usize];
        let st = &strands[&(db.gene_cid(g), gg.strand)];
        let (gs, ge) = gg.span();
        let lo = st.pos.partition_point(|&p| p < gs);
        let hi = st.pos.partition_point(|&p| p <= ge);
        let c0 = cells.len();
        let other = if gg.strand == b'+' { b'-' } else { b'+' };
        let oex = exons.get(&(db.gene_cid(g), other));
        for k in lo..hi.saturating_sub(1) {
            let (s, e) = (st.pos[k], st.pos[k + 1]);
            let kind = if gg.exons.iter().any(|&(es, ee)| es <= s && e <= ee) {
                KINDS[0]
            } else if st.src[k] == SRC_JUNC || st.src[k + 1] == SRC_JUNC {
                KINDS[1]
            } else {
                KINDS[2]
            };
            let anti = oex.is_some_and(|v| overlaps(v, s, e));
            cells.push(Cell { gene: gi, a: st.id[k], b: st.id[k + 1], kind, first: k == lo, last: k + 2 == hi, anti });
        }
        gene_cells.push((c0, cells.len()));
    }
    (cells, gene_cells)
}

/// every gene's exons (all biotypes) merged per (chrom, strand), ascending
pub fn merged_exons(db: &JcDb) -> HashMap<(u32, u8), Vec<(i64, i64)>> {
    let mut m: HashMap<(u32, u8), Vec<(i64, i64)>> = HashMap::new();
    for (g, gg) in db.genes.iter().enumerate() {
        m.entry((db.gene_cid(g as u32), gg.strand)).or_default().extend(gg.exons.iter().map(|&(s, e)| (s, e)));
    }
    m.values_mut().for_each(merge_iv);
    m
}

/// intervals sorted and merged in place
pub fn merge_iv(v: &mut Vec<(i64, i64)>) {
    v.sort_unstable();
    let mut w: Vec<(i64, i64)> = Vec::with_capacity(v.len());
    for &(s, e) in v.iter() {
        match w.last_mut() {
            Some(l) if s <= l.1 => l.1 = l.1.max(e),
            _ => w.push((s, e)),
        }
    }
    *v = w;
}

/// [s, e) overlaps one of the merged ascending intervals
pub fn overlaps(v: &[(i64, i64)], s: i64, e: i64) -> bool {
    let k = v.partition_point(|x| x.1 <= s);
    k < v.len() && v[k].0 < e
}

/// A gene's transcripts in use and its main transcript, from the junction reads of `jt` (fragments, all samples): in use = the
/// weakest intron at least USED_SHARE of the gene's strongest annotated junction (all transcripts when none is); main = MANE, else
/// Ensembl canonical, else the one in use with the most junction reads
pub fn gene_used(gg: &Gene, cid: u32, jt: &JuncTab) -> (Vec<bool>, Option<usize>) {
    let jr = |p: &[u32]| jt.get(&(cid, gg.strand, gg.exons[p[0] as usize].1, gg.exons[p[1] as usize].0)).map_or(0.0, |x| x.1);
    let weakest: Vec<f64> = gg.txs.iter().map(|t| if t.len() < 2 { 0.0 } else { t.windows(2).map(jr).fold(f64::MAX, f64::min) }).collect();
    let top = gg.txs.iter().flat_map(|t| t.windows(2)).map(jr).fold(0.0, f64::max);
    let u: Vec<bool> = weakest.iter().map(|&w| top > 0.0 && w >= USED_SHARE * top).collect();
    let reads = |t: &Vec<u32>| -> f64 { t.windows(2).map(jr).sum() };
    let flag = |f: u8| (0..gg.txs.len()).find(|&t| gg.tx_flags.get(t).is_some_and(|x| x & f != 0));
    use crate::indexer::jcdb::gtf::txf;
    let main = flag(txf::MANE)
        .or_else(|| flag(txf::CANONICAL))
        .or_else(|| (0..gg.txs.len()).filter(|&t| u[t]).max_by(|&a, &b| reads(&gg.txs[a]).total_cmp(&reads(&gg.txs[b]))));
    (if u.iter().any(|&x| x) { u } else { vec![true; gg.txs.len()] }, main)
}

/// The main transcript's exon over [s, e) (numbered 5' to 3'; 0 = none) and the transcript's name
pub fn main_exon(gg: &Gene, main: Option<usize>, s: i64, e: i64) -> (usize, &str) {
    let Some(t) = main else { return (0, "") };
    let ex = &gg.txs[t];
    let n = ex.len();
    let j = ex.iter().position(|&i| gg.exons[i as usize].0 < e && s < gg.exons[i as usize].1);
    (j.map_or(0, |j| if gg.strand == b'-' { n - j } else { j + 1 }), gg.tx_names.get(t).map_or("", |x| x.as_str()))
}

/// A cell's place in its gene's annotated transcripts: `const` exonic in every transcript that spans it; otherwise, over the pairs
/// (an exon of one transcript over the cell, an intron of another over it): `site` the exon reaches into the intron from one side
/// (A3 / A5), `ri` the exon holds the whole intron, `alt` the exon lies inside the intron (cassette); precedence alt, site, ri (a
/// fragment that runs on from the exon before does not hide a skipped exon); `end` exonic in some, and another transcript ends
/// inside the same exon block short of the cell (alternative start / end, UTR length); `rare` an exon only of transcripts not in
/// use; `-` in no exon. Transcripts that do not reach the cell's exon block say nothing about it. Only the transcripts `used` take
/// part.
pub fn cell_ann(gg: &Gene, used: &[bool], s: i64, e: i64) -> &'static str {
    // the cell's exon block: the merged run of the gene's exons around it
    let mut ord: Vec<(i64, i64)> = gg.exons.clone();
    ord.sort_unstable();
    let mut block = None::<(i64, i64)>;
    let mut cur = None::<(i64, i64)>;
    for &(a, b) in ord.iter().chain(std::iter::once(&(i64::MAX, i64::MAX))) {
        match cur {
            Some((ca, cb)) if a <= cb => cur = Some((ca, cb.max(b))),
            _ => {
                if let Some((ca, cb)) = cur {
                    if ca < e && s < cb {
                        block = Some((ca, cb));
                        break;
                    }
                }
                cur = Some((a, b));
            }
        }
    }
    let (mut exons, mut introns, mut outside) = (Vec::new(), Vec::new(), false);
    let rare = gg.txs.iter().zip(used).any(|(t, &u)| !u && t.iter().any(|&i| gg.exons[i as usize].0 < e && s < gg.exons[i as usize].1));
    for (t, _) in gg.txs.iter().zip(used).filter(|x| *x.1) {
        let ex: Vec<(i64, i64)> = t.iter().map(|&i| gg.exons[i as usize]).collect();
        if ex.is_empty() || e <= ex[0].0 || s >= ex[ex.len() - 1].1 {
            outside |= block.is_some_and(|(ba, bb)| ex.iter().any(|x| x.0 < bb && ba < x.1));
        } else if let Some(x) = ex.iter().find(|x| x.0 < e && s < x.1) {
            exons.push(*x);
        } else if let Some(w) = ex.windows(2).find(|w| w[0].1 <= s && e <= w[1].0) {
            introns.push((w[0].1, w[1].0));
        }
    }
    if exons.is_empty() {
        return if rare { "rare" } else { "-" };
    }
    if introns.is_empty() {
        return if outside { "end" } else { "const" };
    }
    let k = introns.iter().flat_map(|&(i1, i2)| {
        exons.iter().map(move |&(e1, e2)| match (e1 < i1, e2 > i2) {
            (false, false) => 0,
            (true, true) => 2,
            _ => 1,
        })
    });
    ["alt", "site", "ri"][k.min().unwrap_or(0)]
}

/// Every cell's description (`cell_ann`, main exon) with the transcripts in use read from `jt`
pub fn annotate<'a>(db: &'a JcDb, plan: &Plan, jt: &JuncTab) -> Vec<CellAnn<'a>> {
    let per: Vec<Vec<CellAnn<'a>>> = he_par::map_range(plan.gene_cells.len(), |gi| {
        let (c0, c1) = plan.gene_cells[gi];
        if c0 == c1 {
            return Vec::new();
        }
        let g = plan.genes[gi];
        let gg = &db.genes[g as usize];
        let (used, main) = gene_used(gg, db.gene_cid(g), jt);
        plan.cells[c0..c1]
            .iter()
            .map(|c| {
                let (s, e) = (plan.cuts[c.a].pos, plan.cuts[c.b].pos);
                let (main_exon, main_tx) = main_exon(gg, main, s, e);
                CellAnn { ann: cell_ann(gg, &used, s, e), main_exon, main_tx }
            })
            .collect()
    });
    per.into_iter().flatten().collect()
}

/// trunk: exon cells at TRUNK_SHARE of the gene's largest cell or more (median over the samples; `fl` per sample the cells' flux)
pub fn trunk_of(cells: &[Cell], gene_cells: &[(usize, usize)], fl: &[Vec<u32>]) -> Vec<bool> {
    let per: Vec<Vec<bool>> = he_par::map(gene_cells, |&(c0, c1)| {
        let mut share: Vec<Vec<f64>> = vec![Vec::new(); c1 - c0];
        for f in fl {
            let m = (c0..c1).map(|c| f[c]).max().unwrap_or(0);
            if m > 0 {
                for c in c0..c1 {
                    share[c - c0].push(f[c] as f64 / m as f64);
                }
            }
        }
        (c0..c1)
            .map(|c| {
                let v = &mut share[c - c0];
                cells[c].kind == KINDS[0] && !v.is_empty() && {
                    v.sort_by(f64::total_cmp);
                    v[v.len() / 2] >= TRUNK_SHARE
                }
            })
            .collect()
    });
    let mut trunk = vec![false; cells.len()];
    for (&(c0, c1), t) in gene_cells.iter().zip(per) {
        trunk[c0..c1].copy_from_slice(&t);
    }
    trunk
}
