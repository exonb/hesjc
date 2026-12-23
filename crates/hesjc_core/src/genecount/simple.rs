//! Gene counts featureCounts-like from the `.sjc` tables: a fragment counts for the one gene whose exons it overlaps;
//! counts and TPM per gene and sample. Pure functions of the annotation and the scan.
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{flags, Level, LibType, ReadPolicy, Sjc};

/// Read policy of the estimate: fragment level (a merged mate pair counts once), unique alignments (no NH>1, no secondary); indels, clipping and
/// improper pairs allowed.
pub fn policy(lib: LibType) -> ReadPolicy {
    ReadPolicy { level: Level::Fragment, allow: flags::INDEL | flags::NONPROPER | flags::CLIPPED, read_length: None, lib, pair_deny: 0, qual_deny: 0 }
}

pub struct EstCount {
    pub samples: Vec<String>,
    pub n_genes: usize,
    /// gene x sample, row-major: fragment counts
    pub count: Vec<f64>,
    /// gene x sample TPM
    pub tpm: Vec<f64>,
    /// length of the union of the exons of every gene
    pub len: Vec<f64>,
    /// per sample: fragments counted / dropped because they overlap more than one gene / overlap no gene
    pub assigned: Vec<f64>,
    pub ambiguous: Vec<f64>,
    pub no_feature: Vec<f64>,
}

impl EstCount {
    pub fn ns(&self) -> usize {
        self.samples.len()
    }
    pub fn mean_over(&self, v: &[f64], g: usize, cols: &[usize]) -> f64 {
        if cols.is_empty() {
            return f64::NAN;
        }
        cols.iter().map(|&c| v[g * self.ns() + c]).sum::<f64>() / cols.len() as f64
    }
    /// Mean over all samples, both groups together, never looking at the labels.
    pub fn mean_all(&self, v: &[f64], g: usize) -> f64 {
        let cols: Vec<usize> = (0..self.ns()).collect();
        self.mean_over(v, g, &cols)
    }
}

pub fn union_exons(ex: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut v: Vec<(i64, i64)> = ex.to_vec();
    v.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::new();
    for (s, e) in v {
        match out.last_mut() {
            Some(l) if s <= l.1 => l.1 = l.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

fn overlaps(u: &[(i64, i64)], s: i64, e: i64) -> bool {
    let i = u.partition_point(|x| x.1 <= s);
    i < u.len() && u[i].0 < e
}

/// The gene of a fragment by its aligned blocks.
pub struct GeneOf<'a> {
    db: &'a JcDb,
    pub unions: Vec<Vec<(i64, i64)>>,
}

impl<'a> GeneOf<'a> {
    pub fn new(db: &'a JcDb) -> Self {
        GeneOf { db, unions: db.genes.iter().map(|g| union_exons(&g.exons)).collect() }
    }
    /// The gene (if exactly one) `on` holds for among those a block overlaps, on strand `req`; Err(true): more than one, Err(false): none.
    fn one(&self, cid: u32, blocks: &[(i64, i64)], req: Option<u8>, on: impl Fn(usize, i64, i64) -> bool) -> Result<u32, bool> {
        let mut found: Option<u32> = None;
        for &(s, e) in blocks {
            for g in self.db.genes_overlapping(cid, s, e) {
                if req.is_none_or(|st| st == self.db.genes[g as usize].strand) && on(g as usize, s, e) {
                    match found {
                        None => found = Some(g),
                        Some(f) if f == g => {}
                        Some(_) => return Err(true),
                    }
                }
            }
        }
        found.ok_or(false)
    }
    /// The gene whose exons overlap any of the blocks.
    pub fn exonic(&self, cid: u32, blocks: &[(i64, i64)], req: Option<u8>) -> Result<u32, bool> {
        self.one(cid, blocks, req, |g, s, e| overlaps(&self.unions[g], s, e))
    }
    /// The gene with the most bases of the blocks in its exons; with `introns`, when no exon is touched, in its span. Of equals the
    /// one protein-coding gene (a read-through transcript of a neighbour or a non-coding gene shares its exons).
    pub fn most(&self, cid: u32, blocks: &[(i64, i64)], req: Option<u8>, introns: bool) -> Result<u32, bool> {
        use hesjc_jcdb::gtf::bio;
        // (exonic, spanned bases, coding) of every gene met
        let mut v: Vec<(i64, i64, bool, u32)> = Vec::new();
        for &(s, e) in blocks {
            for g in self.db.genes_overlapping(cid, s, e) {
                let ge = &self.db.genes[g as usize];
                if req.is_some_and(|st| st != ge.strand) {
                    continue;
                }
                let u = &self.unions[g as usize];
                let ex: i64 = u[u.partition_point(|x| x.1 <= s)..].iter().take_while(|x| x.0 < e).map(|x| x.1.min(e) - x.0.max(s)).sum();
                let (gs, gt) = ge.span();
                let sp = gt.min(e) - gs.max(s);
                match v.iter_mut().find(|x| x.3 == g) {
                    Some(x) => (x.0, x.1) = (x.0 + ex, x.1 + sp),
                    None => v.push((ex, sp, ge.biotype == bio::CODING, g)),
                }
            }
        }
        if v.iter().any(|x| x.0 > 0) {
            v.iter_mut().for_each(|x| x.1 = 0);
        } else if !introns {
            return Err(false);
        }
        let top = v.iter().map(|x| (x.0, x.1, x.2)).max().ok_or(false)?;
        let mut of = v.iter().filter(|x| (x.0, x.1, x.2) == top);
        match (of.next(), of.next()) {
            (Some(x), None) => Ok(x.3),
            _ => Err(true),
        }
    }
}

/// Stage: `.sjc` samples -> gene counts and TPM, featureCounts-like. [E-1..E-3]
/// * a fragment is counted for a gene when any of its aligned blocks overlaps an exon of the gene (1 base is enough; strand as the library demands);
/// * a fragment that overlaps the exons of more than one gene is **not counted** (featureCounts default, no `-O`), one that overlaps none is not counted;
/// * pairs count once: a merged pair (fragment table) counts 1, the mates of a paired library that were not merged count 1/2 each.
pub fn sjcs__estcount(db: &JcDb, sjcs: &[&Sjc], lib: LibType) -> EstCount {
    let n = db.genes.len();
    let ns = sjcs.len();
    let pol = policy(lib);
    let of = GeneOf::new(db);
    let len: Vec<f64> = of.unions.iter().map(|u| u.iter().map(|x| (x.1 - x.0) as f64).sum()).collect();
    // per gene the weight, then the ambiguous and the unassigned; the blocks of a sample are shared out among the threads (the weights
    // are halves, so the sums do not depend on the order)
    let per: Vec<Vec<f64>> = he_par::map(&sjcs, |s| {
        let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| db.chrom_id(nm)).collect();
        let put = |cnt: &mut Vec<f64>, r: u32, blocks: &[(i64, i64)], req: Option<u8>, merged: bool, c: u32| {
            let at = match cids.get(r as usize).copied().flatten().map_or(Err(false), |cid| of.exonic(cid, blocks, req)) {
                Ok(g) => g as usize,
                Err(true) => n,
                Err(false) => n + 1,
            };
            cnt[at] += c as f64 * if s.paired && !merged { 0.5 } else { 1.0 };
        };
        let zero = || vec![0.0f64; n + 2];
        let add = |mut a: Vec<f64>, b: Vec<f64>| {
            a.iter_mut().zip(&b).for_each(|(x, y)| *x += y);
            a
        };
        let sp = pol.splice_tables(s).into_iter().map(|t| t.par_fold(zero, |a, k, c| if let Some(req) = pol.splice(k) { put(a, k.ref_id, &k.blocks(), req, k.merged(), c) }, add));
        let ex = pol.exon_tables(s).into_iter().map(|t| t.par_fold(zero, |a, k, c| if let Some(req) = pol.exon(k) { put(a, k.ref_id, &[(k.start0 as i64, k.end0())], req, k.merged(), c) }, add));
        sp.chain(ex).fold(zero(), add)
    });
    let mut count = vec![0.0f64; n * ns];
    let mut tpm = vec![0.0f64; n * ns];
    let (mut assigned, mut ambiguous, mut no_feature) = (Vec::new(), Vec::new(), Vec::new());
    for (si, cnt) in per.iter().enumerate() {
        assigned.push(cnt[..n].iter().sum());
        ambiguous.push(cnt[n]);
        no_feature.push(cnt[n + 1]);
        let rate: Vec<f64> = (0..n).map(|g| if len[g] > 0.0 { cnt[g] / (len[g] / 1000.0) } else { 0.0 }).collect();
        let tot: f64 = rate.iter().sum();
        for g in 0..n {
            count[g * ns + si] = cnt[g];
            tpm[g * ns + si] = if tot > 0.0 { rate[g] / tot * 1e6 } else { 0.0 };
        }
    }
    EstCount { samples: sjcs.iter().map(|s| s.sample.clone()).collect(), n_genes: n, count, tpm, len, assigned, ambiguous, no_feature }
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn union_and_overlap() {
        let u = union_exons(&[(100, 200), (150, 300), (400, 500)]);
        assert_eq!(u, vec![(100, 300), (400, 500)]);
        assert!(overlaps(&u, 290, 310) && overlaps(&u, 0, 101) && overlaps(&u, 450, 460));
        assert!(!overlaps(&u, 300, 400) && !overlaps(&u, 500, 600) && !overlaps(&u, 0, 100));
    }
}
