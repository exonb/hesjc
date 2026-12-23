//! Gene counts per cell / spot from a `.ssjc`: molecules (the pair section of a scan with UMIs), else reads, for the one gene they
//! lie on ([`super::simple::GeneOf::most`]); the result is a 10x matrix (`he_h5::tenx::Matrix`).
use super::simple::{policy, GeneOf};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{Level, LibType, ReadPolicy, Sjc, Ssjc};
use he_h5::tenx::Matrix;

/// Fragments (molecules or reads) of the counting: counted / on more than one gene / on none / without a barcode.
#[derive(Clone, Copy, Default, Debug)]
pub struct Tally {
    pub assigned: u64,
    pub ambiguous: u64,
    pub no_feature: u64,
    pub no_barcode: u64,
}

/// One thread's share: (barcode << 32 | gene, count) and the gene of the last pattern (the barcodes of a pattern follow each other).
#[derive(Default)]
struct Part {
    v: Vec<(u64, u32)>,
    t: Tally,
    last: Option<(u32, Option<u8>, Result<u32, bool>)>,
    blocks: Vec<(i64, i64)>,
}

/// Stage: `.ssjc` -> gene x barcode counts, every barcode of the file a column. `introns`: a molecule on no exon counts for the gene
/// it lies in. Counts molecules when the scan kept them, else reads. [E-1]
pub fn ssjc__matrix(db: &JcDb, s: &Ssjc, lib: LibType, introns: bool) -> (Matrix, Tally) {
    let (m, s) = (s.meta(), &s.0);
    let level = if s.molecules() { Level::Pair } else { Level::Mate };
    let pol = ReadPolicy { level, ..policy(lib) };
    let of = GeneOf::new(db);
    let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| db.chrom_id(nm)).collect();
    let put = |p: &mut Part, r: u32, blocks: &[(i64, i64)], req: Option<u8>, bc: u32, c: u32| {
        if bc == 0 {
            p.t.no_barcode += c as u64;
            return;
        }
        let g = match p.last {
            Some((lr, lq, g)) if lr == r && lq == req && p.blocks == blocks => g,
            _ => {
                let g = cids[r as usize].map_or(Err(false), |cid| of.most(cid, blocks, req, introns));
                p.last = Some((r, req, g));
                p.blocks.clear();
                p.blocks.extend_from_slice(blocks);
                g
            }
        };
        match g {
            Ok(g) => {
                p.t.assigned += c as u64;
                p.v.push(((bc as u64) << 32 | g as u64, c));
            }
            Err(true) => p.t.ambiguous += c as u64,
            Err(false) => p.t.no_feature += c as u64,
        }
    };
    let n = 4 * he_par::global().width().max(1);
    let mut parts = pol.par_fold_splice(s, n, Part::default, |p, k, c, req| put(p, k.ref_id, &k.blocks(), req, k.bc, c));
    parts.extend(pol.par_fold_exon(s, n, Part::default, |p, k, c, req| put(p, k.ref_id, &[(k.start0 as i64, k.end0())], req, k.bc, c)));

    // the entries by barcode, then each barcode's genes sorted and added up
    let nb = m.barcodes.len();
    let mut t = Tally::default();
    let mut cols: Vec<Vec<(u32, u32)>> = vec![Vec::new(); nb];
    for p in parts {
        t.assigned += p.t.assigned;
        t.ambiguous += p.t.ambiguous;
        t.no_feature += p.t.no_feature;
        t.no_barcode += p.t.no_barcode;
        p.v.into_iter().for_each(|(k, c)| cols[(k >> 32) as usize - 1].push((k as u32, c)));
    }
    let cols: Vec<Vec<(u32, u32)>> = he_par::map(&cols, |c| {
        let mut c = c.clone();
        c.sort_unstable();
        c.dedup_by(|b, a| {
            let same = a.0 == b.0;
            a.1 += if same { b.1 } else { 0 };
            same
        });
        c
    });
    let mut indptr = vec![0usize];
    indptr.extend(cols.iter().scan(0, |a, c| {
        *a += c.len();
        Some(*a)
    }));
    let strip = |s: &str| s.trim_matches('"').to_string();
    let x = Matrix {
        barcodes: m.barcodes.strings().iter().map(str::to_string).collect(),
        feature_id: db.genes.iter().map(|g| strip(&g.id)).collect(),
        feature_name: db.genes.iter().map(|g| if g.name.is_empty() { strip(&g.id) } else { strip(&g.name) }).collect(),
        feature_type: vec!["Gene Expression".into(); db.genes.len()],
        indptr,
        indices: cols.iter().flatten().map(|e| e.0).collect(),
        data: cols.iter().flatten().map(|e| e.1 as f64).collect(),
    };
    (x, t)
}

/// The strand rule of a file: the spliced reads against the strand of the gene they lie on. (Their XS tags would tell too, but Cell
/// Ranger writes none.)
pub fn lib_of(db: &JcDb, s: &Sjc) -> LibType {
    let pol = ReadPolicy { level: Level::Mate, ..policy(LibType::FirstStrand) };
    let of = GeneOf::new(db);
    let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| db.chrom_id(nm)).collect();
    // one barcode in 16 is plenty; [on the strand a first-strand library asks for, on the other]
    let n = pol.par_fold_splice(s, 64, || [0u64; 2], |a, k, c, req| {
        if let (0, Some(st), Some(cid)) = (k.bc % 16, req, cids[k.ref_id as usize]) {
            if let Ok(g) = of.exonic(cid, &k.blocks(), None) {
                a[(db.genes[g as usize].strand != st) as usize] += c as u64;
            }
        }
    });
    let (a, b) = n.iter().fold((0, 0), |x, y| (x.0 + y[0], x.1 + y[1]));
    match a as f64 / (a + b).max(1) as f64 {
        x if x > 0.8 => LibType::FirstStrand,
        x if x < 0.2 && b > 0 => LibType::SecondStrand,
        _ => LibType::Unstranded,
    }
}

/// Counts per barcode.
pub fn totals(m: &Matrix) -> Vec<f64> {
    m.indptr.windows(2).map(|w| m.data[w[0]..w[1]].iter().sum()).collect()
}

/// The barcodes of cells among all barcodes, by their counts: at least a tenth of the 99th percentile of the first N, N the number of
/// cells that agrees best with the number it gives (the order-of-magnitude rule of Cell Ranger).
pub fn call_cells(totals: &[f64]) -> Vec<usize> {
    let mut v: Vec<f64> = totals.iter().copied().filter(|&x| x > 0.0).collect();
    v.sort_unstable_by(|a, b| b.total_cmp(a));
    let cut = |n: usize| (v[n / 100] / 10.0).max(1.0);
    let mut best = (f64::INFINITY, f64::INFINITY);
    let mut n = 2usize;
    while n <= v.len() {
        let c = cut(n);
        let got = v.partition_point(|&x| x >= c) as f64;
        let loss = (got - n as f64).powi(2) / n as f64;
        if loss < best.0 {
            best = (loss, c);
        }
        n += (n / 50).max(1);
    }
    (0..totals.len()).filter(|&b| totals[b] >= best.1).collect()
}

/// The columns `keep` of a matrix.
pub fn columns(m: &Matrix, keep: &[usize]) -> Matrix {
    let mut o = Matrix { barcodes: Vec::new(), feature_id: m.feature_id.clone(), feature_name: m.feature_name.clone(), feature_type: m.feature_type.clone(), indptr: vec![0], indices: Vec::new(), data: Vec::new() };
    for &b in keep {
        let r = m.indptr[b]..m.indptr[b + 1];
        o.barcodes.push(m.barcodes[b].clone());
        o.indices.extend_from_slice(&m.indices[r.clone()]);
        o.data.extend_from_slice(&m.data[r]);
        o.indptr.push(o.indices.len());
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cells_above_background() {
        let mut t: Vec<f64> = (0..1000).map(|i| 5000.0 + i as f64).collect();
        t.extend((0..50_000).map(|i| 1.0 + (i % 40) as f64));
        assert_eq!(call_cells(&t), (0..1000).collect::<Vec<_>>());
    }
}
