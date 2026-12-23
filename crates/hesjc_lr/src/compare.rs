//! Single-sample comparison (devdoc/SPEC_LR.md §4): isoform-unit usage (G test unit vs rest of gene x A vs B) and, for the reads the
//! cascade left to the junction level, site-competition tests. p values are read-sampling only (no replicate).
use crate::annot::Annot;
use crate::assign::{Assignment, UKey};
use he_hash::{AHashMap, AHashSet};
use anyhow::Result;
use he_math::distribution::{ChiSquared, ContinuousCDF};
use std::fmt::Write as _;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct CompareOpts {
    pub min_gene: f64,
    pub min_unit: f64,
    pub fdr: f64,
    pub min_dpi: f64,
    pub min_reads: f64,
    /// isoform rows: reads placed by the chain itself (level tx, not shared partial chains) in the larger sample
    pub min_confident: f64,
}

impl CompareOpts {
    /// |dPSI| of a called event (pair of paths): the isoform |dpi| cut-off
    pub fn min_dpsi_events(&self) -> f64 {
        self.min_dpi
    }
}

impl Default for CompareOpts {
    fn default() -> Self {
        CompareOpts { min_gene: 20.0, min_unit: 5.0, fdr: 0.05, min_dpi: 0.1, min_reads: 10.0, min_confident: 5.0 }
    }
}

#[derive(Clone, Debug)]
pub struct Row {
    pub key: String,
    pub level: &'static str,
    pub gene_id: String,
    pub gene: String,
    pub chrom: String,
    pub strand: char,
    pub unit: String,
    pub chain: String,
    pub novel: bool,
    pub a: [f64; 3],
    pub b: [f64; 3],
    pub tot_a: f64,
    pub tot_b: f64,
    pub dpi: f64,
    pub g: f64,
    pub p: f64,
    pub fdr: f64,
    pub call: bool,
    pub dpi_null: Option<f64>,
}

/// a call whose unit moves less than half as much between the control pair (needs `--null`)
fn robust(r: &Row) -> bool {
    r.call && r.dpi_null.map_or(false, |n| n.abs() < 0.5 * r.dpi.abs())
}

fn xlogx(o: f64, e: f64) -> f64 {
    if o > 0.0 && e > 0.0 {
        o * (o / e).ln()
    } else {
        0.0
    }
}

/// G test of [[a, na-a], [b, nb-b]]
pub fn g_test(a: f64, na: f64, b: f64, nb: f64) -> (f64, f64) {
    let n = na + nb;
    let s = a + b;
    if n <= 0.0 || s <= 0.0 || s >= n {
        return (0.0, 1.0);
    }
    let g = 2.0 * (xlogx(a, s * na / n) + xlogx(na - a, (n - s) * na / n) + xlogx(b, s * nb / n) + xlogx(nb - b, (n - s) * nb / n));
    let g = g.max(0.0);
    let p = ChiSquared::new(1.0).map(|d| d.sf(g)).unwrap_or(1.0);
    (g, p)
}

pub fn bh(p: &[f64]) -> Vec<f64> {
    let n = p.len();
    let mut ord: Vec<usize> = (0..n).collect();
    ord.sort_by(|&x, &y| p[x].partial_cmp(&p[y]).unwrap());
    let mut q = vec![1.0; n];
    let mut m = 1.0f64;
    for r in (0..n).rev() {
        let v = (p[ord[r]] * n as f64 / (r + 1) as f64).min(1.0);
        m = m.min(v);
        q[ord[r]] = m;
    }
    q
}

fn chain_str(an: &Annot, cid: u32, ch: &[(u32, u32)]) -> String {
    let c = &an.chroms[cid as usize];
    ch.iter().map(|x| format!("{}:{}-{}", c, x.0, x.1)).collect::<Vec<_>>().join(",")
}

fn finish(rows: &mut [Row], o: &CompareOpts) {
    for level in ["isoform", "junction"] {
        let ix: Vec<usize> = (0..rows.len()).filter(|&i| rows[i].level == level).collect();
        let q = bh(&ix.iter().map(|&i| rows[i].p).collect::<Vec<_>>());
        for (k, &i) in ix.iter().enumerate() {
            let r = &mut rows[i];
            r.fdr = q[k];
            let big = (r.a[0] + r.a[1] + r.a[2]).max(r.b[0] + r.b[1] + r.b[2]);
            let conf = if level == "isoform" { r.a[0].max(r.b[0]) >= o.min_confident } else { true };
            r.call = r.fdr < o.fdr && r.dpi.abs() >= o.min_dpi && big >= o.min_reads && conf;
        }
    }
}

pub fn compare(an: &Annot, a: &Assignment, b: &Assignment, fa: &AHashMap<(u32, i64, i64), f64>, fb: &AHashMap<(u32, i64, i64), f64>, o: &CompareOpts) -> Vec<Row> {
    let mut rows: Vec<Row> = Vec::new();
    // ---- isoform units
    let mut tot: AHashMap<u32, (f64, f64)> = AHashMap::new();
    let mut keys: AHashSet<&UKey> = AHashSet::new();
    for (k, u) in &a.units {
        tot.entry(k.0).or_default().0 += u.n_tx + u.n_txj;
        keys.insert(k);
    }
    for (k, u) in &b.units {
        tot.entry(k.0).or_default().1 += u.n_tx + u.n_txj;
        keys.insert(k);
    }
    for k in keys {
        let (na, nb) = tot[&k.0];
        if na < o.min_gene || nb < o.min_gene {
            continue;
        }
        let ua = a.units.get(k);
        let ub = b.units.get(k);
        let va = ua.map_or(0.0, |u| u.n_tx + u.n_txj);
        let vb = ub.map_or(0.0, |u| u.n_tx + u.n_txj);
        if va.max(vb) < o.min_unit {
            continue;
        }
        let g = &an.genes[k.0 as usize];
        let (gs, p) = g_test(va, na, vb, nb);
        let info = ua.or(ub).unwrap();
        rows.push(Row {
            key: format!("iso|{}|{:?}", k.0, k.1),
            level: "isoform",
            gene_id: g.id.clone(),
            gene: g.name.clone(),
            chrom: an.chroms[g.cid as usize].clone(),
            strand: g.strand as char,
            unit: info.tx.clone(),
            chain: chain_str(an, g.cid, &k.1),
            novel: !info.annot,
            a: [ua.map_or(0.0, |u| u.n_tx), ua.map_or(0.0, |u| u.n_txj), 0.0],
            b: [ub.map_or(0.0, |u| u.n_tx), ub.map_or(0.0, |u| u.n_txj), 0.0],
            tot_a: na,
            tot_b: nb,
            dpi: vb / nb - va / na,
            g: gs,
            p,
            fdr: 1.0,
            call: false,
            dpi_null: None,
        });
    }
    // ---- junction level: only site groups that hold a residual junction
    let mut left: [AHashMap<(u32, i64), f64>; 2] = [AHashMap::new(), AHashMap::new()];
    let mut right: [AHashMap<(u32, i64), f64>; 2] = [AHashMap::new(), AHashMap::new()];
    for (s, f) in [fa, fb].iter().enumerate() {
        for (&(c, js, je), &n) in f.iter() {
            *left[s].entry((c, js)).or_default() += n;
            *right[s].entry((c, je)).or_default() += n;
        }
    }
    let mut rj: AHashSet<(u32, i64, i64)> = AHashSet::new();
    rj.extend(a.resid_junc.keys().copied());
    rj.extend(b.resid_junc.keys().copied());
    for &(c, js, je) in &rj {
        let ja = fa.get(&(c, js, je)).copied().unwrap_or(0.0);
        let jb = fb.get(&(c, js, je)).copied().unwrap_or(0.0);
        for side in ["donor", "acceptor"] {
            let (ta, tb) = if side == "donor" {
                (left[0].get(&(c, js)).copied().unwrap_or(0.0), left[1].get(&(c, js)).copied().unwrap_or(0.0))
            } else {
                (right[0].get(&(c, je)).copied().unwrap_or(0.0), right[1].get(&(c, je)).copied().unwrap_or(0.0))
            };
            if ta < o.min_gene || tb < o.min_gene || ja.max(jb) < o.min_unit {
                continue;
            }
            let (gs, p) = g_test(ja, ta, jb, tb);
            let gi = an.genes_overlapping(c, js, je).into_iter().next();
            let (gid, gname, st) = gi.map_or(("NA".to_string(), "NA".to_string(), '.'), |g| (an.genes[g as usize].id.clone(), an.genes[g as usize].name.clone(), an.genes[g as usize].strand as char));
            let chrom = an.chroms[c as usize].clone();
            rows.push(Row {
                key: format!("jun|{}|{}|{}|{}", c, js, je, side),
                level: "junction",
                gene_id: gid,
                gene: gname,
                unit: format!("{}:{}-{}:{}", chrom, js, je, side),
                chrom,
                strand: st,
                chain: String::new(),
                novel: an.classify(c, js, je, 0) != crate::annot::JClass::Annotated,
                a: [0.0, 0.0, ja],
                b: [0.0, 0.0, jb],
                tot_a: ta,
                tot_b: tb,
                dpi: jb / tb - ja / ta,
                g: gs,
                p,
                fdr: 1.0,
                call: false,
                dpi_null: None,
            });
        }
    }
    finish(&mut rows, o);
    rows
}

/// Attach `dpi_null` (the dpi of the control pair for the same unit) to `rows`.
pub fn attach_null(rows: &mut [Row], null: &[Row]) {
    let m: AHashMap<&str, f64> = null.iter().map(|r| (r.key.as_str(), r.dpi)).collect();
    for r in rows.iter_mut() {
        r.dpi_null = m.get(r.key.as_str()).copied();
    }
}

pub fn write_csv(rows: &[Row], path: &Path) -> Result<()> {
    let mut s = String::from("level,gene_id,gene,chrom,strand,unit,novel,chain,a_tx,a_txj,a_junc,b_tx,b_txj,b_junc,total_a,total_b,use_a,use_b,dpi,g,p,fdr,call,dpi_null\n");
    let mut ix: Vec<usize> = (0..rows.len()).collect();
    ix.sort_by(|&x, &y| (rows[x].level, rows[x].fdr).partial_cmp(&(rows[y].level, rows[y].fdr)).unwrap());
    for i in ix {
        let r = &rows[i];
        let ua = (r.a[0] + r.a[1] + r.a[2]) / r.tot_a;
        let ub = (r.b[0] + r.b[1] + r.b[2]) / r.tot_b;
        let _ = writeln!(
            s,
            "{},{},{},{},{},{},{},\"{}\",{:.2},{:.2},{:.0},{:.2},{:.2},{:.0},{:.1},{:.1},{:.4},{:.4},{:.4},{:.3},{:.3e},{:.3e},{},{},{}",
            r.level,
            r.gene_id,
            r.gene,
            r.chrom,
            r.strand,
            r.unit,
            r.novel,
            r.chain,
            r.a[0],
            r.a[1],
            r.a[2],
            r.b[0],
            r.b[1],
            r.b[2],
            r.tot_a,
            r.tot_b,
            ua,
            ub,
            r.dpi,
            r.g,
            r.p,
            r.fdr,
            r.call,
            r.dpi_null.map_or(String::new(), |x| format!("{:.4}", x)),
            robust(r)
        );
    }
    std::fs::write(path, s)?;
    Ok(())
}

pub fn summary(rows: &[Row]) -> String {
    let mut s = String::new();
    for level in ["isoform", "junction"] {
        let r: Vec<&Row> = rows.iter().filter(|r| r.level == level).collect();
        let c = r.iter().filter(|r| r.call).count();
        let nn = r.iter().filter(|r| r.call && r.novel).count();
        let nul: Vec<f64> = r.iter().filter_map(|r| r.dpi_null).map(f64::abs).collect();
        let rb = r.iter().filter(|r| robust(r)).count();
        let _ = write!(s, "{}: tested {}, called {} (novel {}), robust against the control pair {}", level, r.len(), c, nn, rb);
        if !nul.is_empty() {
            let mut v = nul.clone();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let frac = nul.iter().filter(|&&x| x >= 0.1).count() as f64 / nul.len() as f64;
            let _ = write!(s, "; control pair |dpi| median {:.3}, share >= 0.1: {:.1}% (n={})", v[v.len() / 2], 100.0 * frac, v.len());
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gtest_and_bh() {
        let (g0, p0) = g_test(50.0, 100.0, 50.0, 100.0);
        assert!(g0 < 1e-9 && p0 > 0.99);
        let (_, p1) = g_test(80.0, 100.0, 20.0, 100.0);
        assert!(p1 < 1e-10);
        let q = bh(&[0.01, 0.04, 0.03, 0.5]);
        assert!((q[0] - 0.04).abs() < 1e-12 && (q[3] - 0.5).abs() < 1e-12);
    }
}
