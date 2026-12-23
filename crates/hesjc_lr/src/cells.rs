//! Long reads per cell / spot: genes and isoform units of a barcoded `.lsjc`, as 10x matrices. The noise filter and the placing of
//! the chains are those of the whole sample (one cell has too few reads to judge a junction); each cell's molecules then follow the
//! chains they are of; reads where the scan had no UMIs.
use crate::annot::Annot;
use crate::assign::{Assignment, UKey};
use crate::count::{genes_of, At, CountOpts};
use crate::filter::Filtered;
use crate::reads::Reads;
use anyhow::{Context, Result};
use he_h5::tenx::Matrix;
use he_hash::AHashMap;

/// A matrix from (barcode id, feature, count) entries, features named (id, name).
fn matrix(barcodes: Vec<String>, feat: Vec<(String, String)>, kind: &str, mut v: Vec<(u32, u32, f64)>) -> Matrix {
    v.sort_unstable_by_key(|e| (e.0, e.1));
    let mut m = Matrix { indptr: vec![0; barcodes.len() + 1], feature_type: vec![kind.into(); feat.len()], barcodes, ..Default::default() };
    (m.feature_id, m.feature_name) = feat.into_iter().unzip();
    let mut last = None;
    for (b, f, x) in v {
        if last == Some((b, f)) {
            *m.data.last_mut().unwrap() += x;
        } else {
            m.indices.push(f);
            m.data.push(x);
            m.indptr[b as usize] += 1;
            last = Some((b, f));
        }
    }
    (1..m.indptr.len()).for_each(|i| m.indptr[i] += m.indptr[i - 1]);
    m
}

/// (genes, isoform units) x barcodes of a barcoded file. A molecule of a partial chain goes whole to one of the
/// units the chain is shared by, in the proportions of the shares over the cells.
pub fn matrices(l: &Reads, an: &Annot, f: &Filtered, a: &Assignment, o: &CountOpts) -> Result<(Matrix, Matrix)> {
    let bc: Vec<String> = l.bc.as_ref().context("not a barcoded .lsjc")?.barcodes.strings().iter().map(str::to_string).collect();
    let (gc, gr) = genes_of(l, an, o);
    let mut g: Vec<(u32, u32, f64)> = Vec::new();
    let mut put = |b: u32, at: At, n: f64| {
        if let (true, At::Gene(x)) = (b > 0, at) {
            g.push((b, x, n));
        }
    };
    gc.iter().enumerate().for_each(|(i, &at)| put(l.chains[i].key.bc, at, l.chains[i].n as f64));
    gr.iter().enumerate().for_each(|(i, &at)| put(l.spans[i].0.bc, at, l.spans[i].1 as f64));

    let mut keys: Vec<&UKey> = a.units.keys().collect();
    keys.sort_unstable();
    let ix: AHashMap<&UKey, u32> = keys.iter().enumerate().map(|(i, k)| (*k, i as u32)).collect();
    let mut t: Vec<(u32, u32, f64)> = Vec::new();
    // molecules of every kept chain so far: the golden-ratio sequence spreads them evenly over the shares
    let mut seen = vec![0u32; f.chains.len()];
    for (i, x) in l.chains.iter().enumerate().filter(|x| x.1.key.bc > 0) {
        let Some(c) = f.of[i].map(|c| c as usize) else { continue };
        match a.placed[c].as_slice() {
            [] => {}
            [(u, _)] => t.push((x.key.bc, ix[u], x.n as f64)),
            v => {
                for _ in 0..x.n {
                    let mut at = (seen[c] as f64 * 0.618_033_988_749_894_9 + 0.5).fract();
                    seen[c] += 1;
                    let u = v.iter().find(|(_, w)| {
                        at -= w;
                        at < 0.0
                    });
                    t.push((x.key.bc, ix[&u.unwrap_or(&v[v.len() - 1]).0], 1.0));
                }
            }
        }
    }
    let units = keys
        .iter()
        .map(|k| {
            let (ge, u) = (&an.genes[k.0 as usize], &a.units[*k]);
            let id = if u.annot { u.tx.clone() } else { crate::assign::novel_id(an, k) };
            (id.clone(), format!("{}:{}", ge.name, id))
        })
        .collect();
    let genes = an.genes.iter().map(|g| (g.id.clone(), g.name.clone())).collect();
    Ok((matrix(bc.clone(), genes, "Gene Expression", g), matrix(bc, units, "Gene Expression", t)))
}
