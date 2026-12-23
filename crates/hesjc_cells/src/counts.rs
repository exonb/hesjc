//! The joined count matrix: from one matrix per sample, and a choice of its cells.

use crate::types::Counts;
use he_h5::tenx::Matrix;
use std::collections::{HashMap, HashSet};

impl Counts {
    pub fn n_cells(&self) -> usize {
        self.cells.len()
    }

    pub fn n_genes(&self) -> usize {
        self.genes.len()
    }

    /// genes (ascending) and values of cell i
    pub fn row(&self, i: usize) -> (&[u32], &[f32]) {
        let (a, b) = (self.indptr[i], self.indptr[i + 1]);
        (&self.idx[a..b], &self.val[a..b])
    }

    /// detected genes of cell i
    pub fn detected(&self, i: usize) -> usize {
        self.indptr[i + 1] - self.indptr[i]
    }

    /// The samples (name, matrix) as one matrix; the cells listed in `keep` (NAME:BARCODE), or all. Genes follow the first sample,
    /// then the genes each later sample adds.
    pub fn of(samples: Vec<(String, Matrix)>, keep: Option<&HashSet<String>>) -> Counts {
        let mut c = Counts { indptr: vec![0], ..Default::default() };
        let mut gid: HashMap<String, u32> = HashMap::new();
        for (b, (name, m)) in samples.into_iter().enumerate() {
            let Matrix { barcodes, feature_id, feature_name, feature_type, indptr, indices, data } = m;
            // feature row -> gene (u32::MAX: not gene expression)
            let mut fmap = vec![u32::MAX; feature_id.len()];
            for (f, (id, gname)) in feature_id.into_iter().zip(feature_name).enumerate() {
                if feature_type[f] != "Gene Expression" {
                    continue;
                }
                let g = *gid.entry(id).or_insert_with_key(|id| {
                    c.genes.push(gname);
                    c.gene_ids.push(id.clone());
                    c.gene_in.push(0);
                    (c.genes.len() - 1) as u32
                });
                c.gene_in[g as usize] += 1;
                fmap[f] = g;
            }
            let mut kept: Vec<usize> = Vec::with_capacity(barcodes.len());
            for (j, bc) in barcodes.iter().enumerate() {
                let id = format!("{name}:{bc}");
                if keep.is_none_or(|k| k.contains(&id)) {
                    kept.push(j);
                    c.cells.push(id);
                }
            }
            c.batch.resize(c.cells.len(), b);
            c.samples.push(name);
            // cells in blocks: entries (sorted by gene), entries per cell, library size per cell
            type Block = (Vec<u32>, Vec<f32>, Vec<usize>, Vec<f64>);
            let blocks: Vec<Block> = he_par::map(&kept.chunks(512).collect::<Vec<_>>(), |js| {
                let cap = js.iter().map(|&j| indptr[j + 1] - indptr[j]).sum();
                let mut o: Block = (Vec::with_capacity(cap), Vec::with_capacity(cap), Vec::with_capacity(js.len()), Vec::with_capacity(js.len()));
                let mut row: Vec<(u32, f32)> = Vec::new();
                for &j in *js {
                    row.clear();
                    for k in indptr[j]..indptr[j + 1] {
                        let g = fmap[indices[k] as usize];
                        if g != u32::MAX && data[k] != 0.0 {
                            row.push((g, data[k] as f32));
                        }
                    }
                    if row.windows(2).any(|w| w[0].0 >= w[1].0) {
                        row.sort_by_key(|x| x.0);
                    }
                    o.2.push(row.len());
                    o.3.push(row.iter().map(|x| x.1 as f64).sum());
                    o.0.extend(row.iter().map(|x| x.0));
                    o.1.extend(row.iter().map(|x| x.1));
                }
                o
            });
            drop((indices, data));
            let nnz: usize = blocks.iter().map(|b| b.0.len()).sum();
            c.idx.reserve(nnz);
            c.val.reserve(nnz);
            for (ix, vx, len, lib) in blocks {
                c.idx.extend_from_slice(&ix);
                c.val.extend_from_slice(&vx);
                for l in len {
                    c.indptr.push(c.indptr[c.indptr.len() - 1] + l);
                }
                c.lib.extend(lib);
            }
        }
        c
    }

    /// The given cells (rows), same genes and samples.
    pub fn subset(&self, rows: &[usize]) -> Counts {
        let nnz = rows.iter().map(|&i| self.detected(i)).sum();
        let mut c = Counts {
            genes: self.genes.clone(),
            gene_ids: self.gene_ids.clone(),
            gene_in: self.gene_in.clone(),
            cells: rows.iter().map(|&i| self.cells[i].clone()).collect(),
            batch: rows.iter().map(|&i| self.batch[i]).collect(),
            samples: self.samples.clone(),
            lib: rows.iter().map(|&i| self.lib[i]).collect(),
            indptr: Vec::with_capacity(rows.len() + 1),
            idx: Vec::with_capacity(nnz),
            val: Vec::with_capacity(nnz),
        };
        c.indptr.push(0);
        for &i in rows {
            let (ix, vx) = self.row(i);
            c.idx.extend_from_slice(ix);
            c.val.extend_from_slice(vx);
            c.indptr.push(c.idx.len());
        }
        c
    }
}
