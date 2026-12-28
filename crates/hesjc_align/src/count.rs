//! Gene counts from the pair alignments (transcript quantification is the .sjc's: hesjc).
//!
//! - STAR `ReadsPerGene.out.tab` layout: unique pairs (NH = 1) whose aligned blocks overlap the
//!   merged exons of exactly one gene by >= 1 base; columns unstranded / read 1 on the gene strand /
//!   read 1 opposite. Multi-locus pairs -> N_multimapping; unmapped, too many loci and discordant
//!   pairs -> N_unmapped.
//! - Multi-locus pairs are grouped by the genes their loci touch (PREFIX.multi.tsv); with
//!   count_same, a multi-locus pair whose loci all touch exactly the same single gene is counted
//!   for that gene (off by default: STAR-compatible).

use crate::loci::Annot;
use anyhow::Result;
use std::io::Write;
use std::path::Path;

/// Aligned blocks of one reported locus of a pair (global (start, len)), and read 1's strand.
pub struct Hit {
    pub m1: Option<Vec<(u32, u32)>>,
    pub m2: Option<Vec<(u32, u32)>>,
    pub r1_minus: bool,
}

#[derive(Default)]
pub struct PairSum {
    /// reported loci (0: unmapped / too many / discordant)
    pub hits: Vec<Hit>,
    /// alignments (of all explanations) with more genome mismatches than their explanation allows
    pub viol: u32,
}

/// Gene assignment of one column.
#[derive(Clone, Copy)]
pub enum Assign {
    Gene(u32),
    NoFeature,
    Ambiguous,
}

pub struct PairQ {
    /// 0 unmapped, 1 multi, 2 unique, 3 multi counted for its single gene
    pub kind: u8,
    /// multi-locus pairs: genes touched by the loci, and whether every locus touches only that one gene
    pub mgenes: Option<(Vec<u32>, bool)>,
    pub genes: [Assign; 3],
}

#[derive(Default)]
pub struct QAgg {
    /// per gene and strand column (dense, the run total)
    pub genes: Vec<[u64; 3]>,
    /// (gene, column) of each assignment of a chunk: chunks stay sparse, so a 2048-pair chunk does
    /// not allocate, clear and fold a table of every gene (the collector merges ~25k chunks per sample)
    hits: Vec<(u32, u8)>,
    pub unmapped: u64,
    pub multi: u64,
    pub nofeat: [u64; 3],
    pub ambig: [u64; 3],
    /// genes of multi-locus pairs -> (pairs, pairs with all loci in that single gene)
    pub multi_groups: he_hash::AHashMap<Vec<u32>, (u64, u64)>,
}

impl QAgg {
    pub fn add(&mut self, q: PairQ) {
        if let Some((g, same)) = q.mgenes {
            let e = self.multi_groups.entry(g).or_default();
            e.0 += 1;
            e.1 += same as u64;
        }
        match q.kind {
            0 => self.unmapped += 1,
            1 => self.multi += 1,
            _ => {
                for (k, a) in q.genes.iter().enumerate() {
                    match *a {
                        Assign::Gene(g) => self.hits.push((g, k as u8)),
                        Assign::NoFeature => self.nofeat[k] += 1,
                        Assign::Ambiguous => self.ambig[k] += 1,
                    }
                }
            }
        }
    }
    pub fn merge(&mut self, ng: usize, o: QAgg) {
        if self.genes.is_empty() {
            self.genes = vec![[0; 3]; ng];
        }
        for (a, b) in self.genes.iter_mut().zip(&o.genes) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
        for (g, k) in o.hits {
            self.genes[g as usize][k as usize] += 1;
        }
        self.unmapped += o.unmapped;
        self.multi += o.multi;
        for k in 0..3 {
            self.nofeat[k] += o.nofeat[k];
            self.ambig[k] += o.ambig[k];
        }
        for (k, v) in o.multi_groups {
            let e = self.multi_groups.entry(k).or_default();
            e.0 += v.0;
            e.1 += v.1;
        }
    }
}

/// genes whose span overlaps any block of the hit
fn genes_near(an: &Annot, h: &Hit, out: &mut Vec<u32>) {
    out.clear();
    for m in [&h.m1, &h.m2].into_iter().flatten() {
        for &(g, l) in m {
            an.genes_overlapping(g, g + l, out);
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// Gene assignment of a pair; `count_same`: a multi-locus pair inside one single gene counts for it.
pub fn classify(an: &Annot, s: &PairSum, count_same: bool) -> PairQ {
    let mut kind = match s.hits.len() {
        0 => 0,
        1 => 2,
        _ => 1,
    };
    let mut per_hit: Vec<Vec<u32>> = vec![];
    let mut genes = [Assign::NoFeature; 3];
    let mut near = vec![];
    for (hi, h) in s.hits.iter().enumerate() {
        genes_near(an, h, &mut near);
        // genes whose merged exons overlap an aligned block
        let hit: Vec<u32> = near
            .iter()
            .copied()
            .filter(|&g| [&h.m1, &h.m2].into_iter().flatten().any(|m| m.iter().any(|&(b, l)| an.in_exon(g, b, b + l))))
            .collect();
        if hi == 0 {
            for (k, a) in genes.iter_mut().enumerate() {
                let v: Vec<u32> = hit
                    .iter()
                    .copied()
                    .filter(|&g| {
                        let plus = an.genes[g as usize].plus;
                        k == 0 || (k == 1 && plus != h.r1_minus) || (k == 2 && plus == h.r1_minus)
                    })
                    .collect();
                *a = match v.len() {
                    0 => Assign::NoFeature,
                    1 => Assign::Gene(v[0]),
                    _ => Assign::Ambiguous,
                };
            }
        }
        per_hit.push(hit);
    }
    let mut mgenes = None;
    if kind == 1 {
        let same = per_hit.iter().all(|h| h.len() == 1 && h[0] == per_hit[0][0]);
        let mut u: Vec<u32> = per_hit.concat();
        u.sort_unstable();
        u.dedup();
        if same && count_same {
            kind = 3;
        }
        mgenes = Some((u, same));
    }
    PairQ { kind, mgenes, genes }
}

/// PREFIX.ReadsPerGene.out.tab and PREFIX.multi.tsv
pub fn write(an: &Annot, q: &QAgg, out: &Path) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.with_extension("ReadsPerGene.out.tab"))?);
    writeln!(w, "N_unmapped\t{0}\t{0}\t{0}", q.unmapped)?;
    writeln!(w, "N_multimapping\t{0}\t{0}\t{0}", q.multi)?;
    writeln!(w, "N_noFeature\t{}\t{}\t{}", q.nofeat[0], q.nofeat[1], q.nofeat[2])?;
    writeln!(w, "N_ambiguous\t{}\t{}\t{}", q.ambig[0], q.ambig[1], q.ambig[2])?;
    for (g, gene) in an.genes.iter().enumerate() {
        let c = q.genes.get(g).copied().unwrap_or([0; 3]);
        writeln!(w, "{}\t{}\t{}\t{}", gene.id, c[0], c[1], c[2])?;
    }
    w.flush()?;
    let mut mv: Vec<(&Vec<u32>, &(u64, u64))> = q.multi_groups.iter().collect();
    mv.sort_by(|a, b| b.1.0.cmp(&a.1.0).then(a.0.cmp(b.0)));
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.with_extension("multi.tsv"))?);
    writeln!(w, "pairs\tsame_single_gene_pairs\tn_genes\tgenes\tgene_ids")?;
    for (gs, (n, same)) in mv {
        let names: Vec<&str> = gs.iter().map(|&g| an.genes[g as usize].name.as_str()).collect();
        let ids: Vec<&str> = gs.iter().map(|&g| an.genes[g as usize].id.as_str()).collect();
        writeln!(w, "{n}\t{same}\t{}\t{}\t{}", gs.len(), if names.is_empty() { ".".into() } else { names.join(",") }, if ids.is_empty() { ".".into() } else { ids.join(",") })?;
    }
    w.flush()?;
    Ok(())
}
