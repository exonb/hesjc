//! The allele tables of several samples as one matrix of candidate variant sites (`hesjc genotype`). A position is a candidate when
//! at least one sample shows it with depth >= `min_depth` and a non-reference share >= `min_share`; the alt base is the one most
//! samples carry there. A sample without the position in its allele table had fewer than `min_alt` non-reference bases: its depth
//! is taken from its read tables (the usable reads covering the position: mates of unmerged pairs and merged fragments, NH = 1,
//! primary), with alt 0. That depth ignores the base-quality and block-end rules of the allele counts: a little higher.
use super::Site;
use super::{flags, Sjc};
use anyhow::{anyhow, Result};
use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;

/// one cell: (alt bases, depth, the depth comes from the read tables)
pub type Cell = (u32, u32, bool);

pub struct Matrix {
    pub samples: Vec<String>,
    pub refs: Vec<(String, u32)>,
    /// (reference, 0-based position, reference base, alt base), bases 0..3 = A C G T
    pub sites: Vec<(u32, u32, u8, u8)>,
    /// cells[site][sample]
    pub cells: Vec<Vec<Cell>>,
}

/// depth of the usable reads of `s` at the sorted positions `pos` of each reference (`pos[ref]`)
fn table_depth(s: &Sjc, pos: &BTreeMap<u32, Vec<u32>>) -> Vec<Vec<u32>> {
    let mut d: Vec<Vec<u32>> = s.refs.iter().enumerate().map(|(r, _)| vec![0; pos.get(&(r as u32)).map_or(0, |v| v.len())]).collect();
    let bad = flags::MULTI | flags::SECONDARY | flags::SUPPL;
    let mut add = |r: u32, blocks: &[(i64, i64)], c: u32| {
        let Some(p) = pos.get(&r) else { return };
        for &(a, b) in blocks {
            let i = p.partition_point(|&x| (x as i64) < a);
            let mut k = i;
            while k < p.len() && (p[k] as i64) < b {
                d[r as usize][k] += c;
                k += 1;
            }
        }
    };
    for (merged_table, sp, ex) in [(false, &s.splice, &s.exon), (true, &s.fsplice, &s.fexon)] {
        for (k, c) in sp.iter() {
            if k.flags & bad == 0 && (merged_table || k.flags & flags::MERGED == 0) {
                add(k.ref_id, &k.blocks(), c);
            }
        }
        for (k, c) in ex.iter() {
            if k.flags & bad == 0 && (merged_table || k.flags & flags::MERGED == 0) {
                add(k.ref_id, &[(k.start0 as i64, k.start0 as i64 + k.alen as i64)], c);
            }
        }
    }
    d
}

pub fn matrix(paths: &[&Path], min_depth: u32, min_share: f64) -> Result<Matrix> {
    let samples: Vec<(Sjc, Vec<Site>)> = he_par::map(&paths, |p| -> Result<(Sjc, Vec<Site>)> {
            let s = super::open(p)?;
            let a = s.alleles.as_ref().ok_or_else(|| anyhow!("{}: no allele table (scan with snp_fasta)", p.display()))?.1.iter().map(|x| x.0).collect();
            Ok((s, a))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let refs = samples[0].0.refs.clone();
    if samples.iter().any(|(s, _)| s.refs != refs) {
        return Err(anyhow!("the samples were aligned to different references"));
    }
    // candidates and, per candidate, the alt base votes
    let mut cand: BTreeMap<(u32, u32), (u8, [u32; 4])> = BTreeMap::new();
    for (_, a) in &samples {
        for x in a {
            let d = x.depth();
            if d >= min_depth && x.alt() as f64 >= min_share * d as f64 {
                let top = (0..4u8).filter(|&b| b != x.refb).max_by_key(|&b| x.n[b as usize]).unwrap_or(0);
                cand.entry((x.ref_id, x.pos)).or_insert((x.refb, [0; 4])).1[top as usize] += 1;
            }
        }
    }
    let sites: Vec<(u32, u32, u8, u8)> =
        cand.iter().map(|(&(r, p), &(rb, v))| (r, p, rb, (0..4u8).filter(|&b| b != rb).max_by_key(|&b| v[b as usize]).unwrap_or(0))).collect();
    let mut pos: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(r, p, _, _) in &sites {
        pos.entry(r).or_default().push(p);
    }
    let cols: Vec<Vec<Cell>> = he_par::map(&samples, |(s, a)| {
            let mut have: he_hash::AHashMap<(u32, u32), [u32; 4]> = Default::default();
            for x in a {
                have.insert((x.ref_id, x.pos), x.n);
            }
            let td = table_depth(s, &pos);
            let mut idx: BTreeMap<u32, usize> = BTreeMap::new();
            sites
                .iter()
                .map(|&(r, p, _, alt)| {
                    let k = idx.entry(r).or_insert(0);
                    let tdv = td[r as usize][*k];
                    *k += 1;
                    match have.get(&(r, p)) {
                        Some(n) => (n[alt as usize], n.iter().sum(), false),
                        None => (0, tdv, true),
                    }
                })
                .collect()
        });
    let cells: Vec<Vec<Cell>> = (0..sites.len()).map(|i| cols.iter().map(|c| c[i]).collect()).collect();
    Ok(Matrix { samples: samples.iter().map(|(s, _)| s.sample.clone()).collect(), refs, sites, cells })
}

impl Matrix {
    /// TSV: chrom, pos (1-based), ref, alt, then per sample `alt/depth` (`alt/depth*`: depth from the read tables)
    pub fn write(&self, w: &mut impl Write) -> Result<()> {
        const B: &[u8; 4] = b"ACGT";
        write!(w, "chrom\tpos\tref\talt")?;
        for s in &self.samples {
            write!(w, "\t{s}")?;
        }
        writeln!(w)?;
        for (i, &(r, p, rb, alt)) in self.sites.iter().enumerate() {
            write!(w, "{}\t{}\t{}\t{}", self.refs[r as usize].0, p + 1, B[rb as usize] as char, B[alt as usize] as char)?;
            for &(a, d, t) in &self.cells[i] {
                write!(w, "\t{a}/{d}{}", if t { "*" } else { "" })?;
            }
            writeln!(w)?;
        }
        Ok(())
    }
}
