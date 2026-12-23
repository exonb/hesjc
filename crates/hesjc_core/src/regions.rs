//! `hesjc dev regions`: every gene cut into regions at the middle of its constitutive exons, from the splicing of a set of samples.
//! An exon is constitutive when the samples do not skip it: the reads of the junctions crossing its middle, against those plus the
//! mean of the reads joining it (junctions ending at its start or starting at its end), stay below `max_share` in all but `max_frac`
//! of the samples, with a median below `max_median`. Consecutive candidates with no common splice end between them (an end of a
//! junction read in at least `common_frac` of the samples) lie on one stretch: the first keeps the cut. A region runs from one cut
//! (or the gene's start) to the next (or its end); no exon is split by a splice read, every junction lies inside one region.
//!
//! Output (`he_bin` cache, section `regions`, schema 1): chromosome names; per gene its name, chromosome, strand, start, end and the
//! offset of its cuts; the cut positions.
use crate::gridcheck::{cuts, junction_reads};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::LibType;
use anyhow::Result;
use he_hash::{AHashMap, StrCol};
use std::path::Path;

pub struct Rule {
    pub max_share: f64,
    pub max_frac: f64,
    pub max_median: f64,
    pub common_frac: f64,
}

/// junction (js, je) with its reads per sample, on one chromosome and strand, sorted by js
type Jx = Vec<(i64, i64, Vec<f32>)>;

pub fn regions(db: &JcDb, paths: &[&Path], lib: Option<LibType>, rule: &Rule, out: &Path) -> Result<()> {
    let cut = cuts(db);
    let per: Vec<AHashMap<(u32, u8, i64, i64), f64>> = he_par::map(&paths, |p| -> Result<_> {
            let s = crate::indexer::sjc::open(p)?;
            let (a, d) = s.strand();
            let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
            Ok(junction_reads(db, &cut, None, &s, l))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let ns = per.len();
    let mut all: AHashMap<(u32, u8, i64, i64), Vec<f32>> = AHashMap::new();
    for (i, m) in per.iter().enumerate() {
        for (&k, &w) in m {
            all.entry(k).or_insert_with(|| vec![0.0; ns])[i] = w as f32;
        }
    }
    drop(per);
    let mut by: AHashMap<(u32, u8), Jx> = AHashMap::new();
    for ((c, sd, js, je), r) in all {
        by.entry((c, sd)).or_default().push((js, je, r));
    }
    for v in by.values_mut() {
        v.sort_by_key(|x| (x.0, x.1));
    }
    let min_common = (rule.common_frac * ns as f64).ceil().max(1.0) as usize;
    let empty: Jx = Vec::new();
    let res: Vec<Vec<i64>> = he_par::map_range(db.genes.len(), |g| {
            let gg = &db.genes[g];
            let (gs, ge) = gg.span();
            let jx = by.get(&(db.gene_cid(g as u32), gg.strand)).unwrap_or(&empty);
            let lo = jx.partition_point(|x| x.0 < gs);
            let hi = jx.partition_point(|x| x.0 < ge);
            let js: Vec<&(i64, i64, Vec<f32>)> = jx[lo..hi].iter().filter(|x| x.1 <= ge).collect();
            let mut ends: Vec<i64> = js
                .iter()
                .filter(|x| x.2.iter().filter(|&&r| r > 0.0).count() >= min_common)
                .flat_map(|x| [x.0, x.1])
                .collect();
            ends.sort_unstable();
            ends.dedup();
            let mut share = vec![0.0f64; ns];
            let mut cand: Vec<i64> = Vec::new();
            for &(s0, e0) in &gg.exons {
                let m = (s0 + e0) / 2;
                for (i, sh) in share.iter_mut().enumerate() {
                    let (mut span, mut incl) = (0.0f64, 0.0f64);
                    for x in &js {
                        let r = x.2[i] as f64;
                        if x.0 < m && m < x.1 {
                            span += r;
                        }
                        if x.1 == s0 || x.0 == e0 {
                            incl += r;
                        }
                    }
                    let t = span + 0.5 * incl;
                    *sh = if t > 0.0 { span / t } else { 0.0 };
                }
                let over = share.iter().filter(|&&s| s >= rule.max_share).count();
                share.sort_by(f64::total_cmp);
                let med = share[ns / 2];
                if (over as f64) < rule.max_frac * ns as f64 && med < rule.max_median {
                    cand.push(m);
                }
            }
            cand.sort_unstable();
            cand.dedup();
            let mut kept: Vec<i64> = Vec::new();
            for m in cand {
                if let Some(&p) = kept.last() {
                    let a = ends.partition_point(|&x| x <= p);
                    if a >= ends.len() || ends[a] >= m {
                        continue;
                    }
                }
                kept.push(m);
            }
            kept
        });
    let mut names = StrCol::new();
    let (mut chrom, mut strand, mut start, mut end, mut off, mut pos) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), vec![0u64], Vec::new());
    for (g, gg) in db.genes.iter().enumerate() {
        let (s, e) = gg.span();
        names.push(gg.name.trim_matches('"'));
        chrom.push(db.gene_cid(g as u32));
        strand.push(gg.strand);
        start.push(s);
        end.push(e);
        pos.extend_from_slice(&res[g]);
        off.push(pos.len() as u64);
    }
    let chroms: StrCol = db.chroms.iter().map(|s| s.as_str()).collect();
    let mut enc = he_bin::Enc::new();
    enc.strs(&chroms).strs(&names).u32s(&chrom).u8s(&strand).i64s(&start).i64s(&end).u64s(&off).i64s(&pos);
    if out.exists() {
        std::fs::remove_file(out)?;
    }
    let st = he_bin::Store::open(out)?;
    st.put1("regions", ns as u64, 1, enc)?;
    let cut_genes = res.iter().filter(|c| !c.is_empty()).count();
    eprintln!("{} samples, {} genes ({} with cuts), {} cuts, {} regions -> {}", ns, db.genes.len(), cut_genes, pos.len(), pos.len() + db.genes.len(), out.display());
    Ok(())
}
