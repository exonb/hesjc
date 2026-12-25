//! Single-cell / spatial inputs (the `sc:` section of a project file): the barcode table, the `.ssjc` scans and their options, read by
//! hesjc (`hesjc dev reach`: the 3' reach of tag data) and by programs that compare cell types.
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{self, CellMap, Ssjc};
use crate::proj::{Design, Inputs};
use anyhow::{bail, Context, Result};
use he_template::{f, Field};
use std::fs;
use std::path::Path;

/// the 3' reach of a run (read by downstream packages next to the tables)
pub const REACH_FILE: &str = "sc_reach.yml";

/// `sc:` block of the project file.
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct ScSection {
    /// barcode table: `barcode,celltype` or `barcode,sample,celltype` (csv / tsv). Required.
    pub cells: Option<String>,
    /// folder of the `<sample>.ssjc` files. Default: the `.sjc` folder
    pub ssjc_dir: Option<String>,
    /// BAM tag of the cell barcode (default CB)
    pub barcode_tag: Option<String>,
    /// BAM tag of the UMI (default UB; empty = none)
    pub umi_tag: Option<String>,
    /// a molecule read several times counts once (default true when a UMI tag is set)
    pub umi_dedup: Option<bool>,
    /// a pseudobulk sample needs this many alignments to take part (default 20000)
    pub min_reads: Option<u64>,
    /// a pseudobulk sample needs this many cells (with alignments) to take part (default 1)
    pub min_cells: Option<usize>,
    /// samples per group a cell type needs for a contrast (default 2)
    pub min_samples: Option<usize>,
    /// only these cell types (default: all in the table)
    pub celltypes: Option<Vec<String>>,
    /// cell types against each other within the samples, `<A>_v_<B>`: the samples that have both, paired by sample
    pub compare: Option<Vec<String>>,
    /// random pools per sample x cell type: the cells of one cell type of one sample are shuffled (`pool_seed`) and dealt into this many
    /// equal pools; every pool is a pseudo-replicate sample `<sample>_<celltype>_p<k>` (default 1 = the whole pseudobulk). Pools of one
    /// animal are not independent: they enlarge the sample size of the test, not the number of animals
    pub pools: Option<usize>,
    /// seed of the pool assignment (default 1)
    pub pool_seed: Option<u64>,
    /// also write the per-cell junction counts of every sample (`cells/<sample>.junctions.tsv.gz`)
    pub cell_matrix: Option<bool>,
}

/// Cell type names become part of sample and folder names.
pub fn safe(s: &str) -> String {
    s.chars().map(|c| if c.is_ascii_alphanumeric() || c == '.' || c == '-' { c } else { '_' }).collect()
}

/// The two cell types of every `compare:` entry (names made safe), each of them in the table.
pub fn pairs(sc: &ScSection, cm: &CellMap) -> Result<Vec<(String, String)>> {
    let has = |t: &str| cm.rows.iter().any(|r| r.2 == t);
    sc.compare
        .iter()
        .flatten()
        .map(|x| {
            let (a, b) = x.split_once("_v_").map(|(a, b)| (safe(a.trim()), safe(b.trim()))).with_context(|| format!("sc: compare: '{x}' is not <A>_v_<B>"))?;
            if a == b {
                bail!("sc: compare: '{x}' names one cell type twice");
            }
            if let Some(t) = [&a, &b].into_iter().find(|t| !has(t)) {
                bail!("sc: compare: '{x}': no cell type '{t}' in the barcode table (or not in celltypes:)");
            }
            Ok((a, b))
        })
        .collect()
}

/// The barcode table of the `sc:` section (cell type names made safe, restricted to `celltypes`).
pub fn cells(inp: &Inputs, sc: &ScSection) -> Result<CellMap> {
    let cells = sc.cells.as_ref().map(|c| inp.path(c)).context("sc: set `sc: {cells: <barcode table>}` in the project file")?;
    let mut cm = CellMap::read(&cells)?;
    for r in cm.rows.iter_mut() {
        r.2 = safe(&r.2);
    }
    if let Some(keep) = &sc.celltypes {
        let keep: Vec<String> = keep.iter().map(|x| safe(x)).collect();
        cm.rows.retain(|r| keep.contains(&r.2));
    }
    Ok(cm)
}

/// The 3' reach of the samples of a finished single-cell run from their stored `.ssjc` (never rescanned): `sc_reach.yml` / `sc_reach.csv`
/// in `out`, `sc_reach.yml` copied into every `celltypes/<ct>/` (a package of the folder carries it). Returns the reach in bases.
pub fn reach(db: &JcDb, design: &Design, cm: &CellMap, ssjc_dir: &Path, out: &Path, threads: usize, build: &str, log: &dyn Fn(&str)) -> Result<u32> {
    if !out.is_dir() {
        bail!("reach: {} is not a finished sc run", out.display());
    }
    let rmodel = crate::reach::Model::new(db);
    log(&format!("reach: {} simple genes", rmodel.genes()));
    // samples read in parallel (each .ssjc is large: at most 4 at a time)
    let mut per: Vec<Result<(String, crate::reach::Acc)>> = Vec::new();
    for b in design.samples.chunks(4.min(threads.max(1))) {
        per.extend(he_par::map(b, |s| -> Result<(String, crate::reach::Acc)> {
            let path = sjc::ssjc_path(ssjc_dir, s);
            let ss = crate::indexer::sjc::read(&path).and_then(|s| Ssjc::of(s, &path)).with_context(|| format!("reach: read {}", path.display()))?;
            let (_, group_of, _) = cm.groups_for(&ss);
            let mut a = crate::reach::Acc::new(&rmodel);
            a.scan(&rmodel, db, &ss.0, &group_of);
            Ok((s.clone(), a))
        }));
    }
    let per: Vec<(String, crate::reach::Acc)> = per.into_iter().collect::<Result<_>>()?;
    for (s, a) in &per {
        log(&format!("reach: {} {} reads on the genes", s, a.reads));
    }
    let rv = crate::reach::write(out, &rmodel, &per, build)?;
    log(&format!("reach: 3' reach {} bases -> {}", rv, out.join(REACH_FILE).display()));
    let mut cts: Vec<_> = fs::read_dir(out.join("celltypes")).map(|r| r.flatten().filter(|e| e.path().is_dir()).map(|e| e.path()).collect()).unwrap_or_default();
    cts.sort_unstable();
    for d in cts {
        fs::copy(out.join(REACH_FILE), d.join(REACH_FILE))?;
    }
    Ok(rv)
}

/// The `sc:` section.
pub static SC: &[Field] = &[
    f("cells", "cells.csv", true, "barcode table: barcode,celltype or barcode,sample,celltype (csv / tsv); a missing 10x suffix -1 is tolerated. Required"),
    f("ssjc_dir", "ssjc", false, "folder of the <sample>.ssjc files (barcode scan of the BAMs). Default: the .sjc folder. A sample without a BAM file is read from its .ssjc as it is"),
    f("barcode_tag", "CB", false, "BAM tag with the cell / spot barcode"),
    f("umi_tag", "UB", false, "BAM tag with the UMI (empty = none)"),
    f("umi_dedup", "true", false, "a molecule read several times (same barcode, UMI, alignment) counts once"),
    f("min_reads", "20000", false, "a pseudobulk sample (sample x cell type) needs this many alignments to take part"),
    f("min_cells", "1", false, "a pseudobulk sample needs this many cells to take part"),
    f("min_samples", "2", false, "samples per group a cell type needs for a contrast (compare: samples that have both cell types, at least 2)"),
    f("compare", "[FB_a_v_FB_b]", false, "cell types against each other, <A>_v_<B>, in celltypes/<A>_v_<B>/: the samples that have both, of every group. The contrast takes them as two groups; the design-model test `paired` (~ donor + type) compares them within each sample, so differences between the samples (age, treatment, library) drop out"),
    f("pools", "1", false, "random pools per sample x cell type: the cells are shuffled and dealt into this many equal pools, each a pseudo-replicate sample <sample>_<celltype>_p<k> (1 = the whole pseudobulk). Pools of one animal are not independent: they enlarge the sample size of the test, not the number of animals"),
    f("pool_seed", "1", false, "seed of the pool assignment"),
    f("celltypes", "[CM, FB]", false, "only these cell types. Default: all in the barcode table"),
    f("cell_matrix", "false", false, "also write the per-cell junction counts (cells/<sample>.junctions.tsv.gz, with the cell type of every barcode)"),
];
