//! The two inputs of `DEXSeqDataSetFromHTSeq`: the flattened annotation and one count file per sample.
use super::{Bins, DxCount};
use crate::indexer::jcdb::JcDb;
use anyhow::Result;
use he_rec::dest::{text, Dest, Head};
use crate::util::table::{Format, Writer};
use std::path::Path;

/// The transcripts of aggregate `a` with an exon over [s, e), as the flattened annotation lists them (`A+B`).
fn transcripts(db: &JcDb, bins: &Bins, a: usize, (s, e): (i64, i64)) -> String {
    let mut v: Vec<&str> = Vec::new();
    for &g in &bins.aggs[a].genes {
        let g = &db.genes[g as usize];
        let over = |tx: &[u32]| tx.iter().any(|&x| g.exons[x as usize].0 <= s && g.exons[x as usize].1 >= e);
        v.extend(g.txs.iter().zip(&g.tx_ids).filter(|(tx, _)| over(tx)).map(|(_, id)| id.as_str()));
    }
    v.sort_unstable();
    v.join("+")
}

/// `flattened.gff`: the aggregate genes and their exonic parts (`dexseq_prepare_annotation.py`).
pub fn write_gff(dest: &impl Dest, path: &Path, db: &JcDb, bins: &Bins) -> Result<()> {
    let cols = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"];
    let mut t = Writer::to_names(dest.table(path, text(Format::Tsv, Head::None))?, &cols)?;
    for (a, g) in bins.aggs.iter().enumerate() {
        let (chrom, strand, id) = (db.chroms[g.cid as usize].as_str(), g.strand() as char, bins.group_id(db, a));
        t.row(&((chrom, "hesjc", "aggregate_gene"), (g.s() + 1, g.e()), ('.', strand, '.'), format!("gene_id \"{id}\"")))?;
        for b in g.b0..g.b0 + g.nb {
            let (s, e) = (bins.bins[b].s(), bins.bins[b].e());
            let attr = format!("transcripts \"{}\"; exonic_part_number \"{:03}\"; gene_id \"{id}\"", transcripts(db, bins, a, (s, e)), b - g.b0 + 1);
            t.row(&((chrom, "hesjc", "exonic_part"), (s + 1, e), ('.', strand, '.'), attr))?;
        }
    }
    t.into_inner()?;
    Ok(())
}

/// `<sample>.txt`: `gene:part<TAB>fragments`, then the ambiguous fragments (DEXSeq skips the `_` lines).
pub fn write_counts(dest: &impl Dest, path: &Path, db: &JcDb, bins: &Bins, c: &DxCount, sample: usize) -> Result<()> {
    let mut t = Writer::to_names(dest.table(path, text(Format::Tsv, Head::None))?, &["part", "count"])?;
    for (a, g) in bins.aggs.iter().enumerate() {
        let id = bins.group_id(db, a);
        for b in g.b0..g.b0 + g.nb {
            t.row(&(format!("{id}:{:03}", b - g.b0 + 1), c.bins[sample][b] as u64))?;
        }
    }
    t.row(&("_ambiguous", c.ambiguous[sample]))?;
    t.into_inner()?;
    Ok(())
}

/// `flattened.gff` and `counts/<sample>.txt`.
pub fn export(dest: &impl Dest, dir: &Path, db: &JcDb, bins: &Bins, c: &DxCount, samples: &[String]) -> Result<()> {
    write_gff(dest, &dir.join("flattened.gff"), db, bins)?;
    for (s, name) in samples.iter().enumerate() {
        write_counts(dest, &dir.join("counts").join(format!("{name}.txt")), db, bins, c, s)?;
    }
    Ok(())
}
