//! The tables: for each its columns and one function that passes the records of a unit to the fold.
mod alleles;
mod anno;
mod patterns;
mod samples;

use super::types::*;
use crate::indexer::sjc::{Rec, Tab};
use crate::query::Places;
use anyhow::{bail, Result};

/// `ID Kind "name" "what it holds"` per column: `COLS`, and `ID` as its index there
macro_rules! columns {
    ($($id:ident $kind:ident $name:literal $doc:literal)*) => {
        #[allow(non_camel_case_types, clippy::upper_case_acronyms)]
        enum Ix { $($id),* }
        $(const $id: usize = Ix::$id as usize;)*
        pub(in crate::sql) const COLS: &[crate::sql::types::Col] = &[$(crate::sql::types::Col { name: $name, kind: crate::sql::types::Kind::$kind, doc: $doc }),*];
    };
}
use columns;

pub static VIEWS: [View; 8] = [
    View { table: Table::Samples, name: "samples", doc: "a row per file, from its header", cols: samples::COLS },
    View {
        table: Table::Junctions,
        name: "junctions",
        doc: "a row per sample and junction: the fragments with this intron, unique primary alignments (the read rule of `hesjc query`). A region or gene keeps the introns that overlap it, those that skip over it included",
        cols: patterns::junctions::COLS,
    },
    View {
        table: Table::Reads,
        name: "reads",
        doc: "a row per sample and stored read pattern: fragments (a merged mate pair once), nothing filtered; multi = 0 AND secondary = 0 AND supplementary = 0 gives the reads that junctions and depth count. A region or gene keeps the reads whose span, introns included, overlaps it",
        cols: patterns::reads::COLS,
    },
    View {
        table: Table::Depth,
        name: "depth",
        doc: "a row per sample and run of equal depth, depth 0 left out: fragments, unique primary alignments (the read rule of `hesjc query`). Runs are clipped to the region or gene; the mean depth of a region is sum(bases) over its length",
        cols: patterns::depth::COLS,
    },
    View { table: Table::Alleles, name: "alleles", doc: "a row per sample and position with non-reference bases (files scanned with a reference)", cols: alleles::COLS },
    View { table: Table::Genes, name: "genes", doc: "the genes of --jcdb. Here and in the next two tables gene = '...' means the gene itself, not what overlaps it", cols: anno::genes::COLS },
    View { table: Table::Transcripts, name: "transcripts", doc: "the transcripts of --jcdb", cols: anno::transcripts::COLS },
    View { table: Table::Exons, name: "exons", doc: "the exons of --jcdb: each once per gene, whatever its transcripts", cols: anno::exons::COLS },
];

/// The units of the table that can hold a row, in the order of the rows. `samples`: those asked for; `keep`: the chromosomes.
pub(super) fn units(x: &Ctx, samples: &[usize], keep: &dyn Fn(&str) -> bool, notes: &mut Vec<String>) -> Result<Vec<Unit>> {
    let open = |c: &str| keep(c) && x.at(c).is_some();
    Ok(match x.q.view.table {
        Table::Samples => samples.iter().map(|&s| Unit { s, r: 0 }).collect(),
        Table::Genes | Table::Transcripts | Table::Exons => {
            let Some(db) = &x.set.anno else { bail!("no annotation") };
            let on: Vec<bool> = db.chroms.iter().map(|c| open(c)).collect();
            (0..db.blocks.len())
                .filter(|&k| {
                    let b = &db.blocks[k];
                    on[b.chrom as usize] && x.reaches(&x.at(&db.chroms[b.chrom as usize]).unwrap_or_default(), b.start as i64, b.end as i64)
                })
                .map(|r| Unit { s: 0, r })
                .collect()
        }
        t => {
            let mut have = samples.to_vec();
            if t == Table::Alleles {
                have.retain(|&s| x.set.samples[s].sjc.alleles.is_some());
                let without: Vec<&str> = samples.iter().filter(|s| !have.contains(s)).map(|&s| x.set.samples[s].name.as_str()).collect();
                if have.is_empty() && !without.is_empty() {
                    bail!("no file has an allele table (scan with a reference to have one)");
                }
                if !without.is_empty() {
                    notes.push(format!("without an allele table: {}", without.join(", ")));
                }
            }
            have.into_iter().flat_map(|s| x.set.samples[s].sjc.refs.iter().enumerate().filter(|(_, c)| open(&c.0)).map(move |(r, _)| Unit { s, r })).collect()
        }
    })
}

/// Pass the records of `u` to `f`, in their order.
pub(super) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) -> Result<()> {
    match x.q.view.table {
        Table::Samples => samples::scan(x, u, f),
        Table::Junctions => patterns::junctions::scan(x, u, f),
        Table::Reads => patterns::reads::scan(x, u, f),
        Table::Depth => patterns::depth::scan(x, u, f),
        Table::Alleles => alleles::scan(x, u, f),
        Table::Genes => return anno::genes::scan(x, u, f),
        Table::Transcripts => return anno::transcripts::scan(x, u, f),
        Table::Exons => return anno::exons::scan(x, u, f),
    }
    Ok(())
}

/// The records of the blocks of reference `r` that can matter, as long as they are wanted
fn records<'a, K: Rec>(x: &'a Ctx, t: &'a Tab<K>, r: usize, at: &'a [&'a Places], want: Want<'a>) -> impl Iterator<Item = (K, u32)> + 'a {
    let b = t.blocks();
    let (a, z) = (b.partition_point(|k| (k.ref_id as usize) < r), b.partition_point(|k| k.ref_id as usize <= r));
    t.iter_blocks((a..z).filter(move |&k| x.reaches(at, b[k].lo, b[k].hi)).take_while(move |_| !want.enough()))
}

fn over(at: &[&Places], s: i64, e: i64) -> bool {
    at.iter().all(|p| p.over(s, e).next().is_some())
}

fn strand(c: u8) -> Val<'static> {
    Val::Str(match c {
        b'+' => "+",
        b'-' => "-",
        _ => ".",
    })
}
