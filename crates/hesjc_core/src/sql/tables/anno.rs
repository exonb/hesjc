//! The views of the annotation: `genes`, `transcripts`, `exons`. A unit is one block of the `.jcdb`.
use super::{columns, over, strand};
use crate::indexer::jcdb::Gene;
use crate::query::Places;
use crate::sql::types::*;
use anyhow::{Context, Result};

/// The genes of block `u.r` a query can want, with the places on their chromosome
fn each<'s>(x: &Ctx<'_, 's>, u: Unit, mut f: impl FnMut(&Gene, &[&Places]) -> bool) -> Result<()> {
    let db = x.set.anno.as_ref().context("no annotation")?;
    let Some(at) = x.at(&db.chroms[db.blocks[u.r].chrom as usize]) else { return Ok(()) };
    for g in db.block(u.r)? {
        let (s, e) = g.span();
        if x.reaches(&at, s, e) && x.ids.as_ref().is_none_or(|ids| ids.contains(&g.id)) && !f(&g, &at) {
            break;
        }
    }
    Ok(())
}

/// text of a decoded gene; what the annotation does not give is empty
fn text(t: &str) -> Val<'static> {
    let t = t.trim_matches('"');
    if t.is_empty() || t == "NA" { Val::Null } else { Val::Text(t.into()) }
}

fn at(v: &[String], i: usize) -> Val<'static> {
    v.get(i).map_or(Val::Null, |t| text(t))
}

pub(super) mod genes {
    use super::*;

    columns! {
        GENE Text "gene" "gene name"
        GENE_ID Text "gene_id" "gene id"
        CHROM Text "chrom" "chromosome"
        START Int "start" "first base (0-based)"
        END Int "end" "end (exclusive)"
        STRAND Text "strand" "+ or -"
        BIOTYPE Text "biotype" "gene biotype"
        TRANSCRIPTS Int "transcripts" "number of transcripts"
        EXONS Int "exons" "number of different exons"
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) -> Result<()> {
        each(x, u, |g, _| {
            f.take(|c| match c {
                GENE => text(&g.name),
                GENE_ID => text(&g.id),
                CHROM => Val::Str(g.chrom.name()),
                START => Val::Int(g.span().0),
                END => Val::Int(g.span().1),
                STRAND => strand(g.strand),
                BIOTYPE => text(&g.biotype_name),
                TRANSCRIPTS => Val::Int(g.txs.len() as i64),
                EXONS => Val::Int(g.exons.len() as i64),
                _ => unreachable!("a column of the table"),
            })
        })
    }
}

pub(super) mod transcripts {
    use super::*;
    use crate::indexer::jcdb::gtf::txf;

    columns! {
        TRANSCRIPT Text "transcript" "transcript name"
        TRANSCRIPT_ID Text "transcript_id" "transcript id"
        GENE Text "gene" "gene name"
        GENE_ID Text "gene_id" "gene id"
        CHROM Text "chrom" "chromosome"
        START Int "start" "first base (0-based)"
        END Int "end" "end (exclusive)"
        STRAND Text "strand" "+ or -"
        BIOTYPE Text "biotype" "transcript biotype"
        EXONS Int "exons" "number of exons"
        LENGTH Int "length" "bases of the exons"
        CDS_START Int "cds_start" "first base of the coding sequence (empty: none)"
        CDS_END Int "cds_end" "its end (exclusive)"
        MAIN Int "main" "1: the main transcript of the gene (MANE, canonical, or the longest)"
        MANE Int "mane" "1: MANE"
        CANONICAL Int "canonical" "1: Ensembl canonical"
        BASIC Int "basic" "1: GENCODE basic"
        REFSEQ Int "refseq" "1: in the RefSeq annotation merged in"
        PREDICTED Int "predicted" "1: a predicted RefSeq model (XM / XR)"
        PROTEIN Text "protein_id" "protein id"
        CCDS Text "ccds" "CCDS id"
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) -> Result<()> {
        each(x, u, |g, places| {
            g.txs.iter().enumerate().filter(|(_, ex)| !ex.is_empty()).all(|(t, ex)| {
                let span = ex.iter().map(|&k| g.exons[k as usize]).fold((i64::MAX, 0), |m, e| (m.0.min(e.0), m.1.max(e.1)));
                let cds = g.tx_cds.get(t).copied().flatten();
                let tag = |m: u8| Val::Int((g.tx_flags.get(t).copied().unwrap_or(0) & m != 0) as i64);
                !over(places, span.0, span.1)
                    || f.take(|c| match c {
                        TRANSCRIPT => at(&g.tx_names, t),
                        TRANSCRIPT_ID => at(&g.tx_ids, t),
                        GENE => text(&g.name),
                        GENE_ID => text(&g.id),
                        CHROM => Val::Str(g.chrom.name()),
                        START => Val::Int(span.0),
                        END => Val::Int(span.1),
                        STRAND => strand(g.strand),
                        BIOTYPE => at(&g.tx_biotype_names, t),
                        EXONS => Val::Int(ex.len() as i64),
                        LENGTH => Val::Int(ex.iter().map(|&k| g.exons[k as usize]).map(|e| e.1 - e.0).sum()),
                        CDS_START => cds.map_or(Val::Null, |c| Val::Int(c.0)),
                        CDS_END => cds.map_or(Val::Null, |c| Val::Int(c.1)),
                        MAIN => Val::Int((g.main_tx == Some(t as u32)) as i64),
                        MANE => tag(txf::MANE),
                        CANONICAL => tag(txf::CANONICAL),
                        BASIC => tag(txf::BASIC),
                        REFSEQ => tag(txf::REFSEQ),
                        PREDICTED => tag(txf::PREDICTED),
                        PROTEIN => at(&g.tx_protein_ids, t),
                        CCDS => at(&g.tx_ccds, t),
                        _ => unreachable!("a column of the table"),
                    })
            })
        })
    }
}

pub(super) mod exons {
    use super::*;
    use crate::indexer::jcdb::gtf::exf;

    columns! {
        EXON_ID Text "exon_id" "exon id"
        GENE Text "gene" "gene name"
        GENE_ID Text "gene_id" "gene id"
        CHROM Text "chrom" "chromosome"
        START Int "start" "first base (0-based)"
        END Int "end" "end (exclusive)"
        STRAND Text "strand" "+ or -"
        LENGTH Int "length" "end - start"
        TRANSCRIPTS Int "transcripts" "transcripts of the gene with this exon"
        CODING Int "coding" "1: in a protein-coding transcript"
        CDS Int "cds" "1: overlaps the coding sequence of one"
        NMD Int "nmd" "1: in a transcript with nonsense-mediated decay"
        POISON Int "poison" "1: an internal exon of such transcripts that overlaps no coding exon"
        FIRST_LAST Int "terminal" "1: first or last exon of a transcript"
        INTERNAL Int "internal" "1: internal exon of a transcript"
    }

    pub(in crate::sql::tables) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) -> Result<()> {
        each(x, u, |g, places| {
            g.exons.iter().enumerate().all(|(i, &(s, e))| {
                let flag = |m: u16| Val::Int((g.exon_flags[i] & m != 0) as i64);
                !over(places, s, e)
                    || f.take(|c| match c {
                        EXON_ID => at(&g.exon_ids, i),
                        GENE => text(&g.name),
                        GENE_ID => text(&g.id),
                        CHROM => Val::Str(g.chrom.name()),
                        START => Val::Int(s),
                        END => Val::Int(e),
                        STRAND => strand(g.strand),
                        LENGTH => Val::Int(e - s),
                        TRANSCRIPTS => Val::Int(g.txs.iter().filter(|t| t.contains(&(i as u32))).count() as i64),
                        CODING => flag(exf::CODING),
                        CDS => flag(exf::IN_CDS),
                        NMD => flag(exf::NMD),
                        POISON => flag(exf::POISON),
                        FIRST_LAST => flag(exf::TERMINAL),
                        INTERNAL => flag(exf::INTERNAL),
                        _ => unreachable!("a column of the table"),
                    })
            })
        })
    }
}
