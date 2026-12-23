//! Filesystem/FASTA boundary for the pure poison stages. [P-6..P-8]
use super::consequence::{insertion__consequence, revcomp, Consequence};
use super::{Catalogue, Measurement, PoisonParams};
use hesjc_core::proj::Design;
use hesjc_core::indexer::jcdb::fasta::Fasta;
use hesjc_core::indexer::jcdb::{Gene, JcDb};
use hesjc_core::util::table::{Fix, Format, Na, Num, Writer};
use anyhow::Result;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

struct TranscriptSequence {
    seq: Vec<u8>,
    cds: Option<(usize, usize)>,
    /// genomic intron -> mature reference transcript insertion offset
    introns: BTreeMap<(i64, i64), usize>,
    last_junction: usize,
}

fn load_transcript(g: &Gene, ti: usize, fasta: &Fasta) -> Option<TranscriptSequence> {
    let mut exons: Vec<_> = g.txs[ti].iter().map(|&i| g.exons[i as usize]).collect();
    if g.strand == b'-' { exons.reverse(); }
    let mut seq = Vec::new();
    let mut introns = BTreeMap::new();
    let mut starts = Vec::new();
    for (i, &(s,e)) in exons.iter().enumerate() {
        starts.push(seq.len());
        let v=fasta.fetch(&g.chrom,s,e)?;
        if v.len() != (e-s) as usize { return None; }
        if g.strand == b'-' { seq.extend(revcomp(&v)); } else { seq.extend(v); }
        if let Some(&(ns,ne)) = exons.get(i+1) {
            let key=if g.strand==b'-' {(ne,s)} else {(e,ns)};
            introns.insert(key,seq.len());
        }
    }
    let offset = |pos: i64| -> Option<usize> {
        exons.iter().zip(&starts).find_map(|(&(s,e),&o)| {
            (s<=pos && pos<e).then(|| o+if g.strand==b'-' {(e-1-pos) as usize} else {(pos-s) as usize})
        })
    };
    let cds = g.tx_cds.get(ti).copied().flatten().and_then(|(s,e)| {
        let (a,b)=if g.strand==b'-' {(e-1,s)} else {(s,e-1)};
        Some((offset(a)?,offset(b)?+1))
    });
    let last_junction=introns.values().copied().max().unwrap_or(0);
    Some(TranscriptSequence {seq,cds,introns,last_junction})
}

/// Load only sequences for compatible paths; no sequence is required to quantify PSI.
pub fn load_consequences(db: &JcDb, cat: &Catalogue, fasta: Option<&Fasta>, p: &PoisonParams)
    -> Vec<Vec<(usize,Consequence)>> {
    let mut txs=BTreeMap::new();
    let mut inserted=BTreeMap::new();
    cat.contexts.iter().map(|ctx| {
        let e=&cat.exons[ctx.candidate]; let g=&db.genes[e.gene];
        ctx.coding_paths.iter().map(|&ti| {
            let mut c=Consequence {status:"no_fasta",stop:None,distance:None,frameshift:(e.end-e.start)%3!=0};
            if let Some(fa)=fasta {
                let tx=txs.entry((e.gene,ti)).or_insert_with(|| load_transcript(g,ti,fa));
                let ins=inserted.entry(ctx.candidate).or_insert_with(|| fa.fetch(&g.chrom,e.start,e.end)
                    .map(|v| if g.strand==b'-' {revcomp(&v)} else {v}));
                c.status="sequence_unavailable";
                if let (Some(tx),Some(ins))=(tx.as_ref(),ins.as_ref()) {
                    c.status="reference_orf_unresolved";
                    if let (Some(cds),Some(&at))=(tx.cds,tx.introns.get(&(ctx.upstream_end,ctx.downstream_start))) {
                        c=insertion__consequence(&tx.seq,ins,cds,at,tx.last_junction,p.nmd_distance);
                    }
                }
            }
            (ti,c)
        }).collect()
    }).collect()
}

fn mean(rows: &[Measurement], idx: &[usize]) -> Option<f64> {
    let v:Vec<_>=idx.iter().filter_map(|&i| rows[i].psi()).collect();
    (!v.is_empty()).then(|| v.iter().sum::<f64>()/v.len() as f64)
}
fn id(db: &JcDb, cat: &Catalogue, i: usize) -> String {
    let e=&cat.exons[i]; let g=&db.genes[e.gene];
    format!("PE:{}:{}:{}:{}-{}",g.id_clean(),g.chrom,g.strand as char,e.start,e.end)
}
fn sjc_key(db: &JcDb, cat: &Catalogue, i: usize) -> String {
    let c=&cat.contexts[i]; let e=&cat.exons[c.candidate]; let g=&db.genes[e.gene];
    crate::se_key(&g.chrom,g.strand,c.upstream_end,e.start,e.end,c.downstream_start)
}

fn sequence_class(predictions: &[Vec<(usize,Consequence)>], contexts: impl Iterator<Item=usize>) -> (&'static str,usize,usize) {
    let cs:Vec<_>=contexts.flat_map(|i| predictions[i].iter().map(|(_,c)| c.status)).collect();
    let positive=cs.iter().filter(|&&c| c=="ptc_nmd_predicted").count();
    let assessed=cs.iter().filter(|&&c| matches!(c,"ptc_nmd_predicted"|"ptc_nmd_escape"|"no_premature_stop"|"no_stop")).count();
    let class=if positive>0 && positive<assessed {"path_dependent_prediction"}
        else if positive>0 && assessed<cs.len() {"predicted_with_unassessed_paths"}
        else if positive>0 {"ptc_nmd_predicted"}
        else if assessed>0 {"no_nmd_prediction_in_assessed_paths"} else {"not_assessed"};
    (class,positive,assessed)
}

fn origin(e: &super::Candidate) -> String {
    if e.annotated {"annotation_nmd_only"} else {"novel_cassette_candidate"}.into()
}

/// `poison/catalogue.csv`: one row per candidate exon [P-6]
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct CatalogueRow {
    pub candidate_id: String,
    pub gene_id: String,
    pub gene_symbol: String,
    pub chrom: String,
    pub strand: char,
    pub exon_start_0b: i64,
    pub exon_end_0b: i64,
    pub origin: String,
    pub strict_annotation: bool,
    pub coding_overlap: bool,
    pub terminal_in_any_transcript: bool,
    pub nmd_transcripts: usize,
    pub n_contexts: usize,
    pub sequence_class: String,
    pub predicting_paths: usize,
    pub assessed_paths: usize,
}

/// `poison/contexts.csv`: one row per (candidate, flanking intron pair)
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct ContextRow {
    pub candidate_id: String,
    pub context_id: String,
    pub sjc_key: String,
    pub upstream_end_0b: i64,
    pub downstream_start_0b: i64,
    pub annotated_context: bool,
    pub compatible_coding_paths: usize,
    pub sequence_class: String,
    pub predicting_paths: usize,
    pub assessed_paths: usize,
}

/// `poison/psi.csv`: one row per context x sample
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct PsiRow {
    pub candidate_id: String,
    pub context_id: String,
    pub sample: String,
    pub inclusion_left: u64,
    pub inclusion_right: u64,
    pub skipping: u64,
    pub denominator: u64,
    pub psi: Fix<6>,
    pub one_sided: bool,
    pub unresolved_strand: bool,
}

/// `poison/consequences.csv`: one row per context x compatible coding transcript
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct ConsequenceRow {
    pub candidate_id: String,
    pub context_id: String,
    pub gene_id: String,
    pub transcript_index: usize,
    pub status: String,
    pub frameshift: bool,
    pub stop_start_transcript_0b: Na<usize>,
    pub stop_end_to_last_junction_nt: Na<i64>,
}

/// `AS_poison_exons.csv`: one row per contrast x context, with the fusion verdict of the SE event
#[derive(he_rec::Rec, Debug, Clone, Default)]
pub struct PoisonRow {
    pub contrast: String,
    pub candidate_id: String,
    pub context_id: String,
    pub sjc_key: String,
    pub gene_id: String,
    pub gene_symbol: String,
    pub exon_0b: String,
    pub origin: String,
    pub strict_annotation: bool,
    pub sequence_class: String,
    pub psi_exp: Fix<6>,
    pub psi_ctrl: Fix<6>,
    pub dpsi: Fix<6>,
    pub n_exp_measured: usize,
    pub n_ctrl_measured: usize,
    pub arbiter_p: Num,
    pub fdr: Num,
    pub n_methods_sig: Na<usize>,
}

fn file(path: &Path) -> Result<BufWriter<File>> { Ok(BufWriter::new(File::create(path)?)) }

/// Fusion verdicts per (contrast, sjc_key); None (`hesjc anno poison`) writes NA.
pub type FusionStats=std::collections::HashMap<String,std::collections::HashMap<String,crate::SeStat>>;

pub fn write_tables(out: &Path, db: &JcDb, cat: &Catalogue, samples: &[String], measurements: &[Vec<Measurement>],
    predictions: &[Vec<(usize,Consequence)>], design: Option<&Design>, fusion: Option<&FusionStats>) -> Result<()> {
    let dir=out.to_path_buf(); fs::create_dir_all(&dir)?;
    let mut catalogue=Writer::new::<CatalogueRow>(file(&dir.join("catalogue.csv"))?, Format::Csv, &[])?;
    let mut by_exon=vec![Vec::new();cat.exons.len()];
    for (i,c) in cat.contexts.iter().enumerate() {by_exon[c.candidate].push(i);}
    for (i,e) in cat.exons.iter().enumerate() {
        let g=&db.genes[e.gene];
        let contexts=&by_exon[i];
        let (sc,np,na)=sequence_class(predictions,contexts.iter().copied());
        catalogue.row(&CatalogueRow {
            candidate_id: id(db,cat,i), gene_id: g.id_clean().into(), gene_symbol: g.name_clean().into(), chrom: g.chrom.to_string(),
            strand: g.strand as char, exon_start_0b: e.start, exon_end_0b: e.end, origin: origin(e), strict_annotation: e.strict_annotation,
            coding_overlap: e.coding_overlap, terminal_in_any_transcript: e.terminal, nmd_transcripts: e.nmd_transcripts,
            n_contexts: contexts.len(), sequence_class: sc.into(), predicting_paths: np, assessed_paths: na,
        })?;
    }
    catalogue.into_inner()?.flush()?;
    let mut contexts=Writer::new::<ContextRow>(file(&dir.join("contexts.csv"))?, Format::Csv, &[])?;
    let mut psi=Writer::new::<PsiRow>(file(&dir.join("psi.csv"))?, Format::Csv, &[])?;
    let mut consequences=Writer::new::<ConsequenceRow>(file(&dir.join("consequences.csv"))?, Format::Csv, &[])?;
    let mut contrasts=Writer::new::<PoisonRow>(file(&dir.join("poison_exons.csv"))?, Format::Csv, &[])?;
    for (i,c) in cat.contexts.iter().enumerate() {
        let e=&cat.exons[c.candidate]; let g=&db.genes[e.gene]; let pid=id(db,cat,c.candidate);
        let cid=format!("{}:{}-{}",pid,c.upstream_end,c.downstream_start);
        let (sc,np,na)=sequence_class(predictions,std::iter::once(i));
        contexts.row(&ContextRow {
            candidate_id: pid.clone(), context_id: cid.clone(), sjc_key: sjc_key(db,cat,i), upstream_end_0b: c.upstream_end,
            downstream_start_0b: c.downstream_start, annotated_context: c.annotated_context, compatible_coding_paths: c.coding_paths.len(),
            sequence_class: sc.into(), predicting_paths: np, assessed_paths: na,
        })?;
        for (s,m) in samples.iter().zip(&measurements[i]) {
            psi.row(&PsiRow {
                candidate_id: pid.clone(), context_id: cid.clone(), sample: s.clone(), inclusion_left: m.left, inclusion_right: m.right,
                skipping: m.skipping, denominator: m.left + m.right + 2 * m.skipping, psi: Fix(m.psi().unwrap_or(f64::NAN)),
                one_sided: m.one_sided(), unresolved_strand: m.unresolved_strand,
            })?;
        }
        for (ti,r) in &predictions[i] {
            consequences.row(&ConsequenceRow {
                candidate_id: pid.clone(), context_id: cid.clone(), gene_id: g.id_clean().into(), transcript_index: *ti,
                status: r.status.into(), frameshift: r.frameshift, stop_start_transcript_0b: Na(r.stop), stop_end_to_last_junction_nt: Na(r.distance),
            })?;
        }
        if let Some(d)=design {
            for contrast in &d.contrasts {
                let a=mean(&measurements[i],&contrast.g1); let b=mean(&measurements[i],&contrast.g2);
                let n=|idx:&[usize]| idx.iter().filter(|&&s| measurements[i][s].psi().is_some()).count();
                let ek=sjc_key(db,cat,i);
                let st=fusion.and_then(|f| f.get(&contrast.name)).and_then(|m| m.get(&ek));
                let nan=f64::NAN;
                contrasts.row(&PoisonRow {
                    contrast: contrast.name.clone(), candidate_id: pid.clone(), context_id: cid.clone(), sjc_key: ek.clone(),
                    gene_id: g.id_clean().into(), gene_symbol: g.name_clean().into(), exon_0b: format!("{}:{}-{}",g.chrom,e.start,e.end),
                    origin: origin(e), strict_annotation: e.strict_annotation, sequence_class: sc.into(),
                    psi_exp: Fix(a.unwrap_or(nan)), psi_ctrl: Fix(b.unwrap_or(nan)), dpsi: Fix(a.zip(b).map_or(nan,|(x,y)|x-y)),
                    n_exp_measured: n(&contrast.g1), n_ctrl_measured: n(&contrast.g2),
                    arbiter_p: Num(st.map_or(nan,|s| s.p)), fdr: Num(st.map_or(nan,|s| s.fdr)),
                    n_methods_sig: Na(st.map(|s| s.n_sig)),
                })?;
            }
        }
    }
    contexts.into_inner()?.flush()?; psi.into_inner()?.flush()?; consequences.into_inner()?.flush()?; contrasts.into_inner()?.flush()?;
    Ok(())
}
