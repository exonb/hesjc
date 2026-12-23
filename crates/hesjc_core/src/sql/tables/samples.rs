//! `samples`: the header of each file.
use super::columns;
use crate::indexer::sjc::outcome;
use crate::sql::types::*;
use he_yml::Value;

columns! {
    SAMPLE Text "sample" "name of the file without its extension"
    RECORDS Int "records" "alignments of the BAM file"
    PAIRED Int "paired" "1: paired-end reads"
    PAIRED_RECORDS Int "paired_records" "alignments of paired-end reads"
    UNMAPPED Int "unmapped" "unmapped records"
    LIBRARY Text "library" "fr-unstranded, fr-firststrand, fr-secondstrand; empty: too few reads to tell"
    AGREE Int "strand_agree" "spliced reads whose orientation is that of a first-strand library"
    DISAGREE Int "strand_disagree" "... and those with the other one"
    READ_LENGTH Int "read_length" "the most frequent read length"
    FRAGMENT Int "fragment_length" "median length of the merged mate pairs"
    SPLICED Real "spliced_share" "share of spliced reads"
    MULTI Real "multi_share" "share of multi-mapped reads"
    PAIRS Int "pairs" "1: the file has the pair section"
    ALLELES Int "alleles" "1: the file has the allele table"
    MISMATCH Real "mismatch_rate" "share of non-reference bases (files with an allele table)"
    QC Text "qc" "the values set under qc: (hesjc file meta --set), as key=value;key=value"
    BUILD Int "build" "build of the program that wrote the file"
}

pub(super) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) {
    let p = &x.set.samples[u.s];
    let s = &p.sjc;
    let (agree, disagree) = s.strand();
    let meta = std::cell::OnceCell::new();
    let meta = |a: &str| meta.get_or_init(|| he_yml::yml::from_str::<Value>(&s.meta).unwrap_or_default()).get(a);
    let reads = |a: &str| meta("reads").and_then(|v| v.get(a));
    let int = |v: Option<&Value>| v.and_then(Value::as_i64).map_or(Val::Null, Val::Int);
    let real = |v: Option<&Value>| v.and_then(Value::as_f64).map_or(Val::Null, Val::Real);
    f.take(|c| match c {
        SAMPLE => Val::Str(&p.name),
        RECORDS => Val::Int(s.stats.n_records as i64),
        PAIRED => Val::Int(s.paired as i64),
        PAIRED_RECORDS => Val::Int(s.stats.n_paired as i64),
        UNMAPPED => Val::Int(s.stats.outcomes[outcome::UNMAPPED] as i64),
        LIBRARY => p.lib.map_or(Val::Null, |l| Val::Str(l.name())),
        AGREE => Val::Int(agree as i64),
        DISAGREE => Val::Int(disagree as i64),
        READ_LENGTH => int(reads("read_length").and_then(|v| v.get("mode"))),
        FRAGMENT => int(reads("fragment_length_merged").and_then(|v| v.get("median"))),
        SPLICED => real(reads("spliced_share")),
        MULTI => real(reads("multi_share")),
        PAIRS => Val::Int(s.fpair_info as i64),
        ALLELES => Val::Int(s.alleles.is_some() as i64),
        MISMATCH => s.alleles.as_ref().filter(|a| a.0.bases > 0).map_or(Val::Null, |a| Val::Real(a.0.mismatches as f64 / a.0.bases as f64)),
        QC => match meta("qc") {
            Some(Value::Mapping(m)) => {
                let t = |v: &Value| he_yml::yml::to_string(v).unwrap_or_default().trim().to_string();
                Val::Text(m.iter().map(|(k, v)| format!("{}={}", t(k), t(v))).collect::<Vec<_>>().join(";").into())
            }
            _ => Val::Null,
        },
        BUILD => Val::Int(s.build as i64),
        _ => unreachable!("a column of the table"),
    });
}
