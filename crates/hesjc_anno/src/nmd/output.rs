//! Tables of the nmd stage: `nmd_junctions.tsv`, `nmd_tx.tsv`, `nmd_summary.txt`.
use super::{oc, GeneNmd, JRow};
use hesjc_core::indexer::jcdb::gtf::bio;
use hesjc_core::indexer::jcdb::JcDb;
use anyhow::Result;
use he_hash::AHashMap;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

fn opt(x: Option<i64>) -> String {
    x.map_or("NA".into(), |v| v.to_string())
}

fn bio_name(b: u8) -> &'static str {
    match b {
        bio::CODING => "protein_coding",
        bio::NMD => "nonsense_mediated_decay",
        _ => "other",
    }
}

pub fn write(out: &Path, db: &JcDb, rows: &[(usize, GeneNmd)], nmd_distance: i64) -> Result<String> {
    std::fs::create_dir_all(out)?;
    let mut wj = BufWriter::new(File::create(out.join("nmd_junctions.tsv"))?);
    writeln!(wj, "chrom\tstrand\tjs_0b\tje_0b\tgene_id\tgene_name\tclass\tn_coding_tx\tn_nmd_tx\tdonor\tframe\tmechanism\tnmd\ton_outcome\toff_outcome\tptc_dist_min\tptc_dist_max\tptc_ejc_min\tptc_ejc_max\tptc_start_min\tptc_start_max\tptc_exon_min\tptc_exon_max\tutr3_min\tutr3_max\tbasis\text\tri_nmd\tri_outcome\tri_ptc_ejc_min\tri_ptc_ejc_max\tri_ptc_start_min\tri_ptc_start_max")?;
    let mut all: Vec<(&JRow, usize)> = Vec::new();
    for (gi, gf) in rows {
        for j in &gf.junctions {
            all.push((j, *gi));
        }
    }
    all.sort_by(|a, b| {
        let (ga, gb) = (&db.genes[a.1], &db.genes[b.1]);
        (ga.chrom.name(), a.0.js, a.0.je, a.1).cmp(&(gb.chrom.name(), b.0.js, b.0.je, b.1))
    });
    let mut by_key: AHashMap<(usize, i64, i64), &JRow> = AHashMap::new();
    for &(j, gi) in &all {
        let g = &db.genes[gi];
        let cid = db.gene_cid(gi as u32);
        let class = db.classify(cid, j.js, j.je, g.strand).name();
        let d = j.on.dist();
        writeln!(
            wj,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            g.chrom.name(),
            g.strand as char,
            j.js,
            j.je,
            g.id_clean(),
            g.name_clean(),
            class,
            j.n_coding,
            j.n_nmd,
            j.donor,
            j.frame,
            j.mechanism,
            j.nmd,
            oc::letters(j.on.mask),
            oc::letters(j.off.mask),
            opt(d.map(|x| x.0)),
            opt(d.map(|x| x.1)),
            opt(j.on.ejc().map(|x| x.0)),
            opt(j.on.ejc().map(|x| x.1)),
            opt(j.start.map(|x| x.0)),
            opt(j.start.map(|x| x.1)),
            opt(j.on.xlen().map(|x| x.0)),
            opt(j.on.xlen().map(|x| x.1)),
            opt(j.utr3.map(|x| x.0)),
            opt(j.utr3.map(|x| x.1)),
            j.basis,
            j.ext as u8,
            j.ri_nmd,
            oc::letters(j.ri.mask),
            opt(j.ri.ejc().map(|x| x.0)),
            opt(j.ri.ejc().map(|x| x.1)),
            opt(j.ri_start.map(|x| x.0)),
            opt(j.ri_start.map(|x| x.1))
        )?;
        by_key.insert((gi, j.js, j.je), j);
    }
    wj.flush()?;
    let mut wt = BufWriter::new(File::create(out.join("nmd_tx.tsv"))?);
    writeln!(wt, "gene_id\tgene_name\tchrom\tstrand\ttx_index\tbiotype\tn_exons\tstart\tstop_0b\tstop_normal\tdist_last_junction\tnmd_rule\tmechanism\ttrigger_js_0b\ttrigger_je_0b\ttrigger_frame\ttrigger_nmd\ttrigger_mechanism")?;
    // summary counters
    let mut status: BTreeMap<&str, usize> = BTreeMap::new();
    let mut tx_mech: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    let (mut nmd_tx, mut nmd_rule, mut nmd_graph, mut nmd_trig) = (0usize, 0usize, 0usize, 0usize);
    let (mut cod_tx, mut cod_ptc) = (0usize, 0usize);
    for (gi, gf) in rows {
        *status.entry(gf.status).or_default() += 1;
        let g = &db.genes[*gi];
        for t in &gf.txs {
            let trig = t.trigger.and_then(|(a, b)| by_key.get(&(*gi, a, b)).copied());
            writeln!(
                wt,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                g.id_clean(),
                g.name_clean(),
                g.chrom.name(),
                g.strand as char,
                t.tx,
                bio_name(t.biotype),
                t.n_exons,
                t.start,
                opt(t.stop),
                t.stop_normal as u8,
                opt(t.dist_last),
                t.nmd_rule as u8,
                t.mechanism,
                opt(t.trigger.map(|x| x.0)),
                opt(t.trigger.map(|x| x.1)),
                t.trigger_frame,
                trig.map_or("NA", |j| if t.trigger_frame == "intron_retention" { j.ri_nmd } else { j.nmd }),
                trig.map_or("NA".to_string(), |j| j.mechanism.clone())
            )?;
            *tx_mech.entry((bio_name(t.biotype), t.mechanism)).or_default() += 1;
            if t.biotype == bio::NMD {
                nmd_tx += 1;
                nmd_rule += t.nmd_rule as usize;
                if t.trigger.is_some() {
                    nmd_trig += 1;
                }
                let label = |j: &JRow| if t.trigger_frame == "intron_retention" { j.ri_nmd } else { j.nmd };
                if trig.is_some_and(|j| matches!(label(j), "nmd" | "nmd_partial" | "frame_dependent" | "utr3_ejc" | "utr3_partial")) {
                    nmd_graph += 1;
                }
            } else if t.biotype == bio::CODING {
                cod_tx += 1;
                if t.stop.is_some() && !t.stop_normal {
                    cod_ptc += 1;
                }
            }
        }
    }
    wt.flush()?;
    // junction counters
    let mut jm: BTreeMap<(&str, String, &str), usize> = BTreeMap::new();
    let (mut cod_j, mut cod_j_flag, mut cod_j_fd) = (0usize, 0usize, 0usize);
    for &(j, _) in &all {
        let src = if j.annotated { "annotated" } else { "novel" };
        *jm.entry((src, j.mechanism.clone(), j.nmd)).or_default() += 1;
        if j.basis == "coding_tx" {
            cod_j += 1;
            if matches!(j.nmd, "nmd" | "nmd_partial") {
                cod_j_flag += 1;
            }
            if j.nmd == "frame_dependent" {
                cod_j_fd += 1;
            }
        }
    }
    let pct = |a: usize, b: usize| if b > 0 { 100.0 * a as f64 / b as f64 } else { 0.0 };
    let mut s = String::new();
    use std::fmt::Write as _;
    writeln!(s, "nmd_distance\t{}", nmd_distance)?;
    writeln!(s, "\n# genes by status")?;
    for (k, v) in &status {
        writeln!(s, "{}\t{}", k, v)?;
    }
    writeln!(s, "\n# annotated NMD transcripts\t{}", nmd_tx)?;
    writeln!(s, "own path meets the {} nt rule\t{} ({:.1}%)", nmd_distance, nmd_rule, pct(nmd_rule, nmd_tx))?;
    writeln!(s, "trigger junction found\t{} ({:.1}%)", nmd_trig, pct(nmd_trig, nmd_tx))?;
    writeln!(s, "  graph labels it nmd / nmd_partial / frame_dependent / utr3_ejc\t{} ({:.1}% of found)", nmd_graph, pct(nmd_graph, nmd_trig))?;
    writeln!(s, "\n# protein-coding transcripts\t{}", cod_tx)?;
    writeln!(s, "premature stop on their own path\t{} ({:.2}%)", cod_ptc, pct(cod_ptc, cod_tx))?;
    writeln!(s, "junctions of verified coding transcripts\t{}", cod_j)?;
    writeln!(s, "  labelled nmd / nmd_partial\t{} ({:.2}%)", cod_j_flag, pct(cod_j_flag, cod_j))?;
    writeln!(s, "  labelled frame_dependent (coding frames disagree)\t{} ({:.2}%)", cod_j_fd, pct(cod_j_fd, cod_j))?;
    writeln!(s, "\n# transcripts by biotype and mechanism")?;
    for ((b, m), v) in &tx_mech {
        writeln!(s, "{}\t{}\t{}", b, m, v)?;
    }
    writeln!(s, "\n# junctions by source, mechanism, nmd")?;
    for ((src, m, n), v) in &jm {
        writeln!(s, "{}\t{}\t{}\t{}", src, m, n, v)?;
    }
    std::fs::write(out.join("nmd_summary.txt"), &s)?;
    Ok(s)
}
