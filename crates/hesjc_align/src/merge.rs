//! Merge per-sample `hesjc align` microexon tables (PREFIX.me.tsv) into one locus x sample table.

use anyhow::{Context, Result, ensure};
use std::{collections::BTreeMap, io::Write, path::Path};

#[derive(Default)]
struct Row {
    info: Vec<String>, // gene, gene_id, strand, locus, len, len_mod3, up_exon_end, down_exon_start
    per: BTreeMap<usize, (u64, u64, u64)>, // sample -> (starts_a12, mates_a12, mates)
}

pub fn merge(files: &[std::path::PathBuf], out: &Path) -> Result<()> {
    let mut rows: BTreeMap<String, Row> = BTreeMap::new();
    let names: Vec<String> = files
        .iter()
        .map(|f| f.file_name().unwrap().to_string_lossy().trim_end_matches(".me.tsv").to_string())
        .collect();
    for (si, f) in files.iter().enumerate() {
        let text = std::fs::read_to_string(f).with_context(|| format!("reading {}", f.display()))?;
        let mut lines = text.lines();
        let head: Vec<&str> = lines.next().context("empty table")?.split('\t').collect();
        let col = |n: &str| head.iter().position(|h| *h == n).with_context(|| format!("column {n} missing"));
        let c: Vec<usize> = ["gene", "gene_id", "strand", "locus", "len", "len_mod3", "up_exon_end", "down_exon_start", "starts_a12", "mates_a12", "mates"]
            .iter()
            .map(|n| col(n))
            .collect::<Result<_>>()?;
        for l in lines {
            let p: Vec<&str> = l.split('\t').collect();
            ensure!(p.len() == head.len(), "bad line in {}", f.display());
            let r = rows.entry(p[c[3]].to_string()).or_default();
            if r.info.is_empty() {
                r.info = c[..8].iter().map(|&i| p[i].to_string()).collect();
            }
            r.per.insert(si, (p[c[8]].parse()?, p[c[9]].parse()?, p[c[10]].parse()?));
        }
    }
    let mut v: Vec<(String, Row)> = rows.into_iter().collect();
    let key = |r: &Row| {
        let ns = r.per.values().filter(|x| x.0 > 0).count();
        let st: u64 = r.per.values().map(|x| x.0).sum();
        (std::cmp::Reverse(ns), std::cmp::Reverse(st))
    };
    v.sort_by(|a, b| key(&a.1).cmp(&key(&b.1)).then(a.0.cmp(&b.0)));
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    write!(w, "gene\tgene_id\tstrand\tlocus\tlen\tlen_mod3\tup_exon_end\tdown_exon_start\tsamples_a12\tstarts_a12_total\tmates_total")?;
    for n in &names {
        write!(w, "\t{n}")?;
    }
    writeln!(w)?;
    for (_, r) in &v {
        let ns = r.per.values().filter(|x| x.0 > 0).count();
        let st: u64 = r.per.values().map(|x| x.0).sum();
        let mt: u64 = r.per.values().map(|x| x.2).sum();
        write!(w, "{}\t{ns}\t{st}\t{mt}", r.info.join("\t"))?;
        for si in 0..names.len() {
            let x = r.per.get(&si).copied().unwrap_or_default();
            write!(w, "\t{}", x.0)?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    eprintln!("[align merge] {} loci from {} samples (sample columns = distinct starts with anchor >= 12)", v.len(), names.len());
    Ok(())
}
