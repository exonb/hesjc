//! GTF -> genes.tsv / introns.tsv (read by `map::Annot::load`) and transcripts.tsv (read by `quant`).
//! Parallel over the GTF read into memory (plain or gzip); every gene type is kept (pseudogenes compete).

use anyhow::{Context, Result, bail};
use std::{collections::HashMap, io::Write, path::Path};

struct Exon<'a> {
    gene: &'a str,
    tx: &'a str,
    name: &'a str,
    biotype: &'a str,
    contig: &'a str,
    strand: u8,
    s: u32,
    e: u32,
}

fn attr<'a>(a: &'a str, key: &str) -> Option<&'a str> {
    let mut i = 0;
    while let Some(p) = a[i..].find(key) {
        let at = i + p;
        let rest = &a[at + key.len()..];
        if (at == 0 || a.as_bytes()[at - 1] == b' ' || a.as_bytes()[at - 1] == b';') && rest.starts_with(" \"") {
            let v = &rest[2..];
            return v.find('"').map(|q| &v[..q]);
        }
        i = at + key.len();
    }
    None
}

fn parse_chunk(t: &str) -> Result<Vec<Exon<'_>>> {
    let mut v = vec![];
    for line in t.lines() {
        if line.starts_with('#') {
            continue;
        }
        let mut f = line.splitn(9, '\t');
        let (Some(c), _, Some(feat), Some(s), Some(e), _, Some(st), _, Some(a)) =
            (f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next(), f.next())
        else {
            continue;
        };
        if feat != "exon" {
            continue;
        }
        let gene = attr(a, "gene_id").context("exon without gene_id")?;
        v.push(Exon {
            gene,
            tx: attr(a, "transcript_id").context("exon without transcript_id")?,
            name: attr(a, "gene_name").unwrap_or(gene),
            biotype: attr(a, "gene_biotype").or_else(|| attr(a, "gene_type")).unwrap_or("."),
            contig: c,
            strand: st.as_bytes()[0],
            s: s.parse::<u32>()? - 1,
            e: e.parse()?,
        });
    }
    Ok(v)
}

pub fn prep(gtf: &Path, out: &Path) -> Result<()> {
    let t0 = std::time::Instant::now();
    let mut raw = vec![];
    std::io::Read::read_to_end(&mut he_zip::open(gtf)?, &mut raw)?;
    let text = std::str::from_utf8(&raw).context("GTF is not UTF-8")?;
    // chunk at line boundaries
    let mut cuts = vec![0usize];
    let step = (text.len() / 256).max(1 << 20);
    while *cuts.last().unwrap() < text.len() {
        let mut c = (*cuts.last().unwrap() + step).min(text.len());
        while c < text.len() && text.as_bytes()[c - 1] != b'\n' {
            c += 1;
        }
        cuts.push(c);
    }
    let parts: Vec<Vec<Exon>> = he_par::map_range(cuts.len() - 1, |i| parse_chunk(&text[cuts[i]..cuts[i + 1]])).into_iter().collect::<Result<_>>()?;
    let exons: Vec<Exon> = parts.into_iter().flatten().collect();
    eprintln!("[align annot] {} exon records parsed in {:.1}s", exons.len(), t0.elapsed().as_secs_f64());

    // genes: id -> (name, biotype, contig, strand, start, end)
    let mut genes: HashMap<&str, (&str, &str, &str, u8, u32, u32)> = HashMap::new();
    let mut tx: HashMap<&str, (&str, Vec<(u32, u32)>)> = HashMap::new();
    for x in &exons {
        let g = genes.entry(x.gene).or_insert((x.name, x.biotype, x.contig, x.strand, x.s, x.e));
        if g.2 != x.contig || g.3 != x.strand {
            bail!("gene {} on several contigs/strands", x.gene);
        }
        g.4 = g.4.min(x.s);
        g.5 = g.5.max(x.e);
        tx.entry(x.tx).or_insert((x.gene, vec![])).1.push((x.s, x.e));
    }
    let mut order: Vec<&str> = genes.keys().copied().collect();
    order.sort_by(|a, b| {
        let (x, y) = (&genes[a], &genes[b]);
        (x.2, x.4, *a).cmp(&(y.2, y.4, *b))
    });
    let idx: HashMap<&str, usize> = order.iter().enumerate().map(|(i, g)| (*g, i)).collect();
    let mut introns: Vec<Vec<(u32, u32)>> = vec![vec![]; order.len()];
    for (gene, ex) in tx.values_mut() {
        ex.sort_unstable();
        for w in ex.windows(2) {
            if w[1].0 > w[0].1 {
                introns[idx[gene]].push((w[0].1, w[1].0));
            }
        }
    }
    std::fs::create_dir_all(out)?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("genes.tsv"))?);
    for (i, g) in order.iter().enumerate() {
        let x = &genes[g];
        writeln!(w, "{i}\t{g}\t{}\t{}\t{}\t{}\t{}\t{}", x.0, x.1, x.2, x.3 as char, x.4, x.5)?;
    }
    w.flush()?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("introns.tsv"))?);
    let mut n = 0;
    for (i, v) in introns.iter_mut().enumerate() {
        v.sort_unstable();
        v.dedup();
        let c = genes[order[i]].2;
        for (s, e) in v.iter() {
            writeln!(w, "{i}\t{c}\t{s}\t{e}")?;
            n += 1;
        }
    }
    w.flush()?;
    // transcripts: id, gene index, exons (0-based half-open, touching exons merged), by gene then id
    let mut tv: Vec<(&str, usize, &Vec<(u32, u32)>)> = tx.iter().map(|(t, (g, ex))| (*t, idx[g], ex)).collect();
    tv.sort_by(|a, b| (a.1, a.0).cmp(&(b.1, b.0)));
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("transcripts.tsv"))?);
    for (t, gi, ex) in tv {
        let mut m: Vec<(u32, u32)> = vec![];
        for &(s, e) in ex.iter() {
            match m.last_mut() {
                Some(l) if s <= l.1 => l.1 = l.1.max(e),
                _ => m.push((s, e)),
            }
        }
        let ex: Vec<String> = m.iter().map(|(s, e)| format!("{s}-{e}")).collect();
        writeln!(w, "{t}	{gi}	{}", ex.join(","))?;
    }
    w.flush()?;
    eprintln!("[align annot] {} genes, {} transcripts, {n} gene-unique introns, {:.1}s", order.len(), tx.len(), t0.elapsed().as_secs_f64());
    Ok(())
}
