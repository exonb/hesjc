//! Annotation check: the gene models of two annotations (e.g. an old .jcdb and the .hanno of the same GTF) gene by gene, the
//! transcripts matched by id; load and lookup times.
//! cargo run --profile quick -p hesjc_core --example jcdb_check -- <a> <b> [gene]
use hesjc_core::indexer::jcdb::{Gene, JcDb};
use std::collections::BTreeMap;
use std::path::Path;
use std::time::Instant;

type Tx = (Vec<(i64, i64)>, u8, u8, Option<(i64, i64)>, String, String, String, String, Option<(i64, i64)>, Option<(i64, i64)>);

/// a gene with its transcripts by id (the order of transcripts within a gene is not part of the model)
fn canon(g: &Gene) -> (String, String, u8, Vec<(i64, i64)>, u8, String, Vec<String>, Vec<u16>, BTreeMap<String, Tx>, Option<String>) {
    let txs = (0..g.txs.len())
        .map(|t| {
            let ex = g.txs[t].iter().map(|&i| g.exons[i as usize]).collect();
            (g.tx_ids[t].clone(), (ex, g.tx_bio[t], g.tx_flags[t], g.tx_cds[t], g.tx_names[t].clone(), g.tx_biotype_names[t].clone(), g.tx_protein_ids[t].clone(), g.tx_ccds[t].clone(), g.tx_start_codon[t], g.tx_stop_codon[t]))
        })
        .collect();
    (g.name.clone(), g.chrom.name().to_string(), g.strand, g.exons.clone(), g.biotype, g.biotype_name.clone(), g.exon_ids.clone(), g.exon_flags.clone(), txs, g.main_tx.map(|m| g.tx_ids[m as usize].clone()))
}

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (pa, pb, gene) = (Path::new(&a[1]), Path::new(&a[2]), a.get(3).map_or("TTN", |s| s.as_str()));
    let load = |p: &Path| -> anyhow::Result<JcDb> {
        let t = Instant::now();
        let db = JcDb::load(p)?.1;
        println!("{}: {:.2} s, {} genes, {} junctions", p.display(), t.elapsed().as_secs_f64(), db.genes.len(), db.ix.junc.len());
        Ok(db)
    };
    let (x, y) = (load(pa)?, load(pb)?);
    let by: BTreeMap<&str, &Gene> = y.genes.iter().map(|g| (g.id.as_str(), g)).collect();
    let (mut miss, mut diff, mut order) = (0, 0, 0);
    let mut field = [0usize; 10];
    for (i, g) in x.genes.iter().enumerate() {
        let Some(h) = by.get(g.id.as_str()) else {
            miss += 1;
            continue;
        };
        order += (y.genes.get(i).map(|z| z.id.as_str()) != Some(g.id.as_str())) as usize;
        let (c, d) = (canon(g), canon(h));
        if c != d {
            diff += 1;
            let f = [c.0 != d.0, c.1 != d.1, c.2 != d.2, c.3 != d.3, c.4 != d.4, c.5 != d.5, c.6 != d.6, c.7 != d.7, c.8 != d.8, c.9 != d.9];
            for (k, b) in f.iter().enumerate() {
                field[k] += *b as usize;
            }
            if diff <= 3 {
                println!("  differs: {} {:?}", g.id, f);
                if f[6] {
                    let k = (0..g.exon_ids.len()).find(|&k| g.exon_ids[k] != h.exon_ids[k]).unwrap();
                    println!("    exon {:?}: {} vs {}", g.exons[k], g.exon_ids[k], h.exon_ids[k]);
                }
            }
        }
    }
    println!("genes of a missing in b {miss}, differing {diff} (name chrom strand exons biotype biotype_name exon_ids exon_flags txs main: {field:?}), at another position {order}; content {} vs {}", x.content_fp() == y.content_fp(), x.genes.len() == y.genes.len());
    for p in [pa, pb] {
        let t = Instant::now();
        let f = JcDb::open(p)?;
        let open = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let g = f.by_name(gene)?;
        println!("{} open: {:.4} s; {} by name: {:.4} s, {} gene(s), {} transcripts, {} blocks", p.display(), open, gene, t.elapsed().as_secs_f64(), g.len(), g.first().map_or(0, |x| x.txs.len()), f.blocks.len());
    }
    Ok(())
}
