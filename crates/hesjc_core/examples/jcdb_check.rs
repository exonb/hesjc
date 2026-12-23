//! jcdb file check: the models read back from a jcdb equal the ones built from its GTF; load and lookup times.
//! cargo run --profile quick -p hesjc_core --example jcdb_check -- <gtf> <jcdb> [gene]
use hesjc_core::indexer::jcdb::{gtf__jcdb, JcDb};
use std::path::Path;
use std::time::Instant;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (gtf, path, gene) = (Path::new(&a[1]), Path::new(&a[2]), a.get(3).map_or("TTN", |s| s.as_str()));
    let t = Instant::now();
    let built = gtf__jcdb(gtf, None)?;
    println!("built from GTF: {:.2} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (_, db) = JcDb::load(path)?;
    println!("full load: {:.2} s, {} genes", t.elapsed().as_secs_f64(), db.genes.len());
    let mut diff = 0;
    for (x, y) in built.genes.iter().zip(&db.genes) {
        let same = x.id == y.id && x.name == y.name && x.chrom.name() == y.chrom.name() && x.strand == y.strand && x.exons == y.exons && x.txs == y.txs
            && x.biotype == y.biotype && x.tx_bio == y.tx_bio && x.tx_flags == y.tx_flags && x.tx_cds == y.tx_cds && x.exon_ids == y.exon_ids
            && x.tx_ids == y.tx_ids && x.tx_names == y.tx_names && x.tx_biotype_names == y.tx_biotype_names && x.biotype_name == y.biotype_name
            && x.tx_protein_ids == y.tx_protein_ids && x.tx_ccds == y.tx_ccds && x.tx_start_codon == y.tx_start_codon && x.tx_stop_codon == y.tx_stop_codon
            && x.main_tx == y.main_tx && x.exon_flags == y.exon_flags && x.intron_flags == y.intron_flags;
        if !same {
            diff += 1;
        }
    }
    println!("genes {} vs {}, differing {}; junctions {} vs {}", built.genes.len(), db.genes.len(), diff, built.ix.junc.len(), db.ix.junc.len());
    let t = Instant::now();
    let f = JcDb::open(path)?;
    let open = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let g = f.by_name(gene)?;
    println!("open (index): {:.4} s; {} by name: {:.4} s, {} gene(s), {} transcripts, main {:?}", open, gene, t.elapsed().as_secs_f64(), g.len(), g.first().map_or(0, |x| x.txs.len()), g.first().and_then(|x| x.main_tx.map(|m| x.tx_names[m as usize].clone())));
    Ok(())
}
