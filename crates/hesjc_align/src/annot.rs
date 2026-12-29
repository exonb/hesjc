//! The loci tables of `align` from a he_ref annotation file: genes.tsv / introns.tsv (read by `loci::Annot::load`) and
//! transcripts.tsv (read by `quant`). Every gene type is kept (pseudogenes compete).

use anyhow::Result;
use he_ref::anno::{AnnoFile, Sources};
use std::{io::Write, path::Path};

/// The tables of a GTF (plain or gzip), through its annotation file (built beside it when missing).
pub fn prep(gtf: &Path, out: &Path) -> Result<()> {
    of_anno(&AnnoFile::of(&Sources { gtf: gtf.to_path_buf(), ..Default::default() }, None)?, out)
}

/// The tables of an annotation file, in `out`.
pub fn of_anno(a: &AnnoFile, out: &Path) -> Result<()> {
    let t0 = std::time::Instant::now();
    let b = a.block();
    let (g, t) = (&b.gene, &b.tx);
    // genes by (contig, start, id), as the tables are read
    let mut order: Vec<usize> = (0..g.rows).filter(|&i| g.tx_hi[i] > g.tx_lo[i]).collect();
    order.sort_by(|&p, &q| (a.chrom_name(g.chrom[p] as usize), g.start[p], g.id.str(p)).cmp(&(a.chrom_name(g.chrom[q] as usize), g.start[q], g.id.str(q))));
    std::fs::create_dir_all(out)?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("genes.tsv"))?);
    for (i, &r) in order.iter().enumerate() {
        let sym = g.symbol.str(r);
        let bt = b.biotype.name.str(g.biotype[r] as usize);
        let strand = ['+', '-', '.'][g.strand[r].min(2) as usize];
        writeln!(w, "{i}\t{}\t{}\t{}\t{}\t{strand}\t{}\t{}", g.id.str(r), if sym.is_empty() { g.id.str(r) } else { sym }, if bt.is_empty() { "." } else { bt }, a.chrom_name(g.chrom[r] as usize), g.start[r], g.end[r])?;
    }
    w.flush()?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("introns.tsv"))?);
    let mut n = 0;
    for (i, &r) in order.iter().enumerate() {
        let c = a.chrom_name(g.chrom[r] as usize);
        for k in g.intron_lo[r] as usize..g.intron_hi[r] as usize {
            writeln!(w, "{i}\t{c}\t{}\t{}", b.intron.start[k], b.intron.end[k])?;
            n += 1;
        }
    }
    w.flush()?;
    // transcripts: id, gene index, exons (0-based half-open, touching exons merged), by gene then id
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.join("transcripts.tsv"))?);
    let mut ntx = 0;
    for (i, &r) in order.iter().enumerate() {
        let mut tv: Vec<usize> = (g.tx_lo[r] as usize..g.tx_hi[r] as usize).collect();
        tv.sort_by(|&p, &q| t.id.str(p).cmp(t.id.str(q)));
        for k in tv {
            let mut m: Vec<(u32, u32)> = vec![];
            for (s, e) in a.tx_exons(k) {
                match m.last_mut() {
                    Some(l) if s <= l.1 => l.1 = l.1.max(e),
                    _ => m.push((s, e)),
                }
            }
            let ex: Vec<String> = m.iter().map(|(s, e)| format!("{s}-{e}")).collect();
            writeln!(w, "{}\t{i}\t{}", t.id.str(k), ex.join(","))?;
            ntx += 1;
        }
    }
    w.flush()?;
    eprintln!("[align annot] {} genes, {ntx} transcripts, {n} gene-unique introns, {:.1}s", order.len(), t0.elapsed().as_secs_f64());
    Ok(())
}
