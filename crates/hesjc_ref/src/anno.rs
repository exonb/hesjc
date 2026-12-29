//! Gene models read from a he_ref annotation file (`.hanno`), in the order and the naming of a jcdb: genes by normalised
//! chromosome name, start, id; gene ids and names quoted as the GTF writes them. `Anno` is the random-access view (genes
//! converted on demand), `JcDb::of_anno` the whole annotation in memory.
use super::gtf::{bio, txf, Gene};
use anyhow::{bail, Result};
use he_ref::anno::AnnoFile;
use hesjc_util::geom::Chr;
use hesjc_util::util::fmt::norm_chrom;

/// genes per block of the random-access view
pub const GENES_PER_BLOCK: usize = 256;

/// The genes the downstream analyses (counts, DEG, splicing) use: protein-coding and lncRNA genes (biotype class of the gene;
/// an NCBI-only gene by its NCBI biotype), with all their transcripts. Pseudogenes, small RNAs and the like stay in the file.
pub fn kept(a: &AnnoFile, r: usize) -> bool {
    let b = a.block();
    matches!(b.biotype.class[b.gene.biotype[r] as usize], bio::CODING | bio::LNC)
}

/// The gene rows of `a` in jcdb order (`kept` genes with a transcript), optionally of one chromosome (normalised name), with
/// the normalised name of every chromosome row.
pub fn order(a: &AnnoFile, only_chrom: Option<&str>) -> (Vec<u32>, Vec<String>) {
    let b = a.block();
    let names: Vec<String> = (0..b.chrom.rows).map(|c| norm_chrom(b.chrom.name.str(c))).collect();
    let g = &b.gene;
    let mut rows: Vec<u32> = (0..g.rows as u32)
        .filter(|&i| {
            let i = i as usize;
            g.tx_hi[i] > g.tx_lo[i] && kept(a, i) && only_chrom.is_none_or(|c| names[g.chrom[i] as usize] == c)
        })
        .collect();
    rows.sort_by(|&x, &y| {
        let (x, y) = (x as usize, y as usize);
        names[g.chrom[x] as usize].cmp(&names[g.chrom[y] as usize]).then(g.start[x].cmp(&g.start[y])).then(g.id.str(x).cmp(g.id.str(y)))
    });
    (rows, names)
}

/// Gene row `r` of `a` as a jcdb gene (`chrom`: its normalised chromosome name).
pub fn gene(a: &AnnoFile, r: usize, chrom: &str) -> Gene {
    let b = a.block();
    let (g, t, x) = (&b.gene, &b.tx, &b.exon);
    let (elo, ehi, tlo, thi) = (g.exon_lo[r] as usize, g.exon_hi[r] as usize, g.tx_lo[r] as usize, g.tx_hi[r] as usize);
    let span = |s: u32, e: u32| (s != u32::MAX).then_some((s as i64, e as i64));
    let ts = tlo..thi;
    let strs = |c: &he_block::cols::Strs<'_, u32>| ts.clone().map(|i| c.str(i).to_string()).collect::<Vec<_>>();
    let bio_name = |k: u16| b.biotype.name.str(k as usize).to_string();
    let flags = |tg: u16| {
        use he_ref::anno::model::tag;
        let on = |m: u16, f: u8| if tg & m != 0 { f } else { 0 };
        on(tag::CANONICAL, txf::CANONICAL) | on(tag::BASIC, txf::BASIC) | on(tag::MANE, txf::MANE) | on(tag::NCBI, txf::REFSEQ) | on(tag::PREDICTED, txf::PREDICTED)
    };
    let sym = g.symbol.str(r);
    let mut out = Gene {
        id: format!("\"{}\"", g.id.str(r)),
        name: if sym.is_empty() { "NA".into() } else { format!("\"{sym}\"") },
        chrom: Chr::of(chrom),
        strand: [b'+', b'-', b'.'][g.strand[r].min(2) as usize],
        exons: (elo..ehi).map(|e| (x.start[e] as i64, x.end[e] as i64)).collect(),
        txs: ts.clone().map(|i| t.exons.get(i).iter().map(|&k| k as u32).collect()).collect(),
        biotype: b.biotype.class[g.biotype[r] as usize],
        tx_bio: ts.clone().map(|i| b.biotype.class[t.biotype[i] as usize]).collect(),
        tx_flags: ts.clone().map(|i| flags(t.tags[i])).collect(),
        tx_cds: ts.clone().map(|i| span(t.cds_s[i], t.cds_e[i])).collect(),
        tx_ids: strs(&t.id),
        tx_names: strs(&t.name),
        tx_biotype_names: ts.clone().map(|i| bio_name(t.biotype[i])).collect(),
        biotype_name: bio_name(g.biotype[r]),
        exon_ids: (elo..ehi).map(|e| x.id.str(e).to_string()).collect(),
        tx_protein_ids: strs(&t.protein),
        tx_ccds: strs(&t.ccds),
        tx_start_codon: ts.clone().map(|i| span(t.start_codon_s[i], t.start_codon_e[i])).collect(),
        tx_stop_codon: ts.clone().map(|i| span(t.stop_codon_s[i], t.stop_codon_e[i])).collect(),
        main_tx: (g.main_tx[r] != u32::MAX).then(|| g.main_tx[r] - tlo as u32),
        exon_flags: x.flags[elo..ehi].to_vec(),
        intron_flags: (g.intron_lo[r] as usize..g.intron_hi[r] as usize).filter(|&i| b.intron.flags[i] != 0).map(|i| ((b.intron.start[i] as i64, b.intron.end[i] as i64), b.intron.flags[i])).collect(),
        ..Default::default()
    };
    out.index();
    out
}

/// The chromosomes of `rows` (normalised, sorted) and the chromosome index of every row.
fn chroms_of(a: &AnnoFile, rows: &[u32], names: &[String]) -> (Vec<String>, Vec<u32>) {
    let g = &a.block().gene;
    let mut chroms: Vec<String> = rows.iter().map(|&r| names[g.chrom[r as usize] as usize].clone()).collect();
    chroms.dedup();
    let at = |r: u32| chroms.binary_search(&names[g.chrom[r as usize] as usize]).unwrap() as u32;
    let cid = rows.iter().map(|&r| at(r)).collect();
    (chroms, cid)
}

/// Every gene of `a` (of one chromosome) in jcdb order, with the chromosomes.
pub fn genes(a: &AnnoFile, only_chrom: Option<&str>) -> (Vec<String>, Vec<Gene>) {
    let (rows, names) = order(a, only_chrom);
    let (chroms, _) = chroms_of(a, &rows, &names);
    let genes = he_par::map_range(rows.len(), |i| {
        let r = rows[i] as usize;
        gene(a, r, &names[a.block().gene.chrom[r] as usize])
    });
    (chroms, genes)
}

/// One block of the random-access view: consecutive genes of one chromosome.
#[derive(Clone, Debug)]
pub struct Block {
    pub chrom: u32,
    pub start: u32,
    pub end: u32,
    pub gene_first: u32,
    pub n_gene: u32,
    pub tx_first: u32,
}

/// Random access to an annotation file: genes converted on demand, ids in jcdb order.
pub struct Anno {
    pub source: String,
    pub chroms: Vec<String>,
    pub blocks: Vec<Block>,
    a: AnnoFile,
    /// jcdb gene id -> gene row; the normalised name of every chromosome row; global id of the first transcript of every gene
    /// (and the total); gene row -> jcdb id (u32::MAX: not kept)
    rows: Vec<u32>,
    names: Vec<String>,
    tx_first: Vec<u32>,
    id_of: Vec<u32>,
}

impl Anno {
    pub fn of_anno(a: AnnoFile) -> Anno {
        let (rows, names) = order(&a, None);
        let (chroms, cid) = chroms_of(&a, &rows, &names);
        let g = &a.block().gene;
        let mut tx_first = Vec::with_capacity(rows.len() + 1);
        tx_first.push(0u32);
        for &r in &rows {
            let r = r as usize;
            tx_first.push(tx_first.last().unwrap() + g.tx_hi[r] - g.tx_lo[r]);
        }
        let mut id_of = vec![u32::MAX; g.rows];
        for (i, &r) in rows.iter().enumerate() {
            id_of[r as usize] = i as u32;
        }
        let mut blocks = Vec::new();
        let mut i = 0;
        while i < rows.len() {
            let mut j = i;
            while j < rows.len() && j - i < GENES_PER_BLOCK && cid[j] == cid[i] {
                j += 1;
            }
            let s = rows[i..j].iter().map(|&r| g.start[r as usize]).min().unwrap();
            let e = rows[i..j].iter().map(|&r| g.end[r as usize]).max().unwrap();
            blocks.push(Block { chrom: cid[i], start: s, end: e, gene_first: i as u32, n_gene: (j - i) as u32, tx_first: tx_first[i] });
            i = j;
        }
        let source = source_of(&a);
        Anno { source, chroms, blocks, a, rows, names, tx_first, id_of }
    }

    fn one(&self, id: u32) -> Gene {
        let r = self.rows[id as usize] as usize;
        gene(&self.a, r, &self.names[self.a.block().gene.chrom[r] as usize])
    }

    /// The genes of block `k`.
    pub fn block(&self, k: usize) -> Result<Vec<Gene>> {
        let b = &self.blocks[k];
        Ok((b.gene_first..b.gene_first + b.n_gene).map(|i| self.one(i)).collect())
    }

    /// The genes with ids `ids`.
    pub fn genes(&self, ids: &[u32]) -> Result<Vec<Gene>> {
        Ok(ids.iter().map(|&i| self.one(i)).collect())
    }

    /// Gene id and index within the gene of the global tx id `t`.
    pub fn tx_gene(&self, t: u32) -> Result<(u32, u32)> {
        if t >= *self.tx_first.last().unwrap() {
            bail!("annotation: tx id {t} out of range");
        }
        let g = self.tx_first.partition_point(|&x| x <= t) - 1;
        Ok((g as u32, t - self.tx_first[g]))
    }

    /// Genes whose name or id is `key` (any case).
    pub fn by_name(&self, key: &str) -> Result<Vec<Gene>> {
        let mut ids: Vec<u32> = self.a.find(key.trim_matches('"')).into_iter().filter(|&(k, _)| k == 1).map(|(_, r)| self.id_of[r]).filter(|&i| i != u32::MAX).collect();
        ids.sort_unstable();
        ids.dedup();
        self.genes(&ids)
    }

    /// Genes overlapping [s, e) on chromosome `chrom` (normalised name).
    pub fn overlapping(&self, chrom: &str, s: i64, e: i64) -> Result<Vec<Gene>> {
        let Some(c) = self.a.chrom(chrom) else { return Ok(Vec::new()) };
        let mut hit = Vec::new();
        self.a.genes_overlapping(c, s.max(0) as u32, e.clamp(0, u32::MAX as i64) as u32, &mut hit);
        let mut ids: Vec<u32> = hit.into_iter().map(|r| self.id_of[r]).filter(|&i| i != u32::MAX).collect();
        ids.sort_unstable();
        self.genes(&ids)
    }
}

/// "main GTF [+ added GTF]" of an annotation file.
pub fn source_of(a: &AnnoFile) -> String {
    a.source("gtf").unwrap_or("").to_string() + &a.source("add").map(|x| format!(" + {x}")).unwrap_or_default()
}
