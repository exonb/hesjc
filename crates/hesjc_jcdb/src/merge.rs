//! Another annotation's transcripts (NCBI RefSeq: NM / XM / NR / XR) merged into a jcdb built from Ensembl, by coordinates.
//!
//! Each added transcript on its own, on the chromosomes the base annotation has (alternative loci and patches dropped):
//! - the same intron chain as a base transcript on the same strand: nothing is added, that transcript is flagged `txf::REFSEQ`;
//! - a single-exon transcript is added only where no base gene lies (it would only add ends inside a known gene);
//! - otherwise it joins the base gene on its strand whose exon boundaries it shares the most splice sites with (then the most
//!   exonic overlap); a transcript touching no base gene joins the other such transcripts it overlaps by exon in a new gene
//!   (id `refseq:<symbol>:<chrom>:<start>`).
//! NM / XM transcripts with a CDS are coding, NR / XR non-coding; added ones carry `txf::REFSEQ`, XM / XR also `txf::PREDICTED`.
use super::gtf::{bio, txf, Gene};
use hesjc_util::util::fmt::norm_chrom;
use anyhow::{anyhow, Context, Result};
use he_hash::{AHashMap, AHashSet};
use std::io::BufRead;

/// A transcript of the added annotation (0-based half-open exons, sorted)
pub struct AddTx {
    pub chrom: String,
    pub strand: u8,
    pub id: String,
    pub name: String,
    pub exons: Vec<(i64, i64)>,
    pub cds: Option<(i64, i64)>,
    pub start_codon: Option<(i64, i64)>,
    pub stop_codon: Option<(i64, i64)>,
    pub protein: String,
}

impl AddTx {
    fn introns(&self) -> Vec<(i64, i64)> {
        self.exons.windows(2).map(|w| (w[0].1, w[1].0)).collect()
    }
    fn span(&self) -> (i64, i64) {
        (self.exons[0].0, self.exons.last().unwrap().1)
    }
    fn predicted(&self) -> bool {
        self.id.starts_with("XM_") || self.id.starts_with("XR_")
    }
    fn coding(&self) -> bool {
        (self.id.starts_with("NM_") || self.id.starts_with("XM_")) && self.cds.is_some()
    }
}

fn attr<'a>(a: &'a str, key: &str) -> &'a str {
    for part in a.split(';') {
        let t = part.trim();
        if let Some(v) = t.strip_prefix(key).and_then(|v| v.strip_prefix(' ')) {
            return v.trim().trim_matches('"');
        }
    }
    ""
}

/// Read a GTF (plain or .gz) by transcript: (chromosome, strand, transcript_id) is one transcript, whatever its gene_id
/// (RefSeq GTFs use the gene symbol as gene_id, shared by loci on several chromosomes).
pub fn read_txs(path: &std::path::Path) -> Result<Vec<AddTx>> {
    let rd = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut ix: AHashMap<(String, u8, String), usize> = AHashMap::new();
    let mut out: Vec<AddTx> = Vec::new();
    for line in rd.lines() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.splitn(9, '\t').collect();
        if f.len() < 9 {
            continue;
        }
        let kind = f[2];
        if !matches!(kind, "exon" | "CDS" | "start_codon" | "stop_codon") {
            continue;
        }
        let tid = attr(f[8], "transcript_id");
        if tid.is_empty() {
            continue;
        }
        let chrom = norm_chrom(f[0]);
        let strand = f[6].as_bytes().first().copied().unwrap_or(b'.');
        let s: i64 = f[3].parse().map_err(|_| anyhow!("bad start {}", f[3]))?;
        let e: i64 = f[4].parse().map_err(|_| anyhow!("bad end {}", f[4]))?;
        let iv = (s - 1, e);
        let key = (chrom.clone(), strand, tid.to_string());
        let i = *ix.entry(key).or_insert_with(|| {
            let name = [attr(f[8], "gene_name"), attr(f[8], "gene_id")].into_iter().find(|x| !x.is_empty()).unwrap_or("NA").to_string();
            out.push(AddTx { chrom, strand, id: tid.to_string(), name, exons: Vec::new(), cds: None, start_codon: None, stop_codon: None, protein: String::new() });
            out.len() - 1
        });
        let t = &mut out[i];
        let widen = |c: &mut Option<(i64, i64)>| *c = Some(c.map_or(iv, |(a, b)| (a.min(iv.0), b.max(iv.1))));
        match kind {
            "exon" => t.exons.push(iv),
            "CDS" => {
                widen(&mut t.cds);
                if t.protein.is_empty() {
                    t.protein = attr(f[8], "protein_id").to_string();
                }
            }
            "start_codon" => widen(&mut t.start_codon),
            _ => widen(&mut t.stop_codon),
        }
    }
    out.retain(|t| !t.exons.is_empty());
    for t in out.iter_mut() {
        t.exons.sort_unstable();
        t.exons.dedup();
    }
    Ok(out)
}

/// Counts of a merge
#[derive(Default, Debug)]
pub struct MergeStat {
    pub read: usize,
    pub off_chrom: usize,
    pub same_chain: usize,
    pub single_in_gene: usize,
    pub joined: usize,
    pub new_genes: usize,
    pub in_new_genes: usize,
}

/// Rebuild a gene with transcripts added (their exon chains in coordinates), every per-transcript and per-exon field kept
fn add_to_gene(g: &mut Gene, add: &[&AddTx]) {
    let mut chains: Vec<Vec<(i64, i64)>> = g.txs.iter().map(|t| t.iter().map(|&x| g.exons[x as usize]).collect()).collect();
    for t in add {
        chains.push(t.exons.clone());
    }
    let mut all: Vec<(i64, i64)> = chains.iter().flatten().copied().collect();
    all.sort_unstable();
    all.dedup();
    let mut ids = vec![String::new(); all.len()];
    for (i, e) in g.exons.iter().enumerate() {
        if let Ok(j) = all.binary_search(e) {
            ids[j] = g.exon_ids.get(i).cloned().unwrap_or_default();
        }
    }
    g.txs = chains.iter().map(|c| c.iter().map(|e| all.binary_search(e).unwrap() as u32).collect()).collect();
    g.exons = all;
    g.exon_ids = ids;
    for t in add {
        g.tx_bio.push(if t.coding() { bio::CODING } else if t.id.starts_with("NR_") || t.id.starts_with("XR_") { bio::LNC } else { bio::OTHER });
        g.tx_flags.push(txf::REFSEQ | if t.predicted() { txf::PREDICTED } else { 0 });
        g.tx_cds.push(if t.coding() { t.cds } else { None });
        g.tx_ids.push(t.id.clone());
        g.tx_names.push(t.name.clone());
        g.tx_biotype_names.push(format!("refseq_{}", &t.id[..2.min(t.id.len())]));
        g.tx_protein_ids.push(t.protein.clone());
        g.tx_ccds.push(String::new());
        g.tx_start_codon.push(t.start_codon);
        g.tx_stop_codon.push(t.stop_codon);
    }
    g.reindex();
}

/// Merge `add` into `genes` (see the module doc). `chroms`: the base annotation's chromosomes.
pub fn merge(genes: &mut Vec<Gene>, add: Vec<AddTx>, chroms: &AHashSet<String>) -> MergeStat {
    const BIN: i64 = 1 << 20;
    let mut st = MergeStat { read: add.len(), ..Default::default() };
    // base genes by (chrom, strand, 1 Mb bin)
    let mut bins: AHashMap<(String, u8, i64), Vec<usize>> = AHashMap::new();
    for (i, g) in genes.iter().enumerate() {
        let (s, e) = g.span();
        for b in s / BIN..=(e - 1).max(s) / BIN {
            bins.entry((g.chrom.name().to_string(), g.strand, b)).or_default().push(i);
        }
    }
    // intron chains of the base transcripts, per gene
    let chains: Vec<AHashMap<Vec<(i64, i64)>, Vec<usize>>> = genes
        .iter()
        .map(|g| {
            let mut m: AHashMap<Vec<(i64, i64)>, Vec<usize>> = AHashMap::new();
            for (t, tx) in g.txs.iter().enumerate() {
                if tx.len() >= 2 {
                    m.entry(tx.windows(2).map(|w| (g.exons[w[0] as usize].1, g.exons[w[1] as usize].0)).collect()).or_default().push(t);
                }
            }
            m
        })
        .collect();
    let mut joins: AHashMap<usize, Vec<usize>> = AHashMap::new();
    let mut flag: Vec<(usize, usize)> = Vec::new();
    let mut orphan: Vec<usize> = Vec::new();
    for (k, t) in add.iter().enumerate() {
        if !chroms.contains(&t.chrom) {
            st.off_chrom += 1;
            continue;
        }
        let (s, e) = t.span();
        let mut cand: Vec<usize> = (s / BIN..=(e - 1).max(s) / BIN)
            .flat_map(|b| bins.get(&(t.chrom.clone(), t.strand, b)).cloned().unwrap_or_default())
            .filter(|&i| {
                let (gs, ge) = genes[i].span();
                gs < e && s < ge
            })
            .collect();
        cand.sort_unstable();
        cand.dedup();
        if t.exons.len() < 2 {
            if cand.is_empty() {
                orphan.push(k);
            } else {
                st.single_in_gene += 1;
            }
            continue;
        }
        let ic = t.introns();
        if let Some((i, ts)) = cand.iter().find_map(|&i| chains[i].get(&ic).map(|ts| (i, ts))) {
            for &tt in ts {
                flag.push((i, tt));
            }
            st.same_chain += 1;
            continue;
        }
        let score = |i: usize| -> (usize, i64) {
            let g = &genes[i];
            let shared = ic.iter().map(|&(js, je)| g.by_end.contains_key(&js) as usize + g.by_start.contains_key(&je) as usize).sum();
            let ov: i64 = t.exons.iter().map(|&(a, b)| g.exons.iter().map(|&(x, y)| (b.min(y) - a.max(x)).max(0)).sum::<i64>()).sum();
            (shared, ov)
        };
        match cand.iter().map(|&i| (score(i), std::cmp::Reverse(i))).filter(|(sc, _)| sc.0 > 0 || sc.1 > 0).max() {
            Some((_, std::cmp::Reverse(i))) => {
                joins.entry(i).or_default().push(k);
                st.joined += 1;
            }
            None => orphan.push(k),
        }
    }
    for (i, t) in flag {
        genes[i].tx_flags[t] |= txf::REFSEQ;
    }
    for (i, ks) in &joins {
        let add_t: Vec<&AddTx> = ks.iter().map(|&k| &add[k]).collect();
        add_to_gene(&mut genes[*i], &add_t);
    }
    // the transcripts outside base genes: new genes of exon-overlapping transcripts on a strand
    orphan.sort_by(|&a, &b| (&add[a].chrom, add[a].strand, add[a].span()).cmp(&(&add[b].chrom, add[b].strand, add[b].span())));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &k in &orphan {
        let t = &add[k];
        let fits = groups.last().is_some_and(|gr| {
            let u = &add[gr[0]];
            u.chrom == t.chrom
                && u.strand == t.strand
                && gr.iter().any(|&j| add[j].exons.iter().any(|&(a, b)| t.exons.iter().any(|&(x, y)| a < y && x < b)))
        });
        if fits {
            groups.last_mut().unwrap().push(k);
        } else {
            groups.push(vec![k]);
        }
    }
    for gr in &groups {
        let t0 = &add[gr[0]];
        let start = gr.iter().map(|&k| add[k].span().0).min().unwrap();
        let mut g = Gene {
            id: format!("\"refseq:{}:{}:{}\"", t0.name, t0.chrom, start),
            name: format!("\"{}\"", t0.name),
            chrom: hesjc_util::geom::Chr::of(&t0.chrom),
            strand: t0.strand,
            biotype: if gr.iter().any(|&k| add[k].coding()) { bio::CODING } else { bio::LNC },
            biotype_name: "refseq".into(),
            ..Default::default()
        };
        let add_t: Vec<&AddTx> = gr.iter().map(|&k| &add[k]).collect();
        add_to_gene(&mut g, &add_t);
        // main transcript: the longest CDS, then the longest
        let n = g.txs.len();
        let len = |t: usize| g.txs[t].iter().map(|&x| g.exons[x as usize].1 - g.exons[x as usize].0).sum::<i64>();
        let cds = |t: usize| g.tx_cds[t].map_or(0, |(a, b)| b - a);
        g.main_tx = (0..n).max_by_key(|&t| (cds(t), len(t), std::cmp::Reverse(t))).map(|t| t as u32);
        genes.push(g);
        st.new_genes += 1;
        st.in_new_genes += gr.len();
    }
    genes.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.exons[0].0.cmp(&b.exons[0].0)).then(a.id.cmp(&b.id)));
    st
}
