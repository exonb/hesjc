//! The jcdb file (v6): gene models in blocks of fixed little-endian records, each block deflated on its own, behind an
//! uncompressed index; no serialisation library.
//!
//! ```text
//! header (64 bytes)  magic[8] fingerprint u64 build u32 min_reader u32 n_chrom u32 n_gene u32 n_block u32 index_len u64
//!                    content u64 n_tx u32 (rest 0)
//! index              source (u32 len + bytes) | chromosomes (u16 len + bytes each)
//!                    | blocks: chrom u32, start u32, end u32, gene_first u32, n_gene u32, tx_first u32, offset u64, packed u32, raw u32
//!                    | names: n u32, then (key off u32, key len u16, gene u32) sorted by key, then the key bytes
//!                      (upper-case gene name and gene id without quotes)
//! blocks             deflate(raw); raw = counts (gene, transcript, exon, link u32; strings u32), then the records:
//!   gene  id s, name s, biotype s, chrom u32, strand u8, biotype u8, main_tx u32, tx_first u32, n_tx u32, ex_first u32, n_ex u32
//!   exon  start u32, end u32, exon_id s
//!   tx    id s, name s, biotype s, protein s, ccds s, biotype u8, flags u8, cds 2 u32, start codon 2 u32, stop codon 2 u32,
//!         link_first u32, n_link u32
//!   link  exon index in the gene u32 (transcripts list their exons in ascending order)
//!   then the block's strings; `s` = (offset u32, length u16) into them. Positions 0-based, half-open; u32::MAX = none.
//! ```
//! Gene ids are row numbers (genes sorted by chromosome, start, id); tx ids are global: the transcripts of earlier genes
//! plus the index within the gene. `content` identifies the gene models (`JcDb::content_fp`), whatever file they came from.
//! Reading a gene by name or position inflates one block; `JcDb::load` inflates all blocks in parallel.
use super::fasta::read_at;
use super::gtf::Gene;
use anyhow::{anyhow, bail, Context, Result};
use std::fs::File;
use std::path::Path;

const HEAD: usize = 64;
const GENES_PER_BLOCK: usize = 256;
const NONE: u32 = u32::MAX;

struct W {
    b: Vec<u8>,
}
impl W {
    fn u8(&mut self, x: u8) {
        self.b.push(x);
    }
    fn u16(&mut self, x: u16) {
        self.b.extend_from_slice(&x.to_le_bytes());
    }
    fn u32(&mut self, x: u32) {
        self.b.extend_from_slice(&x.to_le_bytes());
    }
    fn u64(&mut self, x: u64) {
        self.b.extend_from_slice(&x.to_le_bytes());
    }
    fn pos(&mut self, x: i64) -> Result<()> {
        self.u32(u32::try_from(x).map_err(|_| anyhow!("position {} beyond u32", x))?);
        Ok(())
    }
    fn span(&mut self, x: Option<(i64, i64)>) -> Result<()> {
        match x {
            Some((s, e)) => {
                self.pos(s)?;
                self.pos(e)
            }
            None => {
                self.u32(NONE);
                self.u32(NONE);
                Ok(())
            }
        }
    }
}

/// string area of a block: `s` fields point into it
struct Pool {
    b: Vec<u8>,
}
impl Pool {
    fn put(&mut self, w: &mut W, s: &str) -> Result<()> {
        let n = u16::try_from(s.len()).map_err(|_| anyhow!("string of {} bytes", s.len()))?;
        w.u32(self.b.len() as u32);
        w.u16(n);
        self.b.extend_from_slice(s.as_bytes());
        Ok(())
    }
}

struct R<'a> {
    b: &'a [u8],
    i: usize,
}
impl<'a> R<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let e = self.i.checked_add(n).filter(|&e| e <= self.b.len()).ok_or_else(|| anyhow!("jcdb: record past the end"))?;
        let s = &self.b[self.i..e];
        self.i = e;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn span(&mut self) -> Result<Option<(i64, i64)>> {
        let (s, e) = (self.u32()?, self.u32()?);
        Ok((s != NONE).then_some((s as i64, e as i64)))
    }
    fn s(&mut self, pool: &[u8]) -> Result<String> {
        let (o, n) = (self.u32()? as usize, self.u16()? as usize);
        let v = pool.get(o..o + n).ok_or_else(|| anyhow!("jcdb: string past the end"))?;
        Ok(String::from_utf8_lossy(v).into_owned())
    }
}

/// One block of the index.
#[derive(Clone, Debug)]
pub struct Block {
    pub chrom: u32,
    pub start: u32,
    pub end: u32,
    pub gene_first: u32,
    pub n_gene: u32,
    pub tx_first: u32,
    off: u64,
    packed: u32,
    raw: u32,
}

/// The gene models of a block as raw bytes.
fn block_raw(genes: &[Gene], chrom: u32) -> Result<Vec<u8>> {
    let n_tx: usize = genes.iter().map(|g| g.txs.len()).sum();
    let n_ex: usize = genes.iter().map(|g| g.exons.len()).sum();
    let n_link: usize = genes.iter().map(|g| g.txs.iter().map(|t| t.len()).sum::<usize>()).sum();
    let (mut gw, mut ew, mut tw, mut lw) = (W { b: Vec::new() }, W { b: Vec::new() }, W { b: Vec::new() }, W { b: Vec::new() });
    let mut p = Pool { b: Vec::new() };
    let (mut tx0, mut ex0, mut l0) = (0u32, 0u32, 0u32);
    let txt = |v: &Vec<String>, i: usize| v.get(i).cloned().unwrap_or_default();
    for g in genes {
        p.put(&mut gw, &g.id)?;
        p.put(&mut gw, &g.name)?;
        p.put(&mut gw, &g.biotype_name)?;
        gw.u32(chrom);
        gw.u8(g.strand);
        gw.u8(g.biotype);
        gw.u32(g.main_tx.unwrap_or(NONE));
        gw.u32(tx0);
        gw.u32(g.txs.len() as u32);
        gw.u32(ex0);
        gw.u32(g.exons.len() as u32);
        for (i, &(s, e)) in g.exons.iter().enumerate() {
            ew.pos(s)?;
            ew.pos(e)?;
            p.put(&mut ew, &txt(&g.exon_ids, i))?;
        }
        for (t, tx) in g.txs.iter().enumerate() {
            p.put(&mut tw, &txt(&g.tx_ids, t))?;
            p.put(&mut tw, &txt(&g.tx_names, t))?;
            p.put(&mut tw, &txt(&g.tx_biotype_names, t))?;
            p.put(&mut tw, &txt(&g.tx_protein_ids, t))?;
            p.put(&mut tw, &txt(&g.tx_ccds, t))?;
            tw.u8(g.tx_bio.get(t).copied().unwrap_or(0));
            tw.u8(g.tx_flags.get(t).copied().unwrap_or(0));
            tw.span(g.tx_cds.get(t).copied().flatten())?;
            tw.span(g.tx_start_codon.get(t).copied().flatten())?;
            tw.span(g.tx_stop_codon.get(t).copied().flatten())?;
            tw.u32(l0);
            tw.u32(tx.len() as u32);
            for &x in tx {
                lw.u32(x);
            }
            l0 += tx.len() as u32;
        }
        tx0 += g.txs.len() as u32;
        ex0 += g.exons.len() as u32;
    }
    let mut w = W { b: Vec::with_capacity(20 + gw.b.len() + ew.b.len() + tw.b.len() + lw.b.len() + p.b.len()) };
    for n in [genes.len(), n_tx, n_ex, n_link, p.b.len()] {
        w.u32(n as u32);
    }
    for part in [gw.b, ew.b, tw.b, lw.b, p.b] {
        w.b.extend(part);
    }
    Ok(w.b)
}

/// The gene models of a block back from raw bytes.
fn block_genes(raw: &[u8], chroms: &[String]) -> Result<Vec<Gene>> {
    let mut r = R { b: raw, i: 0 };
    let (ng, nt, ne, nl, ns) = (r.u32()? as usize, r.u32()? as usize, r.u32()? as usize, r.u32()? as usize, r.u32()? as usize);
    const GREC: usize = 3 * 6 + 4 + 2 + 5 * 4;
    const EREC: usize = 8 + 6;
    const TREC: usize = 5 * 6 + 2 + 6 * 4 + 8;
    let (g0, e0, t0, l0) = (20, 20 + ng * GREC, 20 + ng * GREC + ne * EREC, 20 + ng * GREC + ne * EREC + nt * TREC);
    let s0 = l0 + nl * 4;
    let pool = raw.get(s0..s0 + ns).ok_or_else(|| anyhow!("jcdb: block shorter than its counts"))?;
    let mut ex = R { b: raw, i: e0 };
    let mut tx = R { b: raw, i: t0 };
    let links = R { b: raw, i: l0 };
    let mut out = Vec::with_capacity(ng);
    r.i = g0;
    for _ in 0..ng {
        let mut g = Gene { id: r.s(pool)?, name: r.s(pool)?, biotype_name: r.s(pool)?, ..Default::default() };
        let c = r.u32()? as usize;
        g.chrom = hesjc_util::geom::Chr::of(chroms.get(c).ok_or_else(|| anyhow!("jcdb: chromosome {} not in the table", c))?);
        g.strand = r.u8()?;
        g.biotype = r.u8()?;
        let main = r.u32()?;
        g.main_tx = (main != NONE).then_some(main);
        let (_tf, ntx, _ef, nex) = (r.u32()?, r.u32()? as usize, r.u32()?, r.u32()? as usize);
        for _ in 0..nex {
            let (s, e) = (ex.u32()? as i64, ex.u32()? as i64);
            g.exons.push((s, e));
            g.exon_ids.push(ex.s(pool)?);
        }
        for _ in 0..ntx {
            g.tx_ids.push(tx.s(pool)?);
            g.tx_names.push(tx.s(pool)?);
            g.tx_biotype_names.push(tx.s(pool)?);
            g.tx_protein_ids.push(tx.s(pool)?);
            g.tx_ccds.push(tx.s(pool)?);
            g.tx_bio.push(tx.u8()?);
            g.tx_flags.push(tx.u8()?);
            g.tx_cds.push(tx.span()?);
            g.tx_start_codon.push(tx.span()?);
            g.tx_stop_codon.push(tx.span()?);
            let (lf, ln) = (tx.u32()? as usize, tx.u32()? as usize);
            let mut lr = R { b: links.b, i: l0 + lf * 4 };
            g.txs.push((0..ln).map(|_| lr.u32()).collect::<Result<_>>()?);
        }
        g.reindex();
        out.push(g);
    }
    Ok(out)
}

/// Write the jcdb file of `genes` (sorted by chromosome and start).
pub fn write(path: &Path, magic: &[u8; 8], fingerprint: u64, content: u64, min_reader: u32, source: &str, chroms: &[String], genes: &[Gene]) -> Result<()> {
    let cix: he_hash::AHashMap<&str, u32> = chroms.iter().enumerate().map(|(i, c)| (c.as_str(), i as u32)).collect();
    // blocks: consecutive genes of one chromosome, at most GENES_PER_BLOCK
    let mut cuts: Vec<(usize, usize, u32)> = Vec::new();
    let mut i = 0;
    while i < genes.len() {
        let c = *cix.get(genes[i].chrom.name()).ok_or_else(|| anyhow!("gene chromosome not in the table"))?;
        let mut j = i + 1;
        while j < genes.len() && j - i < GENES_PER_BLOCK && genes[j].chrom.name() == genes[i].chrom.name() {
            j += 1;
        }
        cuts.push((i, j, c));
        i = j;
    }
    let packed: Vec<(Vec<u8>, usize)> = he_par::map(&cuts, |&(a, b, c)| -> Result<(Vec<u8>, usize)> {
            let raw = block_raw(&genes[a..b], c)?;
            let n = raw.len();
            Ok((hesjc_util::util::codec::deflate(&raw)?, n))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let mut idx = W { b: Vec::new() };
    idx.u32(source.len() as u32);
    idx.b.extend_from_slice(source.as_bytes());
    for c in chroms {
        idx.u16(c.len() as u16);
        idx.b.extend_from_slice(c.as_bytes());
    }
    // names
    let mut keys: Vec<(String, u32)> = Vec::new();
    for (gi, g) in genes.iter().enumerate() {
        keys.push((g.name_clean().to_ascii_uppercase(), gi as u32));
        if g.id_clean().to_ascii_uppercase() != g.name_clean().to_ascii_uppercase() {
            keys.push((g.id_clean().to_ascii_uppercase(), gi as u32));
        }
    }
    keys.sort();
    let block_tab = 40 * cuts.len();
    let names_len = 4 + keys.len() * 10 + keys.iter().map(|k| k.0.len()).sum::<usize>();
    let index_len = idx.b.len() + block_tab + names_len;
    let mut off = (HEAD + index_len) as u64;
    let mut tx_first = 0u32;
    for (k, &(a, b, c)) in cuts.iter().enumerate() {
        let (s, e) = genes[a..b].iter().map(|g| g.span()).fold((i64::MAX, 0), |x, y| (x.0.min(y.0), x.1.max(y.1)));
        idx.u32(c);
        idx.pos(s)?;
        idx.pos(e)?;
        idx.u32(a as u32);
        idx.u32((b - a) as u32);
        idx.u32(tx_first);
        tx_first += genes[a..b].iter().map(|g| g.txs.len() as u32).sum::<u32>();
        idx.u64(off);
        idx.u32(packed[k].0.len() as u32);
        idx.u32(packed[k].1 as u32);
        off += packed[k].0.len() as u64;
    }
    idx.u32(keys.len() as u32);
    let mut ko = 0u32;
    for (k, g) in &keys {
        idx.u32(ko);
        idx.u16(k.len() as u16);
        idx.u32(*g);
        ko += k.len() as u32;
    }
    for (k, _) in &keys {
        idx.b.extend_from_slice(k.as_bytes());
    }
    debug_assert_eq!(idx.b.len(), index_len);
    let mut h = W { b: Vec::with_capacity(HEAD) };
    h.b.extend_from_slice(magic);
    h.u64(fingerprint);
    h.u32(hesjc_util::build_info::build());
    h.u32(min_reader);
    h.u32(chroms.len() as u32);
    h.u32(genes.len() as u32);
    h.u32(cuts.len() as u32);
    h.u64(index_len as u64);
    h.u64(content);
    h.u32(tx_first);
    h.b.resize(HEAD, 0);
    let mut out = h.b;
    out.extend(idx.b);
    for (p, _) in packed {
        out.extend(p);
    }
    hesjc_util::util::codec::write_atomic(path, &out)
}

/// An open jcdb: the index in memory, blocks read on demand.
pub struct JcFile {
    file: File,
    pub fingerprint: u64,
    pub build: u32,
    pub min_reader: u32,
    pub source: String,
    pub chroms: Vec<String>,
    pub n_gene: u32,
    pub n_tx: u32,
    /// identity of the gene models (`JcDb::content_fp`)
    pub content: u64,
    pub blocks: Vec<Block>,
    names: Vec<(u32, u16, u32)>,
    keys: Vec<u8>,
}

impl JcFile {
    pub fn open(path: &Path, magic: &[u8; 8]) -> Result<JcFile> {
        let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut head = [0u8; HEAD];
        read_at(&file, &mut head, 0).with_context(|| format!("read {}", path.display()))?;
        if &head[..8] != magic {
            bail!("{}: not a jcdb of this version (rebuild it from the GTF: hesjc jcdb)", path.display());
        }
        let mut r = R { b: &head, i: 8 };
        let (fingerprint, build, min_reader) = (r.u64()?, r.u32()?, r.u32()?);
        let (nc, ng, nb, il) = (r.u32()?, r.u32()?, r.u32()?, r.u64()? as usize);
        let (content, n_tx) = (r.u64()?, r.u32()?);
        let mut ib = vec![0u8; il];
        read_at(&file, &mut ib, HEAD as u64)?;
        let mut r = R { b: &ib, i: 0 };
        let sl = r.u32()? as usize;
        let source = String::from_utf8_lossy(r.take(sl)?).into_owned();
        let chroms = (0..nc)
            .map(|_| -> Result<String> {
                let n = r.u16()? as usize;
                Ok(String::from_utf8_lossy(r.take(n)?).into_owned())
            })
            .collect::<Result<_>>()?;
        let blocks = (0..nb)
            .map(|_| -> Result<Block> {
                Ok(Block { chrom: r.u32()?, start: r.u32()?, end: r.u32()?, gene_first: r.u32()?, n_gene: r.u32()?, tx_first: r.u32()?, off: r.u64()?, packed: r.u32()?, raw: r.u32()? })
            })
            .collect::<Result<_>>()?;
        let nn = r.u32()? as usize;
        let names = (0..nn).map(|_| -> Result<(u32, u16, u32)> { Ok((r.u32()?, r.u16()?, r.u32()?)) }).collect::<Result<_>>()?;
        let keys = r.b[r.i..].to_vec();
        Ok(JcFile { file, fingerprint, build, min_reader, source, chroms, n_gene: ng, n_tx, content, blocks, names, keys })
    }

    /// The genes with ids `ids` (ascending), each block inflated once: the join of a subset of gene ids.
    pub fn genes(&self, ids: &[u32]) -> Result<Vec<Gene>> {
        let mut out = Vec::with_capacity(ids.len());
        let mut i = 0;
        while i < ids.len() {
            let k = self.block_of(ids[i]);
            let b = &self.blocks[k];
            let genes = self.block(k)?;
            while i < ids.len() && ids[i] < b.gene_first + b.n_gene {
                out.push(genes[(ids[i] - b.gene_first) as usize].clone());
                i += 1;
            }
        }
        Ok(out)
    }

    /// Gene id and index within the gene of the global tx id `t`.
    pub fn tx_gene(&self, t: u32) -> Result<(u32, u32)> {
        let k = self.blocks.partition_point(|b| b.tx_first <= t).saturating_sub(1);
        let b = &self.blocks[k];
        let mut t0 = b.tx_first;
        for (i, g) in self.block(k)?.iter().enumerate() {
            let n = g.txs.len() as u32;
            if t < t0 + n {
                return Ok((b.gene_first + i as u32, t - t0));
            }
            t0 += n;
        }
        bail!("jcdb: tx id {} out of range", t)
    }

    /// The genes of block `k`.
    pub fn block(&self, k: usize) -> Result<Vec<Gene>> {
        let b = &self.blocks[k];
        let mut z = vec![0u8; b.packed as usize];
        read_at(&self.file, &mut z, b.off)?;
        let raw = hesjc_util::util::codec::inflate(&z)?;
        if raw.len() != b.raw as usize {
            bail!("jcdb: block {} inflates to {} bytes, {} expected", k, raw.len(), b.raw);
        }
        block_genes(&raw, &self.chroms)
    }

    /// Every gene, blocks inflated in parallel, in file order.
    pub fn all(&self) -> Result<Vec<Gene>> {
        let v: Vec<Vec<Gene>> = he_par::map_range(self.blocks.len(), |k| self.block(k)).into_iter().collect::<Result<_>>()?;
        Ok(v.into_iter().flatten().collect())
    }

    fn block_of(&self, gene: u32) -> usize {
        self.blocks.partition_point(|b| b.gene_first + b.n_gene <= gene)
    }

    /// Genes whose name or id is `key` (any case).
    pub fn by_name(&self, key: &str) -> Result<Vec<Gene>> {
        let k = key.trim_matches('"').to_ascii_uppercase();
        let key = |&(o, n, _): &(u32, u16, u32)| -> &[u8] { &self.keys[o as usize..o as usize + n as usize] };
        let at = |i: usize| key(&self.names[i]);
        let lo = self.names.partition_point(|x| key(x) < k.as_bytes());
        let mut out = Vec::new();
        let mut i = lo;
        while i < self.names.len() && at(i) == k.as_bytes() {
            let g = self.names[i].2;
            let b = self.block_of(g);
            let genes = self.block(b)?;
            out.push(genes[(g - self.blocks[b].gene_first) as usize].clone());
            i += 1;
        }
        Ok(out)
    }

    /// Genes overlapping [s, e) on chromosome `chrom` (normalised name).
    pub fn overlapping(&self, chrom: &str, s: i64, e: i64) -> Result<Vec<Gene>> {
        let Some(c) = self.chroms.iter().position(|x| x == chrom) else { return Ok(Vec::new()) };
        let mut out = Vec::new();
        for (k, b) in self.blocks.iter().enumerate() {
            if b.chrom == c as u32 && (b.start as i64) < e && s < b.end as i64 {
                out.extend(self.block(k)?.into_iter().filter(|g| {
                    let (gs, ge) = g.span();
                    gs < e && s < ge
                }));
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_round_trip_and_random_access() {
        let mk = |id: &str, chrom: &str, s: i64| {
            let mut g = Gene {
                id: format!("\"{id}\""),
                name: format!("\"N{id}\""),
                chrom: hesjc_util::geom::Chr::of(chrom),
                strand: b'+',
                exons: vec![(s, s + 10), (s + 20, s + 30)],
                exon_ids: vec!["E1".into(), String::new()],
                txs: vec![vec![0, 1], vec![1]],
                tx_bio: vec![1, 2],
                tx_flags: vec![4, 0],
                tx_cds: vec![Some((s + 2, s + 25)), None],
                tx_ids: vec!["T1".into(), "T2".into()],
                tx_names: vec!["N-201".into(), "N-202".into()],
                tx_biotype_names: vec!["protein_coding".into(), "nonsense_mediated_decay".into()],
                tx_protein_ids: vec!["P1".into(), String::new()],
                tx_ccds: vec!["CCDS1".into(), String::new()],
                tx_start_codon: vec![Some((s + 2, s + 5)), None],
                tx_stop_codon: vec![Some((s + 25, s + 28)), None],
                main_tx: Some(0),
                biotype_name: "protein_coding".into(),
                ..Default::default()
            };
            g.reindex();
            g
        };
        let genes: Vec<Gene> = (0..600).map(|i| mk(&format!("G{i}"), if i < 400 { "chr1" } else { "chr2" }, i * 100)).collect();
        let chroms = vec!["chr1".to_string(), "chr2".to_string()];
        let dir = std::env::temp_dir().join(format!("hesjc_jcfile_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("x.jcdb");
        write(&p, b"TESTJCDB", 7, 9, 1, "src", &chroms, &genes).unwrap();
        let f = JcFile::open(&p, b"TESTJCDB").unwrap();
        assert_eq!((f.fingerprint, f.n_gene, f.blocks.len()), (7, 600, 3));
        let all = f.all().unwrap();
        assert_eq!(all.len(), 600);
        for (a, b) in all.iter().zip(&genes) {
            assert_eq!((&a.id, &a.name, a.chrom.name(), a.strand, &a.exons, &a.txs), (&b.id, &b.name, b.chrom.name(), b.strand, &b.exons, &b.txs));
            assert_eq!((&a.exon_ids, &a.tx_ids, &a.tx_names, &a.tx_protein_ids, &a.tx_ccds), (&b.exon_ids, &b.tx_ids, &b.tx_names, &b.tx_protein_ids, &b.tx_ccds));
            assert_eq!((&a.tx_cds, &a.tx_start_codon, &a.tx_stop_codon, a.main_tx, &a.tx_flags, &a.exon_flags), (&b.tx_cds, &b.tx_start_codon, &b.tx_stop_codon, b.main_tx, &b.tx_flags, &b.exon_flags));
        }
        assert_eq!(f.by_name("ng450").unwrap()[0].id, "\"G450\"");
        assert_eq!(f.by_name("G7").unwrap()[0].name, "\"NG7\"");
        assert!(f.by_name("nope").unwrap().is_empty());
        let ov = f.overlapping("chr2", 45_005, 45_021).unwrap();
        assert_eq!(ov.iter().map(|g| g.id.as_str()).collect::<Vec<_>>(), vec!["\"G450\""]);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
