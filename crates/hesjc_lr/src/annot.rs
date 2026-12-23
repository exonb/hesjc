//! Annotation for the long-read pipe, from a GTF or a `.jcdb`: genes, the distinct intron chains of their transcripts
//! (isoform units) and the junction / splice-site sets used to classify junctions.
use he_hash::AHashMap;
use hesjc_core::indexer::jcdb::JcDb;
use anyhow::{bail, Context, Result};
use std::io::BufRead;
use std::path::Path;

/// Annotation class of a junction (devdoc/SPEC_LR.md §3).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum JClass {
    Annotated,
    /// both sites annotated, new combination
    NovelPair,
    /// one site annotated
    OneSided,
    /// no site annotated
    TwoSided,
}

impl JClass {
    pub fn name(self) -> &'static str {
        match self {
            JClass::Annotated => "annotated",
            JClass::NovelPair => "novel_pair",
            JClass::OneSided => "one_sided",
            JClass::TwoSided => "two_sided",
        }
    }
}

/// One distinct intron chain of a gene (single-exon transcripts: the empty chain).
#[derive(Clone, Debug)]
pub struct Unit {
    pub chain: Vec<(i64, i64)>,
    pub tx: Vec<String>,
    /// start and end of each of these transcripts
    pub ends: Vec<(i64, i64)>,
    /// exons of the first transcript with this chain (0-based half-open, genomic order)
    pub exons: Vec<(i64, i64)>,
}

#[derive(Clone, Debug)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub cid: u32,
    pub strand: u8,
    pub start: i64,
    pub end: i64,
    pub biotype: String,
    pub units: Vec<Unit>,
    /// unique exons, sorted
    pub exons: Vec<(i64, i64)>,
}

#[derive(Default)]
pub struct Annot {
    pub chroms: Vec<String>,
    pub chrom_ix: AHashMap<String, u32>,
    pub genes: Vec<Gene>,
    /// per chromosome: (start, end, gene) sorted by start, with the running maximum end
    by_chrom: Vec<(Vec<(i64, i64, u32)>, Vec<i64>)>,
    /// annotated junction -> strand mask (1 '+', 2 '-')
    pub junc: AHashMap<(u32, i64, i64), u8>,
    /// left site (intron start) / right site (intron end) -> strand mask
    pub left: AHashMap<(u32, i64), u8>,
    pub right: AHashMap<(u32, i64), u8>,
    /// per chromosome the annotated junctions sorted by start (for snapping)
    pub junc_sorted: Vec<Vec<(i64, i64)>>,
    /// annotated exon (chromosome, start, end) -> exon_id
    pub exon_id: AHashMap<(u32, i64, i64), String>,
}

fn attr<'a>(a: &'a str, key: &str) -> Option<&'a str> {
    let p = a.find(&format!("{} \"", key))?;
    let r = &a[p + key.len() + 2..];
    Some(&r[..r.find('"')?])
}

fn smask(strand: u8) -> u8 {
    match strand {
        b'+' => 1,
        b'-' => 2,
        _ => 3,
    }
}

impl Annot {
    pub fn from_gtf(path: &Path) -> Result<Annot> {
        let rd = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut a = Annot::default();
        // gene -> tx -> exons
        struct G {
            name: String,
            biotype: String,
            cid: u32,
            strand: u8,
            tx: AHashMap<String, Vec<(i64, i64)>>,
            order: Vec<String>,
        }
        let mut genes: AHashMap<String, G> = AHashMap::new();
        let mut gorder: Vec<String> = Vec::new();
        for line in rd.lines() {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if f.len() < 9 || f[2] != "exon" {
                continue;
            }
            let (Some(gid), Some(tid)) = (attr(f[8], "gene_id"), attr(f[8], "transcript_id")) else { continue };
            let s: i64 = f[3].parse::<i64>()? - 1;
            let e: i64 = f[4].parse()?;
            let cid = match a.chrom_ix.get(f[0]) {
                Some(&c) => c,
                None => {
                    a.chroms.push(f[0].to_string());
                    a.chrom_ix.insert(f[0].to_string(), a.chroms.len() as u32 - 1);
                    a.chroms.len() as u32 - 1
                }
            };
            let strand = f[6].as_bytes().first().copied().unwrap_or(b'.');
            let g = genes.entry(gid.to_string()).or_insert_with(|| {
                gorder.push(gid.to_string());
                G { name: attr(f[8], "gene_name").unwrap_or("NA").to_string(), biotype: attr(f[8], "gene_biotype").unwrap_or("").to_string(), cid, strand, tx: AHashMap::new(), order: Vec::new() }
            });
            let t = g.tx.entry(tid.to_string()).or_insert_with(|| {
                g.order.push(tid.to_string());
                Vec::new()
            });
            t.push((s, e));
            if let Some(id) = attr(f[8], "exon_id") {
                a.exon_id.entry((cid, s, e)).or_insert_with(|| id.to_string());
            }
        }
        if genes.is_empty() {
            bail!("{}: no exon lines with gene_id and transcript_id", path.display());
        }
        for gid in &gorder {
            let g = genes.remove(gid).unwrap();
            let txs: Vec<(String, Vec<(i64, i64)>)> = g.order.iter().map(|t| (t.clone(), g.tx[t].clone())).collect();
            a.add_gene(gid.clone(), g.name, g.biotype, g.cid, g.strand, txs);
        }
        a.index();
        Ok(a)
    }

    /// The annotation of a `.jcdb` (its exons have no ids).
    pub fn from_jcdb(db: &JcDb) -> Annot {
        let bare = |s: &str| s.trim_matches('"').to_string();
        let mut a = Annot::default();
        for g in &db.genes {
            let chrom = g.chrom.to_string();
            let cid = match a.chrom_ix.get(&chrom) {
                Some(&c) => c,
                None => {
                    let c = a.chroms.len() as u32;
                    a.chroms.push(chrom.clone());
                    a.chrom_ix.insert(chrom, c);
                    c
                }
            };
            let txs = g.txs.iter().zip(&g.tx_ids).map(|(t, id)| (id.clone(), t.iter().map(|&e| g.exons[e as usize]).collect())).collect();
            a.add_gene(bare(&g.id), bare(&g.name), g.biotype_name.clone(), cid, g.strand, txs);
        }
        a.index();
        a
    }

    /// One gene with its transcripts (id, exons), `index` to follow the last.
    fn add_gene(&mut self, id: String, name: String, biotype: String, cid: u32, strand: u8, txs: Vec<(String, Vec<(i64, i64)>)>) {
        let mut units: Vec<Unit> = Vec::new();
        let mut gex: Vec<(i64, i64)> = Vec::new();
        for (tid, mut ex) in txs {
            ex.sort_unstable();
            gex.extend(ex.iter().copied());
            let chain: Vec<(i64, i64)> = ex.windows(2).map(|w| (w[0].1, w[1].0)).filter(|x| x.1 > x.0).collect();
            for &(js, je) in &chain {
                *self.junc.entry((cid, js, je)).or_insert(0) |= smask(strand);
                *self.left.entry((cid, js)).or_insert(0) |= smask(strand);
                *self.right.entry((cid, je)).or_insert(0) |= smask(strand);
            }
            let Some(end) = ex.last().map(|x| (ex[0].0, x.1)) else { continue };
            match units.iter_mut().find(|u| u.chain == chain) {
                Some(u) => {
                    u.tx.push(tid);
                    u.ends.push(end);
                }
                None => units.push(Unit { chain, tx: vec![tid], ends: vec![end], exons: ex }),
            }
        }
        if gex.is_empty() {
            return;
        }
        gex.sort_unstable();
        gex.dedup();
        let (start, end) = (gex[0].0, gex.iter().map(|x| x.1).max().unwrap_or(0));
        self.genes.push(Gene { id, name, cid, strand, start, end, biotype, units, exons: gex });
    }

    /// The genes and the junctions by chromosome.
    fn index(&mut self) {
        self.by_chrom = vec![(Vec::new(), Vec::new()); self.chroms.len()];
        for (gi, g) in self.genes.iter().enumerate() {
            self.by_chrom[g.cid as usize].0.push((g.start, g.end, gi as u32));
        }
        for v in &mut self.by_chrom {
            v.0.sort_unstable();
            let mut m = i64::MIN;
            v.1 = v.0.iter().map(|x| {
                m = m.max(x.1);
                m
            }).collect();
        }
        let mut js: Vec<(u32, i64, i64)> = self.junc.keys().copied().collect();
        js.sort_unstable();
        self.junc_sorted = vec![Vec::new(); self.chroms.len()];
        for (c, s, e) in js {
            self.junc_sorted[c as usize].push((s, e));
        }
    }

    /// Chromosome id of a BAM reference name (the GTF may or may not use the `chr` prefix).
    pub fn cid_of(&self, name: &str) -> Option<u32> {
        if let Some(&c) = self.chrom_ix.get(name) {
            return Some(c);
        }
        if let Some(n) = name.strip_prefix("chr") {
            return self.chrom_ix.get(n).copied();
        }
        self.chrom_ix.get(&format!("chr{}", name)).copied()
    }

    /// Genes whose span overlaps [s, e).
    pub fn genes_overlapping(&self, cid: u32, s: i64, e: i64) -> Vec<u32> {
        let (v, mx) = &self.by_chrom[cid as usize];
        let hi = v.partition_point(|x| x.0 < e);
        let mut out = Vec::new();
        let mut i = hi;
        while i > 0 {
            i -= 1;
            if mx[i] <= s {
                break;
            }
            if v[i].1 > s {
                out.push(v[i].2);
            }
        }
        out
    }

    /// Classify an intron (0-based half-open) on `strand` (0 = either).
    pub fn classify(&self, cid: u32, js: i64, je: i64, strand: u8) -> JClass {
        let sm = match strand {
            1 => 1,
            2 => 2,
            _ => 3,
        };
        if self.junc.get(&(cid, js, je)).map_or(false, |m| m & sm != 0) {
            return JClass::Annotated;
        }
        let l = self.left.get(&(cid, js)).map_or(false, |m| m & sm != 0);
        let r = self.right.get(&(cid, je)).map_or(false, |m| m & sm != 0);
        match (l, r) {
            (true, true) => JClass::NovelPair,
            (false, false) => JClass::TwoSided,
            _ => JClass::OneSided,
        }
    }

    /// The annotated junction nearest to (js, je) with both ends within `win` bp (not equal to it), by total shift.
    pub fn snap(&self, cid: u32, js: i64, je: i64, win: i64) -> Option<(i64, i64)> {
        let v = &self.junc_sorted[cid as usize];
        let lo = v.partition_point(|x| x.0 < js - win);
        let mut best: Option<(i64, (i64, i64))> = None;
        for &(s, e) in &v[lo..] {
            if s > js + win {
                break;
            }
            if (e - je).abs() <= win && (s, e) != (js, je) {
                let d = (s - js).abs() + (e - je).abs();
                if best.map_or(true, |b| d < b.0) {
                    best = Some((d, (s, e)));
                }
            }
        }
        best.map(|b| b.1)
    }
}

/// How far the junctions of a read aligned with the splice signals of the wrong strand lie from the true ones (bp, each end).
const FLIP_WIN: i64 = 10;

impl Annot {
    /// The annotated junction of a strand (`smask` bit) nearest to (js, je), both ends within `win` bp; itself if annotated.
    fn near(&self, cid: u32, js: i64, je: i64, win: i64, strand: u8) -> Option<(i64, i64)> {
        let v = &self.junc_sorted[cid as usize];
        v[v.partition_point(|x| x.0 < js - win)..]
            .iter()
            .take_while(|x| x.0 <= js + win)
            .filter(|x| (x.1 - je).abs() <= win && self.junc[&(cid, x.0, x.1)] & strand != 0)
            .min_by_key(|x| ((x.0 - js).abs() + (x.1 - je).abs(), **x))
            .copied()
    }

    /// A chain the aligner put on the wrong strand: its introns end at chance splice signals of that strand, a few bases off the
    /// introns of a gene on the other one. No junction is near an annotated one of its own strand, at least half are near one of
    /// the other: the other strand, and the junctions moved to the annotated ones. None: the strand stands.
    pub fn flipped(&self, cid: u32, strand: u8, j: &[(i64, i64)]) -> Option<(u8, Vec<(i64, i64)>)> {
        if strand == 0 || j.iter().any(|x| self.near(cid, x.0, x.1, FLIP_WIN, strand).is_some()) {
            return None;
        }
        let other = 3 - strand;
        let mut n = 0;
        let v = j
            .iter()
            .map(|x| {
                let a = self.near(cid, x.0, x.1, FLIP_WIN, other);
                n += a.is_some() as usize;
                a.unwrap_or(*x)
            })
            .collect();
        (2 * n >= j.len()).then_some((other, v))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gtf() -> String {
        let mut s = String::new();
        let l = |tx: &str, st: u32, en: u32| format!("1\tt\texon\t{}\t{}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"{}\"; gene_name \"g\";\n", st, en, tx);
        s += &l("T1", 101, 200);
        s += &l("T1", 301, 400);
        s += &l("T1", 501, 600);
        s += &l("T2", 101, 200);
        s += &l("T2", 501, 600);
        s += &l("T3", 101, 200);
        s += &l("T3", 301, 400);
        s += &l("T3", 501, 600);
        s
    }

    #[test]
    fn parse_units_and_classes() {
        let p = std::env::temp_dir().join(format!("hesjc_lr_t_{}.gtf", std::process::id()));
        std::fs::write(&p, gtf()).unwrap();
        let a = Annot::from_gtf(&p).unwrap();
        let _ = std::fs::remove_file(&p);
        assert_eq!(a.genes.len(), 1);
        let g = &a.genes[0];
        // T1 and T3 share their intron chain: one unit "T1|T3"
        assert_eq!(g.units.len(), 2);
        assert_eq!(g.units[0].tx, vec!["T1".to_string(), "T3".to_string()]);
        assert_eq!(g.units[0].chain, vec![(200, 300), (400, 500)]);
        assert_eq!(g.units[1].chain, vec![(200, 500)]);
        assert_eq!(a.classify(0, 200, 300, 1), JClass::Annotated);
        assert_eq!(a.classify(0, 200, 500, 1), JClass::Annotated);
        assert_eq!(a.classify(0, 200, 450, 1), JClass::OneSided);
        assert_eq!(a.classify(0, 400, 300, 1), JClass::NovelPair);
        assert_eq!(a.classify(0, 250, 450, 1), JClass::TwoSided);
        assert_eq!(a.snap(0, 203, 297, 6), Some((200, 300)));
        assert_eq!(a.snap(0, 230, 297, 6), None);
        assert_eq!(a.flipped(0, 2, &[(203, 302), (440, 505)]), Some((1, vec![(200, 300), (440, 505)])));
        assert_eq!(a.flipped(0, 1, &[(203, 302)]), None);
        assert_eq!(a.flipped(0, 2, &[(250, 450)]), None);
        assert_eq!(a.genes_overlapping(0, 150, 160), vec![0]);
        assert!(a.genes_overlapping(0, 700, 800).is_empty());
    }
}
