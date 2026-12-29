//! Annotated gene loci: genes, splice sites with their 16-base codes and continuation offsets,
//! 64 kb gene bins, merged exons.

use crate::genome::*;
use anyhow::{Context, Result, ensure};
use std::collections::HashMap;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub biotype: String,
    pub contig: usize,
    pub plus: bool,
    pub start: u32,
    pub end: u32,
}

/// Annotated splice sites of one gene with the 16 genome bases next to each site.
#[derive(Default, Clone)]
pub(crate) struct Sites {
    /// intron starts e (end of upstream exon), code of g[e-16..e], valid length
    pub(crate) l: Vec<u32>,
    pub(crate) lc: Vec<u32>,
    pub(crate) lv: Vec<u8>,
    /// intron ends a (start of downstream exon), code of g[a..a+16], valid length
    pub(crate) r: Vec<u32>,
    pub(crate) rc: Vec<u32>,
    pub(crate) rv: Vec<u8>,
    /// continuation offsets, [normal, decoy motif strand]: rf[a] = smallest k >= 1 such that a+k is an
    /// annotated intron start of this gene or carries a donor motif (255 = none); lf likewise for
    /// intron starts e looking left (e-k annotated intron end or acceptor motif)
    pub(crate) rf: [Vec<u8>; 2],
    pub(crate) lf: [Vec<u8>; 2],
    /// (first 4 bases after a, index) sorted, for sites with >= 4 valid bases and rf >= 4
    pub(crate) rb: Vec<(u8, u32)>,
    /// sites that must always be examined (valid < 4 or continuation < 4)
    pub(crate) rs: Vec<u32>,
    /// (last 4 bases before e, index) sorted / always-examined, for intron starts
    pub(crate) lb: Vec<(u8, u32)>,
    pub(crate) ls: Vec<u32>,
}

/// Sites as sorted (position, gene), with the first index of every 1 kb of genome: a binary search over all sites
/// of the genome misses the cache at most of its steps.
pub(crate) struct SiteTab {
    v: Vec<(u32, u32)>,
    off: Vec<u32>,
}

const SBIN: u32 = 10;

impl SiteTab {
    fn new(mut v: Vec<(u32, u32)>, len: usize) -> Self {
        v.sort_unstable();
        let mut off = vec![0u32; (len >> SBIN) + 2];
        for x in &v {
            off[(x.0 >> SBIN) as usize + 1] += 1;
        }
        let mut n = 0;
        for o in &mut off {
            n += *o;
            *o = n;
        }
        SiteTab { v, off }
    }
    /// the sites at positions >= p
    #[inline]
    pub(crate) fn from(&self, p: u32) -> &[(u32, u32)] {
        let mut i = self.off[((p >> SBIN) as usize).min(self.off.len() - 1)] as usize;
        while i < self.v.len() && self.v[i].0 < p {
            i += 1;
        }
        &self.v[i..]
    }
    #[inline]
    fn any(&self, p: u32) -> bool {
        self.from(p).first().is_some_and(|x| x.0 == p)
    }
    #[inline]
    fn has(&self, p: u32, gene: u32) -> bool {
        self.from(p).iter().take_while(|x| x.0 == p).any(|x| x.1 == gene)
    }
}

pub struct Annot {
    pub genes: Vec<Gene>,
    /// intron starts / intron ends of all genes
    pub(crate) lsites: SiteTab,
    pub(crate) rsites: SiteTab,
    pub(crate) sites: Vec<Sites>,
    pub(crate) introns: he_hash::AHashSet<u64>,
    pub(crate) inlocus: Vec<u64>,
    /// genes overlapping each 64 kb bin, in descending gspan order: gbin[gboff[b]..gboff[b+1]], as
    /// (start, end, gene)
    pub(crate) gboff: Vec<u32>,
    pub(crate) gbin: Vec<(u32, u32, u32)>,
    /// merged annotated exons of each gene (empty without transcripts.tsv)
    pub(crate) gene_ex: Vec<Vec<(u32, u32)>>,
}

pub(crate) const GBIN: u32 = 16;

impl Annot {
    pub fn load(r: &Ref, dir: &Path) -> Result<Self> {
        let ix = r.ix;
        let cidx: HashMap<&str, usize> = ix.meta.contigs.iter().enumerate().map(|(i, c)| (c.name.as_str(), i)).collect();
        let mut genes = vec![];
        for line in std::fs::read_to_string(dir.join("genes.tsv")).context("genes.tsv")?.lines() {
            let p: Vec<&str> = line.split('\t').collect();
            ensure!(p.len() == 8, "bad genes.tsv line");
            ensure!(p[0].parse::<usize>()? == genes.len(), "genes.tsv not dense");
            let ci = *cidx.get(p[4]).with_context(|| format!("contig {} not in index", p[4]))?;
            let off = ix.meta.contigs[ci].start as u32;
            genes.push(Gene {
                id: p[1].into(),
                name: p[2].into(),
                biotype: p[3].into(),
                contig: ci,
                plus: p[5] == "+",
                start: off + p[6].parse::<u32>()?,
                end: off + p[7].parse::<u32>()?,
            });
        }
        let ng = genes.len();
        let mut sites = vec![Sites::default(); ng];
        let mut introns = he_hash::AHashSet::default();
        for line in std::fs::read_to_string(dir.join("introns.tsv")).context("introns.tsv")?.lines() {
            let p: Vec<&str> = line.split('\t').collect();
            let gi: usize = p[0].parse()?;
            let off = ix.meta.contigs[cidx[p[1]]].start as u32;
            let (e, a) = (off + p[2].parse::<u32>()?, off + p[3].parse::<u32>()?);
            sites[gi].l.push(e);
            sites[gi].r.push(a);
            introns.insert(((e as u64) << 32) | a as u64);
        }
        let (mut lsites, mut rsites) = (vec![], vec![]);
        for (gi, s) in sites.iter_mut().enumerate() {
            s.l.sort_unstable();
            s.l.dedup();
            s.r.sort_unstable();
            s.r.dedup();
            for &e in &s.l {
                let (c, v) = r.code_before(e);
                s.lc.push(c);
                s.lv.push(v);
                lsites.push((e, gi as u32));
            }
            for &a in &s.r {
                let (c, v) = r.code_after(a);
                s.rc.push(c);
                s.rv.push(v);
                rsites.push((a, gi as u32));
            }
        }
        // the enumeration skips genome stretches outside every gene span when it looks for junctions
        for &(p, gi) in lsites.iter().chain(&rsites) {
            let g = &genes[gi as usize];
            ensure!(g.start <= p && p < g.end, "intron site {p} outside the span of gene {}", g.id);
        }
        // continuation offsets and 4-base buckets
        for (gi, st) in sites.iter_mut().enumerate() {
            let gplus = genes[gi].plus;
            let len = r.len;
            for (vi, plus) in [gplus, !gplus].into_iter().enumerate() {
                let (d0, a1) = if plus { (2u8, 2u8) } else { (1u8, 1u8) };
                st.rf[vi] = st
                    .r
                    .iter()
                    .map(|&a| {
                        (1u32..255)
                            .find(|&k| {
                                let e = a + k;
                                e + 1 < len && (st.l.binary_search(&e).is_ok() || (r.b(e + 1) == 3 && r.b(e) == d0))
                            })
                            .unwrap_or(255) as u8
                    })
                    .collect();
                st.lf[vi] = st
                    .l
                    .iter()
                    .map(|&e| {
                        (1u32..255)
                            .find(|&k| {
                                k + 2 <= e && {
                                    let a = e - k;
                                    st.r.binary_search(&a).is_ok() || (r.b(a - 2) == 0 && r.b(a - 1) == a1)
                                }
                            })
                            .unwrap_or(255) as u8
                    })
                    .collect();
            }
            for j in 0..st.r.len() {
                if st.rv[j] < 4 || st.rf[0][j] < 4 || st.rf[1][j] < 4 {
                    st.rs.push(j as u32);
                } else {
                    st.rb.push(((st.rc[j] >> 24) as u8, j as u32));
                }
            }
            for j in 0..st.l.len() {
                if st.lv[j] < 4 || st.lf[0][j] < 4 || st.lf[1][j] < 4 {
                    st.ls.push(j as u32);
                } else {
                    st.lb.push(((st.lc[j] & 0xFF) as u8, j as u32));
                }
            }
            st.rb.sort_unstable();
            st.lb.sort_unstable();
        }
        let mut gspan: Vec<(u32, u32, u32)> = genes.iter().enumerate().map(|(i, g)| (g.start, g.end, i as u32)).collect();
        gspan.sort_unstable();
        let (lsites, rsites) = (SiteTab::new(lsites, ix.meta.genome_len as usize), SiteTab::new(rsites, ix.meta.genome_len as usize));
        let nbin = (ix.meta.genome_len as usize >> GBIN) + 1;
        let mut per: Vec<Vec<u32>> = vec![vec![]; nbin];
        for (rank, &(st, en, _)) in gspan.iter().enumerate().rev() {
            if en > st {
                for b in (st >> GBIN)..=((en - 1) >> GBIN) {
                    per[b as usize].push(rank as u32);
                }
            }
        }
        let mut gboff = Vec::with_capacity(nbin + 1);
        let mut gbin = vec![];
        for v in &per {
            gboff.push(gbin.len() as u32);
            gbin.extend(v.iter().map(|&rk| gspan[rk as usize]));
        }
        gboff.push(gbin.len() as u32);
        drop(per);
        let len = ix.meta.genome_len as usize;
        let mut inlocus = vec![0u64; len.div_ceil(64)];
        for g in &genes {
            for p in g.start as usize..g.end as usize {
                inlocus[p >> 6] |= 1 << (p & 63);
            }
        }
        eprintln!("[align] {} genes, {} intron starts, {} intron ends, {} introns", ng, lsites.v.len(), rsites.v.len(), introns.len());
        // merged exons per gene: a short novel block overlapping one is an alternative site, not a microexon
        let mut gene_ex: Vec<Vec<(u32, u32)>> = vec![vec![]; ng];
        let tp = dir.join("transcripts.tsv");
        if tp.exists() {
            for line in std::fs::read_to_string(&tp)?.lines() {
                let f: Vec<&str> = line.split('\t').collect();
                let g: usize = f[1].parse().context("transcripts.tsv gene index")?;
                let off = ix.meta.contigs[genes[g].contig].start as u32;
                for x in f[2].split(',') {
                    let (s, e) = x.split_once('-').context("transcripts.tsv exon")?;
                    gene_ex[g].push((off + s.parse::<u32>()?, off + e.parse::<u32>()?));
                }
            }
            for v in gene_ex.iter_mut() {
                v.sort_unstable();
                let mut m: Vec<(u32, u32)> = vec![];
                for &(s, e) in v.iter() {
                    match m.last_mut() {
                        Some(l) if s <= l.1 => l.1 = l.1.max(e),
                        _ => m.push((s, e)),
                    }
                }
                *v = m;
            }
        } else {
            eprintln!("[align] {} missing (rerun `hesjc align annot`): microexons are not checked against annotated exons", tp.display());
        }
        Ok(Annot { genes, lsites, rsites, sites, introns, inlocus, gboff, gbin, gene_ex })
    }
    /// does a gene span hold p (a diagonal may point past the end of the genome: no)
    pub fn in_locus(&self, p: u32) -> bool {
        self.inlocus.get(p as usize >> 6).is_some_and(|w| (w >> (p & 63)) & 1 == 1)
    }
    /// does some gene span hold a position of [lo, hi] (inclusive)
    #[inline]
    pub(crate) fn locus_any(&self, lo: u32, hi: u32) -> bool {
        let (a, b) = (lo as usize, hi as usize);
        let (wa, wb) = (a >> 6, b >> 6);
        if wa == wb {
            return (self.inlocus[wa] >> (a & 63)) & (!0u64 >> (63 - (b - a))) != 0;
        }
        self.inlocus[wa] >> (a & 63) != 0 || self.inlocus[wa + 1..wb].iter().any(|&x| x != 0) || self.inlocus[wb] << (63 - (b & 63)) != 0
    }
    /// could a junction of gene `gene` (any gene: None) sit at a position of [lo, hi]: annotated
    /// sites and novel ones lie inside the gene's span
    #[inline]
    pub(crate) fn junction_room(&self, gene: Option<u32>, lo: u32, hi: u32) -> bool {
        match gene {
            Some(gi) => {
                let g = &self.genes[gi as usize];
                g.start <= hi && lo < g.end
            }
            None => self.locus_any(lo, hi),
        }
    }
    /// genes whose span contains p, in descending (start, end, index) order
    pub(crate) fn genes_at(&self, p: u32, out: &mut Vec<u32>) {
        out.clear();
        let b = (p >> GBIN) as usize;
        for &(s, e, gi) in &self.gbin[self.gboff[b] as usize..self.gboff[b + 1] as usize] {
            if s <= p && p < e {
                out.push(gi);
            }
        }
    }
    /// append genes whose span overlaps [s, e)
    pub(crate) fn genes_overlapping(&self, s: u32, e: u32, out: &mut Vec<u32>) {
        for b in (s >> GBIN) as usize..=((e - 1) >> GBIN) as usize {
            for &(gs, ge, gi) in &self.gbin[self.gboff[b] as usize..self.gboff[b + 1] as usize] {
                if gs < e && s < ge {
                    out.push(gi);
                }
            }
        }
    }
    /// does [s, e) overlap an annotated exon of gene gi
    pub fn in_exon(&self, gi: u32, s: u32, e: u32) -> bool {
        let ex = &self.gene_ex[gi as usize];
        let i = ex.partition_point(|x| x.1 <= s);
        i < ex.len() && ex[i].0 < e
    }
    /// does gene gi's span contain p
    #[inline]
    pub(crate) fn gene_has(&self, gi: u32, p: u32) -> bool {
        let g = &self.genes[gi as usize];
        g.start <= p && p < g.end
    }
    /// is e an annotated intron start of any gene
    pub(crate) fn any_l(&self, e: u32) -> bool {
        self.lsites.any(e)
    }
    /// is a an annotated intron end of any gene
    pub(crate) fn any_r(&self, a: u32) -> bool {
        self.rsites.any(a)
    }
    /// is [e, a) an annotated intron (of any gene)
    pub(crate) fn is_intron(&self, e: u32, a: u32) -> bool {
        self.introns.contains(&(((e as u64) << 32) | a as u64))
    }
    pub(crate) fn is_l(&self, gi: u32, e: u32) -> bool {
        self.lsites.has(e, gi)
    }
    pub(crate) fn is_r(&self, gi: u32, a: u32) -> bool {
        self.rsites.has(a, gi)
    }
}
