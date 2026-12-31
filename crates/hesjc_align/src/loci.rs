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

/// An annotated splice site: its position, the 16 genome bases on its exon side as a code and how many of them are valid, and
/// its continuation offsets [normal, decoy motif strand]: for an intron end a the smallest k >= 1 such that a + k is an
/// annotated intron start of the gene or carries a donor motif (255 = none); for an intron start e likewise to the left
/// (e - k an annotated intron end or an acceptor motif).
#[derive(Clone, Copy)]
pub(crate) struct Site {
    pub(crate) p: u32,
    pub(crate) code: u32,
    pub(crate) valid: u8,
    pub(crate) next: [u8; 2],
}

/// The 4-base keys (as in `Keyed`) a gene's sites can take a read on from, a bit each: intron ends by the read's bases after the
/// junction, intron starts by those before it. A read whose key is not here fits no site of the gene up to its next possible
/// junction, the end of the read or a clip (8 bases), so nothing is looked up: that settles most motif positions of a block
/// with one bit. (Not for a mismatch inside the key, sample variants, or fewer than 4 read bases.)
#[repr(align(64))]
#[derive(Default, Clone, Copy)]
pub(crate) struct Keys {
    pub(crate) r: [u64; 4],
    pub(crate) l: [u64; 4],
}

#[inline]
pub(crate) fn key_in(m: &[u64; 4], key: u8) -> bool {
    (m[key as usize >> 6] >> (key & 63)) & 1 == 1
}

impl Site {
    /// add the keys that agree with the site on the bases a continuation needs: those up to its next possible junction, at most
    /// 4 (`first`: the key's first base is the one next to the junction)
    fn keys(&self, key: u8, first: bool, m: &mut [u64; 4]) {
        let k = self.next[0].min(self.next[1]).min(4) as u32;
        // the match cannot pass the end of the contig or an N
        if (self.valid as u32) < k {
            return;
        }
        let free = 2 * (4 - k);
        for x in 0..1u32 << free {
            let y = if first { (key as u32 >> free << free) | x } else { (key as u32 & ((1 << (2 * k)) - 1)) | (x << (2 * k)) };
            m[y as usize >> 6] |= 1 << (y & 63);
        }
    }
}

/// One side's sites of a gene for lookup by the 4 read bases next to the junction: first those examined whatever the bases
/// (fewer than 4 valid ones, or a continuation within them), by position, then the others by (key, position).
#[derive(Default, Clone)]
pub(crate) struct Keyed {
    v: Vec<Site>,
    always: usize,
    /// shift of the key in a code: the first 4 bases (24, intron ends) or the last 4 (0, intron starts)
    sh: u32,
}

/// The sites a lookup examines, as slices of its table.
pub(crate) struct Runs<'a> {
    r: [&'a [Site]; 14],
    n: usize,
}
impl<'a> Runs<'a> {
    pub(crate) fn none() -> Self {
        Runs { r: [&[]; 14], n: 0 }
    }
    fn push(&mut self, s: &'a [Site]) {
        if !s.is_empty() {
            self.r[self.n] = s;
            self.n += 1;
        }
    }
    pub(crate) fn len(&self) -> usize {
        self.r[..self.n].iter().map(|s| s.len()).sum()
    }
    pub(crate) fn iter(&self) -> impl Iterator<Item = &'a Site> + '_ {
        self.r[..self.n].iter().flat_map(|s| s.iter())
    }
}

impl Keyed {
    fn new(sites: Vec<Site>, sh: u32) -> Self {
        let (mut v, mut rest): (Vec<Site>, Vec<Site>) = sites.into_iter().partition(|s| s.valid < 4 || s.next[0] < 4 || s.next[1] < 4);
        let always = v.len();
        rest.sort_unstable_by_key(|s| ((s.code >> sh) as u8, s.p));
        v.append(&mut rest);
        Keyed { v, always, sh }
    }
    /// The sites at lo <= p < hi to examine for a read with the 4 bases `key` next to the junction; with `near`, also those whose
    /// key differs from it in one base (a mismatch inside the key).
    pub(crate) fn runs(&self, key: u8, near: bool, lo: u32, hi: u32) -> Runs<'_> {
        let mut out = Runs::none();
        let (a, t) = self.v.split_at(self.always);
        let i = a.partition_point(|s| s.p < lo);
        out.push(&a[i..i + a[i..].partition_point(|s| s.p < hi)]);
        let mut run = |k: u8| {
            let i = t.partition_point(|s| ((s.code >> self.sh) as u8, s.p) < (k, lo));
            out.push(&t[i..i + t[i..].iter().take_while(|s| (s.code >> self.sh) as u8 == k && s.p < hi).count()]);
        };
        run(key);
        if near {
            for i in 0..4 {
                for x in 1..4u8 {
                    run(key ^ (x << (2 * i)));
                }
            }
        }
        out
    }
    /// All sites; the caller checks the positions.
    pub(crate) fn all(&self) -> Runs<'_> {
        let mut out = Runs::none();
        out.push(&self.v);
        out
    }
}

/// Annotated splice sites of one gene.
#[derive(Default, Clone)]
pub(crate) struct Sites {
    /// intron starts e (end of the upstream exon) and intron ends a (start of the downstream exon), ascending
    pub(crate) l: Vec<u32>,
    pub(crate) r: Vec<u32>,
    /// the same for lookup, coded by g[e-16..e] / g[a..a+16]
    pub(crate) lk: Keyed,
    pub(crate) rk: Keyed,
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
    /// more sites
    fn add(&mut self, more: impl Iterator<Item = (u32, u32)>) {
        let mut v = std::mem::take(&mut self.v);
        v.extend(more);
        *self = SiteTab::new(v, (self.off.len() - 2) << SBIN);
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
    /// distance from p to the nearest site
    pub(crate) fn gap(&self, p: u32) -> u32 {
        let i = self.v.len() - self.from(p).len();
        let d = |x: Option<&(u32, u32)>| x.map_or(u32::MAX, |x| x.0.abs_diff(p));
        d(self.v.get(i)).min(d(i.checked_sub(1).and_then(|j| self.v.get(j))))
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

/// a gene's span as the bins hold it, with its strand: what a block over it needs without a look at the gene itself
#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub(crate) start: u32,
    pub(crate) end: u32,
    pub(crate) gene: u32,
    pub(crate) plus: bool,
}

pub struct Annot {
    pub genes: Vec<Gene>,
    /// intron starts / intron ends of all genes
    pub(crate) lsites: SiteTab,
    pub(crate) rsites: SiteTab,
    pub(crate) sites: Vec<Sites>,
    /// per gene, the keys of its sites
    pub(crate) keys: Vec<Keys>,
    pub(crate) introns: he_hash::AHashSet<u64>,
    /// introns the reads themselves showed (`Annot::add`)
    pub(crate) found: he_hash::AHashSet<u64>,
    pub(crate) inlocus: Vec<u64>,
    /// genes overlapping each 64 kb bin, in descending gspan order: gbin[gboff[b]..gboff[b+1]]
    pub(crate) gboff: Vec<u32>,
    pub(crate) gbin: Vec<Span>,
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
            lsites.extend(s.l.iter().map(|&e| (e, gi as u32)));
            rsites.extend(s.r.iter().map(|&a| (a, gi as u32)));
        }
        // the enumeration skips genome stretches outside every gene span when it looks for junctions
        for &(p, gi) in lsites.iter().chain(&rsites) {
            let g = &genes[gi as usize];
            ensure!(g.start <= p && p < g.end, "intron site {p} outside the span of gene {}", g.id);
        }
        // the lookup tables with their continuation offsets
        let mut keys = vec![Keys::default(); ng];
        for (gi, st) in sites.iter_mut().enumerate() {
            let plus = genes[gi].plus;
            let next_r = |a: u32, plus: bool| {
                let d0 = if plus { 2u8 } else { 1u8 };
                let k = (1u32..255).find(|&k| {
                    let e = a + k;
                    e + 1 < r.len && (st.l.binary_search(&e).is_ok() || (r.b(e + 1) == 3 && r.b(e) == d0))
                });
                k.unwrap_or(255) as u8
            };
            let next_l = |e: u32, plus: bool| {
                let a1 = if plus { 2u8 } else { 1u8 };
                let k = (1u32..255).find(|&k| {
                    k + 2 <= e && {
                        let a = e - k;
                        st.r.binary_search(&a).is_ok() || (r.b(a - 2) == 0 && r.b(a - 1) == a1)
                    }
                });
                k.unwrap_or(255) as u8
            };
            let site = |p: u32, (code, valid): (u32, u8), next: [u8; 2]| Site { p, code, valid, next };
            let rk: Vec<Site> = st.r.iter().map(|&a| site(a, r.code_after(a), [plus, !plus].map(|x| next_r(a, x)))).collect();
            let lk: Vec<Site> = st.l.iter().map(|&e| site(e, r.code_before(e), [plus, !plus].map(|x| next_l(e, x)))).collect();
            rk.iter().for_each(|s| s.keys((s.code >> 24) as u8, true, &mut keys[gi].r));
            lk.iter().for_each(|s| s.keys(s.code as u8, false, &mut keys[gi].l));
            (st.rk, st.lk) = (Keyed::new(rk, 24), Keyed::new(lk, 0));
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
            gbin.extend(v.iter().map(|&rk| {
                let (start, end, gene) = gspan[rk as usize];
                Span { start, end, gene, plus: genes[gene as usize].plus }
            }));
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
        Ok(Annot { genes, lsites, rsites, sites, keys, introns, found: Default::default(), inlocus, gboff, gbin, gene_ex })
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
        out.extend(self.gbin[self.gboff[b] as usize..self.gboff[b + 1] as usize].iter().filter(|g| g.start <= p && p < g.end).map(|g| g.gene));
    }
    /// the genes of the bins of lo..=hi (a gene of several bins again in each)
    #[inline]
    pub(crate) fn bins(&self, lo: u32, hi: u32) -> &[Span] {
        &self.gbin[self.gboff[(lo >> GBIN) as usize] as usize..self.gboff[(hi >> GBIN) as usize + 1] as usize]
    }
    /// The genes whose span overlaps lo..=hi (less than a bin apart), in the order of `genes_at`.
    pub(crate) fn genes_over(&self, lo: u32, hi: u32) -> impl Iterator<Item = &Span> + '_ {
        let bin = |b: u32| &self.gbin[self.gboff[b as usize] as usize..self.gboff[b as usize + 1] as usize];
        let (b0, b1) = (lo >> GBIN, hi >> GBIN);
        debug_assert!(b1 <= b0 + 1);
        // those that start in the second bin come first: the bins are in descending order of the start
        let second = if b1 > b0 { bin(b1) } else { &[] };
        second.iter().filter(move |g| g.start >> GBIN == b1).chain(bin(b0)).filter(move |g| g.start <= hi && lo < g.end)
    }
    /// append genes whose span overlaps [s, e)
    pub(crate) fn genes_overlapping(&self, s: u32, e: u32, out: &mut Vec<u32>) {
        for b in (s >> GBIN) as usize..=((e - 1) >> GBIN) as usize {
            out.extend(self.gbin[self.gboff[b] as usize..self.gboff[b + 1] as usize].iter().filter(|g| g.start < e && s < g.end).map(|g| g.gene));
        }
    }
    /// does [s, e) overlap an annotated exon of gene gi
    pub fn in_exon(&self, gi: u32, s: u32, e: u32) -> bool {
        let ex = &self.gene_ex[gi as usize];
        let i = ex.partition_point(|x| x.1 <= s);
        i < ex.len() && ex[i].0 < e
    }
    /// does an annotated intron of any gene start or end at a position of lo..=hi
    pub(crate) fn site_in(&self, lo: u32, hi: u32) -> bool {
        [&self.lsites, &self.rsites].iter().any(|x| x.from(lo).first().is_some_and(|x| x.0 <= hi))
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
    /// annotated, or shown by the reads
    pub(crate) fn is_known(&self, e: u32, a: u32) -> bool {
        self.is_intron(e, a) || self.found.contains(&(((e as u64) << 32) | a as u64))
    }
    /// Take introns (start, end, + strand) the reads showed for known ones: their sites join `lsites` and `rsites`, with the gene that has
    /// the other site or spans both, else as a gene of their own. The tables per gene of the short-read search are left as they are.
    pub(crate) fn add(&mut self, r: &Ref, v: &[(u32, u32, bool)]) {
        let mut of = Vec::with_capacity(v.len());
        for &(e, a, plus) in v {
            let at = |t: &SiteTab, p: u32| t.from(p).iter().take_while(|x| x.0 == p).map(|x| x.1).find(|&g| self.genes[g as usize].plus == plus);
            let b = (e >> GBIN) as usize;
            let over = || self.gbin[self.gboff[b] as usize..self.gboff[b + 1] as usize].iter().find(|s| s.plus == plus && s.start <= e && a < s.end).map(|s| s.gene);
            let g = at(&self.lsites, e).or_else(|| at(&self.rsites, a)).or_else(over);
            of.push(g.unwrap_or(self.genes.len() as u32));
            if g.is_none() {
                self.genes.push(Gene { id: format!("new_{e}_{a}"), name: String::new(), biotype: String::new(), contig: r.ix.locate(e as u64).0, plus, start: e.saturating_sub(1), end: a + 1 });
            }
            self.found.insert(((e as u64) << 32) | a as u64);
        }
        let new = |t: &SiteTab, p: u32, g: u32| !t.has(p, g);
        let mut ls: Vec<(u32, u32)> = v.iter().zip(&of).map(|(x, &g)| (x.0, g)).filter(|x| new(&self.lsites, x.0, x.1)).collect();
        let mut rs: Vec<(u32, u32)> = v.iter().zip(&of).map(|(x, &g)| (x.1, g)).filter(|x| new(&self.rsites, x.0, x.1)).collect();
        for t in [&mut ls, &mut rs] {
            t.sort_unstable();
            t.dedup();
        }
        self.lsites.add(ls.into_iter());
        self.rsites.add(rs.into_iter());
    }
    pub(crate) fn is_l(&self, gi: u32, e: u32) -> bool {
        self.lsites.has(e, gi)
    }
    pub(crate) fn is_r(&self, gi: u32, a: u32) -> bool {
        self.rsites.has(a, gi)
    }
}
