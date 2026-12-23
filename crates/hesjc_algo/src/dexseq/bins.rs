//! Counting bins: genes of one strand whose exons overlap are joined into an aggregate gene, and the exon
//! ends of every transcript of the aggregate cut its exonic stretch into disjoint bins (the exonic parts of the flattened annotation).
use crate::indexer::jcdb::JcDb;
use he_hash::AHashMap;

/// One exonic part of an aggregate gene, 0-based half-open.
#[derive(Clone, Debug, he_rec::Bin)]
pub struct Bin {
    pub at: crate::geom::Region,
    /// transcripts of the aggregate with an exon over the bin
    pub n_tx: u32,
    /// unstranded library: the bin overlaps an exon of a gene on the other strand, so its fragments are ambiguous; not tested
    pub antisense: bool,
}

/// An aggregate gene: the genes of one strand joined by overlapping exons, with its bins in genomic order.
#[derive(Clone, Debug, he_rec::Bin)]
pub struct AggGene {
    /// chromosome id of the annotation (`JcDb::chroms`): the key of the counting index
    pub cid: u32,
    /// chromosome, strand and the span of its bins
    pub at: crate::geom::Region,
    /// indices into `JcDb::genes`
    pub genes: Vec<u32>,
    /// global index of the first bin (`Bins::bins`)
    pub b0: usize,
    pub nb: usize,
}

impl Bin {
    pub fn s(&self) -> i64 {
        self.at.s as i64
    }
    pub fn e(&self) -> i64 {
        self.at.e as i64
    }
}

impl AggGene {
    pub fn s(&self) -> i64 {
        self.at.s as i64
    }
    pub fn e(&self) -> i64 {
        self.at.e as i64
    }
    pub fn strand(&self) -> u8 {
        self.at.strand.byte()
    }
}

impl crate::geom::Located for AggGene {
    fn region(&self) -> crate::geom::Region {
        self.at
    }
}

impl crate::geom::Located for Bin {
    fn region(&self) -> crate::geom::Region {
        self.at
    }
}

pub struct Bins {
    /// aggregates sorted by (chromosome id, start): the bins of one chromosome form one contiguous range
    pub aggs: Vec<AggGene>,
    pub bins: Vec<Bin>,
    /// aggregate of every bin
    pub agg_of: Vec<u32>,
    /// per chromosome id: the bin range [lo, hi) and the bins sorted by start with the running maximum of their ends
    pub by_chrom: AHashMap<u32, ChromBins>,
}

pub struct ChromBins {
    pub lo: usize,
    pub hi: usize,
    /// (start, end, global bin index) sorted by start
    pub iv: Vec<(i64, i64, u32)>,
    pmax: Vec<i64>,
}

impl ChromBins {
    /// Bins overlapping [a, b) (any strand).
    pub fn overlapping(&self, a: i64, b: i64) -> impl Iterator<Item = &(i64, i64, u32)> + '_ {
        let i0 = self.pmax.partition_point(|&m| m <= a);
        self.iv[i0..].iter().take_while(move |x| x.0 < b).filter(move |x| x.1 > a)
    }
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Merged exonic intervals of a list (sorted, disjoint).
fn merged(mut v: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    v.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::new();
    for (s, e) in v {
        match out.last_mut() {
            Some(l) if s <= l.1 => l.1 = l.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

fn overlaps_any(v: &[(i64, i64)], s: i64, e: i64) -> bool {
    let k = v.partition_point(|x| x.1 <= s);
    v.get(k).is_some_and(|x| x.0 < e)
}

/// Stage: annotation -> aggregate genes and their bins. `unstranded`: bins overlapping an exon of the other strand are flagged.
pub fn jcdb__bins(db: &JcDb, unstranded: bool) -> Bins {
    // genes per (chromosome, strand)
    let mut by: AHashMap<(u32, u8), Vec<u32>> = AHashMap::new();
    for (gi, g) in db.genes.iter().enumerate() {
        if g.exons.is_empty() {
            continue;
        }
        by.entry((db.gene_cid(gi as u32), g.strand)).or_default().push(gi as u32);
    }
    // exonic stretch of each chromosome and strand (for the antisense flag)
    let mut exonic: AHashMap<(u32, u8), Vec<(i64, i64)>> = AHashMap::new();
    for (&(cid, st), gs) in &by {
        let v: Vec<(i64, i64)> = gs.iter().flat_map(|&g| db.genes[g as usize].exons.iter().copied()).collect();
        exonic.insert((cid, st), merged(v));
    }
    let mut keys: Vec<(u32, u8)> = by.keys().copied().collect();
    keys.sort_unstable();
    let mut aggs: Vec<(AggGene, Vec<Bin>)> = Vec::new();
    for key in keys {
        let gs = &by[&key];
        // union of genes whose exons overlap: sweep the exons by start with the running end
        let mut ex: Vec<(i64, i64, usize)> = Vec::new();
        for (k, &g) in gs.iter().enumerate() {
            ex.extend(db.genes[g as usize].exons.iter().map(|&(s, e)| (s, e, k)));
        }
        ex.sort_unstable();
        let mut par: Vec<usize> = (0..gs.len()).collect();
        let (mut cur_e, mut cur_k) = (i64::MIN, usize::MAX);
        for &(s, e, k) in &ex {
            if s < cur_e && cur_k != usize::MAX {
                let (a, b) = (find(&mut par, k), find(&mut par, cur_k));
                if a != b {
                    par[a.max(b)] = a.min(b);
                }
            }
            if e > cur_e {
                cur_e = e;
                cur_k = k;
            }
        }
        let mut groups: AHashMap<usize, Vec<u32>> = AHashMap::new();
        for k in 0..gs.len() {
            let r = find(&mut par, k);
            groups.entry(r).or_default().push(gs[k]);
        }
        let other = exonic.get(&(key.0, if key.1 == b'+' { b'-' } else { b'+' }));
        for (_, mut members) in groups {
            members.sort_unstable();
            // breakpoints: every exon end of every member; a piece between two breakpoints is a bin when an exon covers it
            let mut cuts: Vec<i64> = Vec::new();
            let mut exs: Vec<(i64, i64, u32)> = Vec::new();
            for &g in &members {
                let gene = &db.genes[g as usize];
                for (ti, tx) in gene.txs.iter().enumerate() {
                    for &x in tx {
                        let (s, e) = gene.exons[x as usize];
                        exs.push((s, e, ti as u32));
                    }
                }
                // exons of no transcript still count as exonic
                for &(s, e) in &gene.exons {
                    cuts.push(s);
                    cuts.push(e);
                }
            }
            cuts.sort_unstable();
            cuts.dedup();
            let mut bins: Vec<Bin> = Vec::new();
            let all: Vec<(i64, i64)> = merged(members.iter().flat_map(|&g| db.genes[g as usize].exons.iter().copied()).collect());
            for w in cuts.windows(2) {
                let (a, b) = (w[0], w[1]);
                if b <= a || !overlaps_any(&all, a, b) {
                    continue;
                }
                // transcripts with an exon over [a, b) (members are distinct genes: count each (gene, tx) once)
                let n_tx = exs.iter().filter(|x| x.0 <= a && x.1 >= b).count() as u32;
                let antisense = unstranded && other.is_some_and(|o| overlaps_any(o, a, b));
                bins.push(Bin { at: crate::geom::Region::of(&db.chroms[key.0 as usize], key.1, (a, b)), n_tx, antisense });
            }
            if bins.is_empty() {
                continue;
            }
            let at = bins[0].at.hull(&bins[bins.len() - 1].at);
            aggs.push((AggGene { cid: key.0, at, genes: members, b0: 0, nb: bins.len() }, bins));
        }
    }
    aggs.sort_by(|a, b| (a.0.cid, a.0.at.s, a.0.at.e, a.0.at.strand, &a.0.genes).cmp(&(b.0.cid, b.0.at.s, b.0.at.e, b.0.at.strand, &b.0.genes)));
    let mut out = Bins { aggs: Vec::with_capacity(aggs.len()), bins: Vec::new(), agg_of: Vec::new(), by_chrom: AHashMap::new() };
    for (ai, (mut a, bins)) in aggs.into_iter().enumerate() {
        a.b0 = out.bins.len();
        out.agg_of.extend(std::iter::repeat(ai as u32).take(bins.len()));
        out.bins.extend(bins);
        out.aggs.push(a);
    }
    out.index();
    out
}

impl Bins {
    /// The bins of their aggregates (`agg_of` from `aggs`), with the chromosome index.
    pub fn from_parts(aggs: Vec<AggGene>, bins: Vec<Bin>) -> Bins {
        let mut agg_of = vec![0u32; bins.len()];
        for (ai, a) in aggs.iter().enumerate() {
            agg_of[a.b0..a.b0 + a.nb].fill(ai as u32);
        }
        let mut out = Bins { aggs, bins, agg_of, by_chrom: AHashMap::new() };
        out.index();
        out
    }

    /// per chromosome: contiguous bin ranges (aggregates are sorted by chromosome)
    fn index(&mut self) {
        let out = self;
        let mut i = 0;
        while i < out.aggs.len() {
            let cid = out.aggs[i].cid;
            let lo = out.aggs[i].b0;
            let mut j = i;
            while j < out.aggs.len() && out.aggs[j].cid == cid {
                j += 1;
            }
            let hi = out.aggs[j - 1].b0 + out.aggs[j - 1].nb;
            let mut iv: Vec<(i64, i64, u32)> = (lo..hi).map(|b| (out.bins[b].s(), out.bins[b].e(), b as u32)).collect();
            iv.sort_unstable();
            let mut m = i64::MIN;
            let pmax = iv.iter().map(|x| {
                m = m.max(x.1);
                m
            }).collect();
            out.by_chrom.insert(cid, ChromBins { lo, hi, iv, pmax });
            i = j;
        }
    }
}

impl Bins {
    /// DEXSeq-style names: the aggregate id (gene ids joined by `+`) and the bin number `E001` in genomic order.
    pub fn group_id(&self, db: &JcDb, a: usize) -> String {
        self.aggs[a].genes.iter().map(|&g| db.genes[g as usize].id.trim_matches('"')).collect::<Vec<_>>().join("+")
    }
    pub fn group_name(&self, db: &JcDb, a: usize) -> String {
        self.aggs[a].genes.iter().map(|&g| db.genes[g as usize].name.trim_matches('"')).collect::<Vec<_>>().join("+")
    }
    pub fn feature_id(&self, b: usize) -> String {
        let a = &self.aggs[self.agg_of[b] as usize];
        format!("E{:03}", b - a.b0 + 1)
    }
}
