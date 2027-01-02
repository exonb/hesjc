//! Precomputed, contrast-independent features for the scoring.
//!
//! Stage function `sjcs__feat`: JcDb + samples -> junction evidence, junction noise / site-step
//! features and novel exon candidates. Runs concurrently with the three views; the fusion only
//! looks results up.
pub mod cov;
pub mod evcount;
pub mod evidence;
pub mod junction;
pub mod nsjc;
pub mod novel;
pub mod output;
pub mod sashimi;
mod sashimi_svg;

pub use evidence::{sjcs__libs, table__evidence, JEvidence, JEvidenceMap, LibGuess};
pub use junction::JFeat;
pub use novel::NovelExon;

use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::Sjc;
use crate::util::fmt::norm_chrom;
use cov::{CovFn, Mask};

#[derive(Clone, Debug)]
pub struct FeatParams {
    pub min_reads: f64,
    pub site_win: i64,
    pub noise_ratio: f64,
    pub novel_min_reads: f64,
    pub novel_max_len: i64,
    pub novel_flank: i64,
    pub novel_fold: f64,
    pub novel_min_depth: f64,
    pub novel_min_samples: u32,
    pub microexon_len: i64,
    /// library type of every sample for the strand check; None = guess per sample
    pub lib: Option<crate::indexer::sjc::LibType>,
    /// require junction reads to match the gene strand in stranded samples
    pub strand_check: bool,
}

impl Default for FeatParams {
    fn default() -> Self {
        FeatParams {
            min_reads: 1.0,
            site_win: 30,
            noise_ratio: 0.05,
            novel_min_reads: 3.0,
            novel_max_len: 2000,
            novel_flank: 200,
            novel_fold: 3.0,
            novel_min_depth: 2.0,
            novel_min_samples: 1,
            microexon_len: 51,
            lib: None,
            strand_check: true,
        }
    }
}

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct Feat {
    pub samples: Vec<String>,
    /// size factors
    pub sf: Vec<f64>,
    /// junction features sorted by (cid, js, je)
    pub junctions: Vec<JFeat>,
    /// novel exon candidates sorted by (cid, s, e)
    pub novel: Vec<NovelExon>,
    /// longest novel exon (bounds the overlap queries)
    pub novel_max: i64,
    /// library type used per sample
    pub libs: Vec<LibGuess>,
}

impl Feat {
    pub fn junction(&self, cid: u32, js: i64, je: i64) -> Option<&JFeat> {
        self.junctions.binary_search_by(|f| (f.cid, f.js, f.je).cmp(&(cid, js, je))).ok().map(|i| &self.junctions[i])
    }
    pub fn evidence(&self, cid: u32, js: i64, je: i64) -> Option<&JEvidence> {
        self.junction(cid, js, je).map(|f| &f.ev)
    }
    /// Novel exon candidates on `cid` overlapping [s, e).
    pub fn novel_overlapping(&self, cid: u32, s: i64, e: i64) -> impl Iterator<Item = &NovelExon> + '_ {
        let lo = self.novel.partition_point(|n| (n.cid, n.s) < (cid, s - self.novel_max));
        self.novel[lo..].iter().take_while(move |n| n.cid == cid && n.s < e).filter(move |n| n.e > s)
    }
}

/// Exon masks of one chromosome: all genes, '+' genes, '-' genes.
pub struct Masks {
    pub all: Mask,
    pub plus: Mask,
    pub minus: Mask,
}

impl Masks {
    pub fn of(db: &JcDb, cid: u32) -> Masks {
        let (mut a, mut p, mut m) = (Vec::new(), Vec::new(), Vec::new());
        for (gi, g) in db.genes.iter().enumerate() {
            if db.gene_cid(gi as u32) != cid {
                continue;
            }
            for &ex in &g.exons {
                a.push(ex);
                if g.strand == b'-' {
                    m.push(ex)
                } else {
                    p.push(ex)
                }
            }
        }
        Masks { all: Mask::new(a), plus: Mask::new(p), minus: Mask::new(m) }
    }
    pub fn strand(&self, st: u8) -> &Mask {
        match st {
            b'+' => &self.plus,
            b'-' => &self.minus,
            _ => &self.all,
        }
    }
}

/// Coverage of all samples on a tile of a chromosome plus the size factors.
pub struct ChromCov<'a> {
    pub f: Vec<CovFn>,
    pub sf: &'a [f64],
}

impl ChromCov<'_> {
    /// Pooled, size-factor normalised per-base profile over [a, b).
    pub fn pooled(&self, a: i64, b: i64) -> Vec<f64> {
        let mut out = vec![0.0; (b - a).max(0) as usize];
        for (f, &s) in self.f.iter().zip(self.sf) {
            f.add_profile(a, b, 1.0 / s, &mut out);
        }
        out
    }
    /// Pooled normalised mean over the parts of [a, b) outside `m`.
    pub fn pooled_outside(&self, m: &Mask, a: i64, b: i64) -> f64 {
        let mut s = 0.0;
        let mut l = 0;
        for (f, &sf) in self.f.iter().zip(self.sf) {
            let (x, n) = m.outside(f, a, b);
            s += x / sf;
            l = n;
        }
        if l > 0 {
            s / l as f64
        } else {
            0.0
        }
    }
}

/// The tiles of the genome per thread (`sjcs__feat`): a thread holds the coverage of one tile, of every sample
const TILES: usize = 16;

/// A chromosome before its coverage: the junctions (by js, je) with their strands, the exon masks, the ends of novel exons
struct ChromPlan {
    juncs: Vec<((i64, i64), JEvidence)>,
    strand: Vec<u8>,
    masks: Masks,
    ends: novel::Ends,
}

/// A stretch [lo, hi) of a chromosome that no novel exon candidate crosses: its junctions (those that begin in it), its candidates
struct Tile {
    c: usize,
    lo: i64,
    hi: i64,
}

/// The chromosomes cut into tiles of about the same size in the read tables, `n` in all
fn tiles(sjcs: &[&Sjc], refmap: &[Vec<Option<u32>>], plan: &[ChromPlan], pol: &crate::indexer::sjc::ReadPolicy, n: usize) -> Vec<Tile> {
    // the table blocks of every sample by their begin: (begin, bytes)
    let at: Vec<Vec<(i64, usize)>> = he_par::map_range(plan.len(), |c| {
        let mut v = Vec::new();
        if !plan[c].juncs.is_empty() {
            for (s, m) in sjcs.iter().zip(refmap) {
                let Some(r) = m[c] else { continue };
                let blocks = pol.splice_tables(s).into_iter().map(|t| t.blocks()).chain(pol.exon_tables(s).into_iter().map(|t| t.blocks()));
                blocks.for_each(|b| v.extend(b.iter().filter(|b| b.ref_id == r).map(|b| (b.lo, b.len))));
            }
            v.sort_unstable();
        }
        v
    });
    let size = at.iter().flatten().map(|x| x.1).sum::<usize>().div_ceil(n).max(1);
    let mut out = Vec::new();
    for (c, v) in at.iter().enumerate().filter(|(c, _)| !plan[*c].juncs.is_empty()) {
        let (mut lo, mut held) = (i64::MIN, 0);
        for &(x, b) in v {
            if held >= size {
                let x = plan[c].ends.clear(x);
                if x > lo {
                    out.push(Tile { c, lo, hi: x });
                    (lo, held) = (x, 0);
                }
            }
            held += b;
        }
        out.push(Tile { c, lo, hi: i64::MAX });
    }
    out
}

/// Stage [FT-*]: samples, their junction table (`jmat::JuncTable`, the run's) -> features.
pub fn sjcs__feat(db: &JcDb, sjcs: &[&Sjc], p: &FeatParams, t: &crate::jmat::JuncTable) -> Feat {
    let libs = sjcs__libs(db, sjcs, p.lib);
    let ev = table__evidence(t, db);
    let pol = cov::cov_policy();
    //
    let bases: Vec<f64> = he_par::map(sjcs, |s| cov::sample_bases(s, &pol));
    let lg: f64 = bases.iter().map(|b| b.max(1.0).ln()).sum::<f64>() / bases.len().max(1) as f64;
    let sf: Vec<f64> = bases.iter().map(|b| b.max(1.0) / lg.exp()).collect();
    // junction universe by chromosome
    let mut by_chrom: Vec<Vec<((i64, i64), JEvidence)>> = vec![Vec::new(); db.chroms.len()];
    for (k, e) in ev {
        if e.reads >= p.min_reads {
            by_chrom[k.0 as usize].push(((k.1, k.2), e));
        }
    }
    for v in by_chrom.iter_mut() {
        v.sort_by_key(|x| x.0);
    }
    // sample reference id of every jcdb chromosome
    let refmap: Vec<Vec<Option<u32>>> = sjcs
        .iter()
        .map(|s| {
            let mut m = vec![None; db.chroms.len()];
            for (r, (name, _)) in s.refs.iter().enumerate() {
                if let Some(c) = db.chrom_id(&norm_chrom(name)) {
                    m[c as usize] = Some(r as u32);
                }
            }
            m
        })
        .collect();
    let plan: Vec<ChromPlan> = he_par::global().map_owned(by_chrom.into_iter().enumerate().collect(), |(c, juncs)| {
        let cid = c as u32;
        let masks = Masks::of(db, if juncs.is_empty() { u32::MAX } else { cid });
        let strand: Vec<u8> = he_par::map(&juncs, |x| junction::junction_strand(db, cid, x.0 .0, x.0 .1));
        let ends = novel::Ends::of(&juncs, &strand, &masks, p);
        ChromPlan { juncs, strand, masks, ends }
    });
    // a tile reads the coverage of its own stretch in every sample, so no more than one tile a thread is held, and no thread waits for
    // the end of a chromosome
    let tiles = tiles(sjcs, &refmap, &plan, &pol, TILES * he_par::width());
    let per: Vec<(Vec<JFeat>, Vec<NovelExon>)> = he_par::map(&tiles, |t| {
        let (cid, x) = (t.c as u32, &plan[t.c]);
        let js = x.juncs.partition_point(|j| j.0 .0 < t.lo)..x.juncs.partition_point(|j| j.0 .0 < t.hi);
        let (both, open) = x.ends.within(t.lo, t.hi);
        // what the tile asks of the coverage: round its junctions and its candidates
        let on = x.juncs[js.clone()].iter().map(|j| (j.0 .0 - p.site_win, j.0 .1 + p.site_win)).chain(novel::reach(both, open, p)).fold((i64::MAX, i64::MIN), |a, b| (a.0.min(b.0), a.1.max(b.1)));
        if on.0 >= on.1 {
            return Default::default();
        }
        let f: Vec<CovFn> = sjcs.iter().zip(&refmap).map(|(s, m)| m[t.c].map_or_else(CovFn::default, |r| CovFn::of_region(s, r, &pol, None, on))).collect();
        let cc = ChromCov { f, sf: &sf };
        let jf = junction::juncs__jfeat(db, cid, &x.juncs[js.clone()], &x.strand[js], &cc, &x.masks, p);
        (jf, novel::ends__novel(db, cid, &x.ends, both, open, &cc, &x.masks, p))
    });
    let mut junctions: Vec<JFeat> = Vec::new();
    let mut novel: Vec<NovelExon> = Vec::new();
    for (j, n) in per {
        junctions.extend(j);
        novel.extend(n);
    }
    junctions.sort_by_key(|f| (f.cid, f.js, f.je));
    novel.sort_by_key(|n| (n.cid, n.s, n.e, n.strand));
    let novel_max = novel.iter().map(|n| n.e - n.s).max().unwrap_or(0);
    Feat { samples: sjcs.iter().map(|s| s.sample.clone()).collect(), sf, junctions, novel, novel_max, libs }
}
