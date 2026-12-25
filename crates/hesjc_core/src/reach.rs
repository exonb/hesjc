//! 3' reach of tag data (10x 3' single cell / single nucleus): the reads start near the poly(A) site, so they measure only the last
//! part of every transcript. One value for the run: how many spliced transcript bases from the annotated 3' end the coverage reaches.
//!
//! Profile: the aligned bases of the reads of the analysed cells (unique, primary; barcodes of the cell table) on simple genes (protein
//! coding, every transcript ending at the same 3' end, no other gene overlapping), placed by their spliced distance from that end on the
//! longest transcript. Every gene is scaled by its own coverage over the last `NEAR` bases (expression cancels), a distance bin is the
//! median over the genes whose transcript reaches past it, and the profile is scaled to its peak. `reach` = the first distance after the
//! peak where the profile stays below `LEVEL` over `HOLD` bases: a downstream package draws it on the gene; splicing further 5' is
//! measured only weakly (snRNA keeps a few % from internal priming). The profile itself goes to `sc_reach.csv`.
use crate::indexer::jcdb::{gtf::bio, JcDb};
use crate::indexer::sjc::{flags, Sjc};
use crate::util::table::{CsvSink, Format, Sink, Writer};
use anyhow::Result;
use he_rec::Fix;
use std::fmt::Write as _;
use std::io::Write as _;
use std::fs;
use std::path::Path;

/// bin width and longest distance of the profile (spliced bases from the 3' end)
pub const BIN: i64 = 50;
pub const MAX: i64 = 20_000;
const NB: usize = (MAX / BIN) as usize;
/// genes enter with a transcript at least this long, and with coverage over its last NEAR bases
const MIN_LEN: i64 = 1_500;
const NEAR: i64 = 500;
/// a gene needs this many aligned bases over its last NEAR bases (about 20 reads of 90 bp)
const MIN_NEAR_BASES: f64 = 1_800.0;
/// bins need this many genes to be read
const MIN_GENES: usize = 30;
/// reach: the profile below LEVEL of its peak over HOLD bases
pub const LEVEL: f64 = 0.10;
const HOLD: i64 = 1_000;

/// exon of a model transcript: [s, e), local gene, spliced bases 3' of the exon
#[derive(Clone, Copy)]
struct Ex {
    s: i64,
    e: i64,
    g: u32,
    d0: i64,
    minus: bool,
}

/// the model transcripts of the simple genes
pub struct Model {
    /// per jcdb chromosome: exons sorted by start (disjoint: genes do not overlap)
    by_chrom: Vec<Vec<Ex>>,
    /// spliced length per local gene
    len: Vec<i64>,
}

impl Model {
    pub fn new(db: &JcDb) -> Model {
        let mut by_chrom: Vec<Vec<Ex>> = vec![Vec::new(); db.chroms.len()];
        let mut len = Vec::new();
        for (gi, g) in db.genes.iter().enumerate() {
            if g.biotype != bio::CODING || g.txs.is_empty() || !(g.strand == b'+' || g.strand == b'-') {
                continue;
            }
            let minus = g.strand == b'-';
            let end3 = |t: &Vec<u32>| if minus { g.exons[t[0] as usize].0 } else { t.iter().map(|&i| g.exons[i as usize].1).max().unwrap_or(0) };
            let e0 = end3(&g.txs[0]);
            if g.txs.iter().any(|t| t.is_empty() || end3(t) != e0) {
                continue;
            }
            let cid = db.gene_cid(gi as u32);
            let (s, e) = g.span();
            if db.genes_overlapping(cid, s, e).len() != 1 {
                continue;
            }
            let tlen = |t: &Vec<u32>| t.iter().map(|&i| g.exons[i as usize].1 - g.exons[i as usize].0).sum::<i64>();
            let t = g.txs.iter().max_by_key(|t| tlen(t)).unwrap();
            let l = tlen(t);
            if l < MIN_LEN {
                continue;
            }
            let lg = len.len() as u32;
            len.push(l);
            let mut ex: Vec<(i64, i64)> = t.iter().map(|&i| g.exons[i as usize]).collect();
            ex.sort_unstable();
            // spliced bases 3' of each exon
            let n = ex.len();
            let mut d0 = vec![0i64; n];
            if minus {
                for k in 1..n {
                    d0[k] = d0[k - 1] + (ex[k - 1].1 - ex[k - 1].0);
                }
            } else {
                for k in (0..n - 1).rev() {
                    d0[k] = d0[k + 1] + (ex[k + 1].1 - ex[k + 1].0);
                }
            }
            for (k, &(s, e)) in ex.iter().enumerate() {
                by_chrom[cid as usize].push(Ex { s, e, g: lg, d0: d0[k], minus });
            }
        }
        for v in by_chrom.iter_mut() {
            v.sort_unstable_by_key(|x| x.s);
        }
        Model { by_chrom, len }
    }
    pub fn genes(&self) -> usize {
        self.len.len()
    }
}

/// aligned bases per (local gene, distance bin) of one sample
pub struct Acc {
    bins: Vec<f32>,
    pub reads: u64,
}

impl Acc {
    pub fn new(m: &Model) -> Acc {
        Acc { bins: vec![0.0; m.len.len() * NB], reads: 0 }
    }
    pub fn add(&mut self, o: &Acc) {
        for (a, b) in self.bins.iter_mut().zip(&o.bins) {
            *a += *b;
        }
        self.reads += o.reads;
    }
    /// the blocks of one read (count c) on chromosome cid
    fn put(&mut self, m: &Model, cid: usize, blocks: &[(i64, i64)], c: f32) {
        let ex = &m.by_chrom[cid];
        let mut hit = false;
        for &(bs, be) in blocks {
            let mut k = ex.partition_point(|x| x.e <= bs);
            while k < ex.len() && ex[k].s < be {
                let x = ex[k];
                let (a, b) = (bs.max(x.s), be.min(x.e));
                if a < b {
                    // distances of bases a..b: (+) d0 + e-1-pos, (-) d0 + pos-s
                    let (lo, hi) = if x.minus { (x.d0 + a - x.s, x.d0 + b - x.s) } else { (x.d0 + x.e - b, x.d0 + x.e - a) };
                    let row = &mut self.bins[x.g as usize * NB..(x.g as usize + 1) * NB];
                    let mut d = lo;
                    while d < hi && d < MAX {
                        let bi = (d / BIN) as usize;
                        let stop = hi.min((bi as i64 + 1) * BIN);
                        row[bi] += c * (stop - d) as f32;
                        d = stop;
                    }
                    hit = true;
                }
                k += 1;
            }
        }
        if hit {
            self.reads += c as u64;
        }
    }
    /// every read of a scan whose barcode is a cell of the table (`group_of[bc] > 0`)
    pub fn scan(&mut self, m: &Model, db: &JcDb, s: &Sjc, group_of: &[u32]) {
        let cid: Vec<Option<usize>> = s.refs.iter().map(|r| db.chrom_id(&r.0).map(|x| x as usize)).collect();
        // a merged pair counts once, through its fragment (not again through its two mates)
        let bad = flags::MULTI | flags::SECONDARY | flags::SUPPL | flags::MERGED;
        let cell = |bc: u32| group_of.get(bc as usize).is_some_and(|&g| g > 0);
        let join = |mut a: Acc, b: Acc| {
            a.add(&b);
            a
        };
        for t in [&s.splice, &s.fsplice] {
            let a = t.par_fold(
                || (Acc::new(m), Vec::new()),
                |(a, blocks), k, c| {
                    if k.flags & bad != 0 || !cell(k.bc) {
                        return;
                    }
                    let Some(Some(ci)) = cid.get(k.ref_id as usize) else { return };
                    blocks.clear();
                    blocks.extend(k.blocks());
                    a.put(m, *ci, blocks, c as f32);
                },
                |a, b| (join(a.0, b.0), a.1),
            );
            self.add(&a.0);
        }
        for t in [&s.exon, &s.fexon] {
            let a = t.par_fold(
                || Acc::new(m),
                |a, k, c| {
                    if k.flags & bad != 0 || !cell(k.bc) {
                        return;
                    }
                    let Some(Some(ci)) = cid.get(k.ref_id as usize) else { return };
                    a.put(m, *ci, &[(k.start0 as i64, k.end0())], c as f32);
                },
                join,
            );
            self.add(&a);
        }
    }
}

/// the profile of an accumulator: per bin the median over the genes of their scaled coverage (`rel`, the reach is read from it), the
/// mean (`mean`) and the pooled ratio (sum of coverage / sum of 3'-end coverage: weighted by expression, `pooled`), each scaled to its
/// peak; genes = genes whose transcript reaches past the bin
pub struct Profile {
    pub rel: Vec<f64>,
    pub mean: Vec<f64>,
    pub pooled: Vec<f64>,
    pub genes: Vec<usize>,
    pub used: usize,
}

fn to_peak(v: &mut [f64]) {
    let peak = v.iter().copied().filter(|x| x.is_finite()).fold(0.0, f64::max);
    if peak > 0.0 {
        for x in v.iter_mut() {
            *x /= peak;
        }
    }
}

pub fn profile(m: &Model, a: &Acc) -> Profile {
    let nn = (NEAR / BIN) as usize;
    let mut vals: Vec<Vec<f32>> = vec![Vec::new(); NB];
    let (mut num, mut den) = (vec![0f64; NB], vec![0f64; NB]);
    let mut used = 0;
    for (g, &l) in m.len.iter().enumerate() {
        let row = &a.bins[g * NB..(g + 1) * NB];
        let near: f64 = row[..nn].iter().map(|&x| x as f64).sum();
        if near < MIN_NEAR_BASES {
            continue;
        }
        used += 1;
        let scale = near / nn as f64;
        let full = ((l / BIN) as usize).min(NB);
        for b in 0..full {
            vals[b].push((row[b] as f64 / scale) as f32);
            num[b] += row[b] as f64;
            den[b] += scale;
        }
    }
    let genes: Vec<usize> = vals.iter().map(|v| v.len()).collect();
    let ok = |b: usize| genes[b] >= MIN_GENES;
    let mut mean: Vec<f64> = (0..NB).map(|b| if ok(b) { vals[b].iter().map(|&x| x as f64).sum::<f64>() / genes[b] as f64 } else { f64::NAN }).collect();
    let mut pooled: Vec<f64> = (0..NB).map(|b| if ok(b) { num[b] / den[b] } else { f64::NAN }).collect();
    let mut rel: Vec<f64> = (0..NB)
        .map(|b| {
            if !ok(b) {
                return f64::NAN;
            }
            let v = &mut vals[b];
            v.sort_unstable_by(|x, y| x.total_cmp(y));
            let n = v.len();
            if n % 2 == 1 { v[n / 2] as f64 } else { (v[n / 2 - 1] as f64 + v[n / 2] as f64) / 2.0 }
        })
        .collect();
    for v in [&mut rel, &mut mean, &mut pooled] {
        to_peak(v);
    }
    Profile { rel, mean, pooled, genes, used }
}

/// first distance after the peak where the profile stays below `level` over HOLD bases (the readable bins); None = never
pub fn reach_at(p: &Profile, level: f64) -> Option<i64> {
    let ok: Vec<usize> = (0..NB).filter(|&b| p.rel[b].is_finite()).collect();
    let pk = ok.iter().copied().max_by(|&a, &b| p.rel[a].total_cmp(&p.rel[b]))?;
    let hold = (HOLD / BIN) as usize;
    for &b in ok.iter().filter(|&&b| b > pk) {
        let w: Vec<f64> = (b..(b + hold).min(NB)).map(|x| p.rel[x]).filter(|x| x.is_finite()).collect();
        if w.len() >= hold / 2 && w.iter().all(|&x| x < level) {
            return Some(b as i64 * BIN);
        }
    }
    None
}

/// The 3' reach of a run (`sc_reach.yml`): of the samples pooled (`reach`: 0 = not found), and of each sample.
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct Reach {
    pub reach: u32,
    pub level: f64,
    pub end: String,
    pub at_50: Option<i64>,
    pub at_25: Option<i64>,
    pub at_05: Option<i64>,
    pub genes: usize,
    pub reads: u64,
    /// sample -> `SampleReach`, in the order of the run
    pub samples: he_yml::Mapping,
    pub build: String,
}

/// The reach of one sample (`Reach::samples`).
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct SampleReach {
    pub reach: Option<i64>,
    pub genes: usize,
    pub reads: u64,
}

impl Reach {
    /// the text of `sc_reach.yml`
    pub fn text(&self) -> Result<String> {
        let mut y = String::new();
        let _ = writeln!(y, "# how far the reads of this 3'-tag data reach into the transcripts (spliced bases from the annotated 3' end)");
        let _ = writeln!(y, "# profile: sc_reach.csv; reach = first distance after the peak where the coverage stays below {:.0} % of its peak over {} bases", LEVEL * 100.0, HOLD);
        y.push_str(&he_yml::yml::to_string(self)?);
        Ok(y)
    }
}

/// The run's reach over the samples `per` and its profiles (`sc_reach.csv`, `profiles_to`): pooled first, then one per sample.
pub fn reach_of(m: &Model, per: &[(String, Acc)], build: &str) -> (Reach, Vec<Profile>) {
    let mut all = Acc::new(m);
    for (_, a) in per {
        all.add(a);
    }
    let pooled = profile(m, &all);
    let mut ps: Vec<Profile> = Vec::with_capacity(per.len() + 1);
    let mut samples = he_yml::Mapping::with_capacity(per.len());
    for (s, a) in per {
        let p = profile(m, a);
        samples.insert(s.as_str().into(), he_yml::yml::to_value(&SampleReach { reach: reach_at(&p, LEVEL), genes: p.used, reads: a.reads }));
        ps.push(p);
    }
    let r = Reach {
        reach: reach_at(&pooled, LEVEL).unwrap_or(0).max(0) as u32,
        level: LEVEL,
        end: "annotated_3p".into(),
        at_50: reach_at(&pooled, 0.5),
        at_25: reach_at(&pooled, 0.25),
        at_05: reach_at(&pooled, 0.05),
        genes: pooled.used,
        reads: all.reads,
        samples,
        build: build.into(),
    };
    ps.insert(0, pooled);
    (r, ps)
}

/// `sc_reach.csv` into a table sink: the profiles `ps` of `reach_of` (pooled, then the samples `names`) by distance bin.
pub fn profiles_to<S: Sink>(s: S, ps: &[Profile], names: &[String]) -> Result<S::Out> {
    let mut head: Vec<String> = ["dist_start", "dist_end", "genes", "rel", "mean", "pooled"].map(String::from).to_vec();
    head.extend(names.iter().map(|n| format!("rel_{n}")));
    let head: Vec<&str> = head.iter().map(String::as_str).collect();
    let mut w = Writer::to_names(s, &head)?;
    let (pooled, per) = ps.split_first().expect("the pooled profile");
    for b in 0..NB {
        w.row_by(|r| {
            r.cell(&(b as i64 * BIN)).cell(&((b as i64 + 1) * BIN)).cell(&pooled.genes[b]);
            for x in [pooled.rel[b], pooled.mean[b], pooled.pooled[b]] {
                r.cell(&Fix::<4>(x));
            }
            for p in per {
                r.cell(&Fix::<4>(p.rel[b]));
            }
        })?;
    }
    Ok(w.into_inner()?)
}

/// the run's reach as files in `out`: `sc_reach.csv` and `sc_reach.yml`; returns the reach (0 = not found)
pub fn write(out: &Path, m: &Model, per: &[(String, Acc)], build: &str) -> Result<u32> {
    let (r, ps) = reach_of(m, per, build);
    let names: Vec<String> = per.iter().map(|x| x.0.clone()).collect();
    let f = std::io::BufWriter::new(fs::File::create(out.join("sc_reach.csv"))?);
    profiles_to(CsvSink::new(f, Format::Csv), &ps, &names)?.flush()?;
    fs::write(out.join(crate::sc::REACH_FILE), r.text()?)?;
    Ok(r.reach)
}
