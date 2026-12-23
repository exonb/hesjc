//! Evidence for novel exons: what the `.sjc` of the samples show beyond the JcDb. Per sample the novel junctions, and the coverage
//! next to their splice sites on the outer side, where an exon can lie; then all samples merged by position; then the candidates.
//! Older versions accumulated this next to the annotation (`<annotation>.nsjc/`, still readable: `nsjc_store`).
use crate::feat::cov::{cov_policy, sample_bases, CovFn, Mask};
use crate::feat::evidence::sample_lib;
use crate::feat::{FeatParams, Masks};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::Sjc;
use crate::util::fmt::norm_chrom;
use he_hash::{AHashMap, AHashSet};
use he_rec::Bin;
use std::collections::{BTreeMap, BTreeSet};

/// The merged file of an accumulated store, as older versions wrote it.
pub const MERGED_FMT: crate::util::codec::VFmt = crate::util::codec::VFmt { magic: b"RSNSJM\0\x04", kind: "nsjc merged", min_build: 0, format_build: 1960 };
/// reads of a novel junction in one sample for it to be kept
const MIN_READS: f64 = 2.0;
/// coverage is stored in levels, one level = a factor of this
const LEVEL_STEP: f64 = 1.5;

/// (start, end, level) of a stretch of coverage
pub type Run = (u32, u32, u8);

#[derive(Clone, Debug, PartialEq, Bin)]
pub struct Junc {
    pub js: u32,
    pub je: u32,
    pub reads: u32,
    pub unique: u32,
    pub anchor12: u32,
    pub positions: u32,
    pub plus: u32,
    pub minus: u32,
}

#[derive(Clone, Debug, Default, Bin)]
pub struct ChromEv {
    pub chrom: String,
    pub juncs: Vec<Junc>,
    /// coverage of every read (strand ignored)
    pub runs: Vec<Run>,
    /// coverage of the reads of '+' / '-' transcripts: only from stranded libraries, empty (strand unknown) otherwise
    pub runs_p: Vec<Run>,
    pub runs_m: Vec<Run>,
}

/// Evidence of one BAM.
#[derive(Clone, Debug, Default, Bin)]
pub struct SampleEv {
    pub study: String,
    pub sample: String,
    /// content fingerprint of the BAM
    pub bam_fp: u64,
    pub lib: String,
    /// the library is stranded: `runs_p` / `runs_m` hold the strand-resolved coverage
    pub stranded: bool,
    pub read_length: i64,
    pub bases: f64,
    pub chroms: Vec<ChromEv>,
}

#[derive(Clone, Debug, PartialEq, Bin)]
pub struct MergedJunc {
    pub js: u32,
    pub je: u32,
    pub n_samples: u32,
    /// sorted indices into `Merged::studies`
    pub studies: Vec<u16>,
    pub reads: u64,
    pub unique: u64,
    pub plus: u64,
    pub minus: u64,
}

#[derive(Clone, Debug, Default, Bin)]
pub struct MergedChrom {
    pub chrom: String,
    pub juncs: Vec<MergedJunc>,
    /// size-factor normalised mean coverage of every study (index into `Merged::studies`)
    pub coverage: Vec<(u16, Vec<Run>)>,
    /// strand-resolved: (study, b'+' / b'-', runs) from the stranded samples of the study only (strand unknown elsewhere)
    pub coverage_s: Vec<(u16, u8, Vec<Run>)>,
}

#[derive(Clone, Debug, Bin)]
pub struct SampleMeta {
    pub study: String,
    pub sample: String,
    pub bam_fp: u64,
    pub lib: String,
    pub stranded: bool,
    pub read_length: i64,
}

#[derive(Clone, Debug, Default, Bin)]
pub struct Merged {
    pub species: String,
    pub studies: Vec<String>,
    pub samples: Vec<SampleMeta>,
    pub chroms: Vec<MergedChrom>,
}

fn level_of(depth: f64) -> u8 {
    if depth < 1.0 {
        0
    } else {
        (1.0 + (depth.ln() / LEVEL_STEP.ln()).floor()).min(255.0) as u8
    }
}

fn depth_of(level: u8) -> f64 {
    LEVEL_STEP.powf(level as f64 - 0.5)
}

fn push_run(out: &mut Vec<Run>, s: i64, e: i64, level: u8) {
    if level == 0 || e <= s {
        return;
    }
    match out.last_mut() {
        Some(l) if l.1 as i64 == s && l.2 == level => l.1 = e as u32,
        _ => out.push((s as u32, e as u32, level)),
    }
}

/// The junctions of one sample as the store keeps them: every mate alignment but secondary and supplementary ones; (jcdb chromosome,
/// js, je) -> (reads, unique, shorter anchor >= 12, offset bitmap, '+' reads, '-' reads under the sample's library type).
fn sample__juncs(db: &JcDb, s: &Sjc, lib: crate::indexer::sjc::LibType) -> AHashMap<(u32, i64, i64), (f64, f64, f64, [u64; 8], f64, f64)> {
    use crate::indexer::sjc::{flags, read_strand};
    let cmap: Vec<Option<u32>> = s.refs.iter().map(|r| db.chrom_id(&norm_chrom(&r.0))).collect();
    let mut m: AHashMap<(u32, i64, i64), (f64, f64, f64, [u64; 8], f64, f64)> = AHashMap::new();
    for (k, c) in s.splice.iter() {
        if k.flags & (flags::SECONDARY | flags::SUPPL) != 0 {
            continue;
        }
        let Some(cid) = cmap[k.ref_id as usize] else { continue };
        let c = c as f64;
        let (cp, cm) = match read_strand(k.ori, lib) {
            Ok(None) => (c, c),
            Ok(Some(b'+')) => (c, 0.0),
            Ok(Some(_)) => (0.0, c),
            Err(()) => (0.0, 0.0),
        };
        let total: i64 = k.blocks().iter().map(|b| b.1 - b.0).sum();
        for i in 0..k.j.len() {
            let o = k.offset(i);
            let e = m.entry((cid, k.j[i].0 as i64, k.j[i].1 as i64)).or_insert((0.0, 0.0, 0.0, [0; 8], 0.0, 0.0));
            e.0 += c;
            e.4 += cp;
            e.5 += cm;
            if k.flags & flags::MULTI == 0 {
                e.1 += c;
            }
            if o.min(total - o) >= 12 {
                e.2 += c;
            }
            let b = o.clamp(0, 511) as usize;
            e.3[b / 64] |= 1u64 << (b % 64);
        }
    }
    m
}

/// Stage: one sample + annotation -> its evidence.
pub fn sjc__sample(db: &JcDb, s: &Sjc, study: &str, sample: &str, read_length: i64, p: &FeatParams) -> SampleEv {
    let lg = sample_lib(db, s);
    let lib = lg.lib;
    let stranded = lib != crate::indexer::sjc::LibType::Unstranded;
    let pol = cov_policy();
    let pol_s = crate::indexer::sjc::ReadPolicy { lib, ..cov_policy() };
    let mut by: Vec<Vec<Junc>> = vec![Vec::new(); db.chroms.len()];
    for ((cid, js, je), (reads, unique, a12, bits, plus, minus)) in sample__juncs(db, s, lib) {
        if reads >= MIN_READS && db.junction_mask(cid, js, je) == 0 {
            let positions = bits.iter().map(|x| x.count_ones()).sum();
            by[cid as usize].push(Junc { js: js as u32, je: je as u32, reads: reads as u32, unique: unique as u32, anchor12: a12 as u32, positions, plus: plus as u32, minus: minus as u32 });
        }
    }
    let mut refs: Vec<Option<u32>> = vec![None; db.chroms.len()];
    for (r, (name, _)) in s.refs.iter().enumerate() {
        if let Some(c) = db.chrom_id(&norm_chrom(name)) {
            refs[c as usize] = Some(r as u32);
        }
    }
    let (far, flank) = (p.novel_max_len, p.novel_flank);
    let used: Vec<usize> = (0..db.chroms.len()).filter(|&c| !by[c].is_empty()).collect();
    let chroms: Vec<ChromEv> = he_par::map(&used, |&c| {
            let mut juncs = by[c].clone();
            juncs.sort_unstable_by_key(|j| (j.js, j.je));
            let m = Masks::of(db, c as u32);
            // an exon can only lie on the outer side of a splice site outside the annotated exons of its strand
            let mut win: Vec<(i64, i64)> = Vec::new();
            for j in &juncs {
                let mk = if j.minus == 0 { &m.plus } else if j.plus == 0 { &m.minus } else { &m.all };
                let (js, je) = (j.js as i64, j.je as i64);
                if !mk.contains(je) {
                    win.push(((je - flank).max(0), je + far + flank));
                }
                if !mk.contains(js - 1) {
                    win.push(((js - far - flank).max(0), js + flank));
                }
            }
            let mut runs: Vec<Run> = Vec::new();
            let (mut runs_p, mut runs_m): (Vec<Run>, Vec<Run>) = (Vec::new(), Vec::new());
            if let Some(r) = refs[c] {
                let f = CovFn::of_sample(s, r, &pol);
                let wm = Mask::new(win);
                for &(a, b) in wm.intervals() {
                    for (x, y, d) in f.runs(a, b) {
                        push_run(&mut runs, x, y, level_of(d));
                    }
                }
                if stranded {
                    for (st, out) in [(b'+', &mut runs_p), (b'-', &mut runs_m)] {
                        let fs = CovFn::of_sample_strand(s, r, &pol_s, Some(st));
                        for &(a, b) in wm.intervals() {
                            for (x, y, d) in fs.runs(a, b) {
                                push_run(out, x, y, level_of(d));
                            }
                        }
                    }
                }
            }
            ChromEv { chrom: db.chroms[c].clone(), juncs, runs, runs_p, runs_m }
        });
    SampleEv { study: study.into(), sample: sample.into(), bam_fp: s.bam_fp, lib: format!("{:?}", lib), stranded, read_length, bases: sample_bases(s, &pol), chroms }
}

/// The `.sjc` files of a list, folders replaced by the `.sjc` files in them.
pub fn sjc_files(list: &[std::path::PathBuf]) -> anyhow::Result<Vec<std::path::PathBuf>> {
    let mut out = Vec::new();
    for f in list {
        if f.is_dir() {
            let mut v: Vec<_> = std::fs::read_dir(f)?.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "sjc")).collect();
            v.sort_unstable();
            out.extend(v);
        } else {
            out.push(f.clone());
        }
    }
    anyhow::ensure!(!out.is_empty(), "no .sjc files");
    Ok(out)
}

/// Evidence of `.sjc` files (or folders of them), merged. `at_once` files are in memory together; only their evidence stays.
/// The study of a file is `study`, else the folder it lies in.
pub fn files__merged(db: &JcDb, list: &[std::path::PathBuf], study: Option<&str>, at_once: usize, read_length: i64, p: &FeatParams) -> anyhow::Result<Merged> {
    use anyhow::Context;
    let files = sjc_files(list)?;
    let mut all: Vec<SampleEv> = Vec::with_capacity(files.len());
    for part in files.chunks(at_once.max(1)) {
        let evs = he_par::map(part, |f| -> anyhow::Result<SampleEv> {
            let folder = || std::path::absolute(f).ok().and_then(|p| Some(p.parent()?.file_name()?.to_string_lossy().to_string())).unwrap_or_default();
            let study = study.map_or_else(folder, |s| s.to_string());
            let sample = f.file_stem().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
            let s = crate::indexer::sjc::read(f).with_context(|| f.display().to_string())?;
            Ok(sjc__sample(db, &s, &study, &sample, read_length, p))
        });
        all.extend(evs.into_iter().collect::<anyhow::Result<Vec<_>>>()?);
    }
    all.sort_by(|a, b| (&a.study, &a.sample).cmp(&(&b.study, &b.sample)));
    Ok(samples__merged("", &all))
}

/// Stage: sample evidence -> merged by position. A BAM present under two names counts once.
pub fn samples__merged(species: &str, samples: &[SampleEv]) -> Merged {
    let mut seen: AHashSet<u64> = AHashSet::new();
    let kept: Vec<&SampleEv> = samples
        .iter()
        .filter(|s| {
            let new = seen.insert(s.bam_fp);
            if !new {
                eprintln!("warning: nsjc: {} / {} is a BAM already counted; ignored", s.study, s.sample);
            }
            new
        })
        .collect();
    let studies: Vec<String> = kept.iter().map(|s| s.study.clone()).collect::<BTreeSet<_>>().into_iter().collect();
    let study_of: AHashMap<&str, u16> = studies.iter().enumerate().map(|(i, s)| (s.as_str(), i as u16)).collect();
    let log_mean = kept.iter().map(|s| s.bases.max(1.0).ln()).sum::<f64>() / kept.len().max(1) as f64;
    let names: BTreeSet<&str> = kept.iter().flat_map(|s| s.chroms.iter().map(|c| c.chrom.as_str())).collect();
    let names: Vec<&str> = names.into_iter().collect();
    let chroms = he_par::map(&names, |&name| {
            let mut acc: BTreeMap<(u32, u32), MergedJunc> = BTreeMap::new();
            // study -> (samples of the study, (position, signed normalised depth))
            let mut cov: BTreeMap<u16, (u32, Vec<(u32, f64)>)> = BTreeMap::new();
            let mut cov_s: BTreeMap<(u16, u8), (u32, Vec<(u32, f64)>)> = BTreeMap::new();
            for s in &kept {
                let st = study_of[s.study.as_str()];
                let entry = cov.entry(st).or_default();
                entry.0 += 1;
                if s.stranded {
                    cov_s.entry((st, b'+')).or_default().0 += 1;
                    cov_s.entry((st, b'-')).or_default().0 += 1;
                }
                let Some(c) = s.chroms.iter().find(|c| c.chrom == name) else { continue };
                if s.stranded {
                    let sfac = (s.bases.max(1.0).ln() - log_mean).exp();
                    for (sd, runs) in [(b'+', &c.runs_p), (b'-', &c.runs_m)] {
                        let e = cov_s.get_mut(&(st, sd)).unwrap();
                        for &(a, b, l) in runs {
                            let d = depth_of(l) / sfac;
                            e.1.push((a, d));
                            e.1.push((b, -d));
                        }
                    }
                }
                for j in &c.juncs {
                    let m = acc.entry((j.js, j.je)).or_insert(MergedJunc { js: j.js, je: j.je, n_samples: 0, studies: Vec::new(), reads: 0, unique: 0, plus: 0, minus: 0 });
                    m.n_samples += 1;
                    if !m.studies.contains(&st) {
                        m.studies.push(st);
                        m.studies.sort_unstable();
                    }
                    (m.reads, m.unique, m.plus, m.minus) = (m.reads + j.reads as u64, m.unique + j.unique as u64, m.plus + j.plus as u64, m.minus + j.minus as u64);
                }
                let sf = s.bases.max(1.0).ln() - log_mean;
                for &(a, b, l) in &c.runs {
                    let d = depth_of(l) / sf.exp();
                    entry.1.push((a, d));
                    entry.1.push((b, -d));
                }
            }
            // the studies' depth curves side by side (the big chromosomes hold most of the events)
            let coverage = he_par::map_owned(cov.into_iter().collect(), |(st, (n, ev))| (st, events__runs(n, ev)));
            let coverage_s = he_par::map_owned(cov_s.into_iter().filter(|(_, (n, ev))| *n > 0 && !ev.is_empty()).collect(), |((st, sd), (n, ev))| (st, sd, events__runs(n, ev)));
            MergedChrom { chrom: name.to_string(), juncs: acc.into_values().collect(), coverage, coverage_s }
        });
    let samples = kept.iter().map(|s| SampleMeta { study: s.study.clone(), sample: s.sample.clone(), bam_fp: s.bam_fp, lib: s.lib.clone(), stranded: s.stranded, read_length: s.read_length }).collect();
    Merged { species: species.into(), studies, samples, chroms }
}

/// The depth steps (position, signed normalised depth) of `n` samples -> the level runs of their mean depth.
fn events__runs(n: u32, mut ev: Vec<(u32, f64)>) -> Vec<Run> {
    ev.sort_unstable_by(|x, y| x.0.cmp(&y.0));
    let mut runs: Vec<Run> = Vec::new();
    let (mut depth, mut i) = (0.0, 0);
    while i < ev.len() {
        let p = ev[i].0;
        while i < ev.len() && ev[i].0 == p {
            depth += ev[i].1;
            i += 1;
        }
        if i < ev.len() {
            push_run(&mut runs, p as i64, ev[i].0 as i64, level_of(depth / n as f64));
        }
    }
    runs
}

/// Mean level-coded depth over the parts of [a, b) outside `m`, and the length of those parts.
fn outside(runs: &[Run], m: &Mask, a: i64, b: i64) -> (f64, i64) {
    if b <= a {
        return (0.0, 0);
    }
    let sum = |x: i64, y: i64| -> f64 {
        let k = runs.partition_point(|r| (r.1 as i64) <= x);
        runs[k..].iter().take_while(|r| (r.0 as i64) < y).map(|r| ((r.1 as i64).min(y) - (r.0 as i64).max(x)) as f64 * depth_of(r.2)).sum()
    };
    let (mut s, mut l) = (sum(a, b), b - a);
    for (x, y) in m.within(a, b) {
        s -= sum(x, y);
        l -= y - x;
    }
    (s, l)
}

fn mean(runs: &[Run], a: i64, b: i64) -> f64 {
    outside(runs, &Mask::default(), a, b).0 / (b - a).max(1) as f64
}

/// One side of a candidate exon: the novel junctions ending (left) or starting (right) at its splice site.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Side {
    /// the other end of the strongest junction (js of the left one, je of the right one)
    pub other: i64,
    /// reads of that strongest junction
    pub best: u64,
    pub n_junctions: u32,
    pub reads: u64,
    /// most samples of one junction
    pub samples: u32,
    pub studies: BTreeSet<u16>,
}

/// A novel exon candidate [start, end): a novel junction ends at `start` and another starts at `end`, both splice sites
/// outside the annotated exons of the strand, no annotated exon inside. [nearest ends paired, as `novel::chrom__novel`]
#[derive(Clone, Debug, PartialEq)]
pub struct Cand {
    pub chrom: String,
    /// b'+', b'-', or b'.' when junctions of both strands pair the same ends
    pub strand: u8,
    pub start: i64,
    pub end: i64,
    pub left: Side,
    pub right: Side,
    /// coverage inside clearly above the flanks in a study of either junction
    pub peak: bool,
    /// the same on the coverage of the candidate's strand, in the studies with stranded libraries; None = strand unknown (candidate on both
    /// strands, or no stranded study)
    pub peak_s: Option<bool>,
}

impl Cand {
    /// both junctions seen in one study
    pub fn same_study(&self) -> bool {
        self.left.studies.intersection(&self.right.studies).next().is_some()
    }
}

fn add_side(s: &mut Side, other: i64, j: &MergedJunc) {
    if s.n_junctions == 0 || (j.reads, std::cmp::Reverse(other)) > (s.best, std::cmp::Reverse(s.other)) {
        s.other = other;
        s.best = j.reads;
    }
    s.n_junctions += 1;
    s.reads += j.reads;
    s.samples = s.samples.max(j.n_samples);
    s.studies.extend(j.studies.iter().copied());
}

/// Stage: merged evidence + annotation -> candidate novel exons of every chromosome.
pub fn merged__candidates(m: &Merged, db: &JcDb, p: &FeatParams) -> Vec<Cand> {
    let mut out: Vec<Cand> = he_par::map(&m.chroms, |c| {
            let Some(cid) = db.chrom_id(&c.chrom) else { return Vec::new() };
            let masks = Masks::of(db, cid);
            let mut cands: BTreeMap<(i64, i64), Cand> = BTreeMap::new();
            for (st, mk) in [(b'+', &masks.plus), (b'-', &masks.minus)] {
                let mut starts: BTreeMap<i64, Side> = BTreeMap::new();
                let mut ends: BTreeMap<i64, Side> = BTreeMap::new();
                for j in c.juncs.iter().filter(|j| if st == b'+' { j.plus > 0 } else { j.minus > 0 }) {
                    if !mk.contains(j.je as i64) {
                        add_side(starts.entry(j.je as i64).or_default(), j.js as i64, j);
                    }
                    if !mk.contains(j.js as i64 - 1) {
                        add_side(ends.entry(j.js as i64).or_default(), j.je as i64, j);
                    }
                }
                let a: Vec<i64> = starts.keys().copied().collect();
                let d: Vec<i64> = ends.keys().copied().collect();
                for &x in &a {
                    let k = d.partition_point(|&y| y <= x);
                    if k >= d.len() || d[k] - x > p.novel_max_len {
                        continue;
                    }
                    let y = d[k];
                    let ka = a.partition_point(|&z| z < y);
                    if ka == 0 || a[ka - 1] != x || mk.overlaps(x, y) {
                        continue;
                    }
                    match cands.get_mut(&(x, y)) {
                        Some(e) => {
                            e.strand = b'.';
                            e.left.studies.extend(starts[&x].studies.iter().copied());
                            e.right.studies.extend(ends[&y].studies.iter().copied());
                        }
                        None => {
                            cands.insert((x, y), Cand { chrom: c.chrom.clone(), strand: st, start: x, end: y, left: starts[&x].clone(), right: ends[&y].clone(), peak: false, peak_s: None });
                        }
                    }
                }
            }
            let cov: AHashMap<u16, &Vec<Run>> = c.coverage.iter().map(|(st, r)| (*st, r)).collect();
            let cov_s: AHashMap<(u16, u8), &Vec<Run>> = c.coverage_s.iter().map(|(st, sd, r)| ((*st, *sd), r)).collect();
            cands
                .into_values()
                .map(|mut e| {
                    let (x, y) = (e.start, e.end);
                    e.peak = e.left.studies.union(&e.right.studies).any(|st| {
                        let Some(runs) = cov.get(st) else { return false };
                        let din = mean(runs, x, y);
                        let (a1, l1) = outside(runs, &masks.all, x - p.novel_flank, x);
                        let (a2, l2) = outside(runs, &masks.all, y, y + p.novel_flank);
                        let bg = if l1 + l2 > 0 { (a1 + a2) / (l1 + l2) as f64 } else { 0.0 };
                        (din + 0.5) / (bg + 0.5) >= p.novel_fold && din >= p.novel_min_depth
                    });
                    if e.strand == b'+' || e.strand == b'-' {
                        let mk = masks.strand(e.strand);
                        let sts: Vec<u16> = e.left.studies.union(&e.right.studies).copied().filter(|st| cov_s.contains_key(&(*st, e.strand))).collect();
                        if !sts.is_empty() {
                            e.peak_s = Some(sts.iter().any(|st| {
                                let runs = cov_s[&(*st, e.strand)];
                                let din = mean(runs, x, y);
                                let (a1, l1) = outside(runs, mk, x - p.novel_flank, x);
                                let (a2, l2) = outside(runs, mk, y, y + p.novel_flank);
                                let bg = if l1 + l2 > 0 { (a1 + a2) / (l1 + l2) as f64 } else { 0.0 };
                                (din + 0.5) / (bg + 0.5) >= p.novel_fold && din >= p.novel_min_depth
                            }));
                        }
                    }
                    e
                })
                .collect::<Vec<_>>()
        })
        .into_iter()
        .flatten()
        .collect();
    out.sort_by(|a, b| (&a.chrom, a.start, a.end).cmp(&(&b.chrom, b.start, b.end)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn j(js: u32, je: u32, reads: u32) -> Junc {
        Junc { js, je, reads, unique: reads, anchor12: reads, positions: 2, plus: reads, minus: reads }
    }
    fn sample(study: &str, name: &str, fp: u64, juncs: Vec<Junc>, runs: Vec<Run>) -> SampleEv {
        SampleEv { study: study.into(), sample: name.into(), bam_fp: fp, lib: "Unstranded".into(), stranded: false, read_length: 150, bases: 1000.0, chroms: vec![ChromEv { chrom: "chr1".into(), juncs, runs, runs_p: vec![], runs_m: vec![] }] }
    }

    #[test]
    fn levels_and_runs() {
        assert_eq!((level_of(0.5), level_of(1.0), level_of(1.5)), (0, 1, 2));
        let mut r = Vec::new();
        push_run(&mut r, 0, 10, 2);
        push_run(&mut r, 10, 20, 2);
        push_run(&mut r, 25, 30, 2);
        push_run(&mut r, 30, 40, 0);
        assert_eq!(r, vec![(0, 20, 2), (25, 30, 2)]);
    }

    #[test]
    fn merge_counts_studies_and_a_bam_once() {
        let s = [sample("A", "s1", 1, vec![j(100, 200, 3)], vec![]), sample("A", "s2", 2, vec![j(100, 200, 4)], vec![]), sample("B", "s3", 3, vec![j(100, 200, 5), j(300, 400, 2)], vec![]), sample("C", "copy_of_s3", 3, vec![j(100, 200, 5)], vec![])];
        let m = samples__merged("mm39", &s);
        assert_eq!((m.studies.clone(), m.samples.len()), (vec!["A".to_string(), "B".to_string()], 3));
        let a = &m.chroms[0].juncs[0];
        assert_eq!((a.n_samples, a.studies.clone(), a.reads), (3, vec![0, 1], 12));
        assert_eq!(m.chroms[0].juncs[1].studies, vec![1]);
    }

    #[test]
    fn candidate_exon_between_two_novel_junctions() {
        // annotated gene: exons [0,100) and [1000,1100); novel exon [400,500) spliced in from both sides in two studies
        use crate::indexer::jcdb::Gene;
        let g = Gene { id: "g".into(), name: "G".into(), chrom: "chr1".into(), strand: b'+', exons: vec![(0, 100), (1000, 1100)], txs: vec![vec![0, 1]], tx_bio: vec![1], tx_flags: vec![1], tx_cds: vec![None], ..Default::default() };
        let mut db = JcDb { chroms: vec!["chr1".into()], genes: vec![g], ..Default::default() };
        db.finish();
        let s = [sample("A", "s1", 1, vec![j(100, 400, 5), j(500, 1000, 4)], vec![]), sample("B", "s2", 2, vec![j(100, 400, 3), j(500, 1000, 2), j(90, 400, 9)], vec![])];
        let m = samples__merged("mm39", &s);
        let c = merged__candidates(&m, &db, &FeatParams::default());
        assert_eq!(c.len(), 1);
        let e = &c[0];
        assert_eq!((e.strand, e.start, e.end), (b'.', 400, 500));
        assert_eq!((e.left.other, e.left.best, e.left.n_junctions, e.left.samples), (90, 9, 2, 2));
        assert_eq!((e.right.other, e.right.reads, e.right.samples), (1000, 6, 2));
        assert!(e.same_study());
    }

    #[test]
    fn strand_coverage_only_from_stranded_samples() {
        let mut a = sample("A", "s1", 1, vec![], vec![(0, 10, 4)]);
        a.stranded = true;
        a.chroms[0].runs_p = vec![(0, 10, 4)];
        let b = sample("A", "s2", 2, vec![], vec![(0, 10, 4)]);
        let m = samples__merged("mm39", &[a, b]);
        let c = &m.chroms[0];
        // the unstranded coverage is the mean of both samples, the '+' coverage that of the stranded one alone, '-' has none
        assert_eq!(c.coverage, vec![(0, vec![(0, 10, level_of(depth_of(4)))])]);
        assert_eq!(c.coverage_s.iter().filter(|x| x.1 == b'+').map(|x| x.2.clone()).next(), Some(vec![(0, 10, level_of(depth_of(4)))]));
        assert!(c.coverage_s.iter().all(|x| x.1 != b'-' || x.2.is_empty()));
    }

    #[test]
    fn study_coverage_is_the_mean_of_its_samples() {
        let d = depth_of(4);
        let s = [sample("A", "s1", 1, vec![], vec![(0, 10, 4)]), sample("A", "s2", 2, vec![], vec![(0, 10, 4)])];
        let m = samples__merged("mm39", &s);
        assert_eq!(m.chroms[0].coverage, vec![(0, vec![(0, 10, level_of(d))])]);
    }
}
