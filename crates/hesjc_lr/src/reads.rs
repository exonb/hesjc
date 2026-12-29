//! The long reads of a sample as the analyses take them, made from the tables of a `.lsjc` (an ordinary `Sjc`): the primary reads,
//! or the molecules where the scan kept them, by intron chain, each with where it starts and ends; the unspliced ones by span; the
//! support of every junction. Coverage follows from the same reads (`Reads::coverage`).
use anyhow::{anyhow, ensure, Result};
use he_hash::{AHashMap, AHashSet};
use hesjc_core::indexer::sjc::{flags, open, ExKey, Sjc, SpKey};
use std::path::{Path, PathBuf};

pub use hesjc_core::indexer::sjc::BcMeta;

/// Aligned bases a clean junction has on both sides at least.
const MIN_FLANK: u32 = 20;
/// An insertion or deletion this close to a junction makes it unclean.
const INDEL_WIN: u16 = 4;

/// Reads with one intron chain; strand of the transcript: 0 unknown, 1 '+', 2 '-'.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ChainKey {
    pub ref_id: u32,
    pub strand: u8,
    /// introns (start, end), 0-based half-open, in genomic order
    pub j: Vec<(u32, u32)>,
    /// barcode (1-based into `BcMeta::barcodes`, 0 = none); last, so that the cells of a chain follow each other
    pub bc: u32,
}

/// (start, end, reads): the reads with these two ends
pub type Ends = (u32, u32, u32);

#[derive(Clone, Debug)]
pub struct Chain {
    pub key: ChainKey,
    pub n: u32,
    /// sorted
    pub ends: Vec<Ends>,
}

/// Unspliced reads of one span; strand of the alignment: 1 '+', 2 '-'.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Span {
    pub ref_id: u32,
    pub strand: u8,
    pub start: u32,
    pub end: u32,
    pub bc: u32,
}

/// Reads over a junction, and those that show it clean: `MIN_FLANK` aligned bases on both sides, no indel within `INDEL_WIN`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cnt {
    pub all: u32,
    pub clean: u32,
}

#[derive(Clone, Debug, Default)]
pub struct Reads {
    pub sample: String,
    /// study (independent data set) of the file, for evidence counted over studies
    pub study: String,
    pub bam_fp: u64,
    pub refs: Vec<(String, u32)>,
    pub bc: Option<BcMeta>,
    /// sorted by key
    pub chains: Vec<Chain>,
    pub spans: Vec<(Span, u32)>,
    /// (reference, intron start, intron end) -> its reads, all strands and barcodes
    pub juncs: AHashMap<(u32, u32, u32), Cnt>,
}

/// (start, end, depth) of a stretch of equal depth, 0-based half-open
pub type Run = (u32, u32, u32);

#[derive(Default)]
pub struct Coverage {
    /// every read, per reference
    pub all: AHashMap<u32, Vec<Run>>,
    /// the spliced reads of a known strand, per reference and strand
    pub spliced: AHashMap<(u32, u8), Vec<Run>>,
}

/// One library in a window, for plots: depth per base, the junctions inside the window with their reads, and the read chains whose
/// introns all lie inside it with their reads and outermost ends (chains differing only by strand or barcode added up).
pub struct RegionView {
    pub depth: Vec<f64>,
    pub juncs: Vec<(u32, u32, u32)>,
    pub chains: Vec<RegionChain>,
}

pub struct RegionChain {
    pub introns: Vec<(u32, u32)>,
    pub reads: u32,
    pub start: u32,
    pub end: u32,
}

fn primary(fl: u8) -> bool {
    fl & (flags::SECONDARY | flags::SUPPL) == 0
}

/// The junctions of a read, each with whether the read shows it clean.
fn clean(k: &SpKey) -> impl Iterator<Item = ((u32, u32), bool)> + '_ {
    let n = k.j.len();
    k.j.iter().enumerate().map(move |(i, &(js, je))| {
        let left = if i == 0 { k.l } else { js - k.j[i - 1].1 };
        let right = if i + 1 == n { k.r } else { k.j[i + 1].0 - je };
        let far = k.ind.as_ref().and_then(|x| x.cut.get(i)).is_none_or(|c| c.0 > INDEL_WIN && c.1 > INDEL_WIN);
        ((js, je), left >= MIN_FLANK && right >= MIN_FLANK && far)
    })
}

/// Adds up the entries of equal keys, sorted.
fn grouped<K: Ord + Send>(mut v: Vec<(K, u32)>) -> Vec<(K, u32)> {
    he_par::sort_unstable_by(&mut v, |a, b| a.0.cmp(&b.0));
    v.dedup_by(|b, a| {
        let same = a.0 == b.0;
        a.1 += if same { b.1 } else { 0 };
        same
    });
    v
}

/// (chain, (start, end)) entries as chains
fn chains_of(v: Vec<((ChainKey, (u32, u32)), u32)>) -> Vec<Chain> {
    let mut out: Vec<Chain> = Vec::new();
    for ((key, (s, e)), n) in grouped(v) {
        match out.last_mut() {
            Some(c) if c.key == key => {
                c.n += n;
                c.ends.push((s, e, n));
            }
            _ => out.push(Chain { key, n, ends: vec![(s, e, n)] }),
        }
    }
    out
}

fn joined<T>(mut a: Vec<T>, mut b: Vec<T>) -> Vec<T> {
    if a.len() < b.len() {
        std::mem::swap(&mut a, &mut b);
    }
    a.append(&mut b);
    a
}

/// `long:` of the metadata: the study a scan was given
fn study(meta: &str) -> Option<String> {
    let v: he_yml::Value = he_yml::yml::from_str(meta).ok()?;
    Some(v.get("long")?.get("study")?.as_str()?.to_string())
}

impl Reads {
    pub fn read(path: &Path) -> Result<Reads> {
        let s = open(path)?;
        ensure!(s.long, "{}: not long reads (`hesjc scan long`)", path.display());
        Reads::of(&s)
    }

    pub fn of(s: &Sjc) -> Result<Reads> {
        type Sp = (Vec<((ChainKey, (u32, u32)), u32)>, AHashMap<(u32, u32, u32), Cnt>);
        let (sp, ex) = if s.molecules() { (s.try_fpair()?, &s.fpair_ex) } else { (&s.splice, &s.exon) };
        let (chains, juncs) = sp.par_fold(
            Sp::default,
            |a, k: &SpKey, c| {
                if !primary(k.flags) {
                    return;
                }
                for ((js, je), ok) in clean(k) {
                    let e = a.1.entry((k.ref_id, js, je)).or_default();
                    e.all += c;
                    e.clean += if ok { c } else { 0 };
                }
                a.0.push(((ChainKey { ref_id: k.ref_id, strand: k.xs, j: k.j.to_vec(), bc: k.bc }, (k.start0() as u32, k.end0() as u32)), c));
            },
            |a, b| (joined(a.0, b.0), add_juncs(a.1, b.1)),
        );
        let spans = ex.par_fold(
            Vec::new,
            |a, k: &ExKey, c| {
                if primary(k.flags) {
                    a.push((Span { ref_id: k.ref_id, strand: 3 - k.ori.clamp(1, 2), start: k.start0, end: k.start0 + k.alen, bc: k.bc }, c));
                }
            },
            joined,
        );
        Ok(Reads { sample: s.sample.clone(), study: study(&s.meta).unwrap_or_default(), bam_fp: s.bam_fp, refs: s.refs.clone(), bc: s.bc.clone(), chains: chains_of(chains), spans: grouped(spans), juncs })
    }

    /// Samples aligned to the same reference as one, as bulk (barcodes are dropped): a junction is then judged by the evidence of
    /// all of them.
    pub fn pool(v: &[Reads]) -> Result<Reads> {
        let first = v.first().ok_or_else(|| anyhow!("pool: no samples"))?;
        let at: AHashMap<&str, u32> = first.refs.iter().enumerate().map(|(i, r)| (r.0.as_str(), i as u32)).collect();
        let (mut chains, mut spans, mut juncs) = (Vec::new(), Vec::new(), AHashMap::new());
        for l in v {
            let map: Vec<u32> = l.refs.iter().map(|r| at.get(r.0.as_str()).copied().ok_or_else(|| anyhow!("pool: reference {} of {} is not in {}", r.0, l.sample, first.sample))).collect::<Result<_>>()?;
            for c in &l.chains {
                let k = ChainKey { ref_id: map[c.key.ref_id as usize], bc: 0, ..c.key.clone() };
                chains.extend(c.ends.iter().map(|e| ((k.clone(), (e.0, e.1)), e.2)));
            }
            spans.extend(l.spans.iter().map(|(k, n)| (Span { ref_id: map[k.ref_id as usize], bc: 0, ..*k }, *n)));
            juncs = add_juncs(juncs, l.juncs.iter().map(|(k, c)| ((map[k.0 as usize], k.1, k.2), *c)).collect());
        }
        Ok(Reads { sample: v.iter().map(|x| x.sample.as_str()).collect::<Vec<_>>().join("+"), refs: first.refs.clone(), chains: chains_of(chains), spans: grouped(spans), juncs, ..Default::default() })
    }

    /// index of a reference by name, with or without a `chr` prefix
    pub fn ref_id(&self, chrom: &str) -> Option<u32> {
        let bare = |s: &str| s.strip_prefix("chr").unwrap_or(s).to_string();
        let c = bare(chrom);
        self.refs.iter().position(|(n, _)| bare(n) == c).map(|i| i as u32)
    }

    /// The depth of the aligned bases where it reaches `min_depth`.
    pub fn coverage(&self, min_depth: u32) -> Coverage {
        let (mut all, mut spl): (AHashMap<u32, Vec<(u32, i32)>>, AHashMap<(u32, u8), Vec<(u32, i32)>>) = Default::default();
        for (k, n) in &self.spans {
            all.entry(k.ref_id).or_default().extend([(k.start, *n as i32), (k.end, -(*n as i32))]);
        }
        let mut ev = Vec::new();
        for c in &self.chains {
            ev.clear();
            ev.extend(c.ends.iter().flat_map(|e| [(e.0, e.2 as i32), (e.1, -(e.2 as i32))]));
            ev.extend(c.key.j.iter().flat_map(|j| [(j.0, -(c.n as i32)), (j.1, c.n as i32)]));
            all.entry(c.key.ref_id).or_default().extend(&ev);
            if c.key.strand != 0 {
                spl.entry((c.key.ref_id, c.key.strand)).or_default().extend(&ev);
            }
        }
        Coverage { all: all.into_iter().map(|(k, v)| (k, runs(v, min_depth))).collect(), spliced: spl.into_iter().map(|(k, v)| (k, runs(v, min_depth))).collect() }
    }

    pub fn region(&self, chrom: &str, lo: u32, hi: u32) -> Option<RegionView> {
        let rid = self.ref_id(chrom)?;
        let mut step = vec![0i64; hi.saturating_sub(lo) as usize + 1];
        let mut add = |a: u32, b: u32, n: u32| {
            if a < hi && b > lo {
                step[(a.max(lo) - lo) as usize] += n as i64;
                step[(b.min(hi) - lo) as usize] -= n as i64;
            }
        };
        self.spans.iter().filter(|x| x.0.ref_id == rid).for_each(|(k, n)| add(k.start, k.end, *n));
        let mut cm: AHashMap<&[(u32, u32)], (u32, u32, u32)> = AHashMap::default();
        for c in self.chains.iter().filter(|c| c.key.ref_id == rid) {
            let j = &c.key.j;
            c.ends.iter().for_each(|e| {
                add(e.0, j[0].0, e.2);
                add(j[j.len() - 1].1, e.1, e.2);
            });
            j.windows(2).for_each(|w| add(w[0].1, w[1].0, c.n));
            if j[0].0 >= lo && j[j.len() - 1].1 <= hi {
                let x = cm.entry(j).or_insert((0, u32::MAX, 0));
                x.0 += c.n;
                x.1 = x.1.min(c.ends[0].0);
                x.2 = x.2.max(c.ends.iter().map(|e| e.1).max().unwrap_or(0));
            }
        }
        step.pop();
        let depth = step.iter().scan(0i64, |d, x| { *d += x; Some(*d as f64) }).collect();
        let mut juncs: Vec<(u32, u32, u32)> = self.juncs.iter().filter(|(k, _)| k.0 == rid && k.1 >= lo && k.2 <= hi).map(|(k, c)| (k.1, k.2, c.all)).collect();
        juncs.sort_unstable();
        let mut chains: Vec<RegionChain> = cm.into_iter().map(|(j, (reads, start, end))| RegionChain { introns: j.to_vec(), reads, start, end }).collect();
        chains.sort_by(|a, b| b.reads.cmp(&a.reads).then(a.introns.cmp(&b.introns)));
        Some(RegionView { depth, juncs, chains })
    }
}

fn add_juncs(a: AHashMap<(u32, u32, u32), Cnt>, b: AHashMap<(u32, u32, u32), Cnt>) -> AHashMap<(u32, u32, u32), Cnt> {
    let (mut big, small) = if a.len() < b.len() { (b, a) } else { (a, b) };
    for (k, c) in small {
        let e = big.entry(k).or_default();
        e.all += c.all;
        e.clean += c.clean;
    }
    big
}

/// The runs of a depth given as (position, step) events, where it reaches `min_depth`.
fn runs(mut ev: Vec<(u32, i32)>, min_depth: u32) -> Vec<Run> {
    he_par::sort_unstable_by(&mut ev, |a, b| a.0.cmp(&b.0));
    let mut out: Vec<Run> = Vec::new();
    let (mut d, mut at) = (0i64, 0u32);
    for g in ev.chunk_by(|a, b| a.0 == b.0) {
        let p = g[0].0;
        if d >= min_depth.max(1) as i64 {
            match out.last_mut() {
                Some(r) if r.1 == at && r.2 as i64 == d => r.1 = p,
                _ => out.push((at, p, d as u32)),
            }
        }
        d += g.iter().map(|x| x.1 as i64).sum::<i64>();
        at = p;
    }
    out
}

/// Mean depth over [a, b) (0 where nothing is stored).
pub fn mean_depth(runs: &[Run], a: i64, b: i64) -> f64 {
    if b <= a {
        return 0.0;
    }
    let k = runs.partition_point(|r| (r.1 as i64) <= a);
    let s: f64 = runs[k..].iter().take_while(|r| (r.0 as i64) < b).map(|r| ((r.1 as i64).min(b) - (r.0 as i64).max(a)) as f64 * r.2 as f64).sum();
    s / (b - a) as f64
}

/// Study of a BAM: `<grandparent>_<parent>` of the file (GSE1/ont/x.bam -> GSE1_ont).
pub fn study_of(bam: &Path) -> String {
    let p = bam.parent();
    let name = |x: Option<&Path>| x.and_then(|d| d.file_name()).map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let (a, b) = (name(p.and_then(|d| d.parent())), name(p));
    let s = if a.is_empty() { b } else { format!("{a}_{b}") };
    s.chars().map(|c| if c.is_ascii_alphanumeric() || "._-".contains(c) { c } else { '_' }).collect()
}

/// Scan a long-read BAM into `<dir>/<sample>.lsjc` unless an up-to-date file (same options, same BAM) is there; the study and the
/// platform go into its metadata. Returns the file, None when the stored one was kept.
pub fn scan_to(bam: &Path, sample: &str, dir: &Path, o: &hesjc_core::indexer::sjc::ScanOpts, study: &str, platform: &str) -> Result<Option<Sjc>> {
    let f = dir.join(format!("{sample}.lsjc"));
    let want = (hesjc_core::util::cache::Fp::default().file_content(bam).0, o.fp().0);
    if Sjc::peek_fps(&f) == Some(want) {
        return Ok(None);
    }
    let mut s = hesjc_core::indexer::sjc::bam__sjc(bam, sample, o)?;
    s.meta += &format!("long:\n  study: '{}'\n  platform: '{}'\n", study.replace('\'', "''"), platform.replace('\'', "''"));
    s.write(&f)?;
    Ok(Some(s))
}

/// Every `.lsjc` of these folders; a BAM present under two names counts once, a file this version cannot read or of another
/// reference than the first is skipped with a warning.
pub fn load_dirs(dirs: &[PathBuf]) -> Result<Vec<Reads>> {
    let mut files: Vec<PathBuf> = Vec::new();
    for d in dirs {
        let rd = std::fs::read_dir(d).map_err(|e| anyhow!("read {}: {}", d.display(), e))?;
        files.extend(rd.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "lsjc")));
    }
    files.sort_unstable();
    let mut seen = AHashSet::new();
    let mut out: Vec<Reads> = Vec::new();
    for f in files {
        match Reads::read(&f) {
            Err(e) => eprintln!("warning: {} skipped (not readable by this version; scan it again): {e}", f.display()),
            Ok(l) if out.first().is_some_and(|x| x.refs != l.refs) => eprintln!("warning: {} is of another reference than {}; skipped", f.display(), out[0].sample),
            Ok(l) if !seen.insert(l.bam_fp) => eprintln!("warning: {} is a BAM already counted; ignored", f.display()),
            Ok(l) => out.push(l),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sp(js: u32, l: u32, c: u32) -> (SpKey, u32) {
        (SpKey { ref_id: 0, ori: 2, xs: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, l, r: 40, j: vec![(js, js + 100), (js + 150, js + 300)].into(), bc: 0, ind: None }, c)
    }

    #[test]
    fn reads_of_the_tables() {
        let mut s = Sjc { sample: "S".into(), long: true, refs: vec![("chr1".into(), 5000)], ..Default::default() };
        let ex = ExKey { ref_id: 0, ori: 2, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: 960, alen: 40, bc: 0, net: 0 };
        s.set_tables(vec![sp(1000, 10, 1), sp(1000, 50, 2)], vec![(ex, 4)], vec![], vec![]);
        let r = Reads::of(&s).unwrap();
        // one chain, its two pairs of ends; the short left flank is not clean
        assert_eq!((r.chains.len(), r.chains[0].n, r.chains[0].ends.clone()), (1, 3, vec![(950, 1340, 2), (990, 1340, 1)]));
        assert_eq!((r.juncs[&(0, 1000, 1100)], r.juncs[&(0, 1150, 1300)]), (Cnt { all: 3, clean: 2 }, Cnt { all: 3, clean: 3 }));
        assert_eq!(r.spans[0].0.strand, 1);
        let c = &r.coverage(1).all[&0];
        assert_eq!(c[..4], [(950, 960, 2), (960, 990, 6), (990, 1000, 7), (1100, 1150, 3)]);
        assert!((mean_depth(c, 1050, 1150) - 1.5).abs() < 1e-9);
        let v = r.region("1", 940, 1400).unwrap();
        assert_eq!((v.depth[15], v.depth[25], v.chains[0].start, v.chains[0].reads), (2.0, 6.0, 950, 3));
        let p = Reads::pool(&[r.clone(), r]).unwrap();
        assert_eq!((p.chains[0].n, p.chains[0].ends[0].2, p.spans[0].1), (6, 4, 8));
    }

    #[test]
    fn study_names() {
        assert_eq!(study_of(Path::new("db/GSE1/ont v1/x.bam")), "GSE1_ont_v1");
    }
}
