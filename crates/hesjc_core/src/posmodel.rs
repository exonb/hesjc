//! The per-sample position model: each gene cut at every annotated exon end into exon parts and intron parts ("pieces"), the
//! reads of every piece in each sample (one pass over the `.sjc`, `count_sample`, which also gives the junction reads, the border
//! crossings of chosen positions and the depth of chosen stretches), and the 3' bias of each sample fitted on the exon parts
//! (`position_shape`: f_s(t) = a t + c max(0, t - b), log2, t = relative position 5' -> 3' along the gene's merged exons).
//! Shared by the DEG test (`pos_fix`) and programs built on this library.
//!
//! The model is fitted on the constitutive exon parts (in every full-length transcript of the gene, Ensembl `basic`, else every one:
//! alternative ends and 3' UTRs, where a real
//! change of the 3' end lies, are no part of the fit) of `MIN_LEN` bases or more whose mean depth over the samples is at least
//! `MIN_DEPTH`, genes with at least `MIN_PARTS` of them; with fewer than `MIN_CORE_GENES` such genes, on every exon part. Value
//! log2(depth + 1) less its mean over the samples (`he_stats::posfix::fit_position_shape`).
use he_stats::posfix::{fit_position_shape, PosShape};
use crate::feat::cov::CovFn;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, ReadPolicy, Sjc};
use he_hash::AHashMap;

/// bases a block must reach past a border on both sides to cross it
pub const ANCHOR: i64 = 8;

/// exon parts of the position model: length, mean depth, parts per gene
const MIN_LEN: i64 = 50;
const MIN_DEPTH: f64 = 5.0;
const MIN_PARTS: usize = 10;
/// genes the constitutive parts must give, else the fit takes every exon part
const MIN_CORE_GENES: usize = 500;

/// One piece of a gene
pub struct Piece {
    pub gene: usize,
    pub start: i64,
    pub end: i64,
    pub exonic: bool,
    /// in an exon of every transcript of the gene
    pub core: bool,
    pub t: f64,
}

/// bins of the piece index: 2^14 = 16 kb
const BIN_SHIFT: u32 = 14;

/// The pieces of one `cs`, by 16 kb bin: bin j lists (start, end, piece) of every piece that overlaps it
struct Bins {
    /// bin j holds `items[first[j] .. first[j + 1]]`
    first: Vec<u32>,
    items: Vec<(i64, i64, u32)>,
}

/// The pieces of every gene, indexed per `cs` by bin
pub struct Pieces {
    pub list: Vec<Piece>,
    ix: AHashMap<u32, Bins>,
}

impl Pieces {
    pub fn new(db: &JcDb) -> Pieces {
        let mut list = Vec::new();
        let mut by_cs: AHashMap<u32, Vec<(i64, i64, u32)>> = AHashMap::new();
        for (gi, g) in db.genes.iter().enumerate() {
            let flat = flat_exons(db, gi);
            let (Some(first), Some(last)) = (flat.first(), flat.last()) else { continue };
            let mut cuts: Vec<i64> = g.exons.iter().flat_map(|&(s, e)| [s, e]).collect();
            cuts.sort_unstable();
            cuts.dedup();
            let c = cs(db.gene_cid(gi as u32), g.strand);
            let full = full_txs(g);
            let e = by_cs.entry(c).or_default();
            for w in cuts.windows(2) {
                let (a, b) = (w[0], w[1]);
                if b <= a || a < first.0 || b > last.1 {
                    continue;
                }
                let exonic = flat.iter().any(|&(x, y)| x <= a && b <= y);
                let core = exonic && in_every(g, &full, a, b);
                e.push((a, b, list.len() as u32));
                list.push(Piece { gene: gi, start: a, end: b, exonic, core, t: tpos(&flat, g.strand == b'-', (a + b) / 2) });
            }
        }
        let ix = by_cs.into_iter().map(|(c, v)| (c, Bins::new(v))).collect();
        Pieces { list, ix }
    }
    pub fn len(&self) -> usize {
        self.list.len()
    }
    /// add an aligned block [a, b) of strand key `c`, weight `w` per base, to the pieces it overlaps
    pub fn add(&self, c: u32, a: i64, b: i64, w: f64, out: &mut [f32]) {
        let Some(x) = self.ix.get(&c) else { return };
        if b <= a {
            return;
        }
        let nb = x.first.len() - 1;
        let (j0, j1) = (bin(a.max(0)), bin((b - 1).max(0)).min(nb.saturating_sub(1)));
        for j in j0..=j1 {
            if j >= nb {
                break;
            }
            for &(s, e, k) in &x.items[x.first[j] as usize..x.first[j + 1] as usize] {
                let (lo, hi) = (s.max(a), e.min(b));
                // a piece in several bins is taken in the bin of its overlap's start, once
                if hi > lo && bin(lo) == j {
                    out[k as usize] += ((hi - lo) as f64 * w) as f32;
                }
            }
        }
    }
}

fn bin(x: i64) -> usize {
    (x >> BIN_SHIFT) as usize
}

impl Bins {
    fn new(v: Vec<(i64, i64, u32)>) -> Bins {
        let nb = v.iter().map(|x| bin((x.1 - 1).max(0)) + 1).max().unwrap_or(0);
        let mut count = vec![0u32; nb + 1];
        for &(s, e, _) in &v {
            for j in bin(s.max(0))..=bin((e - 1).max(0)) {
                count[j + 1] += 1;
            }
        }
        for j in 0..nb {
            count[j + 1] += count[j];
        }
        let mut items = vec![(0, 0, 0); count[nb] as usize];
        let mut at = count.clone();
        for &(s, e, k) in &v {
            for j in bin(s.max(0))..=bin((e - 1).max(0)) {
                items[at[j] as usize] = (s, e, k);
                at[j] += 1;
            }
        }
        Bins { first: count, items }
    }
}

/// The samples' position model with their names: fitted once per run on the scans (`shape_of`), shared by the DEG test and the
/// bin tests of programs built on this library
#[derive(Clone, Debug)]
pub struct SampleShape {
    pub names: Vec<String>,
    pub shape: PosShape,
}

impl SampleShape {
    /// The model of `names` (in that order), None when one of them is not in it
    pub fn of(&self, names: &[String]) -> Option<PosShape> {
        let beta = names.iter().map(|n| self.names.iter().position(|x| x == n).map(|i| self.shape.beta[i])).collect::<Option<Vec<_>>>()?;
        Some(PosShape { beta, ..self.shape.clone() })
    }
    /// slope a of every sample of `names` (None when one is missing)
    pub fn slopes(&self, names: &[String]) -> Option<Vec<f64>> {
        self.of(names).map(|s| s.beta.iter().map(|x| x.0).collect())
    }
    /// the shape's effect on a whole gene's count of every sample of `names` (`PosShape::count_bias`; None when one is missing)
    pub fn count_bias(&self, names: &[String]) -> Option<Vec<f64>> {
        self.of(names).map(|s| (0..names.len()).map(|i| s.count_bias(i)).collect())
    }
}

/// The position model of the samples `idx` from their scans alone (the piece coverage of layer B, as a bin test counts it)
pub fn shape_of(db: &JcDb, samples: crate::samples::Samples, names: &[String], idx: &[usize], lib: crate::indexer::sjc::LibType, read_len: f64) -> anyhow::Result<SampleShape> {
    let pieces = Pieces::new(db);
    let keep = Keep { borders: AHashMap::new(), depth: AHashMap::new() };
    let cov: Vec<Vec<f32>> = samples.map(idx, &|s| count_sample(db, s, &keep, &pieces, lib, read_len).pieces)?;
    let refs: Vec<&[f32]> = cov.iter().map(|v| v.as_slice()).collect();
    Ok(SampleShape { names: idx.iter().map(|&i| names[i].clone()).collect(), shape: position_shape(&pieces, &refs, read_len) })
}

/// `shape_of` on resident scans (in their order; names = their samples)
pub fn shape_of_sjcs(db: &JcDb, sjcs: &[&Sjc], lib: crate::indexer::sjc::LibType, read_len: f64) -> SampleShape {
    let pieces = Pieces::new(db);
    let keep = Keep { borders: AHashMap::new(), depth: AHashMap::new() };
    let cov: Vec<Vec<f32>> = he_par::map(sjcs, |s| count_sample(db, s, &keep, &pieces, lib, read_len).pieces);
    let refs: Vec<&[f32]> = cov.iter().map(|v| v.as_slice()).collect();
    SampleShape { names: sjcs.iter().map(|s| s.sample.clone()).collect(), shape: position_shape(&pieces, &refs, read_len) }
}

/// The position model of the samples from their exon parts (`samples[s][piece]`: the piece coverage of sample s)
pub fn position_shape(pieces: &Pieces, samples: &[&[f32]], read_len: f64) -> PosShape {
    let f = frame_parts(pieces, samples, read_len);
    fit_position_shape(&frame_points(pieces, &f.0, &f.1, samples, read_len), samples.len())
}

/// A fixed frame of the position model: the exon parts of a fit and each part's mean log2 depth over the samples that made it, and
/// the turning point. A sample's shape in the frame is its own fit against these means (`frame_slopes`), the same whatever samples
/// are counted with it: the shapes of samples counted at different times (a library growing study by study) stay comparable.
#[derive(Clone, Debug, Default)]
pub struct ShapeFrame {
    /// piece indices, by gene
    pub parts: Vec<u32>,
    pub mean: Vec<f64>,
    pub b: f64,
}

/// The frame of the samples (their position model's parts, means and turning point)
pub fn shape_frame(pieces: &Pieces, samples: &[&[f32]], read_len: f64) -> ShapeFrame {
    let (parts, mean) = frame_parts(pieces, samples, read_len);
    let b = fit_position_shape(&frame_points(pieces, &parts, &mean, samples, read_len), samples.len()).b;
    ShapeFrame { parts, mean, b }
}

/// slope a of every sample in the frame `f`
pub fn frame_slopes(pieces: &Pieces, f: &ShapeFrame, samples: &[&[f32]], read_len: f64) -> Vec<f64> {
    he_stats::posfix::fit_shape_knots(&frame_points(pieces, &f.parts, &f.mean, samples, read_len), samples.len(), &[f.b]).beta.iter().map(|x| x.0).collect()
}

fn log_depth(p: &Piece, x: f32, read_len: f64) -> f64 {
    (x as f64 * read_len / (p.end - p.start) as f64 + 1.0).log2()
}

/// The parts of the fit (constitutive exon parts, else every exon part when they give too few genes) with their mean log2 depth
fn frame_parts(pieces: &Pieces, samples: &[&[f32]], read_len: f64) -> (Vec<u32>, Vec<f64>) {
    let core = frame_parts_of(pieces, samples, read_len, true);
    if core.2 >= MIN_CORE_GENES {
        return (core.0, core.1);
    }
    let all = frame_parts_of(pieces, samples, read_len, false);
    (all.0, all.1)
}

/// the parts (by gene) of `MIN_LEN` bases or more with a mean depth of `MIN_DEPTH`, genes with `MIN_PARTS` of them; their means, genes
fn frame_parts_of(pieces: &Pieces, samples: &[&[f32]], read_len: f64, core: bool) -> (Vec<u32>, Vec<f64>, usize) {
    let ns = samples.len() as f64;
    let mut by_gene: AHashMap<usize, Vec<usize>> = AHashMap::new();
    for (k, p) in pieces.list.iter().enumerate() {
        if p.exonic && (p.core || !core) && p.end - p.start >= MIN_LEN {
            by_gene.entry(p.gene).or_default().push(k);
        }
    }
    let mut keys: Vec<usize> = by_gene.keys().copied().collect();
    keys.sort_unstable();
    let (mut parts, mut mean, mut ng) = (Vec::new(), Vec::new(), 0);
    for gi in keys {
        let kept: Vec<(u32, f64)> = by_gene[&gi]
            .iter()
            .filter_map(|&k| {
                let p = &pieces.list[k];
                let len = (p.end - p.start) as f64;
                let d: f64 = samples.iter().map(|s| s[k] as f64 * read_len / len).sum::<f64>() / ns;
                (d >= MIN_DEPTH).then(|| (k as u32, (samples.iter().map(|s| log_depth(p, s[k], read_len)).sum::<f64>() / ns)))
            })
            .collect();
        if kept.len() >= MIN_PARTS {
            ng += 1;
            for (k, m) in kept {
                parts.push(k);
                mean.push(m);
            }
        }
    }
    (parts, mean, ng)
}

/// The fit's points per gene (t, [sample] log2 value less the part's mean) of the parts `parts` (by gene)
fn frame_points(pieces: &Pieces, parts: &[u32], mean: &[f64], samples: &[&[f32]], read_len: f64) -> Vec<(Vec<f64>, Vec<Vec<f64>>)> {
    let mut genes: Vec<(Vec<f64>, Vec<Vec<f64>>)> = Vec::new();
    let mut i = 0;
    while i < parts.len() {
        let g = pieces.list[parts[i] as usize].gene;
        let j = (i..parts.len()).find(|&j| pieces.list[parts[j] as usize].gene != g).unwrap_or(parts.len());
        let t: Vec<f64> = parts[i..j].iter().map(|&k| pieces.list[k as usize].t).collect();
        let y: Vec<Vec<f64>> = samples.iter().map(|s| (i..j).map(|q| { let p = &pieces.list[parts[q] as usize]; log_depth(p, s[parts[q] as usize], read_len) - mean[q] }).collect()).collect();
        genes.push((t, y));
        i = j;
    }
    genes
}

/// The full-length transcripts of a gene (Ensembl `basic`: no fragments, retained introns; none flagged: every one): a stretch in an
/// exon of all of them is constitutive (`in_every`)
pub fn full_txs(g: &crate::indexer::jcdb::Gene) -> Vec<usize> {
    let basic: Vec<usize> = (0..g.txs.len()).filter(|&t| g.tx_flags.get(t).is_some_and(|f| f & hesjc_jcdb::gtf::txf::BASIC != 0)).collect();
    if basic.is_empty() { (0..g.txs.len()).collect() } else { basic }
}

/// [a, b) inside an exon of every transcript `full` of the gene
pub fn in_every(g: &crate::indexer::jcdb::Gene, full: &[usize], a: i64, b: i64) -> bool {
    full.iter().all(|&t| g.txs[t].iter().any(|&k| g.exons[k as usize].0 <= a && b <= g.exons[k as usize].1))
}

/// The exons of a gene merged (sorted, non-overlapping)
pub fn flat_exons(db: &JcDb, gi: usize) -> Vec<(i64, i64)> {
    let mut ex: Vec<(i64, i64)> = db.genes[gi].exons.clone();
    ex.sort_unstable();
    let mut un: Vec<(i64, i64)> = Vec::new();
    for (a, b) in ex {
        match un.last_mut() {
            Some(l) if a <= l.1 => l.1 = l.1.max(b),
            _ => un.push((a, b)),
        }
    }
    un
}

/// Transcript position of a point over a gene's merged exons: exonic bases before it over all, 0 = 5', 1 = 3' (the position of
/// `PosShape`)
pub fn tpos(flat: &[(i64, i64)], minus: bool, x: i64) -> f64 {
    let total = flat.iter().map(|x| x.1 - x.0).sum::<i64>().max(1) as f64;
    let before: i64 = flat.iter().map(|&(a, b)| (b.min(x) - a).max(0)).sum();
    let t = before as f64 / total;
    if minus { 1.0 - t } else { t }
}

/// Junction key of a chromosome and strand: junction reads are kept per strand (the aligner's XS tag, i.e. the splice motif; else the
/// library strand; reads with neither count for both), so a gene on the other strand does not take them
pub fn cs(cid: u32, strand: u8) -> u32 {
    cid * 2 + (strand == b'-') as u32
}

/// Reads of one sample
pub struct SampleCounts {
    /// junction reads by (`cs`, start, end): whole read counts, kept as u32 (16 bytes an entry, not 32)
    junc: AHashMap<(u32, u32, u32), u32>,
    /// border crossings per `cs`
    cross: AHashMap<u32, CovFn>,
    /// read depth per `cs` over the background introns
    depth: AHashMap<u32, CovFn>,
    /// [piece] reads of layer B (aligned bases over the read length)
    pub pieces: Vec<f32>,
}

impl SampleCounts {
    pub fn j(&self, c: u32, a: i64, b: i64) -> f64 {
        match (u32::try_from(a), u32::try_from(b)) {
            (Ok(a), Ok(b)) => self.junc.get(&(c, a, b)).map_or(0.0, |&n| n as f64),
            _ => 0.0,
        }
    }
    /// every junction with its reads: ((`cs`, start, end), reads)
    pub fn junctions(&self) -> impl Iterator<Item = ((u32, i64, i64), f64)> + '_ {
        self.junc.iter().map(|(&(c, a, b), &n)| ((c, a as i64, b as i64), n as f64))
    }
    pub fn crossing(&self, c: u32, p: i64) -> f64 {
        self.cross.get(&c).map_or(0.0, |f| f.sum(p, p + 1))
    }
    pub fn mean_depth(&self, c: u32, a: i64, b: i64) -> f64 {
        self.depth.get(&c).map_or(0.0, |f| f.mean(a, b))
    }
    /// counts from junction reads alone (tests)
    pub fn from_junctions(junc: AHashMap<(u32, i64, i64), f64>) -> SampleCounts {
        let junc = junc.into_iter().map(|((c, a, b), n)| ((c, a as u32, b as u32), n as u32)).collect();
        SampleCounts { junc, cross: AHashMap::new(), depth: AHashMap::new(), pieces: Vec::new() }
    }
}

/// Where a sample's coverage is kept, per chromosome id (sorted, merged): `borders` = positions whose border crossings are counted
/// (retained introns), `depth` = stretches whose depth is kept (background introns)
pub struct Keep {
    pub borders: AHashMap<u32, Vec<i64>>,
    pub depth: AHashMap<u32, Vec<(i64, i64)>>,
}

fn overlaps(w: &[(i64, i64)], a: i64, b: i64) -> bool {
    let k = w.partition_point(|x| x.1 <= a);
    k < w.len() && w[k].0 < b
}

/// Count one sample: unique fragments (mate pairs once) under `lib`. Junction reads take the XS strand, else the library strand,
/// else both; aligned blocks take the library strand (both in an unstranded library), so a stranded library keeps the reads of an
/// antisense gene out of the retained introns, their background and the pieces.
pub fn count_sample(db: &JcDb, s: &Sjc, keep: &Keep, pieces: &Pieces, lib: LibType, read_len: f64) -> SampleCounts {
    let pol = ReadPolicy::unique_fragments(lib);
    let mut junc: AHashMap<(u32, u32, u32), u32> = AHashMap::new();
    let mut cross = AHashMap::new();
    let mut depth = AHashMap::new();
    let mut pr = vec![0f32; pieces.len()];
    let strands = |st: Option<u8>| -> &'static [u8] {
        match st {
            Some(b'+') => &[b'+'],
            Some(b'-') => &[b'-'],
            _ => &[b'+', b'-'],
        }
    };
    for (r, (name, _)) in s.refs.iter().enumerate() {
        let Some(cid) = db.chrom_id(name) else { continue };
        let bo: &[i64] = keep.borders.get(&cid).map_or(&[], |v| v.as_slice());
        let dk: &[(i64, i64)] = keep.depth.get(&cid).map_or(&[], |v| v.as_slice());
        // per strand (0 = '+', 1 = '-'): border-crossing and depth steps
        let mut ev: [Vec<(i64, i64)>; 2] = Default::default();
        let mut dv: [Vec<(i64, i64)>; 2] = Default::default();
        let mut add = |a: i64, b: i64, c: i64, st: &[u8]| {
            // crossing a border at p: the block covers [p - ANCHOR, p + ANCHOR), i.e. p in [a + ANCHOR, b - ANCHOR]
            let crosses = b - a >= 2 * ANCHOR && {
                let k = bo.partition_point(|&x| x < a + ANCHOR);
                k < bo.len() && bo[k] <= b - ANCHOR
            };
            let deep = overlaps(dk, a, b);
            for &x in st {
                let i = (x == b'-') as usize;
                if crosses {
                    ev[i].push((a + ANCHOR, c));
                    ev[i].push((b - ANCHOR + 1, -c));
                }
                if deep {
                    dv[i].push((a, c));
                    dv[i].push((b, -c));
                }
                pieces.add(cs(cid, x), a, b, c as f64 / read_len, &mut pr);
            }
        };
        for t in pol.splice_tables(s) {
            for (k, c) in t.iter_ref(r as u32) {
                let Some(rs) = pol.splice(&k) else { continue };
                let js = match k.xs {
                    1 => Some(b'+'),
                    2 => Some(b'-'),
                    _ => rs,
                };
                for &(a, b) in &k.j {
                    for &x in strands(js) {
                        *junc.entry((cs(cid, x), a, b)).or_insert(0) += c;
                    }
                }
                for (a, b) in k.blocks() {
                    add(a, b, c as i64, strands(rs));
                }
            }
        }
        for t in pol.exon_tables(s) {
            for (k, c) in t.iter_ref(r as u32) {
                let Some(rs) = pol.exon(&k) else { continue };
                add(k.start0 as i64, k.end0(), c as i64, strands(rs));
            }
        }
        let [e0, e1] = ev;
        let [d0, d1] = dv;
        cross.insert(cs(cid, b'+'), CovFn::from_blocks(e0));
        cross.insert(cs(cid, b'-'), CovFn::from_blocks(e1));
        depth.insert(cs(cid, b'+'), CovFn::from_blocks(d0));
        depth.insert(cs(cid, b'-'), CovFn::from_blocks(d1));
    }
    SampleCounts { junc, cross, depth, pieces: pr }
}

/// The read length the piece values are scaled by: the run's, at least 2 `ANCHOR` + 2
pub fn read_len(read_length: i64) -> f64 {
    read_length.max(2 * ANCHOR + 2) as f64
}
