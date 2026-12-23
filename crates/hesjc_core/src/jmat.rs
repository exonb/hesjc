//! `sjcs__jmat`: junction x sample read-count matrix under a read policy and a junction filter.
//! Shared by the LeafCutter-like view (regtools-style counts) and the evidence / classic stages.
//!
//! Junction = (chromosome, strand, js, je), 0-based half-open intron. Strand is '+', '-',
//! '.' (unstranded library, strand not resolved) or '?' (XS mode without XS tag).
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{sweep, Read, ReadPolicy, Reader, Sink, Sjc, SpKey};
use crate::util::fmt::norm_chrom;
use he_hash::AHashMap;
use std::sync::Mutex;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrandMode {
    /// strand from the library (stranded); '.' for unstranded libraries
    Library,
    /// regtools `-s XS` for unstranded libraries: XS tag, '?' when absent
    Xs,
    /// XS tag, else the annotation strand, else '?'
    XsThenAnnot,
}

#[derive(Clone, Debug)]
pub struct JFilter {
    /// minimum length of the aligned blocks on both sides of a junction (regtools `-a`)
    pub anchor: i64,
    /// true: junction-level (keep a junction of a sample when the maximum block length over its
    /// reads reaches `anchor` on both sides, regtools behaviour); false: per read
    pub anchor_max: bool,
    /// per-read filter only: a block between two junctions of the read (an exon inside the read, possibly a microexon
    /// shorter than `anchor`) is exempt; the first and last blocks of the read still need `anchor`
    pub internal_free: bool,
    pub min_intron: i64,
    pub max_intron: i64,
    pub strand: StrandMode,
}

impl JFilter {
    /// regtools `junctions extract`: junction-level anchor, introns `min_intron .. max_intron`; strand from the library, else the XS
    /// tag (`corrected`: XS, else the annotation strand)
    pub fn regtools(lib: crate::indexer::sjc::LibType, corrected: bool, anchor: i64, min_intron: i64, max_intron: i64) -> JFilter {
        let strand = if lib != crate::indexer::sjc::LibType::Unstranded {
            StrandMode::Library
        } else if corrected {
            StrandMode::XsThenAnnot
        } else {
            StrandMode::Xs
        };
        JFilter { anchor, anchor_max: true, internal_free: false, min_intron, max_intron, strand }
    }
}

/// The standard junction matrix of the family (regtools defaults: anchor 8, introns 50 .. 500000, secondary alignments in): the read
/// policy and the filter. Programs that want "the junction table of the run"
/// use it as it is.
pub fn standard(lib: crate::indexer::sjc::LibType) -> (ReadPolicy, JFilter) {
    (ReadPolicy::regtools(lib, true, false), JFilter::regtools(lib, false, 8, 50, 500_000))
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, he_rec::Bin)]
pub struct Junc {
    pub chrom: u32,
    pub strand: u8,
    pub js: i64,
    pub je: i64,
}

/// The chromosomes of a sweep of some samples (`Chroms::of`): names normalised like the annotation, as written in the samples' headers,
/// the sweep's chromosome of every reference of every sample, and the annotation's chromosome of each.
pub struct Chroms {
    pub chroms: Vec<String>,
    pub raw: Vec<String>,
    pub maps: Vec<Vec<u32>>,
    pub db_cid: Vec<Option<u32>>,
}

/// The junctions of a sweep under one read policy and junction filter (`sjcs__jmats`): chromosome by chromosome, every sample's
/// junctions with their reads become the rows of the matrix.
pub struct JuncSink<'a> {
    pol: ReadPolicy,
    f: JFilter,
    db: Option<&'a JcDb>,
    /// annotation chromosome of every chromosome of the sweep
    db_cid: &'a [Option<u32>],
    n: usize,
    /// the read offsets kept (`Offsets`)
    offsets: Offsets,
    /// the rows so far: junctions, reads (row-major), offsets over the samples, offsets per sample
    rows: Mutex<(Vec<Junc>, Vec<u32>, Vec<[u64; 8]>, Vec<u16>)>,
}

/// What a junction sink keeps of the read offsets across each junction (offset 0..511 of the junction in the read).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Offsets {
    None,
    /// one bitmap per junction over the samples
    Pooled,
    /// and the number of offsets of every junction in every sample
    PerSample,
}

/// A junction matrix with the read offsets of its junctions (`JuncSink` with `Offsets`): the junction evidence of a run, the one table
/// the junction loci, the classifier's junctions, the structure gate and the features read.
#[derive(Clone, Debug, Default)]
pub struct JuncTable {
    pub m: JuncMatrix,
    /// the offsets of every row over the samples, one bit per offset
    pub pos: Vec<[u64; 8]>,
    /// the offsets of every row in every sample (row-major as `m.counts`; empty unless `Offsets::PerSample`)
    pub pos_n: Vec<u16>,
}

/// a task's junctions of one chromosome: (strand, js, je) -> (reads, longest aligned block on the left, on the right), and their offsets
pub struct JPart {
    chrom: u32,
    m: AHashMap<(u8, i64, i64), (u32, i64, i64)>,
    bits: AHashMap<(u8, i64, i64), [u64; 8]>,
}

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct JuncMatrix {
    /// normalised names ("chr" prefix, as in the annotation)
    pub chroms: Vec<String>,
    /// names as written in the BAM header (used by the LeafCutter / MAJIQ compatible files)
    pub raw_chroms: Vec<String>,
    pub samples: Vec<String>,
    /// sorted by (chrom, strand, js, je)
    pub juncs: Vec<Junc>,
    /// row-major [junction][sample]
    pub counts: Vec<u32>,
}

impl JuncMatrix {
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }
    pub fn row(&self, i: usize) -> &[u32] {
        let n = self.samples.len();
        &self.counts[i * n..(i + 1) * n]
    }
    pub fn total(&self, i: usize, cols: &[usize]) -> u64 {
        let r = self.row(i);
        cols.iter().map(|&c| r[c] as u64).sum()
    }
    pub fn total_all(&self, i: usize) -> u64 {
        self.row(i).iter().map(|&v| v as u64).sum()
    }
    pub fn chrom(&self, i: usize) -> &str {
        &self.chroms[self.juncs[i].chrom as usize]
    }
    /// junction `i` as a region (chromosome, strand, intron span). The matrix keeps its rows compact (chromosome = index into
    /// `chroms`); the algorithms see their units as regions.
    pub fn region(&self, i: usize) -> crate::geom::Region {
        let j = &self.juncs[i];
        crate::geom::Region::of(&self.chroms[j.chrom as usize], j.strand, (j.js, j.je))
    }
    /// Index of a junction (binary search).
    pub fn find(&self, j: &Junc) -> Option<usize> {
        self.juncs.binary_search(j).ok()
    }
}

/// Global chromosome table over samples: names normalised like the annotation.
pub fn chrom_table(sjcs: &[&Sjc]) -> (Vec<String>, Vec<String>, Vec<Vec<u32>>) {
    let mut chroms: Vec<String> = Vec::new();
    let mut raw: Vec<String> = Vec::new();
    let mut ids: AHashMap<String, u32> = AHashMap::new();
    let maps = sjcs
        .iter()
        .map(|s| {
            s.refs
                .iter()
                .map(|r| {
                    let n = norm_chrom(&r.0);
                    *ids.entry(n.clone()).or_insert_with(|| {
                        chroms.push(n);
                        raw.push(r.0.clone());
                        (chroms.len() - 1) as u32
                    })
                })
                .collect()
        })
        .collect();
    (chroms, raw, maps)
}

/// Per-read anchor rule of junction `i` of `n` in a read with blocks `la`, `ra` on its two sides.
fn anchors_pass(anchor: i64, internal_free: bool, i: usize, n: usize, la: i64, ra: i64) -> bool {
    let left = la >= anchor || (internal_free && i > 0);
    let right = ra >= anchor || (internal_free && i + 1 < n);
    left && right
}

/// One sample's junctions under the read policy and the intron / strand rules of `f`: junction -> (reads, longest aligned block on
/// its left, on its right). The anchor rule is not applied here (per read when `!f.anchor_max`, else by the caller on the maxima).
type Acc = AHashMap<Junc, (u32, i64, i64)>;
fn sample_acc(s: &Sjc, map: &[u32], pol: &ReadPolicy, f: &JFilter, db: Option<&JcDb>, db_cid: &[Option<u32>]) -> Acc {
    // the sample's block ranges in parallel, merged after
    let parts = he_par::width();
    let accs: Vec<Acc> = pol.par_fold_splice(s, parts, Acc::new, |m, k, c, req| {
        let chrom = map[k.ref_id as usize];
        for (i, &(js, je)) in k.j.iter().enumerate() {
            let (js, je) = (js as i64, je as i64);
            let len = je - js;
            if len < f.min_intron || len > f.max_intron {
                continue;
            }
            // regtools (junction-level anchor): the aligned bases up to the nearest insertion / deletion; per read: the blocks
            let (la, ra) = if f.anchor_max { k.anchors_contig(i) } else { k.anchors(i) };
            if !f.anchor_max && !anchors_pass(f.anchor, f.internal_free, i, k.j.len(), la, ra) {
                continue;
            }
            let strand = junc_strand(f, req, k.xs, || db_cid[chrom as usize].and_then(|cid| db.and_then(|d| d.annotated_strand(cid, js, je))));
            let e = m.entry(Junc { chrom, strand, js, je }).or_insert((0, 0, 0));
            e.0 += c;
            e.1 = e.1.max(la);
            e.2 = e.2.max(ra);
        }
    });
    let mut m: Acc = Acc::new();
    for a in accs {
        if m.is_empty() {
            m = a;
            continue;
        }
        for (k, v) in a {
            let e = m.entry(k).or_insert((0, 0, 0));
            e.0 += v.0;
            e.1 = e.1.max(v.1);
            e.2 = e.2.max(v.2);
        }
    }
    m
}

/// One sample's junctions as `regtools junctions extract` reports them (the input of LeafCutter's and Shiba's own pipelines):
/// (chromosome as in the BAM, strand, intron 0-based half-open, reads, longest left / right overhang), the junction-level anchor
/// applied, sorted by position.
pub fn sjc__regtools(s: &Sjc, pol: &ReadPolicy, f: &JFilter, db: Option<&JcDb>) -> Vec<(String, u8, i64, i64, u32, i64, i64)> {
    let (chroms, raw_chroms, maps) = chrom_table(&[s]);
    let db_cid: Vec<Option<u32>> = chroms.iter().map(|c| db.and_then(|d| d.chrom_id(c))).collect();
    // one sample: its chromosome ids follow the order of its references
    let mut v: Vec<(Junc, (u32, i64, i64))> =
        sample_acc(s, &maps[0], pol, f, db, &db_cid).into_iter().filter(|(_, x)| !f.anchor_max || (x.1 >= f.anchor && x.2 >= f.anchor)).collect();
    v.sort_unstable_by_key(|(k, _)| (k.chrom, k.js, k.je, k.strand));
    v.into_iter().map(|(k, x)| (raw_chroms[k.chrom as usize].clone(), k.strand, k.js, k.je, x.0, x.1, x.2)).collect()
}

/// The strand of junction `(js, je)` of a pattern under the filter's mode (`req`: the policy's strand requirement).
fn junc_strand(f: &JFilter, req: Option<u8>, xs: u8, ann: impl FnOnce() -> Option<u8>) -> u8 {
    match req {
        Some(st) => st,
        None => match f.strand {
            StrandMode::Library => b'.',
            StrandMode::Xs | StrandMode::XsThenAnnot => match xs {
                1 => b'+',
                2 => b'-',
                _ => if f.strand == StrandMode::XsThenAnnot { ann() } else { None }.unwrap_or(b'?'),
            },
        },
    }
}

impl Chroms {
    pub fn of(sjcs: &[&Sjc], db: Option<&JcDb>) -> Chroms {
        let (chroms, raw, maps) = chrom_table(sjcs);
        let db_cid = chroms.iter().map(|c| db.and_then(|d| d.chrom_id(c))).collect();
        Chroms { chroms, raw, maps, db_cid }
    }
}

/// A sweep of `sjcs` (`Chroms::of` of them) for `readers`.
pub fn sweep_on(sjcs: &[&Sjc], c: &Chroms, readers: &[&dyn Read]) {
    sweep(sjcs, &c.maps, c.chroms.len(), readers)
}

impl<'a> JuncSink<'a> {
    pub fn new(pol: ReadPolicy, f: JFilter, db: Option<&'a JcDb>, c: &'a Chroms, n: usize) -> JuncSink<'a> {
        JuncSink { pol, f, db, db_cid: &c.db_cid, n, offsets: Offsets::None, rows: Mutex::new(Default::default()) }
    }
    /// `new`, keeping the read offsets (`table`)
    pub fn with_offsets(pol: ReadPolicy, f: JFilter, db: Option<&'a JcDb>, c: &'a Chroms, n: usize, offsets: Offsets) -> JuncSink<'a> {
        JuncSink { offsets, ..JuncSink::new(pol, f, db, c, n) }
    }
    /// The matrix of the sweep of `sjcs`.
    pub fn matrix(self, c: &Chroms, sjcs: &[&Sjc]) -> JuncMatrix {
        self.table(c, sjcs).m
    }
    /// The matrix of the sweep of `sjcs` with the read offsets of its junctions.
    pub fn table(self, c: &Chroms, sjcs: &[&Sjc]) -> JuncTable {
        let (juncs, counts, pos, pos_n) = self.rows.into_inner().unwrap_or_else(|e| e.into_inner());
        JuncTable { m: JuncMatrix { chroms: c.chroms.clone(), raw_chroms: c.raw.clone(), samples: sjcs.iter().map(|s| s.sample.clone()).collect(), juncs, counts }, pos, pos_n }
    }
}

impl Sink for JuncSink<'_> {
    type Part = JPart;
    fn policy(&self) -> &ReadPolicy {
        &self.pol
    }
    fn part(&self, _s: usize, chrom: u32) -> JPart {
        JPart { chrom, m: AHashMap::new(), bits: AHashMap::new() }
    }
    fn splice(&self, p: &mut JPart, k: &SpKey, c: u32, req: Option<u8>) {
        let f = &self.f;
        for (i, &(js, je)) in k.j.iter().enumerate() {
            let (js, je) = (js as i64, je as i64);
            let len = je - js;
            if len < f.min_intron || len > f.max_intron {
                continue;
            }
            // regtools (junction-level anchor): the aligned bases up to the nearest insertion / deletion; per read: the blocks
            let (la, ra) = if f.anchor_max { k.anchors_contig(i) } else { k.anchors(i) };
            if !f.anchor_max && !anchors_pass(f.anchor, f.internal_free, i, k.j.len(), la, ra) {
                continue;
            }
            let strand = junc_strand(f, req, k.xs, || self.db_cid[p.chrom as usize].and_then(|cid| self.db.and_then(|d| d.annotated_strand(cid, js, je))));
            let e = p.m.entry((strand, js, je)).or_insert((0, 0, 0));
            e.0 += c;
            e.1 = e.1.max(la);
            e.2 = e.2.max(ra);
            if self.offsets != Offsets::None {
                let o = k.offset(i).clamp(0, 511) as usize;
                p.bits.entry((strand, js, je)).or_insert([0; 8])[o / 64] |= 1u64 << (o % 64);
            }
        }
    }
    fn chrom(&self, chrom: u32, parts: Vec<Vec<JPart>>) {
        let f = &self.f;
        // every sample's junctions of the chromosome (its tasks merged), the junction-level anchor applied: (junction, reads, offsets)
        let per: Vec<Vec<((u8, i64, i64), u32, [u64; 8])>> = he_par::global().map_owned(parts, |ps| {
            let mut m: AHashMap<(u8, i64, i64), (u32, i64, i64)> = AHashMap::new();
            let mut bits: AHashMap<(u8, i64, i64), [u64; 8]> = AHashMap::new();
            for p in ps {
                for (k, v) in p.m {
                    let e = m.entry(k).or_insert((0, 0, 0));
                    e.0 += v.0;
                    e.1 = e.1.max(v.1);
                    e.2 = e.2.max(v.2);
                }
                for (k, b) in p.bits {
                    let e = bits.entry(k).or_insert([0; 8]);
                    (0..8).for_each(|i| e[i] |= b[i]);
                }
            }
            m.into_iter()
                .filter(|(_, v)| !f.anchor_max || (v.1 >= f.anchor && v.2 >= f.anchor))
                .map(|(k, v)| (k, v.0, bits.get(&k).copied().unwrap_or([0; 8])))
                .collect()
        });
        let mut keys: Vec<(u8, i64, i64)> = per.iter().flat_map(|v| v.iter().map(|x| x.0)).collect();
        keys.sort_unstable();
        keys.dedup();
        let n = self.n;
        let mut counts = vec![0u32; keys.len() * n];
        let mut pos = if self.offsets == Offsets::None { Vec::new() } else { vec![[0u64; 8]; keys.len()] };
        let mut pos_n = if self.offsets == Offsets::PerSample { vec![0u16; keys.len() * n] } else { Vec::new() };
        for (s, v) in per.iter().enumerate() {
            for (k, c, b) in v {
                let r = keys.binary_search(k).expect("a junction of the chromosome");
                counts[r * n + s] = *c;
                if let Some(x) = pos.get_mut(r) {
                    (0..8).for_each(|i| x[i] |= b[i]);
                }
                if let Some(x) = pos_n.get_mut(r * n + s) {
                    *x = b.iter().map(|w| w.count_ones()).sum::<u32>() as u16;
                }
            }
        }
        let mut rows = self.rows.lock().unwrap_or_else(|e| e.into_inner());
        rows.0.extend(keys.into_iter().map(|(strand, js, je)| Junc { chrom, strand, js, je }));
        rows.1.extend(counts);
        rows.2.extend(pos);
        rows.3.extend(pos_n);
    }
}

/// Stage: samples -> one junction matrix per (read policy, filter) of `specs`, from one sweep of the samples. [R-LC-J1..J4]
pub fn sjcs__jmats(sjcs: &[&Sjc], specs: &[(ReadPolicy, JFilter)], db: Option<&JcDb>) -> Vec<JuncMatrix> {
    let c = Chroms::of(sjcs, db);
    let readers: Vec<Reader<JuncSink>> = specs.iter().map(|(p, f)| Reader::new(JuncSink::new(p.clone(), f.clone(), db, &c, sjcs.len()))).collect();
    let rs: Vec<&dyn Read> = readers.iter().map(|r| r as &dyn Read).collect();
    sweep_on(sjcs, &c, &rs);
    readers.into_iter().map(|r| r.into_inner().matrix(&c, sjcs)).collect()
}

/// Stage: samples -> junction matrix (`sjcs__jmats` of one policy).
pub fn sjcs__jmat(sjcs: &[&Sjc], pol: &ReadPolicy, f: &JFilter, db: Option<&JcDb>) -> JuncMatrix {
    sjcs__jmats(sjcs, &[(pol.clone(), f.clone())], db).pop().expect("one matrix")
}

#[cfg(test)]
mod anchor_tests {
    use super::anchors_pass;

    #[test]
    fn internal_block_is_exempt_only_when_asked() {
        // junction 0 of 2: left block 50, internal right block 3
        assert!(!anchors_pass(8, false, 0, 2, 50, 3));
        assert!(anchors_pass(8, true, 0, 2, 50, 3));
        // first and last blocks of the read still need the anchor
        assert!(!anchors_pass(8, true, 0, 2, 3, 50));
        assert!(!anchors_pass(8, true, 1, 2, 50, 3));
    }
}
