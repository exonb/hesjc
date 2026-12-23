//! Junction evidence: the junction table of the run (`jmat::JuncTable`, the loci's read policy: unique fragments,
//! anchor 8) summed over the samples. Contrast independent.
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{flags, guess_lib, LibType, Sjc};
use crate::jmat::JuncTable;
use crate::util::fmt::norm_chrom;
use he_hash::AHashMap;

#[derive(Clone, Debug, Default, he_rec::Bin)]
pub struct JEvidence {
    /// reads over all samples
    pub reads: f64,
    /// distinct junction offsets in the reads
    pub positions: u32,
    /// samples with >= 2 reads
    pub samples2: u32,
    /// samples with >= 1 read
    pub samples1: u32,
    /// reads usable for a gene on '+' / '-' (the strand of the table's row: library, else XS tag, else annotation; a row without a
    /// strand counts for both)
    pub plus: f64,
    pub minus: f64,
}

impl JEvidence {
    /// Reads compatible with a gene strand; '.' (strand unknown) uses all reads.
    pub fn reads_on(&self, strand: u8) -> f64 {
        match strand {
            b'+' => self.plus,
            b'-' => self.minus,
            _ => self.reads,
        }
    }
}

/// Library type guessed from a sample.
#[derive(Clone, Debug, PartialEq, he_rec::Bin)]
pub struct LibGuess {
    pub lib: LibType,
    /// annotated-junction reads agreeing / disagreeing with the gene strand under fr-firststrand
    pub plus_first: u64,
    pub minus_first: u64,
    /// too few strand-informative reads: treated as unstranded
    pub insufficient: bool,
}

/// Minimum strand-informative reads on annotated junctions to call a stranded library.
const LIB_MIN_READS: u64 = 1000;
/// The guess stops after this many informative reads (patterns are sorted by reference; the library type is global).
const LIB_MAX_READS: u64 = 2_000_000;

/// library type of one sample from spliced reads on annotated junctions: fraction of reads whose
/// orientation matches the annotated strand under fr-firststrand.
pub fn sample_lib(db: &JcDb, s: &Sjc) -> LibGuess {
    let cmap: Vec<Option<u32>> = s.refs.iter().map(|r| db.chrom_id(&norm_chrom(&r.0))).collect();
    let (mut plus, mut minus) = (0u64, 0u64);
    for (k, c) in s.splice.iter() {
        if k.ori == 0 || k.flags & (flags::SECONDARY | flags::SUPPL) != 0 {
            continue;
        }
        let Some(cid) = cmap[k.ref_id as usize] else { continue };
        for &(js, je) in &k.j {
            let Some(st) = db.annotated_strand(cid, js as i64, je as i64) else { continue };
            // fr-firststrand: ori 1 = '+', ori 2 = '-'
            if (k.ori == 1) == (st == b'+') {
                plus += c as u64;
            } else {
                minus += c as u64;
            }
        }
        if plus + minus >= LIB_MAX_READS {
            break;
        }
    }
    let insufficient = plus + minus < LIB_MIN_READS;
    let lib = if insufficient { LibType::Unstranded } else { guess_lib(plus, minus) };
    LibGuess { lib, plus_first: plus, minus_first: minus, insufficient }
}

/// library types of all samples: `forced` for every sample, else guessed per sample.
pub fn sjcs__libs(db: &JcDb, sjcs: &[&Sjc], forced: Option<LibType>) -> Vec<LibGuess> {
    he_par::map(&sjcs, |s| match forced {
            Some(lib) => LibGuess { lib, plus_first: 0, minus_first: 0, insufficient: false },
            None => sample_lib(db, s),
        })
        .into_iter()
        .collect()
}

/// (jcdb chromosome id, js, je) -> evidence
pub type JEvidenceMap = AHashMap<(u32, i64, i64), JEvidence>;

/// Stage: the junction table of the run -> junction evidence: every junction (over both strands' rows) summed over the samples.
pub fn table__evidence(t: &JuncTable, db: &JcDb) -> JEvidenceMap {
    let m = &t.m;
    let ns = m.samples.len();
    let cid: Vec<Option<u32>> = m.chroms.iter().map(|c| db.chrom_id(c)).collect();
    // per junction: reads per sample, offsets, '+' / '-' reads
    let mut acc: AHashMap<(u32, i64, i64), (Vec<u32>, [u64; 8], f64, f64)> = AHashMap::new();
    for (i, j) in m.juncs.iter().enumerate() {
        let Some(c) = cid[j.chrom as usize] else { continue };
        let row = m.row(i);
        let r: f64 = row.iter().map(|&x| x as f64).sum();
        let e = acc.entry((c, j.js, j.je)).or_insert_with(|| (vec![0; ns], [0; 8], 0.0, 0.0));
        e.0.iter_mut().zip(row).for_each(|(a, &x)| *a += x);
        if let Some(b) = t.pos.get(i) {
            (0..8).for_each(|k| e.1[k] |= b[k]);
        }
        match j.strand {
            b'+' => e.2 += r,
            b'-' => e.3 += r,
            _ => {
                e.2 += r;
                e.3 += r;
            }
        }
    }
    acc.into_iter()
        .map(|(k, (per, bits, plus, minus))| {
            let ev = JEvidence {
                reads: per.iter().map(|&x| x as f64).sum(),
                positions: bits.iter().map(|x| x.count_ones()).sum(),
                samples2: per.iter().filter(|&&x| x >= 2).count() as u32,
                samples1: per.iter().filter(|&&x| x >= 1).count() as u32,
                plus,
                minus,
            };
            (k, ev)
        })
        .collect()
}
