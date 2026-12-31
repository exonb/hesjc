//! Reads to `.sjc` against a genome folder of he_ref files: `seq.hseq` (the genome), `seed.hseed` (the minimizer of every
//! valid 32-mer, he_ref `seed`), `anno.hanno` (the annotated loci), with the tables of the aligner in `align/` (splice motifs
//! from the genome, the loci from the annotation), each built on first use. The seeds and their coordinates are he_ref's:
//! the records of the genome back to back, record c from base `SeqFile::start(c)`.
//!
//! An older index folder (`genome.2bit`, `nruns.u32`, `k16m.{pos,bits,base,heavy}`, `meta.yml`, its tables beside them) is
//! still read; it is no longer built.
#![allow(clippy::type_complexity, clippy::doc_lazy_continuation)]

pub mod annot;
pub mod cache;
pub mod classify;
pub mod genome;
pub mod loci;
pub mod search;
pub mod solo;
pub mod sorter;
pub mod bam;
pub mod pair;
pub mod count;
pub mod store;
pub mod trim;
pub mod ltrim;
pub mod long;
pub mod reads;
pub mod map;
pub mod merge;
pub mod motif;
pub mod wmemo;
mod gpu;

use anyhow::{Context, Result, ensure};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub use he_ref::seed::{code16, decode16, enc, mkey, rc16, HEAVY_MIN, K, NCODE};

#[derive(Clone, Debug, Default, he_yml::Yml)]
pub struct Contig {
    pub name: String,
    pub start: u64,
    pub len: u64,
}

#[derive(Debug, Default, he_yml::Yml)]
pub struct Meta {
    pub k: usize,
    pub fasta: String,
    pub fasta_md5: String,
    pub fasta_bytes: u64,
    pub genome_len: u64,
    pub total_kmers: u64,
    pub contigs: Vec<Contig>,
    pub n_runs: usize,
    pub soft_runs: usize,
    pub seconds: Vec<(String, f64)>,
}

#[inline]
fn base(packed: &[u8], i: usize) -> u32 {
    he_ref::seed::base(packed, i)
}

fn write_u32(path: &Path, v: &[u32]) -> Result<()> {
    write_raw(path, v)
}

fn write_raw<T: Copy>(path: &Path, v: &[T]) -> Result<()> {
    ensure!(cfg!(target_endian = "little"), "little-endian host required");
    // SAFETY: plain-old-data reinterpretation; little-endian hosts only.
    let bytes = unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) };
    let mut w = BufWriter::with_capacity(64 << 20, File::create(path)?);
    w.write_all(bytes)?;
    w.flush()?;
    Ok(())
}

/// Is `dir` a genome folder of he_ref files (else an older index folder)?
pub fn is_genome_dir(dir: &Path) -> bool {
    dir.join(he_ref::SEQ).exists()
}

/// Where the aligner's tables of `dir` live (motifs; loci by default): `align/` of a genome folder, the folder of an older
/// index.
pub fn tables_dir(dir: &Path) -> std::path::PathBuf {
    if is_genome_dir(dir) { dir.join("align") } else { dir.to_path_buf() }
}

/// The genome folder of a FASTA (plain or gzip): `out/seq.hseq` and `out/seed.hseed` (about 3 GB for mm39 / hg38, 8 GB of
/// memory to build); the tables are made on first use.
pub fn build(fasta: &Path, out: &Path) -> Result<()> {
    std::fs::create_dir_all(out)?;
    let seq = he_ref::seq::SeqFile::of(fasta, Some(&out.join(he_ref::SEQ)))?;
    he_ref::seed::SeedFile::of(&seq, None)?;
    Ok(())
}

/// The genome folder made ready: the seed index, the motif tables and (with an annotation file in it) the loci tables, each
/// built when missing or made from another genome / annotation. An older index folder is used as it is.
pub fn prepare(dir: &Path) -> Result<()> {
    if !is_genome_dir(dir) {
        return Ok(());
    }
    let seq = he_ref::seq::SeqFile::open(&dir.join(he_ref::SEQ))?;
    he_ref::seed::SeedFile::of(&seq, None)?;
    let t = tables_dir(dir);
    std::fs::create_dir_all(&t)?;
    let stamp = |name: &str, v: u64| -> bool { std::fs::read_to_string(t.join(name)).is_ok_and(|x| x.trim() == format!("{v:016x}")) };
    let put = |name: &str, v: u64| std::fs::write(t.join(name), format!("{v:016x}\n"));
    let sc = seq.content();
    drop(seq);
    if !stamp("motif.src", sc) {
        motif::build(dir)?;
        put("motif.src", sc)?;
    }
    let ap = dir.join(he_ref::ANNO);
    if ap.exists() {
        let a = he_ref::anno::AnnoFile::open(&ap)?;
        if !stamp("annot.src", a.content()) {
            annot::of_anno(&a, &t)?;
            put("annot.src", a.content())?;
        }
    }
    Ok(())
}

/// The genome of a genome folder: its records on one array, the N runs (padding between records included).
fn genome_meta(dir: &Path) -> Result<(Meta, Vec<(u32, u32)>)> {
    let p = dir.join(he_ref::SEQ);
    let seq = he_ref::seq::SeqFile::open(&p)?;
    let l = he_ref::seed::layout(&seq);
    let contigs = (0..seq.n_chrom()).map(|c| Contig { name: seq.name(c).to_string(), start: l.records[c].0, len: l.records[c].1 }).collect();
    let meta = Meta { k: K, fasta: p.display().to_string(), genome_len: l.len, contigs, n_runs: l.nruns.len(), ..Default::default() };
    Ok((meta, l.nruns))
}

/// The genome of an index folder: meta.yml (meta.json of older ones; JSON is YAML) and nruns.u32, or the genome folder.
pub fn read_meta(dir: &Path) -> Result<Meta> {
    if is_genome_dir(dir) {
        return Ok(genome_meta(dir)?.0);
    }
    let p = [dir.join("meta.yml"), dir.join("meta.json")].into_iter().find(|p| p.exists()).with_context(|| format!("{}: no meta.yml", dir.display()))?;
    he_yml::from_slice(&std::fs::read(&p)?).with_context(|| format!("reading {}", p.display()))
}

fn u32s(m: &[u8]) -> &'static [u32] {
    // SAFETY: the tables were written as little-endian u32 arrays at aligned places; the store they point into lives as long
    // as the Index that holds both (field order: views before stores).
    unsafe { std::slice::from_raw_parts(m.as_ptr() as *const u32, m.len() / 4) }
}
fn u64s(m: &[u8]) -> &'static [u64] {
    // SAFETY: as u32s.
    unsafe { std::slice::from_raw_parts(m.as_ptr() as *const u64, m.len() / 8) }
}
fn bytes_of<T>(v: &[T]) -> &[u8] {
    // SAFETY: plain numbers viewed as their bytes.
    unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) }
}
fn bytes(m: &[u8]) -> &'static [u8] {
    // SAFETY: as u32s.
    unsafe { std::slice::from_raw_parts(m.as_ptr(), m.len()) }
}

/// The 16-mer table: minimizer positions in buckets, plus the counts of frequent 16-mers.
struct Kmers {
    base: &'static [u32],
    bits: &'static [u64],
    pos: &'static [u32],
    heavy: he_hash::AHashMap<u32, u32>,
    /// a bit per hash of the codes in `heavy`: nearly every 16-mer of a read is not there, and this tells it from the L2 cache
    sieve: Vec<u64>,
}

const SIEVE_BITS: u32 = 21;
#[inline]
fn sieve_at(code: u32) -> (usize, u32) {
    let h = code.wrapping_mul(0x9E37_79B1) >> (32 - SIEVE_BITS);
    ((h >> 6) as usize, h & 63)
}
fn sieve(heavy: &he_hash::AHashMap<u32, u32>) -> Vec<u64> {
    let mut v = vec![0u64; 1 << (SIEVE_BITS - 6)];
    for &c in heavy.keys() {
        let (i, b) = sieve_at(c);
        v[i] |= 1 << b;
    }
    v
}

/// Read-only index: genome plus (unless opened genome-only) the minimizer table.
pub struct Index {
    pub meta: Meta,
    km: Option<Kmers>,
    genome: &'static [u8],
    nruns: Vec<(u32, u32)>,
    // the stores the views point into; dropped after them
    _own: Vec<store::Store>,
}

impl Index {
    /// genome and minimizer table
    pub fn open(dir: &Path) -> Result<Self> {
        Self::open_with(dir, true)
    }
    /// genome only (motif building)
    pub fn open_genome(dir: &Path) -> Result<Self> {
        Self::open_with(dir, false)
    }
    fn open_with(dir: &Path, kmers: bool) -> Result<Self> {
        if is_genome_dir(dir) {
            return Self::open_folder(dir, kmers);
        }
        let meta = read_meta(dir)?;
        let map = |n: &str| -> Result<store::Store> {
            let p = dir.join(n);
            ensure!(p.exists(), "{} missing (an older index folder; build a genome folder with `hesjc align index`)", p.display());
            store::Store::open(&p)
        };
        let raw = std::fs::read(dir.join("nruns.u32"))?;
        let nruns = raw.chunks_exact(8).map(|b| (u32::from_le_bytes(b[..4].try_into().unwrap()), u32::from_le_bytes(b[4..].try_into().unwrap()))).collect();
        let g = map("genome.2bit")?;
        let mut ix = Index { meta, km: None, genome: bytes(&g), nruns, _own: vec![g] };
        if kmers {
            let (base, bits, pos) = (map("k16m.base")?, map("k16m.bits")?, map("k16m.pos")?);
            ensure!(base.len() == (NCODE / 64 + 1) * 4, "k16m.base size mismatch");
            ensure!(bits.len() == ((NCODE + pos.len() / 4) / 64 + 2) * 8, "k16m.bits size mismatch");
            let heavy: he_hash::AHashMap<u32, u32> = std::fs::read(dir.join("k16m.heavy"))?.chunks_exact(8).map(|b| (u32::from_le_bytes(b[..4].try_into().unwrap()), u32::from_le_bytes(b[4..].try_into().unwrap()))).collect();
            ix.km = Some(Kmers { base: u32s(&base), bits: u64s(&bits), pos: u32s(&pos), sieve: sieve(&heavy), heavy });
            ix._own.extend([base, bits, pos]);
        }
        Ok(ix)
    }
    fn open_folder(dir: &Path, kmers: bool) -> Result<Self> {
        let (meta, nruns) = genome_meta(dir)?;
        let open = |n: &str| -> Result<(store::Store, he_block::BlockHead)> {
            let st = store::Store::open(&dir.join(n))?;
            let h = he_block::BlockHead::read(&st).map_err(|e| anyhow::anyhow!("{}: {e}", dir.join(n).display()))?;
            Ok((st, h))
        };
        let bad = |n: &str, e: he_block::BlockError| anyhow::anyhow!("{}: {e}", dir.join(n).display());
        let (gs, gh) = open(he_ref::SEQ)?;
        let genome = bytes(he_ref::schema::seq::read(&gh, &gs).map_err(|e| bad(he_ref::SEQ, e))?.chrom.bits.items());
        let mut ix = Index { meta, km: None, genome, nruns, _own: vec![gs] };
        if kmers {
            let sp = dir.join(he_ref::SEED);
            ensure!(sp.exists(), "{} missing (`hesjc align index`, or any run, builds it)", sp.display());
            let (ss, sh) = open(he_ref::SEED)?;
            let b = he_ref::schema::seed::read(&sh, &ss).map_err(|e| bad(he_ref::SEED, e))?;
            let as_static = |v: &[u32]| u32s(bytes_of(v));
            let heavy = b.heavy.code.iter().copied().zip(b.heavy.count.iter().copied()).collect();
            let km = Kmers {
                base: as_static(b.base.n),
                bits: u64s(bytes_of(b.bits.w)),
                pos: as_static(b.pos.pos),
                sieve: sieve(&heavy),
                heavy,
            };
            ensure!(km.base.len() == NCODE / 64 + 1 && km.bits.len() == (NCODE + km.pos.len()) / 64 + 2, "{}: table sizes do not fit", sp.display());
            ix.km = Some(km);
            ix._own.push(ss);
        }
        Ok(ix)
    }
    /// N runs of the genome (and the gaps between records of a genome folder), half-open, sorted.
    pub fn nruns(&self) -> &[(u32, u32)] {
        &self.nruns
    }
    fn km(&self) -> &Kmers {
        self.km.as_ref().expect("index opened without its 16-mer table")
    }
    /// Sorted global positions where the forward 16-mer `code` is the minimizer of a valid 32-mer.
    pub fn hits(&self, code: u32) -> &[u32] {
        let (s, e) = self.bucket(code);
        &self.km().pos[s..e]
    }
    /// The range of `code`'s positions in `positions()`.
    #[inline]
    pub fn bucket(&self, code: u32) -> (usize, usize) {
        let k = self.km();
        he_ref::seed::bucket(k.base, k.bits, code as usize)
    }
    /// Every minimizer list back to back (`bucket` gives one).
    pub fn positions(&self) -> &[u32] {
        self.km().pos
    }
    /// The bucket tables (`he_ref::seed::bucket`: block bases, unary bucket bits) and the counted 16-mers (code, count), by code.
    pub fn seed_tables(&self) -> (&[u32], &[u64], Vec<(u32, u32)>) {
        let k = self.km();
        let mut h: Vec<(u32, u32)> = k.heavy.iter().map(|(&c, &n)| (c, n)).collect();
        h.sort_unstable();
        (k.base, k.bits, h)
    }
    /// Start the first load of the lookup of `code` (hint only; no effect on results).
    #[inline]
    pub fn prefetch_off(&self, code: u32) {
        prefetch(self.km().base.as_ptr().wrapping_add(code as usize >> 6) as *const u8);
    }
    /// Start the load of the bucket bits of `code` (its block base should be loaded).
    #[inline]
    pub fn prefetch_bits(&self, code: u32) {
        let k = self.km();
        let blk = code as usize >> 6;
        let p = (blk << 6) + k.base[blk] as usize + (code as usize & 63);
        prefetch(k.bits.as_ptr().wrapping_add(p >> 6) as *const u8);
    }
    /// Whole-genome count of the 16-mer `code`: exact from HEAVY_MIN on, 0 below it.
    #[inline]
    pub fn count(&self, code: u32) -> u32 {
        let k = self.km();
        let (i, b) = sieve_at(code);
        if (k.sieve[i] >> b) & 1 == 0 {
            return 0;
        }
        k.heavy.get(&code).copied().unwrap_or(0)
    }
    /// Minimizer order key of the 16-mer `code`.
    #[inline]
    pub fn key(&self, code: u32) -> u64 {
        mkey(self.count(code), code)
    }
    /// Start the load of the genome word at g (hint only).
    #[inline]
    pub fn prefetch_word(&self, g: usize) {
        prefetch(self.genome.as_ptr().wrapping_add(g >> 2));
    }
    /// Start the load of the first positions of a hit list (hint only).
    #[inline]
    pub fn prefetch_hits(h: &[u32]) {
        if !h.is_empty() {
            prefetch(h.as_ptr() as *const u8);
            if h.len() > 16 {
                prefetch(h.as_ptr().wrapping_add(h.len() / 2) as *const u8);
            }
        }
    }
    /// raw 2-bit genome (for fingerprints)
    pub fn genome_bytes(&self) -> &[u8] {
        self.genome
    }
    #[inline]
    pub fn base(&self, i: usize) -> u32 {
        base(self.genome, i)
    }
    /// 32 bases starting at g packed into a u64, base g in the lowest 2 bits.
    #[inline]
    pub fn word(&self, g: usize) -> u64 {
        let b = g >> 2;
        if b + 16 <= self.genome.len() {
            let v = u128::from_le_bytes(self.genome[b..b + 16].try_into().unwrap());
            (v >> (2 * (g & 3))) as u64
        } else {
            (0..32).fold(0u64, |w, i| if g + i < self.genome.len() * 4 { w | ((base(self.genome, g + i) as u64) << (2 * i)) } else { w })
        }
    }
    /// (contig index, 0-based offset) of a global position.
    pub fn locate(&self, g: u64) -> (usize, u64) {
        let cs = &self.meta.contigs;
        let i = cs.partition_point(|c| c.start <= g) - 1;
        (i, g - cs[i].start)
    }
    pub fn global(&self, contig: &str, p: u64) -> Option<u64> {
        self.meta.contigs.iter().find(|c| c.name == contig).filter(|c| p < c.len).map(|c| c.start + p)
    }
    pub fn seq(&self, g: u64, n: usize) -> String {
        (0..n).map(|i| b"ACGT"[self.base(g as usize + i) as usize] as char).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rc_roundtrip() {
        let c = code16(b"ACGTTGCAAACCCGGG").unwrap();
        assert_eq!(decode16(rc16(c)), "CCCGGGTTTGCAACGT");
        assert_eq!(rc16(rc16(c)), c);
    }
}

/// Software prefetch of the cache line holding p into all cache levels.
#[inline(always)]
pub fn prefetch(p: *const u8) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint; it never faults, whatever the address.
    #[allow(unused_unsafe)]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p as *const i8);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}
