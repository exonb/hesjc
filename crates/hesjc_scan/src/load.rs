//! Loading the `.sjc` of a sample: the stored file when it matches its BAM and the scan options (of any version: an older one
//! is upgraded first, `hesjc_upgrade`), else a scan of the BAM, stored.
use crate::scan::bam__sjc;
use crate::types::ScanOpts;
use hesjc_sjc::Sjc;
use hesjc_util::util::cache::Fp;
use anyhow::{Context, Result};
use std::path::{Path, PathBuf};

/// Read tables per BAM byte (the block tables, `sjc::Tab`): 0.025-0.042 measured 2026-12-03 (GSE275835, GSE236374; the
/// "read tables" of the run log against the BAM files), rounded up.
pub const TABLES_PER_BAM: f64 = 0.05;
/// Read tables per byte of a stored `.sjc`: the tables are the file's blocks, 0.89 measured 2026-12-03 (GSE263566, 15 samples).
pub const TABLES_PER_SJC: f64 = 1.0;
/// Peak of one running scan per BAM byte: the patterns not settled yet, the encoded tables. 0.22 measured 2026-12-11 (a 12.9 GB
/// heart BAM, half its mates paired across batches: 2.8 GB at 16 threads), rounded up.
pub const SCAN_PER_BAM: f64 = 0.3;

/// The memory a scan of a BAM of `bam` bytes holds at its peak: `SCAN_PER_BAM` of it and the batches in flight. A reference of
/// an allele scan is not in it (`Genome::bytes`: one copy for the scans running at once).
pub fn scan_need(bam: u64, opts: &ScanOpts) -> u64 {
    let flight = (2 * he_par::width() as u64 + 2) * opts.batch_bytes.max(1 << 20) as u64;
    (bam as f64 * SCAN_PER_BAM) as u64 + flight
}

pub fn sjc_path(dir: &Path, sample: &str) -> PathBuf {
    dir.join(format!("{}.sjc", sample))
}

/// The stored `.sjc` of a sample matches its BAM and the scan options (a cache hit, unless it fails to decode).
pub fn cached(bam: &Path, sample: &str, dir: &Path, opts: &ScanOpts) -> bool {
    let Some(s) = hesjc_upgrade::peek(&sjc_path(dir, sample)) else { return false };
    // files written before the content fingerprint carry path + size + mtime
    let same = (s.bam_fp == Fp::default().file_content(bam).0 || s.bam_fp == Fp::default().file(bam).0) && same_opts(s.opts_fp, opts);
    // the pair section asked for: the stored file must have it (scanned with it or appended; a file with it serves a scan without)
    // an allele table asked for: the stored one must have been counted by the same rules, with links when they are asked for
    // (a file with more serves a scan without)
    same && (!opts.records_pairs() || s.fpair_info) && opts.snp.as_ref().is_none_or(|o| s.alleles.as_ref().is_some_and(|a| o.same_rules(&a.0)) && (!o.links || s.links.is_some()))
}

/// A stored scan fingerprint fits the options: the same tables, with or without the pair section (`ScanOpts::fp`; whether the
/// file holds the section is checked on the file)
fn same_opts(stored: u64, opts: &ScanOpts) -> bool {
    stored == opts.fp_tables().0 || stored == ScanOpts { pairs: true, ..opts.clone() }.fp().0
}

/// Read the stored `.sjc` of a sample without its BAM (`sjc_only`): the file is taken as it is; a different scan option set only draws a warning.
pub fn load_cached(sample: &str, dir: &Path, opts: &ScanOpts) -> Result<Sjc> {
    cached_as(sample, dir, opts, false)
}

/// As `load_cached`, the tables left in the file (`Sjc::open`; the low-memory tier)
pub fn open_cached(sample: &str, dir: &Path, opts: &ScanOpts) -> Result<Sjc> {
    cached_as(sample, dir, opts, true)
}

fn cached_as(sample: &str, dir: &Path, opts: &ScanOpts, lazy: bool) -> Result<Sjc> {
    let p = sjc_path(dir, sample);
    anyhow::ensure!(p.exists(), "sjc_only: no stored {} (the cache folder {} must hold <sample>.sjc)", p.display(), dir.display());
    let s = if lazy { hesjc_upgrade::open(&p) } else { hesjc_upgrade::read(&p) }.with_context(|| format!("read {}", p.display()))?;
    if !same_opts(s.opts_fp, opts) {
        eprintln!("  warning: {} was scanned with other options than this run's (library type / policy); it is used as stored", p.display());
    }
    eprintln!("  [sjc] stored {} (no BAM)", p.display());
    Ok(s)
}

/// Load the `.sjc` of a sample when it matches the BAM and options, otherwise scan and store it.
pub fn load_or_scan(bam: &Path, sample: &str, dir: &Path, opts: &ScanOpts, force: bool) -> Result<Sjc> {
    scan_as(bam, sample, dir, opts, force, false)
}

/// As `load_or_scan`, the tables left in the stored file (`Sjc::open`; the low-memory tier): a fresh scan is written, then opened
pub fn open_or_scan(bam: &Path, sample: &str, dir: &Path, opts: &ScanOpts, force: bool) -> Result<Sjc> {
    scan_as(bam, sample, dir, opts, force, true)
}

fn scan_as(bam: &Path, sample: &str, dir: &Path, opts: &ScanOpts, force: bool, lazy: bool) -> Result<Sjc> {
    let p = sjc_path(dir, sample);
    let want = (Fp::default().file_content(bam).0, opts.fp().0);
    if !force && cached(bam, sample, dir, opts) {
        if let Ok(mut s) = if lazy { hesjc_upgrade::open(&p) } else { hesjc_upgrade::read(&p) } {
            eprintln!("  [sjc] cache hit {}", p.display());
            s.bam_fp = want.0;
            return Ok(s);
        }
    }
    let s = bam__sjc(bam, sample, opts).with_context(|| format!("scan {}", bam.display()))?;
    let t = std::time::Instant::now();
    s.write_safe(&p)?;
    eprintln!("  [scan {}] write {:.1}s", sample, t.elapsed().as_secs_f64());
    if lazy {
        // the file just written, its tables left on disk
        if let Ok(o) = Sjc::open(&p) {
            if (o.bam_fp, o.opts_fp) == (s.bam_fp, s.opts_fp) && o.splice.on_disk() {
                return Ok(o);
            }
        }
    }
    Ok(s)
}

/// Fingerprint of a set of samples (for downstream caches).
pub fn samples_fp(sjcs: &[&Sjc]) -> Fp {
    sjcs.iter().fold(Fp::new("sjcs"), |f, s| f.str(&s.sample).u64(s.bam_fp).u64(s.opts_fp))
}
