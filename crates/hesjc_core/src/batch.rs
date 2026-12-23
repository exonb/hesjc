//! Batch drivers over many samples: the `.jcdb` of an annotation, the `.sjc` scans of many BAM files (a few at a time, each
//! stored next to the others), the library type of a set of scans. The `hesjc` command line and the pipelines built on it
//! call these; a caller hands a log function for the progress lines.
use crate::indexer::jcdb::{self, JcDb};
use crate::indexer::sjc::{self, LibType, ScanOpts, Sjc};
use anyhow::{bail, Context, Result};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Where the `.jcdb` of an annotation lives: next to the GTF or in `jcdb_dir`. A folder that cannot be written still serves a
/// matching file; otherwise the file goes to `fallback` (a cache folder). None: not writable and no fallback.
pub fn jcdb_file(gtf: &Path, only_chrom: Option<&str>, jcdb_dir: Option<&Path>, fallback: Option<&Path>, force: bool) -> Option<PathBuf> {
    let f = jcdb::default_path(gtf, only_chrom, jcdb_dir);
    if f.parent().is_some_and(crate::util::codec::dir_writable) {
        return Some(f);
    }
    if !force && crate::util::codec::peek_fingerprint(&f, jcdb::MAGIC) == Some(jcdb::fingerprint(gtf, only_chrom).0) {
        return Some(f);
    }
    let fallback = fallback?;
    eprintln!("warning: jcdb folder of {} is not writable; using the cache folder", f.display());
    f.file_name().map(|n| fallback.join(n))
}

/// GTF -> JcDb, stored as `jcdb_file` says (built when missing, stale or `force`). An annotation given as a `.jcdb` (e.g. one
/// merged from two GTFs by `hesjc jcdb --add-gtf`) is read as it is.
pub fn load_jcdb(gtf: &Path, only_chrom: Option<&str>, jcdb_dir: Option<&Path>, fallback: Option<&Path>, force: bool) -> Result<JcDb> {
    if gtf.extension().is_some_and(|e| e == "jcdb") {
        if only_chrom.is_some() {
            bail!("{}: a .jcdb is read whole (no only_chrom)", gtf.display());
        }
        return Ok(JcDb::load(gtf).with_context(|| format!("read {}", gtf.display()))?.1);
    }
    let cache = jcdb_file(gtf, only_chrom, jcdb_dir, fallback, force);
    jcdb::load_or_build(gtf, only_chrom, cache.as_deref(), force)
}

/// The samples of one batch of scans.
pub struct Batch<'a> {
    pub samples: &'a [String],
    /// sample -> BAM path (every sample of `samples`)
    pub bams: &'a [(String, PathBuf)],
    /// folder of the `.sjc` of a sample
    pub sjc_dir: &'a (dyn Fn(&str) -> PathBuf + Sync),
    pub opts: ScanOpts,
    /// samples scanned at once; 0 = as many as `mem` holds (`sjc::scan_need` each, the reference of an allele scan once)
    pub conc: usize,
    /// bytes the scans may use; 0 = most of the free memory (no limit when it is unknown)
    pub mem: u64,
    /// no BAM files: every sample is read from its stored `.sjc`
    pub sjc_only: bool,
    /// scan again even when a valid `.sjc` is stored
    pub force: bool,
    /// leave the read tables in the stored files (only the block index is read; blocks are inflated as they are used)
    pub lazy: bool,
}

/// Share of the free memory the scans take when no budget is given.
const AUTO_SHARE: f64 = 0.8;

/// What the scan of a batch needs: BAM paths, which samples run from the stored `.sjc` without a BAM, and which have a valid
/// stored `.sjc`
struct Setup {
    paths: Vec<PathBuf>,
    nobam: Vec<bool>,
    hit: Vec<bool>,
}

fn setup(b: &Batch, log: &dyn Fn(&str)) -> Result<Setup> {
    let bam_of = |s: &str| -> Result<PathBuf> { b.bams.iter().find(|x| x.0 == s).map(|x| x.1.clone()).ok_or_else(|| anyhow::anyhow!("no BAM for sample {}", s)) };
    let paths: Vec<PathBuf> = b.samples.iter().map(|s| bam_of(s)).collect::<Result<_>>()?;
    // a sample whose BAM is gone (deleted after its scan) runs from its stored .sjc, as with sjc_only
    let nobam: Vec<bool> = b.samples.iter().zip(&paths).map(|(s, p)| b.sjc_only || (!p.exists() && sjc::sjc_path(&(b.sjc_dir)(s), s).exists())).collect();
    if !b.sjc_only {
        for (i, p) in paths.iter().enumerate() {
            if !p.exists() && !nobam[i] {
                bail!("BAM not found: {} (and no stored {})", p.display(), sjc::sjc_path(&(b.sjc_dir)(&b.samples[i]), &b.samples[i]).display());
            }
        }
        let gone: Vec<&str> = (0..b.samples.len()).filter(|&i| nobam[i]).map(|i| b.samples[i].as_str()).collect();
        if !gone.is_empty() {
            log(&format!("sjc: {} samples without their BAM run from the stored .sjc as it is: {}", gone.len(), gone.join(",")));
        }
    }
    let hit: Vec<bool> = he_par::map_range(b.samples.len(), |i| nobam[i] || (!b.force && sjc::cached(&paths[i], &b.samples[i], &(b.sjc_dir)(&b.samples[i]), &b.opts)));
    Ok(Setup { paths, nobam, hit })
}

/// Scan the samples that have no valid stored `.sjc` (each written and dropped). Returns the samples scanned.
pub fn scan_missing(b: &Batch, log: &dyn Fn(&str)) -> Result<Vec<String>> {
    let st = setup(b, log)?;
    let todo: Vec<String> = (0..b.samples.len()).filter(|&i| !st.hit[i]).map(|i| b.samples[i].clone()).collect();
    if todo.is_empty() {
        log(&format!("sjc: all {} samples have their scan", b.samples.len()));
        return Ok(todo);
    }
    log(&format!("sjc: scanning {} samples: {}", todo.len(), todo.join(",")));
    let rest = Batch { samples: &todo, bams: b.bams, sjc_dir: b.sjc_dir, opts: b.opts.clone(), conc: b.conc, mem: b.mem, sjc_only: b.sjc_only, force: b.force, lazy: b.lazy };
    drop(load(&rest, log)?);
    Ok(todo)
}

/// Every sample of the batch in memory: stored scans read (several at once: bound by the disk, each file itself read block by
/// block in parallel), the others scanned (and stored), as many at once as the memory holds (`Batch::conc`, `Batch::mem`). Every
/// read and scan is a step of one graph on the process's pool: a scan's start and end fill the others' gaps.
pub fn load(b: &Batch, log: &dyn Fn(&str)) -> Result<Vec<Sjc>> {
    use he_flow::{Graph, Quiet, Unit, NORMAL};
    use std::sync::Mutex;
    let Setup { paths, nobam, hit } = setup(b, log)?;
    let n = b.samples.len();
    let out: Mutex<Vec<Option<Sjc>>> = Mutex::new((0..n).map(|_| None).collect());
    let misses: Vec<usize> = (0..n).filter(|&i| !hit[i]).collect();
    let mut g = Graph::new();
    let reads = g.budget("reads at once", Unit::Count, (he_par::width() as u64 / 2).clamp(1, 8));
    // the scans: a count when given, else their memory (`scan_need`); an allele scan's reference is held once for all of them
    let (scans, need): (usize, Box<dyn Fn(usize) -> u64>) = if b.conc > 0 {
        (g.budget("scans at once", Unit::Count, b.conc as u64), Box::new(|_| 1))
    } else {
        let total = if b.mem > 0 { b.mem } else { he_par::available_mem().map_or(u64::MAX, |a| (a as f64 * AUTO_SHARE) as u64) };
        let genome = match &b.opts.snp {
            Some(o) if !misses.is_empty() => std::fs::metadata(&o.fasta).map_or(0, |m| m.len()),
            _ => 0,
        };
        let opts = &b.opts;
        let paths = &paths;
        (g.budget("scan memory", Unit::Bytes, total.saturating_sub(genome).max(1)), Box::new(move |i| sjc::scan_need(std::fs::metadata(&paths[i]).map_or(0, |m| m.len()), opts)))
    };
    let t = Instant::now();
    for i in 0..n {
        let s = &b.samples[i];
        let (p, nb, out) = (&paths[i], nobam[i], &out);
        let (name, share) = if hit[i] { (format!("read {s}"), (reads, 1)) } else { (format!("scan {s}"), (scans, need(i))) };
        g.add(name, "sjc", NORMAL, Some(share), &[], move |_| {
            let d = (b.sjc_dir)(s);
            let r = match (nb, b.lazy) {
                (true, false) => sjc::load_cached(s, &d, &b.opts),
                (true, true) => sjc::open_cached(s, &d, &b.opts),
                (false, false) => sjc::load_or_scan(p, s, &d, &b.opts, b.force),
                (false, true) => sjc::open_or_scan(p, s, &d, &b.opts, b.force),
            };
            out.lock().unwrap()[i] = Some(r.with_context(|| format!("sample {s}"))?);
            Ok(())
        });
    }
    if let Some(l) = g.plan().first() {
        log(&format!("sjc: {} stored, {} to scan; {}", n - misses.len(), misses.len(), l));
    }
    g.run(&Quiet)?;
    let v: Vec<Sjc> = out.into_inner().unwrap().into_iter().map(|x| x.expect("sample not read")).collect();
    let mb = |f: fn(&Sjc) -> usize| v.iter().map(f).sum::<usize>() as f64 / 1048576.0;
    log(&format!("sjc: {} samples in {:.1}s, read tables {:.0} MB, {:.0} MB resident", v.len(), t.elapsed().as_secs_f64(), mb(Sjc::table_data_bytes), mb(Sjc::table_bytes)));
    Ok(v)
}

/// Strand counts (agreeing, disagreeing spliced reads) of stored scans from their headers, without reading the tables (a header
/// without them: counted over the splice table left in the file). The samples in parallel.
pub fn strand_counts(samples: &[String], sjc_dir: &(dyn Fn(&str) -> PathBuf + Sync)) -> Result<Vec<(String, (u64, u64))>> {
    he_par::map(samples, |s| {
        let f = sjc::sjc_path(&sjc_dir(s), s);
        let c = match crate::indexer::sjc::peek(&f).and_then(|s| s.strand_hdr) {
            Some(c) => c,
            None => crate::indexer::sjc::open(&f).with_context(|| format!("sample {s}"))?.strand_counts(),
        };
        Ok((s.clone(), c))
    })
    .into_iter()
    .collect()
}

/// The library type of a set of scans: `Some(type)` when every sample says the same, None when they differ or one cannot be told
/// (fr-unstranded is then valid for every library). The text is the per-sample table and, when they differ, the odd samples.
pub fn lib_of_samples(counts: &[(String, (u64, u64))]) -> (Option<LibType>, String, String) {
    use crate::indexer::sjc::lib_of_counts;
    let per: Vec<(&str, u64, u64, Option<LibType>)> = counts.iter().map(|(s, (a, d))| (s.as_str(), *a, *d, lib_of_counts(*a, *d))).collect();
    let name = |l: Option<LibType>| l.map_or("unknown", |l| l.name());
    let mut kinds: Vec<(Option<LibType>, Vec<&str>)> = Vec::new();
    for (s, _, _, l) in &per {
        match kinds.iter_mut().find(|k| k.0 == *l) {
            Some(k) => k.1.push(s),
            None => kinds.push((*l, vec![s])),
        }
    }
    kinds.sort_by_key(|k| std::cmp::Reverse(k.1.len()));
    let table = per.iter().map(|(s, a, d, l)| format!("{}={} ({:.3})", s, name(*l), *a as f64 / (*a + *d).max(1) as f64)).collect::<Vec<_>>().join(", ");
    let uniform = kinds.len() == 1 && kinds[0].0.is_some();
    let odd = if uniform || kinds.is_empty() {
        String::new()
    } else {
        format!("majority {} x{}; others {}", name(kinds[0].0), kinds[0].1.len(), kinds.iter().skip(1).map(|k| format!("{}: {}", name(k.0), k.1.join(","))).collect::<Vec<_>>().join("; "))
    };
    (if uniform { kinds[0].0 } else { None }, table, odd)
}

/// Samples whose scans say another library type than `lib`
pub fn lib_disagree(counts: &[(String, (u64, u64))], lib: LibType) -> Vec<String> {
    use crate::indexer::sjc::lib_of_counts;
    counts.iter().filter(|(_, (a, d))| lib_of_counts(*a, *d) != Some(lib)).map(|(s, _)| s.clone()).collect()
}
