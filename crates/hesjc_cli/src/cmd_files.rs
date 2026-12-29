//! Commands that make and keep the read files: scans (`.sjc`, `.ssjc`, `.lsjc`), the pair section, upgrades, metadata, imports.
use anyhow::{anyhow, bail, Result};
use hesjc_core::batch::{self, Batch};
use hesjc_core::indexer::jcdb::JcDb;
use hesjc_core::indexer::sjc::{self, Sjc};
use hesjc_core::proj::{self, Overrides};
use hesjc_core::settings::Settings;
use std::path::{Path, PathBuf};
use crate::args::Cmd;
#[allow(unused_imports)]
use crate::*;

fn bam_tag(t: &str) -> Result<[u8; 2]> {
    t.as_bytes().try_into().map_err(|_| anyhow!("BAM tags have two letters: {t}"))
}

pub fn run(cmd: Cmd) -> Result<()> {
    #[allow(unused_variables)]
    let log = |m: &str| eprintln!("{m}");
    match cmd {
        Cmd::Scan { config: Some(file), bams, out, bam_dir, cache, threads, no_mate_merge, pairs, force, set } => {
            if !bams.is_empty() || out.is_some() {
                bail!("scan: the project file names the BAM files and the sjc folder; do not combine it with --bam or -o");
            }
            let inp = proj::read(&file)?;
            let mut s = settings_of(Some(&inp))?;
            s.set_all(&set)?;
            if let Some(t) = threads {
                s.threads = t.max(1);
            }
            he_par::init(Some(s.threads), None);
            if no_mate_merge {
                s.scan.mate_merge = false;
            }
            if pairs {
                s.scan.pairs = true;
            }
            let samples = inp.samples();
            if samples.is_empty() {
                bail!("scan: {} has no samples in groups:", file.display());
            }
            let ov = Overrides { bam_dir, cache, force: if force { vec!["sjc".into()] } else { vec![] }, ..Default::default() };
            let r = proj::resolve(Some(&inp), &samples, &ov, s.sjc_only)?;
            let dir_of = |x: &str| r.sjc_dir_of(x);
            let b = Batch { samples: &samples, bams: &r.bams, sjc_dir: &dir_of, opts: s.scan.clone(), conc: s.scan_conc, mem: 0, sjc_only: s.sjc_only, force: r.forced("sjc"), lazy: false };
            let scanned = batch::scan_missing(&b, &log)?;
            println!("{} samples, {} scanned now; sjc folder {}", samples.len(), scanned.len(), r.sjc_dir().display());
            if !scanned.is_empty() {
                eprintln!("{}", he_par::global().report());
            }
        }
        Cmd::Scan { config: None, bams, out, threads, no_mate_merge, pairs, force, set, .. } => {
            let out = out.ok_or_else(|| anyhow!("scan: give a project file, or --bam and -o"))?;
            if bams.is_empty() {
                bail!("scan: give a project file, or --bam and -o");
            }
            let mut s = Settings::default();
            s.set_all(&set)?;
            if let Some(t) = threads {
                s.threads = t.max(1);
            }
            he_par::init(Some(s.threads), None);
            if no_mate_merge {
                s.scan.mate_merge = false;
            }
            if pairs {
                s.scan.pairs = true;
            }
            let samples: Vec<String> = bams.iter().map(|b| stem(b)).collect();
            for i in 0..samples.len() {
                if samples[..i].contains(&samples[i]) {
                    bail!("scan: two BAM files share the name '{}'", samples[i]);
                }
            }
            let pairs: Vec<(String, PathBuf)> = samples.iter().cloned().zip(bams.iter().cloned()).collect();
            let dir_of = |_: &str| out.clone();
            let b = Batch { samples: &samples, bams: &pairs, sjc_dir: &dir_of, opts: s.scan.clone(), conc: s.scan_conc, mem: 0, sjc_only: false, force, lazy: false };
            let scanned = batch::scan_missing(&b, &log)?;
            println!("{} samples, {} scanned now -> {}", samples.len(), scanned.len(), out.display());
            if !scanned.is_empty() {
                eprintln!("{}", he_par::global().report());
            }
        }
        Cmd::Pairs { files, bams, sjc_dir, threads, force } => {
            let files: Vec<PathBuf> = match &sjc_dir {
                Some(d) if files.is_empty() => bams.iter().map(|b| sjc::sjc_path(d, &stem(b))).collect(),
                Some(_) => bail!("pairs: give the .sjc files or --sjc-dir, not both"),
                None if files.len() == bams.len() => files,
                None => bail!("pairs: one .sjc per --bam ({} files, {} BAMs)", files.len(), bams.len()),
            };
            he_par::init(threads, None);
            let opts = sjc::ScanOpts::default();
            for (f, b) in files.iter().zip(&bams) {
                let s = sjc::peek(f).ok_or_else(|| anyhow!("{}: not an .sjc", f.display()))?;
                anyhow::ensure!(s.bc.is_none(), "{}: barcode files (.ssjc) are not supported", f.display());
                // the scan the section joins: same BAM, the tables of a default bulk scan (mate pairs merged)
                use hesjc_core::util::cache::Fp;
                anyhow::ensure!(s.bam_fp == Fp::default().file_content(b).0 || s.bam_fp == Fp::default().file(b).0, "{}: scanned from another BAM than {}", f.display(), b.display());
                anyhow::ensure!(s.opts_fp == opts.fp_tables().0, "{}: scanned with other options or by another scanner version (rescan with --pairs)", f.display());
                let t = std::time::Instant::now();
                let p = sjc::scan::bam__pairs(b, &s.sample, &opts)?;
                Sjc::append_pairs(f, &p, force)?;
                println!("{}: pair section added ({} spliced + {} unspliced patterns, {:.1}s)", f.display(), p.fpair().len(), p.fpair_ex.len(), t.elapsed().as_secs_f64());
            }
        }
        Cmd::Ssjc { bams, out, threads, barcode_tag, umi_tag, barcodes, no_umi_dedup, no_mate_merge, cells, set } => {
            he_par::init(threads, None);
            if let Some(k) = set.iter().find(|k| !k.starts_with("snp_")) {
                bail!("scan cells: --set takes the snp_* settings, not {k}");
            }
            let mut st = Settings::default();
            st.set_all(&set)?;
            let opts = sjc::ScanOpts {
                mate_merge: !no_mate_merge,
                bc: Some(sjc::BcOpts { tag: bam_tag(&barcode_tag)?, umi_tag: if umi_tag.is_empty() { None } else { Some(bam_tag(&umi_tag)?) }, umi_dedup: !no_umi_dedup }),
                snp: st.scan.snp.clone(),
                bc_list: barcodes.as_deref().map(sjc::BcList::read).transpose()?.map(std::sync::Arc::new),
                ..Default::default()
            };
            let cm = cells.as_ref().map(|c| sjc::CellMap::read(c)).transpose()?;
            for b in &bams {
                let name = stem(b);
                let s = sjc::bam__sjc(b, &name, &opts)?;
                let ss = sjc::Ssjc(s);
                ss.write(&sjc::ssjc_path(&out, &name))?;
                println!("{}", ss.0.summary());
                let m = ss.meta();
                println!("barcodes={} umi_duplicates={} reads_without_barcode={} reads_off_the_list={}", m.barcodes.len(), m.n_umi_dup, m.n_no_bc, m.n_off_list);
                if let Some(cm) = &cm {
                    let (names, g, miss) = cm.groups_for(&ss);
                    let counts = ss.cell_counts();
                    println!("barcode table: {} rows without a barcode in the scan", miss);
                    for (i, n) in names.iter().enumerate() {
                        let cells = (1..g.len()).filter(|&x| g[x] as usize == i + 1 && counts[x] > 0).count();
                        let reads: u64 = (1..g.len()).filter(|&x| g[x] as usize == i + 1).map(|x| counts[x]).sum();
                        println!("  {:<24} cells {:>8}  alignments {:>12}", n, cells, reads);
                    }
                }
            }
        }
        Cmd::Lscan { bams, out, study, platform, barcode_tag, umi_tag, barcodes } => {
            std::fs::create_dir_all(&out)?;
            let umi_tag = umi_tag.as_deref().map(bam_tag).transpose()?;
            let o = sjc::ScanOpts {
                long: true,
                bc: barcode_tag.as_deref().map(bam_tag).transpose()?.map(|tag| sjc::BcOpts { tag, umi_tag, umi_dedup: umi_tag.is_some() }),
                bc_list: barcodes.as_deref().map(sjc::BcList::read).transpose()?.map(std::sync::Arc::new),
                ..Default::default()
            };
            let study = study.unwrap_or_else(|| hesjc_lr::reads::study_of(&bams[0]));
            for b in &bams {
                match hesjc_lr::reads::scan_to(b, &stem(b), &out, &o, &study, &platform)? {
                    Some(s) => println!("{}", s.summary()),
                    None => println!("{}: up to date", stem(b)),
                }
            }
        }
        Cmd::Junc { sjc: files, out, lib_type, anchor, min_intron, max_intron, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("junc: unknown --lib-type {}", l))).transpose()?;
            for f in &files {
                let s = sjc::open(f)?;
                let l = lib.unwrap_or_else(|| {
                    let (a, d) = s.strand();
                    sjc::strand::lib_of_counts(a, d).unwrap_or(sjc::LibType::Unstranded)
                });
                let filt = hesjc_core::jmat::JFilter::regtools(l, false, anchor, min_intron, max_intron);
                let path = out.join(format!("{}.junc", s.sample));
                let n = crate::cmd_export::write_junc(&he_rec::dest::Files, &path, &s, l, &filt)?;
                println!("{}: {} ({}), {} junctions -> {}", stem(f), s.sample, l.name(), n, path.display());
            }
        }
        Cmd::Lregion { lsjc, region, bins, top, out } => {
            use std::fmt::Write as _;
            let regs: Vec<(&str, u32, u32)> = region
                .iter()
                .map(|r| {
                    let (c, a, b) = r.rsplit_once(':').and_then(|(c, x)| x.split_once('-').map(|(a, b)| (c, a, b))).ok_or_else(|| anyhow!("--region {r}: chrom:start-end"))?;
                    Ok((c, a.parse()?, b.parse()?))
                })
                .collect::<Result<_>>()?;
            let files: Vec<(&str, &str)> = lsjc.iter().map(|x| x.split_once('=').ok_or_else(|| anyhow!("--lsjc NAME=FILE: {x}"))).collect::<Result<_>>()?;
            let libs = he_par::map(&files, |(_, p)| hesjc_lr::reads::Reads::read(Path::new(p))).into_iter().collect::<Result<Vec<_>>>()?;
            let jobs: Vec<(usize, usize)> = (0..regs.len()).flat_map(|r| (0..files.len()).map(move |f| (r, f))).collect();
            let parts = he_par::map(&jobs, |&(r, f)| -> Result<[String; 3]> {
                let ((chrom, lo, hi), (name, path), id) = (regs[r], files[f], &region[r]);
                let v = libs[f].region(chrom, lo, hi).ok_or_else(|| anyhow!("{path}: no reference {chrom}"))?;
                let n = bins.unwrap_or((hi - lo) as usize).max(1);
                let w = (hi - lo) as f64 / n as f64;
                let d: Vec<String> = (0..n)
                    .map(|i| {
                        let (s, e) = ((i as f64 * w) as usize, (((i + 1) as f64 * w) as usize).max((i as f64 * w) as usize + 1).min(v.depth.len()));
                        format!("{:.2}", v.depth[s..e].iter().sum::<f64>() / (e - s).max(1) as f64)
                    })
                    .collect();
                let mut t = [format!("{name},{lo},{hi},{},{id}\n", d.join(";")), String::new(), String::new()];
                for (s, e, r) in &v.juncs {
                    writeln!(t[1], "{name},{s},{e},{r},{id}")?;
                }
                for c in v.chains.iter().take(top) {
                    let ints: Vec<String> = c.introns.iter().map(|(s, e)| format!("{s}-{e}")).collect();
                    writeln!(t[2], "{name},{},{},{},{},{id}", c.reads, c.start, c.end, ints.join(";"))?;
                }
                Ok(t)
            })
            .into_iter()
            .collect::<Result<Vec<_>>>()?;
            let pre = out.to_string_lossy();
            for (k, (kind, head)) in [("cov", "group,w0,w1,depth,region"), ("junc", "group,js_0b,je_0b,reads,region"), ("chains", "group,reads,start_0b,end_0b,introns,region")].into_iter().enumerate() {
                std::fs::write(format!("{pre}.{kind}.csv"), format!("{head}\n{}", parts.iter().map(|t| t[k].as_str()).collect::<String>()))?;
            }
            println!("lregion: {} libraries, {} regions -> {pre}.{{cov,junc,chains}}.csv", files.len(), regs.len());
        }
        Cmd::Upgrade { files, no_compress } => {
            sjc::set_compress(!no_compress);
            // each file on its own: an error is reported and the others go on; the command fails at the end when one did
            let mut failed = 0;
            for f in &files {
                let t = std::time::Instant::now();
                let before = std::fs::metadata(f).map(|m| m.len()).unwrap_or(0);
                let v = Sjc::version(f).unwrap_or(0);
                match sjc::upgrade(f) {
                    Ok(true) => eprintln!("{}: v{} -> v{}, {} -> {} bytes ({:.1}s)", f.display(), v, sjc::VERSION, before, std::fs::metadata(f)?.len(), t.elapsed().as_secs_f64()),
                    Ok(false) => eprintln!("{}: already v{}", f.display(), sjc::VERSION),
                    Err(e) => {
                        failed += 1;
                        eprintln!("{}: FAILED: {:#}", f.display(), e);
                    }
                }
            }
            anyhow::ensure!(failed == 0, "upgrade: {} of {} files failed", failed, files.len());
        }
        Cmd::Meta { file, set } => {
            if set.is_empty() {
                match Sjc::version(&file) {
                    // the metadata appended last (`--set`, `hesjc scan pairs`) is behind the index: read through it
                    Some(v) if v >= 6 => print!("{}", sjc::open(&file)?.meta),
                    Some(v) => bail!("{}: a v{} file has no metadata (hesjc file upgrade)", file.display(), v),
                    None => bail!("{}: not an .sjc file", file.display()),
                }
            }
            for kv in &set {
                let (k, v) = kv.split_once('=').ok_or_else(|| anyhow!("--set section.key=value"))?;
                Sjc::set_meta(&file, k.trim(), v.trim())?;
            }
        }
        Cmd::Import { files, out } => {
            std::fs::create_dir_all(&out)?;
            for f in &files {
                let t = std::time::Instant::now();
                let s = sjc::import::import_counts(f)?;
                let p = sjc::sjc_path(&out, &s.sample);
                s.write_safe(&p)?;
                eprintln!("{} -> {} ({}, {:.1}s)", f.display(), p.display(), s.summary(), t.elapsed().as_secs_f64());
            }
        }
        Cmd::R3Split { mm, rr, id, out } => {
            let t = std::time::Instant::now();
            let n = hesjc_r3::split_junctions(&mm, &rr, &id, &out)?;
            eprintln!("r3-split: {n} samples -> {} ({:.1}s)", out.display(), t.elapsed().as_secs_f64());
        }
        Cmd::R3Sjc { name, bw, sizes, jx, read_len, paired, chain, level, out } => {
            let t = std::time::Instant::now();
            let level = hesjc_r3::JunctionLevel::parse(&level).ok_or_else(|| anyhow!("r3-sjc: --level must be fragment or mate"))?;
            let chain = chain.map(|c| hesjc_r3::Chain::load(&c)).transpose()?;
            let sizes = sizes.map(|p| hesjc_r3::read_sizes(&p)).transpose()?;
            let inp = hesjc_r3::SampleIn { name, bigwigs: bw, sizes, junctions: jx, read_len, paired, chain: chain.as_ref(), level };
            let (s, rep) = hesjc_r3::sample__sjc(&inp)?;
            if let Some(d) = out.parent() {
                std::fs::create_dir_all(d)?;
            }
            s.write_safe(&out)?;
            eprintln!("r3-sjc {}: {} -> {} ({:.1}s)", s.sample, rep.line(), out.display(), t.elapsed().as_secs_f64());
        }
        Cmd::Info { args, csv: true } => heads_csv(&args)?,
        Cmd::Info { args, .. } => {
            let (file, kind) = match &args[..] {
                [k, f] => (f.clone(), k.to_string_lossy().into_owned()),
                [f] => (f.clone(), f.extension().map_or(String::new(), |e| e.to_string_lossy().into_owned())),
                _ => bail!("info: one FILE (or `cells FILE`); many files with --csv"),
            };
            info(&file, &kind)?
        }
        _ => unreachable!("not a command of this group"),
    }
    Ok(())
}

/// `info --csv`: one row per file from its header and index (no table is read). version 0: not a complete file of the format;
/// a version this build cannot open has only its version. aligner: `hesjc align ...` of an aligned run, or the first @PG of
/// the scanned BAM (name and version).
fn heads_csv(files: &[PathBuf]) -> Result<()> {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(w, "file,version,build,records,paired,snp,links,pairs,multi,aligner")?;
    for f in files {
        let v = Sjc::version(f).unwrap_or(0);
        let q = |x: &str| if x.contains([',', '"']) { format!("\"{}\"", x.replace('"', "\"\"")) } else { x.to_string() };
        match Sjc::peek(f) {
            Some(s) => {
                let b = |x: bool| if x { "1" } else { "0" };
                writeln!(
                    w,
                    "{},{v},{},{},{},{},{},{},{},{}",
                    q(&f.display().to_string()),
                    s.build,
                    s.stats.n_records,
                    b(s.stats.n_paired > 0),
                    b(s.alleles.is_some()),
                    b(s.links.is_some()),
                    b(s.fpair_info),
                    b(s.multi.is_some()),
                    q(&aligner_of(&s.meta))
                )?;
            }
            None => writeln!(w, "{},{v},,,,,,,,", q(&f.display().to_string()))?,
        }
    }
    Ok(())
}

/// What made a file, from its metadata: the program of `align:`, else the first @PG of the BAM header (PN and VN)
fn aligner_of(meta: &str) -> String {
    if let Some(p) = meta.lines().skip_while(|l| !l.starts_with("align:")).skip(1).take_while(|l| l.starts_with(' ')).find_map(|l| l.trim().strip_prefix("program:")) {
        return p.trim().trim_matches(['\'', '"']).to_string();
    }
    // a header line is a YAML string: its tabs may be written as `\t`
    let Some(pg) = meta.lines().find_map(|l| l.find("@PG").map(|i| l[i..].replace("\\t", "\t"))) else { return String::new() };
    let tag = |t: &str| pg.split(['\t', ' ']).find_map(|x| x.trim_matches(['\'', '"']).strip_prefix(t)).map(str::to_string);
    [tag("PN:").or_else(|| tag("ID:")), tag("VN:")].into_iter().flatten().collect::<Vec<_>>().join(" ")
}

fn info(file: &Path, kind: &str) -> Result<()> {
    match kind {
        "sjc" | "ssjc" | "lsjc" => println!("{}", sjc::open(file)?.summary()),
        "jcdb" => println!("{}", JcDb::load(file)?.1.summary()),
        "cells" => {
            use std::io::Write;
            let s = sjc::Ssjc::of(sjc::open(file)?, file)?;
            let (bc, n) = (&s.meta().barcodes, s.cell_counts());
            let mut w = std::io::BufWriter::new(std::io::stdout().lock());
            writeln!(w, "barcode,reads")?;
            bc.strings().iter().zip(&n[1..]).try_for_each(|(b, n)| writeln!(w, "{b},{n}"))?;
        }
        _ => bail!("info: {} is no .sjc, .ssjc, .lsjc or .jcdb file; `info cells FILE` lists barcodes", file.display()),
    }
    Ok(())
}
