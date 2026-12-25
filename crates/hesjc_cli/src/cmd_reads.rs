//! Commands that read the `.sjc` files: library strand, checks, grids, priors, regions, genotypes, variants, alleles.
use anyhow::{anyhow, bail, Result};
use hesjc_core::indexer::jcdb::{self, JcDb};
use hesjc_core::indexer::sjc::{self};
use std::path::PathBuf;
use crate::args::Cmd;
#[allow(unused_imports)]
use crate::*;

pub fn run(cmd: Cmd) -> Result<()> {
    #[allow(unused_variables)]
    let log = |m: &str| eprintln!("{m}");
    match cmd {
        Cmd::Strand { paths } => {
            use hesjc_core::indexer::sjc::strand::lib_of_counts;
            let mut files: Vec<PathBuf> = Vec::new();
            for p in paths {
                if p.is_dir() {
                    let mut v: Vec<PathBuf> = std::fs::read_dir(&p)?.filter_map(|e| e.ok().map(|e| e.path())).filter(|f| f.extension().is_some_and(|x| x == "sjc")).collect();
                    v.sort_unstable();
                    files.extend(v);
                } else {
                    files.push(p);
                }
            }
            println!("sample\tagree\tdisagree\tshare\tlib_type");
            let mut kinds: Vec<String> = Vec::new();
            for f in &files {
                // v5 header only; older files are read whole
                let (a, d) = match sjc::peek(f).and_then(|s| s.strand_hdr) {
                    Some(x) => x,
                    None => sjc::read(f)?.strand(),
                };
                let l = lib_of_counts(a, d).map_or("unknown", |l| l.name());
                kinds.push(l.to_string());
                println!("{}\t{}\t{}\t{:.4}\t{}", stem(f), a, d, a as f64 / (a + d).max(1) as f64, l);
            }
            let first = kinds.first().cloned().unwrap_or_default();
            let auto = if !first.is_empty() && first != "unknown" && kinds.iter().all(|k| *k == first) { first } else { "fr-unstranded (mixed)".to_string() };
            println!("# auto -> {}", auto);
        }
        Cmd::SjcSame { a, b } => {
            let (x, y) = (sjc::open(&a)?, sjc::open(&b)?);
            let sp = |p: &sjc::Tab<sjc::SpKey>, q: &sjc::Tab<sjc::SpKey>| p.len() == q.len() && p.iter().zip(q.iter()).all(|(u, v)| u == v);
            let ex = |p: &sjc::Tab<sjc::ExKey>, q: &sjc::Tab<sjc::ExKey>| p.len() == q.len() && p.iter().zip(q.iter()).all(|(u, v)| u == v);
            let same = [sp(&x.splice, &y.splice), ex(&x.exon, &y.exon), sp(&x.fsplice, &y.fsplice), ex(&x.fexon, &y.fexon), sp(x.fpair(), y.fpair()), ex(&x.fpair_ex, &y.fpair_ex), x.stats == y.stats, x.refs == y.refs];
            println!("splice exon fsplice fexon fpair fpair_ex stats refs: {:?}", same);
            if same.iter().any(|v| !v) {
                bail!("the tables differ");
            }
        }
        Cmd::Gridcheck { files, jcdb, out, fasta, extra_cuts, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("gridcheck: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let fa = fasta.as_deref().map(hesjc_core::indexer::jcdb::fasta::Fasta::open).transpose()?;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            hesjc_core::gridcheck::gridcheck(&db, &paths, lib, fa.as_ref(), extra_cuts.as_deref(), &out)?;
            eprintln!("{} samples -> {}_samples.csv, {}_sites.tsv", paths.len(), out.display(), out.display());
        }
        Cmd::Loci { jcdb, out } => {
            let db = JcDb::load(&jcdb)?.1;
            hesjc_core::jdepth::loci(&db, &out)?;
            eprintln!("{} genes -> {}", db.genes.len(), out.display());
        }
        Cmd::AssembleGtf { files, jcdb, out, min_reads, frac, end_len, anchor, plain, lib_type, threads } => {
            he_par::init(threads, None);
            let db = JcDb::load(&jcdb)?.1;
            let sjcs: Vec<sjc::Sjc> = files.iter().map(|f| sjc::open(f)).collect::<Result<_>>()?;
            let refs: Vec<&sjc::Sjc> = sjcs.iter().collect();
            let lib = match lib_type.as_deref() {
                Some(l) => sjc::LibType::parse(l).ok_or_else(|| anyhow!("assemble-gtf: unknown --lib-type {}", l))?,
                None => {
                    let (a, d) = refs[0].strand();
                    sjc::strand::lib_of_counts(a, d).unwrap_or(sjc::LibType::Unstranded)
                }
            };
            // a new junction of one sample is admitted on its own reads and offsets (the filter's one-sample way in)
            let mut lp = hesjc_core::locus::LocusParams::new(lib, anchor);
            lp.admit.one = Some(hesjc_core::locus::filter::Rule { min_reads, min_positions: 2, min_samples: 1 });
            let ls = hesjc_core::locus::sjcs__loci(&refs, &lp, Some(&db), None);
            let par = hesjc_core::assemble::AssembleParams { min_reads, frac, end_len };
            let (models, st) = hesjc_core::assemble::assemble(&ls, &db, &par);
            std::fs::write(&out, hesjc_core::assemble::gtf(&models, &db, plain))?;
            let nov = models.iter().filter(|m| m.new_junctions > 0).count();
            eprintln!(
                "assemble-gtf: {} samples ({}), {} loci, {} paths: {} stretches of annotated transcripts, {} outside every gene, {} new transcripts ({} with a new junction) -> {}",
                refs.len(), lib.name(), st.loci, st.paths, st.annotated, st.no_gene, models.len(), nov, out.display()
            );
        }
        Cmd::Jdepth { files, jcdb, out, genes, junctions, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("jdepth: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            hesjc_core::jdepth::jdepth(&db, &paths, lib, genes.as_deref(), &out, junctions.as_deref())?;
        }
        Cmd::Introns { files, jcdb, out, min_body, min_reads, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("introns: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            let n = hesjc_core::introns::run(&db, &paths, lib, min_body, min_reads, &out)?;
            eprintln!("introns: {} introns x {} samples -> {}.*.csv", n, paths.len(), out.display());
        }
        Cmd::Gridfill { files, jcdb, fasta, min_frac, out, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("gridfill: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let fa = hesjc_core::indexer::jcdb::fasta::Fasta::open(&fasta)?;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            hesjc_core::gridcheck::gridfill(&db, &fa, &paths, lib, min_frac, &out)?;
        }
        Cmd::Jprior { list, jcdb, out, min_k, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("jprior: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let l = hesjc_core::jprior::read_list(&list)?;
            hesjc_core::jprior::jprior(&db, &l, lib, min_k, &out)?;
        }
        Cmd::Regions { files, jcdb, out, max_share, max_frac, max_median, common_frac, lib_type, threads } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("regions: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            let rule = hesjc_core::regions::Rule { max_share, max_frac, max_median, common_frac };
            hesjc_core::regions::regions(&db, &paths, lib, &rule, &out)?;
        }
        Cmd::Check { files, jcdb, out, lib_type, threads, extra } => {
            he_par::init(threads, None);
            let lib = lib_type.as_deref().map(|l| sjc::LibType::parse(l).ok_or_else(|| anyhow!("check: unknown --lib-type {}", l))).transpose()?;
            let db = JcDb::load(&jcdb)?.1;
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            let mut rows = hesjc_core::check::check(&db, &paths, lib)?;
            crate::cmd_quant::check_extra(&extra, &files, &jcdb, lib, &mut rows)?;
            let stem = out.file_stem().map(|x| x.to_string_lossy().to_string()).unwrap_or_else(|| "sjc_check".into());
            let prof = out.with_file_name(format!("{stem}_genebody.csv"));
            let mut w = std::io::BufWriter::new(std::fs::File::create(&out)?);
            let mut pw = std::io::BufWriter::new(std::fs::File::create(&prof)?);
            hesjc_core::check::write(&mut w, Some(&mut pw), &rows)?;
            for r in &rows {
                eprintln!("  {}: tin {:.1}, used {:.3}, exonic {:.3}, mito {:.3}, sex {}, flags {}", r.sample, r.get("tin_median"), r.get("used_share"), r.get("exonic"), r.get("mito"), r.cols.iter().find(|c| c.0 == "sex").map_or(String::new(), |c| match &c.1 { hesjc_core::check::V::S(x) => x.clone(), _ => String::new() }), if r.flags.is_empty() { "-".to_string() } else { r.flags.join(";") });
            }
            eprintln!("{} samples -> {} (+ {})", rows.len(), out.display(), prof.display());
        }
        Cmd::Genotype { files, out, min_depth, min_share, threads } => {
            he_par::init(threads, None);
            let paths: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            let m = sjc::genotype::matrix(&paths, min_depth, min_share)?;
            let mut w = std::io::BufWriter::new(std::fs::File::create(&out)?);
            m.write(&mut w)?;
            println!("{} samples, {} candidate sites -> {}", m.samples.len(), m.sites.len(), out.display());
        }
        Cmd::Variants { files, jcdb: jp, fasta, genes, region, flank, min_depth, min_share, out, paths, threads } => {
            he_par::init(threads, None);
            let fs: Vec<&std::path::Path> = files.iter().map(|p| p.as_path()).collect();
            // random access: only the blocks of the chosen genes / regions are read
            let jf = JcDb::open(&jp)?;
            let mut gs: Vec<jcdb::Gene> = Vec::new();
            for name in &genes {
                for g in jf.by_name(name)? {
                    let (s, e) = g.span();
                    gs.extend(jf.overlapping(g.chrom.name(), s - flank, e + flank)?);
                }
            }
            for t in sjc::variants::targets(&JcDb::default(), &[], &region, 0)? {
                gs.extend(jf.overlapping(&t.chrom, t.s, t.e)?);
            }
            gs.sort_by(|a, b| a.id.cmp(&b.id));
            gs.dedup_by(|a, b| a.id == b.id);
            let mut db = JcDb { chroms: jf.chroms.clone(), genes: gs, ..Default::default() };
            db.finish();
            let fa = fasta.as_ref().map(|f| jcdb::fasta::Fasta::open(f)).transpose()?;
            let tg = sjc::variants::targets(&db, &genes, &region, flank)?;
            if tg.is_empty() {
                return Err(anyhow!("give --genes and / or --region"));
            }
            let mut w = std::io::BufWriter::new(std::fs::File::create(&out)?);
            let mut pw = paths.as_ref().map(|p| std::fs::File::create(p).map(std::io::BufWriter::new)).transpose()?;
            let n = sjc::variants::run(&fs, &db, fa.as_ref(), &tg, min_depth, min_share, &mut w, pw.as_mut().map(|x| x as &mut dyn std::io::Write))?;
            println!("{} samples, {} sites in {} targets -> {}{}", files.len(), n, tg.len(), out.display(), paths.as_ref().map_or(String::new(), |p| format!(" (+ {})", p.display())));
        }
        Cmd::Alleles { file, chrom, by_cell } => {
            let s = sjc::open(&file)?;
            let a = s.alleles.as_ref().ok_or_else(|| anyhow!("{}: no allele table", file.display()))?;
            let refs = match &chrom {
                Some(c) => {
                    let r = s.refs.iter().position(|r| &r.0 == c).ok_or_else(|| anyhow!("no reference {c}"))? as u32;
                    r..r + 1
                }
                None => 0..s.refs.len() as u32,
            };
            use std::io::Write;
            let mut w = std::io::BufWriter::new(std::io::stdout().lock());
            let line = |x: &sjc::Site| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}", s.refs[x.ref_id as usize].0, x.pos + 1, b"ACGT"[x.refb as usize] as char, x.n[0], x.n[1], x.n[2], x.n[3]);
            if by_cell {
                let (Some(t), Some(m)) = (&s.cell_alleles, &s.bc) else { return Err(anyhow!("{}: no allele counts by cell", file.display())) };
                let names = m.barcodes.strings();
                for (x, _) in refs.flat_map(|r| t.iter_ref(r)) {
                    writeln!(w, "{}\t{}", line(&x.site), &names[x.bc as usize - 1])?;
                }
            } else {
                for (x, _) in refs.flat_map(|r| a.1.iter_ref(r)) {
                    writeln!(w, "{}", line(&x))?;
                }
            }
        }
        Cmd::SnpProbe { bam, fasta, threads, min_q, trim, dump_chrom, dump_out } => {
            let d = dump_chrom.as_deref().zip(dump_out.as_deref());
            println!("{}", hesjc_core::indexer::sjc::snp_probe::probe(&bam, &fasta, threads, min_q, trim, d)?);
        }
        _ => unreachable!("not a command of this group"),
    }
    Ok(())
}
