//! Novel exons and the read views (sashimi, evidence counts, reach).
use anyhow::{anyhow, bail, Result};
use hesjc_core::batch::{self};
use hesjc_core::feat::nsjc;
use hesjc_core::proj::{self, Overrides};
use crate::args::Cmd;
#[allow(unused_imports)]
use crate::*;

pub fn run(cmd: Cmd) -> Result<()> {
    #[allow(unused_variables)]
    let log = |m: &str| eprintln!("{m}");
    match cmd {
        Cmd::Novel { files, jcdb, out, study, set, at_once, threads } => {
            he_par::init(threads, None);
            let mut s = Settings::default();
            s.set_all(&set)?;
            let t = std::time::Instant::now();
            let db = JcDb::load(&jcdb)?.1;
            let m = nsjc::files__merged(&db, &files, study.as_deref(), at_once, s.read_length, &s.feat)?;
            let cands = nsjc::merged__candidates(&m, &db, &s.feat);
            novel_write(&db, &m, &cands, &out)?;
            eprintln!("novel: {} candidates, {} with a coverage peak; {} samples, {} studies, {:.1}s -> {}", cands.len(), cands.iter().filter(|c| c.peak).count(), m.samples.len(), m.studies.len(), t.elapsed().as_secs_f64(), out.display());
        }
        Cmd::Sashimi { config, sjc_dir, groups, cells, types, only, regions, bins, out, jcdb, genes, flank, threads } => {
            use hesjc_core::{feat::sashimi, indexer::sjc};
            #[derive(Default, he_yml::Yml)]
            struct Own {
                sashimi: Option<sashimi::SashimiSection>,
            }
            let inp = config.as_ref().map(|f| proj::read(f)).transpose()?;
            let own: Own = match &config {
                Some(f) => he_yml::yml::from_str(&he_yml::read_text(f)?)?,
                None => Own::default(),
            };
            let sec = own.sashimi.unwrap_or_default();
            let in_file = |s: &Option<String>| inp.as_ref().and_then(|x| s.as_ref().map(|v| x.path(v)));
            let regions = if genes.is_some() { None } else { Some(regions.or_else(|| in_file(&sec.regions)).ok_or_else(|| anyhow!("sashimi: set sashimi: regions: in the project file, or give --regions or --genes"))?) };
            let bins = bins.or(sec.bins).unwrap_or(if genes.is_some() { 1000 } else { 160 });
            let out = out.or_else(|| in_file(&sec.out)).or_else(|| inp.as_ref().map(|x| x.out_dir().join("misc").join("sashimi"))).ok_or_else(|| anyhow!("sashimi: give a project file or -o"))?;
            let sjc_dir = match sjc_dir.or_else(|| in_file(&sec.sjc_dir)) {
                Some(d) => d,
                None if !cells.is_empty() => PathBuf::new(),
                None if inp.is_some() => {
                    let x = inp.as_ref().unwrap();
                    proj::resolve(Some(x), &x.samples(), &Overrides::default(), true)?.sjc_dir()
                }
                None => bail!("sashimi: give a project file, --sjc-dir or --cells"),
            };
            if let Some(t) = threads.or(inp.as_ref().and_then(|x| x.threads)) {
                he_par::init(Some(t.max(1)), None);
            }
            let g: Vec<(String, String)> = match (&groups, &inp) {
                (Some(f), _) => std::fs::read_to_string(f)?.lines().filter_map(|l| l.split_once('\t').map(|(a, b)| (a.trim().to_string(), b.trim().to_string()))).collect(),
                (None, Some(x)) => x.sample_groups(),
                (None, None) if !cells.is_empty() => Vec::new(),
                (None, None) => bail!("sashimi: give a project file or --groups"),
            };
            #[derive(he_rec::Rec, Default)]
            struct Win {
                region_0b: String,
                left_junctions_0b: String,
                right_junctions_0b: String,
            }
            let db = jcdb.as_ref().map(|j| hesjc_core::indexer::jcdb::JcDb::load(j).map(|x| x.1)).transpose()?;
            let regs: Vec<sashimi::Region> = match (&regions, &genes) {
                (Some(f), _) => {
                    let rows: Vec<Win> = hesjc_core::util::table::read_path(f, hesjc_core::util::table::Format::Csv)?;
                    rows.iter().filter_map(|r| sashimi::novel_window(&r.region_0b, &r.left_junctions_0b, &r.right_junctions_0b)).collect()
                }
                (None, Some(names)) => {
                    let db = db.as_ref().ok_or_else(|| anyhow!("sashimi: --genes needs --jcdb"))?;
                    let regs = sashimi::gene_regions(db, &names.split(',').map(|x| x.trim()).filter(|x| !x.is_empty()).collect::<Vec<_>>(), flank);
                    if regs.is_empty() {
                        bail!("sashimi: none of the genes {names} in the annotation");
                    }
                    regs
                }
                (None, None) => unreachable!(),
            };
            let t = std::time::Instant::now();
            let views = sashimi::views(&regs, bins, db.as_ref().filter(|_| genes.is_some()));
            let tracks = match &types {
                Some(t) => {
                    let rows = hesjc_cells::deg::read_calls(t)?.into_iter().map(|(c, g)| match c.rsplit_once(':') {
                        Some((n, b)) => (n.to_string(), b.to_string(), g),
                        None => (String::new(), c, g),
                    });
                    let map = sjc::CellMap { rows: rows.collect() };
                    let files = cells
                        .iter()
                        .map(|x| {
                            let (name, p) = x.split_once('=').map_or_else(|| (stem(Path::new(x)), x.as_str()), |(n, p)| (n.to_string(), p));
                            let mut s = sjc::open(Path::new(p))?;
                            s.sample = name;
                            sjc::Ssjc::of(s, Path::new(p))
                        })
                        .collect::<Result<Vec<_>>>()?;
                    sashimi::cell_tracks(&files, &map, &only, &views)?
                }
                None => sashimi::sample_tracks(&sjc_dir, &g, &views)?,
            };
            sashimi::regions__sashimi(&tracks, &regs, &views, db.as_ref(), &out)?;
            if let (Some(db), Some(j)) = (&db, &jcdb) {
                let n = sashimi::regions__tx(db, &regs, &out)?;
                eprintln!("sashimi: {n} annotated transcripts in the regions ({})", j.display());
            }
            eprintln!("sashimi: {} regions x {} groups in {:.1}s", regs.len(), tracks.len(), t.elapsed().as_secs_f64());
        }
        Cmd::Evcount { events, sjc_dir, groups, junc, test, junctions, out, threads } => {
            use hesjc_core::feat::evcount as ec;
            if let Some(t) = threads {
                he_par::init(Some(t.max(1)), None);
            }
            let t = std::time::Instant::now();
            let evs = ec::read_events(&events)?;
            let wanted: std::collections::HashSet<_> = evs.iter().filter_map(|e| e.sides.as_ref()).flat_map(|s| s.iter().flatten().cloned()).collect();
            let mut libs = Vec::new();
            match (&sjc_dir, &groups) {
                (Some(d), Some(g)) => {
                    let g: Vec<(String, String)> = std::fs::read_to_string(g)?.lines().filter_map(|l| l.split_once('\t').map(|(a, b)| (a.trim().to_string(), b.trim().to_string()))).collect();
                    libs.extend(ec::sjc_counts(d, &g, &wanted)?);
                }
                (None, None) => {}
                _ => bail!("evcount: --sjc-dir and --groups go together"),
            }
            for x in &junc {
                let (name, f) = x.split_once('=').ok_or_else(|| anyhow!("evcount: --junc NAME=FILE, got {x}"))?;
                libs.push((name.to_string(), ec::table_counts(std::path::Path::new(f), &wanted)?));
            }
            if libs.is_empty() {
                bail!("evcount: no library (--sjc-dir with --groups, or --junc)");
            }
            let at = |n: &str| libs.iter().position(|l| l.0 == n).ok_or_else(|| anyhow!("evcount: no library {n}"));
            let tests: Vec<(usize, usize)> = test.iter().map(|x| -> Result<(usize, usize)> {
                let (a, b) = x.split_once(':').ok_or_else(|| anyhow!("evcount: --test A:B, got {x}"))?;
                Ok((at(a)?, at(b)?))
            }).collect::<Result<_>>()?;
            ec::write(&out, &evs, &libs, &tests, junctions)?;
            eprintln!("evcount: {} events x {} libraries, {} tests in {:.1}s", evs.len(), libs.len(), tests.len(), t.elapsed().as_secs_f64());
        }
        Cmd::Reach { config, dir, threads } => {
            #[derive(Default, he_yml::Yml)]
            struct Own {
                sc: Option<hesjc_core::sc::ScSection>,
            }
            let inp = proj::read(&config)?;
            let own: Own = he_yml::yml::from_str(&he_yml::read_text(&config)?)?;
            let sc = own.sc.unwrap_or_default();
            let design = proj::Design::from_inputs(&inp)?;
            let r = proj::resolve(Some(&inp), &design.samples, &Overrides::default(), true)?;
            let out = dir.unwrap_or_else(|| inp.out_dir());
            let ssjc_dir = sc.ssjc_dir.as_ref().map(|d| inp.path(d)).unwrap_or_else(|| r.sjc_dir());
            let cm = hesjc_core::sc::cells(&inp, &sc)?;
            let gtf = r.gtf.clone().ok_or_else(|| anyhow!("reach: no annotation in the project file"))?;
            let threads = threads.or(inp.threads).unwrap_or(4).max(1);
            he_par::init(Some(threads), None);
            let db = batch::load_jcdb(&gtf, r.only_chrom.as_deref(), r.jcdb_dir.as_deref(), r.cache_dir().as_deref(), false)?;
            let build = format!("hesjc {}", crate::VERSION);
            let rv = hesjc_core::sc::reach(&db, &design, &cm, &ssjc_dir, &out, threads, &build, &|m| eprintln!("{m}"))?;
            println!("3' reach {} bases", rv);
        }
        _ => unreachable!("not a command of this group"),
    }
    Ok(())
}
