//! `hesjc`: reads (FASTQ, SRA: `align`) or BAM files -> `.sjc` read tables (a few scans at a time, each
//! stored and checked), their upgrades to the current format, metadata and imports (recount3, text counts); the `.jcdb` index
//! of an annotation, and queries on both. A project file (`hesjc x.yml` = `hesjc scan x.yml`) can
//! serve other programs too: hesjc reads its inputs and the `hesjc:` section and skips the rest.
mod args;
mod cmd_align;
mod cmd_anno;
mod cmd_cells;
mod cmd_evidence;
mod cmd_export;
mod cmd_files;
mod cmd_label;
mod cmd_quant;
mod cmd_reads;
mod cmd_sam;
mod cmd_sql;
mod help;

use args::{Cli, Cmd};
use anyhow::Result;
use clap::{CommandFactory, FromArgMatches};
use hesjc_core::feat::nsjc;
use hesjc_core::indexer::jcdb::JcDb;
use hesjc_core::proj::{self, Inputs};
use hesjc_core::settings::Settings;
use std::path::{Path, PathBuf};

mod alloc;

#[global_allocator]
static GLOBAL: alloc::Mi = alloc::Mi;

pub(crate) const VERSION: &str = env!("HESJC_VERSION");

/// `--version`: the build and the .sjc format it writes (`-V`: the build only)
pub(crate) fn long_version() -> &'static str {
    static V: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    V.get_or_init(|| format!("{VERSION}\nsjc format {}", hesjc_core::indexer::sjc::VERSION))
}

pub(crate) fn stem(p: &Path) -> String {
    p.file_stem().map(|x| x.to_string_lossy().to_string()).unwrap_or_else(|| "sample".into())
}

/// `hesjc x.yml` scans the samples of the file.
pub(crate) fn argv() -> Vec<std::ffi::OsString> {
    let mut v: Vec<std::ffi::OsString> = std::env::args_os().collect();
    let is_config = v.get(1).and_then(|a| Path::new(a).extension()).is_some_and(|e| e.eq_ignore_ascii_case("yml") || e.eq_ignore_ascii_case("yaml"));
    if is_config {
        v.insert(1, "scan".into());
    }
    v
}

pub(crate) fn read_config(file: Option<&PathBuf>) -> Result<Option<Inputs>> {
    file.map(|f| proj::read(f)).transpose()
}

/// The settings of a project file: the `hesjc:` section (and the scan keys of an analysis section), the top-level threads / read_length
pub(crate) fn settings_of(inp: Option<&Inputs>) -> Result<Settings> {
    let mut s = Settings::default();
    if let Some(x) = inp {
        if let Some(t) = x.threads {
            s.threads = t.max(1);
        }
        if let Some(r) = x.read_length {
            s.read_length = r;
        }
        for (k, v) in x.scan_pairs(&Settings::knows)? {
            s.set(&k, &v)?;
        }
    }
    Ok(s)
}

fn main() -> Result<()> {
    he_out::lock::raise_open_files();
    hesjc_core::build_info::set_build(env!("HESJC_BUILD").parse().unwrap_or(0));
    hesjc_core::util::table::semicolon_fields(true);
    let args = match help::resolve(argv()) {
        Ok(v) => v,
        Err(family) => {
            print!("{family}");
            return Ok(());
        }
    };
    let cli = Cli::from_arg_matches(&help::dress(Cli::command()).get_matches_from(args))?;
    let _log = |m: &str| eprintln!("{m}");
    match cli.cmd {
        c @ (Cmd::Scan { .. } | Cmd::Pairs { .. } | Cmd::Ssjc { .. } | Cmd::Lscan { .. } | Cmd::Junc { .. } | Cmd::Lregion { .. } | Cmd::Upgrade { .. } | Cmd::Meta { .. } | Cmd::Import { .. } | Cmd::R3Split { .. } | Cmd::R3Sjc { .. } | Cmd::Info { .. }) => cmd_files::run(c)?,
        c @ (Cmd::Jcdb { .. } | Cmd::Annot { .. } | Cmd::Params { .. } | Cmd::Template { .. }) => cmd_anno::run(c)?,
        c @ (Cmd::Strand { .. } | Cmd::AssembleGtf { .. } | Cmd::SjcSame { .. } | Cmd::Gridcheck { .. } | Cmd::Jdepth { .. } | Cmd::Introns { .. } | Cmd::Loci { .. } | Cmd::Gridfill { .. } | Cmd::Jprior { .. } | Cmd::Regions { .. } | Cmd::Check { .. } | Cmd::Genotype { .. } | Cmd::Variants { .. } | Cmd::Alleles { .. } | Cmd::SnpProbe { .. }) => cmd_reads::run(c)?,
        c @ (Cmd::Novel { .. } | Cmd::Sashimi { .. } | Cmd::Evcount { .. } | Cmd::Reach { .. }) => cmd_evidence::run(c)?,
        Cmd::Docs { page } => help::docs_cmd(page.as_deref())?,
        Cmd::Nmd(a) => cmd_label::nmd_cmd(a)?,
        Cmd::Poison(a) => cmd_label::poison_cmd(a)?,
        Cmd::Cov(a) => cmd_quant::cov_cmd(&a)?,
        Cmd::Query(a) => cmd_quant::query_cmd(&a)?,
        Cmd::Export(a) => cmd_export::export_cmd(&a)?,
        Cmd::Sam(c) => cmd_sam::run(c)?,
        Cmd::Align(c) => cmd_align::run(c)?,
        Cmd::Allelecmp { a, b, truth, window, out } => hesjc_core::samlike::allelecmp::allelecmp(&a, &b, truth.as_deref(), window, &out)?,
        Cmd::Bamcmp { sites, a, b, out, threads } => {
            he_par::init(threads, None);
            let t = std::fs::read_to_string(&sites)?;
            let v = t
                .lines()
                .skip(1)
                .filter(|l| !l.trim().is_empty())
                .map(|l| {
                    let f: Vec<&str> = l.split(',').collect();
                    anyhow::ensure!(f.len() >= 4, "{}: chrom,pos,alt,class per line: {l}", sites.display());
                    Ok(hesjc_bam::Site { chrom: f[0].into(), pos: f[1].parse()?, alt: f[2].as_bytes()[0].to_ascii_uppercase(), class: f[3].into() })
                })
                .collect::<Result<Vec<_>>>()?;
            hesjc_bam::cmp::bamcmp(&v, &a, &b, &out)?
        }
        Cmd::Longcmp { a, b, introns, out, threads } => {
            he_par::init(threads, None);
            hesjc_bam::longcmp::longcmp(&a, &b, introns.as_deref(), &out)?
        }
        Cmd::Matediff { a, b, out, threads } => {
            he_par::init(threads, None);
            hesjc_bam::cmp::matediff(&a, &b, &out)?
        }
        Cmd::Sql(a) => cmd_sql::sql_cmd(&a)?,
        Cmd::Serve(a) => cmd_sql::serve_cmd(&a)?,
        Cmd::Count(a) => cmd_quant::count_cmd(&a)?,
        Cmd::CountCells(a) => cmd_cells::count_cells_cmd(&a)?,
        Cmd::CellsCluster(a) => cmd_cells::cluster_cmd(&a)?,
        Cmd::CellsTypes(a) => cmd_cells::types_cmd(&a)?,
        Cmd::CellsDeg(a) => cmd_cells::deg_cmd(&a)?,
        Cmd::CellsPool(a) => cmd_cells::pool_cmd(&a)?,
        Cmd::CellsPanel { name } => cmd_cells::panel_cmd(name.as_deref())?,
        Cmd::QueryLong(a) => cmd_cells::query_long_cmd(&a)?,
        Cmd::CountLong(a) => cmd_cells::count_long_cmd(&a)?,
        Cmd::Deg(a) => cmd_quant::deg_cmd(&a)?,
        Cmd::Decon(a) => cmd_quant::decon_cmd(&a)?,
        Cmd::DeconRef(a) => cmd_quant::decon_ref_cmd(&a)?,
    }
    Ok(())
}

/// Candidate table of `hesjc novel` (CSV; several names in a cell joined by `;`); genes = annotated genes whose span contains the candidate (same strand when known).
pub(crate) fn novel_write(db: &JcDb, m: &nsjc::Merged, cands: &[nsjc::Cand], out: &Path) -> Result<()> {
    use std::io::Write;
    let mut by: std::collections::HashMap<&str, Vec<(i64, i64, u8, &str)>> = std::collections::HashMap::new();
    for g in &db.genes {
        let (s, e) = g.span();
        by.entry(g.chrom.name()).or_default().push((s, e, g.strand, g.name_clean()));
    }
    let names = |v: &std::collections::BTreeSet<u16>| v.iter().map(|&i| m.studies[i as usize].as_str()).collect::<Vec<_>>().join(";");
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(w, "{}", ["chrom", "strand", "start", "end", "len", "same_study", "peak", "peak_stranded", "left_js", "left_best", "left_reads", "left_samples", "left_njx", "right_je", "right_best", "right_reads", "right_samples", "right_njx", "left_studies", "right_studies", "genes", "gene_strand"].join(","))?;
    for c in cands {
        let mut gs: Vec<(i64, &str, u8)> = by
            .get(c.chrom.as_str())
            .map(|v| v.iter().filter(|g| g.0 <= c.start && g.1 >= c.end && (c.strand == b'.' || g.2 == c.strand)).map(|g| (g.1 - g.0, g.3, g.2)).collect())
            .unwrap_or_default();
        gs.sort_unstable();
        let gn = if gs.is_empty() { "NA".to_string() } else { gs.iter().map(|g| g.1).collect::<Vec<_>>().join(";") };
        let gst: std::collections::BTreeSet<char> = gs.iter().map(|g| g.2 as char).collect();
        let gst: String = if gst.is_empty() { "NA".into() } else { gst.into_iter().collect() };
        let (l, r) = (&c.left, &c.right);
        #[rustfmt::skip]
        let row = [
            c.chrom.clone(), (c.strand as char).to_string(), c.start.to_string(), c.end.to_string(), (c.end - c.start).to_string(),
            (c.same_study() as u8).to_string(), (c.peak as u8).to_string(), c.peak_s.map_or("NA".to_string(), |x| (x as u8).to_string()),
            l.other.to_string(), l.best.to_string(), l.reads.to_string(), l.samples.to_string(), l.n_junctions.to_string(),
            r.other.to_string(), r.best.to_string(), r.reads.to_string(), r.samples.to_string(), r.n_junctions.to_string(),
            names(&l.studies), names(&r.studies), gn, gst,
        ];
        writeln!(w, "{}", row.join(","))?;
    }
    w.flush()?;
    Ok(())
}
