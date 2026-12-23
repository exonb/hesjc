//! `hesjc anno nmd` and `hesjc anno poison`: labels of the annotation (`hesjc_anno`).
use crate::{read_config, VERSION};
use anyhow::{anyhow, bail, Context, Result};
use clap::Args;
use hesjc_anno::{nmd, poison};
use hesjc_core::batch;
use hesjc_core::proj;
use hesjc_core::settings::Settings;
use std::path::{Path, PathBuf};

#[derive(Args)]
pub(crate) struct NmdArgs {
    /// project file (gtf / fasta or db_dir + species, jcdb_dir, the hesjc: section)
    #[arg(value_name = "CONFIG")]
    config: Option<PathBuf>,
    #[arg(long)]
    gtf: Option<PathBuf>,
    #[arg(long)]
    fasta: Option<PathBuf>,
    /// output folder
    #[arg(short, long)]
    out: PathBuf,
    /// restrict to one chromosome
    #[arg(long = "only-chrom")]
    only_chrom: Option<String>,
    /// take novel exons and junctions from these .sjc files, or folders of them (repeatable). Without it: from the store older
    /// versions of hesjc kept next to the annotation, when there is one
    #[arg(long = "sjc")]
    sjc: Vec<PathBuf>,
    /// annotation only: no novel exons and junctions
    #[arg(long = "no-novel")]
    no_novel: bool,
    /// novel junctions: seen in at least this many samples (a novel exon: both of its junctions)
    #[arg(long = "novel-min-samples", default_value_t = 2)]
    novel_min_samples: u32,
    /// novel junctions: at least this many reads over all samples (a novel exon: both of its junctions)
    #[arg(long = "novel-min-reads", default_value_t = 5)]
    novel_min_reads: u64,
    /// stop codon at least this far upstream of the last exon junction -> NMD
    #[arg(long = "nmd-distance", default_value_t = 50)]
    nmd_distance: i64,
    /// take every transcript 3' end as a real end (default: an end cut short inside a longer exon continues as that exon)
    #[arg(long = "fragment-ends")]
    fragment_ends: bool,
    #[arg(long)]
    threads: Option<usize>,
}

#[derive(Args)]
pub(crate) struct PoisonArgs {
    /// project file (gtf or db_dir + species, groups, the poison: section)
    #[arg(value_name = "CONFIG")]
    config: Option<PathBuf>,
    #[arg(long)]
    gtf: Option<PathBuf>,
    /// junction table (chrom, strand, js_0b, je_0b, one column per sample); default: <out of the project>/algo/lc/junctions.csv.gz
    #[arg(long)]
    junctions: Option<PathBuf>,
    #[arg(long)]
    threads: Option<usize>,
    /// output folder; default: the poison: out, else <out of the project>/anno
    #[arg(short, long)]
    out: Option<PathBuf>,
}

/// The `poison:` section.
pub(crate) static POISON: &[he_template::Field] = &[
    he_template::f("junctions", "algo/lc/junctions.csv.gz", false, "junction table (relative to the folder of this file). Default: <out>/algo/lc/junctions.csv.gz"),
    he_template::f("out", "anno", false, "output folder of hesjc anno poison. Default: <out>/anno"),
];

#[derive(Debug, Clone, Default, he_yml::Yml)]
struct PoisonSection {
    junctions: Option<String>,
    out: Option<String>,
}

#[derive(Debug, Clone, Default, he_yml::Yml)]
struct Own {
    poison: Option<PoisonSection>,
}

pub(crate) fn nmd_cmd(a: NmdArgs) -> Result<()> {
    let NmdArgs { config, gtf, fasta, out, only_chrom, sjc, no_novel, novel_min_samples, novel_min_reads, nmd_distance, fragment_ends, threads: t } = a;
    let inp = read_config(config.as_ref())?;
    let (gtf, fasta) = proj::annotation(inp.as_ref(), gtf, fasta, None);
    let gtf = gtf.ok_or_else(|| anyhow!("nmd: no annotation: give a project file with gtf: (or db_dir: and species:), or --gtf"))?;
    let fasta = fasta.ok_or_else(|| anyhow!("nmd: no genome: give a project file with fasta: (or db_dir: and species:), or --fasta"))?;
    he_par::init(t.or(inp.as_ref().and_then(|x| x.threads)), None);
    // the settings of the search for novel exons: the hesjc: section
    let mut s = Settings::default();
    if let Some(x) = &inp {
        for (k, v) in x.scan_pairs(&Settings::knows)? {
            s.set(&k, &v)?;
        }
    }
    let jcdb_dir = inp.as_ref().and_then(|x| x.jcdb_dir.as_ref().map(PathBuf::from));
    let db = batch::load_jcdb(&gtf, None, jcdb_dir.as_deref(), None, false)?;
    let fa = hesjc_core::indexer::jcdb::fasta::Fasta::open(&fasta)?;
    let only = only_chrom.as_deref().map(hesjc_core::util::fmt::norm_chrom);
    // novel exons and junctions per gene
    let novel = if no_novel {
        None
    } else if !sjc.is_empty() {
        Some(hesjc_core::feat::nsjc::files__merged(&db, &sjc, None, 4, s.read_length, &s.feat)?)
    } else {
        let species = inp.as_ref().and_then(|x| x.species.clone()).unwrap_or_else(|| gtf.file_stem().map(|x| x.to_string_lossy().to_string()).unwrap_or_default());
        hesjc_core::nsjc_store::open(&db, &hesjc_core::nsjc_store::nsjc_dir(&gtf, jcdb_dir.as_deref()), &species)?
    };
    let extra = match novel {
        Some(m) => {
            let (extra, nj, ne) = nmd::novel::merged__extra(&m, &db, &s.feat, novel_min_samples, novel_min_reads);
            eprintln!("nmd: {} samples, {} novel junctions (>= {} samples, >= {} reads) and {} novel exons (both junctions passing) placed in genes", m.samples.len(), nj, novel_min_samples, novel_min_reads, ne);
            extra
        }
        None => Default::default(),
    };
    let fp = nmd::NmdParams { nmd_distance, fragment_ends, ..Default::default() };
    let t0 = std::time::Instant::now();
    let mut rows = nmd::genes__nmd(&db, &extra, &fa, &fp, only.as_deref());
    rows.retain(|(_, r)| r.status != "noncoding");
    if rows.is_empty() {
        bail!("nmd: no coding gene{}", only.as_ref().map_or(String::new(), |c| format!(" on {}", c)));
    }
    eprintln!("nmd: {} coding genes in {:.1}s", rows.len(), t0.elapsed().as_secs_f64());
    println!("{}", nmd::output::write(&out, &db, &rows, nmd_distance)?);
    std::fs::write(out.join("nmd_run.txt"), format!("hesjc anno nmd {}\ngtf: {}\nfasta: {}\n", VERSION, gtf.display(), fasta.display()))?;
    Ok(())
}

pub(crate) fn poison_cmd(a: PoisonArgs) -> Result<()> {
    let PoisonArgs { config, gtf, junctions, threads: t, out } = a;
    let inp = read_config(config.as_ref())?;
    let own: Own = match &config {
        Some(f) => he_yml::yml::from_str(&he_yml::read_text(f)?)?,
        None => Own::default(),
    };
    let sec = own.poison.unwrap_or_default();
    let in_file = |s: &Option<String>| inp.as_ref().and_then(|x| s.as_ref().map(|v| x.path(v)));
    let design = inp.as_ref().map(proj::Design::from_inputs).transpose()?;
    let gtf = proj::annotation(inp.as_ref(), gtf, None, None).0.ok_or_else(|| anyhow!("poison: no annotation: give a project file with gtf: (or db_dir: and species:), or --gtf"))?;
    let junctions = junctions
        .or_else(|| in_file(&sec.junctions))
        .or_else(|| inp.as_ref().map(|x| x.out_dir().join("algo").join("lc").join("junctions.csv.gz")))
        .ok_or_else(|| anyhow!("poison: give a project file or --junctions"))?;
    let out = out.or_else(|| in_file(&sec.out)).or_else(|| inp.as_ref().map(|x| x.out_dir().join("anno"))).ok_or_else(|| anyhow!("poison: give a project file or -o"))?;
    he_par::init(t.or(inp.as_ref().and_then(|x| x.threads)), None);
    let m = poison::input::read_junctions(&junctions, design.as_ref().map(|d| d.samples.as_slice())).with_context(|| format!("read {}", junctions.display()))?;
    if let Some(d) = &design {
        if d.samples != m.samples {
            bail!("poison: the samples of the junction table differ from the design's");
        }
    }
    let only_chrom = inp.as_ref().and_then(|x| x.only_chrom.as_ref().map(|c| hesjc_core::util::fmt::norm_chrom(c)));
    let db = batch::load_jcdb(&gtf, only_chrom.as_deref(), inp.as_ref().and_then(|x| x.jcdb_dir.as_deref()).map(Path::new), None, false)?;
    let cat = poison::detect::annotation__catalogue(&db);
    let measurements = poison::quantify::catalogue__psi(&db, &cat, &m);
    let consequences = vec![Vec::new(); cat.contexts.len()];
    poison::output::write_tables(&out, &db, &cat, &m.samples, &measurements, &consequences, design.as_ref(), None)?;
    std::fs::write(out.join("count_source.txt"), format!("existing junction table: {}; inherits its producer's read policy and filters\n", junctions.display()))?;
    println!("poison: {} annotated NMD-only exons, {} contexts -> {}", cat.exons.len(), cat.contexts.len(), out.display());
    Ok(())
}
