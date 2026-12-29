//! Commands on cells: gene counts of `.ssjc` and `.lsjc` files; clusters, cell types and differential expression of count matrices
//! (`hesjc_cells`).
use crate::*;
use anyhow::{anyhow, bail, ensure, Context, Result};
use clap::Args;
use hesjc_cells::{atlas, prep, AssignOpts, Batch, ClusterOpts, ClusterOut, Counts, DegOpts, LabelTable, Labels, Markers};
use hesjc_core::genecount::{calling, cells};
use hesjc_core::indexer::sjc::{self, LibType, Ssjc};

#[derive(Args)]
pub(crate) struct CountCellsArgs {
    /// .ssjc files (`hesjc scan cells`)
    #[arg(required = true)]
    files: Vec<PathBuf>,
    #[arg(long)]
    jcdb: PathBuf,
    /// output folder: <sample>.h5, a 10x matrix (as filtered_feature_bc_matrix.h5)
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// keep every barcode (default: the barcodes of cells, called as Cell Ranger's and STARsolo's EmptyDrops_CR does; a scan with a
    /// barcode list keeps the list)
    #[arg(long)]
    raw: bool,
    /// about how many cells there are, for the calling
    #[arg(long, default_value_t = calling::EXPECT)]
    expect_cells: usize,
    /// leave out the molecules that lie in introns only (default: they count for the gene, as in Cell Ranger 7 and later)
    #[arg(long = "exons-only")]
    exons_only: bool,
    /// fr-unstranded / fr-firststrand / fr-secondstrand (default: from the file's strand counts)
    #[arg(long = "lib-type")]
    lib_type: Option<String>,
    /// genome name stored in the matrix
    #[arg(long, default_value = "")]
    genome: String,
    #[arg(long)]
    threads: Option<usize>,
}

pub(crate) fn count_cells_cmd(a: &CountCellsArgs) -> Result<()> {
    he_par::init(a.threads, None);
    std::fs::create_dir_all(&a.out)?;
    let lib = a.lib_type.as_deref().map(|l| LibType::parse(l).ok_or_else(|| anyhow!("unknown --lib-type {l}"))).transpose()?;
    let db = JcDb::load(&a.jcdb)?.1;
    for f in &a.files {
        let s = Ssjc::of(sjc::open(f)?, f)?;
        let lib = lib.unwrap_or_else(|| cells::lib_of(&db, &s.0));
        let (m, t) = cells::ssjc__matrix(&db, &s, lib, !a.exons_only);
        let n = cells::totals(&m);
        // a list given to the scan names the cells already: nothing was read off it
        let keep: Vec<usize> = if a.raw || s.meta().n_off_list > 0 { (0..n.len()).collect() } else { calling::call(&m, a.expect_cells) };
        let x = cells::columns(&m, &keep);
        let path = a.out.join(format!("{}.h5", s.0.sample));
        he_h5::tenx::write(&path, &x, &a.genome)?;
        let mut u: Vec<f64> = keep.iter().map(|&b| n[b]).collect();
        u.sort_unstable_by(f64::total_cmp);
        let unit = if s.0.molecules() { "molecules" } else { "reads" };
        println!("{}: {} of {} barcodes, median {} {unit}; {unit} on a gene {}, on several {}, on none {} ({}) -> {}", s.0.sample, keep.len(), n.len(), u.get(u.len() / 2).unwrap_or(&0.0), t.assigned, t.ambiguous, t.no_feature, lib.name(), path.display());
    }
    Ok(())
}

#[derive(Args)]
pub(crate) struct CellsPoolArgs {
    /// .ssjc files (`hesjc scan cells`)
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// the pools: a table with the columns barcode, sample, pool (barcode, pool for one file); cells it lacks are left out
    #[arg(long)]
    pools: PathBuf,
    /// output folder: <sample>_<pool>.sjc, the reads of a pool's cells as one bulk sample
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    #[arg(long)]
    threads: Option<usize>,
}

pub(crate) fn pool_cmd(a: &CellsPoolArgs) -> Result<()> {
    he_par::init(a.threads, None);
    std::fs::create_dir_all(&a.out)?;
    let cm = sjc::CellMap::read(&a.pools)?;
    for f in &a.files {
        let s = Ssjc::of(sjc::open(f)?, f)?;
        let (names, group_of, miss) = cm.groups_for(&s);
        let parts = s.select_groups(&group_of, &names);
        for p in &parts {
            p.write(&a.out.join(format!("{}.sjc", p.sample)))?;
        }
        println!("{}: {} pools, {} rows of the table match no barcode -> {}", s.0.sample, parts.len(), miss, a.out.display());
    }
    Ok(())
}

#[derive(Args)]
pub(crate) struct CountLongArgs {
    /// .lsjc files (`hesjc scan long`)
    #[arg(required = true)]
    files: Vec<PathBuf>,
    #[arg(long)]
    jcdb: PathBuf,
    /// output folder: genes.csv and transcripts.csv; for files with barcodes <sample>.genes.h5 and <sample>.transcripts.h5
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// strand of the unspliced reads against the gene: unstranded / forward / reverse
    #[arg(long, default_value = "unstranded")]
    strand: String,
    /// reads for an intron chain the annotation lacks to be counted as a transcript
    #[arg(long = "min-novel", default_value_t = 3.0)]
    min_novel: f64,
    /// write those chains as transcripts to this GTF, with the ends most of their reads have
    #[arg(long)]
    gtf: Option<PathBuf>,
    #[arg(long)]
    threads: Option<usize>,
}

pub(crate) fn count_long_cmd(a: &CountLongArgs) -> Result<()> {
    use hesjc_lr::{analyse, annot::Annot, assign::AssignOpts, cells::matrices, count, reads::Reads, vgtf, Params};
    he_par::init(a.threads, None);
    ensure!(["unstranded", "forward", "reverse"].contains(&a.strand.as_str()), "--strand: unstranded, forward or reverse");
    std::fs::create_dir_all(&a.out)?;
    let an = Annot::from_jcdb(&JcDb::load(&a.jcdb)?.1);
    let o = count::CountOpts { strand: a.strand.clone(), ..Default::default() };
    let p = Params { assign: AssignOpts { min_novel: a.min_novel, ..Default::default() }, ..Default::default() };
    let (mut names, mut genes, mut txs) = (Vec::new(), Vec::new(), Vec::new());
    let (mut kept, mut cell_kept) = (Vec::new(), Vec::new());
    for f in &a.files {
        let l = Reads::read(f)?;
        let (fl, asg) = analyse(&l, &an, &p);
        print!("{}{}", fl.report.text(&l.sample), asg.text(&l.sample));
        if l.bc.is_some() {
            let (g, t) = matrices(&l, &an, &fl, &asg, &o)?;
            for (m, kind) in [(&g, "genes"), (&t, "transcripts")] {
                let path = a.out.join(format!("{}.{kind}.h5", l.sample));
                he_h5::tenx::write(&path, m, "")?;
                println!("[{}] {} barcodes x {} {kind}, {:.0} counted -> {}", l.sample, m.barcodes.len(), m.feature_id.len(), m.data.iter().sum::<f64>(), path.display());
            }
        } else {
            let g = count::gene_counts(&l, &an, &o);
            print!("{}", g.text(&l.sample));
            names.push(l.sample.clone());
            genes.push(g);
            txs.push(asg);
            if a.gtf.is_some() {
                kept.push(fl.chains);
            }
            continue;
        }
        if a.gtf.is_some() {
            cell_kept.push((fl.chains, asg));
        }
    }
    if !names.is_empty() {
        std::fs::write(a.out.join("genes.csv"), count::gene_matrix(&an, &names, &genes))?;
        std::fs::write(a.out.join("transcripts.csv"), count::tx_matrix(&an, &names, &txs))?;
        println!("{} samples -> {}", names.len(), a.out.display());
    }
    if let Some(p) = &a.gtf {
        cell_kept.extend(kept.into_iter().zip(txs));
        let mut w = std::io::BufWriter::new(std::fs::File::create(p)?);
        let n = vgtf::write_novel(&an, &cell_kept, &mut w)?;
        std::io::Write::flush(&mut w)?;
        println!("{n} novel transcripts -> {}", p.display());
    }
    Ok(())
}

#[derive(Args)]
pub(crate) struct QueryLongArgs {
    #[arg(required = true)]
    files: Vec<PathBuf>,
    #[arg(long)]
    jcdb: PathBuf,
    /// genes, id or name, `,` separated
    #[arg(long, value_delimiter = ',')]
    genes: Vec<String>,
    /// transcripts, `,` separated: as their genes, with only these in <out>.transcripts.csv
    #[arg(long, value_delimiter = ',')]
    tx: Vec<String>,
    /// two exons, chrom:start-end,chrom:start-end (0-based half-open): the reads with both, one or none of them; repeat for several pairs.
    /// For --genes and --tx every pair of exons that varies is tested
    #[arg(long)]
    exons: Vec<String>,
    /// a read that stops at most this many bases short of the end of a transcript has reached it; the end is the annotated one, or
    /// where at least 40% of the reads with all its introns stop
    #[arg(long = "end-tol", default_value_t = 50)]
    end_tol: i64,
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    #[arg(long)]
    threads: Option<usize>,
}

pub(crate) fn query_long_cmd(a: &QueryLongArgs) -> Result<()> {
    use hesjc_lr::{annot::Annot, filter, reads::Reads, support};
    he_par::init(a.threads, None);
    ensure!(!(a.genes.is_empty() && a.tx.is_empty() && a.exons.is_empty()), "query long: --genes, --tx or --exons");
    let an = Annot::from_jcdb(&JcDb::load(&a.jcdb)?.1);
    // ids with or without their version
    let same = |x: &str, id: &str| x.eq_ignore_ascii_case(id) || id.rsplit_once('.').is_some_and(|(b, _)| x.eq_ignore_ascii_case(b));
    let mut genes = Vec::new();
    for x in &a.genes {
        let n = genes.len();
        genes.extend((0..an.genes.len() as u32).filter(|&g| { let g = &an.genes[g as usize]; same(x, &g.id) || x.eq_ignore_ascii_case(&g.name) }));
        ensure!(genes.len() > n, "no gene {x} in {}", a.jcdb.display());
    }
    for x in &a.tx {
        let g = an.genes.iter().position(|g| g.units.iter().any(|u| u.tx.iter().any(|t| same(x, t)))).with_context(|| format!("no transcript {x} in {}", a.jcdb.display()))?;
        genes.push(g as u32);
    }
    genes.sort_unstable();
    genes.dedup();
    let exon = |x: &str| -> Result<(u32, (i64, i64))> {
        let (c, s, e) = x.trim().rsplit_once(':').and_then(|(c, r)| r.split_once('-').map(|(s, e)| (c, s, e))).with_context(|| format!("--exons {x}: chrom:start-end"))?;
        Ok((an.cid_of(c).with_context(|| format!("--exons {x}: no chromosome {c}"))?, (s.parse()?, e.parse()?)))
    };
    let asked: Vec<(u32, (i64, i64), (i64, i64))> = a
        .exons
        .iter()
        .map(|x| {
            let (p, q) = x.split_once(',').with_context(|| format!("--exons {x}: two exons, `,` between them"))?;
            let ((c, p), (d, q)) = (exon(p)?, exon(q)?);
            ensure!(c == d, "--exons {x}: on two chromosomes");
            Ok((c, p, q))
        })
        .collect::<Result<_>>()?;
    let o = support::SupportOpts { end_tol: a.end_tol, ..Default::default() };
    let (mut tx, mut rd, mut pr) = (support::TX_HEAD.to_string(), support::READ_HEAD.to_string(), support::PAIR_HEAD.to_string());
    for f in &a.files {
        let l = Reads::read(f)?;
        let k = filter::filter(&l, &an, &Default::default());
        let mut v = Vec::new();
        for (&g, c) in genes.iter().zip(support::of_genes(&k, &an, &genes)) {
            let g = &an.genes[g as usize];
            let of_a_gene = a.genes.iter().any(|x| same(x, &g.id) || x.eq_ignore_ascii_case(&g.name));
            tx += &support::tx_rows(&l.sample, g, &c, |t, n| (of_a_gene && n > 0) || a.tx.iter().any(|x| same(x, t)), &o);
            rd += &support::read_rows(&l.sample, &an, g, &c, &o);
            v.extend(support::pairs(&c, g.strand == b'-', &o).into_iter().map(|p| (g.name.clone(), an.chroms[g.cid as usize].clone(), p)));
        }
        for &(cid, p, q) in &asked {
            let c: Vec<_> = k.chains.iter().filter(|c| c.cid == cid).collect();
            v.push((String::new(), an.chroms[cid as usize].clone(), support::pair(&c, p, q)));
        }
        pr += &support::pair_rows(&l.sample, &v);
    }
    let out = out_prefix(&a.out)?;
    let put = |kind: &str, s: &str| -> Result<()> {
        let p = format!("{out}.{kind}.csv");
        std::fs::write(&p, s)?;
        println!("{p}: {} rows", s.lines().count() - 1);
        Ok(())
    };
    if !genes.is_empty() {
        put("transcripts", &tx)?;
        put("reads", &rd)?;
    }
    put("pairs", &pr)
}

// ---------- matrices

/// The cells to work on
#[derive(Args)]
pub(crate) struct Input {
    /// [NAME=]PATH, one for each sample: a 10x .h5, an .h5ad with raw counts, a folder (or prefix) with matrix.mtx, features.tsv and
    /// barcodes.tsv, or a .ssjc (with --jcdb). NAME: the sample (default: the file name)
    #[arg(required = true, value_name = "[NAME=]PATH")]
    samples: Vec<String>,
    /// annotation index, for .ssjc files
    #[arg(long)]
    jcdb: Option<PathBuf>,
    /// the cells to keep, one NAME:BARCODE a line
    #[arg(long)]
    cells: Option<PathBuf>,
    #[arg(long)]
    threads: Option<usize>,
}

fn log(m: &str) {
    eprintln!("{m}");
}

/// The samples as one matrix; `keep`: these cells only.
fn load(a: &Input, keep: Option<std::collections::HashSet<String>>) -> Result<Counts> {
    he_par::init(a.threads, None);
    let keep = match (&a.cells, keep) {
        (Some(p), None) => Some(hesjc_cells::input::read_cells(p)?),
        (Some(p), Some(k)) => Some(hesjc_cells::input::read_cells(p)?.intersection(&k).cloned().collect()),
        (None, k) => k,
    };
    let mut db: Option<JcDb> = None;
    let mut v = Vec::new();
    for x in &a.samples {
        let (name, path) = match x.split_once('=') {
            Some((n, p)) => (n.to_string(), p),
            None => (stem(Path::new(x.trim_end_matches(['/', '\\', '.', '_']))), x.as_str()),
        };
        ensure!(!v.iter().any(|(n, _)| *n == name), "two samples named {name}: name them, NAME=PATH");
        let m = if path.ends_with(".ssjc") {
            if db.is_none() {
                db = Some(JcDb::load(a.jcdb.as_ref().context("a .ssjc needs --jcdb")?)?.1);
            }
            let (db, s) = (db.as_ref().unwrap(), Ssjc::of(sjc::open(Path::new(path))?, Path::new(path))?);
            let m = cells::ssjc__matrix(db, &s, cells::lib_of(db, &s.0), true).0;
            if s.meta().n_off_list > 0 { m } else { cells::columns(&m, &calling::call(&m, calling::EXPECT)) }
        } else {
            hesjc_cells::input::read(&name, path)?
        };
        v.push((name, m));
    }
    let c = Counts::of(v, keep.as_ref());
    ensure!(c.n_cells() > 0, "no cells{}", if keep.is_some() { ": does the list name them NAME:BARCODE?" } else { "" });
    log(&format!("{} cells, {} genes, {} samples", c.n_cells(), c.n_genes(), c.samples.len()));
    Ok(c)
}

fn out_prefix(out: &Path) -> Result<String> {
    if let Some(d) = out.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d)?;
    }
    Ok(out.to_string_lossy().into_owned())
}

// ---------- cell types

#[derive(Args)]
pub(crate) struct TypeOpts {
    /// below this probability a cell is `unassigned`
    #[arg(long = "min-prob", default_value_t = 0.5)]
    min_prob: f64,
    /// markers: the least log over-expression of a marker in its type
    #[arg(long = "min-delta", default_value_t = 2.0)]
    min_delta: f64,
    /// markers: every cell is one of the types (default: a cell without the markers of any is `Other`)
    #[arg(long = "no-other")]
    no_other: bool,
    /// atlas: the condition of the reference (default: `normal`, or the only one)
    #[arg(long = "ref-cond")]
    ref_cond: Option<String>,
}

/// Types from `src`: an atlas (.hdref), a table of an earlier run (.csv, .tsv), else markers (a panel or a YAML file). Writes their tables
/// under `out`.
fn types_of(c: &Counts, src: &str, o: &TypeOpts, out: &str) -> Result<(Labels, Option<Markers>)> {
    let p = Path::new(src);
    match p.extension().and_then(|x| x.to_str()) {
        Some("hdref") => {
            let r = he_decon::refbin::RefBin::read(p)?;
            let f = r.reference(o.ref_cond.as_deref(), &[])?;
            let pr = atlas::Profiles { gene_id: f.gene_id, symbol: f.symbol, types: f.types.into_iter().zip(f.samples).map(|(t, mut s)| (t, s.remove(0))).collect() };
            let ao = atlas::AtlasOpts { min_prob: o.min_prob, ..Default::default() };
            let k = atlas::calls(c, &pr, &ao)?;
            let mut l = atlas::labels(&pr, &k, &ao);
            log(&format!("types from the atlas {}: {}", r.name, hesjc_cells::assign::tally(&l.name)));
            let t: LabelTable = atlas::write(c, &pr, &k, &l, out)?;
            l.tables.push(t);
            Ok((l, None))
        }
        Some("csv" | "tsv") => Ok((hesjc_cells::labels::read(p, &c.cells)?, None)),
        _ => {
            let m = hesjc_cells::markers::load(src)?;
            let ao = AssignOpts { min_prob: o.min_prob, min_delta: o.min_delta, other: !o.no_other, ..Default::default() };
            let a = hesjc_cells::assign(c, &m, &ao, &log)?;
            let t = hesjc_cells::write_assign(out, c, &a)?;
            let l = hesjc_cells::assign::labels(&a, &m, t);
            log(&format!("types from markers: {}", hesjc_cells::assign::tally(&l.name)));
            Ok((l, Some(m)))
        }
    }
}

#[derive(Args)]
pub(crate) struct TypesArgs {
    #[command(flatten)]
    input: Input,
    /// a built-in marker panel (`hesjc cells panel`), a marker file (.yml) or an atlas (.hdref, from `hesjc decon ref`)
    #[arg(long)]
    types: String,
    #[command(flatten)]
    opts: TypeOpts,
    /// output prefix: <out>.posterior.csv (markers) or <out>.atlas.csv
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
}

pub(crate) fn types_cmd(a: &TypesArgs) -> Result<()> {
    let c = load(&a.input, None)?;
    let (l, _) = types_of(&c, &a.types, &a.opts, &out_prefix(&a.out)?)?;
    l.tables.iter().for_each(|t| println!("{}", t.path.display()));
    Ok(())
}

// ---------- clusters

#[derive(Args)]
pub(crate) struct ClusterArgs {
    #[command(flatten)]
    input: Input,
    /// output prefix: <out>.cells.csv (cluster, layouts, type), <out>.clusters.csv, <out>.markers.csv
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
    /// cell types too, from a built-in marker panel, a marker file (.yml), an atlas (.hdref), or a table cell,type (.csv)
    #[arg(long)]
    types: Option<String>,
    #[command(flatten)]
    opts: TypeOpts,
    /// <out>.html: one page with the layouts, genes, compositions and tables
    #[arg(long)]
    html: bool,
    /// the viewer: <out>.view.json.gz, <out>.expr.bin (every gene) and viewer.html, which opens a folder of such data sets
    #[arg(long)]
    view: bool,
    /// title of the page (default: the name of the output)
    #[arg(long)]
    title: Option<String>,
    /// NAME=GROUP: the group of a sample, to colour and compare by; repeat for each sample
    #[arg(long = "group")]
    groups: Vec<String>,
    /// larger: more, smaller clusters
    #[arg(long, default_value_t = 0.6)]
    resolution: f64,
    /// variable genes
    #[arg(long = "hvg", default_value_t = 3000)]
    n_hvg: usize,
    /// principal components
    #[arg(long = "pcs", default_value_t = 30)]
    n_pcs: usize,
    /// neighbours of a cell
    #[arg(short = 'k', long, default_value_t = 14)]
    neighbors: usize,
    /// centre every gene within each sample first: takes out differences between samples
    #[arg(long = "center-samples")]
    center: bool,
    /// cells with fewer genes are left out
    #[arg(long = "min-genes", default_value_t = 200)]
    min_genes: usize,
    /// genes seen in fewer cells are left out
    #[arg(long = "min-cells", default_value_t = 3)]
    min_cells: usize,
    /// layouts, the first is shown first: umap, umap-compact, tsne, fa2, pca
    #[arg(long, value_delimiter = ',', default_value = "umap,umap-compact,tsne,fa2,pca")]
    layouts: Vec<String>,
    /// take clusters and layouts from an earlier <out>.cells.csv of the same cells
    #[arg(long)]
    reuse: Option<PathBuf>,
    /// also the neighbour graph and the principal components (<out>.graph.csv, <out>.pcs.csv)
    #[arg(long)]
    graph: bool,
    #[arg(long, default_value_t = 0)]
    seed: u64,
}

pub(crate) fn cluster_cmd(a: &ClusterArgs) -> Result<()> {
    let groups: Vec<(String, String)> = a.groups.iter().map(|g| g.split_once('=').map(|(n, g)| (n.into(), g.into())).with_context(|| format!("--group NAME=GROUP: {g}"))).collect::<Result<_>>()?;
    let c = load(&a.input, None)?;
    if let Some((n, _)) = groups.iter().find(|g| !c.samples.contains(&g.0)) {
        bail!("--group {n}: no such sample ({})", c.samples.join(", "));
    }
    let c = prep::floor(c, a.min_genes, &log);
    let out = out_prefix(&a.out)?;
    let (l, markers) = match &a.types {
        Some(t) => types_of(&c, t, &a.opts, &out).map(|(l, m)| (Some(l), m))?,
        None => (None, None),
    };
    let o = ClusterOpts {
        n_hvg: a.n_hvg,
        n_pcs: a.n_pcs,
        k: a.neighbors,
        resolution: a.resolution,
        batch: if a.center { Batch::Center } else { Batch::None },
        min_cells: a.min_cells,
        min_genes: a.min_genes,
        seed: a.seed,
        layouts: a.layouts.clone(),
        reuse: a.reuse.clone(),
        ..Default::default()
    };
    let k = hesjc_cells::cluster(c, &o, &log)?;
    let title = a.title.clone().or_else(|| a.out.file_name().map(|n| n.to_string_lossy().into_owned()));
    hesjc_cells::write_cluster(&out, &k, l.as_ref(), &ClusterOut { markers, groups, html: a.html, view: a.view, title, graph: a.graph, ..Default::default() })?;
    println!("{} cells in {} clusters -> {out}.cells.csv{}", k.cluster.len(), k.size.len(), if a.html { format!(", {out}.html") } else { String::new() });
    Ok(())
}

// ---------- differential expression

#[derive(Args)]
pub(crate) struct CellsDegArgs {
    #[command(flatten)]
    input: Input,
    /// table of the cells and their types: cell (NAME:BARCODE), type; the output of `cells types` or `cells cluster` works
    #[arg(long = "types")]
    calls: PathBuf,
    /// table of the samples: sample, dataset, group, stratum
    #[arg(long)]
    design: PathBuf,
    /// the control group; every other group is a case
    #[arg(long)]
    ctrl: String,
    /// these types only, comma separated (default: all)
    #[arg(long, value_delimiter = ',')]
    only: Vec<String>,
    /// a sample counts for a type with this many cells of it or more
    #[arg(long = "min-cells", default_value_t = 20)]
    min_cells: usize,
    /// a gene is tested with this many counts or more in all samples of a test
    #[arg(long = "min-count", default_value_t = 10.0)]
    min_count: f64,
    /// one model over the data sets too (each needs replicates)
    #[arg(long)]
    model: bool,
    /// output folder
    #[arg(short = 'o', long = "out")]
    out: PathBuf,
}

pub(crate) fn deg_cmd(a: &CellsDegArgs) -> Result<()> {
    let calls = hesjc_cells::deg::read_calls(&a.calls)?;
    let sheet = hesjc_cells::deg::read_sheet(&a.design)?;
    let c = load(&a.input, Some(calls.keys().cloned().collect()))?;
    let o = DegOpts { ctrl: a.ctrl.clone(), types: a.only.clone(), min_cells: a.min_cells, min_count: a.min_count, model: a.model };
    let r = hesjc_cells::deg(&c, &calls, &sheet, &o, &log)?;
    hesjc_cells::write_deg(&a.out, &r)?;
    println!("{} cell types -> {}", r.types.len(), a.out.display());
    Ok(())
}

pub(crate) fn panel_cmd(name: Option<&str>) -> Result<()> {
    match name {
        None => hesjc_cells::markers::builtin().iter().for_each(|n| println!("{n}")),
        Some(n) => print!("{}", hesjc_cells::markers::text(n).with_context(|| format!("no panel {n}: {}", hesjc_cells::markers::builtin().join(", ")))?),
    }
    Ok(())
}
