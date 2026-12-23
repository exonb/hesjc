//! The shared part of a project file: samples, groups and contrasts (the design, with the multi-group model), BAM files, annotation,
//! cache and `.sjc` folders. One project file serves hesjc and other programs; each program reads the part it knows and skips
//! the rest. This module reads the shared top-level keys ([`COMMON`] lists them for every program's template), builds the [`Design`]
//! and resolves the inputs (with the command line's overrides) into paths; the `hesjc:` section (and, for files written before the
//! split, the scan keys of the analysis section) holds the scan settings.
use anyhow::{anyhow, bail, Context, Result};
use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};

pub use he_template::{section_pairs, yaml_scalar};
use he_stats::model::spec::{GroupAttr, ModelSpec};

/// A group of the project file.
#[derive(Debug, Clone)]
pub struct GroupRef {
    pub name: String,
    /// comma-separated sample names
    pub samples: String,
    /// folder of this group's `.sjc` (e.g. a group taken from another data set)
    pub sjc_dir: Option<String>,
    /// other keys (level, sex, color, ...): sample attributes of the model
    pub extra: BTreeMap<String, he_yml::Value>,
}

impl he_yml::FromYml for GroupRef {
    fn from_yml(v: &he_yml::Value, at: &he_yml::Path<'_>) -> he_yml::Result<GroupRef> {
        let m = he_yml::yml::map(v, at)?;
        let (mut name, mut samples, mut sjc_dir, mut extra) = (None, None, None, BTreeMap::new());
        for (k, x) in m.iter() {
            let ks = he_yml::yml::scalar_text(k).unwrap_or_default().into_owned();
            let at = at.key(&ks);
            match ks.as_str() {
                "name" => name = Some(String::from_yml(x, &at)?),
                "samples" => samples = Some(String::from_yml(x, &at)?),
                "sjc_dir" => sjc_dir = Option::<String>::from_yml(x, &at)?,
                _ => {
                    extra.insert(ks, x.clone());
                }
            }
        }
        Ok(GroupRef {
            name: name.ok_or_else(|| he_yml::yml::missing(at, "name"))?,
            samples: samples.ok_or_else(|| he_yml::yml::missing(at, "samples"))?,
            sjc_dir,
            extra,
        })
    }
}

impl he_yml::ToYml for GroupRef {
    fn to_yml(&self) -> he_yml::Value {
        let mut m = he_yml::Mapping::new();
        he_yml::yml::put(&mut m, "name", &self.name);
        he_yml::yml::put(&mut m, "samples", &self.samples);
        he_yml::yml::put(&mut m, "sjc_dir", &self.sjc_dir);
        for (k, x) in &self.extra {
            m.insert(he_yml::Value::String(k.clone()), x.clone());
        }
        he_yml::Value::Mapping(m)
    }
}

impl GroupRef {
    /// the sample names of the group
    pub fn sample_list(&self) -> Vec<String> {
        self.samples.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()
    }
}

/// One name, a comma-separated list, or a YAML list.
#[derive(Debug, Clone)]
pub enum OneOrMany {
    One(String),
    Many(Vec<String>),
}

impl he_yml::FromYml for OneOrMany {
    fn from_yml(v: &he_yml::Value, at: &he_yml::Path<'_>) -> he_yml::Result<OneOrMany> {
        match v {
            he_yml::Value::Sequence(_) => Vec::<String>::from_yml(v, at).map(OneOrMany::Many),
            _ => String::from_yml(v, at).map(OneOrMany::One),
        }
    }
}

impl he_yml::ToYml for OneOrMany {
    fn to_yml(&self) -> he_yml::Value {
        match self {
            OneOrMany::One(s) => s.to_yml(),
            OneOrMany::Many(v) => v.to_yml(),
        }
    }
}

impl OneOrMany {
    pub fn to_vec(&self) -> Vec<String> {
        match self {
            OneOrMany::One(s) => s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect(),
            OneOrMany::Many(v) => v.clone(),
        }
    }
}

/// The shared top-level keys of a project file.
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct Inputs {
    pub name: Option<String>,
    /// where the data come from: the same value in every design of one data set
    pub study: Option<String>,
    pub species: Option<String>,
    pub paired: Option<bool>,
    pub lib_type: Option<String>,
    pub read_length: Option<i64>,
    pub groups: Vec<GroupRef>,
    /// control group(s): without `comparisons`, every other group is compared with every control
    pub ctrl: Option<OneOrMany>,
    /// explicit contrasts: "A_v_B" strings or [A, B] pairs (A = experiment, B = control)
    pub comparisons: Option<Vec<he_yml::Value>>,
    /// multi-group design model (`he_stats::model::spec`)
    pub model: Option<he_yml::Mapping>,
    /// trend block, translated into a model when `model:` is absent
    pub trend: Option<he_yml::Mapping>,
    /// cache folder: absolute, or relative to the BAM folder; `out` = <out>/_cache. Default: <BAM folder>/_hesjc_cache
    pub cache: Option<String>,
    /// folder of the `<sample>.sjc` files: absolute, or relative to the BAM folder. Default: `<cache>/sjc`
    pub sjc_dir: Option<String>,
    /// folder of the `.jcdb`: absolute, or relative to the GTF folder. Default: the GTF folder
    pub jcdb_dir: Option<String>,
    /// folder with `<sample>.bam`
    pub bam_dir: Option<String>,
    /// BAM of a sample (overrides `bam_dir` for that sample)
    pub bams: Option<BTreeMap<String, String>>,
    pub gtf: Option<String>,
    pub fasta: Option<String>,
    /// annotation root: `<db_dir>/<species>/<species>.gtf` and `<db_dir>/fa/<asm>.fa`
    pub db_dir: Option<String>,
    pub out: Option<String>,
    pub threads: Option<usize>,
    pub only_chrom: Option<String>,
    pub no_cache: Option<bool>,
    /// stages to recompute: jcdb, sjc, ... (each program knows its own)
    pub force: Option<Vec<String>>,
    /// scan settings (`hesjc docs template`)
    pub hesjc: Option<he_yml::Mapping>,
    /// the section of an analysis program; its scan keys are read when `hesjc:` does not give them (files written before the split)
    pub hepsi: Option<he_yml::Mapping>,
    /// an older name of that section (merged into it by [`Inputs::merge_alias`] after reading)
    pub rsas: Option<he_yml::Mapping>,
    /// folder of the project file
    #[rec(skip)]
    pub base_dir: PathBuf,
}

impl Inputs {
    /// the older name of the analysis section is read when the current one is not given
    pub fn merge_alias(&mut self) {
        if self.hepsi.is_none() {
            self.hepsi = self.rsas.take();
        }
    }
}

/// Read the input keys of a project file (every other key is skipped).
pub fn read(path: &Path) -> Result<Inputs> {
    let t = he_yml::read_text(path).with_context(|| format!("read {}", path.display()))?;
    let mut p: Inputs = he_yml::yml::from_str(&t).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
    p.merge_alias();
    // absolute: BAM and cache fingerprints contain the paths, so a run started from another folder finds the same cache
    let file = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    p.base_dir = file.parent().map(|d| d.to_path_buf()).unwrap_or_default();
    Ok(p)
}

impl Inputs {
    /// A path of the project file: absolute, or relative to its folder.
    pub fn path(&self, p: &str) -> PathBuf {
        self.base_dir.join(p)
    }
    /// Output folder: `out`, else `<folder of the file>/<name>_out`.
    pub fn out_dir(&self) -> PathBuf {
        match &self.out {
            Some(o) => self.path(o),
            None => self.path(&format!("{}_out", self.name.as_deref().unwrap_or("hesjc"))),
        }
    }
    /// Every sample of the groups, in the order of the file (a sample in two groups once).
    pub fn samples(&self) -> Vec<String> {
        let mut v: Vec<String> = Vec::new();
        for g in &self.groups {
            for s in g.samples.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                if !v.iter().any(|x| x == s) {
                    v.push(s.to_string());
                }
            }
        }
        v
    }
    /// (sample, group) of every sample, in the order of the file.
    pub fn sample_groups(&self) -> Vec<(String, String)> {
        self.groups.iter().flat_map(|g| g.samples.split(',').map(str::trim).filter(|s| !s.is_empty()).map(move |s| (s.to_string(), g.name.clone()))).collect()
    }
    /// the samples of group `name`
    pub fn group_samples(&self, name: &str) -> Option<Vec<String>> {
        self.groups.iter().find(|g| g.name == name).map(|g| g.sample_list())
    }
    /// Groups with their attributes, for the model specification.
    pub fn group_attrs(&self) -> Vec<GroupAttr> {
        self.groups
            .iter()
            .map(|g| GroupAttr {
                name: g.name.clone(),
                samples: g.sample_list(),
                attrs: g
                    .extra
                    .iter()
                    .filter_map(|(k, v)| match v {
                        he_yml::Value::String(s) => Some((k.clone(), s.clone())),
                        he_yml::Value::Number(n) => Some((k.clone(), n.to_string())),
                        he_yml::Value::Bool(b) => Some((k.clone(), b.to_string())),
                        _ => None,
                    })
                    .collect(),
            })
            .collect()
    }
    /// `model:` (or a translated `trend:`) block -> model specification.
    pub fn model_spec(&self) -> Result<Option<ModelSpec>> {
        let name = self.name.clone().unwrap_or_else(|| "proj".into());
        let ga = self.group_attrs();
        let ctrl = self.ctrl.as_ref().map(|c| c.to_vec()).unwrap_or_default();
        if let Some(m) = &self.model {
            return Ok(Some(he_stats::model::spec::from_model_block(&name, m, &ga, &ctrl, &self.base_dir)?));
        }
        if let Some(t) = &self.trend {
            return Ok(Some(he_stats::model::spec::from_trend_block(&name, t, &ga, &self.base_dir)?));
        }
        Ok(None)
    }
    /// (experiment, control) pairs. Explicit `comparisons` win; otherwise every non-control group is compared with every control.
    pub fn pairs(&self) -> Result<Vec<(String, String)>> {
        let mut out: Vec<(String, String)> = Vec::new();
        if let Some(cs) = &self.comparisons {
            for c in cs {
                match c {
                    he_yml::Value::String(s) => {
                        let (a, b) = s.split_once("_v_").ok_or_else(|| anyhow!("comparison '{}' is not of the form A_v_B", s))?;
                        out.push((a.to_string(), b.to_string()));
                    }
                    he_yml::Value::Sequence(v) if v.len() == 2 => {
                        let a = v[0].as_str().ok_or_else(|| anyhow!("bad comparison entry"))?;
                        let b = v[1].as_str().ok_or_else(|| anyhow!("bad comparison entry"))?;
                        out.push((a.to_string(), b.to_string()));
                    }
                    _ => bail!("unsupported comparison entry: {:?}", c),
                }
            }
        } else {
            let ctrls = self.ctrl.as_ref().map(|c| c.to_vec()).unwrap_or_default();
            for c in &ctrls {
                for g in &self.groups {
                    if !ctrls.contains(&g.name) {
                        out.push((g.name.clone(), c.clone()));
                    }
                }
            }
        }
        for (a, b) in &out {
            for n in [a, b] {
                if self.group_samples(n).is_none() {
                    bail!("group '{}' used in a comparison is not defined in groups", n);
                }
            }
        }
        Ok(out)
    }
    /// The scan settings: the `hesjc:` section, then the keys of the analysis section that `known` accepts and `hesjc:` does not give.
    pub fn scan_pairs(&self, known: &dyn Fn(&str) -> bool) -> Result<Vec<(String, String)>> {
        let mut v = match &self.hesjc {
            Some(m) => section_pairs(m, "hesjc")?,
            None => Vec::new(),
        };
        if let Some(m) = &self.hepsi {
            for (k, x) in section_pairs(m, "hepsi")? {
                let k2 = k.replace('-', "_");
                if known(&k2) && !v.iter().any(|(a, _)| a.replace('-', "_") == k2) {
                    v.push((k, x));
                }
            }
        }
        Ok(v)
    }
}

/// One contrast: `<exp>_v_<ctrl>`, its samples as indices into `Design::samples`.
#[derive(Debug, Clone)]
pub struct Contrast {
    pub name: String,
    pub g1: Vec<usize>,
    pub g2: Vec<usize>,
}

/// The samples, groups and contrasts of a run, and the multi-group model.
#[derive(Debug, Clone, Default)]
pub struct Design {
    pub samples: Vec<String>,
    /// groups of all contrasts and of the model, indices into `samples`
    pub groups: Vec<(String, Vec<usize>)>,
    pub contrasts: Vec<Contrast>,
    /// multi-group model; its samples are part of `samples`
    pub model: Option<ModelSpec>,
}

impl Design {
    fn sample_index(&mut self, s: &str) -> usize {
        if let Some(i) = self.samples.iter().position(|x| x == s) {
            return i;
        }
        self.samples.push(s.to_string());
        self.samples.len() - 1
    }
    fn add_group(&mut self, name: &str, idx: &[usize]) {
        if !self.groups.iter().any(|g| g.0 == name) {
            self.groups.push((name.to_string(), idx.to_vec()));
        }
    }
    fn push(d: &mut Design, a: &str, sa: &[String], b: &str, sb: &[String], name: &str) {
        let g1: Vec<usize> = sa.iter().map(|s| d.sample_index(s)).collect();
        let g2: Vec<usize> = sb.iter().map(|s| d.sample_index(s)).collect();
        d.add_group(a, &g1);
        d.add_group(b, &g2);
        d.contrasts.push(Contrast { name: name.to_string(), g1, g2 });
    }

    /// The design of a project file: its contrasts (`ctrl:` / `comparisons:`) and its model (`model:` / `trend:`).
    pub fn from_inputs(p: &Inputs) -> Result<Design> {
        let mut d = Design::default();
        for (a, b) in p.pairs()? {
            let (sa, sb) = (p.group_samples(&a).unwrap(), p.group_samples(&b).unwrap());
            Design::push(&mut d, &a, &sa, &b, &sb, &format!("{a}_v_{b}"));
        }
        let model = p.model_spec()?;
        if let Some(m) = &model {
            for s in &m.samples {
                d.sample_index(s);
            }
            for g in &m.groups {
                let idx: Vec<usize> = p.group_samples(g).unwrap_or_default().iter().map(|s| d.sample_index(s)).collect();
                d.add_group(g, &idx);
            }
        }
        if d.contrasts.is_empty() && model.is_none() {
            bail!("the project defines no contrasts (set ctrl: or comparisons:) and no model: / trend: block");
        }
        d.model = model;
        Ok(d)
    }

    /// Design from command-line groups `NAME=s1,s2` and contrasts `A_v_B`.
    pub fn from_args(groups: &[String], contrasts: &[String]) -> Result<Design> {
        let mut defs: Vec<(String, Vec<String>)> = Vec::new();
        for g in groups {
            let (n, s) = g.split_once('=').ok_or_else(|| anyhow!("--group expects NAME=s1,s2, got '{}'", g))?;
            defs.push((n.trim().to_string(), s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()));
        }
        let mut d = Design::default();
        for c in contrasts {
            let (a, b) = c.split_once("_v_").ok_or_else(|| anyhow!("--contrast expects EXP_v_CTRL, got '{}'", c))?;
            let find = |n: &str| defs.iter().find(|x| x.0 == n).map(|x| x.1.clone()).ok_or_else(|| anyhow!("group '{}' not defined by --group", n));
            let (sa, sb) = (find(a)?, find(b)?);
            Design::push(&mut d, a, &sa, b, &sb, c);
        }
        if d.contrasts.is_empty() {
            bail!("no contrast given (use --contrast EXP_v_CTRL)");
        }
        Ok(d)
    }

    /// One ad-hoc contrast from two explicit sample lists.
    pub fn single(name: &str, g1: &[String], g2: &[String]) -> Design {
        let mut d = Design::default();
        Design::push(&mut d, "g1", g1, "g2", g2, name);
        d
    }

    /// Group indices only.
    pub fn group_indices(&self) -> Vec<Vec<usize>> {
        self.groups.iter().map(|g| g.1.clone()).collect()
    }
}

use he_template::{adv, f, Field};

/// The shared top-level keys of a project file, in the order of the templates (every program writes them first).
pub static COMMON: &[Field] = &[
    f("name", "my_project", true, "project name: default output folder <name>_out"),
    f(
        "groups",
        "\n  - {name: ctrl, samples: \"ctrl_1,ctrl_2,ctrl_3\"}\n  - {name: treat, samples: \"treat_1,treat_2,treat_3\"}",
        true,
        "sample groups (required). `samples` = comma separated names; each name is a BAM file stem (sample1 -> sample1.bam)\n\
         or a key of `bams:`. `sjc_dir:` in a group = the folder of that group's .sjc (default: the top-level sjc_dir), for\n\
         designs that take groups from data sets stored apart. Other keys of a group (sex, level, ...) are sample attributes for the model: block",
    ),
    f("ctrl", "ctrl", true, "control group(s), one name or a list. Without `comparisons`, every other group is compared with every control"),
    f("comparisons", "[treat_v_ctrl]", false, "explicit contrasts instead of ctrl: \"EXP_v_CTRL\" strings or [EXP, CTRL] pairs"),
    f(
        "bam_dir",
        "../03bam",
        true,
        "input / output: paths are absolute, or relative to the folder of this file; the command line overrides them.\n\
         folder with <sample>.bam",
    ),
    f("bams", "\n  s1: /data/s1/Aligned.sortedByCoord.out.bam", false, "explicit BAM per sample (overrides bam_dir for the samples it names), e.g. one folder per sample"),
    f("gtf", "/path/genes.gtf", false, "annotation file (instead of db_dir + species)"),
    f("fasta", "/path/genome.fa", false, "genome FASTA with .fai (instead of db_dir + species)"),
    f("species", "hg38", true, "with db_dir: <db_dir>/<species>/<species>.gtf and <db_dir>/fa/<asm>.fa (asm = species without _<release>)"),
    f("db_dir", "/path/_db", false, "annotation root: <db_dir>/<species>/<species>.gtf and <db_dir>/fa/<asm>.fa"),
    adv("jcdb_dir", "/path/jcdb", false, "folder of the .jcdb: absolute, or relative to the GTF folder. Default: the GTF folder"),
    f(
        "lib_type",
        "auto",
        true,
        "auto | fr-unstranded | fr-firststrand | fr-secondstrand. auto: every sample's type from its .sjc (read orientation against the aligner's
         XS strand); all alike -> that type, mixed -> fr-unstranded for the run, with the odd samples named in the log. fr-unstranded switches
         the strand check off; a stranded type is applied as given (check `hesjc file strand` first)",
    ),
    f("paired", "true", true, "paired-end reads"),
    f("read_length", "150", true, ""),
    f("out", ".", false, "output folder; default: <folder of this file>/<name>_out. Every program of the file writes into it and cleans only what it wrote"),
    f(
        "study",
        "my_dataset",
        false,
        "where the data come from: the same value in every design of one data set (novel exon evidence store;\n\
         default: the last two folders of the BAM directory)",
    ),
    f("cache", "out", false, "cache folder of the scans: absolute, or relative to the BAM folder; `out` = <out>/_cache. Default: <BAM folder>/_hesjc_cache"),
    f(
        "sjc_dir",
        "/data/sjc/my_dataset",
        false,
        "folder of the <sample>.sjc scans, read and written: absolute, or relative to the BAM folder (shared sjc store, e.g. /data/sjc/<data set>).
         Default: <cache>/sjc",
    ),
    f("threads", "16", false, "default: every core of the machine"),
    f("only_chrom", "chr1", false, "restrict to one chromosome (quick runs)"),
    adv("no_cache", "false", false, "do not read or write the cache"),
    adv("force", "[sjc]", false, "stages to recompute: jcdb, sjc, ... (each program knows its own), all"),
    f("model", "", false, "multi-group design model: an extra output next to the pairwise contrasts"),
    adv("trend", "", false, "trend block, translated into a model when model: is absent"),
    adv("hesjc", "", false, "settings of the scans (`hesjc docs template`)"),
];

/// The shared keys of a template: `full` adds the fine tuning ones; `all_active`: every key as an active line (tests); `skip`:
/// keys a program writes itself (e.g. `model` with an example block).
pub fn common_template(out: &mut String, full: bool, all_active: bool, skip: &[&str]) {
    for f in COMMON.iter().filter(|f| (full || all_active || f.show) && !skip.contains(&f.key)) {
        if matches!(f.key, "groups" | "bam_dir" | "lib_type" | "out" | "threads") {
            out.push('\n');
        }
        he_template::entry(out, !(all_active || f.active), "", f.key, f.value, f.doc);
    }
}

/// `model/design.csv` of a run: sample, group and every declared variable of the model; the formula and the tests as comments.
pub fn write_model_design(path: &Path, spec: &ModelSpec) -> Result<()> {
    use crate::util::table::{CsvSink, Format};
    use std::io::Write;
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d)?;
    }
    let mut w = model_design_to(CsvSink::new(std::io::BufWriter::new(std::fs::File::create(path)?), Format::Csv), spec)?;
    writeln!(w, "{}", model_design_note(spec))?;
    Ok(())
}

/// The comment lines after the rows of `model/design.csv` (no final newline): the formula, then each test.
pub fn model_design_note(spec: &ModelSpec) -> String {
    let mut s = format!("# formula: {}", spec.formula.text());
    for t in &spec.tests {
        s += &format!("\n# test {}: {} | {:?}", t.name, t.formula.text(), t.kind);
    }
    s
}

/// The table of [`write_model_design`] into any table sink (the formula and the tests are the run's record, not cells).
pub fn model_design_to<S: crate::util::table::Sink>(s: S, spec: &ModelSpec) -> Result<S::Out> {
    use crate::util::fmt::num;
    use crate::util::table::Writer;
    use he_stats::model::spec::Var;
    let vars: Vec<(&String, &Var)> = spec.vars.iter().filter(|(_, v)| !matches!(v, Var::Poly { .. })).collect();
    let mut head = vec!["sample".to_string(), "group".to_string()];
    head.extend(vars.iter().map(|(k, _)| k.to_string()));
    if spec.compat.is_some() {
        head.push("value".into());
    }
    let mut t = Writer::to_names(s, &head)?;
    for i in 0..spec.n() {
        let mut r = vec![spec.samples[i].clone(), spec.sample_group[i].clone()];
        for (_, v) in &vars {
            r.push(match v {
                Var::Factor { levels, idx } => levels[idx[i]].clone(),
                Var::Num { v } => num(v[i]),
                _ => String::new(),
            });
        }
        if let Some(c) = &spec.compat {
            r.push(num(c.raw_value[i]));
        }
        t.row(&r)?;
    }
    Ok(t.into_inner()?)
}

/// Command-line overrides of the inputs (every field optional).
#[derive(Debug, Clone, Default)]
pub struct Overrides {
    pub gtf: Option<PathBuf>,
    pub fasta: Option<PathBuf>,
    pub db_dir: Option<PathBuf>,
    pub bam_dir: Option<PathBuf>,
    /// NAME=path per sample
    pub bams: Vec<String>,
    pub cache: Option<PathBuf>,
    pub out: Option<PathBuf>,
    pub only_chrom: Option<String>,
    pub no_cache: bool,
    pub force: Vec<String>,
}

/// The inputs resolved into paths.
#[derive(Debug, Clone, Default)]
pub struct Resolved {
    pub gtf: Option<PathBuf>,
    pub fasta: Option<PathBuf>,
    /// sample -> BAM path
    pub bams: Vec<(String, PathBuf)>,
    /// folder holding the BAM files (the BAM folder, else the folder of the first BAM)
    pub bam_home: Option<PathBuf>,
    pub cache: Option<PathBuf>,
    pub sjc_dir: Option<PathBuf>,
    /// sample -> `.sjc` folder of the samples of a group with its own `sjc_dir:`
    pub sjc_dirs: BTreeMap<String, PathBuf>,
    pub jcdb_dir: Option<PathBuf>,
    pub out: Option<PathBuf>,
    pub name: Option<String>,
    pub study: Option<String>,
    pub species: Option<String>,
    pub only_chrom: Option<String>,
    pub no_cache: bool,
    pub force: HashSet<String>,
}

impl Resolved {
    pub fn cache_dir(&self) -> Option<PathBuf> {
        if self.no_cache {
            None
        } else {
            Some(self.cache.clone().unwrap_or_else(|| self.out.clone().unwrap_or_default().join("_cache")))
        }
    }
    /// Folder of the `.sjc` files: `sjc_dir`, else `<cache>/sjc`.
    pub fn sjc_dir(&self) -> PathBuf {
        if let Some(d) = &self.sjc_dir {
            return d.clone();
        }
        self.cache_dir().unwrap_or_else(|| self.out.clone().unwrap_or_default().join("_cache")).join("sjc")
    }
    /// `.sjc` folder of one sample: its group's `sjc_dir:`, else `sjc_dir()`
    pub fn sjc_dir_of(&self, sample: &str) -> PathBuf {
        self.sjc_dirs.get(sample).cloned().unwrap_or_else(|| self.sjc_dir())
    }
    pub fn forced(&self, s: &str) -> bool {
        self.force.contains("all") || self.force.contains(s)
    }
}

/// default cache folder beside the BAMs: `_hesjc_cache`; while it does not exist, a folder made under an older name is used, so the
/// scans of older runs are found again
pub fn default_cache(bam_dir: &Path) -> PathBuf {
    let n = bam_dir.join("_hesjc_cache");
    if n.exists() {
        return n;
    }
    ["_hepsi_cache", "_rsas_cache"].iter().map(|o| bam_dir.join(o)).find(|o| o.exists()).unwrap_or(n)
}

/// Data set name for the novel exon evidence when the project file has no `study:`: the last two folders of the BAM directory
/// (`<data set>_<bam folder>`), after resolving `..`. The same on every machine that mounts the data under another root.
pub fn study_of_bam_dir(dir: &Path) -> Option<String> {
    use std::path::Component;
    let mut parts: Vec<String> = Vec::new();
    for c in dir.components() {
        match c {
            Component::Normal(x) => parts.push(x.to_string_lossy().to_string()),
            Component::ParentDir => {
                parts.pop();
            }
            _ => {}
        }
    }
    let n = parts.len();
    (n >= 1).then(|| parts[n.saturating_sub(2)..].join("_"))
}

/// Annotation files: command line, then the project file, then `<db_dir>/<species>/<species>.gtf` and `<db_dir>/fa/<asm>.fa`.
pub fn annotation(inp: Option<&Inputs>, gtf: Option<PathBuf>, fasta: Option<PathBuf>, db_dir: Option<PathBuf>) -> (Option<PathBuf>, Option<PathBuf>) {
    let file = |f: fn(&Inputs) -> &Option<String>| inp.and_then(|x| f(x).as_ref().map(|s| x.path(s)));
    let db = db_dir.or_else(|| file(|x| &x.db_dir));
    let from_db = |ext: &str| -> Option<PathBuf> {
        let (d, s) = (db.as_ref()?, inp?.species.as_ref()?);
        Some(d.join(s).join(format!("{}.{}", s, ext)))
    };
    // the genome FASTA is shared by every release of an assembly: <db_dir>/fa/<asm>.fa (asm = species without `_<release>`); the
    // older per-release <db_dir>/<species>/<species>.fa is the fallback
    let genome = || -> Option<PathBuf> {
        let (d, s) = (db.as_ref()?, inp?.species.as_ref()?);
        let asm = s.rsplit_once('_').map(|(a, _)| a).unwrap_or(s);
        Some(d.join("fa").join(format!("{}.fa", asm))).filter(|f| f.exists())
    };
    (gtf.or_else(|| file(|x| &x.gtf)).or_else(|| from_db("gtf")), fasta.or_else(|| file(|x| &x.fasta)).or_else(genome).or_else(|| from_db("fa").filter(|f| f.exists())))
}

/// Resolve the inputs of `samples`. `sjc_only`: no BAM is needed (a sample without one gets `<sample>.bam` as a name only).
pub fn resolve(inp: Option<&Inputs>, samples: &[String], ov: &Overrides, sjc_only: bool) -> Result<Resolved> {
    let (gtf, fasta) = annotation(inp, ov.gtf.clone(), ov.fasta.clone(), ov.db_dir.clone());
    let bam_dir = ov.bam_dir.clone().or_else(|| inp.and_then(|x| x.bam_dir.as_ref().map(|d| x.path(d))));
    let mut bams: Vec<(String, PathBuf)> = Vec::new();
    for s in samples {
        let explicit = ov.bams.iter().find_map(|x| x.split_once('=').filter(|(n, _)| n == s).map(|(_, v)| PathBuf::from(v)));
        let listed = inp.and_then(|x| x.bams.as_ref().and_then(|m| m.get(s)).map(|f| x.path(f)));
        let path = match (explicit.or(listed), &bam_dir) {
            (Some(x), _) => x,
            (None, Some(d)) => d.join(format!("{}.bam", s)),
            // no BAM: only the name is used (the stored .sjc is read)
            (None, None) if sjc_only => PathBuf::from(format!("{}.bam", s)),
            (None, None) => bail!("no BAM for sample {} (set bam_dir: or bams: in the project file, or give --bam-dir)", s),
        };
        bams.push((s.clone(), path));
    }
    let bam_home = bam_dir.clone().or_else(|| bams.first().and_then(|(_, p)| p.parent().map(|d| d.to_path_buf())));
    let out = ov.out.clone().or_else(|| inp.map(|x| x.out_dir()));
    let cache = resolve_cache(ov.cache.as_ref(), inp.and_then(|x| x.cache.as_deref()), bam_home.as_ref());
    if sjc_only && cache.is_none() && inp.and_then(|x| x.sjc_dir.as_ref()).is_none() {
        bail!("sjc_only: the stored .sjc files are read from the cache folder: set cache: (an absolute path) in the project file, or give --cache");
    }
    let mut force: HashSet<String> = ov.force.iter().cloned().collect();
    force.extend(inp.and_then(|x| x.force.clone()).unwrap_or_default());
    let only_chrom = ov.only_chrom.clone().or_else(|| inp.and_then(|x| x.only_chrom.clone())).map(|c| crate::util::fmt::norm_chrom(&c));
    let study = inp.and_then(|x| x.study.clone()).or_else(|| bam_home.as_ref().and_then(|d| study_of_bam_dir(d)));
    let resolve_sjc = |y: &str| match &bam_home {
        Some(b) if !Path::new(y).is_absolute() => b.join(y),
        _ => PathBuf::from(y),
    };
    let sjc_dir = inp.and_then(|x| x.sjc_dir.as_deref()).map(resolve_sjc);
    let mut sjc_dirs = BTreeMap::new();
    for g in inp.map(|x| x.groups.as_slice()).unwrap_or(&[]) {
        if let Some(y) = g.sjc_dir.as_deref() {
            let d = resolve_sjc(y);
            for s in g.samples.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                sjc_dirs.insert(s.to_string(), d.clone());
            }
        }
    }
    Ok(Resolved {
        gtf,
        fasta,
        bams,
        bam_home,
        cache,
        sjc_dir,
        sjc_dirs,
        jcdb_dir: inp.and_then(|x| x.jcdb_dir.as_ref().map(PathBuf::from)),
        out,
        name: inp.and_then(|x| x.name.clone()),
        study,
        species: inp.and_then(|x| x.species.clone()),
        only_chrom,
        no_cache: ov.no_cache || inp.and_then(|x| x.no_cache).unwrap_or(false),
        force,
    })
}

/// Cache folder, in this order: the command line; the `cache:` key of the project file (absolute, or relative to the BAM folder;
/// `out` = <out>/_cache, returned as None); <BAM folder>/_hesjc_cache. The cache is keyed by input fingerprints, so one folder can
/// be shared by every project on the same BAM files. If the folder cannot be written (read-only share), None (<out>/_cache).
pub fn resolve_cache(arg: Option<&PathBuf>, yml: Option<&str>, bam_home: Option<&PathBuf>) -> Option<PathBuf> {
    if let Some(c) = arg {
        return Some(c.clone());
    }
    let chosen = match (yml, bam_home) {
        (Some("out"), _) => return None,
        (Some(y), Some(b)) => Some(if Path::new(y).is_absolute() { PathBuf::from(y) } else { b.join(y) }),
        (Some(y), None) => Some(PathBuf::from(y)),
        (None, Some(b)) => Some(default_cache(b)),
        (None, None) => None,
    }?;
    if crate::util::codec::dir_writable(&chosen) {
        Some(chosen)
    } else {
        eprintln!("warning: cache folder {} is not writable; using <out>/_cache", chosen.display());
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn study_from_the_bam_directory_is_the_same_on_every_mount() {
        let a = study_of_bam_dir(Path::new("X:/data/aging/study_a/50out/../03bam"));
        let b = study_of_bam_dir(Path::new("/mnt/share/data/aging/study_a/03bam"));
        assert_eq!(a.as_deref(), Some("study_a_03bam"));
        assert_eq!(a, b);
        assert_eq!(study_of_bam_dir(Path::new("bam")).as_deref(), Some("bam"));
    }

    #[test]
    fn unknown_keys_are_skipped() {
        let t = "name: x\ngroups:\n  - {name: A, samples: 'a1,a2', sex: m}\n  - {name: B, samples: b1}\nhepsi: {threads: 4, fusion_fdr: 0.05}\ndeg: {run: false}\nroutes: [other]\n";
        let mut p: Inputs = he_yml::yml::from_str(t).unwrap();
        p.merge_alias();
        assert_eq!(p.samples(), vec!["a1", "a2", "b1"]);
        let v = p.scan_pairs(&|k| k == "threads").unwrap();
        assert_eq!(v, vec![("threads".to_string(), "4".to_string())]);
    }
}
