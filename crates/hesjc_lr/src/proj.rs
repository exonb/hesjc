//! Project file of the long-read pipe (steps scan, compare, vgtf; `template` writes the commented default).
//! One table (`KEYS`) lists every key with what it does; a test keeps it equal to the fields of `Proj`.
use crate::count::CovOf;
use crate::reads::{self, Reads};
use crate::{assign, compare, filter, vgtf, Params};
use hesjc_core::indexer::sjc::ScanOpts;
use anyhow::{anyhow, bail, Context, Result};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct Sample {
    pub name: String,
    pub bam: String,
}

impl Default for Sample {
    fn default() -> Self {
        Sample { name: String::new(), bam: String::new() }
    }
}

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct FilterY {
    pub min_annotated: u32,
    pub min_pair: u32,
    pub min_one_sided: u32,
    pub min_two_sided: u32,
    pub min_share: f64,
    pub snap_win: i64,
    pub snap_ratio: f64,
}
impl Default for FilterY {
    fn default() -> Self {
        let d = filter::FilterOpts::default();
        FilterY { min_annotated: d.min_annotated, min_pair: d.min_pair, min_one_sided: d.min_one, min_two_sided: d.min_two, min_share: d.min_share, snap_win: d.snap_win, snap_ratio: d.snap_ratio }
    }
}

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct AssignY {
    pub min_novel: f64,
}
impl Default for AssignY {
    fn default() -> Self {
        AssignY { min_novel: assign::AssignOpts::default().min_novel }
    }
}

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct CompareY {
    /// sample names; empty = no comparison
    pub case: String,
    pub control: String,
    /// control pair "C, D" for the dpi between controls (optional)
    pub null: Vec<String>,
    pub min_gene: f64,
    pub min_unit: f64,
    pub fdr: f64,
    pub min_dpi: f64,
    pub min_reads: f64,
    pub min_confident: f64,
}
impl Default for CompareY {
    fn default() -> Self {
        let d = compare::CompareOpts::default();
        CompareY { case: String::new(), control: String::new(), null: Vec::new(), min_gene: d.min_gene, min_unit: d.min_unit, fdr: d.fdr, min_dpi: d.min_dpi, min_reads: d.min_reads, min_confident: d.min_confident }
    }
}

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct VgtfY {
    pub min_exon_reads: f64,
    pub min_exon_studies: usize,
    pub use_coverage: bool,
    pub cov_min_depth: f64,
    pub cov_fold: f64,
    pub min_tx_reads: f64,
    pub nsjc_strong: bool,
}
impl Default for VgtfY {
    fn default() -> Self {
        let d = vgtf::VgtfOpts::default();
        VgtfY { min_exon_reads: d.min_exon_reads, min_exon_studies: d.min_exon_studies, use_coverage: d.use_coverage, cov_min_depth: d.cov_min_depth, cov_fold: d.cov_fold, min_tx_reads: d.min_tx_reads, nsjc_strong: d.need_nsjc_strong }
    }
}

#[derive(Clone, Debug, he_yml::Yml)]
#[rec(strict)]
pub struct CountY {
    pub strand: String,
    pub min_overlap: i64,
}
impl Default for CountY {
    fn default() -> Self {
        let d = crate::count::CountOpts::default();
        CountY { strand: d.strand, min_overlap: d.min_overlap }
    }
}

#[derive(Clone, Debug, Default, he_yml::Yml)]
#[rec(strict)]
pub struct Proj {
    pub name: String,
    /// annotation GTF (vgtf: the raw one, not an earlier vgtf)
    pub gtf: String,
    /// candidate table of `hesjc novel` (vgtf only)
    pub nsjc: String,
    /// result folder
    pub out: String,
    /// folder of the .lsjc files (default <out>/lsjc)
    pub lsjc_dir: String,
    pub threads: usize,
    /// further folders of .lsjc files (other datasets, e.g. <sjc root>/<dataset>/ont) that vgtf reads together with this project's samples
    pub lsjc_dirs: Vec<String>,
    /// study of the samples (default: <grandparent>_<parent> folder of the BAM) and platform
    pub study: String,
    pub platform: String,
    pub samples: Vec<Sample>,
    pub filter: FilterY,
    pub assign: AssignY,
    pub compare: CompareY,
    pub vgtf: VgtfY,
    pub count: CountY,
}

/// (section, key, what it does) of every scalar key; list keys are described in the template header.
pub const KEYS: &[(&str, &str, &str)] = &[
    ("", "name", "project name (names the vgtf file)"),
    ("", "gtf", "annotation GTF (vgtf: the raw one, not an earlier vgtf)"),
    ("", "nsjc", "candidate table of `hesjc novel` (vgtf only)"),
    ("", "out", "result folder"),
    ("", "lsjc_dir", "folder of the .lsjc files of this project (default <out>/lsjc; the pipe-datalist place is <sjc root>/<dataset>/ont)"),
    ("", "threads", "threads of the BAM scan (0 = 8)"),
    ("", "study", "study of the samples (default: <grandparent>_<parent> folder of the BAM)"),
    ("", "platform", "sequencing platform of the samples (ont / pacbio)"),
    ("count", "strand", "read strand against the gene for unspliced reads: unstranded / forward / reverse"),
    ("count", "min_overlap", "bp of an unspliced read that must overlap the gene's exons"),
    ("filter", "min_annotated", "clean reads needed by an annotated junction"),
    ("filter", "min_pair", "... by a novel pair (both sites annotated, new combination)"),
    ("filter", "min_one_sided", "... by a one-sided novel junction (one annotated site)"),
    ("filter", "min_two_sided", "... by a two-sided novel junction (no annotated site)"),
    ("filter", "min_share", "min share of the clean reads at the annotated site (one-sided) / at either site (two-sided)"),
    ("filter", "snap_win", "a novel junction within this many bp (both ends) of an annotated one is a mis-placed alignment of it"),
    ("filter", "snap_ratio", "... when the annotated junction has at least this many times its reads"),
    ("assign", "min_novel", "reads for a novel intron chain to become an isoform unit (cascade level tx)"),
    ("compare", "case", "case sample name (compare step)"),
    ("compare", "control", "control sample name"),
    ("compare", "min_gene", "min reads of a gene in both samples for a test"),
    ("compare", "min_unit", "min reads of the unit in either sample"),
    ("compare", "fdr", "call: FDR below this"),
    ("compare", "min_dpi", "call: |dpi| at least this"),
    ("compare", "min_reads", "call: reads of the unit in the larger sample at least this"),
    ("compare", "min_confident", "isoform call: reads placed by the chain itself (not shared partial chains) in the larger sample"),
    ("vgtf", "min_exon_reads", "reads (all samples pooled) holding a novel exon with both flanking junctions"),
    ("vgtf", "min_exon_studies", "independent studies of the evidence store that must show the exon"),
    ("vgtf", "use_coverage", "an nsjc candidate with both junctions in one study and a coverage peak in the long reads is a novel exon without chain reads"),
    ("vgtf", "cov_min_depth", "coverage peak: summed mean depth inside the exon at least this"),
    ("vgtf", "cov_fold", "coverage peak: at least this many times the 200 bp on each side"),
    ("vgtf", "min_tx_reads", "reads of one intron chain for a novel transcript"),
    ("vgtf", "nsjc_strong", "require the nsjc candidate to have both junctions in one study or a coverage peak"),
];

impl Proj {
    pub fn read(path: &Path) -> Result<Proj> {
        let t = he_yml::read_text(path).with_context(|| format!("read {}", path.display()))?;
        let p: Proj = he_yml::yml::from_str(&t).map_err(|e| anyhow!("{}: {}", path.display(), e))?;
        Ok(p)
    }
    pub fn params(&self) -> Params {
        let f = &self.filter;
        Params {
            filter: filter::FilterOpts { min_annotated: f.min_annotated, min_pair: f.min_pair, min_one: f.min_one_sided, min_two: f.min_two_sided, min_share: f.min_share, snap_win: f.snap_win, snap_ratio: f.snap_ratio },
            assign: assign::AssignOpts { min_novel: self.assign.min_novel, ..Default::default() },
            compare: compare::CompareOpts { min_gene: self.compare.min_gene, min_unit: self.compare.min_unit, fdr: self.compare.fdr, min_dpi: self.compare.min_dpi, min_reads: self.compare.min_reads, min_confident: self.compare.min_confident },
        }
    }
    pub fn scan_opts(&self) -> ScanOpts {
        he_par::init(Some(if self.threads == 0 { 8 } else { self.threads }), None);
        ScanOpts { long: true, ..Default::default() }
    }
    pub fn vgtf_opts(&self) -> vgtf::VgtfOpts {
        vgtf::VgtfOpts { min_exon_reads: self.vgtf.min_exon_reads, min_tx_reads: self.vgtf.min_tx_reads, need_nsjc_strong: self.vgtf.nsjc_strong, min_exon_studies: self.vgtf.min_exon_studies, use_coverage: self.vgtf.use_coverage, cov_min_depth: self.vgtf.cov_min_depth, cov_fold: self.vgtf.cov_fold }
    }
    fn out(&self) -> Result<PathBuf> {
        if self.out.is_empty() {
            bail!("out: is not set");
        }
        Ok(PathBuf::from(&self.out))
    }
    fn lsjc_dir(&self) -> Result<PathBuf> {
        Ok(if self.lsjc_dir.is_empty() { self.out()?.join("lsjc") } else { PathBuf::from(&self.lsjc_dir) })
    }
    fn lsjc_of(&self, name: &str) -> Result<Reads> {
        Reads::read(&self.lsjc_dir()?.join(format!("{}.lsjc", name)))
    }

    /// BAM -> .lsjc of every sample (an up-to-date file is kept)
    pub fn run_scan(&self) -> Result<()> {
        if self.samples.is_empty() {
            bail!("samples: is empty");
        }
        let dir = self.lsjc_dir()?;
        std::fs::create_dir_all(&dir)?;
        let o = self.scan_opts();
        let platform = if self.platform.is_empty() { "ont".to_string() } else { self.platform.clone() };
        let study = if self.study.is_empty() { reads::study_of(Path::new(&self.samples[0].bam)) } else { self.study.clone() };
        for s in &self.samples {
            match reads::scan_to(Path::new(&s.bam), &s.name, &dir, &o, &study, &platform)? {
                Some(s) => println!("{}", s.summary()),
                None => println!("{}: {} is up to date", s.name, dir.join(format!("{}.lsjc", s.name)).display()),
            }
        }
        Ok(())
    }

    /// case v control (+ control pair) -> <out>/<case>_v_<control>
    pub fn run_compare(&self) -> Result<String> {
        let c = &self.compare;
        if c.case.is_empty() || c.control.is_empty() {
            bail!("compare: case: and control: are needed");
        }
        let an = crate::annot::Annot::from_gtf(Path::new(&self.gtf))?;
        let (a, b) = (self.lsjc_of(&c.control)?, self.lsjc_of(&c.case)?);
        let nl = if c.null.len() == 2 { Some((self.lsjc_of(&c.null[0])?, self.lsjc_of(&c.null[1])?)) } else { None };
        if !c.null.is_empty() && c.null.len() != 2 {
            bail!("compare: null: takes two sample names");
        }
        crate::run_compare(&a, &b, nl.as_ref().map(|x| (&x.0, &x.1)), &an, &self.params(), &self.out()?.join(format!("{}_v_{}", c.case, c.control)))
    }

    /// gene counts and transcript-unit counts of every listed sample -> <out>/count/{gene_counts,tx_counts}.csv
    pub fn run_count(&self) -> Result<String> {
        if self.samples.is_empty() {
            bail!("samples: is empty");
        }
        let an = crate::annot::Annot::from_gtf(Path::new(&self.gtf))?;
        let names: Vec<String> = self.samples.iter().map(|s| s.name.clone()).collect();
        let co = crate::count::CountOpts { strand: self.count.strand.clone(), min_overlap: self.count.min_overlap };
        let params = self.params();
        let (mut gc, mut asg) = (Vec::new(), Vec::new());
        let (mut icov, mut ipk): (Vec<Vec<crate::count::IntronCov>>, Vec<Vec<crate::count::IntronPeak>>) = (Vec::new(), Vec::new());
        let (mut ls_all, mut rep_all): (Vec<Reads>, Vec<crate::count::UnsplicedReport>) = (Vec::new(), Vec::new());
        let mut sum = String::new();
        for n in &names {
            let l = self.lsjc_of(n)?;
            let g = crate::count::gene_counts(&l, &an, &co);
            sum += &g.text(n);
            let u = crate::count::unspliced_report(&l, &an, &co);
            sum += &u.classes.text(n);
            let cov = l.coverage(3);
            let cov = CovOf::new(&l, &cov, &an);
            icov.push(crate::count::intron_coverage(&cov, &an));
            ipk.push(crate::count::intron_peaks(&cov, &an, 30, 3000, 3.0));
            sum += &format!("[{}] coverage: {} introns with coverage data, {} intronic coverage peaks (30-3000 bp, >= 3x the surrounding intron)\n", n, icov.last().unwrap().len(), ipk.last().unwrap().len());
            {
                let v = icov.last().unwrap();
                let ok: Vec<&crate::count::IntronCov> = v.iter().filter(|c| c.flank >= 20.0 && c.antisense.is_none()).collect();
                let n2 = ok.iter().filter(|c| c.inside / c.flank >= 0.2).count();
                let n5 = ok.iter().filter(|c| c.inside / c.flank >= 0.5).count();
                sum += &format!("[{}] pure introns (no exon of another isoform inside, no gene on the other strand) with flank depth >= 20: {}; coverage inside / flank >= 0.2: {} ({:.1}%), >= 0.5: {} ({:.1}%)
", n, ok.len(), n2, 100.0 * n2 as f64 / ok.len().max(1) as f64, n5, 100.0 * n5 as f64 / ok.len().max(1) as f64);
            }
            ls_all.push(l.clone());
            rep_all.push(u);
            gc.push(g);
            let (f, a) = crate::analyse(&l, &an, &params);
            sum += &f.report.text(n);
            sum += &a.text(n);
            asg.push(a);
        }
        let dir = self.out()?.join("count");
        std::fs::create_dir_all(&dir)?;
        std::fs::write(dir.join("gene_counts.csv"), crate::count::gene_matrix(&an, &names, &gc))?;
        std::fs::write(dir.join("tx_counts.csv"), crate::count::tx_matrix(&an, &names, &asg))?;
        let refs: Vec<&Reads> = ls_all.iter().collect();
        std::fs::write(dir.join("ri_candidates.csv"), crate::count::ri_table(&an, &names, &refs, &rep_all, 3.0))?;
        std::fs::write(dir.join("ri_coverage.csv"), crate::count::ri_cov_table(&an, &names, &icov, 0.2, 10.0))?;
        std::fs::write(dir.join("intron_peaks.csv"), crate::count::peak_table(&an, &names, &ipk))?;
        std::fs::write(dir.join("count_summary.txt"), &sum)?;
        Ok(sum)
    }

    /// all samples -> <out>/<name>.vgtf (+ .novel_exons.tsv)
    pub fn run_vgtf(&self) -> Result<String> {
        if self.nsjc.is_empty() {
            bail!("nsjc: is not set");
        }
        let an = crate::annot::Annot::from_gtf(Path::new(&self.gtf))?;
        let cands = vgtf::read_candidates(Path::new(&self.nsjc), &an)?;
        let mut dirs = vec![self.lsjc_dir()?];
        dirs.extend(self.lsjc_dirs.iter().map(PathBuf::from));
        let ls = reads::load_dirs(&dirs)?;
        if ls.is_empty() {
            bail!("vgtf: no .lsjc in {:?}", dirs);
        }
        eprintln!("vgtf: {} long-read samples, {} studies", ls.len(), ls.iter().map(|l| l.study.as_str()).collect::<he_hash::AHashSet<_>>().len());
        let v = vgtf::build(&ls, &an, &cands, &self.params().filter, &self.vgtf_opts())?;
        let out = self.out()?;
        std::fs::create_dir_all(&out)?;
        let name = if self.name.is_empty() { "lr".to_string() } else { self.name.clone() };
        let f = out.join(format!("{}.vgtf", name));
        vgtf::write(Path::new(&self.gtf), &v, &an, &f)?;
        vgtf::write_report(&v, &an, &out.join(format!("{}.novel_exons.tsv", name)))?;
        Ok(v.summary)
    }
}

/// Commented default project file, generated from `Proj::default()` and `KEYS`.
pub fn template() -> String {
    let mut s = String::from(
        "# long-read splicing. Steps: `scan` (BAM -> .lsjc), `compare` (case v control,\n# cascade tx -> tx_junction -> junction), `vgtf` (raw GTF + novel exons / transcripts confirmed by long reads and nsjc).\n# samples: [{name: MIont, bam: /path/MIont.bam}, ...]   (name = file stem of the .lsjc; vgtf pools all listed samples)
# lsjc_dirs: [/path/<dataset>/ont, ...]   (further folders of .lsjc read by vgtf: other datasets, e.g. <sjc root>/<dataset>/ont)\n",
    );
    let v = he_yml::yml::to_value(&Proj::default());
    let m = v.as_mapping().unwrap();
    let doc = |sec: &str, k: &str| KEYS.iter().find(|x| x.0 == sec && x.1 == k).map(|x| x.2).unwrap_or("");
    for (k, val) in m {
        let k = k.as_str().unwrap();
        if let Some(sub) = val.as_mapping() {
            s += &format!("{}:\n", k);
            for (k2, v2) in sub {
                let k2 = k2.as_str().unwrap();
                let t = he_yml::yml::to_string(v2).unwrap();
                s += &format!("  {}: {:<12} # {}\n", k2, t.trim(), doc(k, k2));
            }
        } else if val.is_sequence() {
            s += &format!("{}: []\n", k);
        } else {
            let t = he_yml::yml::to_string(val).unwrap();
            s += &format!("{}: {:<12} # {}\n", k, t.trim(), doc("", k));
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn key_table_matches_the_fields() {
        let v = he_yml::yml::to_value(&Proj::default());
        let mut have: Vec<(String, String)> = Vec::new();
        for (k, val) in v.as_mapping().unwrap() {
            let k = k.as_str().unwrap().to_string();
            if let Some(sub) = val.as_mapping() {
                for (k2, v2) in sub {
                    if !v2.is_sequence() {
                        have.push((k.clone(), k2.as_str().unwrap().to_string()));
                    }
                }
            } else if !val.is_sequence() {
                have.push((String::new(), k));
            }
        }
        let mut table: Vec<(String, String)> = KEYS.iter().map(|x| (x.0.to_string(), x.1.to_string())).collect();
        // list keys inside sections (compare.null) are documented in the table too
        table.retain(|x| !(x.0 == "compare" && x.1 == "null"));
        have.sort_unstable();
        table.sort_unstable();
        assert_eq!(have, table);
        let t = template();
        let back: Proj = he_yml::yml::from_str(&t).unwrap();
        assert_eq!(back.vgtf.min_tx_reads, 3.0);
        assert_eq!(back.filter.snap_win, 6);
    }
}
