//! The settings of hesjc (`hesjc:` section of a project file; `--set key=value`): the scan and the search for novel exons. The table
//! `KEYS` is the one source of the keys, their defaults and what they do (`hesjc params`, `hesjc template`); a test checks every
//! default against `Settings::default()`.
use crate::feat::FeatParams;
use crate::indexer::sjc::{LibType, ScanOpts, SnpOpts};
use anyhow::{anyhow, bail, Result};

use he_template::{k, Group, Key};

/// Every key of the `hesjc:` section.
pub static KEYS: &[Group] = &[
    Group {
        title: "scan",
        doc: "",
        keys: &[
            k!("threads", "0", "threads of the run (0 = every core)"),
            k!("scan_concurrency", "0", "samples scanned at once (0 = as many as the memory holds)"),
            k!("mate_merge", "true", "merge overlapping clean mate pairs into fragments"),
            k!("pairs", "false", "also record the pair section: every clean mate pair on one reference that is not merged, once (pair-level counts as DEXSeq's counter; a file 10 - 50 % larger, the more the shorter the reads; `hesjc scan pairs` adds it later)"),
            k!("multi", "false", "also record the multi-set table: every distinct set of places of the multi-mapped reads with its read count, so the gene EM splits each read over its own places instead of counting it at its primary (bulk short reads; a file about a third larger)"),
            k!("compress", "true", "entropy-coded columns in the .sjc blocks where they are smaller (a smaller file, a little slower to write; false = the plain column forms; the same format, read alike)"),
            k!("sjc_only", "false", "no BAM files: every sample is read from its stored .sjc (the cache or sjc_dir must be given)"),
            k!("snp_fasta", "", "count the alleles against this reference fasta (with its .fai; the one of the alignments): the .sjc keeps the A/C/G/T counts of every position with non-reference bases (empty = off)"),
            k!(adv "snp_min_q", "20", "allele counts: lowest base quality"),
            k!(adv "snp_trim", "3", "allele counts: bases left out at both ends of every aligned block"),
            k!(adv "snp_min_alt", "2", "allele counts: non-reference bases for a position to be kept"),
            k!(adv "snp_links", "false", "allele counts: also keep, at every kept site, the non-reference reads of each mate-level pattern (allele-specific splicing)"),
        ],
    },
    Group {
        title: "novel exons (hesjc novel)",
        doc: "",
        keys: &[
            k!("read_length", "150", "read length (novel exons: anchors)"),
            k!(adv "novel_evidence", "false", "no effect, kept for older files: `hesjc novel` reads the .sjc files directly"),
            k!(adv "feat_min_reads", "1", "novel exons: reads of a junction to count it"),
            k!(adv "feat_site_win", "30", "novel exons: window around a splice site (bases)"),
            k!(adv "feat_noise_ratio", "0.05", "novel exons: share of the site's reads below which a junction is noise"),
            k!(adv "novel_min_reads", "3", "novel exon candidates: junction reads on each side"),
            k!(adv "novel_max_len", "2000", "novel exon candidates: longest exon"),
            k!(adv "novel_flank", "200", "novel exon candidates: flank of the coverage test (bases)"),
            k!(adv "novel_fold", "3", "novel exon candidates: coverage over the flanks for a peak"),
            k!(adv "novel_min_depth", "2", "novel exon candidates: mean depth of a peak"),
            k!(adv "novel_min_samples", "1", "novel exon candidates: samples with the junctions"),
            k!(adv "microexon_len", "51", "exons up to this length (bp) are microexons"),
            k!(adv "feat_lib", "auto", "library type of the evidence: auto (from the scan) | fr-unstranded | fr-firststrand | fr-secondstrand"),
            k!(adv "feat_strand_check", "true", "check the junction strand against the annotation"),
        ],
    },
];

pub fn find(key: &str) -> Option<&'static Key> {
    he_template::find(KEYS, key)
}

/// Settings of a hesjc run.
#[derive(Clone, Debug)]
pub struct Settings {
    pub threads: usize,
    pub scan_conc: usize,
    pub scan: ScanOpts,
    /// the allele rules (`scan.snp` is these with `snp_fasta` set)
    pub snp: SnpOpts,
    pub sjc_only: bool,
    /// Huffman forms in the written blocks (`hesjc_sjc::set_compress`, applied by `set`)
    pub compress: bool,
    pub read_length: i64,
    pub feat: FeatParams,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(8),
            scan_conc: 0,
            scan: ScanOpts::default(),
            snp: SnpOpts::new(Default::default()),
            sjc_only: false,
            compress: true,
            read_length: 150,
            feat: FeatParams::default(),
        }
    }
}

fn pb(v: &str) -> Result<bool> {
    match v.to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "on" => Ok(true),
        "0" | "false" | "no" | "off" => Ok(false),
        _ => bail!("not a boolean: {}", v),
    }
}
fn pf(v: &str) -> Result<f64> {
    v.parse::<f64>().map_err(|_| anyhow!("not a number: {}", v))
}
fn pi(v: &str) -> Result<i64> {
    v.parse::<i64>().map_err(|_| anyhow!("not an integer: {}", v))
}

impl Settings {
    /// Is `key` a hesjc key?
    pub fn knows(key: &str) -> bool {
        find(&key.trim().replace('-', "_")).is_some()
    }

    /// Apply one key. Ok(false): not a hesjc key (skipped: the project file is shared with other programs).
    pub fn set(&mut self, key: &str, v: &str) -> Result<bool> {
        let k = key.trim().replace('-', "_");
        let v = v.trim();
        if find(&k).is_none() {
            return Ok(false);
        }
        match k.as_str() {
            "threads" => {
                let t = pi(v)?.max(0) as usize;
                if t > 0 {
                    self.threads = t;
                }
            }
            "scan_concurrency" => self.scan_conc = pi(v)?.max(0) as usize,
            "mate_merge" => self.scan.mate_merge = pb(v)?,
            "pairs" => self.scan.pairs = pb(v)?,
            "multi" => self.scan.multi = pb(v)?,
            "sjc_only" => self.sjc_only = pb(v)?,
            "compress" => {
                self.compress = pb(v)?;
                crate::indexer::sjc::set_compress(self.compress);
            }
            "snp_fasta" => self.snp.fasta = v.into(),
            "snp_min_q" => self.snp.min_q = pi(v)?.clamp(0, 93) as u8,
            "snp_trim" => self.snp.trim = pi(v)?.clamp(0, 255) as u8,
            "snp_min_alt" => self.snp.min_alt = pi(v)?.max(1) as u32,
            "snp_links" => self.snp.links = pb(v)?,
            "read_length" => self.read_length = pi(v)?,
            "novel_evidence" => {}
            "feat_min_reads" => self.feat.min_reads = pf(v)?,
            "feat_site_win" => self.feat.site_win = pi(v)?,
            "feat_noise_ratio" => self.feat.noise_ratio = pf(v)?,
            "novel_min_reads" => self.feat.novel_min_reads = pf(v)?,
            "novel_max_len" => self.feat.novel_max_len = pi(v)?,
            "novel_flank" => self.feat.novel_flank = pi(v)?,
            "novel_fold" => self.feat.novel_fold = pf(v)?,
            "novel_min_depth" => self.feat.novel_min_depth = pf(v)?,
            "novel_min_samples" => self.feat.novel_min_samples = pi(v)? as u32,
            "microexon_len" => self.feat.microexon_len = pi(v)?,
            "feat_lib" => self.feat.lib = if v.eq_ignore_ascii_case("auto") { None } else { Some(LibType::parse(v).ok_or_else(|| anyhow!("unknown feat_lib {}", v))?) },
            "feat_strand_check" => self.feat.strand_check = pb(v)?,
            _ => bail!("hesjc key '{}' is listed in settings.rs but not handled by Settings::set", key),
        }
        self.scan.snp = (!self.snp.fasta.as_os_str().is_empty()).then(|| self.snp.clone());
        Ok(true)
    }

    /// Apply `key=value` strings; a key hesjc does not know is an error here (the command line is hesjc's own).
    pub fn set_all(&mut self, kv: &[String]) -> Result<()> {
        for s in kv {
            let (k, v) = s.split_once('=').ok_or_else(|| anyhow!("expected key=value, got '{}'", s))?;
            if !self.set(k, v)? {
                bail!("unknown hesjc key '{}'; known: {}", k, he_template::names(KEYS).join(", "));
            }
        }
        Ok(())
    }

    /// The `hesjc:` section of a project file as a template: the keys with their defaults and what they do (`full`: also the fine
    /// tuning ones).
    pub fn template(full: bool) -> String {
        let mut t = String::from("# ---- hesjc: BAM -> .sjc scans and the search for novel exons (the other sections belong to other programs)
");
        he_template::section(&mut t, "hesjc", "", true, full, false, KEYS);
        t
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// every default of the table is the code's default: setting it changes nothing
    #[test]
    fn table_defaults_are_the_code_defaults() {
        let d = Settings::default();
        for k in he_template::keys(KEYS) {
            let mut s = Settings::default();
            assert!(s.set(k.key, k.value).unwrap(), "{}", k.key);
            if k.key == "threads" {
                continue;
            }
            assert_eq!(format!("{:?}", s), format!("{:?}", d), "default of {}", k.key);
        }
        assert!(!Settings::default().set("fusion_fdr", "0.1").unwrap());
    }
}
