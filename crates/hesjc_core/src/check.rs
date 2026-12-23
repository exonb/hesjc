//! `hesjc check`: the basic quality of each `.sjc` from its tables alone (with the annotation), one row per sample, and the gene-body
//! coverage of every sample. The measures are for the decision layers too: they are the sample covariates of a one-sample run
//! (quality, sex, contamination, composition).
//!
//! - scan: the record outcomes of the scan (shares of all records), paired / merged shares, read and fragment lengths, the strand;
//! - fragments (a merged pair counts 1, the mates of an unmerged pair 1/2 each; unique alignments, `genecount::simple::policy`):
//!   spliced, exonic (on the exons of one gene or several), intronic (in a gene's span, on none of its exons), intergenic,
//!   mitochondrial;
//! - genomic DNA (stranded libraries): DNA gives both strands alike, transcription one. Intergenic fragments in 10 kb bins, each
//!   bin's DNA = 2 x its smaller strand, summed: the DNA share of the fragments and exonic / DNA. DNA follows the number of
//!   genomes (cells) in the sample, so exonic / DNA is mRNA per genome, comparable between samples of one protocol (residual DNA
//!   depends on the DNase step); transcription on both strands of a bin counts as DNA, so it is an upper bound of the DNA;
//! - junctions: their reads per fragment, distinct junctions, annotated share of the reads, junctions of a single read;
//! - genes: detected at 1 / 10 / 100 fragments, the share of the top 10 / 100 genes (library complexity), ribosomal protein genes;
//! - integrity: TIN (after Wang et al. 2016; per gene, the fragment blocks' bases spread over 100 bins of its merged exons 5' -> 3',
//!   100 x exp(entropy) / 100) over the 1000 most expressed genes of >= 1 kb with >= 200 fragments (quartiles), the 3' bias (per
//!   gene log2 of the last fifth over the first fifth, median), the mean gene-body profile (`<out>_genebody.csv`);
//! - sex: XIST against the chrY genes, per million assigned fragments;
//! - contamination by other tissues: marker panels per million assigned (`PANELS`); a panel that stands out of the run (robust z > 3
//!   on log2(cpm + 1), >= 50 cpm, a run of >= 4 samples) is flagged `contam_<tissue>`. Atrial markers are also induced in failing
//!   ventricles, blood in a poorly perfused one: the flag says where to look;
//! - alleles (a `snp_fasta` scan): mismatch rate, sites, heterozygous share at depth >= 20, low-share sites (5-20% at depth >= 50:
//!   another individual's RNA), transitions and A>G / T>C (RNA editing) among the sites; over several samples the closest genotype
//!   (a much closer one than usual: the same individual, a swap or a duplicate).
//!
//! Flags: absolute limits of one sample (`low_used`, `tin_low` < 30, ...), and run outliers (robust z beyond 3 on the bad side of the
//! run's median: `tin_outlier`, `mito_outlier`, ...; contamination `contam_<tissue>`; `genotype_twin`).
use crate::genecount::simple::{policy, union_exons};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::outcome;
use crate::indexer::sjc::{LibType, Sjc};
use crate::posmodel::tpos;
use anyhow::Result;
use he_hash::AHashMap;
use std::io::Write;
use std::path::Path;

const BINS: usize = 100;
const TIN_GENES: usize = 1000;
const TIN_MIN_FRAGS: f64 = 200.0;
const TIN_MIN_LEN: i64 = 1000;
/// marker genes of tissues that contaminate others (human names; the mouse ones where they differ; compared case-blind)
pub const PANELS: [(&str, &[&str]); 7] = [
    ("blood", &["HBB", "HBA1", "HBA2", "HBD", "HBB-BS", "HBB-BT", "HBA-A1", "HBA-A2"]),
    ("adipose", &["ADIPOQ", "PLIN1", "LEP", "CIDEA", "CIDEC"]),
    ("atrium", &["MYL7", "SLN", "NPPA", "MYL4"]),
    ("pancreas", &["PRSS1", "CELA3A", "CPA1", "CTRB2", "PRSS2"]),
    ("lung", &["SFTPC", "SFTPB", "SCGB1A1"]),
    ("liver", &["ALB", "APOA2", "AHSG", "FGB"]),
    ("skeletal_muscle", &["MYH1", "MYH2", "MYLPF", "MYH4"]),
];
const Y_GENES: [&str; 7] = ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y"];

/// One measure of a row.
#[derive(Clone, Debug)]
pub enum V {
    /// a number and its decimals
    F(f64, usize),
    I(u64),
    S(String),
}

impl V {
    fn text(&self) -> String {
        match self {
            V::F(x, d) if x.is_finite() => format!("{x:.d$}"),
            V::F(..) => String::new(),
            V::I(x) => x.to_string(),
            V::S(s) => s.clone(),
        }
    }
    fn f(&self) -> f64 {
        match self {
            V::F(x, _) => *x,
            V::I(x) => *x as f64,
            V::S(_) => f64::NAN,
        }
    }
}

/// One sample: its measures (column, value) in the order of the table, its flags and its mean gene-body profile.
#[derive(Clone, Debug, Default)]
pub struct Check {
    pub sample: String,
    pub cols: Vec<(String, V)>,
    pub flags: Vec<String>,
    pub profile: Vec<f64>,
}

impl Check {
    fn put(&mut self, k: &str, v: V) {
        self.cols.push((k.to_string(), v));
    }
    pub fn get(&self, k: &str) -> f64 {
        self.cols.iter().find(|c| c.0 == k).map_or(f64::NAN, |c| c.1.f())
    }
    fn set(&mut self, k: &str, v: V) {
        match self.cols.iter_mut().find(|c| c.0 == k) {
            Some(c) => c.1 = v,
            None => self.put(k, v),
        }
    }
}

fn meta_value(meta: &str, key: &str, field: &str) -> String {
    // `  key: {mode: 150, median: 150, ...}` -> the field; `  key: 0.4067` -> "0.4067"
    for l in meta.lines() {
        let l = l.trim();
        if let Some(v) = l.strip_prefix(&format!("{key}:")) {
            let v = v.trim();
            if let Some(i) = v.find(&format!("{field}:")) {
                return v[i + field.len() + 1..].split([',', '}']).next().unwrap_or("").trim().to_string();
            }
            return v.to_string();
        }
    }
    String::new()
}

fn quantile(v: &[f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    s[((s.len() - 1) as f64 * q).round() as usize]
}

/// bin of the genomic-DNA estimate
const DNA_BIN: i64 = 10_000;

fn overlaps(u: &[(i64, i64)], s: i64, e: i64) -> bool {
    let i = u.partition_point(|x| x.1 <= s);
    i < u.len() && u[i].0 < e
}

fn bare(name: &str) -> String {
    name.trim_matches('"').to_ascii_uppercase()
}

fn is_ribo_protein(n: &str) -> bool {
    // RPL / RPS followed by a number (RPL10A, RPS4X), not RPS6KA1 etc.
    let n = n.as_bytes();
    n.len() > 3 && (n.starts_with(b"RPL") || n.starts_with(b"RPS")) && n[3].is_ascii_digit() && !n.windows(1).skip(3).any(|w| w[0] == b'K')
}

/// One sample's measures (no genotype comparison).
pub fn check_one(db: &JcDb, s: &Sjc, lib: LibType, unions: &[Vec<(i64, i64)>], names: &[String]) -> Check {
    let pol = policy(lib);
    let n = db.genes.len();
    let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| db.chrom_id(nm)).collect();
    let mito: Vec<bool> = s.refs.iter().map(|(nm, _)| matches!(nm.as_str(), "chrM" | "MT" | "M" | "chrMT")).collect();
    let mut cnt = vec![0.0f64; n];
    let mut cov = vec![0f32; n * BINS];
    let (mut tot, mut spl, mut exo, mut amb_w, mut intr, mut inter, mut mt): (f64, f64, f64, f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut jt, mut ja): (f64, f64) = (0.0, 0.0);
    let mut juncs: AHashMap<(u32, u32, u32), f64> = AHashMap::new();
    // intergenic fragments of a stranded library per (chromosome, 10 kb bin): (+, -)
    let mut dna_bins: AHashMap<(u32, i64), (f64, f64)> = AHashMap::new();
    let mut add_frag = |cid: Option<u32>, is_mt: bool, blocks: &[(i64, i64)], req: Option<u8>, w: f64, spliced: bool| {
        tot += w;
        if spliced {
            spl += w;
        }
        if is_mt {
            mt += w;
            return;
        }
        let Some(cid) = cid else {
            inter += w;
            return;
        };
        let (mut found, mut amb, mut in_span): (Option<u32>, bool, bool) = (None, false, false);
        for &(a, b) in blocks {
            for g in db.genes_overlapping(cid, a, b) {
                in_span = true;
                let gi = g as usize;
                if req.map_or(true, |st| st == db.genes[gi].strand) && overlaps(&unions[gi], a, b) {
                    match found {
                        None => found = Some(g),
                        Some(f) if f == g => {}
                        Some(_) => amb = true,
                    }
                }
            }
        }
        match found {
            Some(g) => {
                exo += w;
                if amb {
                    amb_w += w;
                    return;
                }
                let gi = g as usize;
                cnt[gi] += w;
                // the block's bases spread over the transcript bins it covers
                let minus = db.genes[gi].strand == b'-';
                for &(a, b) in blocks {
                    let (t0, t1) = (tpos(&unions[gi], minus, a), tpos(&unions[gi], minus, b));
                    let (lo, hi) = (t0.min(t1), t0.max(t1));
                    let (b0, b1) = (((lo * BINS as f64) as usize).min(BINS - 1), ((hi * BINS as f64) as usize).min(BINS - 1));
                    let per = (w * (b - a) as f64 / (b1 - b0 + 1) as f64) as f32;
                    for x in &mut cov[gi * BINS + b0..=gi * BINS + b1] {
                        *x += per;
                    }
                }
            }
            None if in_span => intr += w,
            None => {
                inter += w;
                if let (Some(st), Some(&(a, _))) = (req, blocks.first()) {
                    let e = dna_bins.entry((cid, a / DNA_BIN)).or_insert((0.0, 0.0));
                    if st == b'+' {
                        e.0 += w;
                    } else {
                        e.1 += w;
                    }
                }
            }
        }
    };
    for (k, c, req) in pol.iter_splice(s) {
        let w = c as f64 * if s.paired && !k.merged() { 0.5 } else { 1.0 };
        let r = k.ref_id as usize;
        let cid = cids.get(r).copied().flatten();
        for &(js, je) in &k.j {
            jt += w;
            *juncs.entry((k.ref_id, js, je)).or_insert(0.0) += w;
            if let Some(cid) = cid {
                let st = req.or(k.xs_strand());
                if matches!(db.classify(cid, js as i64, je as i64, st.unwrap_or(b'.')), crate::indexer::jcdb::JClass::Annotated) {
                    ja += w;
                }
            }
        }
        add_frag(cid, mito.get(r).copied().unwrap_or(false), &k.blocks(), req, w, true);
    }
    for (k, c, req) in pol.iter_exon(s) {
        let w = c as f64 * if s.paired && !k.merged() { 0.5 } else { 1.0 };
        let r = k.ref_id as usize;
        add_frag(cids.get(r).copied().flatten(), mito.get(r).copied().unwrap_or(false), &[(k.start0 as i64, k.end0())], req, w, false);
    }
    let assigned: f64 = cnt.iter().sum();
    let pm = |x: f64| if assigned > 0.0 { x / assigned * 1e6 } else { f64::NAN };
    let by_names = |want: &[&str]| -> f64 { (0..n).filter(|&g| want.iter().any(|w| names[g] == *w)).map(|g| cnt[g]).sum() };
    // integrity over the most expressed long genes
    let len: Vec<i64> = unions.iter().map(|u| u.iter().map(|x| x.1 - x.0).sum()).collect();
    let mut order: Vec<usize> = (0..n).filter(|&g| len[g] >= TIN_MIN_LEN && cnt[g] >= TIN_MIN_FRAGS).collect();
    order.sort_by(|&a, &b| (cnt[b] / len[b] as f64).total_cmp(&(cnt[a] / len[a] as f64)));
    order.truncate(TIN_GENES);
    let (mut tins, mut bias) = (Vec::new(), Vec::new());
    let mut profile = vec![0.0f64; BINS];
    for &g in &order {
        let c = &cov[g * BINS..(g + 1) * BINS];
        let t: f64 = c.iter().map(|&x| x as f64).sum();
        if t <= 0.0 {
            continue;
        }
        let h: f64 = c.iter().filter(|&&x| x > 0.0).map(|&x| { let p = x as f64 / t; -p * p.ln() }).sum();
        tins.push(100.0 * h.exp() / BINS as f64);
        let (a, b): (f64, f64) = (c[..BINS / 5].iter().map(|&x| x as f64).sum(), c[BINS - BINS / 5..].iter().map(|&x| x as f64).sum());
        bias.push(((b + 1.0) / (a + 1.0)).log2());
        for (p, &x) in profile.iter_mut().zip(c) {
            *p += x as f64 / t;
        }
    }
    if !tins.is_empty() {
        let k = tins.len() as f64;
        profile.iter_mut().for_each(|p| *p = *p / k * BINS as f64);
    }
    // genes
    let mut sorted: Vec<f64> = cnt.clone();
    sorted.sort_by(|a, b| b.total_cmp(a));
    let top = |k: usize| sorted.iter().take(k).sum::<f64>() / assigned.max(1.0);
    let ribo: f64 = (0..n).filter(|&g| is_ribo_protein(&names[g])).map(|g| cnt[g]).sum();
    let xist = pm(by_names(&["XIST"]));
    let ychr = pm(by_names(&Y_GENES));
    let sex = if xist.is_nan() || (xist < 5.0 && ychr < 5.0) {
        "?"
    } else if ychr >= 10.0 * xist.max(0.5) {
        "M"
    } else if xist >= 10.0 * ychr.max(0.5) {
        "F"
    } else {
        "mixed"
    };
    let st = &s.stats;
    let rec = st.n_records.max(1) as f64;
    let (ag, dg) = s.strand();
    let mut c = Check { sample: s.sample.clone(), profile, ..Default::default() };
    let sh = |x: f64| V::F(x, 4);
    c.put("records", V::I(st.n_records));
    for (o, key) in [
        (outcome::USED, "used_share"),
        (outcome::NOT_NH_1, "multi_share"),
        (outcome::SECONDARY, "secondary_share"),
        (outcome::SUPPL, "supplementary_share"),
        (outcome::CLIPPED, "clipped_share"),
        (outcome::INDEL, "indel_share"),
        (outcome::NOT_EXPECTED_CIGAR, "cigar_dropped_share"),
        (outcome::NOT_PAIRED, "not_paired_share"),
        (outcome::UNMAPPED, "unmapped_share"),
        (outcome::MATE_MERGED, "mates_merged_share"),
    ] {
        c.put(key, sh(st.outcomes[o] as f64 / rec));
    }
    c.put("paired_share", sh(st.n_paired as f64 / rec));
    c.put("read_len_median", V::S(meta_value(&s.meta, "read_length", "median")));
    c.put("frag_len_median", V::S(meta_value(&s.meta, "fragment_length_merged", "median")));
    c.put("frag_len_mode", V::S(meta_value(&s.meta, "fragment_length_merged", "mode")));
    c.put("strand_agree", sh(ag as f64 / (ag + dg).max(1) as f64));
    c.put("lib_type", V::S(lib.name().to_string()));
    c.put("fragments", V::F(tot, 0));
    c.put("spliced_share", sh(spl / tot.max(1.0)));
    c.put("exonic", sh(exo / tot.max(1.0)));
    c.put("ambiguous_genes", sh(amb_w / tot.max(1.0)));
    c.put("intronic", sh(intr / tot.max(1.0)));
    c.put("intergenic", sh(inter / tot.max(1.0)));
    c.put("mito", sh(mt / tot.max(1.0)));
    let dna: f64 = dna_bins.values().map(|&(p, m)| 2.0 * p.min(m)).sum();
    let stranded = lib != LibType::Unstranded;
    c.put("dna_share", if stranded { V::F(dna / tot.max(1.0), 6) } else { V::S("NA".into()) });
    c.put("exonic_per_dna", if stranded && dna > 0.0 { V::F(exo / dna, 1) } else { V::S("NA".into()) });
    c.put("junction_reads_per_fragment", sh(jt / tot.max(1.0)));
    c.put("distinct_junctions", V::I(juncs.len() as u64));
    c.put("annot_junc_reads", sh(ja / jt.max(1.0)));
    c.put("single_read_junctions", sh(juncs.values().filter(|&&x| x <= 1.0).count() as f64 / juncs.len().max(1) as f64));
    c.put("assigned", V::F(assigned, 0));
    for k in [1.0, 10.0, 100.0] {
        c.put(&format!("genes_ge{k}"), V::I(cnt.iter().filter(|&&x| x >= k).count() as u64));
    }
    c.put("top10_share", sh(top(10)));
    c.put("top100_share", sh(top(100)));
    c.put("ribo_protein_share", sh(ribo / assigned.max(1.0)));
    c.put("tin_genes", V::I(tins.len() as u64));
    c.put("tin_q25", V::F(quantile(&tins, 0.25), 1));
    c.put("tin_median", V::F(quantile(&tins, 0.5), 1));
    c.put("tin_q75", V::F(quantile(&tins, 0.75), 1));
    c.put("bias_3p_log2", V::F(quantile(&bias, 0.5), 3));
    c.put("xist_cpm", V::F(xist, 1));
    c.put("chry_cpm", V::F(ychr, 1));
    c.put("sex", V::S(sex.to_string()));
    for (p, g) in PANELS.iter() {
        c.put(&format!("contam_{p}_cpm"), V::F(pm(by_names(g)), 1));
    }
    // alleles
    let (mut mm, mut sites, mut d20, mut het, mut low, mut ts, mut agt, mut called) = (f64::NAN, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    if let Some((spec, tab)) = &s.alleles {
        mm = 100.0 * spec.mismatches as f64 / spec.bases.max(1) as f64;
        {
            let v: Vec<hesjc_sjc::Site> = tab.iter().map(|x| x.0).collect();
            sites = v.len() as u64;
            for x in &v {
                let (d, alt) = (x.depth(), x.alt());
                let f = alt as f64 / d.max(1) as f64;
                if d >= 20 {
                    d20 += 1;
                    if (0.3..=0.7).contains(&f) {
                        het += 1;
                    }
                }
                if d >= 50 && (0.05..0.2).contains(&f) {
                    low += 1;
                }
                if d >= 10 && f >= 0.1 {
                    // the main alternative base; transitions A<->G, C<->T (codes A0 C1 G2 T3)
                    let top = (0..4u8).filter(|&b| b != x.refb).max_by_key(|&b| x.n[b as usize]).unwrap_or(0);
                    called += 1;
                    if matches!((x.refb, top), (0, 2) | (2, 0) | (1, 3) | (3, 1)) {
                        ts += 1;
                    }
                    if matches!((x.refb, top), (0, 2) | (3, 1)) {
                        agt += 1;
                    }
                }
            }
        }
    }
    c.put("mismatch_pct", V::F(mm, 4));
    c.put("allele_sites", V::I(sites));
    c.put("sites_depth20", V::I(d20));
    c.put("het_share", V::F(if d20 > 0 { het as f64 / d20 as f64 } else { f64::NAN }, 4));
    c.put("low_share_sites", V::I(low));
    c.put("transition_share", V::F(if called > 0 { ts as f64 / called as f64 } else { f64::NAN }, 4));
    c.put("a_to_g_share", V::F(if called > 0 { agt as f64 / called as f64 } else { f64::NAN }, 4));
    c.put("nearest", V::S(String::new()));
    c.put("nearest_disc", V::F(f64::NAN, 4));
    c.put("median_disc", V::F(f64::NAN, 4));
    // flags of one sample
    let rules: [(bool, &str); 8] = [
        (c.get("used_share") < 0.5, "low_used"),
        (c.get("multi_share") > 0.3, "multi_mapped"),
        (c.get("mito") > 0.6, "mito_high"),
        (c.get("tin_median") < 30.0, "tin_low"),
        (c.get("bias_3p_log2").abs() > 1.0, "positional_bias"),
        (c.get("intergenic") > 0.15, "intergenic_high"),
        (c.get("top100_share") > 0.6, "low_complexity"),
        (sex == "mixed", "sex_mixed"),
    ];
    c.flags = rules.iter().filter(|r| r.0).map(|r| r.1.to_string()).collect();
    c
}

/// Every sample, with the run-level flags (contamination outliers; with allele tables the closest genotype of each sample).
/// What `check_one` needs of the annotation, once per run: each gene's exon union and its bare name.
pub struct CheckPrep {
    pub unions: Vec<Vec<(i64, i64)>>,
    pub names: Vec<String>,
}

impl CheckPrep {
    pub fn new(db: &JcDb) -> CheckPrep {
        CheckPrep { unions: he_par::map(&db.genes, |g| union_exons(&g.exons)), names: db.genes.iter().map(|g| bare(&g.name)).collect() }
    }
    /// The check of one opened scan (`check_one`), e.g. its `tin_median`.
    pub fn of(&self, db: &JcDb, s: &Sjc, lib: LibType) -> Check {
        check_one(db, s, lib, &self.unions, &self.names)
    }
}

pub fn check(db: &JcDb, paths: &[&Path], lib: Option<LibType>) -> Result<Vec<Check>> {
    let unions: Vec<Vec<(i64, i64)>> = he_par::map(&db.genes, |g| union_exons(&g.exons));
    let names: Vec<String> = db.genes.iter().map(|g| bare(&g.name)).collect();
    let mut out: Vec<Check> = he_par::map(paths, |p| -> Result<Check> {
            let s = crate::indexer::sjc::open(p)?;
            let (a, d) = s.strand();
            let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
            Ok(check_one(db, &s, l, &unions, &names))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    if out.len() >= 4 {
        for (p, _) in PANELS.iter() {
            let key = format!("contam_{p}_cpm");
            let v: Vec<f64> = out.iter().map(|c| (c.get(&key) + 1.0).log2()).collect();
            let med = quantile(&v, 0.5);
            let mad = 1.4826 * quantile(&v.iter().map(|x| (x - med).abs()).collect::<Vec<_>>(), 0.5);
            for (c, x) in out.iter_mut().zip(&v) {
                if (x - med) / mad.max(0.25) > 3.0 && c.get(&key) >= 50.0 {
                    c.flags.push(format!("contam_{p}"));
                }
            }
        }
    }
    // quality measures that stand out of the run (robust z beyond 3 on the bad side)
    if out.len() >= 4 {
        for (key, low_bad, flag) in [("tin_median", true, "tin_outlier"), ("used_share", true, "used_outlier"), ("exonic", true, "exonic_outlier"), ("mito", false, "mito_outlier"), ("intergenic", false, "intergenic_outlier"), ("mismatch_pct", false, "mismatch_outlier")] {
            let v: Vec<f64> = out.iter().map(|c| c.get(key)).collect();
            let ok: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
            if ok.len() < 4 {
                continue;
            }
            let med = quantile(&ok, 0.5);
            let mad = 1.4826 * quantile(&ok.iter().map(|x| (x - med).abs()).collect::<Vec<_>>(), 0.5);
            for (c, x) in out.iter_mut().zip(&v) {
                let z = (x - med) / mad.max(1e-9 + 0.02 * med.abs());
                if (low_bad && z < -3.0) || (!low_bad && z > 3.0) {
                    c.flags.push(flag.into());
                }
            }
        }
    }
    let with_alleles: Vec<usize> = (0..paths.len()).filter(|&i| out[i].get("mismatch_pct").is_finite()).collect();
    if with_alleles.len() >= 2 {
        let ps: Vec<&Path> = with_alleles.iter().map(|&i| paths[i]).collect();
        let m = crate::indexer::sjc::genotype::matrix(&ps, 10, 0.15)?;
        // genotype calls: 0 ref (< 0.05), 1 het (0.2..0.8), 2 hom (>= 0.9), none otherwise or below depth 10
        let call = |a: u32, d: u32| -> Option<u8> {
            if d < 10 {
                return None;
            }
            let f = a as f64 / d as f64;
            if f < 0.05 {
                Some(0)
            } else if (0.2..=0.8).contains(&f) {
                Some(1)
            } else if f >= 0.9 {
                Some(2)
            } else {
                None
            }
        };
        let g: Vec<Vec<Option<u8>>> = m.cells.iter().map(|row| row.iter().map(|&(a, d, _)| call(a, d)).collect()).collect();
        // sites non-reference in every called sample say nothing of who is who
        let keep: Vec<bool> = g.iter().map(|r| !r.iter().flatten().all(|&x| x == 2)).collect();
        let k = with_alleles.len();
        let disc = |i: usize, j: usize| -> f64 {
            let (mut same, mut diff) = (0usize, 0usize);
            for (r, row) in g.iter().enumerate() {
                if let (true, Some(a), Some(b)) = (keep[r], row[i], row[j]) {
                    if a > 0 || b > 0 {
                        if a == b {
                            same += 1;
                        } else {
                            diff += 1;
                        }
                    }
                }
            }
            diff as f64 / (same + diff).max(1) as f64
        };
        let d: Vec<Vec<f64>> = he_par::map_range(k, |i| (0..k).map(|j| if i == j { f64::NAN } else { disc(i, j) }).collect());
        for i in 0..k {
            let (j, best) = (0..k).filter(|&j| j != i).map(|j| (j, d[i][j])).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap_or((i, f64::NAN));
            let o = &mut out[with_alleles[i]];
            o.set("nearest", V::S(m.samples[j].clone()));
            o.set("nearest_disc", V::F(best, 4));
            o.set("median_disc", V::F(quantile(&d[i].iter().copied().filter(|x| x.is_finite()).collect::<Vec<_>>(), 0.5), 4));
        }
        // a pair far closer than the run's usual nearest distance
        let typical = quantile(&with_alleles.iter().map(|&i| out[i].get("nearest_disc")).collect::<Vec<_>>(), 0.5);
        for &i in &with_alleles {
            if out[i].get("nearest_disc") < 0.3 * typical {
                out[i].flags.push("genotype_twin".into());
            }
        }
    }
    Ok(out)
}

/// The table (CSV, one row per sample) and the gene-body profiles (CSV) (`profile`: sample x 100 bins, mean coverage 1 = flat).
pub fn write(w: &mut impl Write, profile: Option<&mut dyn Write>, rows: &[Check]) -> Result<()> {
    let Some(first) = rows.first() else { return Ok(()) };
    write!(w, "sample")?;
    for (k, _) in &first.cols {
        write!(w, ",{k}")?;
    }
    writeln!(w, ",flags")?;
    for c in rows {
        write!(w, "{}", c.sample)?;
        for (_, v) in &c.cols {
            write!(w, ",{}", v.text())?;
        }
        writeln!(w, ",{}", c.flags.join(";"))?;
    }
    if let Some(p) = profile {
        write!(p, "sample")?;
        for b in 0..BINS {
            write!(p, ",b{b}")?;
        }
        writeln!(p)?;
        for c in rows {
            write!(p, "{}", c.sample)?;
            for x in &c.profile {
                write!(p, ",{x:.4}")?;
            }
            writeln!(p)?;
        }
    }
    Ok(())
}
