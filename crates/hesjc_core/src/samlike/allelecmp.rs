//! Two `.sjc` files of the same reads (two aligners, two versions of one) compared at their heterozygous-looking sites: how the
//! reads of each allele are kept by A and by B (reference bias, lost alt reads), by the number of other such sites within a read
//! (a read over several variants is the hard case), and, with the sample's genotypes, by what the DNA says the site is.
//!
//! A site is heterozygous-looking when both files together show >= 40 reads of its reference and main other base, that base in
//! 25-75 % of them, and those two bases in >= 90 % of all reads. A position in one file's allele table only (the other had fewer
//! than 2 non-reference reads there) takes the other file's reference reads, so its missing alt reads show as lost.
use crate::indexer::sjc::Sjc;
use anyhow::{Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::Path;

/// what the DNA says of a site: 0 no variant there (or not in the genotypes), 1 heterozygous for this base, 2 homozygous for it,
/// 3 another variant (other base, indel)
const DNA: [&str; 4] = ["dna_ref", "dna_het", "dna_hom", "dna_other"];

/// counts of one file at one position: reference base, A C G T
type Counts = (u8, [u32; 4]);

fn chrom_key(c: &str) -> String {
    c.trim_start_matches("chr").to_string()
}

fn table(p: &Path) -> Result<HashMap<(String, u32), Counts>> {
    let s = Sjc::open(p).with_context(|| format!("open {}", p.display()))?;
    let (_, t) = s.alleles.as_ref().with_context(|| format!("{}: no allele table (scan with snp_fasta)", p.display()))?;
    Ok(t.iter().map(|(k, _)| ((chrom_key(&s.refs[k.ref_id as usize].0), k.pos), (k.refb, k.n))).collect())
}

/// genotypes: `CHROM POS REF ALT GT` per line (as `bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n'`), 1-based
fn genotypes(p: &Path) -> Result<HashMap<(String, u32), (u8, u8)>> {
    let t = std::fs::read_to_string(p).with_context(|| format!("read {}", p.display()))?;
    let base = |s: &str| match s {
        "A" => Some(0u8),
        "C" => Some(1),
        "G" => Some(2),
        "T" => Some(3),
        _ => None,
    };
    let mut m = HashMap::new();
    for l in t.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 5 {
            continue;
        }
        let Ok(pos) = f[1].parse::<u32>() else { continue };
        let alts: Vec<&str> = f[3].split(',').collect();
        let gt: Vec<usize> = f[4].split(['|', '/']).filter_map(|x| x.parse().ok()).collect();
        let snv = f[2].len() == 1;
        let al: Vec<Option<u8>> = gt.iter().map(|&g| if g == 0 { None } else { alts.get(g - 1).and_then(|a| if snv { base(a) } else { None }) }).collect();
        // (alt base, 1 het / 2 hom / 3 other); 255: no alt
        let v = match (gt.as_slice(), al.as_slice()) {
            ([0, 0], _) => (255, 0),
            ([a, b], [x, y]) if a != b && (*a == 0 || *b == 0) => match x.or(*y) {
                Some(c) => (c, 1),
                None => (255, 3),
            },
            ([a, b], [Some(x), _]) if a == b => (*x, 2),
            _ => (255, 3),
        };
        m.insert((chrom_key(f[0]), pos - 1), v);
    }
    Ok(m)
}

struct Row {
    chrom: String,
    pos: u32,
    alt: u8,
    /// reference and alt reads of A and B; whether each file has the position
    n: [u32; 4],
    has: [bool; 2],
    nb: usize,
    dna: usize,
}

/// Write `out.summary.csv` (a row per class: all, nb0 .. nb3+ (other sites within `window`), and per DNA class with `truth`) and
/// `out.sites.csv` (`chrom,pos,alt,class,...`, pos 0-based: the input of `dev bamcmp`). With `truth`, only sites inside the
/// span of each chromosome the truth covers are kept, so a truth file still being fetched gives an exact partial answer.
pub fn allelecmp(a: &Path, b: &Path, truth: Option<&Path>, window: u32, out: &Path) -> Result<()> {
    let (ta, tb) = (table(a)?, table(b)?);
    let gt = truth.map(genotypes).transpose()?;
    // span of each chromosome the truth covers (a partial truth file): sites outside it are left out
    let mut span: HashMap<&str, (u32, u32)> = HashMap::new();
    for (c, p) in gt.iter().flat_map(|g| g.keys()) {
        let s = span.entry(c.as_str()).or_insert((*p, *p));
        *s = (s.0.min(*p), s.1.max(*p));
    }
    let mut all: BTreeMap<(String, u32), (Option<&Counts>, Option<&Counts>)> = BTreeMap::new();
    for (k, v) in &ta {
        all.entry(k.clone()).or_default().0 = Some(v);
    }
    for (k, v) in &tb {
        all.entry(k.clone()).or_default().1 = Some(v);
    }
    let mut rows: Vec<Row> = vec![];
    for ((chrom, pos), (x, y)) in &all {
        let refb = x.or(*y).unwrap().0 as usize;
        if refb > 3 || gt.is_some() && span.get(chrom.as_str()).is_none_or(|s| *pos < s.0 || *pos > s.1) {
            continue;
        }
        let z = [0u32; 4];
        let (na, nb) = (x.map_or(&z, |c| &c.1), y.map_or(&z, |c| &c.1));
        let pool: Vec<u32> = (0..4).map(|i| na[i] + nb[i]).collect();
        let alt = (0..4).filter(|&i| i != refb).max_by_key(|&i| (pool[i], std::cmp::Reverse(i))).unwrap();
        // the side without the position: its reference reads taken from the other side, its alt reads 0
        let (ra, rb) = (if x.is_some() { na[refb] } else { nb[refb] }, if y.is_some() { nb[refb] } else { na[refb] });
        let (aa, ab) = (na[alt], nb[alt]);
        let (pr, pa) = ((ra + rb) as f64, (aa + ab) as f64);
        let depth = (na.iter().sum::<u32>() + nb.iter().sum::<u32>()) as f64;
        if pr + pa < 40.0 || !(0.25..=0.75).contains(&(pa / (pr + pa))) || pr + pa < 0.9 * depth.max(1.0) {
            continue;
        }
        let dna = gt.as_ref().map_or(0, |g| match g.get(&(chrom.clone(), *pos)) {
            None | Some((_, 0)) => 0,
            Some(&(c, k)) if c as usize == alt => k as usize,
            Some(_) => 3,
        });
        rows.push(Row { chrom: chrom.clone(), pos: *pos, alt: alt as u8, n: [ra, aa, rb, ab], has: [x.is_some(), y.is_some()], nb: 0, dna });
    }
    // other sites within one window (rows are in chromosome, position order)
    let mut i0 = 0;
    for i in 0..rows.len() {
        while rows[i0].chrom != rows[i].chrom || rows[i0].pos + window <= rows[i].pos {
            i0 += 1;
        }
        let mut j = i + 1;
        while j < rows.len() && rows[j].chrom == rows[i].chrom && rows[j].pos < rows[i].pos + window {
            j += 1;
        }
        rows[i].nb = (j - i0 - 1).min(3);
    }

    let path = |ext: &str| format!("{}.{ext}", out.display());
    let mut f = std::io::BufWriter::new(std::fs::File::create(path("summary.csv"))?);
    writeln!(f, "class,dna,sites,alt_share_a,alt_share_b,alt_reads_a_over_b,ref_reads_a_over_b,only_in_a,only_in_b")?;
    let r4 = |x: f64| if x.is_finite() { format!("{x:.4}") } else { String::new() };
    let dnas: Vec<Option<usize>> = if gt.is_some() { std::iter::once(None).chain((0..4).map(Some)).collect() } else { vec![None] };
    for nb in [None, Some(0), Some(1), Some(2), Some(3)] {
        for d in &dnas {
            let v: Vec<&Row> = rows.iter().filter(|r| nb.is_none_or(|k| r.nb == k) && d.is_none_or(|k| r.dna == k)).collect();
            let s = |i: usize| v.iter().map(|r| r.n[i] as f64).sum::<f64>();
            let (ra, aa, rb, ab) = (s(0), s(1), s(2), s(3));
            writeln!(
                f,
                "{},{},{},{},{},{},{},{},{}",
                nb.map_or("all".into(), |k| format!("nb{k}{}", if k == 3 { "+" } else { "" })),
                d.map_or("all", |k| DNA[k]),
                v.len(),
                r4(aa / (aa + ra)),
                r4(ab / (ab + rb)),
                r4(aa / ab),
                r4(ra / rb),
                v.iter().filter(|r| !r.has[1]).count(),
                v.iter().filter(|r| !r.has[0]).count()
            )?;
        }
    }
    f.flush()?;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path("sites.csv"))?);
    writeln!(f, "chrom,pos,alt,class,ref_a,alt_a,ref_b,alt_b,in_a,in_b")?;
    for r in &rows {
        let class = if gt.is_some() { format!("nb{}.{}", r.nb, DNA[r.dna]) } else { format!("nb{}", r.nb) };
        writeln!(f, "{},{},{},{class},{},{},{},{},{},{}", r.chrom, r.pos, b"ACGT"[r.alt as usize] as char, r.n[0], r.n[1], r.n[2], r.n[3], r.has[0] as u8, r.has[1] as u8)?;
    }
    f.flush()?;
    eprintln!("[allelecmp] {} heterozygous-looking sites of {} positions", rows.len(), all.len());
    Ok(())
}
