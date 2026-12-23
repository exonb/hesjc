//! Sashimi data for many regions straight from the `.sjc` read tables (no second BAM pass):
//! binned coverage under the coverage policy and junction counts, per group of samples or of cells; tables, and pictures
//! (`sashimi_svg`). Not part of `run`.
use super::sashimi_svg::{self, Row, Scale, Tx};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{window::{self, Window}, CellMap, Sjc, Ssjc};
use anyhow::{anyhow, ensure, Result};
use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;
use crate::util::table::{Fix, Format, List, Writer};
use he_rec::Rec;

/// `<out>.cov.csv`: binned coverage of a region per group (samples: the mean, cells: the sum)
#[derive(Rec, Debug, Clone, Default)]
pub struct CovRow {
    pub id: String,
    pub group: String,
    pub w0: i64,
    pub w1: i64,
    /// bin means, `;` joined
    pub depth: List<Fix<2>>,
}

/// `<out>.junc.csv`: junction count per group in a region
#[derive(Rec, Debug, Clone, Default)]
pub struct JuncRow {
    pub id: String,
    pub js_0b: i64,
    pub je_0b: i64,
    pub group: String,
    pub reads: Fix<2>,
}

pub struct Region {
    pub id: String,
    pub chrom: String,
    pub w0: i64,
    pub w1: i64,
}

/// Window of a novel exon: upstream exon end .. downstream exon start (from its junctions) ± 150 bp,
/// else exon ± 1500 bp.
pub fn novel_window(region: &str, left: &str, right: &str) -> Option<Region> {
    let (c, iv) = region.split_once(':')?;
    let (s, e) = iv.split_once('-')?;
    let (s, e): (i64, i64) = (s.parse().ok()?, e.parse().ok()?);
    let pairs = |t: &str| -> Vec<(i64, i64)> {
        t.split(';').filter_map(|j| j.split_once('-')).filter_map(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?))).collect()
    };
    let (lj, rj) = (pairs(left), pairs(right));
    let w0 = lj.iter().map(|x| x.0 - 150).min().unwrap_or(s - 1500).max(0);
    let w1 = rj.iter().map(|x| x.1 + 150).max().unwrap_or(e + 1500);
    Some(Region { id: region.to_string(), chrom: c.to_string(), w0, w1 })
}

/// What the libraries are asked for: the bins of one region.
pub struct View {
    chrom: String,
    edges: Vec<u32>,
    /// of a picture
    scale: Option<Scale>,
}

/// The views of the regions for the tables, then, with `draw`, those for the pictures.
pub fn views(regs: &[Region], bins: usize, draw: Option<&JcDb>) -> Vec<View> {
    let table = regs.iter().map(|r| View { chrom: r.chrom.clone(), edges: edges(r, bins), scale: None });
    let pictures = regs.iter().zip(draw.into_iter().cycle()).map(|(r, db)| {
        let scale = Scale::new(r.w0, r.w1, tx_of(db, r).into_iter().flat_map(|t| t.exons).collect());
        View { chrom: r.chrom.clone(), edges: scale.edges(), scale: Some(scale) }
    });
    table.chain(pictures).collect()
}

/// Bins of a region: `bins`, or with 0 one per base
fn nbins(r: &Region, bins: usize) -> usize {
    if bins == 0 { (r.w1 - r.w0).max(1) as usize } else { bins }
}

/// The bin edges of a region; bins narrower than a base are dropped
fn edges(r: &Region, bins: usize) -> Vec<u32> {
    let n = nbins(r, bins);
    let w = (r.w1 - r.w0) as f64 / n as f64;
    let mut v: Vec<u32> = (0..=n).map(|b| (r.w0 + (b as f64 * w) as i64) as u32).collect();
    v.dedup();
    v
}

/// Regions of named genes of the annotation: each gene's span (0-based half-open) with `flank` bases on both sides, id = the gene
/// name; a name of several genes (several loci) gives a region per gene
pub fn gene_regions(db: &crate::indexer::jcdb::JcDb, names: &[&str], flank: i64) -> Vec<Region> {
    db.genes
        .iter()
        .filter(|g| names.contains(&g.name_clean().as_ref()))
        .map(|g| {
            let (s, e) = g.span();
            Region { id: g.name_clean().to_string(), chrom: g.chrom.name().to_string(), w0: (s - flank).max(0), w1: e + flank }
        })
        .collect()
}

/// `<out>.tx.csv`: the annotated transcripts (jcdb) with an exon in a region, one row per exon of each such transcript (all its
/// exons, not only those in the window): id (the region), gene_id, gene_name, strand, tx (the transcript's index in its gene),
/// biotype, tags (canonical / mane / basic / refseq / predicted / refseq_added, ';' joined), exon_s, exon_e (0-based half-open), chrom (the region's).
pub fn regions__tx(db: &crate::indexer::jcdb::JcDb, regs: &[Region], out: &Path) -> Result<usize> {
    use crate::indexer::jcdb::gtf::{bio, txf};
    let bare = |c: &str| c.strip_prefix("chr").unwrap_or(c).to_string();
    let mut w = std::io::BufWriter::new(std::fs::File::create(out.with_extension("tx.csv"))?);
    writeln!(w, "id,gene_id,gene_name,strand,tx,biotype,tags,exon_s,exon_e,chrom")?;
    let mut n = 0;
    for r in regs {
        let rc = bare(&r.chrom);
        for g in db.genes.iter().filter(|g| bare(g.chrom.name()) == rc) {
            let (gs, ge) = g.span();
            if ge <= r.w0 || gs >= r.w1 {
                continue;
            }
            for (t, ex) in g.txs.iter().enumerate() {
                if !ex.iter().any(|&k| g.exons[k as usize].1 > r.w0 && g.exons[k as usize].0 < r.w1) {
                    continue;
                }
                let f = g.tx_flags.get(t).copied().unwrap_or(0);
                let mut tags: Vec<&str> = [(txf::CANONICAL, "canonical"), (txf::MANE, "mane"), (txf::BASIC, "basic"), (txf::REFSEQ, "refseq"), (txf::PREDICTED, "predicted")].iter().filter(|(b, _)| f & b != 0).map(|x| x.1).collect();
                // a transcript added from the merged annotation (not a base transcript it confirms)
                if g.tx_biotype_names.get(t).is_some_and(|b| b.starts_with("refseq_")) {
                    tags.push("refseq_added");
                }
                let bt = bio::name(g.tx_bio.get(t).copied().unwrap_or(bio::OTHER));
                for &k in ex {
                    let (s, e) = g.exons[k as usize];
                    writeln!(w, "{},{},{},{},{},{},{},{},{},{}", r.id, g.id_clean(), g.name_clean(), g.strand as char, t, bt, tags.join(";"), s, e, r.chrom)?;
                }
                n += 1;
            }
        }
    }
    w.flush()?;
    Ok(n)
}

/// The samples of one group, or the cells of one: a track of the plot.
pub struct Track {
    pub name: String,
    pub note: String,
    /// per library the views
    pub libs: Vec<Vec<Window>>,
    /// the mean of the libraries, not their sum
    pub mean: bool,
}

impl Track {
    fn of(&self, v: impl Iterator<Item = f64>) -> f64 {
        v.sum::<f64>() / if self.mean { self.libs.len().max(1) as f64 } else { 1.0 }
    }
    fn cov(&self, i: usize, n: usize) -> Vec<f64> {
        (0..n).map(|b| self.of(self.libs.iter().map(|l| l[i].cov.get(b).map_or(0.0, |x| *x as f64)))).collect()
    }
}

/// `<sample>.sjc` files of (sample, group), a track per group: the mean of its samples.
pub fn sample_tracks(sjc_dir: &Path, groups: &[(String, String)], views: &[View]) -> Result<Vec<Track>> {
    let sjcs: Vec<Sjc> = he_par::map(&groups, |(smp, _)| crate::indexer::sjc::open(&sjc_dir.join(format!("{smp}.sjc"))).map_err(|e| anyhow!("{smp}: {e}")))
        .into_iter()
        .collect::<Result<_>>()?;
    // one task per sample and region: only the blocks over the region are read
    let jobs: Vec<(usize, usize)> = (0..sjcs.len()).flat_map(|s| (0..views.len()).map(move |r| (s, r))).collect();
    let mut got = he_par::map(&jobs, |&(s, r)| window::ref_of(&sjcs[s], &views[r].chrom).map_or_else(Window::default, |c| window::window(&sjcs[s], c, &views[r].edges))).into_iter();
    let mut out: Vec<Track> = Vec::new();
    for (_, g) in groups {
        let w: Vec<Window> = got.by_ref().take(views.len()).collect();
        match out.iter_mut().find(|t| t.name == *g) {
            Some(t) => t.libs.push(w),
            None => out.push(Track { name: g.clone(), note: String::new(), libs: vec![w], mean: true }),
        }
    }
    for t in &mut out {
        t.note = if t.libs.len() == 1 { "1 sample".into() } else { format!("mean of {} samples", t.libs.len()) };
    }
    Ok(out)
}

/// `.ssjc` files, a track per group of cells: the sum of its cells in all files. The files stay whole: a region is read once for all
/// groups. `only`: these groups, in this order (empty: all).
pub fn cell_tracks(files: &[Ssjc], cells: &CellMap, only: &[String], views: &[View]) -> Result<Vec<Track>> {
    let mut m: BTreeMap<String, (Track, u64, u64)> = BTreeMap::new();
    for s in files {
        let (names, group_of, _) = cells.groups_for(s);
        ensure!(group_of.iter().any(|&g| g > 0), "{}: none of its barcodes is in the table of cells", s.0.sample);
        let per: Vec<Vec<Window>> = he_par::map(views, |r| window::ref_of(&s.0, &r.chrom).map_or_else(|| vec![Window::default(); names.len()], |c| window::windows(&s.0, c, &r.edges, names.len(), |b| group_of[b as usize])));
        let reads = s.cell_counts();
        for (g, name) in names.into_iter().enumerate() {
            let e = m.entry(name.clone()).or_insert_with(|| (Track { name, note: String::new(), libs: Vec::new(), mean: false }, 0, 0));
            e.0.libs.push(per.iter().map(|w| w[g].clone()).collect());
            for (b, _) in group_of.iter().enumerate().filter(|x| *x.1 as usize == g + 1) {
                e.1 += 1;
                e.2 += reads[b];
            }
        }
    }
    let mut v: Vec<Track> = Vec::new();
    let order: Vec<String> = if only.is_empty() { m.keys().cloned().collect() } else { only.to_vec() };
    for k in order {
        let (mut t, n, r) = m.remove(&k).ok_or_else(|| anyhow!("no cells of the group {k}"))?;
        t.note = format!("{n} cells, {:.2} M reads", r as f64 / 1e6);
        v.push(t);
    }
    Ok(v)
}

/// Writes `<out>.cov.csv` (id, group, w0, w1, ';'-joined bin means) and `<out>.junc.csv`
/// (id, js_0b, je_0b, group, count; junctions with >= 2 reads summed over all libraries); with views for
/// pictures (`views`) also `<out>.<id>.svg` of each region.
pub fn regions__sashimi(tracks: &[Track], regs: &[Region], views: &[View], db: Option<&JcDb>, out: &Path) -> Result<()> {
    let mut wc = Writer::new::<CovRow>(std::io::BufWriter::new(std::fs::File::create(out.with_extension("cov.csv"))?), Format::Csv, &[])?;
    let mut wj = Writer::new::<JuncRow>(std::io::BufWriter::new(std::fs::File::create(out.with_extension("junc.csv"))?), Format::Csv, &[])?;
    let mut used: Vec<String> = Vec::new();
    for (i, r) in regs.iter().enumerate() {
        // junction -> reads per track
        let mut tot: BTreeMap<(u32, u32), (u64, Vec<f64>)> = BTreeMap::new();
        for (k, t) in tracks.iter().enumerate() {
            for &(a, b, c) in t.libs.iter().flat_map(|l| &l[i].junc) {
                let e = tot.entry((a, b)).or_insert_with(|| (0, vec![0.0; tracks.len()]));
                e.0 += c as u64;
                e.1[k] += c as f64;
            }
        }
        tot.retain(|_, v| v.0 >= 2);
        let mut rows = Vec::new();
        for (k, t) in tracks.iter().enumerate() {
            let cov = t.cov(i, views[i].edges.len() - 1);
            let junc: Vec<(u32, u32, f64)> = tot.iter().map(|(j, v)| (j.0, j.1, t.of(std::iter::once(v.1[k])))).collect();
            wc.row(&CovRow { id: r.id.clone(), group: t.name.clone(), w0: r.w0, w1: r.w1, depth: cov.iter().copied().map(Fix).collect() })?;
            for j in &junc {
                wj.row(&JuncRow { id: r.id.clone(), js_0b: j.0 as i64, je_0b: j.1 as i64, group: t.name.clone(), reads: Fix(j.2) })?;
            }
            let v = regs.len() + i;
            if let Some(p) = views.get(v) {
                rows.push(Row { name: &t.name, note: &t.note, cov: t.cov(v, p.edges.len() - 1), junc });
            }
        }
        if let Some(View { edges, scale: Some(scale), .. }) = views.get(regs.len() + i) {
            let mut name: String = r.id.chars().map(|c| if c.is_ascii_alphanumeric() || "._-".contains(c) { c } else { '_' }).collect();
            if used.contains(&name) {
                name += &format!("_{}", r.w0);
            }
            let p = std::path::PathBuf::from(format!("{}.{name}.svg", out.display()));
            std::fs::write(&p, sashimi_svg::svg(&r.id, &r.chrom, scale, edges, &rows, &db.map_or_else(Vec::new, |db| tx_of(db, r))))?;
            println!("{}", p.display());
            used.push(name);
        }
    }
    wc.into_inner()?.flush()?;
    wj.into_inner()?.flush()?;
    Ok(())
}

/// The transcripts drawn below a region: canonical, MANE and basic ones of the genes in it first, 12 at most.
fn tx_of(db: &JcDb, r: &Region) -> Vec<Tx> {
    use crate::indexer::jcdb::gtf::txf;
    let bare = |c: &str| c.strip_prefix("chr").unwrap_or(c).to_string();
    let rc = bare(&r.chrom);
    let mut v: Vec<(u8, Tx)> = Vec::new();
    for g in db.genes.iter().filter(|g| bare(g.chrom.name()) == rc && g.span().1 > r.w0 && g.span().0 < r.w1) {
        for (t, ex) in g.txs.iter().enumerate() {
            let exons: Vec<(i64, i64)> = ex.iter().map(|&k| g.exons[k as usize]).collect();
            if exons.iter().any(|e| e.1 > r.w0 && e.0 < r.w1) {
                let f = g.tx_flags.get(t).copied().unwrap_or(0);
                let rank = if f & (txf::MANE | txf::CANONICAL) != 0 { 0 } else if f & txf::BASIC != 0 { 1 } else { 2 };
                v.push((rank + if g.name_clean() == r.id { 0 } else { 3 }, Tx { name: g.tx_ids[t].clone(), minus: g.strand == b'-', exons }));
            }
        }
    }
    v.sort_by_key(|x| x.0);
    v.into_iter().take(12).map(|x| x.1).collect()
}

/// `sashimi:` section of a project file (`hesjc plot sashimi`).
#[derive(Debug, Clone, Default, he_yml::Yml)]
pub struct SashimiSection {
    /// CSV with region_0b, left_junctions_0b, right_junctions_0b
    pub regions: Option<String>,
    pub bins: Option<usize>,
    /// output prefix. Default: `<out>/misc/sashimi`
    pub out: Option<String>,
    /// folder with `<sample>.sjc`. Default: the sjc folder of the project
    pub sjc_dir: Option<String>,
}

/// The `sashimi:` section.
pub static SASHIMI: &[he_template::Field] = &[
    he_template::f("regions", "regions.csv", false, "CSV with region_0b, left_junctions_0b, right_junctions_0b"),
    he_template::f("bins", "160", false, "coverage bins per region"),
    he_template::f("out", "sashimi", false, "output prefix. Default: <out>/misc/sashimi"),
    he_template::f("sjc_dir", "_hesjc_cache/sjc", false, "folder with <sample>.sjc. Default: the sjc folder of the project"),
];
