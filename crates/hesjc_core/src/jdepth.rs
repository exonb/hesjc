//! `hesjc count depth`: per gene and sample, on the gene's strand, the largest junction read count set against the depth of the gene's
//! exons. Both count fragments (a paired fragment once), so at an exon edge the depth is the reads of the junctions leaving that
//! site plus the reads running on into the intron: `edge` (the mean depth of the 5 exonic bases next to each end of the largest
//! junction) checks that the two scales meet. The exonic depth (union of the gene's annotated exons): its peak, 90th percentile,
//! median and mean over the bases.
use crate::genecount::simple::policy;
use crate::gridcheck::{cuts, junction_reads};
use crate::feat::cov::CovFn;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use anyhow::Result;
use he_hash::AHashMap;
use std::io::Write;
use std::path::Path;

/// bases on each side of a junction whose mean depth is its edge depth
const EDGE: i64 = 5;

pub struct Row {
    pub gene: u32,
    pub exon_len: i64,
    pub junctions: u32,
    pub jsum: f64,
    pub jmax: f64,
    pub jmax_at: (i64, i64),
    pub edge_left: f64,
    pub edge_right: f64,
    pub dmax: f64,
    /// the stretch of the peak depth (first one)
    pub dmax_at: (i64, i64),
    pub dq90: f64,
    pub dmed: f64,
    pub dmean: f64,
    /// with `detail`: every junction of the gene (js, je, reads, reads of all junctions at js, at je, depth left of js, right of je, annotated)
    pub per: Vec<(i64, i64, f64, f64, f64, f64, f64, bool)>,
}

/// Union of intervals, sorted
fn union(mut v: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    v.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(v.len());
    for (a, b) in v {
        match out.last_mut() {
            Some(l) if a <= l.1 => l.1 = l.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

/// Depth quantile over bases from (length, depth) pieces sorted by depth
fn quantile(pieces: &[(i64, f64)], total: i64, q: f64) -> f64 {
    let at = (q * total as f64).floor() as i64;
    let mut seen = 0;
    for &(n, d) in pieces {
        seen += n;
        if seen > at {
            return d;
        }
    }
    pieces.last().map_or(0.0, |p| p.1)
}

/// One sample: a row per gene with a junction or exonic depth; `names` limits the genes
pub fn one(db: &JcDb, s: &Sjc, lib: LibType, names: Option<&[String]>, detail: bool) -> Vec<Row> {
    let stranded = lib != LibType::Unstranded;
    let pol = policy(lib);
    let cut = cuts(db);
    let jr = junction_reads(db, &cut, None, s, lib);
    // junctions per (chromosome, strand), sorted by start
    let mut by: AHashMap<(u32, u8), Vec<(i64, i64, f64)>> = AHashMap::new();
    for (&(cid, sd, js, je), &w) in &jr {
        by.entry((cid, if stranded { sd } else { b'.' })).or_default().push((js, je, w));
    }
    for v in by.values_mut() {
        v.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    }
    let rid: AHashMap<u32, u32> = s.refs.iter().enumerate().filter_map(|(i, (nm, _))| db.chrom_id(nm).map(|c| (c, i as u32))).collect();
    let mut genes: Vec<u32> = (0..db.genes.len() as u32)
        .filter(|&g| names.map_or(true, |n| n.iter().any(|x| *x == *db.genes[g as usize].name_clean())))
        .filter(|&g| rid.contains_key(&db.gene_cid(g)))
        .collect();
    genes.sort_unstable_by_key(|&g| (db.gene_cid(g), db.genes[g as usize].strand));
    let mut rows = Vec::new();
    let mut cov: Option<((u32, u8), CovFn)> = None;
    for g in genes {
        let gg = &db.genes[g as usize];
        let cid = db.gene_cid(g);
        let key = (cid, if stranded { gg.strand } else { b'.' });
        if cov.as_ref().map_or(true, |c| c.0 != key) {
            cov = Some((key, CovFn::of_sample_strand(s, rid[&cid], &pol, stranded.then_some(gg.strand))));
        }
        let f = &cov.as_ref().unwrap().1;
        let (gs, ge) = gg.span();
        let ex = union(gg.exons.clone());
        let exon_len: i64 = ex.iter().map(|e| e.1 - e.0).sum();
        // the gene's own junctions: both ends inside the gene, at least one on an exon end / start of the gene (a junction of
        // another gene inside its span has neither)
        let js: &[(i64, i64, f64)] = by.get(&key).map_or(&[], |v| v.as_slice());
        let a = js.partition_point(|x| x.0 < gs);
        let mine: Vec<&(i64, i64, f64)> =
            js[a..].iter().take_while(|x| x.0 < ge).filter(|x| x.1 <= ge && (gg.by_end.contains_key(&x.0) || gg.by_start.contains_key(&x.1))).collect();
        let jsum: f64 = mine.iter().map(|x| x.2).sum();
        let top = mine.iter().max_by(|a, b| a.2.total_cmp(&b.2));
        // exonic depth: (length, depth) pieces, zero depth included
        let mut pieces: Vec<(i64, f64)> = Vec::new();
        let mut covered = 0;
        let mut dmax_at = (0, 0);
        let mut best = 0.0;
        for &(a, b) in &ex {
            for (x, y, d) in f.runs(a, b) {
                if d > best {
                    best = d;
                    dmax_at = (x, y);
                }
                pieces.push((y - x, d));
                covered += y - x;
            }
        }
        pieces.push((exon_len - covered, 0.0));
        pieces.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
        let dsum: f64 = pieces.iter().map(|p| p.0 as f64 * p.1).sum();
        let dmax = pieces.last().map_or(0.0, |p| p.1);
        if top.is_none() && dmax == 0.0 {
            continue;
        }
        let (jmax, jmax_at) = top.map_or((0.0, (0, 0)), |t| (t.2, (t.0, t.1)));
        let per = if detail {
            let at = |k: usize, x: i64| mine.iter().filter(|j| if k == 0 { j.0 == x } else { j.1 == x }).map(|j| j.2).sum::<f64>();
            mine.iter()
                .map(|j| (j.0, j.1, j.2, at(0, j.0), at(1, j.1), f.mean(j.0 - EDGE, j.0), f.mean(j.1, j.1 + EDGE), cut.contains(&(cid, gg.strand, j.0)) && cut.contains(&(cid, gg.strand, j.1))))
                .collect()
        } else {
            Vec::new()
        };
        let (edge_left, edge_right) = top.map_or((f64::NAN, f64::NAN), |t| (f.mean(t.0 - EDGE, t.0), f.mean(t.1, t.1 + EDGE)));
        rows.push(Row {
            gene: g,
            exon_len,
            junctions: mine.len() as u32,
            jsum,
            jmax,
            jmax_at,
            edge_left,
            edge_right,
            dmax,
            dmax_at,
            dq90: quantile(&pieces, exon_len, 0.9),
            dmed: quantile(&pieces, exon_len, 0.5),
            dmean: if exon_len > 0 { dsum / exon_len as f64 } else { 0.0 },
            per,
        });
    }
    rows
}

/// `hesjc count depth FILES --jcdb J -o OUT.csv [--genes A,B]`: one row per sample and gene
pub fn jdepth(db: &JcDb, paths: &[&Path], lib: Option<LibType>, names: Option<&[String]>, out: &Path, junctions: Option<&Path>) -> Result<()> {
    let per: Vec<(String, LibType, Vec<Row>)> = he_par::map(&paths, |p| -> Result<_> {
        let s = crate::indexer::sjc::open(p)?;
        let (a, d) = s.strand();
        let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
        let name = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default();
        let rows = one(db, &s, l, names, junctions.is_some());
        Ok((name, l, rows))
    })
    .into_iter()
    .collect::<Result<_>>()?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(w, "sample,lib,gene_id,gene,chrom,strand,coding,exon_len,junctions,jsum,jmax,jmax_js,jmax_je,edge_left,edge_right,dmax,dmax_s,dmax_e,dq90,dmed,dmean")?;
    for (name, l, rows) in &per {
        for r in rows {
            let g = &db.genes[r.gene as usize];
            let coding = g.biotype == crate::indexer::jcdb::gtf::bio::CODING;
            writeln!(
                w,
                "{},{},{},{},{},{},{},{},{},{:.1},{:.1},{},{},{:.1},{:.1},{:.0},{},{},{:.0},{:.0},{:.1}",
                name, l.name(), g.id_clean(), g.name_clean(), db.chroms[db.gene_cid(r.gene) as usize], g.strand as char, coding as u8,
                r.exon_len, r.junctions, r.jsum, r.jmax, r.jmax_at.0, r.jmax_at.1, r.edge_left, r.edge_right, r.dmax, r.dmax_at.0, r.dmax_at.1, r.dq90, r.dmed, r.dmean
            )?;
        }
    }
    w.flush()?;
    if let Some(jp) = junctions {
        let mut w = std::io::BufWriter::new(std::fs::File::create(jp)?);
        writeln!(w, "sample,gene,js,je,annotated,reads,reads_at_js,reads_at_je,depth_left,depth_right")?;
        for (name, _, rows) in &per {
            for r in rows {
                for j in &r.per {
                    writeln!(w, "{},{},{},{},{},{:.1},{:.1},{:.1},{:.1},{:.1}", name, db.genes[r.gene as usize].name_clean(), j.0, j.1, j.7 as u8, j.2, j.3, j.4, j.5, j.6)?;
                }
            }
        }
        w.flush()?;
    }
    eprintln!("{} samples ({}) -> {}", per.len(), per.iter().map(|p| p.1.name()).collect::<Vec<_>>().join(", "), out.display());
    Ok(())
}

/// `hesjc anno loci --jcdb J -o OUT.csv`: the shape of every gene's locus from the annotation alone, to pick genes whose transcripts
/// all cover about the same span. Per gene: transcripts, basic ones (complete models), the spread of the basic transcripts' 5'
/// and 3' ends (bases), the shortest basic transcript's span over the gene's, the exonic length (union), and the genes on the
/// same strand whose span overlaps it.
pub fn loci(db: &JcDb, out: &Path) -> Result<()> {
    use crate::indexer::jcdb::gtf::txf;
    // same-strand span overlaps: per (chromosome, strand) sorted by start
    let mut by: AHashMap<(u32, u8), Vec<(i64, i64, u32)>> = AHashMap::new();
    for g in 0..db.genes.len() as u32 {
        let (s, e) = db.genes[g as usize].span();
        by.entry((db.gene_cid(g), db.genes[g as usize].strand)).or_default().push((s, e, g));
    }
    let mut overlap = vec![0u32; db.genes.len()];
    for v in by.values_mut() {
        v.sort_unstable();
        for i in 0..v.len() {
            for j in i + 1..v.len() {
                if v[j].0 >= v[i].1 {
                    break;
                }
                overlap[v[i].2 as usize] += 1;
                overlap[v[j].2 as usize] += 1;
            }
        }
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(w, "gene_id,gene,chrom,strand,coding,span,exon_len,tx,basic,mane,start5_spread,end3_spread,min_basic_share,overlap,canon_len")?;
    for (g, gg) in db.genes.iter().enumerate() {
        let (gs, ge) = gg.span();
        let basic: Vec<(i64, i64)> = gg
            .txs
            .iter()
            .zip(&gg.tx_flags)
            .filter(|(_, f)| **f & txf::BASIC != 0)
            .map(|(t, _)| (gg.exons[t[0] as usize].0, gg.exons[*t.last().unwrap() as usize].1))
            .collect();
        let mane = gg.tx_flags.iter().any(|f| f & txf::MANE != 0);
        let spread = |v: Vec<i64>| v.iter().max().zip(v.iter().min()).map_or(0, |(a, b)| a - b);
        let (s5, e3) = if gg.strand == b'-' {
            (spread(basic.iter().map(|t| t.1).collect()), spread(basic.iter().map(|t| t.0).collect()))
        } else {
            (spread(basic.iter().map(|t| t.0).collect()), spread(basic.iter().map(|t| t.1).collect()))
        };
        let min_share = basic.iter().map(|t| (t.1 - t.0) as f64 / (ge - gs).max(1) as f64).fold(f64::NAN, f64::min);
        let exon_len: i64 = union(gg.exons.clone()).iter().map(|e| e.1 - e.0).sum();
        // exonic length of the canonical transcript (0: none marked)
        let canon_len: i64 = gg
            .txs
            .iter()
            .zip(&gg.tx_flags)
            .find(|(_, f)| **f & txf::CANONICAL != 0)
            .map_or(0, |(t, _)| t.iter().map(|&k| gg.exons[k as usize].1 - gg.exons[k as usize].0).sum());
        writeln!(
            w,
            "{},{},{},{},{},{},{},{},{},{},{},{},{:.3},{},{}",
            gg.id_clean(), gg.name_clean(), db.chroms[db.gene_cid(g as u32) as usize], gg.strand as char,
            (gg.biotype == crate::indexer::jcdb::gtf::bio::CODING) as u8, ge - gs, exon_len, gg.txs.len(), basic.len(), mane as u8, s5, e3, min_share, overlap[g], canon_len
        )?;
    }
    w.flush()?;
    Ok(())
}
