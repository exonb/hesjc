//! `hesjc count introns`: the reads of every annotated intron in each sample, for intron retention over many samples without a splicing run.
//! Per intron and sample three numbers, all in fragments: `spliced`, the reads of exactly this junction; `depth`, the mean depth of
//! the intron's body; `flank`, the mean depth of the FLANK exonic bases on each side. The body is the intron less TRIM bases at its
//! ends and less every annotated exon that starts or ends inside it; an intron inside an exon of another gene is left out (an exon of
//! its own gene over the whole intron is the retained form). One pass over a sample, samples in parallel, nothing kept but the numbers.
use crate::feat::cov::CovFn;
use crate::genecount::simple::policy;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use anyhow::Result;
use he_hash::AHashMap;
use std::io::Write;
use std::path::Path;

const TRIM: i64 = 5;
const FLANK: i64 = 50;

/// One annotated intron, 0-based half-open
pub struct Intron {
    pub gene: u32,
    pub cid: u32,
    pub strand: u8,
    pub start: i64,
    pub end: i64,
    /// `body[lo .. hi]` of `Introns::body`
    lo: u32,
    hi: u32,
    pub body_len: i64,
}

/// The introns of an annotation, by (chromosome, strand, start, end), with the stretches of their bodies
pub struct Introns {
    pub list: Vec<Intron>,
    body: Vec<(i64, i64)>,
}

/// The annotated introns with `min_body` bases or more of body
pub fn introns(db: &JcDb, min_body: i64) -> Introns {
    let mut own: AHashMap<(u32, u8, i64, i64), u32> = AHashMap::new();
    let mut exons: AHashMap<u32, Vec<(i64, i64, u32)>> = AHashMap::new();
    for (gi, g) in db.genes.iter().enumerate() {
        let (gi, cid) = (gi as u32, db.gene_cid(gi as u32));
        exons.entry(cid).or_default().extend(g.exons.iter().map(|&(s, e)| (s, e, gi)));
        for tx in &g.txs {
            let mut ex: Vec<(i64, i64)> = tx.iter().map(|&k| g.exons[k as usize]).collect();
            ex.sort_unstable();
            for w in ex.windows(2).filter(|w| w[1].0 > w[0].1) {
                own.entry((cid, g.strand, w[0].1, w[1].0)).and_modify(|x| *x = gi.min(*x)).or_insert(gi);
            }
        }
    }
    let mut keys: Vec<((u32, u8, i64, i64), u32)> = own.into_iter().collect();
    keys.sort_unstable();
    let (mut list, mut body) = (Vec::new(), Vec::new());
    for part in keys.chunk_by(|a, b| a.0 .0 == b.0 .0) {
        let ex = &exons[&part[0].0 .0];
        // introns of this chromosome by start, to mark those inside an exon of another gene
        let mut at: Vec<(i64, i64, usize)> = part.iter().enumerate().map(|(i, (k, _))| (k.2, k.3, i)).collect();
        at.sort_unstable();
        let mut inside = vec![false; part.len()];
        for &(s, e, g) in ex {
            for x in at[at.partition_point(|x| x.0 < s)..].iter().take_while(|x| x.0 < e) {
                if x.1 <= e && part[x.2].1 != g {
                    inside[x.2] = true;
                }
            }
        }
        let mut by_start: Vec<(i64, i64)> = ex.iter().map(|x| (x.0, x.1)).collect();
        by_start.sort_unstable();
        by_start.dedup();
        let mut by_end: Vec<(i64, i64)> = by_start.iter().map(|x| (x.1, x.0)).collect();
        by_end.sort_unstable();
        let mut cut: Vec<(i64, i64)> = Vec::new();
        for (i, &((cid, strand, js, je), gene)) in part.iter().enumerate() {
            if inside[i] || je - js < min_body {
                continue;
            }
            cut.clear();
            cut.extend(by_start[by_start.partition_point(|x| x.0 <= js)..].iter().take_while(|x| x.0 < je).copied());
            cut.extend(by_end[by_end.partition_point(|x| x.0 <= js)..].iter().take_while(|x| x.0 < je).map(|x| (x.1, x.0)));
            cut.sort_unstable();
            let (lo, last) = (body.len(), je - TRIM);
            let mut p = js + TRIM;
            for &(s, e) in &cut {
                if s.min(last) > p {
                    body.push((p, s.min(last)));
                }
                p = p.max(e);
            }
            if last > p {
                body.push((p, last));
            }
            let body_len: i64 = body[lo..].iter().map(|b| b.1 - b.0).sum();
            if body_len < min_body {
                body.truncate(lo);
                continue;
            }
            list.push(Intron { gene, cid, strand, start: js, end: je, lo: lo as u32, hi: body.len() as u32, body_len });
        }
    }
    Introns { list, body }
}

/// One sample: (spliced, depth, flank) of every intron
fn one(ix: &Introns, db: &JcDb, s: &Sjc, lib: LibType) -> Vec<[f32; 3]> {
    let (pol, stranded) = (policy(lib), lib != LibType::Unstranded);
    let rid: AHashMap<u32, u32> = s.refs.iter().enumerate().filter_map(|(i, (nm, _))| db.chrom_id(nm).map(|c| (c, i as u32))).collect();
    let mut out = Vec::with_capacity(ix.list.len());
    for part in ix.list.chunk_by(|a, b| a.cid == b.cid && (!stranded || a.strand == b.strand)) {
        let Some(&r) = rid.get(&part[0].cid) else {
            out.resize(out.len() + part.len(), [0.0; 3]);
            continue;
        };
        let want = stranded.then_some(part[0].strand);
        let f = CovFn::of_sample_strand(s, r, &pol, want);
        let mut reads: AHashMap<(i64, i64), u32> = part.iter().map(|i| ((i.start, i.end), 0)).collect();
        for t in pol.splice_tables(s) {
            for (k, c) in t.iter_ref(r) {
                match pol.splice(&k) {
                    None => continue,
                    Some(st) if want.is_some() && st != want => continue,
                    _ => {}
                }
                for &(a, b) in &k.j {
                    if let Some(n) = reads.get_mut(&(a as i64, b as i64)) {
                        *n += c;
                    }
                }
            }
        }
        out.extend(part.iter().map(|i| {
            let sum: f64 = ix.body[i.lo as usize..i.hi as usize].iter().map(|&(a, b)| f.sum(a, b)).sum();
            let flank = (f.sum(i.start - FLANK, i.start) + f.sum(i.end, i.end + FLANK)) / (2 * FLANK) as f64;
            [reads[&(i.start, i.end)] as f32, (sum / i.body_len as f64) as f32, flank as f32]
        }));
    }
    out
}

/// `hesjc count introns FILES --jcdb J -o OUT`: OUT.spliced.csv, OUT.depth.csv, OUT.flank.csv; one row per intron with `min_reads` spliced
/// reads or more in the mean over the samples: id (chrom:strand:start-end, 0-based), gene, body length, one column per sample
pub fn run(db: &JcDb, paths: &[&Path], lib: Option<LibType>, min_body: i64, min_reads: f64, out: &Path) -> Result<usize> {
    let ix = introns(db, min_body);
    let per: Vec<(String, Vec<[f32; 3]>)> = he_par::map(paths, |p| -> Result<_> {
        let s = crate::indexer::sjc::open(p)?;
        let l = lib.unwrap_or_else(|| {
            let (a, d) = s.strand();
            crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded)
        });
        Ok((p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default(), one(&ix, db, &s, l)))
    })
    .into_iter()
    .collect::<Result<_>>()?;
    let need = min_reads * per.len() as f64;
    let keep: Vec<usize> = (0..ix.list.len()).filter(|&i| per.iter().map(|p| p.1[i][0] as f64).sum::<f64>() >= need).collect();
    let names: Vec<&str> = per.iter().map(|p| p.0.as_str()).collect();
    for (m, what) in ["spliced", "depth", "flank"].iter().enumerate() {
        let mut path = out.as_os_str().to_owned();
        path.push(format!(".{what}.csv"));
        let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(path)?);
        writeln!(w, "id,gene,body,{}", names.join(","))?;
        for &i in &keep {
            let x = &ix.list[i];
            write!(w, "{}:{}:{}-{},{},{}", db.chroms[x.cid as usize], x.strand as char, x.start, x.end, db.genes[x.gene as usize].name_clean(), x.body_len)?;
            for p in &per {
                write!(w, ",{}", (p.1[i][m] * 100.0).round() / 100.0)?;
            }
            writeln!(w)?;
        }
        w.flush()?;
    }
    Ok(keep.len())
}
