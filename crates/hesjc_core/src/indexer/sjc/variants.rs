//! `hesjc variants`: the candidate variant sites of several .sjc (allele tables) in chosen genes or regions, placed on the
//! annotation (jcdb: gene, transcript, exon number, CDS / UTR / intron / splice site, exon found only in NMD transcripts) with
//! the codon change of a coding SNV (reference fasta), and, from the allele links, the read paths through each site: per splice
//! path the reads carrying the alt base and the reads covering the site.
use super::flags;
use super::genotype::{matrix, Matrix};
use hesjc_sjc::covers;
use crate::indexer::jcdb::fasta::Fasta;
use crate::indexer::jcdb::gtf::{exf, txf, Gene};
use crate::indexer::jcdb::JcDb;
use crate::util::fmt::norm_chrom;
use anyhow::{anyhow, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;

const B: &[u8; 4] = b"ACGT";

/// A region to report, 0-based half-open on a normalised chromosome name.
#[derive(Clone, Debug)]
pub struct Target {
    pub chrom: String,
    pub s: i64,
    pub e: i64,
    pub label: String,
}

/// Gene spans (by gene name or id, any case) widened by `flank`, and regions `chrom:start-end` (1-based, inclusive).
pub fn targets(db: &JcDb, genes: &[String], regions: &[String], flank: i64) -> Result<Vec<Target>> {
    let mut out = Vec::new();
    for want in genes {
        let w = want.to_ascii_uppercase();
        let hits: Vec<&Gene> = db.genes.iter().filter(|g| g.name_clean().to_ascii_uppercase() == w || g.id_clean().to_ascii_uppercase() == w).collect();
        if hits.is_empty() {
            eprintln!("  [variants] gene {} not in the annotation", want);
        }
        for g in hits {
            let (s, e) = g.span();
            out.push(Target { chrom: g.chrom.to_string(), s: (s - flank).max(0), e: e + flank, label: g.name_clean().to_string() });
        }
    }
    for r in regions {
        let (c, se) = r.rsplit_once(':').ok_or_else(|| anyhow!("region {}: chrom:start-end", r))?;
        let (s, e) = se.replace(',', "").split_once('-').map(|(a, b)| (a.to_string(), b.to_string())).ok_or_else(|| anyhow!("region {}: chrom:start-end", r))?;
        let (s, e): (i64, i64) = (s.parse()?, e.parse()?);
        out.push(Target { chrom: norm_chrom(c), s: s - 1, e, label: r.clone() });
    }
    Ok(out)
}

/// Placement of a site on one transcript.
#[derive(Clone, Debug, Default)]
pub struct Place {
    pub gene: String,
    pub gene_id: String,
    pub tx: String,
    pub tx_name: String,
    pub tx_biotype: String,
    pub tags: String,
    pub protein_id: String,
    /// exon_id of the exon holding the site (exonic sites)
    pub exon_id: String,
    /// CDS, 5'UTR, 3'UTR, noncoding_exon, intron, splice_donor, splice_acceptor
    pub region: &'static str,
    /// "exon 3/12" or "intron 3/11" (transcription order)
    pub part: String,
    /// distance to the nearest splice site: intronic +n after a donor / -n before an acceptor; exonic: bases from the nearest
    /// exon end that is a splice site (empty when none)
    pub dist: String,
    pub splice_region: bool,
    /// the exon is found only in NMD transcripts (jcdb poison exon)
    pub nmd_exon: bool,
    pub codon: String,
    pub protein: String,
    rank: u8,
}

fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    }
}

fn aa(codon: &[u8]) -> char {
    const T: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let ix = |c: u8| match c {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    };
    match (ix(codon[0]), ix(codon[1]), ix(codon[2])) {
        (Some(a), Some(b), Some(c)) => T[a * 16 + b * 4 + c] as char,
        _ => 'X',
    }
}

/// CDS span of transcript `t` with its stop codon (Ensembl CDS records leave it out).
fn cds_with_stop(g: &Gene, t: usize) -> Option<(i64, i64)> {
    let c = g.tx_cds.get(t).copied().flatten()?;
    Some(match g.tx_stop_codon.get(t).copied().flatten() {
        Some((s, e)) => (c.0.min(s), c.1.max(e)),
        None => c,
    })
}

/// Placement on transcript `t` of gene `g`; None when the site is outside the transcript.
fn place(g: &Gene, t: usize, pos: i64, alt: u8, fa: Option<&Fasta>) -> Option<Place> {
    let ex: Vec<(i64, i64)> = g.txs[t].iter().map(|&i| g.exons[i as usize]).collect();
    let n = ex.len();
    if n == 0 || pos < ex[0].0 || pos >= ex[n - 1].1 {
        return None;
    }
    let minus = g.strand == b'-';
    let order = |k: usize| if minus { n - k } else { k + 1 };
    let fl = g.tx_flags.get(t).copied().unwrap_or(0);
    let mut p = Place {
        gene: g.name_clean().to_string(),
        gene_id: g.id_clean().to_string(),
        tx: g.tx_ids.get(t).cloned().unwrap_or_default(),
        tx_name: g.tx_names.get(t).cloned().unwrap_or_default(),
        tx_biotype: g.tx_biotype_names.get(t).cloned().unwrap_or_default(),
        tags: (g.main_tx == Some(t as u32)).then_some("main").into_iter().chain([(txf::MANE, "MANE"), (txf::CANONICAL, "canonical"), (txf::BASIC, "basic")].iter().filter(|(f, _)| fl & f != 0).map(|(_, s)| *s)).collect::<Vec<_>>().join(","),
        protein_id: g.tx_protein_ids.get(t).cloned().unwrap_or_default(),
        rank: if g.main_tx == Some(t as u32) {
            0
        } else if fl & txf::MANE != 0 || fl & txf::CANONICAL != 0 {
            1
        } else if g.tx_cds.get(t).copied().flatten().is_some() {
            2
        } else {
            3
        },
        ..Default::default()
    };
    if let Some(k) = ex.iter().position(|&(s, e)| s <= pos && pos < e) {
        p.part = format!("exon {}/{}", order(k), n);
        p.exon_id = g.exon_ids.get(g.txs[t][k] as usize).cloned().unwrap_or_default();
        let ei = g.txs[t][k] as usize;
        p.nmd_exon = g.exon_flags.get(ei).is_some_and(|f| f & exf::POISON != 0);
        // exon ends that are splice sites: the left end unless first, the right end unless last
        let mut d: Option<i64> = None;
        if k > 0 {
            d = Some(pos - ex[k].0);
        }
        if k + 1 < n {
            let r = ex[k].1 - 1 - pos;
            d = Some(d.map_or(r, |x| x.min(r)));
        }
        if let Some(x) = d {
            p.dist = x.to_string();
            p.splice_region = x < 3;
        }
        let cds = cds_with_stop(g, t);
        p.region = match cds {
            Some((cs, ce)) if pos >= cs && pos < ce => "CDS",
            Some((cs, _)) => {
                if (pos < cs) != minus {
                    "5'UTR"
                } else {
                    "3'UTR"
                }
            }
            None => "noncoding_exon",
        };
        if p.region == "CDS" {
            if let Some(fa) = fa {
                let (cs, ce) = cds.unwrap();
                let mut seg: Vec<(i64, i64)> = ex.iter().map(|&(s, e)| (s.max(cs), e.min(ce))).filter(|&(s, e)| s < e).collect();
                if minus {
                    seg.reverse();
                }
                let gpos = |off: i64| -> Option<i64> {
                    let mut o = off;
                    for &(s, e) in &seg {
                        let l = e - s;
                        if o < l {
                            return Some(if minus { e - 1 - o } else { s + o });
                        }
                        o -= l;
                    }
                    None
                };
                let mut off = 0i64;
                for &(s, e) in &seg {
                    if pos >= s && pos < e {
                        off += if minus { e - 1 - pos } else { pos - s };
                        break;
                    }
                    off += e - s;
                }
                let (ci, ph) = (off / 3, (off % 3) as usize);
                let chrom = g.chrom.to_string();
                let cod: Option<Vec<u8>> = (0..3)
                    .map(|i| gpos(ci * 3 + i).and_then(|q| fa.fetch(&chrom, q, q + 1)).map(|v| if minus { comp(v[0]) } else { v[0] }))
                    .collect();
                if let Some(rc) = cod {
                    let mut ac = rc.clone();
                    ac[ph] = if minus { comp(alt) } else { alt };
                    p.codon = format!("{}>{}", String::from_utf8_lossy(&rc), String::from_utf8_lossy(&ac));
                    let (ra, aa2) = (aa(&rc), aa(&ac));
                    p.protein = format!("p.{}{}{}{}", ra, ci + 1, aa2, if ra == aa2 { " (synonymous)" } else if aa2 == '*' { " (stop gained)" } else if ra == '*' { " (stop lost)" } else { "" });
                }
            }
        }
    } else {
        let k = ex.windows(2).position(|w| w[0].1 <= pos && pos < w[1].0)?;
        let (dl, dr) = (pos - ex[k].1, ex[k + 1].0 - 1 - pos);
        // left intron end follows a donor on '+', an acceptor on '-'
        let (d_don, d_acc) = if minus { (dr, dl) } else { (dl, dr) };
        p.part = format!("intron {}/{}", if minus { n - 1 - k } else { k + 1 }, n - 1);
        p.dist = if d_don <= d_acc { format!("+{}", d_don + 1) } else { format!("-{}", d_acc + 1) };
        p.region = if d_don < 2 {
            "splice_donor"
        } else if d_acc < 2 {
            "splice_acceptor"
        } else {
            "intron"
        };
        p.splice_region = d_don.min(d_acc) < 8;
    }
    Some(p)
}

/// Placements of a site on every transcript of the genes over it, the reported one first (MANE, canonical, coding, other).
pub fn places(db: &JcDb, chrom: &str, pos: i64, alt: u8, fa: Option<&Fasta>) -> Vec<Place> {
    let Some(cid) = db.chrom_id(chrom) else { return Vec::new() };
    let mut v: Vec<Place> = db
        .genes_overlapping(cid, pos, pos + 1)
        .into_iter()
        .flat_map(|gi| {
            let g = &db.genes[gi as usize];
            (0..g.txs.len()).filter_map(move |t| place(g, t, pos, alt, fa))
        })
        .collect();
    v.sort_by_key(|p| p.rank);
    v
}

/// One splice path through a site in one sample: reads with the alt base, reads covering the site (both mate-level, no
/// multi-mapped / secondary / supplementary / indel alignments).
pub struct PathCount {
    pub sample: String,
    pub site: usize,
    /// introns of the path, `js-je` (0-based half-open); "unspliced" when none
    pub path: String,
    pub alt: u32,
    pub cover: u32,
}

fn path_of(blocks: &[(i64, i64)]) -> String {
    if blocks.len() < 2 {
        return "unspliced".into();
    }
    blocks.windows(2).map(|w| format!("{}-{}", w[0].1, w[1].0)).collect::<Vec<_>>().join(";")
}

/// The read paths through the chosen sites in every sample that has allele links.
pub fn paths(files: &[&Path], m: &Matrix, keep: &[usize]) -> Result<Vec<PathCount>> {
    let bad = flags::MULTI | flags::SECONDARY | flags::SUPPL | flags::INDEL;
    let per: Vec<Vec<PathCount>> = he_par::map(&files, |f| -> Result<Vec<PathCount>> {
            let s = super::open(f)?;
            let (Some(links), Some(al)) = (s.links.as_ref(), s.alleles.as_ref()) else { return Ok(Vec::new()) };
            let trim = al.0.trim as u32;
            let mut by_ref: BTreeMap<u32, Vec<(u32, usize)>> = BTreeMap::new();
            for &i in keep {
                by_ref.entry(m.sites[i].0).or_default().push((m.sites[i].1, i));
            }
            let mut acc: BTreeMap<(usize, String), (u32, u32)> = BTreeMap::new();
            for (&r, sites) in by_ref.iter_mut() {
                sites.sort_unstable();
                let want: BTreeSet<u32> = sites.iter().map(|x| x.0).collect();
                let site_of = |p: u32| sites.binary_search_by_key(&p, |x| x.0).ok().map(|k| sites[k].1);
                for (l, n) in links.iter_ref(r) {
                    if l.key.flags & bad != 0 || !want.contains(&l.pos) {
                        continue;
                    }
                    let i = site_of(l.pos).unwrap();
                    if l.base != m.sites[i].3 {
                        continue;
                    }
                    let b: Vec<(i64, i64)> = l.key.blocks.iter().map(|&(a, e)| (a as i64, e as i64)).collect();
                    acc.entry((i, path_of(&b))).or_default().0 += n;
                }
                let mut cover = |blocks: Vec<(i64, i64)>, c: u32| {
                    let (lo, hi) = (blocks[0].0, blocks[blocks.len() - 1].1);
                    let ub: Vec<(u32, u32)> = blocks.iter().map(|&(a, e)| (a as u32, e as u32)).collect();
                    for &(p, i) in sites.iter().skip_while(|x| (x.0 as i64) < lo).take_while(|x| (x.0 as i64) < hi) {
                        if covers(&ub, p, trim) {
                            acc.entry((i, path_of(&blocks))).or_default().1 += c;
                        }
                    }
                };
                for (k, c) in s.splice.iter_ref(r) {
                    if k.flags & bad == 0 {
                        cover(k.blocks(), c);
                    }
                }
                for (k, c) in s.exon.iter_ref(r) {
                    if k.flags & bad == 0 {
                        cover(vec![(k.start0 as i64, k.start0 as i64 + k.alen as i64)], c);
                    }
                }
            }
            Ok(acc.into_iter().map(|((site, path), (alt, cover))| PathCount { sample: s.sample.clone(), site, path, alt, cover }).collect())
        })
        .into_iter()
        .collect::<Result<_>>()?;
    Ok(per.into_iter().flatten().collect())
}

/// Run: sites of the targets, their placements and (optionally) the read paths.
pub fn run(files: &[&Path], db: &JcDb, fa: Option<&Fasta>, tg: &[Target], min_depth: u32, min_share: f64, out: &mut impl Write, paths_out: Option<&mut dyn Write>) -> Result<usize> {
    let m = matrix(files, min_depth, min_share)?;
    let keep: Vec<usize> = (0..m.sites.len())
        .filter(|&i| {
            let (r, p, _, _) = m.sites[i];
            let c = norm_chrom(&m.refs[r as usize].0);
            tg.iter().any(|t| t.chrom == c && (p as i64) >= t.s && (p as i64) < t.e)
        })
        .collect();
    write!(out, "chrom\tpos\tref\talt\tgene\tgene_id\ttranscript\ttranscript_name\ttranscript_biotype\ttags\tprotein_id\tregion\tpart\texon_id\tdist\tsplice_region\tnmd_only_exon\tcodon\tprotein\tother_transcripts")?;
    for s in &m.samples {
        write!(out, "\t{s}")?;
    }
    writeln!(out)?;
    let mut gene_of: Vec<String> = vec![String::new(); m.sites.len()];
    for &i in &keep {
        let (r, p, rb, alt) = m.sites[i];
        let chrom = norm_chrom(&m.refs[r as usize].0);
        let pl = places(db, &chrom, p as i64, B[alt as usize], fa);
        let first = pl.first().cloned().unwrap_or_default();
        let mut other: BTreeMap<String, usize> = BTreeMap::new();
        for x in pl.iter().skip(1) {
            *other.entry(format!("{} {}{}", x.gene, x.region, if x.nmd_exon { " (NMD-only exon)" } else { "" })).or_default() += 1;
        }
        gene_of[i] = pl.iter().map(|x| x.gene.clone()).collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>().join(";");
        write!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            m.refs[r as usize].0,
            p + 1,
            B[rb as usize] as char,
            B[alt as usize] as char,
            first.gene,
            first.gene_id,
            first.tx,
            first.tx_name,
            first.tx_biotype,
            first.tags,
            first.protein_id,
            if pl.is_empty() { "intergenic" } else { first.region },
            first.part,
            first.exon_id,
            first.dist,
            first.splice_region as u8,
            pl.iter().any(|x| x.nmd_exon) as u8,
            first.codon,
            first.protein,
            other.iter().map(|(k, n)| format!("{k} x{n}")).collect::<Vec<_>>().join("; ")
        )?;
        for &(a, d, t) in &m.cells[i] {
            write!(out, "\t{a}/{d}{}", if t { "*" } else { "" })?;
        }
        writeln!(out)?;
    }
    if let Some(w) = paths_out {
        writeln!(w, "sample\tchrom\tpos\tref\talt\tgene\tpath\talt_reads\tref_reads\talt_share")?;
        let mut v = paths(files, &m, &keep)?;
        v.sort_by(|a, b| a.site.cmp(&b.site).then(a.sample.cmp(&b.sample)).then(b.cover.cmp(&a.cover)));
        for x in v.iter().filter(|x| x.cover >= 2) {
            let (r, p, rb, alt) = m.sites[x.site];
            let refn = x.cover.saturating_sub(x.alt);
            writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}", x.sample, m.refs[r as usize].0, p + 1, B[rb as usize] as char, B[alt as usize] as char, gene_of[x.site], x.path, x.alt, refn, x.alt as f64 / x.cover as f64)?;
        }
    }
    Ok(keep.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gene(strand: u8, cds: Option<(i64, i64)>) -> Gene {
        let mut g = Gene {
            id: "\"G\"".into(),
            name: "\"G\"".into(),
            chrom: crate::geom::Chr::of("chr1"),
            strand,
            exons: vec![(100, 110), (200, 212), (300, 310)],
            txs: vec![vec![0, 1, 2]],
            tx_bio: vec![1],
            tx_flags: vec![txf::MANE],
            tx_cds: vec![cds],
            tx_ids: vec!["T".into()],
            tx_names: vec!["G-201".into()],
            tx_biotype_names: vec!["protein_coding".into()],
            ..Default::default()
        };
        g.reindex();
        g
    }

    #[test]
    fn placement_on_plus_and_minus_strands() {
        let g = gene(b'+', Some((105, 305)));
        let p = place(&g, 0, 103, b'A', None).unwrap();
        assert_eq!((p.region, p.part.as_str()), ("5'UTR", "exon 1/3"));
        let p = place(&g, 0, 205, b'A', None).unwrap();
        assert_eq!((p.region, p.part.as_str(), p.dist.as_str()), ("CDS", "exon 2/3", "5"));
        let p = place(&g, 0, 110, b'A', None).unwrap();
        assert_eq!((p.region, p.dist.as_str()), ("splice_donor", "+1"));
        let p = place(&g, 0, 199, b'A', None).unwrap();
        assert_eq!((p.region, p.dist.as_str()), ("splice_acceptor", "-1"));
        let p = place(&g, 0, 150, b'A', None).unwrap();
        assert_eq!((p.region, p.part.as_str()), ("intron", "intron 1/2"));
        assert!(place(&g, 0, 50, b'A', None).is_none());
        let m = gene(b'-', Some((105, 305)));
        let p = place(&m, 0, 110, b'A', None).unwrap();
        assert_eq!((p.region, p.part.as_str(), p.dist.as_str()), ("splice_acceptor", "intron 2/2", "-1"));
        let p = place(&m, 0, 307, b'A', None).unwrap();
        assert_eq!((p.region, p.part.as_str()), ("5'UTR", "exon 1/3"));
    }

    #[test]
    fn genetic_code() {
        assert_eq!(aa(b"ATG"), 'M');
        assert_eq!(aa(b"TGG"), 'W');
        assert_eq!(aa(b"TAA"), '*');
        assert_eq!(aa(b"GGC"), 'G');
    }
}
