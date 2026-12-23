//! `hesjc dev gridcheck`: can the annotation's exon boundaries cut a gene into windows that reads never cross? A window between two
//! cut points (every annotated exon start and end on a strand, and the gene's ends) is observed cleanly only if no splice read
//! starts or ends inside it. This counts, per sample, the junction reads whose ends lie on cut points and those with an end inside
//! a window, and lists every such end (an off-cut splice site) over all samples with its reads, its samples, whether it lies in an
//! exon or an intron of its gene, and how much of the splicing at its partner site it takes (the share of the reads of every
//! junction from the same partner end): a small share leaves the window nearly whole, a large one breaks it.
use crate::genecount::simple::policy;
use crate::indexer::jcdb::fasta::Fasta;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use anyhow::Result;
use he_hash::{AHashMap, AHashSet};
use std::io::Write;
use std::path::Path;

/// Cut points: (chromosome, strand, position) of every annotated exon start and end, and every gene's ends
pub fn cuts(db: &JcDb) -> AHashSet<(u32, u8, i64)> {
    let mut c = AHashSet::new();
    for (g, gg) in db.genes.iter().enumerate() {
        let cid = db.gene_cid(g as u32);
        for &(s, e) in &gg.exons {
            c.insert((cid, gg.strand, s));
            c.insert((cid, gg.strand, e));
        }
        let (s, e) = gg.span();
        c.insert((cid, gg.strand, s));
        c.insert((cid, gg.strand, e));
    }
    c
}

#[derive(Default, Clone)]
pub struct SampleStat {
    pub name: String,
    pub junction_reads: f64,
    pub on_cuts: f64,
    pub one_off: f64,
    pub both_off: f64,
    pub outside_genes: f64,
}

/// An off-cut splice end over all samples
#[derive(Default, Clone)]
pub struct OffSite {
    pub reads: f64,
    pub samples: u32,
    /// the largest share this end's junctions take of the splicing at their partner end (one sample's reads)
    pub max_share: f64,
    /// junctions using it (distinct)
    pub junctions: u32,
}

/// One sample: its counts, the off-cut ends (key: chrom id, strand, position) with reads and the largest partner share
/// A sample's junction reads per (chromosome, strand, js, je): the strand of the library or the read, else the junction's splice
/// motif on the genome (GT-AG, GC-AG, AT-AC read on one strand), else the strand whose cut points it fits better
pub fn junction_reads(db: &JcDb, cut: &AHashSet<(u32, u8, i64)>, fa: Option<&Fasta>, s: &Sjc, lib: LibType) -> AHashMap<(u32, u8, i64, i64), f64> {
    let pol = policy(lib);
    // mitochondrial transcripts are not spliced: their gaps are deletions, outside the grid
    let cids: Vec<Option<u32>> = s.refs.iter().map(|(nm, _)| if matches!(nm.as_str(), "chrM" | "MT" | "M" | "chrMT") { None } else { db.chrom_id(nm) }).collect();
    let mut jr: AHashMap<(u32, u8, i64, i64), f64> = AHashMap::new();
    let mut motif: AHashMap<(u32, i64, i64), Option<u8>> = AHashMap::new();
    for (k, c, req) in pol.iter_splice(s) {
        let w = c as f64 * if s.paired && !k.merged() { 0.5 } else { 1.0 };
        let Some(cid) = cids.get(k.ref_id as usize).copied().flatten() else { continue };
        let strand = req.or(k.xs_strand());
        for &(js, je) in &k.j {
            let (js, je) = (js as i64, je as i64);
            let sd = strand.unwrap_or_else(|| {
                let by_motif = fa.and_then(|fa| {
                    *motif.entry((cid, js, je)).or_insert_with(|| {
                        let chrom = &db.chroms[cid as usize];
                        let plus = fa.motif(chrom, js, je, b'+').is_some_and(|m| crate::indexer::jcdb::fasta::canonical(&m));
                        let minus = fa.motif(chrom, js, je, b'-').is_some_and(|m| crate::indexer::jcdb::fasta::canonical(&m));
                        match (plus, minus) {
                            (true, false) => Some(b'+'),
                            (false, true) => Some(b'-'),
                            _ => None,
                        }
                    })
                });
                by_motif.unwrap_or_else(|| {
                    let f = |x: u8| cut.contains(&(cid, x, js)) as u8 + cut.contains(&(cid, x, je)) as u8;
                    if f(b'-') > f(b'+') { b'-' } else { b'+' }
                })
            });
            *jr.entry((cid, sd, js, je)).or_insert(0.0) += w;
        }
    }
    jr
}

fn one(db: &JcDb, cut: &AHashSet<(u32, u8, i64)>, fa: Option<&Fasta>, s: &Sjc, lib: LibType, name: &str) -> (SampleStat, AHashMap<(u32, u8, i64), (f64, f64, AHashSet<(i64, i64)>)>) {
    let mut st = SampleStat { name: name.to_string(), ..Default::default() };
    let jr = junction_reads(db, cut, fa, s, lib);
    // reads at each end of every junction (the partner totals)
    let mut at_left: AHashMap<(u32, u8, i64), f64> = AHashMap::new();
    let mut at_right: AHashMap<(u32, u8, i64), f64> = AHashMap::new();
    for (&(cid, sd, js, je), &w) in &jr {
        *at_left.entry((cid, sd, js)).or_insert(0.0) += w;
        *at_right.entry((cid, sd, je)).or_insert(0.0) += w;
    }
    let mut off: AHashMap<(u32, u8, i64), (f64, f64, AHashSet<(i64, i64)>)> = AHashMap::new();
    for (&(cid, sd, js, je), &w) in &jr {
        st.junction_reads += w;
        if db.genes_containing(cid, js, je, Some(sd)).is_empty() {
            st.outside_genes += w;
            continue;
        }
        let (l, r) = (cut.contains(&(cid, sd, js)), cut.contains(&(cid, sd, je)));
        match (l, r) {
            (true, true) => st.on_cuts += w,
            (false, false) => st.both_off += w,
            _ => st.one_off += w,
        }
        // an off-cut end: its share of the splicing at the other end (the partner)
        if !l {
            let share = w / at_right[&(cid, sd, je)];
            let e = off.entry((cid, sd, js)).or_insert((0.0, 0.0, AHashSet::new()));
            e.0 += w;
            e.1 = e.1.max(share);
            e.2.insert((js, je));
        }
        if !r {
            let share = w / at_left[&(cid, sd, js)];
            let e = off.entry((cid, sd, je)).or_insert((0.0, 0.0, AHashSet::new()));
            e.0 += w;
            e.1 = e.1.max(share);
            e.2.insert((js, je));
        }
    }
    (st, off)
}

/// `hesjc dev gridcheck FILES --jcdb J -o PREFIX`: `<prefix>_samples.csv`, `<prefix>_sites.tsv`
pub fn gridcheck(db: &JcDb, paths: &[&Path], lib: Option<LibType>, fa: Option<&Fasta>, extra: Option<&Path>, out: &Path) -> Result<()> {
    let mut cut = cuts(db);
    if let Some(x) = extra {
        let n0 = cut.len();
        cut.extend(read_cuts(db, x)?);
        eprintln!("cut points: {} from the annotation, {} added from {}", n0, cut.len() - n0, x.display());
    }
    let per: Vec<(SampleStat, AHashMap<(u32, u8, i64), (f64, f64, AHashSet<(i64, i64)>)>)> = he_par::map(&paths, |p| -> Result<_> {
            let s = crate::indexer::sjc::open(p)?;
            let (a, d) = s.strand();
            let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
            let name = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default();
            Ok(one(db, &cut, fa, &s, l, &name))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let pre = out.to_string_lossy();
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{pre}_samples.csv"))?);
    writeln!(w, "sample,junction_reads,on_cuts,one_end_off,both_ends_off,outside_genes,off_share")?;
    for (s, _) in &per {
        let inside = s.on_cuts + s.one_off + s.both_off;
        writeln!(w, "{},{:.0},{:.0},{:.0},{:.0},{:.0},{:.5}", s.name, s.junction_reads, s.on_cuts, s.one_off, s.both_off, s.outside_genes, if inside > 0.0 { (s.one_off + s.both_off) / inside } else { f64::NAN })?;
    }
    w.flush()?;
    let mut all: AHashMap<(u32, u8, i64), OffSite> = AHashMap::new();
    let mut js_all: AHashMap<(u32, u8, i64), AHashSet<(i64, i64)>> = AHashMap::new();
    for (_, off) in &per {
        for (k, (r, sh, js)) in off {
            let e = all.entry(*k).or_default();
            e.reads += r;
            e.samples += 1;
            e.max_share = e.max_share.max(*sh);
            js_all.entry(*k).or_default().extend(js.iter().copied());
        }
    }
    let mut rows: Vec<((u32, u8, i64), OffSite)> = all.into_iter().collect();
    for (k, o) in rows.iter_mut() {
        o.junctions = js_all[k].len() as u32;
    }
    rows.sort_by(|a, b| b.1.reads.total_cmp(&a.1.reads));
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{pre}_sites.tsv"))?);
    writeln!(w, "chrom\tstrand\tpos\tgene\tcoding\tin_exon\treads\tsamples\tmax_partner_share\tjunctions")?;
    for ((cid, sd, p), o) in &rows {
        let gs = db.genes_containing(*cid, *p, *p + 1, Some(*sd));
        let gene = gs.iter().map(|&g| db.genes[g as usize].name.trim_matches('"').to_string()).collect::<Vec<_>>().join(";");
        let coding = gs.iter().any(|&g| db.genes[g as usize].biotype == crate::indexer::jcdb::gtf::bio::CODING);
        let in_exon = gs.iter().any(|&g| db.genes[g as usize].exons.iter().any(|&(a, b)| a < *p && *p < b));
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.4}\t{}", db.chroms[*cid as usize], *sd as char, p, gene, coding, in_exon, o.reads, o.samples, o.max_share, o.junctions)?;
    }
    w.flush()?;
    Ok(())
}

/// Cut points added to the annotation (`gridfill`'s `<prefix>_cuts.tsv`: chrom, strand, pos, kind)
pub fn read_cuts(db: &JcDb, p: &Path) -> Result<Vec<(u32, u8, i64)>> {
    let mut v = Vec::new();
    for l in std::fs::read_to_string(p)?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 3 {
            continue;
        }
        if let Some(cid) = db.chrom_id(f[0]) {
            v.push((cid, f[1].as_bytes()[0], f[2].parse()?));
        }
    }
    Ok(v)
}

/// What a common junction end the annotation lacks is, read from where it lies and the other common junctions
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Novel {
    /// inside an annotated exon: a new 5' / 3' splice site within it
    ExonInternal,
    /// in an intron, the edge of a stretch that ends at an annotated exon's boundary with no splice end between: the exon extended
    ExonExtension,
    /// in an intron, paired with a splice end on the other side within the intron: a new exon
    NewExon,
    /// in an intron, no partner: the edge of a new first (a donor) or last (an acceptor) exon
    NewTerminal,
    /// outside every gene on the strand
    OutsideGene,
}

impl Novel {
    fn name(self) -> &'static str {
        match self {
            Novel::ExonInternal => "exon_internal_site",
            Novel::ExonExtension => "exon_extension",
            Novel::NewExon => "new_exon",
            Novel::NewTerminal => "new_terminal_exon",
            Novel::OutsideGene => "outside_gene",
        }
    }
}

/// `hesjc dev gridfill FILES --jcdb J --fasta F -o PREFIX`: complete the annotation's cut points from the splice ends common to the
/// samples (spliced at, by any junction, in >= `min_frac` of them; mitochondria aside): every common end that is no cut point is read as what it is (`Novel`), and
/// becomes a cut point. Junctions that join two genes are listed as read-through. `<prefix>_novel.tsv` (one row per new end, with
/// the new exon it bounds), `<prefix>_cuts.tsv` (the added cut points), `<prefix>_readthrough.tsv`.
pub fn gridfill(db: &JcDb, fa: &Fasta, paths: &[&Path], lib: Option<LibType>, min_frac: f64, out: &Path) -> Result<()> {
    /// a new exon is at most this long (a longer stretch is read as two terminal edges)
    const MAX_EXON: i64 = 10_000;
    let cut = cuts(db);
    let per: Vec<AHashMap<(u32, u8, i64, i64), f64>> = he_par::map(&paths, |p| -> Result<_> {
            let s = crate::indexer::sjc::open(p)?;
            let (a, d) = s.strand();
            let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
            Ok(junction_reads(db, &cut, Some(fa), &s, l))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let n = per.len();
    let need = ((min_frac * n as f64).ceil() as usize).max(1);
    // a cut point is a place: an end is common when the samples splice at it (by whatever junctions) in >= need of them
    // end key: (chrom, strand, position, side): side 0 = js (a stretch ends on its left), 1 = je (a stretch starts on its right)
    let mut end_n: AHashMap<(u32, u8, i64, u8), (f64, usize, AHashSet<(i64, i64)>)> = AHashMap::new();
    let mut junc: AHashMap<(u32, u8, i64, i64), (f64, usize)> = AHashMap::new();
    for m in &per {
        let mut seen: AHashSet<(u32, u8, i64, u8)> = AHashSet::new();
        for (&(cid, sd, js, je), &w) in m {
            for k in [(cid, sd, js, 0u8), (cid, sd, je, 1u8)] {
                let e = end_n.entry(k).or_insert((0.0, 0, AHashSet::new()));
                e.0 += w;
                e.2.insert((js, je));
                if seen.insert(k) {
                    e.1 += 1;
                }
            }
            let j = junc.entry((cid, sd, js, je)).or_insert((0.0, 0));
            j.0 += w;
            j.1 += 1;
        }
    }
    let common_ends: Vec<((u32, u8, i64, u8), (f64, usize, u32))> =
        end_n.into_iter().filter(|(_, v)| v.1 >= need).map(|(k, v)| (k, (v.0, v.1, v.2.len() as u32))).collect();
    eprintln!("{} samples: {} splice ends used in >= {} of them", n, common_ends.len(), need);
    // the common ends by side: right ends (je, a stretch starts there) and left ends (js, a stretch ends there)
    let mut rights: AHashMap<(u32, u8), Vec<i64>> = AHashMap::new();
    let mut lefts: AHashMap<(u32, u8), Vec<i64>> = AHashMap::new();
    for ((cid, sd, p, side), _) in &common_ends {
        if *side == 1 { rights.entry((*cid, *sd)).or_default().push(*p) } else { lefts.entry((*cid, *sd)).or_default().push(*p) }
    }
    for v in rights.values_mut().chain(lefts.values_mut()) {
        v.sort_unstable();
        v.dedup();
    }
    // annotated exons by strand, sorted
    let mut exons: AHashMap<(u32, u8), Vec<(i64, i64)>> = AHashMap::new();
    for (g, gg) in db.genes.iter().enumerate() {
        let cid = db.gene_cid(g as u32);
        exons.entry((cid, gg.strand)).or_default().extend(gg.exons.iter().copied());
    }
    for v in exons.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    let in_exon = |cid: u32, sd: u8, p: i64| exons.get(&(cid, sd)).is_some_and(|v| v.iter().any(|&(a, b)| a < p && p < b));
    // the next annotated boundary to the right of p (an exon start) / to the left (an exon end)
    let next_start = |cid: u32, sd: u8, p: i64| exons.get(&(cid, sd)).and_then(|v| v.iter().filter(|x| x.0 > p).map(|x| x.0).min());
    let prev_end = |cid: u32, sd: u8, p: i64| exons.get(&(cid, sd)).and_then(|v| v.iter().filter(|x| x.1 < p).map(|x| x.1).max());
    // per new end: kind, the stretch it bounds, reads and samples of its junctions
    let mut ends: AHashMap<(u32, u8, i64), (Novel, i64, i64, f64, usize, u32)> = AHashMap::new();
    let mut through: Vec<((u32, u8, i64, i64), (f64, usize), String, String)> = Vec::new();
    for (&(cid, sd, js, je), &(w, k)) in &junc {
        if k < need {
            continue;
        }
        let gl = db.genes_containing(cid, js, js + 1, Some(sd));
        let gr = db.genes_containing(cid, je - 1, je, Some(sd));
        if !gl.is_empty() && !gr.is_empty() && !gl.iter().any(|g| gr.contains(g)) {
            let nm = |gs: &[u32]| gs.iter().map(|&g| db.genes[g as usize].name.trim_matches('"').to_string()).collect::<Vec<_>>().join(";");
            through.push(((cid, sd, js, je), (w, k), nm(&gl), nm(&gr)));
        }
    }
    for &((cid, sd, p, side), (w, k, nj)) in &common_ends {
        if cut.contains(&(cid, sd, p)) {
            continue;
        }
        let starts = side == 1;
        let kind_span = if db.genes_containing(cid, p, p + 1, Some(sd)).is_empty() {
            (Novel::OutsideGene, p, p)
        } else if in_exon(cid, sd, p) {
            (Novel::ExonInternal, p, p)
        } else if starts {
            // a stretch from p rightwards: its end is the next common left end or an annotated exon start, whichever first
            let b = lefts.get(&(cid, sd)).and_then(|v| v.iter().copied().find(|&x| x > p));
            let s0 = next_start(cid, sd, p);
            match (b, s0) {
                (_, Some(s0)) if b.is_none_or(|b| s0 <= b) && s0 - p <= MAX_EXON => (Novel::ExonExtension, p, s0),
                (Some(b), _) if b - p <= MAX_EXON => (Novel::NewExon, p, b),
                _ => (Novel::NewTerminal, p, p),
            }
        } else {
            let a = rights.get(&(cid, sd)).and_then(|v| v.iter().copied().rev().find(|&x| x < p));
            let e0 = prev_end(cid, sd, p);
            match (a, e0) {
                (_, Some(e0)) if a.is_none_or(|a| e0 >= a) && p - e0 <= MAX_EXON => (Novel::ExonExtension, e0, p),
                (Some(a), _) if p - a <= MAX_EXON => (Novel::NewExon, a, p),
                _ => (Novel::NewTerminal, p, p),
            }
        };
        let e = ends.entry((cid, sd, p)).or_insert((kind_span.0, kind_span.1, kind_span.2, 0.0, 0, 0));
        e.3 += w;
        e.4 = e.4.max(k);
        e.5 += nj;
    }
    let pre = out.to_string_lossy();
    let mut rows: Vec<_> = ends.into_iter().collect();
    rows.sort_by(|a, b| a.0.cmp(&b.0));
    let mut wn = std::io::BufWriter::new(std::fs::File::create(format!("{pre}_novel.tsv"))?);
    let mut wc = std::io::BufWriter::new(std::fs::File::create(format!("{pre}_cuts.tsv"))?);
    writeln!(wn, "chrom\tstrand\tpos\tkind\tstretch_start\tstretch_end\tgene\tcoding\treads\tsamples\tjunctions")?;
    writeln!(wc, "chrom\tstrand\tpos\tkind")?;
    let mut by_kind: std::collections::BTreeMap<&str, (usize, usize)> = Default::default();
    for ((cid, sd, p), (kind, a, b, w, k, nj)) in &rows {
        let gs = db.genes_containing(*cid, *p, *p + 1, Some(*sd));
        let gene = gs.iter().map(|&g| db.genes[g as usize].name.trim_matches('"').to_string()).collect::<Vec<_>>().join(";");
        let coding = gs.iter().any(|&g| db.genes[g as usize].biotype == crate::indexer::jcdb::gtf::bio::CODING);
        let c = db.chroms[*cid as usize].as_str();
        writeln!(wn, "{c}\t{}\t{p}\t{}\t{a}\t{b}\t{gene}\t{coding}\t{w:.1}\t{k}\t{nj}", *sd as char, kind.name())?;
        writeln!(wc, "{c}\t{}\t{p}\t{}", *sd as char, kind.name())?;
        let e = by_kind.entry(kind.name()).or_default();
        e.0 += 1;
        e.1 += coding as usize;
    }
    wn.flush()?;
    wc.flush()?;
    let mut wt = std::io::BufWriter::new(std::fs::File::create(format!("{pre}_readthrough.tsv"))?);
    writeln!(wt, "chrom\tstrand\tjs\tje\tleft_gene\tright_gene\treads\tsamples")?;
    for ((cid, sd, js, je), (w, k), l, r) in &through {
        writeln!(wt, "{}\t{}\t{js}\t{je}\t{l}\t{r}\t{w:.1}\t{k}", db.chroms[*cid as usize], *sd as char)?;
    }
    wt.flush()?;
    for (k, (n, c)) in &by_kind {
        eprintln!("  {k:<20} {n:>7} ends ({c} in coding genes)");
    }
    eprintln!("  read-through junctions: {}", through.len());
    Ok(())
}
