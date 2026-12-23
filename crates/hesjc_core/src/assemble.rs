//! Transcript models from the junction chains of `.sjc` files: the part of a transcript assembler (StringTie's role in the Shiba pipeline)
//! that decides which transcripts a splicing analysis defines its events on, without reading a BAM.
//!
//! In a locus (`crate::locus`) the patterns are chains of junctions that single fragments touch, with their counts. The chains give the
//! splice graph (junction -> next junction, weighted by the fragments that show the pair) and the phasing (which junction follows a pair).
//! Paths are built by covering every supported edge of the graph, the heaviest first: a path extends forward and backward along the
//! heaviest edge that the phasing allows, and marks its edges covered. The terminal exons take their extent from the annotation (the
//! exon of the gene that ends/starts at the junction, else the one that contains it, else `end_len` bases). Only paths that are not
//! a stretch of an annotated transcript are kept: the annotation is merged with them afterwards, as `stringtie --merge -G` does.
use crate::locus::{Locus, LocusSet};
use he_hash::{AHashMap, AHashSet};
use crate::indexer::jcdb::{gtf::Gene, JcDb};

#[derive(Clone, Debug)]
pub struct AssembleParams {
    /// fragments (all samples) a junction and an edge need
    pub min_reads: f64,
    /// a junction needs this share of the most supported junction at its donor and at its acceptor
    pub frac: f64,
    /// extent of a terminal exon the annotation gives none for
    pub end_len: i64,
}

impl Default for AssembleParams {
    fn default() -> Self {
        AssembleParams { min_reads: 3.0, frac: 0.01, end_len: 150 }
    }
}

/// A transcript the annotation does not have: exons 0-based half-open, ascending.
#[derive(Clone, Debug)]
pub struct Model {
    /// the annotated gene it belongs to; None: a new gene of its locus (`locus`)
    pub gene: Option<u32>,
    pub locus: usize,
    pub chrom: String,
    pub strand: u8,
    pub exons: Vec<(i64, i64)>,
    /// the fewest fragments on one of its edges
    pub reads: f64,
    /// junctions the annotation does not have
    pub new_junctions: usize,
}

#[derive(Debug, Default)]
pub struct Stat {
    pub loci: usize,
    pub paths: usize,
    pub annotated: usize,
    pub no_gene: usize,
}

/// junction chains of the locus with their fragments (every sample): sorted junction indices, same chain merged
fn chains(l: &Locus) -> AHashMap<Vec<u32>, f64> {
    let nj = l.juncs.len() as u32;
    let mut m: AHashMap<Vec<u32>, f64> = AHashMap::new();
    for p in &l.patterns {
        let js: Vec<u32> = p.feats.iter().copied().filter(|&f| f < nj).collect();
        if js.is_empty() || !js.windows(2).all(|w| l.juncs[w[0] as usize].1 <= l.juncs[w[1] as usize].0) {
            continue;
        }
        *m.entry(js).or_insert(0.0) += p.counts.iter().map(|&c| c as f64).sum::<f64>();
    }
    m
}

/// Paths of one locus: junction indices, ascending, with the fewest fragments on their edges.
fn paths(l: &Locus, par: &AssembleParams) -> Vec<(Vec<u32>, f64)> {
    let ch = chains(l);
    let nj = l.juncs.len();
    let mut w = vec![0.0f64; nj];
    for (c, n) in &ch {
        for &j in c {
            w[j as usize] += n;
        }
    }
    // a junction competes with the others that share its donor or acceptor, not with the whole locus
    let mut site: AHashMap<(bool, i64), f64> = AHashMap::new();
    for (j, &(a, b)) in l.juncs.iter().enumerate() {
        for k in [(false, a), (true, b)] {
            let m = site.entry(k).or_insert(0.0);
            *m = m.max(w[j]);
        }
    }
    let ok = |j: u32| {
        let (a, b) = l.juncs[j as usize];
        w[j as usize] >= par.min_reads && w[j as usize] >= par.frac * site[&(false, a)].max(site[&(true, b)])
    };
    let mut edge: AHashMap<(u32, u32), f64> = AHashMap::new();
    let mut after: AHashMap<(u32, u32), AHashSet<u32>> = AHashMap::new();
    let mut before: AHashMap<(u32, u32), AHashSet<u32>> = AHashMap::new();
    let mut alone = vec![0.0f64; nj];
    for (c, n) in &ch {
        if !c.iter().all(|&j| ok(j)) {
            continue;
        }
        if c.len() == 1 {
            alone[c[0] as usize] += n;
        }
        for p in c.windows(2) {
            *edge.entry((p[0], p[1])).or_insert(0.0) += n;
        }
        for t in c.windows(3) {
            after.entry((t[0], t[1])).or_default().insert(t[2]);
            before.entry((t[1], t[2])).or_default().insert(t[0]);
        }
    }
    edge.retain(|_, n| *n >= par.min_reads);
    let mut succ: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nj];
    let mut pred: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nj];
    for (&(a, b), &n) in &edge {
        succ[a as usize].push((b, n));
        pred[b as usize].push((a, n));
    }
    // seeds: every edge, and every junction that has no edge, the heaviest first (ties by position: deterministic)
    let mut seeds: Vec<(f64, u32, u32)> = edge.iter().map(|(&(a, b), &n)| (n, a, b)).collect();
    for j in 0..nj as u32 {
        if alone[j as usize] >= par.min_reads && ok(j) && succ[j as usize].is_empty() && pred[j as usize].is_empty() {
            seeds.push((alone[j as usize], j, u32::MAX));
        }
    }
    seeds.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap().then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    let mut covered: AHashSet<(u32, u32)> = AHashSet::new();
    let mut seen: AHashSet<Vec<u32>> = AHashSet::new();
    let mut out = Vec::new();
    for (n, a, b) in seeds {
        if b != u32::MAX && covered.contains(&(a, b)) {
            continue;
        }
        let mut path = if b == u32::MAX { vec![a] } else { vec![a, b] };
        // forward / backward along the heaviest edge the phasing allows
        loop {
            let k = path.len();
            let last = path[k - 1];
            let allow = if k >= 2 { after.get(&(path[k - 2], last)) } else { None };
            let best = succ[last as usize].iter().filter(|(z, _)| allow.map_or(true, |s| s.contains(z))).max_by(|x, y| x.1.partial_cmp(&y.1).unwrap().then(y.0.cmp(&x.0)));
            match best {
                Some(&(z, _)) => path.push(z),
                None => break,
            }
        }
        loop {
            let first = path[0];
            let allow = if path.len() >= 2 { before.get(&(first, path[1])) } else { None };
            let best = pred[first as usize].iter().filter(|(z, _)| allow.map_or(true, |s| s.contains(z))).max_by(|x, y| x.1.partial_cmp(&y.1).unwrap().then(y.0.cmp(&x.0)));
            match best {
                Some(&(z, _)) => path.insert(0, z),
                None => break,
            }
        }
        for p in path.windows(2) {
            covered.insert((p[0], p[1]));
        }
        let reads = path.windows(2).map(|p| edge[&(p[0], p[1])]).fold(n, f64::min);
        if seen.insert(path.clone()) {
            out.push((path, reads));
        }
    }
    out
}

/// start of the first exon that ends at `js` (the exon of the gene with most transcripts), else of the exon that holds `js`, else `js - len`
fn exon_start(g: &Gene, js: i64, len: i64) -> i64 {
    let uses = |i: u32| g.txs.iter().filter(|t| t.contains(&i)).count();
    let at: Vec<u32> = g.by_end.get(&js).cloned().unwrap_or_default();
    let pick = |v: Vec<u32>| v.into_iter().max_by_key(|&i| (uses(i), g.exons[i as usize].1 - g.exons[i as usize].0));
    if let Some(i) = pick(at) {
        return g.exons[i as usize].0;
    }
    let inside: Vec<u32> = (0..g.exons.len() as u32).filter(|&i| g.exons[i as usize].0 < js && js < g.exons[i as usize].1).collect();
    pick(inside).map_or(js - len, |i| g.exons[i as usize].0)
}

/// end of the last exon that starts at `je`, else of the exon that holds `je`, else `je + len`
fn exon_end(g: &Gene, je: i64, len: i64) -> i64 {
    let uses = |i: u32| g.txs.iter().filter(|t| t.contains(&i)).count();
    let at: Vec<u32> = g.by_start.get(&je).cloned().unwrap_or_default();
    let pick = |v: Vec<u32>| v.into_iter().max_by_key(|&i| (uses(i), g.exons[i as usize].1 - g.exons[i as usize].0));
    if let Some(i) = pick(at) {
        return g.exons[i as usize].1;
    }
    let inside: Vec<u32> = (0..g.exons.len() as u32).filter(|&i| g.exons[i as usize].0 < je && je < g.exons[i as usize].1).collect();
    pick(inside).map_or(je + len, |i| g.exons[i as usize].1)
}

/// the models of every locus that the annotation `db` does not hold
pub fn assemble(ls: &LocusSet, db: &JcDb, par: &AssembleParams) -> (Vec<Model>, Stat) {
    let per = he_par::map_range(ls.loci.len(), |li| {
        let l = &ls.loci[li];
        let mut models = Vec::new();
        let mut st = Stat { loci: 1, ..Default::default() };
        let chrom = &ls.chroms[l.chrom as usize];
        let Some(cid) = db.chrom_id(chrom) else { return (models, st) };
        for (path, reads) in paths(l, par) {
            st.paths += 1;
            let introns: Vec<(i64, i64)> = path.iter().map(|&j| l.juncs[j as usize]).collect();
            let (s, e) = (introns[0].0, introns[introns.len() - 1].1);
            let strand = if l.strand == b'+' || l.strand == b'-' { Some(l.strand) } else { None };
            let genes = db.genes_containing(cid, s, e, strand);
            let known = |g: &Gene| introns.iter().filter(|i| g.intron_flags.contains_key(i)).count();
            let Some(&gi) = genes.iter().max_by_key(|&&g| (known(&db.genes[g as usize]), std::cmp::Reverse(db.genes[g as usize].span().1 - db.genes[g as usize].span().0))) else {
                // outside every gene: a new gene of the locus, when the library gives the strand
                st.no_gene += 1;
                if let Some(strand) = strand {
                    let mut exons = vec![(s - par.end_len, s)];
                    exons.extend(introns.windows(2).map(|w| (w[0].1, w[1].0)));
                    exons.push((e, e + par.end_len));
                    models.push(Model { gene: None, locus: li, chrom: chrom.clone(), strand, exons, reads, new_junctions: introns.len() });
                }
                continue;
            };
            let g = &db.genes[gi as usize];
            // a stretch of an annotated transcript is not a new model
            let explained = g.txs.iter().any(|t| {
                let ti: Vec<(i64, i64)> = t.windows(2).map(|w| (g.exons[w[0] as usize].1, g.exons[w[1] as usize].0)).collect();
                ti.len() >= introns.len() && ti.windows(introns.len()).any(|w| w == introns.as_slice())
            });
            if explained {
                st.annotated += 1;
                continue;
            }
            let mut exons = vec![(exon_start(g, s, par.end_len), s)];
            for w in introns.windows(2) {
                exons.push((w[0].1, w[1].0));
            }
            exons.push((e, exon_end(g, e, par.end_len)));
            models.push(Model { gene: Some(gi), locus: li, chrom: chrom.clone(), strand: g.strand, exons, reads, new_junctions: introns.iter().filter(|i| !g.intron_flags.contains_key(i)).count() });
        }
        (models, st)
    });
    // loci come back in order: the model numbers do not depend on the thread count
    let mut models = Vec::new();
    let mut st = Stat::default();
    for (m, s) in per {
        models.extend(m);
        st.loci += s.loci;
        st.paths += s.paths;
        st.annotated += s.annotated;
        st.no_gene += s.no_gene;
    }
    (models, st)
}

/// GTF text of the models (1-based, `chr` prefix dropped when `plain` as Ensembl GTFs write them): transcript and exon lines with the
/// gene's id and name (a path outside every gene: a new gene `HESJC.G<locus>`); transcript ids `HESJC.<n>`
pub fn gtf(models: &[Model], db: &JcDb, plain: bool) -> String {
    use std::fmt::Write;
    let mut out = String::new();
    for (n, m) in models.iter().enumerate() {
        let chrom = if plain { m.chrom.trim_start_matches("chr") } else { m.chrom.as_str() };
        let attr = match m.gene {
            Some(g) => {
                let g = &db.genes[g as usize];
                let (gid, gname) = (g.id_clean(), g.name_clean());
                format!("gene_id \"{gid}\"; transcript_id \"HESJC.{}\"; gene_name \"{gname}\"; ref_gene_id \"{gid}\";", n + 1)
            }
            None => format!("gene_id \"HESJC.G{}\"; transcript_id \"HESJC.{}\";", m.locus + 1, n + 1),
        };
        let _ = writeln!(out, "{chrom}\tHeSjc\ttranscript\t{}\t{}\t.\t{}\t.\t{attr} cov \"{:.2}\";", m.exons[0].0 + 1, m.exons[m.exons.len() - 1].1, m.strand as char, m.reads);
        let k = m.exons.len();
        for (i, &(s, e)) in m.exons.iter().enumerate() {
            let no = if m.strand == b'-' { k - i } else { i + 1 };
            let _ = writeln!(out, "{chrom}\tHeSjc\texon\t{}\t{}\t.\t{}\t.\t{attr} exon_number \"{no}\";", s + 1, e, m.strand as char);
        }
    }
    out
}
