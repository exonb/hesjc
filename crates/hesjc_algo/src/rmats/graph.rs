//! Per-gene splice graph, and the discovery of read-supported junctions that connect known
//! splice sites ("novel junctions" in rMATS terms).
use crate::indexer::jcdb::Gene;
use crate::indexer::sjc::ReadPolicy;
use crate::util::index::BucketIndex;
use he_hash::AHashSet;
use he_par::prelude::*;

#[derive(Clone)]
pub struct GeneModel {
    pub gene: Gene,
    /// consecutive exon pairs of annotated transcripts
    pub edge_gtf: AHashSet<(u32, u32)>,
    /// edges created by read-supported junctions
    pub edge_bam: AHashSet<(u32, u32)>,
    /// consecutive exon triples (left, mid, right) of annotated transcripts
    pub tri_gtf: AHashSet<(u32, u32, u32)>,
    pub tri_bam: AHashSet<(u32, u32, u32)>,
    /// (jstart, jend) junctions that connect two splice sites of this gene
    pub known: AHashSet<(i64, i64)>,
    pub preds: Vec<Vec<u32>>,
    pub succs: Vec<Vec<u32>>,
    pub exon_set: AHashSet<(i64, i64)>,
}

impl GeneModel {
    pub fn new(gene: Gene) -> GeneModel {
        let mut edge_gtf = AHashSet::new();
        let mut tri_gtf = AHashSet::new();
        for tx in &gene.txs {
            for w in tx.windows(2) {
                edge_gtf.insert((w[0], w[1]));
            }
            for w in tx.windows(3) {
                tri_gtf.insert((w[0], w[1], w[2]));
            }
        }
        let exon_set: AHashSet<(i64, i64)> = gene.exons.iter().copied().collect();
        let mut m = GeneModel {
            gene,
            edge_gtf,
            edge_bam: AHashSet::new(),
            tri_gtf,
            tri_bam: AHashSet::new(),
            known: AHashSet::new(),
            preds: Vec::new(),
            succs: Vec::new(),
            exon_set,
        };
        m.rebuild_adj();
        m
    }

    /// Recompute the sorted predecessor / successor lists from the edge sets.
    pub fn rebuild_adj(&mut self) {
        let n = self.gene.exons.len();
        let mut preds = vec![Vec::new(); n];
        let mut succs = vec![Vec::new(); n];
        for &(a, b) in self.edge_gtf.iter().chain(self.edge_bam.iter()) {
            preds[b as usize].push(a);
            succs[a as usize].push(b);
        }
        for v in preds.iter_mut().chain(succs.iter_mut()) {
            v.sort_unstable();
            v.dedup();
        }
        self.preds = preds;
        self.succs = succs;
    }

    pub fn edge_any(&self, a: u32, b: u32) -> bool {
        self.edge_gtf.contains(&(a, b)) || self.edge_bam.contains(&(a, b))
    }
}

/// Result of relating one junction to one gene.
#[derive(Clone, Debug, PartialEq)]
pub enum Located {
    /// the two splice sites are consecutive exons of an annotated transcript
    Known,
    /// connects known sites without being an annotated junction; carries the triads
    /// (left, mid, right) to add to the graph
    Connected(Vec<(u32, u32, u32)>),
    No,
}

/// Junction [jstart, jend0): `jstart` = end of the upstream exon, `jend0` = start of the
/// downstream exon (0-based half-open). [R-G-4, R-G-5]
pub fn locate_novel(g: &Gene, jstart: i64, jend0: i64) -> Located {
    let je1 = jend0;
    if !g.by_end.contains_key(&jstart) || !g.by_start.contains_key(&je1) {
        return Located::No;
    }
    let mut triads: Vec<(u32, u32, u32)> = Vec::new();
    let mut connected = false;
    for tx in &g.txs {
        let mut ui: Option<usize> = None;
        let mut di: Option<usize> = None;
        for (pos, &ei) in tx.iter().enumerate() {
            let (s, e) = g.exons[ei as usize];
            if e == jstart {
                ui = Some(pos);
            }
            if s == je1 {
                di = Some(pos);
            }
        }
        let (ui, di) = match (ui, di) {
            (Some(a), Some(b)) => (a, b),
            _ => continue,
        };
        if di == ui + 1 {
            return Located::Known;
        }
        if di > ui + 1 {
            connected = true;
            let u = tx[ui];
            let d = tx[di];
            triads.push((u, u, d));
            if ui > 0 {
                triads.push((tx[ui - 1], u, d));
            }
            if di + 1 < tx.len() {
                triads.push((u, d, tx[di + 1]));
            }
        }
    }
    if connected {
        return Located::Connected(triads);
    }
    let mut la: Option<u32> = None;
    let mut ra: Option<u32> = None;
    for (i, &(s, e)) in g.exons.iter().enumerate() {
        if e == jstart {
            la = Some(i as u32);
        } else if s == je1 {
            ra = Some(i as u32);
        }
    }
    match (la, ra) {
        (Some(l), Some(r)) => Located::Connected(vec![(l, l, r)]),
        _ => Located::No,
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct JKey {
    pub chrom: u32,
    /// required gene strand: b'+', b'-', or b'.' for "any"
    pub strand: u8,
    pub js: i64,
    pub je: i64,
}

/// The junctions of the discovery, as a spec of the junction round: the read policy of the run, every read whatever its anchors,
/// every intron length, the strand of the library. [R-G-3]
pub fn discovery_spec(p: &super::EvParams) -> (ReadPolicy, crate::jmat::JFilter) {
    use crate::jmat::{JFilter, StrandMode};
    (p.policy(), JFilter { anchor: 0, anchor_max: false, internal_free: false, min_intron: 1, max_intron: i64::MAX, strand: StrandMode::Library })
}

/// The distinct junctions of the discovery matrix (`discovery_spec`) with their reads summed over the samples, sorted by (chromosome,
/// js, je, strand): the chromosome names, the junctions, their reads.
pub fn jmat__junction_reads(m: &crate::jmat::JuncMatrix) -> (Vec<String>, Vec<JKey>, Vec<u64>) {
    let mut v: Vec<(JKey, u64)> = (0..m.juncs.len()).map(|i| {
        let j = &m.juncs[i];
        (JKey { chrom: j.chrom, strand: j.strand, js: j.js, je: j.je }, m.total_all(i))
    }).collect();
    v.par_sort_unstable_by(|a, b| (a.0.chrom, a.0.js, a.0.je, a.0.strand).cmp(&(b.0.chrom, b.0.js, b.0.je, b.0.strand)));
    let (juncs, reads) = v.into_iter().unzip();
    (m.chroms.clone(), juncs, reads)
}

/// Relate every junction to the genes that contain it and add the resulting edges to the
/// gene graphs. Also fills `GeneModel::known`.
pub fn discover(models: &mut [GeneModel], chroms: &[String], juncs: &[JKey]) {
    let mut gidx = BucketIndex::new();
    for (gi, m) in models.iter().enumerate() {
        let (s, e) = m.gene.span();
        gidx.insert(&m.gene.chrom, s, e, gi as u32);
    }
    let cid_of: Vec<Option<u32>> = chroms.iter().map(|c| gidx.chrom_id_of(c)).collect();
    let results: Vec<(u32, i64, i64, Located)> = {
        let ms: &[GeneModel] = models;
        juncs
            .par()
            .flat_map(|jk| {
                let mut out: Vec<(u32, i64, i64, Located)> = Vec::new();
                if let Some(cid) = cid_of[jk.chrom as usize] {
                    for &gi in gidx.query(cid, jk.js) {
                        let m = &ms[gi as usize];
                        let (s, e) = m.gene.span();
                        // junction strictly inside the gene span (rMATS: js > start, je < end)
                        if jk.js <= s || jk.je >= e {
                            continue;
                        }
                        if jk.strand != b'.' && m.gene.strand != jk.strand {
                            continue;
                        }
                        let loc = locate_novel(&m.gene, jk.js, jk.je);
                        if loc != Located::No {
                            out.push((gi, jk.js, jk.je, loc));
                        }
                    }
                }
                out.into_iter()
            })
            .collect()
    };
    for (gi, js, je, loc) in results {
        let m = &mut models[gi as usize];
        m.known.insert((js, je));
        if let Located::Connected(tri) = loc {
            for (l, mi, r) in tri {
                m.edge_bam.insert((mi, r));
                if l != mi {
                    m.tri_bam.insert((l, mi, r));
                }
            }
        }
    }
    models.par_mut().for_each(|m| m.rebuild_adj());
}
