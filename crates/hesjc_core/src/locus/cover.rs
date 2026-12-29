//! Counting given stretches and points of the genome over the samples (`sjcs__cover`): per stretch the observations with a block on
//! it, per point those crossing it with `anchor` bases on both sides. The read policy, strands and strand weights of an unstranded
//! library are the loci's (`count_loci`), so a stretch's coverage and a site's crossings match the pattern tables.
use super::build::{anchors_ok, junc_strand};
use super::count::{gene_density, strand_weights};
use super::types::{scratch, LocusParams, Scratch};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{LibType, Sjc};
use crate::jmat::chrom_table;
use he_hash::AHashMap;

/// What to count: stretches [s, e) and points, each (chromosome name index, strand, ...). The stretches of one chromosome strand
/// must not overlap.
pub struct Cover<'a> {
    pub chroms: &'a [String],
    pub spans: &'a [(u32, u8, i64, i64)],
    pub points: &'a [(u32, u8, i64)],
}

/// one chromosome strand: stretches (s, e, row) by s, points (pos, row) by pos; rows of points follow the stretches'
#[derive(Default)]
struct Run {
    spans: Vec<(i64, i64, u32)>,
    points: Vec<(i64, u32)>,
}

impl Run {
    fn hit(&self, s0: i64, e0: i64, a: i64, out: &mut Vec<u32>) {
        let k = self.spans.partition_point(|x| x.1 <= s0);
        out.extend(self.spans[k..].iter().take_while(|x| x.0 < e0).map(|x| x.2));
        let k = self.points.partition_point(|x| x.0 < s0 + a);
        out.extend(self.points[k..].iter().take_while(|x| x.0 <= e0 - a).map(|x| x.1));
    }
}

/// Stage: samples -> the observations on every stretch and across every point of `c`, row-major [row × sample]: (stretches, points).
/// `given`: the samples' gene densities of the same libraries (`LocusSet::dens`), else they are made here.
pub fn sjcs__cover(sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>, c: &Cover, given: Option<&[Vec<(f32, f32)>]>) -> (Vec<f32>, Vec<f32>) {
    let (chroms, _, maps) = chrom_table(sjcs);
    let ns = c.spans.len();
    let rows = ns + c.points.len();
    // chromosome of the files' table -> index of `c.chroms`
    let by_name: AHashMap<&str, u32> = c.chroms.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32)).collect();
    let to_c: Vec<Option<u32>> = chroms.iter().map(|n| by_name.get(n.as_str()).copied()).collect();
    let db_cid: Vec<Option<u32>> = chroms.iter().map(|n| db.and_then(|d| d.chrom_id(n))).collect();
    let mut runs: AHashMap<(u32, u8), Run> = AHashMap::new();
    for (i, &(ch, st, s, e)) in c.spans.iter().enumerate() {
        runs.entry((ch, st)).or_default().spans.push((s, e, i as u32));
    }
    for (i, &(ch, st, x)) in c.points.iter().enumerate() {
        runs.entry((ch, st)).or_default().points.push((x, (ns + i) as u32));
    }
    let mut strands: AHashMap<u32, Vec<u8>> = AHashMap::new();
    for (&(ch, st), r) in runs.iter_mut() {
        r.spans.sort_unstable();
        r.points.sort_unstable();
        let v = strands.entry(ch).or_default();
        if !v.contains(&st) {
            v.push(st);
        }
    }
    let a = p.anchor;
    let unstranded = matches!(p.policy.lib, LibType::Unstranded);
    let unions: Option<Vec<Vec<(i64, i64)>>> = (unstranded).then(|| db.map(|db| he_par::map(&db.genes, |g| crate::genecount::simple::union_exons(&g.exons)))).flatten();
    let parts = he_par::width();
    let put = |acc: &mut Pages, hits: &mut Vec<u32>, w: f32| {
        hits.sort_unstable();
        hits.dedup();
        hits.iter().for_each(|&r| acc.add(r, w));
        hits.clear();
    };
    // every sample its own column (its folds' pages summed in their order), the samples side by side; then laid out row-major once
    let cols: Vec<Vec<f32>> = he_par::map_range(sjcs.len(), |si| {
        let (s, map) = (sjcs[si], &maps[si]);
        let mut accs: Vec<Pages> = p.policy.par_fold_splice(s, parts, Pages::new, |acc, k, cnt, req| {
            let ch = map[k.ref_id as usize];
            let Some(cc) = to_c[ch as usize] else { return };
            let n = k.j.len();
            scratch(|x| {
                let Scratch { rows: hits, strands: cand, .. } = x;
                cand.clear();
                for (i, &(js, je)) in k.j.iter().enumerate() {
                    let (js, je) = (js as i64, je as i64);
                    let (la, ra) = k.anchors(i);
                    if je - js < p.min_intron || je - js > p.max_intron || !anchors_ok(a, i, n, la, ra) {
                        continue;
                    }
                    let st = junc_strand(req, k.xs, p.strand, || db_cid[ch as usize].and_then(|cid| db.unwrap().annotated_strand(cid, js, je)));
                    if !cand.contains(&st) {
                        cand.push(st);
                    }
                }
                if cand.is_empty() {
                    match req {
                        Some(st) => cand.push(st),
                        None => cand.extend_from_slice(strands.get(&cc).map_or(&[], |v| &v[..])),
                    }
                }
                for &st in cand.iter() {
                    if let Some(r) = runs.get(&(cc, st)) {
                        for (s0, e0) in k.block_iter() {
                            r.hit(s0, e0, a, hits);
                        }
                    }
                }
                put(acc, hits, cnt as f32);
            });
        });
        // the loci's when they were counted on these samples, else made here
        let dens = match given.map(|d| &d[si]) {
            Some(d) => Some(d.clone()),
            None => db.zip(unions.as_ref()).map(|(db, u)| gene_density(s, map, db, &db_cid, u, &p.policy, None)),
        };
        accs.extend(p.policy.par_fold_exon(s, parts, Pages::new, |acc, k, cnt, req| {
            let ch = map[k.ref_id as usize];
            let Some(cc) = to_c[ch as usize] else { return };
            let (s0, e0) = (k.start0 as i64, k.end0());
            let one;
            let cand: &[u8] = match req {
                Some(st) => {
                    one = [st];
                    &one
                }
                None => strands.get(&cc).map_or(&[], |v| &v[..]),
            };
            scratch(|x| {
                let Scratch { rows: hits, genes, w, .. } = x;
                let weighed = match (db, unions.as_ref(), dens.as_ref(), db_cid[ch as usize]) {
                    (Some(db), Some(u), Some(d), Some(cid)) if req.is_none() && cand.len() > 1 => {
                        strand_weights(cand, db, cid, u, d, s0, e0, genes, w);
                        true
                    }
                    _ => false,
                };
                for (i, &st) in cand.iter().enumerate() {
                    let wt = if weighed { w[i] } else { 1.0 };
                    if let Some(r) = runs.get(&(cc, st)).filter(|_| wt > 0.0) {
                        r.hit(s0, e0, a, hits);
                        put(acc, hits, cnt as f32 * wt);
                    }
                }
            });
        }));
        let mut col = vec![0f32; rows];
        for acc in accs {
            for (pg, d) in acc.pages {
                let r0 = (pg as usize) << PAGE_BITS;
                col[r0..(r0 + PAGE).min(rows)].iter_mut().zip(d.iter()).for_each(|(x, y)| *x += y);
            }
        }
        col
    });
    (cols__rows(&cols, 0, ns), cols__rows(&cols, ns, rows))
}

const PAGE_BITS: u32 = 12;
const PAGE: usize = 1 << PAGE_BITS;

/// a fold's rows as dense pages of `PAGE` rows, only those it hits (a fold reads one stretch of the genome: few pages)
struct Pages {
    at: AHashMap<u32, usize>,
    pages: Vec<(u32, Box<[f32]>)>,
    last: (u32, usize),
}

impl Pages {
    fn new() -> Pages {
        Pages { at: AHashMap::new(), pages: Vec::new(), last: (u32::MAX, 0) }
    }
    fn add(&mut self, r: u32, w: f32) {
        let pg = r >> PAGE_BITS;
        if self.last.0 != pg {
            let n = self.pages.len();
            let k = *self.at.entry(pg).or_insert(n);
            if k == n {
                self.pages.push((pg, vec![0f32; PAGE].into_boxed_slice()));
            }
            self.last = (pg, k);
        }
        self.pages[self.last.1].1[r as usize & (PAGE - 1)] += w;
    }
}

/// rows [r0, r1) of the sample columns, row-major [row × sample]
fn cols__rows(cols: &[Vec<f32>], r0: usize, r1: usize) -> Vec<f32> {
    use he_par::prelude::*;
    const CH: usize = 1024;
    let n = cols.len();
    let mut out = vec![0f32; (r1 - r0) * n];
    if n > 0 {
        out.par_chunks_mut(CH * n).enumerate().for_each(|(c, o)| {
            let a = r0 + c * CH;
            for (si, col) in cols.iter().enumerate() {
                for (k, &x) in col[a..a + o.len() / n].iter().enumerate() {
                    o[k * n + si] = x;
                }
            }
        });
    }
    out
}
