//! Counting the pattern tables of the loci over the samples (`sjcs__loci`, `sjcs__loci_fixed`), with the strand weights of an
//! unstranded library.
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{ExKey, SpKey};
use crate::indexer::sjc::{ReadPolicy, Sjc};
use crate::indexer::sjc::{sweep_in, Read, Reader, RefRegions, Sink};
use crate::jmat::{chrom_table, sweep_on, Chroms, JuncSink, JuncTable, Offsets};
use he_hash::{AHashMap, AHashSet};
use std::sync::Mutex;
use super::{build::*, types::*};

/// The (locus, feature) hits of one observation, grouped into per-locus patterns and added to `acc` (`hits` cleared; `key`: a buffer,
/// a pattern's key is copied only when it is new).
pub(crate) fn add_hits(acc: &mut Acc, hits: &mut Vec<(u32, u32)>, key: &mut (u32, Vec<u32>, bool), merged: bool, cnt: f32, mid: f64) {
    hits.sort_unstable();
    hits.dedup();
    for run in hits.chunk_by(|a, b| a.0 == b.0) {
        key.0 = run[0].0;
        key.1.clear();
        key.1.extend(run.iter().map(|x| x.1));
        key.2 = merged;
        let e = match acc.get_mut(&*key) {
            Some(e) => e,
            None => acc.entry(key.clone()).or_insert((0.0, 0.0)),
        };
        e.0 += cnt;
        e.1 += cnt as f64 * mid;
    }
    hits.clear();
}

/// Stage: samples -> the loci of their junctions and every locus's pattern table.
/// The expected unspliced coverage of every gene of the annotation in one sample, for sharing a fragment of an unstranded library
/// between the strands: (exonic density, pre-mRNA density) = unspliced fragments wholly inside the gene's exon union / inside its span
/// but on none of its exons, over the lengths of the two; only fragments on one gene (unambiguous) count. One step of the EM of the
/// gene counts (`genecount::em`) from an even start, with the pre-mRNA as a form of its own.
/// `only`: the blocks over these regions alone (`count_loci` with `only_regions`): the densities of the genes in them are whole
pub(crate) fn gene_density(s: &Sjc, map: &[u32], db: &JcDb, db_cid: &[Option<u32>], unions: &[Vec<(i64, i64)>], policy: &ReadPolicy, only: Option<&crate::indexer::sjc::RefRegions>) -> Vec<(f32, f32)> {
    let ng = db.genes.len();
    let parts = he_par::width();
    let f = |acc: &mut AHashMap<u32, (f64, f64)>, k: &ExKey, c: u32, _req: Option<u8>| {
        let Some(cid) = db_cid[map[k.ref_id as usize] as usize] else { return };
        let (s0, e0) = (k.start0 as i64, k.end0());
        let Some(g) = scratch(|x| {
            db.genes_overlapping_into(cid, s0, e0, &mut x.genes);
            match x.genes[..] {
                [g] => Some(g),
                _ => None,
            }
        }) else {
            return;
        };
        let u = &unions[g as usize];
        let i = u.partition_point(|x| x.1 <= s0);
        let e = acc.entry(g).or_insert((0.0, 0.0));
        if i < u.len() && u[i].0 <= s0 && e0 <= u[i].1 {
            e.0 += c as f64;
        } else if i >= u.len() || u[i].0 >= e0 {
            e.1 += c as f64;
        }
    };
    let per: Vec<AHashMap<u32, (f64, f64)>> = match only {
        Some(reg) => policy.par_fold_exon_in(s, reg, parts, AHashMap::new, f),
        None => policy.par_fold_exon(s, parts, AHashMap::new, f),
    };
    let mut tot = vec![(0.0f64, 0.0f64); ng];
    for m in per {
        for (g, v) in m {
            tot[g as usize].0 += v.0;
            tot[g as usize].1 += v.1;
        }
    }
    tot.iter()
        .enumerate()
        .map(|(g, &(ex, intr))| {
            let le: i64 = unions[g].iter().map(|x| x.1 - x.0).sum();
            let (gs, ge) = db.genes[g].span();
            let li = (ge - gs - le).max(0);
            ((if le > 0 { ex / le as f64 } else { 0.0 }) as f32, (if li > 0 { intr / li as f64 } else { 0.0 }) as f32)
        })
        .collect()
}

/// The share of each candidate strand in an unspliced fragment [s0, e0) of an unstranded library: the expected coverage there of the
/// strand's genes (exonic density where the fragment lies in a gene's exons, its pre-mRNA density where it lies in an intron, the larger
/// over the strand's genes), normalised; an even share where no gene of any strand covers it. Into `d` (`gs`: a buffer).
#[allow(clippy::too_many_arguments)]
pub(crate) fn strand_weights(cand: &[u8], db: &JcDb, cid: u32, unions: &[Vec<(i64, i64)>], dens: &[(f32, f32)], s0: i64, e0: i64, gs: &mut Vec<u32>, d: &mut Vec<f32>) {
    db.genes_overlapping_into(cid, s0, e0, gs);
    d.clear();
    d.extend(cand.iter().map(|&st| {
        gs.iter()
            .filter(|&&g| db.genes[g as usize].strand == st)
            .map(|&g| {
                let u = &unions[g as usize];
                let i = u.partition_point(|x| x.1 <= s0);
                let on_exon = i < u.len() && u[i].0 < e0;
                if on_exon { dens[g as usize].0 } else { dens[g as usize].1 }
            })
                .fold(0.0f32, f32::max)
    }));
    let t: f32 = d.iter().sum();
    if t > 0.0 {
        d.iter_mut().for_each(|x| *x /= t);
    } else {
        d.fill(1.0 / cand.len().max(1) as f32);
    }
}

/// `db` (the annotation) and `genome` (a fasta with its .fai) are optional levels of the junction admission (`filter`): without them
/// the reads alone decide.
pub fn sjcs__loci(sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>, genome: Option<&crate::indexer::jcdb::fasta::Fasta>) -> LocusSet {
    table__loci(&sjcs__table(sjcs, p, db), sjcs, p, db, genome)
}

/// The junction evidence of the samples under the loci's read policy and filter (`LocusParams`), with the read offsets the admission
/// needs: one sweep. A sweep of other readers builds it with `JuncSink::with_offsets(p.policy, p.filter(), .., offsets(p))`.
pub fn sjcs__table(sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>) -> JuncTable {
    let c = Chroms::of(sjcs, db);
    let r = Reader::new(JuncSink::with_offsets(p.policy.clone(), p.filter(), db, &c, sjcs.len(), offsets(p)));
    sweep_on(sjcs, &c, &[&r as &dyn Read]);
    r.into_inner().table(&c, sjcs)
}

/// The read offsets the admission of `p` reads.
pub fn offsets(p: &LocusParams) -> Offsets {
    if p.admit.one.is_some() { Offsets::PerSample } else { Offsets::Pooled }
}

/// Stage: the junction evidence of the samples (`sjcs__table` or a junction sink of a sweep, `offsets(p)`) -> loci: the admission, the
/// loci of the admitted junctions and their pattern tables.
pub fn table__loci(t: &JuncTable, sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>, genome: Option<&crate::indexer::jcdb::fasta::Fasta>) -> LocusSet {
    let (chroms, _, maps) = chrom_table(sjcs);
    let db_cid: Vec<Option<u32>> = chroms.iter().map(|c| db.and_then(|d| d.chrom_id(c))).collect();
    let (keep, admitted, flip) = admit(t, &db_cid, db, genome, p);
    let jm = &t.m;
    let juncs: Vec<(u32, u8, i64, i64)> = jm.juncs.iter().zip(&keep).filter(|(_, &k)| k).map(|(j, _)| (j.chrom, j.strand, j.js, j.je)).collect();
    let rejected: AHashSet<(u32, u8, i64, i64)> = jm.juncs.iter().zip(&keep).filter(|(_, &k)| !k).map(|(j, _)| (j.chrom, j.strand, j.js, j.je)).collect();
    let loci = juncs__loci(&juncs);
    let (loci, dens) = count_loci(sjcs, &maps, &db_cid, loci, &flip, p, db, false);
    LocusSet { chroms, samples: sjcs.iter().map(|s| s.sample.clone()).collect(), loci, admitted, rejected, flip, dens }
}

/// `sjcs__loci` on a frozen junction set (`Catalog`): no admission; the catalog's junctions on the chromosomes of these files make the
/// loci, its flips stand for the admission's. Read policy, anchor and strand rules from `p` (the library of these files).
pub fn sjcs__loci_fixed(sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>, cat: &Catalog) -> LocusSet {
    sjcs__loci_fixed_in(sjcs, p, db, cat, false)
}

/// `sjcs__loci_fixed`, with `only_regions` reading only the blocks of each file that overlap the loci (by the block spans of the
/// file's index): the same counts for a catalog of a few regions without decoding every read of the files. With
/// an unstranded library the regions also hold the whole span of every annotated gene over a locus (the strand weights of an
/// unspliced fragment read their genes' densities).
pub fn sjcs__loci_fixed_in(sjcs: &[&Sjc], p: &LocusParams, db: Option<&JcDb>, cat: &Catalog, only_regions: bool) -> LocusSet {
    let (chroms, _, maps) = chrom_table(sjcs);
    let id: AHashMap<&str, u32> = chroms.iter().enumerate().map(|(i, c)| (c.as_str(), i as u32)).collect();
    let db_cid: Vec<Option<u32>> = chroms.iter().map(|c| db.and_then(|d| d.chrom_id(c))).collect();
    let on = |v: &[(String, u8, i64, i64)]| -> Vec<(u32, u8, i64, i64)> { v.iter().filter_map(|(c, st, a, b)| id.get(c.as_str()).map(|&ci| (ci, *st, *a, *b))).collect() };
    let juncs = on(&cat.juncs);
    let flip: AHashSet<(u32, u8, i64, i64)> = on(&cat.flip).into_iter().collect();
    let admitted = Admitted { level: "catalog", junctions: cat.juncs.len(), kept: juncs.len(), ..Default::default() };
    let loci = juncs__loci(&juncs);
    let (loci, dens) = count_loci(sjcs, &maps, &db_cid, loci, &flip, p, db, only_regions);
    LocusSet { chroms, samples: sjcs.iter().map(|s| s.sample.clone()).collect(), loci, admitted, rejected: AHashSet::default(), flip, dens }
}

/// The patterns of every locus with their reads in every sample (`maps`: each file's references -> chromosome index); the samples'
/// gene densities they were counted with (unstranded, the whole annotation: not `only_regions`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn count_loci(sjcs: &[&Sjc], maps: &[Vec<u32>], db_cid: &[Option<u32>], mut loci: Vec<Locus>, flip: &AHashSet<(u32, u8, i64, i64)>, p: &LocusParams, db: Option<&JcDb>, only_regions: bool) -> (Vec<Locus>, Option<Vec<Vec<(f32, f32)>>>) {
    // unstranded libraries: the exon unions of the annotation's genes (`gene_density`, `strand_weights`)
    let stranded_lib = !matches!(p.policy.lib, crate::indexer::sjc::LibType::Unstranded);
    // (with `only_regions` only the genes over the loci: the others are never read, and a few regions must not cost the whole annotation)
    let near: Option<AHashSet<u32>> = (only_regions && !stranded_lib).then(|| {
        let mut v = AHashSet::default();
        if let Some(db) = db {
            for l in &loci {
                let lo = l.juncs.iter().map(|x| x.0).chain(l.sites.iter().copied()).min().unwrap_or(0) - 1;
                let hi = l.juncs.iter().map(|x| x.1).chain(l.sites.iter().copied()).max().unwrap_or(0) + 1;
                if let Some(c) = db_cid.get(l.chrom as usize).copied().flatten() {
                    v.extend(db.genes_overlapping(c, lo, hi));
                }
            }
        }
        v
    });
    let unions: Option<Vec<Vec<(i64, i64)>>> = (!stranded_lib)
        .then(|| db.map(|db| {
            let ix: Vec<usize> = (0..db.genes.len()).collect();
            he_par::map(&ix, |&i| if near.as_ref().is_none_or(|n| n.contains(&(i as u32))) { crate::genecount::simple::union_exons(&db.genes[i].exons) } else { Vec::new() })
        }))
        .flatten();
    // the regions read (`only_regions`): every locus (its junctions and sites, one base around), with an unstranded library also the
    // genes over them; per chromosome index of the loci
    let chrom_regions: Option<Vec<(u32, i64, i64)>> = only_regions.then(|| {
        let mut v: Vec<(u32, i64, i64)> = Vec::new();
        for l in &loci {
            let lo = l.juncs.iter().map(|x| x.0).chain(l.sites.iter().copied()).min().unwrap_or(0) - 1;
            let hi = l.juncs.iter().map(|x| x.1).chain(l.sites.iter().copied()).max().unwrap_or(0) + 1;
            v.push((l.chrom, lo, hi));
            if !stranded_lib {
                if let Some(cid) = db.and_then(|d| db_cid.get(l.chrom as usize).copied().flatten().map(|c| (d, c))) {
                    for g in cid.0.genes_overlapping(cid.1, lo, hi) {
                        let (gs, ge) = cid.0.genes[g as usize].span();
                        v.push((l.chrom, gs - 1, ge + 1));
                    }
                }
            }
        }
        v
    });
    let only: Option<Vec<RefRegions>> = chrom_regions.as_ref().map(|cr| he_par::map(maps, |map| {
        // this file's regions: its references by their chromosome index
        let mut by_chrom: AHashMap<u32, Vec<u32>> = AHashMap::new();
        for (r, &c) in map.iter().enumerate() {
            by_chrom.entry(c).or_default().push(r as u32);
        }
        RefRegions::new(map.len(), cr.iter().flat_map(|&(c, a, b)| by_chrom.get(&c).into_iter().flatten().map(move |&r| (r, a, b))))
    }));
    // unstranded: an unspliced fragment over loci of both strands is shared between them by the strands' expected coverage there
    // (`strand_weights`; the densities of each sample's genes, `gene_density`)
    let dens: Option<Vec<Vec<(f32, f32)>>> = db.zip(unions.as_ref()).map(|(db, u)| he_par::map_range(sjcs.len(), |i| gene_density(sjcs[i], &maps[i], db, db_cid, u, &p.policy, only.as_ref().map(|o| &o[i]))));
    let r = Reader::new(LocusSink { ix: Index::new(&loci), n: sjcs.len(), p, db, db_cid, flip, unions, dens, got: Mutex::default() });
    sweep_in(sjcs, maps, db_cid.len(), only.as_deref(), &[&r as &dyn Read]);
    let LocusSink { got, dens, .. } = r.into_inner();
    for (l, ps) in got.into_inner().unwrap_or_else(|e| e.into_inner()) {
        loci[l as usize].patterns = ps;
    }
    // the densities of the whole annotation (not of a region reading), for the counts that follow
    (loci, dens.filter(|_| !only_regions))
}

/// The pattern tables of the loci in a sweep: a locus lies on one chromosome, so the patterns of a chromosome become those of its loci
/// as soon as it is read, and no more than one chromosome of every sample is held
struct LocusSink<'a> {
    ix: Index,
    n: usize,
    p: &'a LocusParams,
    db: Option<&'a JcDb>,
    db_cid: &'a [Option<u32>],
    flip: &'a AHashSet<(u32, u8, i64, i64)>,
    /// unstranded: the exon unions of the annotation's genes, and by sample their densities
    unions: Option<Vec<Vec<(i64, i64)>>>,
    dens: Option<Vec<Vec<(f32, f32)>>>,
    got: Mutex<Vec<(u32, Vec<Pattern>)>>,
}

/// a task's patterns
struct LocusPart {
    s: usize,
    chrom: u32,
    m: Acc,
}

impl Sink for LocusSink<'_> {
    type Part = LocusPart;
    fn policy(&self) -> &ReadPolicy {
        &self.p.policy
    }
    fn exons(&self) -> bool {
        true
    }
    fn part(&self, s: usize, chrom: u32) -> LocusPart {
        LocusPart { s, chrom, m: Acc::new() }
    }
    fn splice(&self, p: &mut LocusPart, k: &SpKey, c: u32, req: Option<u8>) {
        let (ix, a, chrom, acc) = (&self.ix, self.p.anchor, p.chrom, &mut p.m);
        let n = k.j.len();
        // a read of the library strand with a junction whose motif belongs to the other strand is the other strand's read
        // (a strand leak): its junctions and crossed sites are counted there
        let req = match req {
            Some(st) if !self.flip.is_empty() && k.j.iter().any(|&(js, je)| self.flip.contains(&(chrom, st, js as i64, je as i64))) => Some(if st == b'+' { b'-' } else { b'+' }),
            r => r,
        };
        scratch(|x| {
            let Scratch { hits, strands, key, .. } = x;
            strands.clear();
            for (i, &(js, je)) in k.j.iter().enumerate() {
                let (js, je) = (js as i64, je as i64);
                let (la, ra) = k.anchors(i);
                if je - js < self.p.min_intron || je - js > self.p.max_intron || !anchors_ok(a, i, n, la, ra) {
                    continue;
                }
                let st = junc_strand(req, k.xs, self.p.strand, || self.db_cid[chrom as usize].and_then(|cid| self.db.unwrap().annotated_strand(cid, js, je)));
                if let Some(&(l, fi)) = ix.junc.get(&(chrom, st, js, je)) {
                    hits.push((l, fi));
                    if !strands.contains(&st) {
                        strands.push(st);
                    }
                }
            }
            // the crossed sites of every block: the strand of the read, else the strands of its junctions, else every strand
            let one;
            let cand: &[u8] = match req {
                Some(st) => {
                    one = [st];
                    &one
                }
                None if !strands.is_empty() => strands,
                None => ix.strands.get(&chrom).map_or(&[], |v| &v[..]),
            };
            for (s0, e0) in k.block_iter() {
                for &st in cand {
                    ix.crossed(chrom, st, s0, e0, a, hits);
                }
            }
            add_hits(acc, hits, key, k.merged(), c as f32, (k.start0() + k.end0()) as f64 / 2.0);
        });
    }
    fn exon(&self, p: &mut LocusPart, k: &ExKey, c: u32, req: Option<u8>) {
        let (ix, a, chrom, acc) = (&self.ix, self.p.anchor, p.chrom, &mut p.m);
        let (s0, e0) = (k.start0 as i64, k.end0());
        let mid = (s0 + e0) as f64 / 2.0;
        scratch(|x| {
            let Scratch { hits, key, genes, w, .. } = x;
            match req {
                Some(st) => {
                    ix.crossed(chrom, st, s0, e0, a, hits);
                    add_hits(acc, hits, key, k.merged(), c as f32, mid);
                }
                None => {
                    let cand: &[u8] = ix.strands.get(&chrom).map_or(&[], |v| &v[..]);
                    let weighed = match (self.db, self.unions.as_ref(), self.dens.as_ref().map(|d| &d[p.s]), self.db_cid[chrom as usize]) {
                        (Some(db), Some(u), Some(d), Some(cid)) if cand.len() > 1 => {
                            strand_weights(cand, db, cid, u, d, s0, e0, genes, w);
                            true
                        }
                        _ => false,
                    };
                    for (i, &st) in cand.iter().enumerate() {
                        let wt = if weighed { w[i] } else { 1.0 };
                        if wt <= 0.0 {
                            continue;
                        }
                        ix.crossed(chrom, st, s0, e0, a, hits);
                        add_hits(acc, hits, key, k.merged(), c as f32 * wt, mid);
                    }
                }
            }
        });
    }
    fn chrom(&self, _chrom: u32, parts: Vec<Vec<LocusPart>>) {
        // the loci in shards by id, each shard reading the samples in their order and a sample's tasks in theirs
        let shards = he_par::width().max(1) * 4;
        let tasks: Vec<LocusPart> = parts.into_iter().flatten().filter(|p| !p.m.is_empty()).collect();
        // every task's entries by shard, in the map's order (one pass over each map, not one per shard)
        type Ent<'m> = (&'m (u32, Vec<u32>, bool), &'m (f32, f64));
        let by_shard: Vec<Vec<Vec<Ent<'_>>>> = he_par::map_range(tasks.len(), |i| {
            let mut v: Vec<Vec<Ent<'_>>> = vec![Vec::new(); shards];
            tasks[i].m.iter().for_each(|x| v[x.0 .0 as usize % shards].push(x));
            v
        });
        let done: Vec<Vec<(u32, Vec<Pattern>)>> = he_par::map_range(shards, |sh| {
            let mut pats: AHashMap<u32, Vec<Pattern>> = AHashMap::new();
            let mut at: AHashMap<(u32, &[u32], bool), usize> = AHashMap::new();
            for (t, m) in tasks.iter().zip(&by_shard) {
                for &((l, feats, merged), &(v, mid)) in &m[sh] {
                    let ps = pats.entry(*l).or_default();
                    let k = *at.entry((*l, feats.as_slice(), *merged)).or_insert_with(|| {
                        ps.push(Pattern { feats: feats.clone(), merged: *merged, counts: vec![0.0; self.n], mid: 0.0 });
                        ps.len() - 1
                    });
                    ps[k].counts[t.s] += v;
                    ps[k].mid += mid;
                }
            }
            pats.values_mut().for_each(|ps| ps.sort_by(|a, b| a.feats.cmp(&b.feats).then(a.merged.cmp(&b.merged))));
            pats.into_iter().collect()
        });
        drop(by_shard);
        // the maps of a chromosome are many small pieces: freed in parallel
        he_par::global().map_owned(tasks, drop);
        self.got.lock().unwrap_or_else(|e| e.into_inner()).extend(done.into_iter().flatten());
    }
}
