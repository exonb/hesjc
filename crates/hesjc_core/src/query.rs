//! Many places in many samples at once: depth, reads, reads that skip the place, junctions and allele counts. The unit of work is a
//! block of a table, not a place: the blocks that overlap any place are listed for all samples together and shared out among the
//! threads, each is decoded once however many places it serves. One place costs a few blocks, a whole annotation one pass.
use crate::indexer::sjc::{self, ReadPolicy, Rec, Site, Sjc, Tab};
use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;

/// A place: 0-based half-open
#[derive(Clone, Debug, PartialEq)]
pub struct Locus {
    pub id: String,
    pub chrom: String,
    pub s: i64,
    pub e: i64,
}

/// What one sample shows at one place
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Hit {
    /// aligned bases inside
    pub bases: u64,
    /// fragments with an aligned base inside
    pub reads: u64,
    /// fragments with an intron over the whole place: they skip it
    pub skip: u64,
}

/// One sample's answers
#[derive(Default)]
pub struct Answer {
    /// by place
    pub hits: Vec<Hit>,
    /// (place, intron start, intron end) of the junctions with an end in the place -> fragments
    pub junc: BTreeMap<(u32, u32, u32), u32>,
    /// allele records in the place, in order
    pub sites: Vec<(u32, Site)>,
}

pub(crate) fn bare(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// `chrom:position` or `chrom:start-end`, 1-based inclusive as in samtools; thousands separators are ignored
pub fn parse(t: &str) -> Result<Locus> {
    let num = |x: &str| x.replace(',', "").trim().parse::<i64>().with_context(|| format!("{t}: chrom:position or chrom:start-end"));
    let (c, p) = t.rsplit_once(':').with_context(|| format!("{t}: chrom:position or chrom:start-end"))?;
    let (a, b) = match p.split_once('-') {
        Some((a, b)) => (num(a)?, num(b)?),
        None => (num(p)?, num(p)?),
    };
    if a < 1 || b < a {
        bail!("{t}: positions start at 1 and the end is not before the start");
    }
    Ok(Locus { id: t.to_string(), chrom: c.to_string(), s: a - 1, e: b })
}

/// The places of one chromosome by start, with the largest end up to each: overlaps without a tree
#[derive(Default)]
pub(crate) struct Places {
    pub(crate) at: Vec<(i64, i64, u32)>,
    top: Vec<i64>,
}

impl Places {
    pub(crate) fn index(loci: &[Locus]) -> HashMap<&str, Places> {
        let mut m: HashMap<&str, Places> = HashMap::new();
        loci.iter().enumerate().for_each(|(i, l)| m.entry(bare(&l.chrom)).or_default().at.push((l.s, l.e, i as u32)));
        for p in m.values_mut() {
            p.at.sort_unstable();
            p.top = p.at.iter().scan(i64::MIN, |t, x| { *t = (*t).max(x.1); Some(*t) }).collect();
        }
        m
    }
    /// the places that overlap [a, b)
    pub(crate) fn over(&self, a: i64, b: i64) -> impl Iterator<Item = (i64, i64, u32)> + '_ {
        let k = self.at.partition_point(|x| x.0 < b);
        (0..k).rev().take_while(move |&i| self.top[i] > a).map(|i| self.at[i]).filter(move |x| x.1 > a)
    }
}

#[derive(Default)]
struct Part {
    hits: HashMap<u32, Hit>,
    junc: HashMap<(u32, u32, u32), u32>,
    sites: Vec<(u32, Site)>,
}

/// The blocks of `t` with a place in their span
fn wanted<K: Rec>(t: &Tab<K>, by_ref: &[Option<&Places>]) -> Vec<usize> {
    (0..t.nblocks()).filter(|&b| { let k = &t.blocks()[b]; by_ref[k.ref_id as usize].is_some_and(|p| p.over(k.lo, k.hi + 1).next().is_some()) }).collect()
}

/// Blocks a task decodes: small enough to share out one sample, large enough that merging the parts costs little
const BLOCKS: usize = 16;

/// The answers of every file, in their order; the same for any number of threads. Fragments, unique primary alignments.
pub fn query(files: &[PathBuf], loci: &[Locus]) -> Result<Vec<Answer>> {
    let index = Places::index(loci);
    let sjcs: Vec<Sjc> = he_par::map(files, |f| sjc::open(f).with_context(|| f.display().to_string())).into_iter().collect::<Result<_>>()?;
    let pol = ReadPolicy::coverage();
    let refs: Vec<Vec<Option<&Places>>> = sjcs.iter().map(|s| s.refs.iter().map(|(n, _)| index.get(bare(n))).collect()).collect();
    // (sample, table: 0.. spliced, 100.. unspliced, 200 alleles, blocks)
    let mut tasks: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    for (i, s) in sjcs.iter().enumerate() {
        let mut add = |t: usize, b: Vec<usize>| tasks.extend(b.chunks(BLOCKS).map(|c| (i, t, c.to_vec())));
        pol.splice_tables(s).iter().enumerate().for_each(|(t, x)| add(t, wanted(x, &refs[i])));
        pol.exon_tables(s).iter().enumerate().for_each(|(t, x)| add(100 + t, wanted(x, &refs[i])));
        if let Some((_, x)) = &s.alleles {
            add(200, wanted(x, &refs[i]));
        }
    }
    let parts = he_par::map(&tasks, |(i, t, blocks)| {
        let (s, by_ref) = (&sjcs[*i], &refs[*i]);
        let mut p = Part::default();
        match t {
            0..100 => {
                let mut seen: Vec<u32> = Vec::new();
                for (k, c) in pol.splice_tables(s)[*t].iter_blocks(blocks.iter().copied()) {
                    let Some(at) = by_ref[k.ref_id as usize].filter(|_| pol.splice(&k).is_some()) else { continue };
                    seen.clear();
                    for (a, b) in k.block_iter() {
                        for (x, y, l) in at.over(a, b) {
                            let h = p.hits.entry(l).or_default();
                            h.bases += (b.min(y) - a.max(x)) as u64 * c as u64;
                            if !seen.contains(&l) {
                                seen.push(l);
                                h.reads += c as u64;
                            }
                        }
                    }
                    for &(a, b) in &k.j {
                        // the places touched by either end; those between the ends and off the ends are skipped
                        for (x, y, l) in at.over(a as i64 - 1, b as i64 + 1) {
                            if (x..=y).contains(&(a as i64)) || (x..=y).contains(&(b as i64)) {
                                *p.junc.entry((l, a, b)).or_default() += c;
                            }
                            if a as i64 <= x && y <= b as i64 {
                                p.hits.entry(l).or_default().skip += c as u64;
                            }
                        }
                    }
                }
            }
            100..200 => {
                for (k, c) in pol.exon_tables(s)[*t - 100].iter_blocks(blocks.iter().copied()) {
                    let Some(at) = by_ref[k.ref_id as usize].filter(|_| pol.exon(&k).is_some()) else { continue };
                    let (a, b) = (k.start0 as i64, k.end0());
                    for (x, y, l) in at.over(a, b) {
                        let h = p.hits.entry(l).or_default();
                        h.bases += (b.min(y) - a.max(x)) as u64 * c as u64;
                        h.reads += c as u64;
                    }
                }
            }
            _ => {
                let x = &s.alleles.as_ref().expect("listed above").1;
                for (k, _) in x.iter_blocks(blocks.iter().copied()) {
                    if let Some(at) = by_ref[k.ref_id as usize] {
                        p.sites.extend(at.over(k.pos as i64, k.pos as i64 + 1).map(|q| (q.2, k.clone())));
                    }
                }
            }
        }
        p
    });
    let mut out: Vec<Answer> = sjcs.iter().map(|_| Answer { hits: vec![Hit::default(); loci.len()], ..Default::default() }).collect();
    for ((i, ..), p) in tasks.iter().zip(parts) {
        let o = &mut out[*i];
        for (l, h) in p.hits {
            let x = &mut o.hits[l as usize];
            *x = Hit { bases: x.bases + h.bases, reads: x.reads + h.reads, skip: x.skip + h.skip };
        }
        p.junc.into_iter().for_each(|(k, c)| *o.junc.entry(k).or_default() += c);
        o.sites.extend(p.sites);
    }
    out.iter_mut().for_each(|o| o.sites.sort_by_key(|(l, s)| (*l, s.pos)));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn places() {
        let l = |t| parse(t).unwrap();
        assert_eq!((l("chr1:1,001").s, l("chr1:1,001").e, l("1:5-9").s, l("1:5-9").e), (1000, 1001, 4, 9));
        assert!(parse("1:9-5").is_err() && parse("1:0").is_err() && parse("x").is_err());
        let v = [l("chr1:1-1000"), l("1:50-60"), l("1:100-110"), l("2:55")];
        let ix = Places::index(&v);
        let mut hit: Vec<u32> = ix["1"].over(59, 99).map(|x| x.2).collect();
        hit.sort_unstable();
        assert_eq!(hit, [0, 1]);
        assert_eq!(ix["1"].over(1000, 2000).count(), 0);
    }
}
