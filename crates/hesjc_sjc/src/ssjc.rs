//! `.ssjc`: a `.sjc` whose records carry a cell / spot barcode.
//!
//! The same file as a `.sjc`, its records' `bc` set, `BcMeta` in the header and the barcodes as one more table (`barcode.rs`). A `Ssjc` is never fed to the bulk pipeline: `select_groups` turns it into ordinary bulk `Sjc` samples (one per
//! cell group = pseudobulk), `cell_counts` gives per-cell totals.
use crate::types::{AlleleSpec, BcMeta, Canon, CellMap, CellSite, Link, Rec, Site, Sjc, Ssjc, Tab, TabBuilder};
use anyhow::{bail, Context, Result};
use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

pub fn ssjc_path(dir: &Path, sample: &str) -> PathBuf {
    dir.join(format!("{}.ssjc", sample))
}

/// Split one table by group (`grp[bc]`, 0 = dropped), summing the barcodes of a group. Records of one pattern are
/// adjacent (bc is the last sort field) and a subsequence of a canonical table stays canonical. Runs of blocks are split apart, in
/// parallel; a pattern whose records go over the end of a run belongs to the run it starts in.
fn split_tab<K: Rec + Canon>(t: &Tab<K>, grp: &[u32], ng: usize) -> Vec<Tab<K>> {
    let mut parts: Vec<Vec<Tab<K>>> = (0..ng).map(|_| Vec::new()).collect();
    for run in he_par::map(&t.block_ranges(64), |&(a, z)| split_run(t, a, z, grp, ng)) {
        parts.iter_mut().zip(run).for_each(|(p, x)| p.push(x));
    }
    parts.into_iter().map(Tab::concat).collect()
}

/// `split_tab` of the patterns that start in blocks `a..z`
fn split_run<K: Rec + Canon>(t: &Tab<K>, a: usize, z: usize, grp: &[u32], ng: usize) -> Vec<Tab<K>> {
    // the pattern the run before ends with: its records at the head of this run are not this run's
    let mut before = a.checked_sub(1).and_then(|b| t.iter_blocks(b..a).last()).map(|x| x.0);
    let mut left: usize = t.blocks()[a..z].iter().map(|b| b.n).sum();
    let mut end: Option<K> = None;
    let mut bs: Vec<TabBuilder<K>> = (0..ng).map(|_| TabBuilder::new()).collect();
    let mut cur: Vec<Option<(K, u32)>> = (0..ng).map(|_| None).collect();
    for (mut k, c) in t.iter_blocks(a..t.nblocks()) {
        if left == 0 {
            if before.is_some() || !end.as_ref().is_some_and(|e| e.same_pattern(&k)) {
                break;
            }
        } else {
            left -= 1;
            if left == 0 {
                end = Some(k.clone());
            }
            if before.as_ref().is_some_and(|b| b.same_pattern(&k)) {
                continue;
            }
            before = None;
        }
        let g = grp.get(*k.bc_mut() as usize).copied().unwrap_or(0) as usize;
        if g == 0 {
            continue;
        }
        *k.bc_mut() = 0;
        let g = g - 1;
        match &mut cur[g] {
            Some((ck, cc)) if ck.canon(&k) == std::cmp::Ordering::Equal => *cc += c,
            slot => {
                if let Some((ck, cc)) = slot.replace((k, c)) {
                    bs[g].push(&ck, cc);
                }
            }
        }
    }
    for (g, c) in cur.into_iter().enumerate() {
        if let Some((ck, cc)) = c {
            bs[g].push(&ck, cc);
        }
    }
    bs.into_iter().map(|b| b.finish()).collect()
}

/// The allele table of every group: the counts of its cells added, the sites with `min_alt` of them not the reference (as a scan of
/// the group's reads alone would keep).
fn split_sites(t: &Tab<CellSite>, grp: &[u32], ng: usize, min_alt: u32) -> Vec<Tab<Site>> {
    let mut bs: Vec<TabBuilder<Site>> = (0..ng).map(|_| TabBuilder::new()).collect();
    let mut sums: Vec<Site> = vec![Site { ref_id: u32::MAX, pos: 0, refb: 0, n: [0; 4] }; ng];
    let keep = |b: &mut TabBuilder<Site>, s: &Site| {
        if s.alt() >= min_alt.max(1) {
            b.push(s, s.depth());
        }
    };
    for (x, _) in t.iter() {
        let g = grp.get(x.bc as usize).copied().unwrap_or(0) as usize;
        if g == 0 {
            continue;
        }
        let s = &mut sums[g - 1];
        if (s.ref_id, s.pos) != (x.site.ref_id, x.site.pos) {
            keep(&mut bs[g - 1], s);
            *s = Site { n: [0; 4], ..x.site };
        }
        (0..4).for_each(|k| s.n[k] += x.site.n[k]);
    }
    bs.into_iter().zip(sums).map(|(mut b, s)| { keep(&mut b, &s); b.finish() }).collect()
}

/// The links at the positions of `sites`.
fn links_at(t: &Tab<Link>, sites: &Tab<Site>) -> Tab<Link> {
    let mut b = TabBuilder::new();
    let mut at = sites.iter().map(|x| (x.0.ref_id, x.0.pos)).peekable();
    for (l, n) in t.iter() {
        while at.next_if(|&s| s < l.lead()).is_some() {}
        if at.peek() == Some(&l.lead()) {
            b.push(&l, n);
        }
    }
    b.finish()
}

impl Ssjc {
    /// The file `s` read from `path` as a `.ssjc` (a bulk `.sjc` is refused)
    pub fn of(s: Sjc, path: &Path) -> Result<Ssjc> {
        if s.bc.is_none() {
            bail!("{} is a bulk .sjc, not a .ssjc", path.display());
        }
        Ok(Ssjc(s))
    }
    pub fn write(&self, path: &Path) -> Result<()> {
        self.0.write(path)
    }
    pub fn meta(&self) -> &BcMeta {
        self.0.bc.as_ref().expect("ssjc without barcode table")
    }
    /// Pseudobulk: one bulk `Sjc` per group. `group_of[i]` is the group (1..=names.len()) of barcode index `i`
    /// (index 0 is unused; 0 = barcode left out). Samples are named `<sample>_<name>`; stats hold the totals.
    pub fn select_groups(&self, group_of: &[u32], names: &[String]) -> Vec<Sjc> {
        let ng = names.len();
        let s = &self.0;
        let ((sp, ex), ((fsp, fex), (fpr, fpx))) = he_par::join(
            || he_par::join(|| split_tab(&s.splice, group_of, ng), || split_tab(&s.exon, group_of, ng)),
            || he_par::join(|| he_par::join(|| split_tab(&s.fsplice, group_of, ng), || split_tab(&s.fexon, group_of, ng)), || he_par::join(|| split_tab(s.fpair(), group_of, ng), || split_tab(&s.fpair_ex, group_of, ng))),
        );
        let (al, lk) = he_par::join(
            || s.alleles.as_ref().zip(s.cell_alleles.as_ref()).map(|((spec, _), t)| (spec, split_sites(t, group_of, ng, spec.min_alt).into_iter())),
            || s.links.as_ref().map(|t| split_tab(t, group_of, ng).into_iter()),
        );
        let (mut al, mut lk) = (al, lk);
        let (mut sp, mut ex, mut fsp, mut fex, mut fpr, mut fpx) = (sp.into_iter(), ex.into_iter(), fsp.into_iter(), fex.into_iter(), fpr.into_iter(), fpx.into_iter());
        names
            .iter()
            .map(|n| {
                let mut o = Sjc {
                    sample: format!("{}_{}", s.sample, n),
                    paired: s.paired,
                    long: s.long,
                    bam_fp: s.bam_fp,
                    opts_fp: s.opts_fp,
                    pair_info: s.pair_info,
                    qual_info: s.qual_info,
                    indel_info: s.indel_info,
                    clip_info: s.clip_info,
                    fpair_info: s.fpair_info,
                    build: s.build,
                    refs: s.refs.clone(),
                    ..Default::default()
                };
                o.set_tabs(sp.next().unwrap(), ex.next().unwrap(), fsp.next().unwrap(), fex.next().unwrap());
                // the bases counted are known of the file, not of a group (0: not known)
                o.alleles = al.as_mut().map(|(spec, t)| (AlleleSpec { bases: 0, mismatches: 0, ..spec.clone() }, t.next().unwrap()));
                o.links = lk.as_mut().map(|t| t.next().unwrap()).zip(o.alleles.as_ref()).map(|(t, a)| links_at(&t, &a.1));
                (o.pairs, o.fpair_ex) = (fpr.next().unwrap().into(), fpx.next().unwrap());
                // the scan statistics are per file, not per group: the group's totals stand in (library-size use)
                o.stats.n_records = o.splice.iter().map(|x| x.1 as u64).sum::<u64>() + o.exon.iter().map(|x| x.1 as u64).sum::<u64>();
                o.stats.n_paired = if o.paired { o.stats.n_records } else { 0 };
                o
            })
            .collect()
    }

    /// Reads (mate-level alignments) per barcode id: from the barcode table, counted from the read tables for a file of before it.
    /// Index 0 (no barcode) is 0.
    pub fn cell_counts(&self) -> Vec<u64> {
        let v = self.meta().barcodes.reads();
        if v.iter().any(|&n| n > 0) {
            v
        } else {
            self.0.count_cells()
        }
    }
}

impl Sjc {
    /// Mate-level alignments per barcode id, from the read tables (index 0: 0).
    pub fn count_cells(&self) -> Vec<u64> {
        let v: Vec<AtomicU64> = (0..=self.bc.as_ref().map_or(0, |m| m.barcodes.len())).map(|_| AtomicU64::new(0)).collect();
        let add = |bc: u32, c: u32| {
            v[bc as usize].fetch_add(c as u64, Ordering::Relaxed);
        };
        self.splice.par_fold(|| (), |_, k, c| add(k.bc, c), |_, _| ());
        self.exon.par_fold(|| (), |_, k, c| add(k.bc, c), |_, _| ());
        v[0].store(0, Ordering::Relaxed);
        v.into_iter().map(AtomicU64::into_inner).collect()
    }
}

impl CellMap {
    pub fn read(path: &Path) -> Result<CellMap> {
        let txt = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
        let mut rows = Vec::new();
        for (i, l) in txt.lines().enumerate() {
            let l = l.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = l.split(|c| c == '\t' || c == ',').map(|x| x.trim().trim_matches('"')).collect();
            if i == 0 && f[0].eq_ignore_ascii_case("barcode") {
                continue;
            }
            match f.len() {
                2 => rows.push((String::new(), f[0].to_string(), f[1].to_string())),
                n if n >= 3 => rows.push((f[1].to_string(), f[0].to_string(), f[2].to_string())),
                _ => bail!("{}:{}: need barcode and cell type columns", path.display(), i + 1),
            }
        }
        Ok(CellMap { rows })
    }

    /// Groups (sorted names) and `group_of` for one sample: rows with another sample name are skipped, a missing
    /// 10x suffix (`-1`) is tolerated on either side. Returns the number of table rows that matched no barcode.
    pub fn groups_for(&self, s: &Ssjc) -> (Vec<String>, Vec<u32>, usize) {
        let idx = s.meta().barcodes.lookup();
        let sample = s.0.sample.as_str();
        fn cut(b: &str) -> Option<(&str, &str)> {
            b.rsplit_once('-').filter(|(_, t)| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit()))
        }
        // the suffixes of the scan's barcodes (one, as a rule), tried on a name that comes without
        let suffixes: BTreeSet<String> = s.meta().barcodes.strings().iter().filter_map(|b| cut(b).map(|x| x.1)).fold(BTreeSet::new(), |mut a, t| {
            if !a.contains(t) {
                a.insert(t.to_string());
            }
            a
        });
        let find = |b: &str| Some(idx.id(b.as_bytes())).filter(|&i| i > 0);
        let mut names: Vec<String> = self.rows.iter().filter(|r| r.0.is_empty() || r.0 == sample).map(|r| r.2.clone()).collect();
        names.sort_unstable();
        names.dedup();
        let gi: HashMap<&str, u32> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32 + 1)).collect();
        let mut group_of = vec![0u32; s.meta().barcodes.len() + 1];
        let mut miss = 0;
        for (smp, b, g) in &self.rows {
            if !smp.is_empty() && smp != sample {
                continue;
            }
            let i = find(b).or_else(|| suffixes.iter().find_map(|t| find(&format!("{b}-{t}")))).or_else(|| cut(b).and_then(|x| find(x.0)));
            match i {
                Some(i) => group_of[i as usize] = gi[g.as_str()],
                None => miss += 1,
            }
        }
        (names, group_of, miss)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Barcodes, ExKey, SpKey};

    #[test]
    fn roundtrip_and_pseudobulk() {
        let mk = |bc: u32, js: u32, c: u32| (SpKey { ref_id: 0, ori: 1, xs: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, l: 50, r: 50, j: vec![(js, js + 100)].into(), bc, ind: None }, c);
        let ex = |bc: u32, c: u32| (ExKey { ref_id: 0, ori: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: 10, alen: 90, bc, net: 0 }, c);
        let mut s = Sjc { sample: "S".into(), refs: vec![("1".into(), 5000)], ..Default::default() };
        s.set_tables(vec![mk(1, 100, 2), mk(2, 100, 3), mk(3, 100, 5), mk(1, 400, 1)], vec![ex(1, 1), ex(2, 4)], vec![], vec![]);
        s.bc = Some(BcMeta { tag: "CB".into(), barcodes: Barcodes::new(&["AAA-1", "CCC-1", "GGG-1"].into_iter().collect()).unwrap(), ..Default::default() });
        let p = std::env::temp_dir().join(format!("hesjc_ssjc_{}.ssjc", std::process::id()));
        Ssjc(s).write(&p).unwrap();
        let t = Ssjc::of(Sjc::read(&p).unwrap(), &p).unwrap();
        let _ = std::fs::remove_file(&p);
        assert_eq!(t.cell_counts(), vec![0, 3 + 1, 3 + 4, 5]);
        let cm = CellMap { rows: vec![("".into(), "AAA".into(), "T".into()), ("".into(), "CCC-1".into(), "T".into()), ("".into(), "GGG-1".into(), "B".into())] };
        let (names, g, miss) = cm.groups_for(&t);
        assert_eq!((names.clone(), miss), (vec!["B".to_string(), "T".to_string()], 0));
        let v = t.select_groups(&g, &names);
        assert_eq!(v[0].sample, "S_B");
        assert_eq!(v[0].splice.iter().map(|x| (x.0.j[0].0, x.1)).collect::<Vec<_>>(), vec![(100, 5)]);
        // T = cells 1 and 2: the pattern at 100 sums to 5, the pattern at 400 is 1; exon 5
        assert_eq!(v[1].splice.iter().map(|x| (x.0.j[0].0, x.1, x.0.bc)).collect::<Vec<_>>(), vec![(100, 5, 0), (400, 1, 0)]);
        assert_eq!(v[1].exon.iter().map(|x| x.1).sum::<u32>(), 5);
    }

    /// patterns whose records go over the ends of blocks, one of them over several whole blocks, against the sums record by record
    #[test]
    fn split_over_block_ends() {
        let nbc = 3 * ExKey::BLOCK as u32;
        let key = |ref_id: u32, start0: u32, bc: u32| ExKey { ref_id, ori: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0, alen: 90, bc, net: 0 };
        let mut v: Vec<(ExKey, u32)> = Vec::new();
        for (r, starts) in [(0, 50_000), (1, 1), (2, 30_000)] {
            for s in 0..starts {
                let cells = if r == 1 { nbc } else { 1 + s % 7 };
                v.extend((1..=cells).map(|bc| (key(r, s, bc), 1 + (s + bc) % 3)));
            }
        }
        let grp: Vec<u32> = (0..=nbc).map(|b| b % 4).collect();
        let got = split_tab(&Tab::from_slice(&v), &grp, 3);
        for (g, t) in got.iter().enumerate() {
            let mut want: Vec<(ExKey, u32)> = Vec::new();
            for (k, c) in v.iter().filter(|x| grp[x.0.bc as usize] as usize == g + 1) {
                match want.last_mut() {
                    Some((l, n)) if (l.ref_id, l.start0) == (k.ref_id, k.start0) => *n += c,
                    _ => want.push((ExKey { bc: 0, ..k.clone() }, *c)),
                }
            }
            assert!(t.iter().eq(want), "group {}", g + 1);
        }
    }
}
