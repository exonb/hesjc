//! LeafCutter intron clustering, deterministic, over all samples.
use super::EvParams;
use crate::jmat::JuncMatrix;

#[derive(Clone, Debug, he_rec::Bin)]
pub struct Cluster {
    /// N of the leafcutter name `chr:clu_N_strand` (clusters numbered in genomic order from 1; the name is built when written)
    pub num: u32,
    /// chromosome, strand and the span of its introns
    pub at: crate::geom::Region,
    /// indices into the junction matrix, sorted
    pub introns: Vec<usize>,
}

impl Cluster {
    /// `clu_N_strand`
    pub fn label(&self) -> String {
        format!("clu_{}_{}", self.num, self.at.strand.char())
    }
    /// leafcutter style `chr:clu_N_strand` (normalised chromosome name)
    pub fn id(&self) -> String {
        format!("{}:{}", self.at.chr.name(), self.label())
    }
    pub fn strand(&self) -> u8 {
        self.at.strand.byte()
    }
}

impl crate::geom::Located for Cluster {
    fn region(&self) -> crate::geom::Region {
        self.at
    }
}

/// [R-LC-3] Overlap groups of introns sorted by (js, je): leafcutter compares closed intervals
/// [js, je + 1], so an intron joins the group when `js <= max_je + 1`.
pub fn overlap_groups(m: &JuncMatrix, idx: &[usize]) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    let mut end = i64::MIN;
    for &i in idx {
        let j = &m.juncs[i];
        if !cur.is_empty() && j.js > end + 1 {
            out.push(std::mem::take(&mut cur));
            end = i64::MIN;
        }
        cur.push(i);
        end = end.max(j.je);
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

/// [R-LC-5] `refine_linked`: components of introns sharing a splice site, seeded in list order.
pub fn linked(m: &JuncMatrix, idx: &[usize]) -> Vec<Vec<usize>> {
    let mut unassigned: Vec<usize> = idx.to_vec();
    let mut out: Vec<Vec<usize>> = Vec::new();
    while !unassigned.is_empty() {
        let seed = unassigned.remove(0);
        let mut cur = vec![seed];
        let mut sites: Vec<i64> = vec![m.juncs[seed].js, m.juncs[seed].je];
        loop {
            let mut grew = false;
            let mut rest = Vec::with_capacity(unassigned.len());
            for &i in &unassigned {
                let j = &m.juncs[i];
                if sites.contains(&j.js) || sites.contains(&j.je) {
                    cur.push(i);
                    sites.push(j.js);
                    sites.push(j.je);
                    grew = true;
                } else {
                    rest.push(i);
                }
            }
            unassigned = rest;
            if !grew {
                break;
            }
        }
        out.push(cur);
    }
    out
}

/// [R-LC-6] `refine_cluster`: drop introns below the ratio / read cut-offs, re-cluster, repeat.
fn refine(reads: &dyn Fn(usize) -> u64, m: &JuncMatrix, clu: &[usize], p: &EvParams) -> Vec<Vec<usize>> {
    let tot: u64 = clu.iter().map(|&i| reads(i)).sum();
    let keep: Vec<usize> = clu
        .iter()
        .copied()
        .filter(|&i| reads(i) as f64 / tot.max(1) as f64 >= p.min_ratio && reads(i) >= p.min_cluster_reads)
        .collect();
    if keep.is_empty() {
        return vec![];
    }
    let dropped = keep.len() != clu.len();
    let mut sorted = keep.clone();
    sorted.sort_by_key(|&i| (m.juncs[i].js, m.juncs[i].je));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for og in overlap_groups(m, &sorted) {
        groups.extend(linked(m, &og).into_iter().filter(|c| !c.is_empty()));
    }
    if groups.len() == 1 {
        let g = &groups[0];
        if g.len() > 1 {
            return if dropped { refine(reads, m, g, p) } else { vec![g.clone()] };
        }
        return vec![];
    }
    groups.into_iter().filter(|g| g.len() > 1).flat_map(|g| refine(reads, m, &g, p)).collect()
}

/// Stage: junction matrix -> clusters (all samples pooled). [R-LC-1..R-LC-7]
pub fn jmat__clusters(m: &JuncMatrix, p: &EvParams) -> Vec<Cluster> {
    let reads = |i: usize| m.total_all(i);
    let mut out: Vec<Cluster> = Vec::new();
    let n = m.juncs.len();
    let mut i = 0;
    while i < n {
        let (c, s) = (m.juncs[i].chrom, m.juncs[i].strand);
        let mut j = i;
        while j < n && m.juncs[j].chrom == c && m.juncs[j].strand == s {
            j += 1;
        }
        // [R-LC-1, R-LC-2]
        if s != b'?' {
            let usable: Vec<usize> = (i..j).filter(|&x| m.juncs[x].je - m.juncs[x].js <= p.max_intron && reads(x) >= 3).collect();
            for og in overlap_groups(m, &usable) {
                let tot: u64 = og.iter().map(|&x| reads(x)).sum();
                // [R-LC-3, R-LC-4]
                if og.len() < 2 || tot < p.min_cluster_reads {
                    continue;
                }
                for comp in linked(m, &og) {
                    for mut keep in refine(&reads, m, &comp, p) {
                        keep.sort_unstable();
                        let ivs: Vec<(i64, i64)> = keep.iter().map(|&x| (m.juncs[x].js, m.juncs[x].je)).collect();
                        let at = crate::geom::Region::over(crate::geom::Chr::of(&m.chroms[c as usize]), crate::geom::Strand::of(s), &ivs);
                        out.push(Cluster { num: 0, at, introns: keep });
                    }
                }
            }
        }
        i = j;
    }
    // [R-LC-7] ids in genomic order
    out.sort_by_key(|c| (c.at.chr, c.at.s, c.at.e, c.at.strand));
    for (k, c) in out.iter_mut().enumerate() {
        c.num = k as u32 + 1;
    }
    out
}
