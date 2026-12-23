//! Regions per reference: a scan of a few regions (`ReadPolicy::par_fold_splice_in` / `par_fold_exon_in`) decodes only the
//! blocks whose span (in the block index) overlaps them, instead of every read of the file.

use crate::types::RefRegions;

impl RefRegions {
    /// `n_refs` references; `iv`: (reference, start, end), any order, may overlap
    pub fn new(n_refs: usize, iv: impl IntoIterator<Item = (u32, i64, i64)>) -> RefRegions {
        let mut by: Vec<Vec<(i64, i64)>> = vec![Vec::new(); n_refs];
        for (r, s, e) in iv {
            if (r as usize) < n_refs && e > s {
                by[r as usize].push((s, e));
            }
        }
        for v in by.iter_mut() {
            v.sort_unstable();
            let mut u: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match u.last_mut() {
                    Some(l) if s <= l.1 => l.1 = l.1.max(e),
                    _ => u.push((s, e)),
                }
            }
            *v = u;
        }
        RefRegions { by }
    }
    /// does [s, e) on reference `r` overlap a region
    pub fn hits(&self, r: u32, s: i64, e: i64) -> bool {
        let Some(v) = self.by.get(r as usize) else { return false };
        let i = v.partition_point(|x| x.0 < e);
        i > 0 && v[i - 1].1 > s
    }
    pub fn is_empty(&self) -> bool {
        self.by.iter().all(|v| v.is_empty())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_merge_and_hit() {
        let r = RefRegions::new(2, [(0, 10, 20), (0, 15, 30), (0, 50, 60), (1, 0, 5)]);
        assert!(r.hits(0, 25, 26) && r.hits(0, 0, 11) && r.hits(0, 59, 70) && r.hits(1, 4, 9));
        assert!(!r.hits(0, 30, 50) && !r.hits(0, 0, 10) && !r.hits(1, 5, 9) && !r.hits(2, 0, 9));
    }
}
