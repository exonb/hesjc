//! Small bucket index: maps (chromosome, position) to the ids of items whose extent
//! covers the bucket containing the position (a superset of the true hits).
use he_hash::AHashMap;

pub const BUCKET_SHIFT: u32 = 12;

#[derive(Default)]
pub struct BucketIndex {
    chrom_ids: AHashMap<String, u32>,
    map: AHashMap<(u32, i64), Vec<u32>>,
}

impl BucketIndex {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn chrom_id(&mut self, chrom: &str) -> u32 {
        if let Some(&i) = self.chrom_ids.get(chrom) {
            return i;
        }
        let i = self.chrom_ids.len() as u32;
        self.chrom_ids.insert(chrom.to_string(), i);
        i
    }

    pub fn chrom_id_of(&self, chrom: &str) -> Option<u32> {
        self.chrom_ids.get(chrom).copied()
    }

    /// Register item `id` as covering [lo, hi] (1-based inclusive) on `chrom`.
    pub fn insert(&mut self, chrom: &str, lo: i64, hi: i64, id: u32) {
        let c = self.chrom_id(chrom);
        let (lo, hi) = if lo <= hi { (lo, hi) } else { (hi, lo) };
        let b0 = lo.max(0) >> BUCKET_SHIFT;
        let b1 = hi.max(0) >> BUCKET_SHIFT;
        for b in b0..=b1 {
            self.map.entry((c, b)).or_default().push(id);
        }
    }

    /// Candidate ids for a point query.
    pub fn query(&self, chrom_id: u32, pos: i64) -> &[u32] {
        match self.map.get(&(chrom_id, pos.max(0) >> BUCKET_SHIFT)) {
            Some(v) => v.as_slice(),
            None => &[],
        }
    }
}
