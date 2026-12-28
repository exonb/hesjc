//! Memo of the costly seed windows of a run. A 32-mer of a repeat family has two 16-mers with
//! lists of 10^4-10^5 positions each; intersecting them reads megabytes from the index, and the
//! same 32-mer comes back in thousands of reads. Its hit list (or the fact that it has more than
//! max_hits hits) depends only on the index and max_hits, so it is kept and reused: results do
//! not change, whatever the threads or the order of the reads.

use std::sync::Arc;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// windows whose two lists hold fewer positions are intersected every time
pub const COST_MIN: usize = 8192;
const SHARDS: usize = 64;

#[derive(Clone)]
pub enum Hits {
    /// more than max_hits hits: the window is skipped
    Over,
    List(Arc<[u32]>),
}

pub struct WinMemo {
    shards: Vec<Mutex<he_hash::AHashMap<u64, Hits>>>,
    bytes: AtomicUsize,
    cap: usize,
}

impl WinMemo {
    /// `cap`: bytes of hit lists kept at most (0: off); beyond it windows are computed again
    pub fn new(cap: usize) -> Self {
        WinMemo { shards: (0..SHARDS).map(|_| Mutex::new(Default::default())).collect(), bytes: AtomicUsize::new(0), cap }
    }
    #[inline]
    fn shard(&self, key: u64) -> &Mutex<he_hash::AHashMap<u64, Hits>> {
        // the high bits of a multiplicative mix: neighbouring codes land in different shards
        &self.shards[(key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 58) as usize]
    }
    pub fn get(&self, key: u64) -> Option<Hits> {
        if self.cap == 0 {
            return None;
        }
        self.shard(key).lock().unwrap().get(&key).cloned()
    }
    pub fn put(&self, key: u64, h: Hits) {
        let n = 48 + match &h {
            Hits::Over => 0,
            Hits::List(v) => v.len() * 4,
        };
        if self.cap == 0 || self.bytes.load(Relaxed) + n > self.cap {
            return;
        }
        if self.shard(key).lock().unwrap().insert(key, h).is_none() {
            self.bytes.fetch_add(n, Relaxed);
        }
    }
    /// (entries, bytes)
    pub fn size(&self) -> (usize, usize) {
        (self.shards.iter().map(|s| s.lock().unwrap().len()).sum(), self.bytes.load(Relaxed))
    }
}
