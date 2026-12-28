//! Read-only byte store for index files: on Linux the file is read (in parallel) into anonymous
//! memory advised for transparent huge pages, which cuts TLB misses on random access into
//! multi-GB tables; elsewhere, with `set_mmap(true)` (`hesjc align --mmap`) or HESJC_ALIGN_MMAP=1, the file is
//! memory-mapped: concurrent runs then share one copy in the page cache.

use anyhow::{Context, Result};
use he_block::map::Map;
use std::path::Path;

pub enum Store {
    Empty,
    Map(Map),
    #[cfg(target_os = "linux")]
    Anon { ptr: *mut u8, len: usize, map_len: usize, base: *mut u8 },
}

unsafe impl Send for Store {}
unsafe impl Sync for Store {}

static MMAP: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Map index files instead of copying them into private memory (shared between processes).
pub fn set_mmap(on: bool) {
    MMAP.store(on, std::sync::atomic::Ordering::Relaxed);
}

impl Store {
    pub fn open(path: &Path) -> Result<Self> {
        let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        if f.metadata()?.len() == 0 {
            return Ok(Store::Empty);
        }
        #[cfg(target_os = "linux")]
        if !MMAP.load(std::sync::atomic::Ordering::Relaxed) && std::env::var_os("HESJC_ALIGN_MMAP").is_none() {
            return huge::load(&f).with_context(|| format!("loading {}", path.display()));
        }
        Self::map_file(&f, path)
    }
    /// plain read-only mapping
    pub fn map(path: &Path) -> Result<Self> {
        let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Self::map_file(&f, path)
    }
    fn map_file(f: &std::fs::File, path: &Path) -> Result<Self> {
        if f.metadata()?.len() == 0 {
            return Ok(Store::Empty);
        }
        Ok(Store::Map(Map::new(f).with_context(|| format!("mapping {}", path.display()))?))
    }
}

#[cfg(target_os = "linux")]
mod huge {
    use super::Store;
    use anyhow::Result;
    use he_par::prelude::*;
    use std::ffi::c_void;
    use std::os::unix::fs::FileExt;

    // x86_64 / aarch64 Linux values
    const PROT_READ: i32 = 1;
    const PROT_WRITE: i32 = 2;
    const MAP_PRIVATE: i32 = 2;
    const MAP_ANONYMOUS: i32 = 0x20;
    const MADV_HUGEPAGE: i32 = 14;

    unsafe extern "C" {
        fn mmap(addr: *mut c_void, len: usize, prot: i32, flags: i32, fd: i32, off: i64) -> *mut c_void;
        fn munmap(addr: *mut c_void, len: usize) -> i32;
        fn madvise(addr: *mut c_void, len: usize, advice: i32) -> i32;
    }

    pub(super) fn load(f: &std::fs::File) -> Result<Store> {
        const HP: usize = 2 << 20;
        let len = f.metadata()?.len() as usize;
        let map_len = len.div_ceil(HP) * HP + HP;
        // SAFETY: plain anonymous private mapping; unmapped in Drop.
        let base = unsafe { mmap(std::ptr::null_mut(), map_len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0) };
        anyhow::ensure!(base as isize != -1, "mmap of {len} bytes failed: {}", std::io::Error::last_os_error());
        let base = base as *mut u8;
        let ptr = unsafe { base.add((HP - (base as usize % HP)) % HP) };
        unsafe { madvise(ptr as *mut c_void, map_len - (ptr as usize - base as usize), MADV_HUGEPAGE) };
        let store = Store::Anon { ptr, len, map_len, base };
        let chunk = 64 << 20;
        let p = ptr as usize;
        let r: Result<Vec<()>, std::io::Error> = (0..len.div_ceil(chunk))
            .into_par()
            .map(|i| {
                let off = i * chunk;
                // SAFETY: disjoint chunks of the mapping.
                let buf = unsafe { std::slice::from_raw_parts_mut((p as *mut u8).add(off), chunk.min(len - off)) };
                f.read_exact_at(buf, off as u64)
            })
            .collect();
        r?;
        Ok(store)
    }

    pub(super) fn free(base: *mut u8, map_len: usize) {
        unsafe { munmap(base as *mut c_void, map_len) };
    }
}

impl std::ops::Deref for Store {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            Store::Empty => &[],
            Store::Map(m) => m.bytes(),
            #[cfg(target_os = "linux")]
            Store::Anon { ptr, len, .. } => unsafe { std::slice::from_raw_parts(*ptr, *len) },
        }
    }
}

impl Drop for Store {
    fn drop(&mut self) {
        #[cfg(target_os = "linux")]
        if let Store::Anon { base, map_len, .. } = self {
            huge::free(*base, *map_len);
        }
    }
}
