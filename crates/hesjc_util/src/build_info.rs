//! Build number and cache-format compatibility.
//!
//! Each program linking this library counts its builds (`<cli crate>/BUILD_NO`) and hands the number to the library with
//! [`set_build`]; `--version` prints it. Cache files (`.sjc`, `.jcdb`) record the build that wrote them and the oldest build that can read them:
//!
//! * `*_MIN_BUILD`: files written by an older build are rejected (the BAM is rescanned, the GTF reindexed). Raise it to the current build number
//!   (`hesjc --version`) whenever the structure of the file changes in a way an old file cannot be parsed correctly any more.
//! * `*_FORMAT_BUILD`: the build that introduced the current structure; every new file stores it as the oldest build able to read it, so a program
//!   older than that refuses the file instead of misreading it. Set it to the current build number together with `*_MIN_BUILD`.
//!
//! A file without these fields (written before build numbers existed) counts as build 0. A library user that never calls `set_build` has build 0,
//! for which the reader check is skipped.
use anyhow::{bail, Result};
use std::sync::atomic::{AtomicU32, Ordering};

static BUILD: AtomicU32 = AtomicU32::new(0);

/// Build number of the running program (0 when unknown).
pub fn build() -> u32 {
    BUILD.load(Ordering::Relaxed)
}

/// The build of the running program, at least [`LIB_BUILD`]: each program counts its own builds, and every
/// one of them reads the formats of the hesjc_core it links.
pub fn set_build(n: u32) {
    BUILD.store(if n == 0 { 0 } else { n.max(LIB_BUILD) }, Ordering::Relaxed);
}

/// Floor of the build of a program linking this library: at least every `*_FORMAT_BUILD` of the formats it writes. Raise it
/// together with a format build (the count started from 1750).
pub const LIB_BUILD: u32 = 2108;

/// `.sjc`: oldest writer build whose files are accepted / build of the current structure.
pub const SJC_MIN_BUILD: u32 = 0;
pub const SJC_FORMAT_BUILD: u32 = 700;
/// `.ssjc` (barcode records): older builds cannot read it.
pub const SSJC_FORMAT_BUILD: u32 = 1986;
/// `.ssjc` with allele counts (links with barcodes).
pub const SSJC_ALLELE_BUILD: u32 = 2108;
/// `.jcdb`: the same.
pub const JCDB_MIN_BUILD: u32 = 0;
pub const JCDB_FORMAT_BUILD: u32 = 1800;

/// Accept a cache file written by build `file_build` that asks for a reader of at least build `min_reader`.
pub fn check(kind: &str, file_build: u32, min_reader: u32, min_build: u32) -> Result<()> {
    if file_build < min_build {
        bail!("{} file written by build {} (this program needs build {} or newer; rescan/rebuild)", kind, file_build, min_build);
    }
    let cur = build();
    if cur != 0 && min_reader > cur {
        bail!("{} file needs a reader of build {} or newer (this is build {}); update the program or rescan", kind, min_reader, cur);
    }
    Ok(())
}

/// Tests that set the build, or compare bytes written with it, hold this (the build is global to the process).
#[doc(hidden)]
pub fn test_lock() -> std::sync::MutexGuard<'static, ()> {
    static L: std::sync::Mutex<()> = std::sync::Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn old_and_new_files() {
        let _g = test_lock();
        set_build(0);
        assert!(check("sjc", 0, 0, 0).is_ok());
        assert!(check("sjc", 650, 0, 700).is_err());
        assert!(check("sjc", 750, 700, 700).is_ok());
        set_build(LIB_BUILD + 10);
        assert!(check("sjc", LIB_BUILD + 50, LIB_BUILD + 20, 0).is_err());
        assert!(check("sjc", 705, 700, 0).is_ok());
        set_build(0);
    }
}
