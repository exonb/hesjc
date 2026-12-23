//! Stage cache. A stage result is identified by a fingerprint built from the stage name,
//! its format version, its parameters and the fingerprints of its inputs. When a file with
//! the same fingerprint exists it is loaded, otherwise the stage function runs and its
//! result is stored. Stage functions stay pure `input -> output` functions; caching is
//! decided only by the caller.
use crate::util::codec;
use anyhow::Result;
use he_rec::{Bin, FromBin};
use std::collections::HashSet;
use std::path::{Path, PathBuf};

/// Stable 64-bit FNV-1a hash (independent of the Rust version, unlike `DefaultHasher`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp(pub u64);

impl Default for Fp {
    fn default() -> Self {
        Fp(0xcbf29ce484222325)
    }
}

impl Fp {
    pub fn new(tag: &str) -> Fp {
        Fp::default().str(tag)
    }
    pub fn bytes(mut self, b: &[u8]) -> Fp {
        for &x in b {
            self.0 ^= x as u64;
            self.0 = self.0.wrapping_mul(0x100000001b3);
        }
        // separator so that ("ab","c") != ("a","bc")
        self.0 ^= 0xff;
        self.0 = self.0.wrapping_mul(0x100000001b3);
        self
    }
    pub fn str(self, s: &str) -> Fp {
        self.bytes(s.as_bytes())
    }
    pub fn u64(self, v: u64) -> Fp {
        self.bytes(&v.to_le_bytes())
    }
    pub fn fp(self, o: Fp) -> Fp {
        self.u64(o.0)
    }
    /// Parameters are hashed through their `Debug` text (all parameter structs derive it).
    pub fn dbg<T: std::fmt::Debug>(self, v: &T) -> Fp {
        self.str(&format!("{:?}", v))
    }
    /// Path + size + modification time of a file (cheap identity of big inputs).
    pub fn file(self, p: &Path) -> Fp {
        let (size, mt) = size_mtime(p);
        self.str(&p.to_string_lossy()).u64(size).u64(mt)
    }
    /// File name + size + modification time: the same file reached through different mount points (a share seen from two
    /// machines) has one identity.
    pub fn file_portable(self, p: &Path) -> Fp {
        let (size, mt) = size_mtime(p);
        self.str(&p.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default()).u64(size).u64(mt)
    }
    /// Size + the first and last megabyte of a file: the identity of its content, whatever its path or modification time
    /// (a BAM copied with `cp`, or seen from another machine, stays the same file).
    pub fn file_content(self, p: &Path) -> Fp {
        use std::io::{Read, Seek, SeekFrom};
        const PART: u64 = 1 << 20;
        let read = || -> std::io::Result<(u64, Vec<u8>, Vec<u8>)> {
            let mut f = std::fs::File::open(p)?;
            let size = f.metadata()?.len();
            let mut head = vec![0u8; PART.min(size) as usize];
            f.read_exact(&mut head)?;
            let n = PART.min(size);
            f.seek(SeekFrom::Start(size - n))?;
            let mut tail = vec![0u8; n as usize];
            f.read_exact(&mut tail)?;
            Ok((size, head, tail))
        };
        match read() {
            Ok((size, head, tail)) => self.str("content").u64(size).bytes(&head).bytes(&tail),
            Err(_) => self.file_portable(p),
        }
    }
    pub fn hex(&self) -> String {
        format!("{:016x}", self.0)
    }
}

fn size_mtime(p: &Path) -> (u64, u64) {
    let m = std::fs::metadata(p).ok();
    let size = m.as_ref().map(|m| m.len()).unwrap_or(0);
    let mt = m
        .and_then(|m| m.modified().ok())
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map(|d| d.as_secs())
        .unwrap_or(0);
    (size, mt)
}

#[derive(Clone, Debug, Default)]
pub struct Cache {
    /// None -> caching disabled (everything computed in memory)
    pub dir: Option<PathBuf>,
    /// stage names that must be recomputed ("all" = every stage)
    pub force: HashSet<String>,
}

/// the third-last byte is the body layout: 2 = he_rec (1, bincode 1, is no longer read)
pub const MAGIC: &[u8; 8] = b"RSASC\0\x02\0";

impl Cache {
    pub fn new(dir: Option<PathBuf>) -> Cache {
        Cache { dir, force: HashSet::new() }
    }
    pub fn forced(&self, stage: &str) -> bool {
        self.force.contains("all") || self.force.contains(stage)
    }
    pub fn path(&self, stage: &str, fp: Fp) -> Option<PathBuf> {
        self.dir.as_ref().map(|d| d.join(stage).join(format!("{}.bin", fp.hex())))
    }
    /// The cached value of `stage` for `fp` (None: not cached, forced, unreadable or caching off).
    pub fn get<T: FromBin>(&self, stage: &str, fp: Fp) -> Option<T> {
        let path = self.path(stage, fp)?;
        if self.forced(stage) || !path.exists() {
            return None;
        }
        match codec::load::<T>(&path, MAGIC) {
            Ok((stored, v)) if stored == fp.0 => {
                eprintln!("  [cache] {} hit {}", stage, fp.hex());
                Some(v)
            }
            _ => None,
        }
    }
    /// Store `v` as the value of `stage` for `fp` (nothing with caching off).
    pub fn put<T: Bin + ?Sized>(&self, stage: &str, fp: Fp, v: &T) -> Result<()> {
        match self.path(stage, fp) {
            Some(path) => codec::save(&path, MAGIC, fp.0, v),
            None => Ok(()),
        }
    }
    /// Return the cached value of `stage` for `fp`, or compute it with `f` and store it.
    pub fn get_or<T, F>(&self, stage: &str, fp: Fp, f: F) -> Result<T>
    where
        T: Bin + FromBin,
        F: FnOnce() -> Result<T>,
    {
        let path = match self.path(stage, fp) {
            Some(p) => p,
            None => return f(),
        };
        if !self.forced(stage) && path.exists() {
            match codec::load::<T>(&path, MAGIC) {
                Ok((stored, v)) if stored == fp.0 => {
                    eprintln!("  [cache] {} hit {}", stage, fp.hex());
                    return Ok(v);
                }
                _ => eprintln!("  [cache] {} unreadable, recomputing", stage),
            }
        }
        let v = f()?;
        codec::save(&path, MAGIC, fp.0, &v)?;
        Ok(v)
    }
}
