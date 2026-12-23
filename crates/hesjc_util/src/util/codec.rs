//! Binary (de)serialisation of cached stage results: magic + fingerprint header, he_rec binary body (`Bin` / `FromBin`),
//! zlib compression. Used for everything except `.sjc` (which has its own compact format).
use anyhow::{anyhow, bail, Context, Result};
use he_rec::{Bin, FromBin};
use std::fs;
use std::io::{Read, Write};
use std::path::Path;

/// zlib-compress a byte buffer (fast level; he_zip compresses large buffers in parallel)
pub fn deflate(raw: &[u8]) -> Result<Vec<u8>> {
    Ok(he_zip::zlib_with(raw, he_zip::Level::Fast))
}

pub fn inflate(z: &[u8]) -> Result<Vec<u8>> {
    Ok(he_zip::unzlib(z)?)
}

/// An output table being written: plain, or gzip (`.gz`). [`create`]; [`Out::finish`] when done.
pub enum Out {
    Plain(std::io::BufWriter<fs::File>),
    Gz(he_zip::Writer<fs::File>),
}

impl Write for Out {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        match self {
            Out::Plain(w) => w.write(b),
            Out::Gz(w) => w.write(b),
        }
    }
    fn write_all(&mut self, b: &[u8]) -> std::io::Result<()> {
        match self {
            Out::Plain(w) => w.write_all(b),
            Out::Gz(w) => w.write_all(b),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Out::Plain(w) => w.flush(),
            Out::Gz(w) => w.flush(),
        }
    }
}

impl Out {
    /// Write the rest and flush.
    pub fn finish(self) -> std::io::Result<()> {
        match self {
            Out::Plain(mut w) => w.flush(),
            Out::Gz(w) => w.finish().map(|_| ()),
        }
    }
}

/// Create an output table (its folder too): gzip when the name ends in `.gz`. A file held by another program (open in a viewer, a
/// scanner reading it) is retried for a few seconds; the error names it and says so.
pub fn create(path: &Path) -> Result<Out> {
    ensure_parent(path)?;
    let f = he_out::lock::retry(|| fs::File::create(path)).map_err(|e| anyhow::anyhow!("create {}: {}{}", path.display(), e, he_out::lock::hint(&e)))?;
    Ok(if path.extension().is_some_and(|e| e == "gz") { Out::Gz(he_zip::writer_with(f, he_zip::Level::Fast)) } else { Out::Plain(std::io::BufWriter::with_capacity(1 << 20, f)) })
}

pub fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(p) = path.parent() {
        if !p.as_os_str().is_empty() {
            fs::create_dir_all(p)?;
        }
    }
    Ok(())
}

/// Can files be created in `dir` (created when missing)?
pub fn dir_writable(dir: &Path) -> bool {
    fs::create_dir_all(dir).is_ok() && {
        let t = dir.join(".write_test");
        let ok = fs::write(&t, b"").is_ok();
        let _ = fs::remove_file(&t);
        ok
    }
}

/// Write bytes through a temporary file so that an interrupted write never leaves a valid-looking file. The temporary
/// name carries the machine and the process, so two machines writing one file of a shared folder do not meet.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    ensure_parent(path)?;
    let host = std::env::var("COMPUTERNAME").or_else(|_| std::env::var("HOSTNAME")).unwrap_or_default();
    let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let tmp = path.with_file_name(format!("{}.{}.{}.tmp", name, host, std::process::id()));
    fs::write(&tmp, bytes).with_context(|| format!("write {}", tmp.display()))?;
    fs::rename(&tmp, path).with_context(|| format!("rename to {}", path.display()))?;
    Ok(())
}

/// Write `magic` (8 bytes) + `fingerprint` (u64 LE) + zlib(bin(value)).
pub fn save<T: Bin + ?Sized>(path: &Path, magic: &[u8; 8], fingerprint: u64, value: &T) -> Result<()> {
    let body = he_rec::to_bin(value);
    let mut out = Vec::with_capacity(16 + body.len() / 3);
    out.extend_from_slice(magic);
    out.extend_from_slice(&fingerprint.to_le_bytes());
    out.extend_from_slice(&deflate(&body)?);
    write_atomic(path, &out)
}

/// Read the fingerprint stored in a file written by [`save`] (None if missing / other magic).
pub fn peek_fingerprint(path: &Path, magic: &[u8; 8]) -> Option<u64> {
    let mut f = fs::File::open(path).ok()?;
    let mut head = [0u8; 16];
    f.read_exact(&mut head).ok()?;
    if &head[..8] != magic {
        return None;
    }
    Some(u64::from_le_bytes(head[8..16].try_into().ok()?))
}

/// A versioned file kind: `magic` (8 bytes, last byte = structure generation) + fingerprint (u64) + writer build (u32) + oldest reader build (u32)
/// + zlib(bin). A file is read only by a program whose build is at least the file's `min_reader`, and never replaced by one that cannot
/// read it; the newer program decides about older files itself.
#[derive(Clone, Copy)]
pub struct VFmt {
    pub magic: &'static [u8; 8],
    pub kind: &'static str,
    /// files written by older builds are not accepted
    pub min_build: u32,
    /// build that introduced the current structure: every file written now asks for a reader at least this new
    pub format_build: u32,
}

const VHEAD: usize = 24;

fn vhead(path: &Path) -> Option<[u8; VHEAD]> {
    let mut h = [0u8; VHEAD];
    fs::File::open(path).ok()?.read_exact(&mut h).ok()?;
    Some(h)
}

fn v_min_reader(h: &[u8; VHEAD]) -> u32 {
    u32::from_le_bytes(h[20..24].try_into().unwrap())
}

/// The file of this kind was written by a structure or build newer than this program can read.
pub fn is_newer(path: &Path, f: &VFmt) -> bool {
    let Some(h) = vhead(path) else { return false };
    if h[..7] != f.magic[..7] {
        return false;
    }
    let cur = crate::build_info::build();
    h[7] > f.magic[7] || (h[7] == f.magic[7] && cur != 0 && v_min_reader(&h) > cur)
}

/// The file is of this kind but an older structure generation: the newer program may upgrade (rebuild) or delete it.
pub fn is_older(path: &Path, f: &VFmt) -> bool {
    vhead(path).is_some_and(|h| h[..7] == f.magic[..7] && h[7] < f.magic[7])
}

/// Fingerprint of a file this program can read (same structure generation, accepted build); None otherwise.
pub fn peek_v(path: &Path, f: &VFmt) -> Option<u64> {
    let h = vhead(path)?;
    if &h[..8] != f.magic {
        return None;
    }
    let fb = u32::from_le_bytes(h[16..20].try_into().unwrap());
    crate::build_info::check(f.kind, fb, v_min_reader(&h), f.min_build).ok()?;
    Some(u64::from_le_bytes(h[8..16].try_into().unwrap()))
}

/// Write a versioned file; a file this program cannot read (newer) is never replaced.
pub fn save_v<T: Bin + ?Sized>(path: &Path, f: &VFmt, fingerprint: u64, value: &T) -> Result<()> {
    if is_newer(path, f) {
        bail!("refusing to overwrite {}: written by a newer version of the program", path.display());
    }
    let body = he_rec::to_bin(value);
    let mut out = Vec::with_capacity(VHEAD + body.len() / 3);
    out.extend_from_slice(f.magic);
    out.extend_from_slice(&fingerprint.to_le_bytes());
    out.extend_from_slice(&crate::build_info::build().to_le_bytes());
    out.extend_from_slice(&f.format_build.to_le_bytes());
    out.extend_from_slice(&deflate(&body)?);
    write_atomic(path, &out)
}

pub fn load_v<T: FromBin>(path: &Path, f: &VFmt) -> Result<(u64, T)> {
    let b = fs::read(path).with_context(|| format!("read {}", path.display()))?;
    if b.len() < VHEAD || &b[..8] != f.magic {
        bail!("{}: wrong file type or version", path.display());
    }
    let h: [u8; VHEAD] = b[..VHEAD].try_into().unwrap();
    crate::build_info::check(f.kind, u32::from_le_bytes(h[16..20].try_into().unwrap()), v_min_reader(&h), f.min_build).with_context(|| path.display().to_string())?;
    let raw = inflate(&b[VHEAD..])?;
    let v = he_rec::from_bin(&raw).map_err(|e| anyhow!("decode {}: {}", path.display(), e))?;
    Ok((u64::from_le_bytes(h[8..16].try_into().unwrap()), v))
}

pub fn load<T: FromBin>(path: &Path, magic: &[u8; 8]) -> Result<(u64, T)> {
    let b = fs::read(path).with_context(|| format!("read {}", path.display()))?;
    if b.len() < 16 || &b[..8] != magic {
        bail!("{}: wrong file type or version", path.display());
    }
    let fp = u64::from_le_bytes(b[8..16].try_into().unwrap());
    let raw = inflate(&b[16..])?;
    let v = he_rec::from_bin(&raw).map_err(|e| anyhow!("decode {}: {}", path.display(), e))?;
    Ok((fp, v))
}

#[cfg(test)]
mod newer_tests {
    use super::*;

    #[test]
    fn newer_files_are_never_replaced() {
        let _g = crate::build_info::test_lock();
        let d = std::env::temp_dir().join(format!("hesjc_newer_{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let f = d.join("x.bin");
        let v1 = VFmt { magic: b"RSTEST\0\x01", kind: "t", min_build: 0, format_build: 700 };
        let v2 = VFmt { magic: b"RSTEST\0\x02", kind: "t", min_build: 0, format_build: 800 };
        crate::build_info::set_build(crate::build_info::LIB_BUILD + 100);
        save_v(&f, &v2, 7, &1u32).unwrap();
        assert!(!is_newer(&f, &v2) && is_newer(&f, &v1));
        assert!(save_v(&f, &v1, 1, &2u32).is_err());
        assert_eq!(load_v::<u32>(&f, &v2).unwrap().1, 1);
        // a file asking for a newer reader than this build: not readable, not replaced
        let v3 = VFmt { format_build: crate::build_info::LIB_BUILD + 80, ..v2 };
        save_v(&f, &v3, 7, &1u32).unwrap();
        crate::build_info::set_build(crate::build_info::LIB_BUILD + 50);
        assert!(peek_v(&f, &v3).is_none() && is_newer(&f, &v3) && save_v(&f, &v3, 1, &2u32).is_err() && load_v::<u32>(&f, &v3).is_err());
        crate::build_info::set_build(crate::build_info::LIB_BUILD + 100);
        assert_eq!(peek_v(&f, &v3), Some(7));
        fs::remove_dir_all(&d).ok();
        crate::build_info::set_build(0);
    }
}
