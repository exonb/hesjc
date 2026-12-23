//! Random access to an indexed FASTA (`.fai`), used only for splice-site motifs.
use hesjc_util::util::fmt::norm_chrom;
use he_hash::AHashMap;
use anyhow::{anyhow, Context, Result};
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Positional read without touching a shared file cursor, so any number of threads can fetch at once.
#[cfg(unix)]
pub(crate) fn read_at(f: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    use std::os::unix::fs::FileExt;
    f.read_exact_at(buf, off)
}

#[cfg(windows)]
pub(crate) fn read_at(f: &File, mut buf: &mut [u8], mut off: u64) -> io::Result<()> {
    use std::os::windows::fs::FileExt;
    while !buf.is_empty() {
        let n = f.seek_read(buf, off)?;
        if n == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        buf = &mut buf[n..];
        off += n as u64;
    }
    Ok(())
}

struct FaiRec {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

pub struct Fasta {
    file: File,
    idx: AHashMap<String, FaiRec>,
}

impl Fasta {
    pub fn open(path: &Path) -> Result<Fasta> {
        let fai = path.with_extension(format!("{}.fai", path.extension().map(|e| e.to_string_lossy().to_string()).unwrap_or_default()));
        let f = File::open(&fai).with_context(|| format!("open {} (run samtools faidx)", fai.display()))?;
        let mut idx = AHashMap::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 5 {
                continue;
            }
            let num = |s: &str| s.parse::<u64>().map_err(|_| anyhow!("bad fai line: {}", line));
            idx.insert(norm_chrom(p[0]), FaiRec { len: num(p[1])?, offset: num(p[2])?, line_bases: num(p[3])?, line_bytes: num(p[4])? });
        }
        Ok(Fasta { file: File::open(path).with_context(|| format!("open {}", path.display()))?, idx })
    }

    /// The length of a sequence.
    pub fn len_of(&self, chrom: &str) -> Option<u64> {
        self.idx.get(&norm_chrom(chrom)).map(|r| r.len)
    }

    /// Upper-case sequence of [s, e) (0-based half-open); None when out of range.
    pub fn fetch(&self, chrom: &str, s: i64, e: i64) -> Option<Vec<u8>> {
        let r = self.idx.get(&norm_chrom(chrom))?;
        if s < 0 || e as u64 > r.len || s >= e {
            return None;
        }
        let pos = |p: u64| r.offset + (p / r.line_bases) * r.line_bytes + p % r.line_bases;
        let (a, b) = (pos(s as u64), pos((e - 1) as u64) + 1);
        let mut buf = vec![0u8; (b - a) as usize];
        read_at(&self.file, &mut buf, a).ok()?;
        Some(buf.into_iter().filter(|c| !c.is_ascii_whitespace()).map(|c| c.to_ascii_uppercase()).collect())
    }

    /// Splice motif of an intron [js, je) read on the given strand, e.g. "GT-AG".
    pub fn motif(&self, chrom: &str, js: i64, je: i64, strand: u8) -> Option<String> {
        let a = self.fetch(chrom, js, js + 2)?;
        let b = self.fetch(chrom, je - 2, je)?;
        let rc = |v: &[u8]| -> Vec<u8> {
            v.iter()
                .rev()
                .map(|c| match c {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    x => *x,
                })
                .collect()
        };
        let (d, ac) = if strand == b'-' { (rc(&b), rc(&a)) } else { (a, b) };
        Some(format!("{}-{}", String::from_utf8_lossy(&d), String::from_utf8_lossy(&ac)))
    }
}

/// Is a motif one of the canonical / minor-spliceosome motifs?
pub fn canonical(m: &str) -> bool {
    matches!(m, "GT-AG" | "GC-AG" | "AT-AC")
}
