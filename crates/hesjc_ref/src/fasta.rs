//! Random access to a genome: he_ref's sequence file (`.hseq`), or an indexed FASTA (`.fai`).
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

/// Handles of the file per `Fasta`: a Windows handle opened for synchronous I/O serves one read at a time, so threads reading
/// through one handle wait for each other; each thread reads through its own of these (one is enough on unix, `pread`).
const HANDLES: usize = if cfg!(windows) { 32 } else { 1 };

/// this thread's handle among `HANDLES`
fn handle_slot() -> usize {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    thread_local! {
        static SLOT: usize = NEXT.fetch_add(1, Ordering::Relaxed);
    }
    SLOT.with(|s| *s) % HANDLES
}

struct FaiRec {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

/// A genome to read bases from: he_ref's sequence file (mapped, 2-bit: any number of threads read it without a system call), or a
/// text FASTA through its `.fai`.
pub struct Fasta {
    src: Src,
}

enum Src {
    Packed(he_ref::seq::SeqFile),
    Text { files: Vec<File>, idx: AHashMap<String, FaiRec> },
}

impl Fasta {
    /// A genome folder (its `seq.hseq`), a `.hseq`, or a FASTA: its sequence file beside it when that was made from it, else the text
    /// through its `.fai`.
    pub fn open(path: &Path) -> Result<Fasta> {
        use he_ref::seq::{SeqFile, EXT};
        let packed = |p: &Path| SeqFile::open(p).map(|f| Fasta { src: Src::Packed(f) }).with_context(|| format!("open {}", p.display()));
        if path.is_dir() {
            return packed(&path.join(he_ref::SEQ));
        }
        if path.extension().is_some_and(|e| e == EXT) {
            return packed(path);
        }
        if let Some(f) = SeqFile::found(path) {
            return Ok(Fasta { src: Src::Packed(f) });
        }
        Fasta::text(path)
    }

    /// `fa` (`open`), read from the sequence file of the genome folder `dir` instead when `fa` has none of its own and that one holds
    /// the same genome: every record of both names of the same length, those covering 99 % of `fa`'s bases.
    pub fn open_near(fa: &Path, dir: &Path) -> Result<Fasta> {
        let f = Fasta::open(fa)?;
        let Src::Text { idx, .. } = &f.src else { return Ok(f) };
        let Ok(p) = he_ref::seq::SeqFile::open(&dir.join(he_ref::SEQ)) else { return Ok(f) };
        let (mut all, mut same) = (0u64, 0u64);
        for (n, r) in idx {
            all += r.len;
            match p.chrom(n).map(|c| p.len(c)) {
                Some(l) if l == r.len => same += r.len,
                Some(_) => return Ok(f),
                None => {}
            }
        }
        Ok(if all > 0 && same as f64 >= 0.99 * all as f64 { Fasta { src: Src::Packed(p) } } else { f })
    }

    fn text(path: &Path) -> Result<Fasta> {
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
        let files = (0..HANDLES).map(|_| File::open(path).with_context(|| format!("open {}", path.display()))).collect::<Result<Vec<_>>>()?;
        Ok(Fasta { src: Src::Text { files, idx } })
    }

    /// Read from he_ref's sequence file (not a text FASTA).
    pub fn packed(&self) -> bool {
        matches!(self.src, Src::Packed(_))
    }

    /// The length of a sequence.
    pub fn len_of(&self, chrom: &str) -> Option<u64> {
        match &self.src {
            Src::Packed(f) => f.chrom(chrom).map(|c| f.len(c)),
            Src::Text { idx, .. } => idx.get(&norm_chrom(chrom)).map(|r| r.len),
        }
    }

    /// Upper-case sequence of [s, e) (0-based half-open); None when out of range.
    pub fn fetch(&self, chrom: &str, s: i64, e: i64) -> Option<Vec<u8>> {
        let len = self.len_of(chrom)?;
        if s < 0 || e as u64 > len || s >= e {
            return None;
        }
        match &self.src {
            Src::Packed(f) => {
                let mut v = f.fetch(f.chrom(chrom)?, s as u64, e as u64);
                v.make_ascii_uppercase();
                Some(v)
            }
            Src::Text { files, idx } => {
                let r = idx.get(&norm_chrom(chrom))?;
                let pos = |p: u64| r.offset + (p / r.line_bases) * r.line_bytes + p % r.line_bases;
                let (a, b) = (pos(s as u64), pos((e - 1) as u64) + 1);
                let mut buf = vec![0u8; (b - a) as usize];
                read_at(&files[handle_slot()], &mut buf, a).ok()?;
                Some(buf.into_iter().filter(|c| !c.is_ascii_whitespace()).map(|c| c.to_ascii_uppercase()).collect())
            }
        }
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
