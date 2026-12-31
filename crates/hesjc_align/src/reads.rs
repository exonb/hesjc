//! Reads in and out, one way for every input and output:
//!
//! source (FASTQ files or an SRA run) -> batches of pairs -> processing (trimming, fastp's filters, sequence
//! keys; any of them) -> a sink: the mapper (`map::run`) or FASTQ files ([`write_fq`]).
//!
//! The front (decoding, parsing, processing) runs on its own few threads, not on the pool: the pool is busy
//! with long mapping tasks, and a front task queued behind them would hold up the whole pipeline.
use crate::cache::seq_key;
use crate::trim::{self, Cut, Fail, Stats, TrimCfg};
use anyhow::{Context, Result, bail, ensure};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, sync_channel};

/// (name, seq 1, seq 2, qual 1, qual 2, tags its records end with); single-end: mate 2 empty; tags: `solo::Solo::take`, else empty
pub type Pair = (String, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>);

/// pairs per batch
pub const BATCH: usize = 200_000;
/// own threads of the front: SRA ranges decoded at once, pieces of a batch processed at once
const THREADS: usize = 4;

/// Where the reads come from.
pub enum Input<'a> {
    /// FASTQ (gzip or plain): mate 1, mate 2 (None: single-end; mate 2 is empty and never mapped or written)
    Fastq(&'a Path, Option<&'a Path>),
    /// SRA runs of one library read directly (he_sra), one after the other, and whether their spots are pairs
    Sra(&'a [PathBuf], bool),
}

impl<'a> Input<'a> {
    pub fn sra(p: &'a [PathBuf]) -> Result<Self> {
        ensure!(!p.is_empty(), "no SRA run");
        let pe = p.iter().map(|x| Ok(he_sra::Run::open(x)?.paired())).collect::<Result<Vec<bool>>>()?;
        ensure!(pe.iter().all(|&x| x == pe[0]), "the runs mix paired and single-end spots");
        Ok(Input::Sra(p, pe[0]))
    }
    pub fn paired(&self) -> bool {
        match self {
            Input::Fastq(_, r2) => r2.is_some(),
            Input::Sra(_, p) => *p,
        }
    }
    /// pairs (reads) in the input, at most `max`; None: not known before it is read (FASTQ)
    pub fn total(&self, max: Option<u64>) -> Option<u64> {
        let Input::Sra(p, _) = self else { return None };
        let n = p.iter().map(|x| he_sra::Run::open(x).ok().map(|r| (r.spots().1 - r.spots().0) as u64)).sum::<Option<u64>>()?;
        Some(n.min(max.unwrap_or(u64::MAX)))
    }
    /// the files read
    pub fn files(&self) -> Vec<&'a Path> {
        match *self {
            Input::Fastq(r1, r2) => std::iter::once(r1).chain(r2).collect(),
            Input::Sra(p, _) => p.iter().map(PathBuf::as_path).collect(),
        }
    }
}

/// `f` on THREADS pieces of `v` on own threads, results in order
fn own<T: Sync, R: Send>(v: &[T], f: impl Fn(&[T]) -> R + Sync) -> Vec<R> {
    let per = v.len().div_ceil(THREADS).max(1);
    std::thread::scope(|ts| {
        let f = &f;
        let hs: Vec<_> = v.chunks(per).map(|c| ts.spawn(move || f(c))).collect();
        hs.into_iter().map(|h| h.join().expect("front thread panicked")).collect()
    })
}

/// (name, seq, qual) of the next FASTQ record; the name is the header's first word
fn next_rec(r: &mut dyn std::io::BufRead, buf: &mut String) -> Result<Option<(String, Vec<u8>, Vec<u8>)>> {
    buf.clear();
    if r.read_line(buf)? == 0 {
        return Ok(None);
    }
    ensure!(buf.starts_with('@'), "bad FASTQ header: {buf}");
    let name = buf[1..].split_whitespace().next().unwrap_or("").to_string();
    buf.clear();
    r.read_line(buf)?;
    let seq = buf.trim_end().as_bytes().to_vec();
    buf.clear();
    r.read_line(buf)?;
    buf.clear();
    r.read_line(buf)?;
    let qual = buf.trim_end().as_bytes().to_vec();
    ensure!(seq.len() == qual.len(), "sequence and quality lengths differ: {name}");
    Ok(Some((name, seq, qual)))
}

type Recs = Vec<(String, Vec<u8>, Vec<u8>)>;

/// one thread per FASTQ: decompression and parsing
fn fq_records(p: &Path) -> Result<Receiver<Result<Recs>>> {
    let mut f = he_zip::open(p).with_context(|| format!("opening {}", p.display()))?;
    let (tx, rx) = sync_channel(2);
    std::thread::spawn(move || {
        let mut buf = String::new();
        loop {
            let mut v = Vec::with_capacity(BATCH);
            let r = (|| -> Result<()> {
                while v.len() < BATCH {
                    match next_rec(&mut f, &mut buf)? {
                        Some(x) => v.push(x),
                        None => break,
                    }
                }
                Ok(())
            })();
            let last = r.is_err() || v.len() < BATCH;
            if (!v.is_empty() || r.is_err()) && tx.send(r.map(|_| v)).is_err() || last {
                return;
            }
        }
    });
    Ok(rx)
}

/// Batches of pairs in input order, at most `max` pairs.
pub fn source(i: &Input, max: Option<u64>) -> Result<Receiver<Result<Vec<Pair>>>> {
    let (tx, rx) = sync_channel::<Result<Vec<Pair>>>(2);
    let mut left = max.unwrap_or(u64::MAX);
    match *i {
        Input::Fastq(r1, r2) => {
            let (a, b) = (fq_records(r1)?, r2.map(fq_records).transpose()?);
            std::thread::spawn(move || {
                let next = || -> Result<Option<Vec<Pair>>> {
                    let Ok(c1) = a.recv() else {
                        ensure!(b.as_ref().is_none_or(|b| b.recv().is_err()), "R1/R2 record counts differ");
                        return Ok(None);
                    };
                    let c1 = c1?;
                    Ok(Some(match &b {
                        None => c1.into_iter().map(|x| (x.0, x.1, vec![], x.2, vec![], vec![])).collect(),
                        Some(b) => {
                            let c2 = b.recv().map_err(|_| anyhow::anyhow!("R1/R2 record counts differ"))??;
                            ensure!(c1.len() == c2.len(), "R1/R2 record counts differ");
                            c1.into_iter()
                                .zip(c2)
                                .map(|(x, y)| {
                                    ensure!(x.0 == y.0, "mate names differ: {} {}", x.0, y.0);
                                    Ok((x.0, x.1, y.1, x.2, y.2, vec![]))
                                })
                                .collect::<Result<_>>()?
                        }
                    }))
                };
                while left > 0 {
                    match next() {
                        Ok(Some(mut v)) => {
                            v.truncate(left.min(v.len() as u64) as usize);
                            left -= v.len() as u64;
                            if tx.send(Ok(v)).is_err() {
                                return;
                            }
                        }
                        Ok(None) => return,
                        Err(e) => {
                            let _ = tx.send(Err(e));
                            return;
                        }
                    }
                }
            });
        }
        Input::Sra(ps, _) => {
            let runs = ps.iter().map(|p| he_sra::Run::open(p)).collect::<std::result::Result<Vec<_>, _>>()?;
            std::thread::spawn(move || {
              for run in &runs {
                let (first, _) = run.spots();
                let ranges: Vec<(i64, i64)> = run.ranges(BATCH as u64).into_iter().filter(|r| ((r.0 - first) as u64) < left).collect();
                for grp in ranges.chunks(THREADS) {
                    for r in own(grp, |g| run.decode(g[0].0, g[0].1)) {
                        let r = r.map(|s| {
                            let [m1, m2] = s.mates;
                            let mut m2 = m2.into_iter();
                            let mut v: Vec<Pair> = m1
                                .into_iter()
                                .map(|x| match m2.next() {
                                    Some(y) => (x.0, x.1, y.1, x.2, y.2, vec![]),
                                    None => (x.0, x.1, vec![], x.2, vec![], vec![]),
                                })
                                .collect();
                            v.truncate(left.min(v.len() as u64) as usize);
                            v
                        });
                        let stop = r.is_err();
                        if let Ok(v) = &r {
                            left -= v.len() as u64;
                        }
                        if tx.send(r).is_err() || stop || left == 0 {
                            return;
                        }
                    }
                }
              }
            });
        }
    }
    Ok(rx)
}

/// Sequence keys of a batch in one buffer, two per pair (mate 1, mate 2; single-end: mate 2 empty):
/// key `i` is `buf[off[i]..off[i + 1]]` (no allocation per key).
#[derive(Default)]
pub struct Keys {
    buf: Vec<u8>,
    off: Vec<u32>,
}

impl Keys {
    pub fn get(&self, i: usize) -> &[u8] {
        &self.buf[self.off[i] as usize..self.off[i + 1] as usize]
    }
}

/// What processing does to the batches of a run; the adapters are learnt from the first batch.
pub struct Prep {
    pub trim: bool,
    /// fastp's filters (the mapper drops the failed pairs, `write_fq` leaves them out)
    pub filter: bool,
    /// sequence keys of the (trimmed) mates, for the mapper's dictionary
    pub keys: bool,
    pub cfg: Option<TrimCfg>,
    pub stats: Stats,
}

/// A processed batch: the filter's verdict per pair (all None without filtering) and the keys.
pub struct Done {
    pub fail: Vec<Option<Fail>>,
    pub keys: Keys,
}

impl Done {
    /// The pairs the filters pass, in place, and their keys (two per pair, as `Prep::batch` makes them)
    pub fn passed(self, pairs: &mut Vec<Pair>) -> Keys {
        if self.fail.iter().all(Option::is_none) {
            return self.keys;
        }
        let (src, has) = (&self.keys, !self.keys.off.is_empty());
        let mut k = Keys { buf: Vec::with_capacity(src.buf.len()), off: Vec::with_capacity(src.off.len()) };
        let mut i = 0;
        pairs.retain(|_| {
            let keep = self.fail[i].is_none();
            if keep && has {
                for m in 2 * i..2 * i + 2 {
                    k.off.push(k.buf.len() as u32);
                    k.buf.extend_from_slice(&src.buf[src.off[m] as usize..src.off[m + 1] as usize]);
                }
            }
            i += 1;
            keep
        });
        if has {
            k.off.push(k.buf.len() as u32);
        }
        k
    }
}

/// The pairs of a single-cell library made single-end reads with their barcodes (`solo::Solo::take`), on the front's threads.
pub fn take_solo(s: &crate::solo::Solo, pairs: &mut [Pair]) {
    let per = pairs.len().div_ceil(THREADS).max(1);
    std::thread::scope(|ts| {
        for c in pairs.chunks_mut(per) {
            ts.spawn(move || c.iter_mut().for_each(|p| s.take(p)));
        }
    });
}

impl Prep {
    pub fn new(trim: bool, filter: bool, keys: bool) -> Prep {
        Prep { trim, filter, keys, cfg: None, stats: Stats::default() }
    }
    /// Cut the pairs in place; tally; filters and keys of what is kept.
    pub fn batch(&mut self, pairs: &mut [Pair]) -> Done {
        if self.trim && self.cfg.is_none() {
            self.cfg = Some(trim::detect(pairs.iter().take(trim::DETECT).map(|p| (&p.1[..], &p.2[..]))));
        }
        let (cfg, filter, keys) = (self.cfg.as_ref().filter(|_| self.trim), self.filter, self.keys);
        let parts = own(pairs, |ps| {
            let mut k = Keys { buf: Vec::with_capacity(if keys { ps.len() * 80 } else { 0 }), off: vec![] };
            let v: Vec<(Cut, Option<Fail>)> = ps
                .iter()
                .map(|p| {
                    let c = cfg.map_or(Cut { l: [p.1.len(), p.2.len()], ..Default::default() }, |c| trim::cut(&p.1, &p.2, c));
                    let f = if filter {
                        trim::fail(&p.1[..c.l[0]], &p.3[..c.l[0]]).or_else(|| if p.2.is_empty() { None } else { trim::fail(&p.2[..c.l[1]], &p.4[..c.l[1]]) })
                    } else {
                        None
                    };
                    if keys {
                        for (s, l) in [(&p.1, c.l[0]), (&p.2, c.l[1])] {
                            k.off.push(k.buf.len() as u32);
                            if !s.is_empty() {
                                seq_key(&s[..l], &mut k.buf);
                            }
                        }
                    }
                    (c, f)
                })
                .collect();
            (v, k)
        });
        let mut d = Done { fail: Vec::with_capacity(pairs.len()), keys: Keys::default() };
        let mut i = 0;
        for (v, k) in parts {
            if keys {
                let base = d.keys.buf.len() as u32;
                d.keys.off.extend(k.off.iter().map(|o| o + base));
                d.keys.buf.extend_from_slice(&k.buf);
            }
            for (c, f) in v {
                let p = &mut pairs[i];
                i += 1;
                self.stats.add(&c, [p.1.len(), p.2.len()]);
                if let Some(f) = f {
                    self.stats.fail[f as usize] += 1;
                    self.stats.bases_out -= (c.l[0] + c.l[1]) as u64;
                }
                (p.1.truncate(c.l[0]), p.3.truncate(c.l[0]), p.2.truncate(c.l[1]), p.4.truncate(c.l[1]));
                d.fail.push(f);
            }
        }
        if keys {
            d.keys.off.push(d.keys.buf.len() as u32);
        }
        d
    }
    /// trim.csv / insert.csv next to `prefix`, and the summary line (nothing when neither trimming nor filtering)
    pub fn report(&self, prefix: &Path) -> Result<Option<String>> {
        if !(self.trim || self.filter) {
            return Ok(None);
        }
        self.stats.write(&self.cfg.clone().unwrap_or_default(), prefix)?;
        Ok(Some(self.stats.line()))
    }
}

/// FASTQ of any input, trimmed and filtered as fastp by default (`trim`, `filter` off: the reads as they are,
/// e.g. an SRA run to FASTQ). `.gz` outputs are gzip, compressed in parallel. Records are `@NAME`, seq, `+`,
/// qual. Tallies next to `o1`.
pub fn write_fq(i: &Input, max: Option<u64>, o1: &Path, o2: Option<&Path>, trim: bool, filter: bool) -> Result<Prep> {
    use std::io::Write;
    if i.paired() != o2.is_some() {
        bail!("{} input: {}", if i.paired() { "paired" } else { "single-end" }, if i.paired() { "give --o2" } else { "no --o2" });
    }
    let src = source(i, max)?;
    let mut w1 = he_zip::create_with(o1, he_zip::Level::Fast)?;
    let mut w2 = o2.map(|p| he_zip::create_with(p, he_zip::Level::Fast)).transpose()?;
    let mut prep = Prep::new(trim, filter, false);
    for b in src {
        let mut pairs = b?;
        let d = prep.batch(&mut pairs);
        let idx: Vec<usize> = (0..pairs.len()).filter(|&i| d.fail[i].is_none()).collect();
        let text = |m: usize| {
            own(&idx, |ix| {
                let mut o = Vec::with_capacity(ix.len() * 340);
                for &i in ix {
                    let p = &pairs[i];
                    let (s, q) = if m == 0 { (&p.1, &p.3) } else { (&p.2, &p.4) };
                    for part in [b"@" as &[u8], p.0.as_bytes(), b"\n", s, b"\n+\n", q, b"\n"] {
                        o.extend_from_slice(part);
                    }
                }
                o
            })
        };
        for t in text(0) {
            w1.write_all(&t)?;
        }
        if let Some(w) = w2.as_mut() {
            for t in text(1) {
                w.write_all(&t)?;
            }
        }
    }
    w1.finish()?;
    if let Some(w) = w2 {
        w.finish()?;
    }
    Ok(prep)
}

/// FASTQ of the cDNA inserts of long reads (`ltrim`): primers, barcodes and tails cut, fused reads split, each insert in
/// the transcript's sense where its ends tell it. No quality filter: long reads are poor all along and still map.
/// The header's second word is `or:A:+` (the read was in sense), `-` (it was reversed) or `?` (not known, as
/// sequenced): `minimap2 -y` keeps it as a tag. Further inserts of a read are named NAME_2, NAME_3 ...
pub fn write_fq_long(i: &Input, max: Option<u64>, o1: &Path) -> Result<crate::ltrim::Stats> {
    use std::io::Write;
    ensure!(!i.paired(), "long reads are single reads");
    let mut w = he_zip::create_with(o1, he_zip::Level::Fast)?;
    let mut st = crate::ltrim::Stats::default();
    for b in source(i, max)? {
        let parts = own(&b?, |ps| {
            let mut o = Vec::with_capacity(ps.iter().map(|p| 2 * p.1.len() + 40).sum());
            let mut st = crate::ltrim::Stats::default();
            for p in ps {
                let v = crate::ltrim::inserts(&p.1, &p.3);
                st.add(p.1.len(), &v);
                for (k, x) in v.iter().enumerate() {
                    o.push(b'@');
                    o.extend_from_slice(p.0.as_bytes());
                    if k > 0 {
                        o.extend_from_slice(format!("_{}", k + 1).as_bytes());
                    }
                    for part in [b" or:A:" as &[u8], &[x.ori], b"\n", &x.seq, b"\n+\n", &x.qual, b"\n"] {
                        o.extend_from_slice(part);
                    }
                }
            }
            (o, st)
        });
        for (o, s) in parts {
            w.write_all(&o)?;
            st.merge(&s);
        }
    }
    w.finish()?;
    Ok(st)
}

/// output prefix of the tallies of `write_fq`: `o1` without .gz / .fq / .fastq
pub fn stem(o1: &Path) -> std::path::PathBuf {
    let s = o1.to_string_lossy();
    std::path::PathBuf::from(s.trim_end_matches(".gz").trim_end_matches(".fq").trim_end_matches(".fastq").trim_end_matches("_1").trim_end_matches("_R1"))
}
