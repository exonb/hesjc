//! Read trimming as fastp does it by default, so neither the aligner nor its users need a separate trimming step.
//! One function decides what a pair keeps ([`cut`]), applied to every batch by `reads::Prep`: `hesjc align`
//! maps the trimmed pairs in memory, `hesjc fq` writes them (with fastp's read filters, [`fail`]). In fastp's order:
//! 1. poly(G) tails (two-colour runs read no signal as G), each mate on its own;
//! 2. adapter read-through of pairs, found by the overlap of the mates: a fragment of L bases shorter than the
//!    reads makes R1[..L] the reverse complement of R2[..L], and the rest of each mate is adapter;
//! 3. when the overlap finds none, the adapter sequence, each mate on its own: learnt from the overlaps of the
//!    first DETECT pairs or picked among common kits (single-end). A mate of a pair is cut by it where at least
//!    PE_REQ adapter bases show (chance 4^-12): it finds the read-through the overlap misses (fragments < OV_MIN,
//!    dimers, a mate too poor to overlap), or where both mates show it (>= 5 bases each) at the same position
//!    (chance ~4^-10: a fragment whose mates disagree too much to overlap). A 5-base tail of one mate alone is
//!    chance in 1 of ~800 reads (fastp with a detected adapter cuts those); it is the overlap's. Single reads:
//!    fastp's rule (5 bases).
//! fastp enables poly(G) trimming from the instrument in the read names; reads from SRA lose them, so here it
//! is always on: a real G run of 10 or more at a read end is rare and would not map either.

/// shortest overlap taken as a fragment (fastp: overlap_len_require 30)
pub const OV_MIN: usize = 30;
/// mismatches allowed in the overlap: <= OV_DIFF and <= 20% of it (fastp: overlap_diff_limit 5, 20%)
pub const OV_DIFF: usize = 5;
/// the overlap is judged on its first OV_CMP bases (fastp: complete_compare_require 50): the mates' starts are
/// their best bases, and 50 random bases agree within 5 by chance ~1e-23; the 3' ends of poor mates may not
pub const OV_CMP: usize = 50;
/// adapter bases a mate of a pair must show to be cut by the sequence
pub const PE_REQ: usize = 12;
/// shortest poly(G) tail trimmed (fastp: poly_g_min_len 10), one mismatch allowed per 8 bases
pub const POLYG_MIN: usize = 10;
/// fastp's read filters: bases below Q15 at most 40% of the read, at most 5 N, at least 15 bases left
pub const QUAL_MIN: u8 = b'!' + 15;
pub const LOWQ_PCT: usize = 40;
pub const N_MAX: usize = 5;
pub const LEN_MIN: usize = 15;

/// pairs at the start of a run the adapters are learnt from (`detect`), the same for `hesjc align` and `hesjc fq`
pub const DETECT: usize = 50_000;

/// reasons of a cut (bits of `Cut::why`)
pub const POLYG: u8 = 1;
pub const OVERLAP: u8 = 2;
pub const ADAPTER: u8 = 4;

/// Adapter sequences of each mate (empty: none known) and poly(G) trimming.
#[derive(Clone, Debug, Default)]
pub struct TrimCfg {
    pub adapter: [Vec<u8>; 2],
    pub polyg: bool,
}

/// Bases each mate keeps (a prefix) and why it was cut; `insert`: fragment length from the overlap.
#[derive(Clone, Copy, Debug, Default)]
pub struct Cut {
    pub l: [usize; 2],
    pub why: u8,
    pub insert: Option<usize>,
}

/// fastp's read filters, in its order
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fail {
    Quality,
    NBase,
    Length,
}

/// common kits, tried on single-end reads: TruSeq read 1, Nextera, TruSeq small RNA
const KITS: [&[u8]; 3] = [b"AGATCGGAAGAGCACACGTCTGAACTCCAGTC", b"CTGTCTCTTATACACATCT", b"TGGAATTCTCGGGTGCCAAGG"];

const LO: u64 = 0x5555_5555_5555_5555;

/// 2-bit code of a base (A0 C1 G2 T3), 4 for anything else; RCODE: of its complement
const fn table(rc: bool) -> [u8; 256] {
    let mut t = [4u8; 256];
    let (mut i, b) = (0, *b"ACGTacgt");
    while i < 8 {
        t[b[i] as usize] = if rc { 3 - (i % 4) as u8 } else { (i % 4) as u8 };
        i += 1;
    }
    t
}
const CODE: [u8; 256] = table(false);
const RCODE: [u8; 256] = table(true);

/// A sequence 2-bit packed, 32 bases per word (base i at bits 2(i%32) of word i/32), and its non-ACGT bases as
/// the low bit of their pair; zero past the end.
struct Packed {
    c: Vec<u64>,
    n: Vec<u64>,
}

impl Packed {
    /// the bases of `s` through `t` (CODE; RCODE of the reversed read gives its reverse complement)
    fn new<'a>(s: impl Iterator<Item = &'a u8>, len: usize, t: &[u8; 256]) -> Self {
        let mut p = Packed { c: vec![0; len / 32 + 2], n: vec![0; len / 32 + 2] };
        for (i, &b) in s.enumerate() {
            let x = t[b as usize] as u64;
            let (k, sh) = (i / 32, 2 * (i % 32));
            p.c[k] |= (x & 3) << sh;
            p.n[k] |= (x >> 2) << sh;
        }
        p
    }
    fn of(s: &[u8]) -> Self {
        Self::new(s.iter(), s.len(), &CODE)
    }
    /// codes and N bits of bases i..i+32
    #[inline]
    fn win(&self, i: usize) -> (u64, u64) {
        let (k, sh) = (i / 32, 2 * (i % 32));
        let f = |v: &[u64]| if sh == 0 { v[k] } else { (v[k] >> sh) | (v[k + 1] << (64 - sh)) };
        (f(&self.c), f(&self.n))
    }
}

/// mask of the first `len` (<= 32) bases of a window
#[inline]
fn bases(len: usize) -> u64 {
    if len >= 32 { !0 } else { (1u64 << (2 * len)) - 1 }
}

/// Fragment length of a pair whose mates both read past it into adapter (None: no read-through). As fastp,
/// the longest L in [OV_MIN, min(len1, len2)] whose overlap R1[i] = comp(R2[L-1-i]) has at most
/// min(OV_DIFF, L / 5) mismatches in its first OV_CMP bases (an N matches anything); L = the read length (no read-through) is tried
/// first, so low-complexity pairs (poly(A) with poly(T)) are left whole. With u = rc(R2[..n]) the overlap of
/// L is R1[..L] = u[n-L..], compared 32 bases at a time.
pub fn insert_len(r1: &[u8], r2: &[u8]) -> Option<usize> {
    let n = r1.len().min(r2.len());
    if n < OV_MIN {
        return None;
    }
    let p1 = Packed::of(&r1[..n]);
    let pu = Packed::new(r2[..n].iter().rev(), n, &RCODE);
    let l = (OV_MIN..=n).rev().find(|&l| {
        let (o, lim) = (n - l, OV_DIFF.min(l / 5));
        let (mut mm, k) = (0, l.min(OV_CMP));
        (0..k).step_by(32).all(|j| {
            let ((a, an), (w, wn)) = (p1.win(j), pu.win(o + j));
            let d = a ^ w;
            mm += ((d | d >> 1) & LO & !(an | wn) & bases(k - j)).count_ones() as usize;
            mm <= lim
        })
    })?;
    (l < n).then_some(l)
}

/// Bases kept after a poly(G) tail (fastp's trimPolyG)
pub fn polyg_keep(s: &[u8]) -> usize {
    poly_keep(s, b'G')
}

/// Bases kept after a tail of one base: walking back from the end, one other base allowed per 8 bases; a run of POLYG_MIN or more is
/// cut at its first `base`.
pub fn poly_keep(s: &[u8], base: u8) -> usize {
    let n = s.len();
    let (mut mm, mut first, mut i) = (0, n, 0);
    while i < n {
        if s[n - 1 - i] == base {
            first = n - 1 - i;
        } else {
            mm += 1;
        }
        if mm > (i + 1) / 8 {
            break;
        }
        i += 1;
    }
    if i >= POLYG_MIN { first } else { n }
}

/// Start of the adapter in a read (fastp's trimBySequence), among the positions before `end`: the first from
/// which the adapter (or the part of it inside the read) matches with one mismatch per 8 compared bases (an N
/// in the read mismatches). It may start up to 4 bases before the read (dimers often lose the adapter's first
/// base), which keeps nothing. Adapters are used up to 32 bases, compared at once.
fn adapter_at(p: &Packed, n: usize, a: &[u8], end: isize) -> Option<usize> {
    let al = a.len().min(32);
    if al < 4 {
        return None;
    }
    let ap = a[..al].iter().enumerate().fold(0u64, |x, (i, &b)| x | ((CODE[b as usize] as u64 & 3) << (2 * i)));
    let start: isize = match al {
        16.. => -4,
        12.. => -3,
        8.. => -2,
        _ => 0,
    };
    (start..end)
        .find(|&s| {
            let (q, off) = (s.max(0) as usize, (-s).max(0) as usize);
            let cmp = (n - q + off).min(al);
            let (w, nm) = p.win(q);
            let d = (ap >> (2 * off)) ^ w;
            ((((d | d >> 1) & LO) | nm) & bases(cmp - off)).count_ones() as usize <= cmp / 8
        })
        .map(|s| s.max(0) as usize)
}

/// `adapter_at` over a whole single read (fastp: the adapter must show at least 5 bases)
pub fn adapter_pos(s: &[u8], a: &[u8]) -> Option<usize> {
    adapter_at(&Packed::of(s), s.len(), a, s.len() as isize - 4)
}

/// What a pair (`r2` empty: single-end) keeps.
pub fn cut(r1: &[u8], r2: &[u8], c: &TrimCfg) -> Cut {
    let mut x = Cut { l: [r1.len(), r2.len()], why: 0, insert: None };
    if c.polyg {
        for (m, s) in [r1, r2].into_iter().enumerate() {
            let k = polyg_keep(s);
            if k < s.len() {
                x.l[m] = k;
                x.why |= POLYG;
            }
        }
    }
    let (s1, s2) = (&r1[..x.l[0]], &r2[..x.l[1]]);
    if !r2.is_empty()
        && let Some(l) = insert_len(s1, s2)
    {
        x.l = [l, l];
        x.why |= OVERLAP;
        x.insert = Some(l);
        return x;
    }
    // each mate's adapter start by fastp's rule (>= 5 bases shown); in a pair it is taken when PE_REQ bases show,
    // or when both mates show it at the same position (a fragment the overlap missed for its mismatches)
    let ss = [s1, s2];
    let p = [0, 1].map(|m| (c.adapter[m].len() >= 4).then(|| adapter_at(&Packed::of(ss[m]), ss[m].len(), &c.adapter[m], ss[m].len() as isize - 4)).flatten());
    let both = p[0].is_some() && p[0] == p[1];
    for m in 0..2 {
        if let Some(q) = p[m]
            && (r2.is_empty() || both || ss[m].len() - q >= PE_REQ)
        {
            x.l[m] = q;
            x.why |= ADAPTER;
        }
    }
    x
}

/// fastp's filter of one trimmed read (a pair fails when a mate does).
pub fn fail(seq: &[u8], qual: &[u8]) -> Option<Fail> {
    let lowq = qual.iter().filter(|&&q| q < QUAL_MIN).count();
    let nb = seq.iter().filter(|&&b| b == b'N' || b == b'n').count();
    if lowq * 100 > LOWQ_PCT * seq.len() {
        Some(Fail::Quality)
    } else if nb > N_MAX {
        Some(Fail::NBase)
    } else if seq.len() < LEN_MIN {
        Some(Fail::Length)
    } else {
        None
    }
}

/// The adapters of a run, from its first DETECT pairs (`r2` empty: single-end). Pairs: per mate, the base
/// consensus of what follows the fragment in the pairs that read through it (fastp's detect_adapter_for_pe
/// finds the same sequence by k-mer counts). Single-end: the kit whose first 12 bases occur most often, in at
/// least 1 of 10,000 reads.
pub fn detect<'a>(pairs: impl Iterator<Item = (&'a [u8], &'a [u8])>) -> TrimCfg {
    const TAILS: usize = 50;
    const MAX_LEN: usize = 32;
    let mut tails: [Vec<&[u8]>; 2] = [vec![], vec![]];
    let (mut n, mut kit) = (0usize, [0usize; KITS.len()]);
    for (r1, r2) in pairs {
        n += 1;
        if r2.is_empty() {
            for (k, a) in KITS.iter().enumerate() {
                kit[k] += r1.windows(12).any(|w| w == &a[..12]) as usize;
            }
        } else if let Some(l) = insert_len(&r1[..polyg_keep(r1)], &r2[..polyg_keep(r2)]) {
            tails[0].push(&r1[l..]);
            tails[1].push(&r2[l..]);
        }
    }
    let consensus = |t: &[&[u8]]| -> Vec<u8> {
        let mut a = vec![];
        while a.len() < MAX_LEN {
            let i = a.len();
            let mut cnt = [0usize; 4];
            for s in t.iter().filter(|s| s.len() > i) {
                if let Some(c) = crate::enc(s[i]) {
                    cnt[c as usize] += 1;
                }
            }
            let tot: usize = cnt.iter().sum();
            let (b, &top) = cnt.iter().enumerate().max_by_key(|x| x.1).unwrap();
            if tot < TAILS || top * 5 < tot * 4 {
                break;
            }
            a.push(b"ACGT"[b]);
        }
        if a.len() < 12 { vec![] } else { a }
    };
    let mut c = TrimCfg { polyg: true, ..Default::default() };
    if tails[0].len() >= TAILS {
        c.adapter = [consensus(&tails[0]), consensus(&tails[1])];
    } else if let Some((k, &m)) = kit.iter().enumerate().max_by_key(|x| x.1)
        && m >= 10.max(n / 10_000)
    {
        c.adapter[0] = KITS[k].to_vec();
    }
    c
}

/// Tallies of trimming (and, for `hesjc fq`, filtering).
#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub pairs: u64,
    /// pairs cut for each reason (a pair may count under several)
    pub polyg: u64,
    pub overlap: u64,
    pub adapter: u64,
    /// pairs dropped by the filters, by the first failing mate's reason (Quality, NBase, Length)
    pub fail: [u64; 3],
    pub bases_in: u64,
    pub bases_out: u64,
    /// fragments found by the overlap: count by length
    pub insert: Vec<u64>,
}

impl Stats {
    pub fn add(&mut self, c: &Cut, len: [usize; 2]) {
        self.pairs += 1;
        self.polyg += (c.why & POLYG != 0) as u64;
        self.overlap += (c.why & OVERLAP != 0) as u64;
        self.adapter += (c.why & ADAPTER != 0) as u64;
        self.bases_in += (len[0] + len[1]) as u64;
        self.bases_out += (c.l[0] + c.l[1]) as u64;
        if let Some(l) = c.insert {
            if self.insert.len() <= l {
                self.insert.resize(l + 1, 0);
            }
            self.insert[l] += 1;
        }
    }
    pub fn line(&self) -> String {
        let pct = |x: u64| 100.0 * x as f64 / self.pairs.max(1) as f64;
        format!(
            "pairs {} cut: poly(G) {:.2}% overlap {:.2}% adapter {:.2}%; failed {:.2}%; bases kept {:.2}%",
            self.pairs,
            pct(self.polyg),
            pct(self.overlap),
            pct(self.adapter),
            pct(self.fail.iter().sum()),
            100.0 * self.bases_out as f64 / self.bases_in.max(1) as f64
        )
    }
    /// `PREFIX.trim.csv` (item,value) and `PREFIX.insert.csv` (length,pairs)
    pub fn write(&self, c: &TrimCfg, prefix: &std::path::Path) -> std::io::Result<()> {
        use std::fmt::Write;
        let with = |e: &str| std::path::PathBuf::from(format!("{}{e}", prefix.display()));
        let a = |m: usize| String::from_utf8_lossy(&c.adapter[m]).into_owned();
        let mut s = String::from("item,value\n");
        for (k, v) in [
            ("pairs", self.pairs.to_string()),
            ("cut_polyg", self.polyg.to_string()),
            ("cut_overlap", self.overlap.to_string()),
            ("cut_adapter", self.adapter.to_string()),
            ("fail_quality", self.fail[0].to_string()),
            ("fail_n", self.fail[1].to_string()),
            ("fail_length", self.fail[2].to_string()),
            ("bases_in", self.bases_in.to_string()),
            ("bases_out", self.bases_out.to_string()),
            ("adapter_r1", a(0)),
            ("adapter_r2", a(1)),
        ] {
            let _ = writeln!(s, "{k},{v}");
        }
        std::fs::write(with(".trim.csv"), s)?;
        let mut h = String::from("length,pairs\n");
        for (l, &v) in self.insert.iter().enumerate().filter(|x| *x.1 > 0) {
            let _ = writeln!(h, "{l},{v}");
        }
        std::fs::write(with(".insert.csv"), h)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
#[inline]
    fn comp(b: u8) -> u8 {
        match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        }
    }
    fn slow(s: &[u8], a: &[u8]) -> Option<usize> {
        let (n, al) = (s.len() as isize, a.len().min(32) as isize);
        let start = match al {
            16.. => -4,
            12.. => -3,
            8.. => -2,
            _ => 0,
        };
        (start..n - 4)
            .find(|&p| {
                let cmp = (n - p).min(al);
                (0.max(-p)..cmp).filter(|&i| a[i as usize] != s[(i + p) as usize]).count() as isize <= cmp / 8
            })
            .map(|p| p.max(0) as usize)
    }
    fn slow_insert(r1: &[u8], r2: &[u8]) -> Option<usize> {
        let n = r1.len().min(r2.len());
        let l = (OV_MIN..=n).rev().find(|&l| {
            (0..l.min(OV_CMP)).filter(|&i| {
                let (a, b) = (r1[i], comp(r2[l - 1 - i]));
                a != b && a != b'N' && b != b'N'
            })
            .count()
                <= OV_DIFF.min(l / 5)
        })?;
        (l < n).then_some(l)
    }
    #[test]
    fn packed_insert_len() {
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..100_000 {
            let f = 20 + (rnd() % 200) as usize;
            let frag: Vec<u8> = (0..f).map(|_| b"ACGTN"[(rnd() % 41 / 10) as usize]).collect();
            let n = 25 + (rnd() % 130) as usize;
            let tail = |s: &mut Vec<u8>, rnd: &mut dyn FnMut() -> u64| {
                while s.len() < n {
                    s.push(b"ACGT"[(rnd() % 4) as usize]);
                }
                s.truncate(n);
            };
            let mut r1 = frag.clone();
            let mut r2: Vec<u8> = frag.iter().rev().map(|&b| comp(b)).collect();
            for s in [&mut r1, &mut r2] {
                tail(s, &mut rnd);
                for _ in 0..rnd() % 4 {
                    let i = (rnd() % n as u64) as usize;
                    s[i] = b"ACGT"[(rnd() % 4) as usize];
                }
            }
            assert_eq!(insert_len(&r1, &r2), slow_insert(&r1, &r2));
        }
    }
    /// cost of `cut` per pair on real reads: HESJC_TRIM_BENCH=R1.fq.gz,R2.fq.gz cargo test bench_cut -- --nocapture
    #[test]
    fn bench_cut() {
        let Ok(v) = std::env::var("HESJC_TRIM_BENCH") else { return };
        use std::io::BufRead;
        let rd = |p: &str| -> Vec<Vec<u8>> { he_zip::open(p).unwrap().lines().skip(1).step_by(4).take(1_000_000).map(|l| l.unwrap().into_bytes()).collect() };
        let (a, b) = v.split_once(',').unwrap();
        let (r1, r2) = (rd(a), rd(b));
        let c = detect(r1.iter().zip(&r2).take(200_000).map(|(x, y)| (&x[..], &y[..])));
        let t = std::time::Instant::now();
        let n: usize = r1.iter().zip(&r2).map(|(x, y)| cut(x, y, &c).l[0]).sum();
        let ns = t.elapsed().as_nanos() as f64 / r1.len() as f64;
        let t = std::time::Instant::now();
        let k: usize = r1.iter().zip(&r2).map(|(x, y)| insert_len(x, y).unwrap_or(0)).sum();
        eprintln!("cut {ns:.0} ns/pair, insert_len {:.0} ns/pair ({n} {k})", t.elapsed().as_nanos() as f64 / r1.len() as f64);
    }
    #[test]
    fn packed_adapter_pos() {
        let a = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTC";
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..200_000 {
            let n = 20 + (rnd() % 140) as usize;
            let mut s: Vec<u8> = (0..n).map(|_| b"ACGTN"[(rnd() % 41 / 10) as usize]).collect();
            let p = (rnd() % n as u64) as usize;
            for (i, &b) in a.iter().enumerate().take(n - p) {
                s[p + i] = if rnd() % 10 == 0 { b"ACGT"[(rnd() % 4) as usize] } else { b };
            }
            assert_eq!(adapter_pos(&s, a), slow(&s, a), "{}", String::from_utf8_lossy(&s));
        }
    }
}
