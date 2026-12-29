//! The cDNA inserts of Nanopore cDNA-PCR reads.
//!
//! A read is adapter, barcode, SSP (the strand-switch primer), the cDNA in sense, poly(A), the reverse complement of
//! VNP (the poly(T) primer), barcode; or the reverse complement of all this. The primers therefore give both the ends
//! of the insert and its orientation. They are searched in the whole read by edit distance: strictly inside it (a hit
//! there is a fusion of two molecules, which is split), loosely near its ends, where one is expected.
//! A primer opens an insert (SSP, VNP, read forward) or closes it (their reverse complements), so a closing primer is
//! an opening one of the reversed read and one search serves both.
//! Reads without primers (direct RNA, trimmed before) stay whole; their tail still tells the orientation.

/// SSP and VNP, without the T/G run (strand switch) and the poly(T) that follow them
const PRIMERS: [&[u8; 22]; 2] = [b"TTTCTGTTGGTGCTGATATTGC", b"ACTTGCCTGTCGCTCTATCTTC"];
/// edits allowed within END bases of the end the primer belongs to, where no better hit is (chance ~1e-2 per read), and
/// elsewhere (~1e-4)
const EDITS: [u32; 2] = [5, 3];
const END: usize = 200;
/// shortest insert written
pub const LEN_MIN: usize = 50;
/// a start of the read without its primer, before an opening primer: kept when longer than adapter and barcode can be
const OUTER_MAX: usize = 250;
/// shortest tail: next to VNP, and alone (then it tells the orientation)
const TAIL: [usize; 2] = [6, 12];

pub struct Insert {
    /// in the transcript's sense when `ori` is + (sequenced so) or - (turned); `?`: as sequenced
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub ori: u8,
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' | b'U' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Opening primers of `s`: (first base after the primer, which one), by Myers' bit-parallel edit distance of the whole
/// primer ending at each base; of hits closer than a primer's length the best stays.
fn openers(s: &[u8]) -> Vec<(usize, usize)> {
    let mut hits: Vec<(usize, usize, u32)> = vec![];
    for (w, p) in PRIMERS.iter().enumerate() {
        let m = p.len();
        let mut peq = [0u64; 256];
        p.iter().enumerate().for_each(|(i, &b)| peq[b as usize] |= 1 << i);
        let (mut vp, mut vn, mut d) = ((1u64 << m) - 1, 0u64, m as u32);
        for (i, &b) in s.iter().enumerate() {
            let x = peq[b as usize] | vn;
            let d0 = ((x & vp).wrapping_add(vp) ^ vp) | x;
            let (hp, hn) = (vn | !(d0 | vp), vp & d0);
            d = d + (hp >> (m - 1) & 1) as u32 - (hn >> (m - 1) & 1) as u32;
            // the first row stays 0: the primer may start anywhere
            let (hp, hn) = (hp << 1, hn << 1);
            vp = hn | !(d0 | hp);
            vn = hp & d0;
            if d <= EDITS[(i >= END) as usize] {
                hits.push((i + 1, w, d));
            }
        }
    }
    hits.sort_unstable();
    let mut v: Vec<(usize, usize, u32)> = vec![];
    for h in hits {
        match v.last_mut() {
            Some(l) if h.0 - l.0 < PRIMERS[0].len() => {
                if h.2 < l.2 {
                    *l = h
                }
            }
            _ => v.push(h),
        }
    }
    // near the start a loose hit counts only where no strict one is, and then the best alone
    let loose = |h: &(usize, usize, u32)| h.2 > EDITS[1];
    let best = if v.iter().any(|h| h.0 <= END && !loose(h)) { None } else { v.iter().filter(|h| loose(h)).min_by_key(|h| h.2).copied() };
    v.into_iter().filter(|h| !loose(h) || Some(*h) == best).map(|h| (h.0, h.1)).collect()
}

/// length of the run of `base` that `s` starts with, errors allowed (+1 / -3, given up 9 below the best)
fn run<'a>(s: impl Iterator<Item = &'a u8>, base: u8) -> usize {
    let (mut sc, mut best, mut at) = (0i32, 0i32, 0);
    for (i, &b) in s.enumerate() {
        sc += if b == base { 1 } else { -3 };
        if sc > best {
            (best, at) = (sc, i + 1);
        }
        if sc < best - 9 {
            break;
        }
    }
    at
}

/// The inserts of a read, in its order.
pub fn inserts(s: &[u8], q: &[u8]) -> Vec<Insert> {
    let n = s.len();
    // cuts: (position, opens, primer); the part between two cuts is an insert, or what lies between two molecules
    let mut cuts: Vec<(usize, bool, usize)> = openers(s).into_iter().map(|(p, w)| (p, true, w)).collect();
    cuts.extend(openers(&revcomp(s)).into_iter().map(|(p, w)| (n - p, false, w)));
    cuts.sort_unstable();
    let bound = |i: usize| cuts.get(i).copied();
    let mut out = vec![];
    for i in 0..=cuts.len() {
        let (l, r) = (i.checked_sub(1).and_then(bound), bound(i));
        let a = l.map_or(0, |c| c.0);
        // an opening primer lies before its position
        let b = r.map_or(n, |c| if c.1 { c.0.saturating_sub(PRIMERS[0].len()) } else { c.0 });
        let inside = match (l, r) {
            (Some(l), _) => l.1,
            (None, Some(r)) if r.1 => b > OUTER_MAX,
            _ => true,
        };
        if !inside || b < a + LEN_MIN {
            continue;
        }
        let (mut a, mut b) = (a, b);
        // SSP opens and VNP closes a sense insert; the other way round it is reversed
        let l = l.map(|c| c.2 == 0);
        let r = r.filter(|c| !c.1).map(|c| c.2 == 1);
        let mut sense = match (l, r) {
            (Some(x), Some(y)) => (x == y).then_some(x),
            (x, y) => x.or(y),
        };
        let tail = |sense: bool, a: usize, b: usize| if sense { run(s[a..b].iter().rev(), b'A') } else { run(s[a..b].iter(), b'T') };
        if sense.is_none() {
            sense = match (tail(true, a, b) >= TAIL[1], tail(false, a, b) >= TAIL[1]) {
                (true, false) => Some(true),
                (false, true) => Some(false),
                _ => None,
            };
        }
        // the strand switch's T and G run, inside SSP
        let switch = |it: &mut dyn Iterator<Item = &u8>, t: u8, g: u8| it.take(5).enumerate().take_while(|&(i, &x)| x == g || i == 0 && x == t).count();
        if l == Some(true) {
            a += switch(&mut s[a..b].iter(), b'T', b'G');
        }
        if r == Some(false) {
            b -= switch(&mut s[a..b].iter().rev(), b'A', b'C');
        }
        if let Some(x) = sense {
            let t = tail(x, a, b);
            let primed = if x { r == Some(true) } else { l == Some(false) };
            if t >= TAIL[!primed as usize] {
                if x { b -= t } else { a += t }
            }
        }
        if b < a + LEN_MIN {
            continue;
        }
        let (sq, ql) = (&s[a..b], &q[a..b]);
        out.push(match sense {
            Some(false) => Insert { seq: revcomp(sq), qual: ql.iter().rev().copied().collect(), ori: b'-' },
            x => Insert { seq: sq.to_vec(), qual: ql.to_vec(), ori: if x.is_some() { b'+' } else { b'?' } },
        });
    }
    out
}

/// Tallies of `inserts`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stats {
    pub reads: u64,
    /// reads with no insert of LEN_MIN bases, and with more than one
    pub empty: u64,
    pub fused: u64,
    /// inserts sequenced in sense, reversed, not known
    pub ori: [u64; 3],
    pub bases_in: u64,
    pub bases_out: u64,
}

impl Stats {
    pub fn add(&mut self, len: usize, v: &[Insert]) {
        self.reads += 1;
        self.empty += v.is_empty() as u64;
        self.fused += (v.len() > 1) as u64;
        self.bases_in += len as u64;
        for x in v {
            self.ori[b"+-?".iter().position(|&o| o == x.ori).unwrap()] += 1;
            self.bases_out += x.seq.len() as u64;
        }
    }
    pub fn merge(&mut self, o: &Stats) {
        self.reads += o.reads;
        self.empty += o.empty;
        self.fused += o.fused;
        (0..3).for_each(|i| self.ori[i] += o.ori[i]);
        self.bases_in += o.bases_in;
        self.bases_out += o.bases_out;
    }
    pub fn line(&self) -> String {
        let n: u64 = self.ori.iter().sum();
        let pct = |x: u64, n: u64| 100.0 * x as f64 / n.max(1) as f64;
        format!(
            "reads {} without insert {:.2}% fused {:.2}%; inserts {n}: sense {:.2}% reversed {:.2}% unknown {:.2}%, mean {:.0} nt; bases kept {:.2}%",
            self.reads,
            pct(self.empty, self.reads),
            pct(self.fused, self.reads),
            pct(self.ori[0], n),
            pct(self.ori[1], n),
            pct(self.ori[2], n),
            self.bases_out as f64 / n.max(1) as f64,
            pct(self.bases_out, self.bases_in)
        )
    }
    /// `PREFIX.trim.csv` (item,value)
    pub fn write(&self, prefix: &std::path::Path) -> std::io::Result<()> {
        let v = [
            ("reads", self.reads),
            ("reads_empty", self.empty),
            ("reads_fused", self.fused),
            ("inserts_sense", self.ori[0]),
            ("inserts_reversed", self.ori[1]),
            ("inserts_unknown", self.ori[2]),
            ("bases_in", self.bases_in),
            ("bases_out", self.bases_out),
        ];
        let s = v.iter().fold(String::from("item,value\n"), |s, (k, v)| s + &format!("{k},{v}\n"));
        std::fs::write(format!("{}.trim.csv", prefix.display()), s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const CDNA: &[u8] = b"CATTACCAGCTTGACCGTATCGGCATCTAGGCTTACGCATCGATCCGTTAGCACTGACCTGATCGGCTC";
    fn molecule(cdna: &[u8]) -> Vec<u8> {
        let outer = b"TACTTCGTTCAGTTAGGTGTTTAACCGCCTACCGTGACAACTAGGCACAGCGAGTCTTGG";
        [outer, &PRIMERS[0][..], b"TGGG", cdna, &[b'A'; 25], &revcomp(PRIMERS[1]), &revcomp(outer)].concat()
    }
    #[test]
    fn both_strands_give_the_same_insert() {
        let m = molecule(CDNA);
        for (s, ori) in [(m.clone(), b'+'), (revcomp(&m), b'-')] {
            let v = inserts(&s, &vec![b'5'; s.len()]);
            assert_eq!((v.len(), v[0].ori), (1, ori));
            assert_eq!(v[0].seq, CDNA);
        }
    }
    #[test]
    fn fused_molecules_are_split_and_errors_forgiven() {
        let mut m = molecule(CDNA);
        // two errors in SSP: a base read wrong, one left out
        m[65] = b'A';
        m.remove(75);
        let s = [m, revcomp(&molecule(CDNA))].concat();
        let v = inserts(&s, &vec![b'5'; s.len()]);
        assert_eq!(v.iter().map(|x| x.ori).collect::<Vec<_>>(), b"+-");
        assert!(v.iter().all(|x| x.seq == CDNA));
    }
    #[test]
    fn reads_without_primers_stay_whole() {
        let v = inserts(CDNA, &[b'5'; CDNA.len()]);
        assert!(v.len() == 1 && v[0].ori == b'?' && v[0].seq == CDNA);
    }
}
