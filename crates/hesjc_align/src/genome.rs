//! Genome matching: barriers (N runs, contig starts), 32-base word comparisons, sample variants.

use crate::Index;
use anyhow::Result;

/// up to 32 base codes packed low-first into a u64
#[inline]
pub(crate) fn pack(v: &[u8]) -> u64 {
    v.iter().rev().fold(0u64, |w, &b| (w << 2) | b as u64)
}
#[inline]
pub(crate) fn mask(k: usize) -> u64 {
    if k >= 32 { !0 } else { (1u64 << (2 * k)) - 1 }
}

const LBIN: u32 = 16;

/// Genome with match barriers (N runs, contig starts).
pub struct Ref<'a> {
    pub ix: &'a Index,
    pub(crate) nruns: Vec<(u32, u32)>,
    pub(crate) cstarts: Vec<u32>,
    pub(crate) len: u32,
    /// (last barrier at or below, first above) of every position of a 64 kb bin; (1, 0): the bin holds a barrier
    pub(crate) lims: Vec<(u32, u32)>,
    /// sample variants accepted as matches: position -> bit mask of accepted read bases
    pub var: he_hash::AHashMap<u32, u8>,
    /// hit lists of costly seed windows (off until the run sets a budget)
    pub wmemo: crate::wmemo::WinMemo,
}

impl<'a> Ref<'a> {
    pub fn new(ix: &'a Index) -> Result<Self> {
        let nruns = ix.nruns().to_vec();
        let cstarts = ix.meta.contigs.iter().map(|c| c.start as u32).collect();
        let mut r = Ref { ix, nruns, cstarts, len: ix.meta.genome_len as u32, lims: vec![], var: Default::default(), wmemo: crate::wmemo::WinMemo::new(0) };
        // the last, partial bin is left to the search
        r.lims = (0..r.len >> LBIN)
            .map(|b| {
                let (a, z) = (b << LBIN, (b + 1) << LBIN);
                let hi = r.fwd_search(a);
                if hi >= z { (r.bwd_search(a + 1), hi) } else { (1, 0) }
            })
            .collect();
        Ok(r)
    }
    /// The reference of the `.sjc` allele counts, from the index (no fasta read again): a byte per base (0..3, 4 inside N runs), a
    /// sequence per contig, named and fingerprinted as the fasta the index was built from.
    pub fn allele_ref(&self, o: &hesjc_scan::SnpOpts) -> hesjc_scan::Genome {
        use he_par::prelude::*;
        let cs = &self.ix.meta.contigs;
        let seqs: Vec<Vec<u8>> = cs
            .par()
            .map(|c| {
                let (a, n) = (c.start as usize, c.len as usize);
                let mut v: Vec<u8> = (a..a + n).map(|i| self.ix.base(i) as u8).collect();
                let k = self.nruns.partition_point(|r| (r.1 as usize) <= a);
                for &(s, e) in self.nruns[k..].iter().take_while(|r| (r.0 as usize) < a + n) {
                    v[(s as usize).max(a) - a..(e as usize).min(a + n) - a].fill(4);
                }
                v
            })
            .collect();
        let lens: Vec<String> = cs.iter().map(|c| c.len.to_string()).collect();
        let fp = hesjc_sjc::alleles::ref_fp_of(cs.iter().zip(&lens).map(|(c, l)| (c.name.as_str(), l.as_str())));
        let fasta = std::path::Path::new(&self.ix.meta.fasta).file_name().map_or(String::new(), |x| x.to_string_lossy().into_owned());
        hesjc_scan::Genome::of(seqs, o, &fasta, fp)
    }
    #[inline]
    pub(crate) fn var_ok(&self, p: u32, b: u8) -> bool {
        self.var.get(&p).is_some_and(|&m| (m >> b) & 1 == 1)
    }
    /// match length of s[q..] against genome[g..]; sample variants count as matches
    pub(crate) fn fwd(&self, s: &[u8], q: usize, g: u32) -> usize {
        let mut t = self.fwd0(s, q, g);
        if self.var.is_empty() || g >= self.len {
            return t;
        }
        let lim = self.fwd_limit(g);
        while q + t < s.len() && g + (t as u32) < lim && self.var_ok(g + t as u32, s[q + t]) {
            t += 1 + self.fwd0(s, q + t + 1, g + t as u32 + 1);
        }
        t
    }
    /// match length of s[..q] backwards against genome[..g]; sample variants count as matches
    pub(crate) fn bwd(&self, s: &[u8], q: usize, g: u32) -> usize {
        let mut t = self.bwd0(s, q, g);
        if self.var.is_empty() {
            return t;
        }
        let lim = self.bwd_limit(g);
        while t < q && g - (t as u32) > lim && self.var_ok(g - t as u32 - 1, s[q - t - 1]) {
            t += 1 + self.bwd0(s, q - t - 1, g - t as u32 - 1);
        }
        t
    }
    #[inline]
    pub(crate) fn b(&self, g: u32) -> u8 {
        self.ix.base(g as usize) as u8
    }
    /// The sites p of lo..=hi with a splice motif, ascending, as (p, + strand): donors (GT + / CT - at p, p + 1) or acceptors (AG + /
    /// AC - at p - 2, p - 1); 32 positions per comparison.
    #[inline]
    pub(crate) fn motifs(&self, lo: u32, hi: u32, donor: bool, mut f: impl FnMut(u32, bool)) {
        let (mut p, end) = (if donor { lo } else { lo.max(2) } as usize, hi as usize + 1);
        while p < end {
            let k = (end - p).min(32);
            // x: the base that tells the strand (G + / C -); y: the fixed one (T of a donor, A of an acceptor) as both bits set
            let (x, y) = if donor { (self.ix.word(p), self.ix.word(p + 1)) } else { (self.ix.word(p - 1), !self.ix.word(p - 2)) };
            let mut hit = (x ^ (x >> 1)) & y & (y >> 1) & 0x5555_5555_5555_5555 & mask(k);
            while hit != 0 {
                let t = hit.trailing_zeros();
                f((p + t as usize / 2) as u32, (x >> (t + 1)) & 1 == 1);
                hit &= hit - 1;
            }
            p += k;
        }
    }
    /// is there a motif of the strand in lo..=hi (`motifs`)
    pub(crate) fn has_motif(&self, lo: u32, hi: u32, donor: bool, plus: bool) -> bool {
        let mut any = false;
        self.motifs(lo, hi, donor, |_, x| any |= x == plus);
        any
    }
    /// first position >= g that may not be matched
    #[inline]
    pub(crate) fn fwd_limit(&self, g: u32) -> u32 {
        match self.lims.get((g >> LBIN) as usize) {
            Some(&(lo, hi)) if lo <= hi => hi,
            _ => self.fwd_search(g),
        }
    }
    fn fwd_search(&self, g: u32) -> u32 {
        let i = self.nruns.partition_point(|r| r.1 <= g);
        if i < self.nruns.len() && self.nruns[i].0 <= g {
            return g;
        }
        let ns = self.nruns.get(i).map_or(self.len, |r| r.0);
        let c = self.cstarts.partition_point(|&s| s <= g);
        let ce = self.cstarts.get(c).copied().unwrap_or(self.len);
        ns.min(ce)
    }
    /// lowest position that may be matched going left from g (exclusive end g)
    #[inline]
    pub(crate) fn bwd_limit(&self, g: u32) -> u32 {
        if g == 0 {
            return 0;
        }
        match self.lims.get(((g - 1) >> LBIN) as usize) {
            Some(&(lo, hi)) if lo <= hi => lo,
            _ => self.bwd_search(g),
        }
    }
    fn bwd_search(&self, g: u32) -> u32 {
        let c = self.cstarts.partition_point(|&s| s < g);
        let cs = self.cstarts[c - 1];
        let i = self.nruns.partition_point(|r| r.1 < g);
        if i < self.nruns.len() && self.nruns[i].0 < g {
            return g;
        }
        let prev_end = if i > 0 { self.nruns[i - 1].1 } else { 0 };
        cs.max(prev_end)
    }
    /// exact match length of s[q..] against genome[g..], 32 bases per comparison
    pub(crate) fn fwd0(&self, s: &[u8], q: usize, g: u32) -> usize {
        if g >= self.len {
            return 0;
        }
        let lim = (s.len() - q).min((self.fwd_limit(g) - g) as usize);
        let mut i = 0;
        while i < lim {
            let k = (lim - i).min(32);
            let rw = pack(&s[q + i..q + i + k]);
            let x = (rw ^ self.ix.word(g as usize + i)) & mask(k);
            if x != 0 {
                return i + (x.trailing_zeros() / 2) as usize;
            }
            i += k;
        }
        lim
    }
    /// exact match length of s[..q] (backwards) against genome[..g], 32 bases per comparison
    pub(crate) fn bwd0(&self, s: &[u8], q: usize, g: u32) -> usize {
        let lim = q.min((g - self.bwd_limit(g)) as usize);
        let mut i = 0;
        while i < lim {
            let k = (lim - i).min(32);
            let rw = pack(&s[q - i - k..q - i]);
            let x = (rw ^ self.ix.word(g as usize - i - k)) & mask(k);
            if x != 0 {
                return i + ((x << (64 - 2 * k)).leading_zeros() / 2) as usize;
            }
            i += k;
        }
        lim
    }
    /// (code, valid length) of g[a..a+16]
    pub(crate) fn code_after(&self, a: u32) -> (u32, u8) {
        let v = (self.fwd_limit(a).saturating_sub(a)).min(16) as usize;
        let mut c = 0u32;
        for i in 0..16 {
            c = (c << 2) | if i < v { self.b(a + i as u32) as u32 } else { 0 };
        }
        (c, v as u8)
    }
    /// (code, valid length) of g[e-16..e]
    pub(crate) fn code_before(&self, e: u32) -> (u32, u8) {
        let v = (e - self.bwd_limit(e)).min(16) as usize;
        let mut c = 0u32;
        for i in 0..16 {
            let k = 16 - i; // base e-k
            c = (c << 2) | if k <= v { self.b(e - k as u32) as u32 } else { 0 };
        }
        (c, v as u8)
    }
}
