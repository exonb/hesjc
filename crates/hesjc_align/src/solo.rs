//! 10x 3' single-cell libraries (`--solo`): read 1 holds the cell barcode and the UMI, read 2 the cDNA, mapped as a single-end
//! read. Read 1 travels with its read as a block of BAM tags of fixed length at the end of the record; when the sorted records
//! leave the sort every barcode has been counted, so barcodes and UMIs are corrected there (`resolve`) and written as CB / UB, for the
//! `.ssjc` and the BAM alike. No second pass over the reads, no BAM in between.
//!
//! The rules are STARsolo's (and Cell Ranger's), so that the counts compare:
//! - barcode: on the list, or one substitution (or its one N) away from it, taken when its posterior is >= 0.975 with the exact counts
//!   (+ 1) as prior and the base quality as the error (`1MM_multi_Nbase_pseudocounts`);
//! - UMI: no N, not one base throughout; of the UMIs of a barcode and gene, one a substitution away from one with more reads is that
//!   one (`1MM_CR`); a UMI on several genes of a barcode counts for the one with most reads, for none when tied (`MultiGeneUMI_CR`).

use crate::loci::Annot;
use crate::reads::Pair;
use anyhow::{Context, Result, bail, ensure};
use std::io::BufRead;
use std::path::Path;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

/// barcode length, 16 bases in all chemistries taken: a u32 code
const CB: usize = 16;
/// no barcode / no gene / no UMI
const NONE: u32 = u32::MAX;
/// what stands before the raw strings in a block: the tags `xc` (index in the list when exact) and `xg` (gene), both u32
const HEAD: usize = 14;
/// template switch oligo, read into at the start of read 2 when the cDNA is short of it
const TSO: &[u8] = b"AAGCAGTGGTATCAACGCAGAGTACATGGG";
/// bases of the oligo a read must show
const TSO_MIN: usize = 12;

/// The barcodes of a chemistry, as sorted codes with a directory over their first 8 bases.
struct List {
    codes: Vec<u32>,
    dir: Vec<u32>,
}

/// 2-bit code of `s` (first base highest); None with a base other than ACGT
fn code(s: &[u8]) -> Option<u32> {
    s.iter().try_fold(0u32, |c, &b| Some((c << 2) | crate::enc(b)? as u32))
}

fn letters(c: u32, n: usize, out: &mut Vec<u8>) {
    out.extend((0..n).rev().map(|i| b"ACGT"[(c >> (2 * i)) as usize & 3]));
}

impl List {
    fn read(path: &Path) -> Result<List> {
        let mut codes = vec![];
        for l in he_zip::open(path).with_context(|| format!("opening {}", path.display()))?.lines() {
            let l = l?;
            // one a line, maybe with a suffix (-1) or more columns
            let b = l.split(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
            if !b.is_empty() {
                ensure!(b.len() == CB, "{}: barcode {b} is not {CB} bases long", path.display());
                codes.push(code(b.as_bytes()).with_context(|| format!("{}: barcode {b}", path.display()))?);
            }
        }
        ensure!(!codes.is_empty(), "{}: no barcodes", path.display());
        he_par::global().sort_unstable(&mut codes);
        codes.dedup();
        let mut dir = vec![0u32; (1 << 16) + 1];
        codes.iter().for_each(|c| dir[(c >> 16) as usize + 1] += 1);
        (1..dir.len()).for_each(|i| dir[i] += dir[i - 1]);
        Ok(List { codes, dir })
    }
    fn find(&self, c: u32) -> Option<u32> {
        let (a, z) = (self.dir[(c >> 16) as usize] as usize, self.dir[(c >> 16) as usize + 1] as usize);
        self.codes[a..z].binary_search(&c).ok().map(|i| (a + i) as u32)
    }
}

/// A read on a gene, with its barcode's index in the list.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Mol {
    cb: u32,
    gene: u32,
    umi: u32,
}

/// Molecules of a chunk of reads: those with an exact barcode, and the raw barcode and its qualities of the others.
#[derive(Default)]
pub struct Mols {
    exact: Vec<Mol>,
    odd: Vec<([u8; CB], [u8; CB], u32, u32)>,
}

pub struct Solo {
    umi: usize,
    list: List,
    /// reads with each barcode, exact
    exact: Vec<AtomicU32>,
    reads: AtomicU64,
    mols: Mutex<Mols>,
    /// (barcode, gene, UMI) -> the UMI it counts as (NONE: not counted), only those that change
    fix: OnceLock<he_hash::AHashMap<(u32, u32, u32), u32>>,
    /// the raw strings (CR CY UR UY) stay in the records
    raw: bool,
    /// cut the oligo and the poly(A) tail of read 2
    trim: bool,
    /// reads whose barcode was exact / corrected / neither
    seen: [AtomicU64; 3],
}

impl Solo {
    /// `chem`: 10xv3 (UMI of 12 bases, also v3.1) or 10xv2 (10); `list`: its barcodes, one a line; `raw`: keep CR CY UR UY; `trim`: cut the
    /// oligo and the poly(A) tail of read 2.
    pub fn new(chem: &str, list: &Path, raw: bool, trim: bool) -> Result<Solo> {
        let umi = match chem {
            "10xv3" => 12,
            "10xv2" => 10,
            _ => bail!("--solo {chem}: 10xv3 or 10xv2"),
        };
        let list = List::read(list)?;
        let exact = list.codes.iter().map(|_| AtomicU32::new(0)).collect();
        Ok(Solo { umi, list, exact, reads: AtomicU64::new(0), mols: Default::default(), fix: OnceLock::new(), raw, trim, seen: Default::default() })
    }

    /// bytes of a record's block
    fn block(&self) -> usize {
        HEAD + 2 * (CB + 4) + 2 * (self.umi + 4)
    }

    /// Read 1 into the block of the pair, read 2 (without oligo and poly(A) tail) in its place: a single-end read from here on.
    pub fn take(&self, p: &mut Pair) {
        let (r1, q1) = (std::mem::replace(&mut p.1, std::mem::take(&mut p.2)), std::mem::replace(&mut p.3, std::mem::take(&mut p.4)));
        if self.trim {
            let cut = tso(&p.1);
            if cut > 0 {
                (p.1.drain(..cut), p.3.drain(..cut));
            }
            let keep = crate::trim::poly_keep(&p.1, b'A');
            (p.1.truncate(keep), p.3.truncate(keep));
        }
        let n = CB + self.umi;
        let part = |s: &[u8], a: usize, z: usize, pad: u8| -> Vec<u8> { (a..z).map(|i| s.get(i).copied().unwrap_or(pad)).collect() };
        let (cr, ur) = (part(&r1, 0, CB, b'N'), part(&r1, CB, n, b'N'));
        let idx = code(&cr).and_then(|c| self.list.find(c));
        if let Some(i) = idx {
            self.exact[i as usize].fetch_add(1, Relaxed);
        }
        self.reads.fetch_add(1, Relaxed);
        let mut t = Vec::with_capacity(self.block());
        for (tag, x) in [(b"xcI", idx.unwrap_or(NONE)), (b"xgI", NONE)] {
            t.extend_from_slice(tag);
            t.extend_from_slice(&x.to_le_bytes());
        }
        for (tag, s) in [(b"CRZ", cr), (b"CYZ", part(&q1, 0, CB, b'!')), (b"URZ", ur), (b"UYZ", part(&q1, CB, n, b'!'))] {
            t.extend_from_slice(tag);
            t.extend_from_slice(&s);
            t.push(0);
        }
        p.5 = t;
    }

    /// (index of an exact barcode, gene, raw barcode, its qualities, UMI) of a block
    fn parse<'a>(&self, b: &'a [u8]) -> (u32, u32, &'a [u8], &'a [u8], &'a [u8]) {
        let u = |o: usize| u32::from_le_bytes(b[o..o + 4].try_into().unwrap());
        let (cr, cy) = (HEAD + 3, HEAD + CB + 7);
        let ur = HEAD + 2 * (CB + 4) + 3;
        (u(3), u(10), &b[cr..cr + CB], &b[cy..cy + CB], &b[ur..ur + self.umi])
    }

    /// the UMI's code; NONE with an N or one base throughout
    fn umi(&self, s: &[u8]) -> u32 {
        if s.iter().all(|b| b == &s[0]) { NONE } else { code(s).unwrap_or(NONE) }
    }

    /// A read counts for `gene`: into its block, and among the molecules.
    pub fn on_gene(&self, block: &mut [u8], gene: u32, m: &mut Mols) {
        block[10..14].copy_from_slice(&gene.to_le_bytes());
        let (cb, _, cr, cy, ur) = self.parse(block);
        let umi = self.umi(ur);
        if umi == NONE {
            return;
        }
        if cb != NONE {
            m.exact.push(Mol { cb, gene, umi });
        } else {
            m.odd.push((cr.try_into().unwrap(), cy.try_into().unwrap(), gene, umi));
        }
    }

    pub fn add(&self, m: Mols) {
        let mut a = self.mols.lock().unwrap();
        a.exact.extend(m.exact);
        a.odd.extend(m.odd);
    }

    /// The barcode of the list a raw one stands for (the counts must be final).
    fn correct(&self, cr: &[u8], cy: &[u8]) -> Option<u32> {
        let ns: Vec<usize> = (0..CB).filter(|&i| crate::enc(cr[i]).is_none()).collect();
        if ns.len() > 1 {
            return None;
        }
        let c = cr.iter().fold(0u32, |c, &b| (c << 2) | crate::enc(b).unwrap_or(0) as u32);
        let at = if ns.is_empty() { 0..CB } else { ns[0]..ns[0] + 1 };
        let (mut sum, mut top) = (0f64, (0f64, NONE));
        for i in at {
            let sh = 2 * (CB - 1 - i);
            let err = 10f64.powf(-(cy[i].saturating_sub(33) as f64) / 10.0);
            for b in 0..4u32 {
                let x = (c & !(3 << sh)) | (b << sh);
                if x == c && ns.is_empty() {
                    continue;
                }
                if let Some(k) = self.list.find(x) {
                    let w = (self.exact[k as usize].load(Relaxed) as f64 + 1.0) * err;
                    sum += w;
                    if w > top.0 {
                        top = (w, k);
                    }
                }
            }
        }
        (top.1 != NONE && top.0 >= 0.975 * sum).then_some(top.1)
    }

    /// All reads are mapped: the UMIs of every barcode and gene settled.
    pub fn settle(&self) {
        let Mols { exact: mut v, odd } = std::mem::take(&mut *self.mols.lock().unwrap());
        v.extend(he_par::map(&odd, |(cr, cy, gene, umi)| self.correct(cr, cy).map(|cb| Mol { cb, gene: *gene, umi: *umi })).into_iter().flatten());
        he_par::global().sort_unstable(&mut v);
        // pieces of whole barcodes
        let mut cuts = vec![0];
        while let Some(&a) = cuts.last().filter(|&&a| a < v.len()) {
            let mut z = (a + (1 << 16)).min(v.len());
            while z < v.len() && v[z].cb == v[z - 1].cb {
                z += 1;
            }
            cuts.push(z);
        }
        let parts = he_par::map_range(cuts.len() - 1, |i| {
            let mut out = vec![];
            v[cuts[i]..cuts[i + 1]].chunk_by(|a, b| a.cb == b.cb).for_each(|c| umis(c, self.umi, &mut out));
            out
        });
        let _ = self.fix.set(parts.into_iter().flatten().collect());
    }

    /// Sorted records (whole, each `[u32 size][body]` with its block at the end) with CB / UB in the block's place.
    pub fn resolve(&self, raw: Vec<u8>) -> Vec<u8> {
        let mut at = vec![];
        let mut o = 0;
        while o < raw.len() {
            at.push(o);
            o += 4 + u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
        }
        at.push(raw.len());
        let n = at.len() - 1;
        he_par::map_pieces(n, |rg| {
            let mut out = Vec::with_capacity(at[rg.end] - at[rg.start]);
            rg.for_each(|i| self.record(&raw[at[i] + 4..at[i + 1]], &mut out));
            out
        })
        .concat()
    }

    fn record(&self, r: &[u8], out: &mut Vec<u8>) {
        let (body, block) = r.split_at(r.len() - self.block());
        let (exact, gene, cr, cy, ur) = self.parse(block);
        let cb = if exact != NONE { exact } else { self.correct(cr, cy).unwrap_or(NONE) };
        // a read counts once: by its primary record
        if u16::from_le_bytes([body[14], body[15]]) & 0x100 == 0 {
            self.seen[if exact != NONE { 0 } else { 1 + (cb == NONE) as usize }].fetch_add(1, Relaxed);
        }
        let start = out.len();
        out.extend_from_slice(&[0; 4]);
        out.extend_from_slice(body);
        if self.raw {
            out.extend_from_slice(&block[HEAD..]);
        }
        if cb != NONE {
            out.extend_from_slice(b"CBZ");
            letters(self.list.codes[cb as usize], CB, out);
            out.push(0);
            let umi = self.umi(ur);
            let u = if gene == NONE || umi == NONE { umi } else { self.fix.get().and_then(|f| f.get(&(cb, gene, umi))).copied().unwrap_or(umi) };
            if u != NONE {
                out.extend_from_slice(b"UBZ");
                letters(u, self.umi, out);
                out.push(0);
            }
        }
        let n = (out.len() - start - 4) as u32;
        out[start..start + 4].copy_from_slice(&n.to_le_bytes());
    }

    /// PREFIX.solo.csv and the line of the log
    pub fn report(&self, prefix: &Path) -> Result<String> {
        let [a, b, c] = [0, 1, 2].map(|i| self.seen[i].load(Relaxed));
        let cells = self.exact.iter().filter(|x| x.load(Relaxed) > 0).count();
        let reads = self.reads.load(Relaxed);
        let fixed = self.fix.get().map_or(0, |f| f.len());
        std::fs::write(
            prefix.with_extension("solo.csv"),
            format!("item,value\nreads,{reads}\nbarcode_exact,{a}\nbarcode_corrected,{b}\nbarcode_none,{c}\nbarcodes_seen,{cells}\numis_changed,{fixed}\n"),
        )?;
        let pc = |x: u64| 100.0 * x as f64 / (a + b + c).max(1) as f64;
        Ok(format!("{reads} reads, barcode exact {:.2}% corrected {:.2}% none {:.2}%, {cells} barcodes, {fixed} UMIs changed", pc(a), pc(b), pc(c)))
    }
}

/// The UMIs of one barcode (its molecules' reads, sorted) that do not count as they are.
fn umis(v: &[Mol], len: usize, out: &mut Vec<((u32, u32, u32), u32)>) {
    // (UMI it counts as, gene, reads, UMI as read)
    let mut all: Vec<(u32, u32, u32, u32)> = vec![];
    for g in v.chunk_by(|a, b| a.gene == b.gene) {
        let u: Vec<(u32, u32)> = g.chunk_by(|a, b| a.umi == b.umi).map(|x| (x[0].umi, x.len() as u32)).collect();
        for &(m, n) in &u {
            let mut top = (n, m);
            for i in 0..len {
                for b in 1..4u32 {
                    let x = m ^ (b << (2 * i));
                    if let Ok(k) = u.binary_search_by_key(&x, |y| y.0) {
                        top = top.max((u[k].1, x));
                    }
                }
            }
            all.push((top.1, g[0].gene, n, m));
        }
    }
    all.sort_unstable();
    for s in all.chunk_by(|a, b| a.0 == b.0) {
        let per: Vec<(u32, u32)> = s.chunk_by(|a, b| a.1 == b.1).map(|x| (x.iter().map(|y| y.2).sum(), x[0].1)).collect();
        let top = per.iter().max().unwrap().0;
        let one = per.iter().filter(|x| x.0 == top).count() == 1;
        for &(to, gene, _, m) in s {
            let kept = one && per.iter().any(|x| x.1 == gene && x.0 == top);
            if !kept || to != m {
                out.push(((v[0].cb, gene, m), if kept { to } else { NONE }));
            }
        }
    }
}

/// Bases of read 2 up to the end of the template switch oligo it starts in: the oligo's end, from any base on, at least TSO_MIN bases
/// with one mismatch in ten.
fn tso(s: &[u8]) -> usize {
    (0..=TSO.len() - TSO_MIN)
        .map(|o| &TSO[o..])
        .find(|t| s.len() >= t.len() && t.iter().zip(s).filter(|(a, b)| a != b).count() <= t.len() / 10)
        .map_or(0, |t| t.len())
}

/// The genes an alignment lies on: those on its strand (read 2 has the sense of the RNA) whose span holds it, of several the only
/// one with an exon under it.
fn genes(an: &Annot, blocks: &[(u32, u32)], rc: bool) -> Vec<u32> {
    let (s, e) = (blocks[0].0, blocks[blocks.len() - 1].0 + blocks[blocks.len() - 1].1);
    let mut v = vec![];
    an.genes_overlapping(s, e, &mut v);
    v.sort_unstable();
    v.dedup();
    v.retain(|&g| {
        let g = &an.genes[g as usize];
        g.plus != rc && g.start <= s && e <= g.end
    });
    let ex: Vec<u32> = v.iter().copied().filter(|&g| blocks.iter().any(|b| an.in_exon(g, b.0, b.0 + b.1))).collect();
    if v.len() > 1 && ex.len() == 1 { ex } else { v }
}

/// The gene a read counts for and the alignment of it that lies there: all its alignments together lie on that gene only (the
/// others on none), as Cell Ranger and STARsolo take a read with several places, e.g. of a mitochondrial gene with its nuclear copy.
pub fn gene<'a>(an: &Annot, alns: impl Iterator<Item = (&'a [(u32, u32)], bool)>) -> Option<(usize, u32)> {
    let mut one: Option<(usize, u32)> = None;
    for (i, (blocks, rc)) in alns.enumerate() {
        for g in genes(an, blocks, rc) {
            match one {
                Some((_, x)) if x != g => return None,
                Some(_) => {}
                None => one = Some((i, g)),
            }
        }
    }
    one
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn umis_follow_the_rules() {
        let u = |s: &str| code(s.as_bytes()).unwrap();
        let m = |gene: u32, s: &str, n: usize| vec![Mol { cb: 7, gene, umi: u(s) }; n];
        // one substitution from a UMI with more reads; the same UMI on two genes, one with more reads; a tie on two genes
        let mut v = [m(1, "ACGTACGTAC", 5), m(1, "ACGTACGTAA", 1), m(1, "TTTTACGTAC", 2), m(2, "TTTTACGTAC", 1), m(1, "GGACGTACCC", 1), m(2, "GGACGTACCC", 1)].concat();
        v.sort_unstable();
        let mut out = vec![];
        umis(&v, 10, &mut out);
        out.sort_unstable();
        let mut want = vec![
            ((7, 1, u("ACGTACGTAA")), u("ACGTACGTAC")),
            ((7, 2, u("TTTTACGTAC")), NONE),
            ((7, 1, u("GGACGTACCC")), NONE),
            ((7, 2, u("GGACGTACCC")), NONE),
        ];
        want.sort_unstable();
        assert_eq!(out, want);
    }

    #[test]
    fn oligo_is_cut() {
        let mut r = TSO.to_vec();
        r.extend_from_slice(b"CCATTGACCA");
        assert_eq!(tso(&r), 30);
        assert_eq!(tso(&r[12..]), 18);
        assert_eq!(tso(b"CCATTGACCACCATTGACCACCATTGACCACCATTGACCA"), 0);
    }
}
