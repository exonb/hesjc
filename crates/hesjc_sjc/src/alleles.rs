//! The allele table of a sample (`snp_fasta` scans): for every position where at least `min_alt` read
//! bases differ from the reference, the counts of A, C, G and T there (the reference base included). A `Tab<Site>` (blocks of
//! one reference) with its rules (`AlleleSpec`, in the header); the scan that counts them is `hesjc_scan`.
use crate::col::{get_long, put_long, put_varint};
use crate::header::put_str;
use crate::types::{AlleleSpec, Canon, CellSite, Cur, Rec, Site};
use anyhow::{bail, Context, Result};
use hesjc_util::util::codec;
use std::path::{Path, PathBuf};

impl AlleleSpec {
    pub fn put(&self, b: &mut Vec<u8>) {
        put_str(b, &self.fasta);
        b.extend_from_slice(&self.ref_fp.to_le_bytes());
        b.push(self.min_q);
        b.push(self.trim);
        for v in [self.min_alt as u64, self.bases, self.mismatches] {
            put_varint(b, v);
        }
    }
    pub fn get(r: &mut Cur) -> Result<AlleleSpec> {
        let fasta = r.string()?;
        let ref_fp = r.u64le()?;
        let min_q = r.u8()?;
        let trim = r.u8()?;
        Ok(AlleleSpec { fasta, ref_fp, min_q, trim, min_alt: r.varint()? as u32, bases: r.varint()?, mismatches: r.varint()? })
    }
}

/// Fingerprint of a reference: the names and lengths in its .fai (FNV-1a).
pub fn ref_fp(fasta: &Path) -> Result<u64> {
    let fai = PathBuf::from(format!("{}.fai", fasta.display()));
    let t = std::fs::read_to_string(&fai).with_context(|| format!("read {} (samtools faidx)", fai.display()))?;
    Ok(ref_fp_of(t.lines().map(|l| {
        let mut f = l.split('\t');
        (f.next().unwrap_or(""), f.next().unwrap_or(""))
    })))
}

/// `ref_fp` of the sequences (name, length as written in the .fai) in the order of the fasta: the same number for a reference
/// held elsewhere (an aligner's index)
pub fn ref_fp_of<'a>(seqs: impl IntoIterator<Item = (&'a str, &'a str)>) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for (name, len) in seqs {
        for x in [name, "\t", len, "\n"] {
            for &c in x.as_bytes() {
                h = (h ^ c as u64).wrapping_mul(0x100_0000_01b3);
            }
        }
    }
    h
}

impl Site {
    pub fn depth(&self) -> u32 {
        self.n.iter().sum()
    }
    pub fn alt(&self) -> u32 {
        self.depth() - self.n[self.refb as usize]
    }
}

/// Columns: the sites of the block (their number; position steps, reference bases), its cells (number; barcode steps, runs less one),
/// then cell after cell its runs of sites one after the other (the sites skipped before a run, its sites less one) and at them the
/// reads of the reference base (as the difference from the cell's site before) and of the three bases after it. Neighbouring sites
/// lie under the same reads, so a cell's depth hardly changes from one to the next: two fifths of the bytes of columns by site.
impl Rec for CellSite {
    const BLOCK: usize = 1 << 16;
    fn ref_id(&self) -> u32 {
        self.site.ref_id
    }
    fn span(&self) -> (i64, i64) {
        self.site.span()
    }
    fn put_block(v: &[(CellSite, u32)], out: &mut Vec<u8>) {
        let sites: Vec<&Site> = v.chunk_by(|a, b| a.0.site.pos == b.0.site.pos).map(|s| &s[0].0.site).collect();
        let mut last = 0u32;
        put_varint(out, sites.len() as u64);
        put_long(out, &sites.iter().map(|s| (s.pos - std::mem::replace(&mut last, s.pos)) as u64).collect::<Vec<_>>());
        put_long(out, &sites.iter().map(|s| s.refb as u64).collect::<Vec<_>>());
        // (barcode, site, record), cell after cell
        let mut k = 0u32;
        let mut by: Vec<(u32, u32, u32)> = (0..v.len()).map(|i| {
            k += (i > 0 && v[i].0.site.pos != v[i - 1].0.site.pos) as u32;
            (v[i].0.bc, k, i as u32)
        }).collect();
        by.sort_unstable();
        let (mut cells, mut runs, mut skip, mut len, mut depth, mut last) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::with_capacity(v.len()), 0u32);
        for c in by.chunk_by(|a, b| a.0 == b.0) {
            cells.push((c[0].0 - std::mem::replace(&mut last, c[0].0)) as u64);
            let (at, mut next, mut before) = (skip.len(), 0u32, 0i64);
            for r in c.chunk_by(|a, b| a.1 + 1 == b.1) {
                skip.push((r[0].1 - next) as u64);
                len.push(r.len() as u64 - 1);
                next = r[0].1 + r.len() as u32;
            }
            runs.push((skip.len() - at) as u64 - 1);
            for x in c {
                let s = &v[x.2 as usize].0.site;
                let n = s.n[s.refb as usize] as i64;
                let d = n - std::mem::replace(&mut before, n);
                depth.push(((d << 1) ^ (d >> 63)) as u64);
            }
        }
        put_varint(out, cells.len() as u64);
        [cells, runs, skip, len, depth].iter().for_each(|c| put_long(out, c));
        for k in 1..4 {
            put_long(out, &by.iter().map(|x| &v[x.2 as usize].0.site).map(|s| s.n[(s.refb as usize + k) % 4] as u64).collect::<Vec<_>>());
        }
    }
    fn get_block(z: &[u8], n: usize, ref_id: u32, out: &mut Vec<(CellSite, u32)>) -> Result<()> {
        let mut r = Cur::new(z);
        let ns = r.varint()? as usize;
        if ns > n {
            bail!("sjc alleles by cell: bad number of sites");
        }
        let (step, refb) = (get_long(&mut r, ns)?, get_long(&mut r, ns)?);
        let nc = r.varint()? as usize;
        if nc > n || refb.iter().any(|&x| x > 3) {
            bail!("sjc alleles by cell: bad sites or cells");
        }
        let sum = |v: &[u64], a: usize| v.iter().try_fold(a as u64, |a, &x| a.checked_add(x)).filter(|&x| x <= n as u64).map(|x| x as usize);
        let (cells, runs) = (get_long(&mut r, nc)?, get_long(&mut r, nc)?);
        let Some(nr) = sum(&runs, nc) else { bail!("sjc alleles by cell: bad runs") };
        let (skip, len) = (get_long(&mut r, nr)?, get_long(&mut r, nr)?);
        if sum(&len, nr) != Some(n) {
            bail!("sjc alleles by cell: bad runs");
        }
        let c = [get_long(&mut r, n)?, get_long(&mut r, n)?, get_long(&mut r, n)?, get_long(&mut r, n)?];
        if !r.done() {
            bail!("sjc alleles by cell: bad block");
        }
        // the runs as (cell, first site, sites); where the records of each site go
        let mut at = vec![0usize; ns + 1];
        let mut span: Vec<(u32, usize, usize)> = Vec::with_capacity(nr);
        let (mut bc, mut k) = (0u32, 0);
        for (b, m) in cells.iter().zip(&runs) {
            bc = bc.wrapping_add(*b as u32);
            let mut s = 0usize;
            for _ in 0..=*m {
                s = s.saturating_add(skip[k] as usize);
                let e = s.saturating_add(len[k] as usize + 1);
                if e > ns {
                    bail!("sjc alleles by cell: a run past the sites");
                }
                at[s + 1..=e].iter_mut().for_each(|x| *x += 1);
                span.push((bc, s, e));
                s = e;
                k += 1;
            }
        }
        for s in 0..ns {
            at[s + 1] += at[s];
        }
        let mut pos = 0u32;
        let sites: Vec<Site> = step.iter().zip(&refb).map(|(d, b)| {
            pos = pos.wrapping_add(*d as u32);
            Site { ref_id, pos, refb: *b as u8, n: [0; 4] }
        }).collect();
        let from = out.len();
        out.resize(from + n, (CellSite { site: Site { ref_id, pos: 0, refb: 0, n: [0; 4] }, bc: 0 }, 0));
        let out = &mut out[from..];
        let (mut i, mut depth, mut of) = (0, 0i64, u32::MAX);
        for (bc, s, e) in span {
            if bc != of {
                (depth, of) = (0, bc);
            }
            for s in s..e {
                depth = depth.wrapping_add((c[0][i] >> 1) as i64 ^ -((c[0][i] & 1) as i64));
                let mut x = sites[s];
                x.n[x.refb as usize] = depth as u32;
                (1..4).for_each(|k| x.n[(x.refb as usize + k) % 4] = c[k][i] as u32);
                out[at[s]] = (CellSite { site: x, bc }, x.depth());
                at[s] += 1;
                i += 1;
            }
        }
        Ok(())
    }
}

impl Canon for CellSite {
    fn canon(&self, o: &Self) -> std::cmp::Ordering {
        (self.site.ref_id, self.site.pos, self.bc).cmp(&(o.site.ref_id, o.site.pos, o.bc))
    }
    fn lead(&self) -> (u32, u32) {
        (self.site.ref_id, self.site.pos)
    }
    fn same_pattern(&self, o: &Self) -> bool {
        self.lead() == o.lead()
    }
    fn bc_mut(&mut self) -> &mut u32 {
        &mut self.bc
    }
}

/// columns (`col.rs`) after a 0 byte: position steps, reference bases, the reads of the reference base and of the three after it (A C G T,
/// around). Blocks of v9 and older: position steps, bases, the counts of A, C, G and T, deflated (first byte 0x78)
impl Rec for Site {
    const BLOCK: usize = 1 << 16;
    fn ref_id(&self) -> u32 {
        self.ref_id
    }
    fn span(&self) -> (i64, i64) {
        (self.pos as i64, self.pos as i64 + 1)
    }
    fn put_block(v: &[(Site, u32)], out: &mut Vec<u8>) {
        out.push(0);
        let mut last = 0u32;
        put_long(out, &v.iter().map(|(x, _)| (x.pos - std::mem::replace(&mut last, x.pos)) as u64).collect::<Vec<_>>());
        put_long(out, &v.iter().map(|x| x.0.refb as u64).collect::<Vec<_>>());
        for k in 0..4 {
            put_long(out, &v.iter().map(|(x, _)| x.n[(x.refb as usize + k) % 4] as u64).collect::<Vec<_>>());
        }
    }
    fn get_block(z: &[u8], n: usize, ref_id: u32, out: &mut Vec<(Site, u32)>) -> Result<()> {
        if z.first() == Some(&0) {
            let mut r = Cur::new(&z[1..]);
            let (step, refb) = (get_long(&mut r, n)?, get_long(&mut r, n)?);
            if refb.iter().any(|&x| x > 3) {
                bail!("sjc alleles: bad reference base");
            }
            let c = [get_long(&mut r, n)?, get_long(&mut r, n)?, get_long(&mut r, n)?, get_long(&mut r, n)?];
            if !r.done() {
                bail!("sjc alleles: bad block");
            }
            let mut pos = 0u32;
            out.extend((0..n).map(|i| {
                pos = pos.wrapping_add(step[i] as u32);
                let mut x = Site { ref_id, pos, refb: refb[i] as u8, n: [0; 4] };
                (0..4).for_each(|k| x.n[(refb[i] as usize + k) % 4] = c[k][i] as u32);
                let d = x.depth();
                (x, d)
            }));
            return Ok(());
        }
        let b = codec::inflate(z)?;
        let mut r = Cur::new(&b);
        let at = out.len();
        let mut pos = 0u32;
        for _ in 0..n {
            pos += r.varint()? as u32;
            out.push((Site { ref_id, pos, refb: 0, n: [0; 4] }, 0));
        }
        for x in out[at..].iter_mut() {
            x.0.refb = r.u8()?;
            if x.0.refb > 3 {
                bail!("sjc alleles: bad reference base");
            }
        }
        for k in 0..4 {
            for x in out[at..].iter_mut() {
                x.0.n[k] = r.varint()? as u32;
            }
        }
        for x in out[at..].iter_mut() {
            x.1 = x.0.depth();
        }
        Ok(())
    }
}
