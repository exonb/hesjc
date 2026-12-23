//! The allele table of a sample (`snp_fasta` scans): for every position where at least `min_alt` read
//! bases differ from the reference, the counts of A, C, G and T there (the reference base included). A `Tab<Site>` (blocks of
//! one reference) with its rules (`AlleleSpec`, in the header); the scan that counts them is `hesjc_scan`.
use crate::col::{get_long, put_long, put_varint};
use crate::header::put_str;
use crate::types::{AlleleSpec, Cur, Rec, Site};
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
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for l in t.lines() {
        let mut f = l.split('\t');
        for x in [f.next().unwrap_or(""), "\t", f.next().unwrap_or(""), "\n"] {
            for &c in x.as_bytes() {
                h = (h ^ c as u64).wrapping_mul(0x100_0000_01b3);
            }
        }
    }
    Ok(h)
}

impl Site {
    pub fn depth(&self) -> u32 {
        self.n.iter().sum()
    }
    pub fn alt(&self) -> u32 {
        self.depth() - self.n[self.refb as usize]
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
