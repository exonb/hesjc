//! Minimal BAM writing: records encoded by hand, BGZF blocks (he_zip) compressed in parallel.

use he_par::prelude::*;
use he_zip::Level;

pub const BLOCK: usize = he_zip::BGZF_BLOCK;
pub const EOF: [u8; 28] = he_zip::BGZF_END;

/// deflate level 0-9 of the command line as a he_zip level
pub fn level(n: u32) -> Level {
    match n {
        0 | 1 => Level::Fastest,
        2..=4 => Level::Fast,
        5..=7 => Level::Default,
        _ => Level::Best,
    }
}

/// A byte stream as consecutive BGZF blocks (blocks compressed in parallel).
pub fn compress(data: &[u8], level: Level) -> Vec<u8> {
    let parts: Vec<Vec<u8>> = data
        .par_chunks(BLOCK * 16)
        .map(|c| {
            let mut o = Vec::with_capacity(c.len() / 2 + 64);
            c.chunks(BLOCK).for_each(|b| he_zip::bgzf_block(b, level, &mut o));
            o
        })
        .collect();
    parts.concat()
}

/// BAM header (uncompressed).
pub fn header(contigs: &[(String, u64)], sorted: bool, cl: &str) -> Vec<u8> {
    let mut text = format!("@HD\tVN:1.4\tSO:{}\n", if sorted { "coordinate" } else { "unsorted" });
    for (n, l) in contigs {
        text += &format!("@SQ\tSN:{n}\tLN:{l}\n");
    }
    text += &format!("@PG\tID:hesjc\tPN:hesjc-align\tVN:{}\tCL:{}\n", env!("CARGO_PKG_VERSION"), cl.replace(['\t', '\n'], " "));
    let mut v = b"BAM\x01".to_vec();
    v.extend_from_slice(&(text.len() as i32).to_le_bytes());
    v.extend_from_slice(text.as_bytes());
    v.extend_from_slice(&(contigs.len() as i32).to_le_bytes());
    for (n, l) in contigs {
        v.extend_from_slice(&((n.len() + 1) as i32).to_le_bytes());
        v.extend_from_slice(n.as_bytes());
        v.push(0);
        v.extend_from_slice(&(*l as i32).to_le_bytes());
    }
    v
}

/// UCSC bin of [beg, end) (SAM spec 5.3)
pub fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    for (sh, base) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> sh == end >> sh {
            return (base + (beg >> sh)) as u16;
        }
    }
    0
}

pub const OP_M: u32 = 0;
pub const OP_I: u32 = 1;
pub const OP_D: u32 = 2;
pub const OP_N: u32 = 3;
pub const OP_S: u32 = 4;

/// One alignment record; `rev` stores the reverse complement of seq and the reversed qualities.
pub struct Rec<'a> {
    pub name: &'a str,
    pub flag: u16,
    pub ref_id: i32,
    pub pos: i32,
    pub mapq: u8,
    pub cigar: &'a [u32],
    pub next_ref: i32,
    pub next_pos: i32,
    pub tlen: i32,
    pub seq: &'a [u8],
    pub qual: &'a [u8],
    pub rev: bool,
    pub tags: &'a [u8],
}

pub fn put(out: &mut Vec<u8>, r: &Rec) {
    let start = out.len();
    out.extend_from_slice(&[0; 4]);
    let rlen: i64 = r.cigar.iter().filter(|&&c| matches!(c & 15, 0 | 2 | 3 | 7 | 8)).map(|&c| (c >> 4) as i64).sum();
    let bin = if r.pos < 0 { 4680 } else { reg2bin(r.pos as i64, r.pos as i64 + rlen.max(1)) };
    let name = &r.name.as_bytes()[..r.name.len().min(254)];
    out.extend_from_slice(&r.ref_id.to_le_bytes());
    out.extend_from_slice(&r.pos.to_le_bytes());
    out.push((name.len() + 1) as u8);
    out.push(r.mapq);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&(r.cigar.len() as u16).to_le_bytes());
    out.extend_from_slice(&r.flag.to_le_bytes());
    out.extend_from_slice(&(r.seq.len() as i32).to_le_bytes());
    out.extend_from_slice(&r.next_ref.to_le_bytes());
    out.extend_from_slice(&r.next_pos.to_le_bytes());
    out.extend_from_slice(&r.tlen.to_le_bytes());
    out.extend_from_slice(name);
    out.push(0);
    for c in r.cigar {
        out.extend_from_slice(&c.to_le_bytes());
    }
    let code = |b: u8| -> u8 {
        match b {
            b'A' | b'a' => 1,
            b'C' | b'c' => 2,
            b'G' | b'g' => 4,
            b'T' | b't' => 8,
            _ => 15,
        }
    };
    let comp = |x: u8| -> u8 {
        match x {
            1 => 8,
            2 => 4,
            4 => 2,
            8 => 1,
            o => o,
        }
    };
    let n = r.seq.len();
    let at = |i: usize| if r.rev { comp(code(r.seq[n - 1 - i])) } else { code(r.seq[i]) };
    for i in (0..n).step_by(2) {
        out.push(at(i) << 4 | if i + 1 < n { at(i + 1) } else { 0 });
    }
    if r.qual.len() == n {
        for i in 0..n {
            out.push(if r.rev { r.qual[n - 1 - i] } else { r.qual[i] }.saturating_sub(33));
        }
    } else {
        out.extend(std::iter::repeat_n(0xffu8, n));
    }
    out.extend_from_slice(r.tags);
    let bs = (out.len() - start - 4) as i32;
    out[start..start + 4].copy_from_slice(&bs.to_le_bytes());
}

pub fn tag_int(v: &mut Vec<u8>, t: &[u8; 2], x: i64) {
    v.extend_from_slice(t);
    if (0..=255).contains(&x) {
        v.push(b'C');
        v.push(x as u8);
    } else if (-128..0).contains(&x) {
        v.push(b'c');
        v.push(x as i8 as u8);
    } else if (0..=65535).contains(&x) {
        v.push(b'S');
        v.extend_from_slice(&(x as u16).to_le_bytes());
    } else if (-32768..0).contains(&x) {
        v.push(b's');
        v.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        v.push(b'i');
        v.extend_from_slice(&(x as i32).to_le_bytes());
    }
}

pub fn tag_char(v: &mut Vec<u8>, t: &[u8; 2], c: u8) {
    v.extend_from_slice(t);
    v.push(b'A');
    v.push(c);
}

pub fn tag_str(v: &mut Vec<u8>, t: &[u8; 2], s: &str) {
    v.extend_from_slice(t);
    v.push(b'Z');
    v.extend_from_slice(s.as_bytes());
    v.push(0);
}

pub fn tag_arr_i8(v: &mut Vec<u8>, t: &[u8; 2], x: &[i8]) {
    v.extend_from_slice(t);
    v.extend_from_slice(b"Bc");
    v.extend_from_slice(&(x.len() as i32).to_le_bytes());
    v.extend(x.iter().map(|&y| y as u8));
}

pub fn tag_arr_i32(v: &mut Vec<u8>, t: &[u8; 2], x: &[i32]) {
    v.extend_from_slice(t);
    v.extend_from_slice(b"Bi");
    v.extend_from_slice(&(x.len() as i32).to_le_bytes());
    for y in x {
        v.extend_from_slice(&y.to_le_bytes());
    }
}

/// Length in bytes of the record starting at buf[off] (block_size + 4).
pub fn rec_len(buf: &[u8], off: usize) -> usize {
    i32::from_le_bytes(buf[off..off + 4].try_into().unwrap()) as usize + 4
}
