//! Tests: a small paired-end BAM written from scratch (coordinate sorted), with the cases the scanner tells apart: overlapping,
//! long-insert and contradicting pairs, spliced mates, clipped and multi-mapped mates, mates whose partner is unmapped or on
//! another reference, single-end reads and secondary alignments.
use crate::types::Aln;
use std::path::Path;

/// The cell of an alignment, 0 - 6: by the number in its name, so mates share it (its barcode: `C` and 9 less the cell)
pub fn cell(a: &Aln) -> u32 {
    a.name.bytes().filter(u8::is_ascii_digit).fold(0u32, |n, c| n.wrapping_mul(10) + (c - b'0') as u32) % 7
}

fn record(a: &Aln) -> Vec<u8> {
    let l_seq: usize = a.cigar.iter().filter(|c| matches!(c.0, 0 | 1 | 4 | 7 | 8)).map(|c| c.1 as usize).sum();
    let mut r: Vec<u8> = Vec::new();
    r.extend_from_slice(&a.ref_id.to_le_bytes());
    r.extend_from_slice(&a.pos.to_le_bytes());
    r.push(a.name.len() as u8 + 1);
    r.push(60);
    r.extend_from_slice(&0u16.to_le_bytes());
    r.extend_from_slice(&(a.cigar.len() as u16).to_le_bytes());
    r.extend_from_slice(&a.flag.to_le_bytes());
    r.extend_from_slice(&(l_seq as i32).to_le_bytes());
    r.extend_from_slice(&a.mref.to_le_bytes());
    r.extend_from_slice(&a.mpos.to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(a.name.as_bytes());
    r.push(0);
    for &(op, len) in &a.cigar {
        r.extend_from_slice(&((len << 4) | op as u32).to_le_bytes());
    }
    // A, with a T now and then; a base of low quality now and then
    let k = cell(a) as usize;
    r.extend((0..l_seq.div_ceil(2)).map(|i| if (i + k) % 11 == 3 { 0x18u8 } else { 0x11 }));
    r.extend((0..l_seq).map(|i| if i % 23 == 7 { 10u8 } else { 30 }));
    r.extend_from_slice(b"NHC");
    r.push(a.nh);
    r.extend_from_slice(b"CBZ");
    r.extend_from_slice(format!("C{}\0", 9 - k).as_bytes());
    let mut out = (r.len() as u32).to_le_bytes().to_vec();
    out.extend_from_slice(&r);
    out
}

/// Write the alignments (sorted here by reference and position) as a BAM of references `refs`
pub fn write(path: &Path, refs: &[(&str, u32)], mut alns: Vec<Aln>) {
    alns.sort_by_key(|a| (a.ref_id, a.pos));
    let text = "@HD\tVN:1.6\tSO:coordinate\n";
    let mut d: Vec<u8> = b"BAM\x01".to_vec();
    d.extend_from_slice(&(text.len() as i32).to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&(refs.len() as i32).to_le_bytes());
    for (n, l) in refs {
        d.extend_from_slice(&(n.len() as i32 + 1).to_le_bytes());
        d.extend_from_slice(n.as_bytes());
        d.push(0);
        d.extend_from_slice(&(*l as i32).to_le_bytes());
    }
    for a in &alns {
        d.extend_from_slice(&record(a));
    }
    std::fs::write(path, he_zip::bgzf(&d)).unwrap();
}

const M: u8 = 0;
const N: u8 = 3;
const S: u8 = 4;

/// The test alignments: `n` templates of every kind, spread over two references (deterministic)
pub fn sample(n: u32) -> Vec<Aln> {
    let mut x: u64 = 0x2545_F491_4F6C_DD1D;
    let mut rnd = |m: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x % m
    };
    let mut v: Vec<Aln> = Vec::new();
    // a mate: name, read 1 / 2, reverse, ref, pos, cigar, mate ref, mate pos, extra flags, NH
    #[allow(clippy::too_many_arguments)]
    fn push(v: &mut Vec<Aln>, name: &str, r1: bool, rev: bool, r: i32, pos: i32, cigar: Vec<(u8, u32)>, mref: i32, mpos: i32, extra: u16, nh: u8) {
        let mut flag = 0x1 | 0x2 | if r1 { 0x40 } else { 0x80 } | if rev { 0x10 } else { 0x20 } | extra;
        if extra & 0x8 != 0 {
            flag &= !0x2;
        }
        v.push(Aln { name: name.into(), flag, ref_id: r, pos, cigar, mref, mpos, nh });
    }
    for i in 0..n {
        let r = (i % 2) as i32;
        let base = 1000 + (i as i32) * 40 + rnd(30) as i32;
        let nm = |k: &str| format!("t{i}{k}");
        // spliced first mate: 50M 300N 50M, or a plain 100M; clipped now and then
        let a_cig = |sp: bool, clip: bool| -> Vec<(u8, u32)> {
            let mut c = if sp { vec![(M, 50), (N, 300), (M, 50)] } else { vec![(M, 100)] };
            if clip {
                c.insert(0, (S, 5));
                c[1].1 -= 5;
            }
            c
        };
        let sp = rnd(3) == 0;
        let clip = rnd(7) == 0;
        let nh = if rnd(9) == 0 { 2 } else { 1 };
        let alen = if sp { 400 } else { 100 };
        match rnd(6) {
            // overlapping pair (merged)
            0 => {
                let b = base + alen - 40;
                push(&mut v, &nm("o"), true, false, r, base, a_cig(sp, clip), r, b, 0, nh);
                push(&mut v, &nm("o"), false, true, r, b, vec![(M, 100)], r, base, 0, nh);
            }
            // long insert (unmerged), sometimes the second mate spliced too
            1 | 2 => {
                let b = base + alen + 50 + rnd(400) as i32;
                let bc = if rnd(2) == 0 { vec![(M, 60), (N, 200), (M, 40)] } else { vec![(M, 100)] };
                push(&mut v, &nm("l"), true, false, r, base, a_cig(sp, clip), r, b, 0, nh);
                push(&mut v, &nm("l"), false, true, r, b, bc, r, base, 0, nh);
            }
            // contradicting pair: the second mate covers the first one's intron
            3 => {
                let b = base + 20;
                push(&mut v, &nm("c"), true, false, r, base, vec![(M, 50), (N, 300), (M, 50)], r, b, 0, 1);
                push(&mut v, &nm("c"), false, true, r, b, vec![(M, 360)], r, base, 0, 1);
            }
            // touching mates (end of one = start of the other)
            4 => {
                let b = base + alen;
                push(&mut v, &nm("t"), true, false, r, base, a_cig(sp, false), r, b, 0, 1);
                push(&mut v, &nm("t"), false, true, r, b, vec![(M, 100)], r, base, 0, 1);
            }
            // a mate with its partner unmapped, one with its partner on the other reference, a single-end read, a secondary
            _ => {
                push(&mut v, &nm("u"), true, false, r, base, a_cig(sp, clip), r, base, 0x8, 1);
                push(&mut v, &nm("x"), true, false, r, base + 7, vec![(M, 100)], 1 - r, base, 0, 1);
                v.push(Aln { name: nm("s"), flag: if rnd(2) == 0 { 0 } else { 0x10 }, ref_id: r, pos: base + 3, cigar: a_cig(sp, false), mref: -1, mpos: -1, nh: 1 });
                let sc = if rnd(2) == 0 { vec![(M, 100)] } else { vec![(M, 50), (N, 300), (M, 50)] };
                v.push(Aln { name: nm("o2"), flag: 0x100 | 0x1 | 0x2 | 0x40, ref_id: r, pos: base + 11, cigar: sc, mref: r, mpos: base + 400, nh: 2 });
            }
        }
    }
    v
}

