//! Prototype (not part of the format): counts the base mismatches against the reference of one coordinate-sorted BAM, to size a
//! per-sample allele table. Nothing is written but an optional site dump of one reference. Rules: mapped, primary, not QC-fail / dup,
//! NH = 1; bases of aligned blocks (M = X), base quality >= `min_q`, `trim` bases at both ends of every block left out, N bases (read
//! or reference) left out. Mates are counted each (an overlapping pair counts twice).
use crate::types::Tally;
use hesjc_jcdb::fasta::Fasta;
use anyhow::{bail, Result};
use hesjc_bam::record::{flag, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X};
use hesjc_bam::stream::{BamStream, StreamOpts};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

const RING: usize = 1 << 22;


fn vlen(mut v: u64) -> u64 {
    let mut n = 1;
    while v >= 128 {
        v >>= 7;
        n += 1;
    }
    n
}

fn idx_ref(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn idx_read(b: u8) -> usize {
    match b {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        _ => 4,
    }
}

pub fn probe(bam: &Path, fasta: &Path, threads: usize, min_q: u8, trim: u32, dump: Option<(&str, &Path)>) -> Result<String> {
    let t0 = Instant::now();
    let fa = Fasta::open(fasta)?;
    he_par::init(Some(threads.max(1)), None);
    let mut s = BamStream::open(bam, &StreamOpts::default())?;
    let refs = s.header.refs.clone();
    let mut ring = vec![[0u32; 4]; RING];
    let mut t = Tally::default();
    let mut cur: i32 = -1;
    let mut seq: Vec<u8> = Vec::new();
    let (mut flushed, mut maxpos) = (0i64, 0i64);
    let mut load_s = 0f64;
    let mut out = match dump {
        Some((_, p)) => Some(std::io::BufWriter::new(std::fs::File::create(p)?)),
        None => None,
    };
    let mut dumping = false;
    let mut last_pos = -1i64;
    let flush = |to: i64, ring: &mut [[u32; 4]], seq: &[u8], flushed: &mut i64, t: &mut Tally, w: &mut Option<std::io::BufWriter<std::fs::File>>, dumping: bool, ref_id: i32| -> Result<()> {
        while *flushed < to {
            let x = *flushed as usize;
            let c = ring[x % RING];
            *flushed += 1;
            if c == [0; 4] {
                continue;
            }
            ring[x % RING] = [0; 4];
            let r = idx_ref(seq[x]);
            let depth: u32 = c.iter().sum();
            let alt: u32 = (0..4).filter(|&i| i != r).map(|i| c[i]).sum();
            if alt == 0 {
                continue;
            }
            let top = (0..4).filter(|&i| i != r).map(|i| c[i]).max().unwrap_or(0);
            let share = alt as f64 / depth as f64;
            let cls = [alt >= 1, alt >= 2, alt >= 3, alt >= 2 && share >= 0.1, depth >= 10 && share >= 0.2];
            for (k, &on) in cls.iter().enumerate() {
                if on {
                    t.sites[k] += 1;
                }
            }
            for k in 0..3 {
                if cls[k] {
                    let d = if t.last[k].0 == ref_id { x as u64 - t.last[k].1 } else { x as u64 };
                    t.bytes[k] += vlen(d) + 1 + c.iter().map(|&v| vlen(v as u64)).sum::<u64>();
                    t.last[k] = (ref_id, x as u64);
                }
            }
            if depth >= 20 && top >= 3 {
                t.af[((top as f64 / depth as f64) * 20.0) as usize] += 1;
            }
            if dumping {
                if let Some(w) = w.as_mut() {
                    writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}", x + 1, seq[x] as char, c[0], c[1], c[2], c[3])?;
                }
            }
        }
        Ok(())
    };
    for b in s.by_ref() {
        let b = b?;
        for r in b.records() {
            t.reads += 1;
            let f = r.flag();
            if f & (flag::UNMAPPED | flag::SECONDARY | flag::SUPPLEMENTARY | flag::QCFAIL | flag::DUP) != 0 || r.aux_int(*b"NH").unwrap_or(1) != 1 || r.ref_id() < 0 {
                continue;
            }
            let p = r.pos() as i64;
            if r.ref_id() != cur {
                if cur >= 0 {
                    flush(maxpos + 1, &mut ring, &seq, &mut flushed, &mut t, &mut out, dumping, cur)?;
                }
                if r.ref_id() < cur {
                    return Err(hesjc_bam::order::unsorted(bam));
                }
                cur = r.ref_id();
                let (name, len) = &refs[cur as usize];
                let tl = Instant::now();
                seq = fa.fetch(name, 0, *len as i64).unwrap_or_default();
                load_s += tl.elapsed().as_secs_f64();
                if !seq.is_empty() && seq.len() != *len as usize {
                    bail!("reference {name}: {} bases in the fasta, {len} in the BAM", seq.len());
                }
                dumping = dump.is_some_and(|(c, _)| c == name);
                (flushed, maxpos, last_pos) = (0, 0, -1);
            }
            if seq.is_empty() {
                continue;
            }
            if p < last_pos {
                return Err(hesjc_bam::order::unsorted(bam));
            }
            last_pos = p;
            flush(p, &mut ring, &seq, &mut flushed, &mut t, &mut out, dumping, cur)?;
            t.used += 1;
            let q = r.qual();
            let (mut rp, mut qp) = (p, 0usize);
            for (op, l) in r.cigar() {
                match op {
                    CIGAR_M | CIGAR_EQ | CIGAR_X => {
                        let l = l as i64;
                        for k in trim as i64..l - trim as i64 {
                            let (x, y) = (rp + k, qp + k as usize);
                            if x - flushed >= RING as i64 {
                                t.far += 1;
                                continue;
                            }
                            if q[y] < min_q || q[y] == 0xff {
                                continue;
                            }
                            let (a, rr) = (idx_read(r.base4(y)), idx_ref(seq[x as usize]));
                            if a == 4 || rr == 4 {
                                continue;
                            }
                            ring[x as usize % RING][a] += 1;
                            t.bases += 1;
                            t.mism += (a != rr) as u64;
                            maxpos = maxpos.max(x);
                        }
                        rp += l;
                        qp += l as usize;
                    }
                    CIGAR_I | CIGAR_S => qp += l as usize,
                    CIGAR_D | CIGAR_N => rp += l as i64,
                    _ => {}
                }
            }
        }
    }
    if cur >= 0 {
        flush(maxpos + 1, &mut ring, &seq, &mut flushed, &mut t, &mut out, dumping, cur)?;
    }
    let el = t0.elapsed().as_secs_f64();
    let af: Vec<String> = t.af.iter().map(|v| v.to_string()).collect();
    Ok(format!(
        "records {}  used {}  bases {}  mismatches {} ({:.4}%)  far {}\nsites alt>=1 {}  alt>=2 {}  alt>=3 {}  alt>=2&share>=0.1 {}  depth>=10&share>=0.2 {}\n\
         bytes (raw varint) alt>=1 {:.1} MB  alt>=2 {:.1} MB  alt>=3 {:.1} MB\nreference load {:.1} s  total {:.1} s\n\
         top-alt share, depth>=20 & alt>=3, bins of 0.05: {}",
        t.reads,
        t.used,
        t.bases,
        t.mism,
        100.0 * t.mism as f64 / t.bases.max(1) as f64,
        t.far,
        t.sites[0],
        t.sites[1],
        t.sites[2],
        t.sites[3],
        t.sites[4],
        t.bytes[0] as f64 / 1e6,
        t.bytes[1] as f64 / 1e6,
        t.bytes[2] as f64 / 1e6,
        load_s,
        el,
        af.join(" ")
    ))
}
