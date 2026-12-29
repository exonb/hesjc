//! A batch's reads mapped with the device beside the pool: one he_gpu item per read seeds it (`search::seed(r, cfg, s, false)`:
//! its 16-mer keys, the minimizer of each window, its list in the bucket tables, the candidates against the genome and the exact
//! blocks they anchor), and the pool maps it from those seeds; the reads the device does not take are mapped on the pool as
//! before. With no device every read is mapped on the pool.
//!
//! The item does what `seed` does, step by step and in its order, so its blocks are `seed`'s. What it cannot do it gives back
//! (mapped on the pool from scratch): a read with a base other than ACGT or shorter than a window, a costly window (a list of
//! repeat families, read through the run's memo), more blocks than the output holds. With sample variants (`--var`) the blocks'
//! extension reads them, and nothing goes to the device.

use crate::genome::Ref;
use crate::search::{Cfg, Mems, Seeds, codes, W};
use he_gpu::{Resident, ResidentRef, TabSrc};

/// blocks a read's output holds (both strands); a read with more is seeded on the CPU
const MMAX: u32 = 32;

/// One read (`sq`: its bases as read) seeded on both strands. Output: per block (diagonal h - w as u32, strand, rl | rr << 16,
/// latest window start | earliest window end << 16), in the order `seed` makes them; `st`: blocks | repeat_skipped << 16.
#[he_gpu::kernel(cost = sq.len() as u64 * 64)]
fn seed_read(sq: Rag<u8>, cap: u32, mmax: u32, costly: u32, base: Tab<u32>, bits: Tab<u32>, pos: Tab<u32>, gw: Tab<u32>, lims: Tab<u32>, nruns: Tab<u32>, cst: Tab<u32>, hcode: Tab<u32>, hcount: Tab<u32>, glen: u32, es: Scr<u32, sq>, kc: Scr<u32, sq>, kh: Scr<u32, sq>, mem: Put<u32, { 4 * mmax }>, st: Out<u32>) {
    fn mix(x: u32) -> u32 {
        let mut h = x;
        h ^= h >> 16;
        h *= 2246822507u32;
        h ^= h >> 13;
        h *= 3266489909u32;
        h ^ (h >> 16)
    }
    fn popc(x: u32) -> u32 {
        let mut v = x - ((x >> 1) & 0x55555555u32);
        v = (v & 0x33333333u32) + ((v >> 2) & 0x33333333u32);
        v = (v + (v >> 4)) & 0x0f0f0f0fu32;
        (v * 0x01010101u32) >> 24
    }
    fn ctz(x: u32) -> u32 {
        let mut c = 0u32;
        let mut v = x;
        while (v & 1) == 0 {
            v >>= 1;
            c += 1;
        }
        c
    }
    fn hsb(x: u32) -> u32 {
        let mut c = 31u32;
        while ((x >> c) & 1) == 0 {
            c -= 1;
        }
        c
    }
    fn mask(k: u32) -> u32 {
        if k >= 16 { 0xffffffffu32 } else { (1u32 << (2 * k)) - 1 }
    }
    let n = sq.len();
    if n < 32 {
        give_back();
    }
    // bases 0..3 (`enc`, either case); any other: the CPU's
    let mut q0 = 0u32;
    while q0 < n {
        let b = sq[q0] | 32;
        let c = if b == 97 { 0u32 } else if b == 99 { 1u32 } else if b == 103 { 2u32 } else if b == 116 { 3u32 } else { 4u32 };
        if c == 4 {
            give_back();
        }
        es[q0] = c;
        q0 += 1;
    }
    let nw = gw.len();
    let nl = lims.len() / 2;
    let nr = nruns.len() / 2;
    let nc = cst.len();
    let nh = hcode.len();
    // the windows: every 8th start and the last
    let nw0 = (n - 32) / 8 + 1;
    let nwin = if (n - 32) % 8 == 0 { nw0 } else { nw0 + 1 };
    let mut nm = 0u32;
    let mut rep = 0u32;
    let mut si = 0u32;
    while si < 2 {
        // keys of the 16-mers at 0..=n-16: (count, mix(code)), the count from HEAVY_MIN on
        let mut c = 0u32;
        let mut q = 0u32;
        while q < 15 {
            let b = if si == 0 { es[q] } else { 3 - es[n - 1 - q] };
            c = (c << 2) | b;
            q += 1;
        }
        q = 0;
        while q + 16 <= n {
            let p = q + 15;
            let b = if si == 0 { es[p] } else { 3 - es[n - 1 - p] };
            c = (c << 2) | b;
            let mut a0 = 0u32;
            let mut a1 = nh;
            while a0 < a1 {
                let mid = (a0 + a1) / 2;
                if hcode[mid] < c {
                    a0 = mid + 1;
                } else {
                    a1 = mid;
                }
            }
            kc[q] = if a0 < nh && hcode[a0] == c { hcount[a0] } else { 0 };
            kh[q] = mix(c);
            q += 1;
        }
        let mut wi = 0u32;
        while wi < nwin {
            let w = if wi < nw0 { wi * 8 } else { n - 32 };
            wi += 1;
            // repeat guard: both 16-mers of the window
            if kc[w].min(kc[w + 16]) > 64 * cap {
                rep = 1;
                continue;
            }
            // minimizer: the leftmost least key of w..=w+16
            let mut m = w;
            let mut j = w + 1;
            while j <= w + 16 {
                if kc[j] < kc[m] || (kc[j] == kc[m] && kh[j] < kh[m]) {
                    m = j;
                }
                j += 1;
            }
            let mut cm = 0u32;
            let mut t = 0u32;
            while t < 16 {
                let p = m + t;
                let b = if si == 0 { es[p] } else { 3 - es[n - 1 - p] };
                cm = (cm << 2) | b;
                t += 1;
            }
            // its list: [ls, le) in pos, from the block base and the unary bucket bits (bit positions as (word, bit))
            let blk = cm >> 6;
            let ci = cm & 63;
            let b0 = base[blk];
            let mut sw = (blk << 1) + (b0 >> 5);
            let mut sb = b0 & 31;
            let mut ew = sw;
            let mut eb = sb;
            let mut pass = if ci == 0 { 1u32 } else { 0u32 };
            while pass < 2 {
                // the k-th zero at or after (sw, sb): k = ci - 1 for the start, 0 for the end
                let mut kk = if pass == 0 { ci - 1 } else { 0 };
                let mut wv = sw;
                let mut x = (bits[wv] ^ 0xffffffffu32) & (0xffffffffu32 << sb);
                loop {
                    let cnt = popc(x);
                    if kk < cnt {
                        break;
                    }
                    kk -= cnt;
                    wv += 1;
                    x = bits[wv] ^ 0xffffffffu32;
                }
                let mut y = x;
                let mut r = 0u32;
                while r < kk {
                    y &= y - 1;
                    r += 1;
                }
                let bt = ctz(y);
                if pass == 0 {
                    sw = wv;
                    sb = bt + 1;
                    if sb == 32 {
                        sw += 1;
                        sb = 0;
                    }
                } else {
                    ew = wv;
                    eb = bt;
                }
                pass += 1;
            }
            let ls = (sw - 2 * blk) * 32 + sb - ci;
            let le = (ew - 2 * blk) * 32 + eb - ci;
            if (le - ls) * 16 >= costly {
                give_back();
            }
            // the window's bases
            let mut lo = 0u32;
            let mut hi = 0u32;
            t = 0;
            while t < 16 {
                let p0 = w + t;
                let p1 = w + 16 + t;
                let c0 = if si == 0 { es[p0] } else { 3 - es[n - 1 - p0] };
                let c1 = if si == 0 { es[p1] } else { 3 - es[n - 1 - p1] };
                lo |= c0 << (2 * t);
                hi |= c1 << (2 * t);
                t += 1;
            }
            let o = m - w;
            // more candidates than the cap: count first (a window with more hits than the cap gives none)
            let mut mode = if le - ls > cap { 0u32 } else { 1u32 };
            while mode < 2 {
                let mut cnt = 0u32;
                let mut jj = ls;
                while jj < le {
                    let x = pos[jj];
                    jj += 1;
                    if x < o {
                        continue;
                    }
                    let g = x - o;
                    let qg = g >> 4;
                    let sh = (g & 15) * 2;
                    let w0 = if qg < nw { gw[qg] } else { 0 };
                    let w1 = if qg + 1 < nw { gw[qg + 1] } else { 0 };
                    let w2 = if qg + 2 < nw { gw[qg + 2] } else { 0 };
                    let v0 = if sh == 0 { w0 } else { (w0 >> sh) | (w1 << (32 - sh)) };
                    let v1 = if sh == 0 { w1 } else { (w1 >> sh) | (w2 << (32 - sh)) };
                    if v0 != lo || v1 != hi {
                        continue;
                    }
                    // the first position at or after g that may not be matched (`Ref::fwd_limit`)
                    let bin = g >> 16;
                    let lim = if bin < nl && lims[2 * bin] <= lims[2 * bin + 1] {
                        lims[2 * bin + 1]
                    } else {
                        let mut a0 = 0u32;
                        let mut a1 = nr;
                        while a0 < a1 {
                            let mid = (a0 + a1) / 2;
                            if nruns[2 * mid + 1] <= g {
                                a0 = mid + 1;
                            } else {
                                a1 = mid;
                            }
                        }
                        let mut c0 = 0u32;
                        let mut c1 = nc;
                        while c0 < c1 {
                            let mid = (c0 + c1) / 2;
                            if cst[mid] <= g {
                                c0 = mid + 1;
                            } else {
                                c1 = mid;
                            }
                        }
                        let ns = if a0 < nr { nruns[2 * a0] } else { glen };
                        let ce = if c0 < nc { cst[c0] } else { glen };
                        if a0 < nr && nruns[2 * a0] <= g { g } else { ns.min(ce) }
                    };
                    if lim < g + 32 {
                        continue;
                    }
                    cnt += 1;
                    if mode == 0 {
                        if cnt > cap {
                            break;
                        }
                        continue;
                    }
                    // a hit: the block of its diagonal already covering the window widens its window range, else a new block
                    let h = g;
                    let dd = h - w;
                    let mut found = false;
                    let mut k = 0u32;
                    while k < nm && !found {
                        let rlr = mem[4 * k + 2];
                        if mem[4 * k] == dd && mem[4 * k + 1] == si && (rlr & 0xffff) <= w && w + 32 <= (rlr >> 16) {
                            let ww = mem[4 * k + 3];
                            mem[4 * k + 3] = (ww & 0xffff).max(w) | ((ww >> 16).min(w + 32) << 16);
                            found = true;
                        }
                        k += 1;
                    }
                    if found {
                        continue;
                    }
                    if nm == mmax {
                        give_back();
                    }
                    // backwards from (w, h): exact bases before them down to the barrier (`Ref::bwd_limit`, `Ref::bwd0`)
                    let bl = if h == 0 {
                        0
                    } else if ((h - 1) >> 16) < nl && lims[2 * ((h - 1) >> 16)] <= lims[2 * ((h - 1) >> 16) + 1] {
                        lims[2 * ((h - 1) >> 16)]
                    } else {
                        let mut c0 = 0u32;
                        let mut c1 = nc;
                        while c0 < c1 {
                            let mid = (c0 + c1) / 2;
                            if cst[mid] < h {
                                c0 = mid + 1;
                            } else {
                                c1 = mid;
                            }
                        }
                        let mut a0 = 0u32;
                        let mut a1 = nr;
                        while a0 < a1 {
                            let mid = (a0 + a1) / 2;
                            if nruns[2 * mid + 1] < h {
                                a0 = mid + 1;
                            } else {
                                a1 = mid;
                            }
                        }
                        let pe = if a0 > 0 { nruns[2 * a0 - 1] } else { 0 };
                        if a0 < nr && nruns[2 * a0] < h { h } else { cst[c0 - 1].max(pe) }
                    };
                    let blim = w.min(h - bl);
                    let mut back_n = blim;
                    let mut i = 0u32;
                    while i < blim {
                        let kq = (blim - i).min(16);
                        let mut rw = 0u32;
                        let mut u = 0u32;
                        while u < kq {
                            let p = w - i - kq + u;
                            let b = if si == 0 { es[p] } else { 3 - es[n - 1 - p] };
                            rw |= b << (2 * u);
                            u += 1;
                        }
                        let a = h - i - kq;
                        let qa = a >> 4;
                        let sa = (a & 15) * 2;
                        let x0 = if qa < nw { gw[qa] } else { 0 };
                        let x1 = if qa + 1 < nw { gw[qa + 1] } else { 0 };
                        let gv = if sa == 0 { x0 } else { (x0 >> sa) | (x1 << (32 - sa)) };
                        let xx = (rw ^ gv) & mask(kq);
                        if xx != 0 {
                            back_n = i + (kq - 1 - hsb(xx) / 2);
                            break;
                        }
                        i += kq;
                    }
                    // forwards from (w + 32, h + 32) (`Ref::fwd_limit`, `Ref::fwd0`)
                    let gf = h + 32;
                    let qf = w + 32;
                    let mut fwd_n = 0u32;
                    if gf < glen {
                        let fb = gf >> 16;
                        let fl = if fb < nl && lims[2 * fb] <= lims[2 * fb + 1] {
                            lims[2 * fb + 1]
                        } else {
                            let mut a0 = 0u32;
                            let mut a1 = nr;
                            while a0 < a1 {
                                let mid = (a0 + a1) / 2;
                                if nruns[2 * mid + 1] <= gf {
                                    a0 = mid + 1;
                                } else {
                                    a1 = mid;
                                }
                            }
                            let mut c0 = 0u32;
                            let mut c1 = nc;
                            while c0 < c1 {
                                let mid = (c0 + c1) / 2;
                                if cst[mid] <= gf {
                                    c0 = mid + 1;
                                } else {
                                    c1 = mid;
                                }
                            }
                            let ns = if a0 < nr { nruns[2 * a0] } else { glen };
                            let ce = if c0 < nc { cst[c0] } else { glen };
                            if a0 < nr && nruns[2 * a0] <= gf { gf } else { ns.min(ce) }
                        };
                        let flim = (n - qf).min(fl - gf);
                        fwd_n = flim;
                        let mut i2 = 0u32;
                        while i2 < flim {
                            let kq = (flim - i2).min(16);
                            let mut rw = 0u32;
                            let mut u = 0u32;
                            while u < kq {
                                let p = qf + i2 + u;
                                let b = if si == 0 { es[p] } else { 3 - es[n - 1 - p] };
                                rw |= b << (2 * u);
                                u += 1;
                            }
                            let a = gf + i2;
                            let qa = a >> 4;
                            let sa = (a & 15) * 2;
                            let x0 = if qa < nw { gw[qa] } else { 0 };
                            let x1 = if qa + 1 < nw { gw[qa + 1] } else { 0 };
                            let gv = if sa == 0 { x0 } else { (x0 >> sa) | (x1 << (32 - sa)) };
                            let xx = (rw ^ gv) & mask(kq);
                            if xx != 0 {
                                fwd_n = i2 + ctz(xx) / 2;
                                break;
                            }
                            i2 += kq;
                        }
                    }
                    let rl = w - back_n;
                    let rr = w + 32 + fwd_n;
                    mem[4 * nm] = dd;
                    mem[4 * nm + 1] = si;
                    mem[4 * nm + 2] = rl | (rr << 16);
                    mem[4 * nm + 3] = w | ((w + 32) << 16);
                    nm += 1;
                }
                if mode == 0 {
                    if cnt > cap {
                        rep = 1;
                        mode = 2;
                    } else {
                        mode = 1;
                    }
                } else {
                    mode = 2;
                }
            }
        }
        si += 1;
    }
    st = nm | (rep << 16);
}

/// The genome as 32-bit words (16 bases each): the index's own bytes when they are aligned, else a copy
enum Words<'a> {
    Mapped(ResidentRef<'a, u32>),
    Copied(Resident<u32>),
}

/// The tables of `seed_read`, on the device once for the run
pub(crate) struct Tabs<'a> {
    base: ResidentRef<'a, u32>,
    bits: ResidentRef<'a, u32>,
    pos: ResidentRef<'a, u32>,
    gw: Words<'a>,
    lims: Resident<u32>,
    nruns: Resident<u32>,
    cst: Resident<u32>,
    hcode: Resident<u32>,
    hcount: Resident<u32>,
    glen: u32,
}

/// little-endian u32 words of bytes whose start and length allow it
fn words(b: &[u8]) -> Option<&[u32]> {
    // SAFETY: any 4 bytes are a valid u32
    let (head, mid, tail) = unsafe { b.align_to::<u32>() };
    (head.is_empty() && tail.is_empty() && cfg!(target_endian = "little")).then_some(mid)
}

/// The tables when kernels may run on a device and the reads are seeded without sample variants (else None: every read on
/// the pool). Their upload starts here; until it is done the pool maps every read.
pub(crate) fn tabs<'a>(r: &Ref<'a>) -> Option<Tabs<'a>> {
    if !r.var.is_empty() || !he_gpu::present() {
        return None;
    }
    let g = r.ix.genome_bytes();
    let gw = match words(g) {
        Some(w) => Words::Mapped(ResidentRef::new(w)),
        None => Words::Copied(Resident::new(g.chunks(4).map(|c| c.iter().rev().fold(0u32, |w, &x| (w << 8) | x as u32)).collect())),
    };
    let (base, bits, heavy) = r.ix.seed_tables();
    // SAFETY: a u64 slice viewed as its bytes
    let bits_b = unsafe { std::slice::from_raw_parts(bits.as_ptr() as *const u8, std::mem::size_of_val(bits)) };
    let flat = |v: &[(u32, u32)]| -> Vec<u32> { v.iter().flat_map(|&(a, z)| [a, z]).collect() };
    Some(Tabs {
        base: ResidentRef::new(base),
        bits: ResidentRef::new(words(bits_b)?),
        pos: ResidentRef::new(r.ix.positions()),
        gw,
        lims: Resident::new(flat(&r.lims)),
        nruns: Resident::new(flat(&r.nruns)),
        cst: Resident::new(r.cstarts.clone()),
        hcode: Resident::new(heavy.iter().map(|x| x.0).collect()),
        hcount: Resident::new(heavy.iter().map(|x| x.1).collect()),
        glen: r.len,
    })
}

/// `f(i, first seeds)` for every read of `seqs` (as read): the seeds from the device where it took the read, None where the
/// read is to be seeded on the CPU (by `f`, as `map_read` does)
pub(crate) fn map_batch<O: Send>(t: &Tabs, r: &Ref, cfg: &Cfg, seqs: &[&[u8]], f: impl Fn(usize, Option<Seeds>) -> O + Sync) -> Vec<O> {
    let gw: &dyn TabSrc<u32> = match &t.gw {
        Words::Mapped(x) => x,
        Words::Copied(x) => x,
    };
    let cap = cfg.max_hits.min(u32::MAX as usize / 64) as u32;
    let glen = r.len as i64;
    let fin = |i: usize, mem: &[u32], st: u32| f(i, Some(decode(seqs[i], st, mem, glen)));
    seed_read_with(seqs, cap, MMAX, crate::wmemo::COST_MIN as u32, &t.base, &t.bits, &t.pos, gw, &t.lims, &t.nruns, &t.cst, &t.hcode, &t.hcount, t.glen, |i| f(i, None), fin)
}

/// A read's `Seeds` from the device's blocks (the read is ACGT only and at least a window long: else it was given back)
fn decode(seq: &[u8], st: u32, mem: &[u32], glen: i64) -> Seeds {
    debug_assert!(seq.len() >= W);
    let s: Vec<u8> = seq.iter().map(|&b| crate::enc(b).unwrap_or(0)).collect();
    let rcs: Vec<u8> = s.iter().rev().map(|&b| 3 - b).collect();
    let strands = [&s[..], &rcs[..]].map(codes);
    let mut mems: [Mems; 2] = Default::default();
    for b in mem.chunks_exact(4).take((st & 0xffff) as usize) {
        // the diagonal h - w in u32 arithmetic: below the genome's length it is itself, above it a negative one
        let d = if (b[0] as i64) < glen { b[0] as i64 } else { b[0] as i64 - (1i64 << 32) };
        mems[b[1] as usize].push(((d, (b[2] & 0xffff) as usize), ((b[2] >> 16) as usize, (b[3] & 0xffff) as usize, (b[3] >> 16) as usize)));
    }
    // a block is found once, so the keys are distinct (as in `seed`)
    for m in &mut mems {
        m.sort_unstable_by_key(|x| x.0);
    }
    Seeds { rcs, strands, mems, repeat_skipped: (st >> 16) & 1 == 1 }
}
