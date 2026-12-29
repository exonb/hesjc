//! The blocks of the pattern keys as versions 8 and 9 wrote them, read only (`keys.rs`: today's layout): a flag tuple holds the clip,
//! every length is stored as it is.
use crate::col::get_col;
use crate::keys::{unzz, MAX_JUNCTIONS};
use crate::types::{qual, Cur, ExKey, Indel, SpKey};
use anyhow::{anyhow, bail, Result};

pub(crate) fn splice_block(b: &[u8], n: usize, ref_id: u32, out: &mut Vec<(SpKey, u32)>) -> Result<()> {
    let mut r = Cur::new(b);
    let nd = r.varint()? as usize;
    if nd > n {
        bail!("sjc: bad flag table");
    }
    let mut dict = Vec::with_capacity(nd);
    for _ in 0..nd {
        dict.push((r.u8()?, r.u8()?, r.u8()?, r.u8()?, r.varint()? as u16));
    }
    let idx = get_col(&mut r, n)?;
    let same = get_col(&mut r, n)?;
    let m = same.iter().filter(|&&x| x == 0).count();
    let nj = get_col(&mut r, m)?;
    // no read has as many junctions: a damaged block, not a size to allocate
    if nj.iter().any(|&x| x == 0 || x > MAX_JUNCTIONS) {
        bail!("sjc: splice pattern without junction, or with too many");
    }
    let tj: usize = nj.iter().map(|&x| x as usize).sum();
    let js0 = if m > 0 { r.varint()? as u32 } else { 0 };
    let step = get_col(&mut r, m.saturating_sub(1))?;
    let intr = get_col(&mut r, tj)?;
    let inner = get_col(&mut r, tj.saturating_sub(m))?;
    let (l, rr, cnt, bc) = (get_col(&mut r, n)?, get_col(&mut r, n)?, get_col(&mut r, n)?, get_col(&mut r, n)?);
    // the indels (a block without any has none)
    let has = if r.done() { vec![0; n] } else { get_col(&mut r, n)? };
    let ni = has.iter().filter(|&&x| x != 0).count();
    let (net, cl, cr, cb) = if ni > 0 {
        let net = get_col(&mut r, ni)?;
        // junctions of the patterns with indels: known once the chains are rebuilt, so the columns are read with their total
        let tj_ind = {
            let (mut c, mut t, mut k) = (0usize, 0usize, 0usize);
            for i in 0..n {
                if same[i] == 0 {
                    k = nj[c] as usize;
                    c += 1;
                }
                if has[i] != 0 {
                    t += k;
                }
            }
            t
        };
        (net, get_col(&mut r, tj_ind)?, get_col(&mut r, tj_ind)?, get_col(&mut r, tj_ind)?)
    } else {
        (vec![], vec![], vec![], vec![])
    };
    if !r.done() || same.first().is_some_and(|&x| x != 0) {
        bail!("sjc: bad splice block");
    }
    let (mut a_ind, mut a_cut) = (0usize, 0usize);
    let (mut c, mut ii, mut ie, mut js) = (0usize, 0usize, 0usize, js0);
    let mut j: Vec<(u32, u32)> = Vec::new();
    out.reserve(n);
    for i in 0..n {
        if same[i] == 0 {
            if c > 0 {
                js = js.wrapping_add(step[c - 1] as u32);
            }
            let k = nj[c] as usize;
            j = Vec::with_capacity(k);
            let mut s0 = js;
            for w in 0..k {
                if w > 0 {
                    s0 = j[w - 1].1.wrapping_add(inner[ie] as u32);
                    ie += 1;
                }
                j.push((s0, s0.wrapping_add(intr[ii] as u32)));
                ii += 1;
            }
            c += 1;
        }
        let (ori, xs, flags, pq, clip) = *dict.get(idx[i] as usize).ok_or_else(|| anyhow!("sjc: bad flag index"))?;
        let (pair, qual) = qual::unpack(pq);
        let ind = if has[i] != 0 {
            let cut = (0..j.len()).map(|w| (cl[a_cut + w] as u16, cr[a_cut + w] as u16, unzz(cb[a_cut + w]))).collect();
            a_cut += j.len();
            a_ind += 1;
            Some(Box::new(Indel { net: unzz(net[a_ind - 1]), cut }))
        } else {
            None
        };
        out.push((SpKey { ref_id, ori, xs, flags, pair, qual, clip, lclip: 0, tail: 0, l: l[i] as u32, r: rr[i] as u32, j: crate::types::Juncs::from(&j[..]), bc: bc[i] as u32, ind }, cnt[i] as u32));
    }
    Ok(())
}

pub(crate) fn exon_block(b: &[u8], n: usize, ref_id: u32, out: &mut Vec<(ExKey, u32)>) -> Result<()> {
    let mut r = Cur::new(b);
    let nd = r.varint()? as usize;
    if nd > n {
        bail!("sjc: bad flag table");
    }
    let mut dict = Vec::with_capacity(nd);
    for _ in 0..nd {
        dict.push((r.u8()?, r.u8()?, r.u8()?, r.varint()? as u16));
    }
    let idx = get_col(&mut r, n)?;
    let s0 = if n > 0 { r.varint()? as u32 } else { 0 };
    let step = get_col(&mut r, n.saturating_sub(1))?;
    let (alen, cnt, bc) = (get_col(&mut r, n)?, get_col(&mut r, n)?, get_col(&mut r, n)?);
    let net = if r.done() { vec![0; n] } else { get_col(&mut r, n)? };
    if !r.done() {
        bail!("sjc: bad exon block");
    }
    let mut start0 = s0;
    out.reserve(n);
    for i in 0..n {
        if i > 0 {
            start0 = start0.wrapping_add(step[i - 1] as u32);
        }
        let (ori, flags, pq, clip) = *dict.get(idx[i] as usize).ok_or_else(|| anyhow!("sjc: bad flag index"))?;
        let (pair, qual) = qual::unpack(pq);
        out.push((ExKey { ref_id, ori, flags, pair, qual, clip, lclip: 0, tail: 0, start0, alen: alen[i] as u32, bc: bc[i] as u32, net: unzz(net[i]) }, cnt[i] as u32));
    }
    Ok(())
}
