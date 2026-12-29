//! The record codec of v4 / v5 files: one record after the other, delta-coded positions per reference (`st`: the reference and
//! the last start). `lay` 0: files before the `pair` byte; `bc`: a barcode varint after each record (`.ssjc`).
use anyhow::{bail, Result};
use hesjc_sjc::{Cur, ExKey, SpKey};

pub fn sp(r: &mut Cur, st: &mut (u32, u32), lay: u8, bc: bool) -> Result<(SpKey, u32)> {
    let ref_id = r.varint()? as u32;
    if ref_id != st.0 {
        *st = (ref_id, 0);
    }
    let ori = r.u8()?;
    let xs = r.u8()?;
    let flags = r.u8()?;
    let pair = if lay >= 1 { r.u8()? } else { 0 };
    let clip = r.varint()? as u16;
    let l = r.varint()? as u32;
    let rr = r.varint()? as u32;
    let cnt = r.varint()? as u32;
    let nj = r.varint()? as usize;
    if nj == 0 {
        bail!("sjc: splice pattern without junction");
    }
    let mut j = Vec::with_capacity(nj);
    let js0 = st.1 + r.varint()? as u32;
    let je0 = js0 + r.varint()? as u32;
    j.push((js0, je0));
    st.1 = js0;
    let mut prev_je = je0;
    for _ in 1..nj {
        let js = prev_je + r.varint()? as u32;
        let je = js + r.varint()? as u32;
        j.push((js, je));
        prev_je = je;
    }
    let bc = if bc { r.varint()? as u32 } else { 0 };
    Ok((SpKey { ref_id, ori, xs, flags, pair, qual: 0, clip, lclip: 0, tail: 0, l, r: rr, j: j.into(), bc, ind: None }, cnt))
}

pub fn ex(r: &mut Cur, st: &mut (u32, u32), lay: u8, bc: bool) -> Result<(ExKey, u32)> {
    let ref_id = r.varint()? as u32;
    if ref_id != st.0 {
        *st = (ref_id, 0);
    }
    let ori = r.u8()?;
    let flags = r.u8()?;
    let pair = if lay >= 1 { r.u8()? } else { 0 };
    let clip = r.varint()? as u16;
    let start0 = st.1 + r.varint()? as u32;
    let alen = r.varint()? as u32;
    let cnt = r.varint()? as u32;
    st.1 = start0;
    let bc = if bc { r.varint()? as u32 } else { 0 };
    Ok((ExKey { ref_id, ori, flags, pair, qual: 0, clip, lclip: 0, tail: 0, start0, alen, bc, net: 0 }, cnt))
}

/// `n` records of a table read one after the other into a table
pub fn table<K: hesjc_sjc::Rec>(n: usize, mut next: impl FnMut(&mut (u32, u32)) -> Result<(K, u32)>) -> Result<hesjc_sjc::Tab<K>> {
    let mut b = hesjc_sjc::TabBuilder::new();
    let mut st = (u32::MAX, 0);
    for _ in 0..n {
        let (k, c) = next(&mut st)?;
        b.push(&k, c);
    }
    Ok(b.finish())
}
