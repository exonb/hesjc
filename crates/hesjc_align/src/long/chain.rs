//! Anchors of a long read and their chains.
//!
//! Every 16-mer of the read is looked up in the minimizer index: a stored place whose 16-mer the read holds without an
//! error is an anchor, whatever the errors around it (a minimizer of the read itself would need 32 clean bases). At 6.5 %
//! errors that is one anchor per ~27 bases.
use crate::genome::Ref;
use crate::{Index, K};

/// (genome, read) starts of a 16-mer match
pub type Anchor = (u32, u32);

pub struct Chain {
    pub rc: bool,
    pub score: f32,
    pub a: Vec<Anchor>,
}

/// longest intron
pub const INTRON_MAX: u32 = 600_000;
/// a genome gap up to this is a deletion, a longer one an intron
pub const DEL_MAX: u32 = 30;
/// anchors looked back at
const BACK: usize = 64;

/// chains with this share of the best one's score are aligned
const KEEP: f32 = 0.6;

/// The anchors of the read `s`, those of 16-mers stored at more than `cap` places left out; by genome position.
fn anchors(ix: &Index, s: &[u8], cap: usize, codes: &mut Vec<u32>) -> Vec<Anchor> {
    let mut c = 0u32;
    codes.clear();
    codes.extend(s.iter().map(|&b| {
        c = c << 2 | b as u32;
        c
    }));
    let codes = &codes[K - 1..];
    codes.iter().for_each(|&c| ix.prefetch_off(c));
    codes.iter().for_each(|&c| ix.prefetch_bits(c));
    let hits: Vec<&[u32]> = codes
        .iter()
        .map(|&c| {
            let h = ix.hits(c);
            let h = if h.len() > cap { &[] } else { h };
            Index::prefetch_hits(h);
            h
        })
        .collect();
    let mut v: Vec<Anchor> = hits.iter().enumerate().flat_map(|(i, h)| h.iter().map(move |&g| (g, i as u32))).collect();
    v.sort_unstable();
    v
}

/// Colinear chains of the anchors, best first. A step gains the new bases it covers; an indel costs by its length, an intron by
/// the logarithm of its length, about 7 bases at 1 kb.
fn link(r: &Ref, v: &[Anchor], rc: bool, out: &mut Vec<Chain>) {
    let ends = &r.cstarts;
    let mut ci = 0;
    let mut f: Vec<(f32, u32)> = Vec::with_capacity(v.len());
    // first anchor of the contig
    let mut from = 0;
    for (i, &(g, q)) in v.iter().enumerate() {
        while ci + 1 < ends.len() && ends[ci + 1] <= g {
            ci += 1;
            from = i;
        }
        let mut best = (K as f32, u32::MAX);
        for j in (from.max(i.saturating_sub(BACK))..i).rev() {
            let (dg, dq) = (g - v[j].0, q as i64 - v[j].1 as i64);
            if dg > INTRON_MAX {
                break;
            }
            if dq <= 0 || dg == 0 {
                continue;
            }
            let gap = dg as i64 - dq;
            let cost = match gap {
                0 => 0.0,
                x if x > DEL_MAX as i64 => 2.0 + 0.5 * (x as f32).log2(),
                x => 1.0 + 0.15 * x.unsigned_abs() as f32,
            };
            let s = f[j].0 + (dg as f32).min(dq as f32).min(K as f32) - cost;
            if s > best.0 {
                best = (s, j as u32);
            }
        }
        f.push(best);
    }
    let mut order: Vec<u32> = (0..v.len() as u32).collect();
    order.sort_unstable_by(|&a, &b| f[b as usize].0.total_cmp(&f[a as usize].0).then(a.cmp(&b)));
    let mut used = vec![false; v.len()];
    // a chain scores no more than its end: below the share that is aligned no more are made, once there is one of several anchors (`chains`)
    let min = order.first().map_or(0.0, |&e| KEEP * f[e as usize].0);
    let mut several = false;
    for e in order {
        if several && f[e as usize].0 < min {
            break;
        }
        if used[e as usize] {
            continue;
        }
        let (mut i, mut a) = (e, vec![]);
        while i != u32::MAX && !used[i as usize] {
            used[i as usize] = true;
            a.push(v[i as usize]);
            i = f[i as usize].1;
        }
        a.reverse();
        several |= a.len() > 1;
        out.push(Chain { rc, score: f[e as usize].0 - if i == u32::MAX { 0.0 } else { f[i as usize].0 }, a });
    }
}

/// The chains worth aligning, best first: `q` is the read and its reverse complement. 16-mers of repeats join only when the others
/// place nothing. And whether chains about as good as the best were left out: more copies of a repeat than are aligned.
pub fn chains(r: &Ref, q: [&[u8]; 2], codes: &mut Vec<u32>) -> (Vec<Chain>, bool) {
    // by the bases to align
    let most = (16_000 / q[0].len().max(1)).clamp(8, 64);
    let mut out = vec![];
    if q[0].len() < K {
        return (out, false);
    }
    for cap in [64, 1024] {
        for (rc, s) in q.iter().enumerate() {
            link(r, &anchors(r.ix, s, cap, codes), rc == 1, &mut out);
        }
        // one 16-mer alone may be chance: look again with the repeats
        out.retain(|c: &Chain| c.score > 0.0);
        if out.iter().any(|c| c.a.len() > 1) {
            break;
        }
    }
    out.sort_by(|a, b| b.score.total_cmp(&a.score));
    // a processed copy has no introns to pay for and no anchors lost to junctions: the base-level score decides between them
    let min = out.first().map_or(0.0, |c| KEEP * c.score);
    out.retain(|c| c.score >= min);
    let more = out.get(most).is_some_and(|c| c.score >= 0.9 * out[0].score);
    out.truncate(most);
    (out, more)
}
