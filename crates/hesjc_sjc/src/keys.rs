//! The pattern keys (`SpKey`, `ExKey`): their geometry, the canonical order of a table and the column layout of a block
//! (`col.rs`: 1-2 bytes a pattern, no general-purpose compression). A block of v10 starts with a 0 byte, which no older block does
//! (they start with the number of their flag tuples, never 0); a block of v11 with two (v10 follows its 0 with that number). Blocks
//! of every layout are read, also side by side in one file; v11 adds the clip side column.
use crate::col::{get_col, put_col, put_varint};
use crate::types::{flags, outcome, qual, tail, Canon, Cur, ExKey, Indel, Juncs, Rec, ScanStats, SpKey, Tab, TabBuilder, MERGED_CLIP};
use anyhow::{bail, Result};

impl ScanStats {
    pub fn add(&mut self, o: &ScanStats) {
        self.n_records += o.n_records;
        self.n_paired += o.n_paired;
        for i in 0..outcome::N {
            self.outcomes[i] += o.outcomes[i];
        }
    }
}

/// zigzag code of a signed column value
fn zz(v: i16) -> u64 {
    (((v as i32) << 1) ^ ((v as i32) >> 31)) as u32 as u64
}
pub(crate) fn unzz(u: u64) -> i16 {
    let u = u as u32;
    ((u >> 1) as i32 ^ -((u & 1) as i32)) as i16
}

/// The value most of them have, when at least a quarter do (reads of one length); 0 = none (merged fragments).
fn common(v: &[i64]) -> i64 {
    let mut s = v.to_vec();
    s.sort_unstable();
    s.chunk_by(|a, b| a == b).max_by_key(|g| g.len()).filter(|g| 4 * g.len() >= v.len() && g[0] > 0).map_or(0, |g| g[0])
}
fn zz64(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}
fn unzz64(u: u64) -> i64 {
    (u >> 1) as i64 ^ -((u & 1) as i64)
}

/// A column as two, by a bit the reader knows of each value before it reads them: each half has its own code.
fn put_split(b: &mut Vec<u8>, v: &[u64], first: impl Fn(usize) -> bool) {
    let (x, y): (Vec<(usize, u64)>, Vec<(usize, u64)>) = v.iter().copied().enumerate().partition(|x| first(x.0));
    for h in [x, y] {
        put_col(b, &h.into_iter().map(|x| x.1).collect::<Vec<_>>());
    }
}
fn get_split(r: &mut Cur, n: usize, first: impl Fn(usize) -> bool) -> Result<Vec<u64>> {
    let k = (0..n).map(|i| first(i) as usize).sum::<usize>();
    let (x, y) = (get_col(r, k)?, get_col(r, n - k)?);
    if k == 0 || k == n {
        return Ok(if k == 0 { y } else { x });
    }
    // without a branch: the bit is as good as random
    let (mut i, mut j) = (0, 0);
    Ok((0..n)
        .map(|q| {
            let f = first(q);
            let v = if f { x[i.min(k - 1)] } else { y[j.min(n - k - 1)] };
            i += f as usize;
            j += !f as usize;
            v
        })
        .collect())
}

/// The flag tuples of a block.
fn get_dict<const N: usize>(r: &mut Cur, n: usize) -> Result<Vec<[u8; N]>> {
    let nd = r.varint()? as usize;
    if nd > n {
        bail!("sjc: bad flag table");
    }
    (0..nd)
        .map(|_| {
            let mut c = [0u8; N];
            for x in &mut c {
                *x = r.u8()?;
            }
            Ok(c)
        })
        .collect()
}
/// Every tuple number is one of the `nd`.
fn known(idx: &[u64], nd: usize) -> Result<()> {
    if idx.iter().max().is_some_and(|&x| x >= nd as u64) {
        bail!("sjc: bad flag index");
    }
    Ok(())
}
/// Steps back to values: where `run(i)`, value i is stored as the step from the one before.
fn sum_runs(v: &mut [u64], run: impl Fn(usize) -> bool) {
    let mut last = 0u32;
    for (i, x) in v.iter_mut().enumerate() {
        last = (*x as u32).wrapping_add(if run(i) { last } else { 0 });
        *x = last as u64;
    }
}

/// The layout of a block (`put_block` writes the newest): 9 (v8, v9), 10 (a 0 byte) or 11 (two), and where its columns start.
fn layout(b: &[u8]) -> (u8, usize) {
    match b {
        [0, 0, ..] => (11, 2),
        [0, ..] => (10, 1),
        _ => (9, 0),
    }
}

/// The clip side column (v11): of each clipped pattern where its clip is (0 all after the alignment, 1 all before, 2 + `lclip` on
/// both sides) and its `tail` bits, as one value. Most clips are on one side and plain: about a bit a clipped pattern.
fn side_code(clip: u16, lclip: u16, t: u8) -> u64 {
    let at = match lclip {
        0 => 0,
        l if l == clip => 1,
        l => 2 + l as u64,
    };
    at << 2 | (t & (tail::A_RIGHT | tail::T_LEFT)) as u64
}
fn side_of(clip: u16, v: u64) -> (u16, u8) {
    let lclip = match v >> 2 {
        0 => 0,
        1 => clip,
        l => (l - 2) as u16,
    };
    (lclip, (v & 3) as u8)
}
/// The sides of the clipped patterns (`clipped(i)`) of a block, of clip `clip[i]`, the others 0; all 0 in a block before v11.
fn get_sides(r: &mut Cur, lay: u8, clip: &[u64], clipped: impl Fn(usize) -> bool) -> Result<Vec<(u16, u8)>> {
    let n = clip.len();
    if lay < 11 {
        return Ok(vec![(0, 0); n]);
    }
    let k = (0..n).filter(|&i| clipped(i)).count();
    let mut it = get_col(r, k)?.into_iter();
    Ok((0..n).map(|i| if clipped(i) { it.next().map_or((0, 0), |v| side_of(clip[i] as u16, v)) } else { (0, 0) }).collect())
}

impl SpKey {
    /// the strand of the XS tag (the aligner's splice motif): b'+' / b'-', None without a tag
    pub fn xs_strand(&self) -> Option<u8> {
        match self.xs {
            1 => Some(b'+'),
            2 => Some(b'-'),
            _ => None,
        }
    }
    pub fn start0(&self) -> i64 {
        self.j[0].0 as i64 - self.l as i64
    }
    /// 0-based exclusive end of the alignment
    pub fn end0(&self) -> i64 {
        self.j[self.j.len() - 1].1 as i64 + self.r as i64
    }
    pub fn merged(&self) -> bool {
        self.clip == MERGED_CLIP
    }
    /// total read length including clipped bases (exact when the indels are recorded, v7); of a merged fragment its aligned bases
    pub fn total_len(&self) -> i64 {
        let mut t = self.l as i64 + self.r as i64 + if self.merged() { 0 } else { self.clip as i64 } + self.ind.as_ref().map_or(0, |x| x.net as i64);
        for k in 1..self.j.len() {
            t += self.j[k].0 as i64 - self.j[k - 1].1 as i64;
        }
        t
    }
    pub fn len_ok(&self, rl: i64) -> bool {
        self.merged() || self.total_len() == rl
    }
    /// Aligned blocks [s, e).
    pub fn blocks(&self) -> Vec<(i64, i64)> {
        self.block_iter().collect()
    }
    /// [`blocks`](Self::blocks) without the vector.
    pub fn block_iter(&self) -> impl ExactSizeIterator<Item = (i64, i64)> + '_ {
        let n = self.j.len();
        (0..n + 1).map(move |k| {
            let s = if k == 0 { self.start0() } else { self.j[k - 1].1 as i64 };
            let e = if k == n { self.end0() } else { self.j[k].0 as i64 };
            (s, e)
        })
    }
    /// (left block length, right block length) around junction `k` (regtools anchors).
    pub fn anchors(&self, k: usize) -> (i64, i64) {
        let n = self.j.len();
        let left = if k == 0 { self.l as i64 } else { self.j[k].0 as i64 - self.j[k - 1].1 as i64 };
        let right = if k + 1 == n { self.r as i64 } else { self.j[k + 1].0 as i64 - self.j[k].1 as i64 };
        (left, right)
    }
    /// Anchors of junction `k` as regtools takes them: the aligned bases next to the junction up to the nearest insertion or
    /// deletion (the block lengths when the read has none, or when they are not recorded).
    pub fn anchors_contig(&self, k: usize) -> (i64, i64) {
        let (a, b) = self.anchors(k);
        match self.ind.as_ref().and_then(|x| x.cut.get(k)) {
            Some(&(cl, cr, _)) => (a.min(cl as i64), b.min(cr as i64)),
            None => (a, b),
        }
    }
    /// Aligned bases of the read to the left of junction `k` (MAJIQ position).
    pub fn offset(&self, k: usize) -> i64 {
        let mut o = self.l as i64;
        for i in 1..=k {
            o += self.j[i].0 as i64 - self.j[i - 1].1 as i64;
        }
        o
    }
}

impl ExKey {
    pub fn merged(&self) -> bool {
        self.clip == MERGED_CLIP
    }
    pub fn total_len(&self) -> i64 {
        self.alen as i64 + if self.merged() { 0 } else { self.clip as i64 } + self.net as i64
    }
    pub fn len_ok(&self, rl: i64) -> bool {
        self.merged() || self.total_len() == rl
    }
    pub fn end0(&self) -> i64 {
        self.start0 as i64 + self.alen as i64
    }
}

impl Canon for SpKey {
    fn canon(&self, b: &Self) -> std::cmp::Ordering {
        self.ref_id
            .cmp(&b.ref_id)
            .then_with(|| self.j.cmp(&b.j))
            .then_with(|| (self.ori, self.xs, self.flags, self.pair, self.qual, self.clip, self.l, self.r, self.lclip, self.tail, self.bc).cmp(&(b.ori, b.xs, b.flags, b.pair, b.qual, b.clip, b.l, b.r, b.lclip, b.tail, b.bc)))
            .then_with(|| self.ind.cmp(&b.ind))
    }
    fn lead(&self) -> (u32, u32) {
        (self.ref_id, self.j[0].0)
    }
    fn same_pattern(&self, b: &Self) -> bool {
        (self.ref_id, self.ori, self.xs, self.flags, self.pair, self.qual, self.clip, self.l, self.r, self.lclip, self.tail) == (b.ref_id, b.ori, b.xs, b.flags, b.pair, b.qual, b.clip, b.l, b.r, b.lclip, b.tail) && self.j == b.j
    }
    fn bc_mut(&mut self) -> &mut u32 {
        &mut self.bc
    }
}

impl Canon for ExKey {
    fn canon(&self, b: &Self) -> std::cmp::Ordering {
        (self.ref_id, self.start0, self.alen, self.ori, self.flags, self.pair, self.qual, self.clip, self.lclip, self.tail, self.bc, self.net).cmp(&(b.ref_id, b.start0, b.alen, b.ori, b.flags, b.pair, b.qual, b.clip, b.lclip, b.tail, b.bc, b.net))
    }
    fn lead(&self) -> (u32, u32) {
        (self.ref_id, self.start0)
    }
    fn same_pattern(&self, b: &Self) -> bool {
        (self.ref_id, self.start0, self.alen, self.ori, self.flags, self.pair, self.qual, self.clip, self.lclip, self.tail) == (b.ref_id, b.start0, b.alen, b.ori, b.flags, b.pair, b.qual, b.clip, b.lclip, b.tail)
    }
    fn bc_mut(&mut self) -> &mut u32 {
        &mut self.bc
    }
}

pub(crate) fn sort_canon<K: Canon + Send>(v: &mut Vec<(K, u32)>) {
    he_par::sort_unstable_by(v, |a, b| a.0.canon(&b.0));
}

/// Sorted runs of patterns -> one table, summing the counts of equal keys: the result is the table a single sort of all
/// contributions would give. A merge over the heads of the runs (few runs: the smallest head is found by a scan).
pub fn merge_runs<K: Rec + Canon>(runs: &[&Tab<K>]) -> Tab<K> {
    use std::cmp::Ordering;
    let mut its: Vec<_> = runs.iter().map(|t| t.iter()).collect();
    let mut heads: Vec<Option<(K, u32)>> = its.iter_mut().map(|i| i.next()).collect();
    let mut b = TabBuilder::new();
    let mut cur: Option<(K, u32)> = None;
    loop {
        let mut m: Option<usize> = None;
        for (i, h) in heads.iter().enumerate() {
            if let Some((k, _)) = h {
                if m.is_none_or(|j| k.canon(&heads[j].as_ref().unwrap().0) == Ordering::Less) {
                    m = Some(i);
                }
            }
        }
        let Some(i) = m else { break };
        let (k, c) = std::mem::replace(&mut heads[i], its[i].next()).unwrap();
        match &mut cur {
            Some((ck, cc)) if ck.canon(&k) == Ordering::Equal => *cc += c,
            _ => {
                if let Some((ck, cc)) = cur.replace((k, c)) {
                    b.push(&ck, cc);
                }
            }
        }
    }
    if let Some((ck, cc)) = cur {
        b.push(&ck, cc);
    }
    b.finish()
}

/// The merge of whole tables (`merge_runs`), reference by reference in parallel: blocks never span two, so it is the same table.
pub fn merge_tabs<K: Rec + Canon>(tabs: &[&Tab<K>]) -> Tab<K> {
    let n_refs = tabs.iter().filter_map(|t| t.blocks.last()).map(|b| b.ref_id as usize + 1).max().unwrap_or(0);
    let parts = he_par::map_range(n_refs, |r| {
        let of: Vec<Tab<K>> = tabs.iter().map(|t| t.of_ref(r as u32)).collect();
        merge_runs(&of.iter().collect::<Vec<_>>())
    });
    Tab::concat(parts)
}

/// More junctions than any read has (the longest human transcript has 363 exons)
pub(crate) const MAX_JUNCTIONS: u64 = 1 << 16;

impl Rec for SpKey {
    const BLOCK: usize = 8192;
    fn ref_id(&self) -> u32 {
        self.ref_id
    }
    fn span(&self) -> (i64, i64) {
        (self.start0(), self.end0())
    }
    fn put_block(v: &[(SpKey, u32)], b: &mut Vec<u8>) {
        b.extend_from_slice(&[0, 0]);
        let (dict, idx) = combos(v.iter().map(|x| [x.0.ori, x.0.xs, x.0.flags, qual::pack(x.0.pair, x.0.qual)]));
        put_varint(b, dict.len() as u64);
        dict.iter().for_each(|c| b.extend_from_slice(c));
        // junction chains: 1 = the chain of the pattern before; the new chains: junctions, first intron start (the first
        // absolute, then the step from the new chain before), intron lengths, inner exon lengths
        let same: Vec<u64> = (0..v.len()).map(|i| (i > 0 && v[i].0.j == v[i - 1].0.j) as u64).collect();
        put_col(b, &same);
        let new: Vec<&SpKey> = v.iter().zip(&same).filter(|x| *x.1 == 0).map(|x| &x.0 .0).collect();
        put_col(b, &new.iter().map(|k| k.j.len() as u64).collect::<Vec<_>>());
        put_varint(b, new[0].j[0].0 as u64);
        put_col(b, &new.windows(2).map(|w| w[1].j[0].0.wrapping_sub(w[0].j[0].0) as u64).collect::<Vec<_>>());
        put_col(b, &new.iter().flat_map(|k| k.j.iter().map(|x| x.1.wrapping_sub(x.0) as u64)).collect::<Vec<_>>());
        put_col(b, &new.iter().flat_map(|k| k.j.windows(2).map(|w| w[1].0.wrapping_sub(w[0].1) as u64)).collect::<Vec<_>>());
        // the flag tuple: of a repeated chain 0 = the one before, else 1 + its number; of a new chain its number
        let chain = |i: usize| same[i] == 1;
        put_split(b, &(0..v.len()).map(|i| if !chain(i) { idx[i] } else if idx[i] == idx[i - 1] { 0 } else { idx[i] + 1 }).collect::<Vec<_>>(), chain);
        put_split(b, &v.iter().map(|x| x.0.clip as u64).collect::<Vec<_>>(), |i| v[i].0.flags & flags::CLIPPED != 0);
        put_col(b, &v.iter().filter(|x| x.0.flags & flags::CLIPPED != 0).map(|x| side_code(x.0.clip, x.0.lclip, x.0.tail)).collect::<Vec<_>>());
        // the first block ascends within a chain, tuple and clip: the step there, else its length
        let run = |i: usize| chain(i) && idx[i] == idx[i - 1] && v[i].0.clip == v[i - 1].0.clip;
        put_split(b, &(0..v.len()).map(|i| if run(i) { v[i].0.l.wrapping_sub(v[i - 1].0.l) as u64 } else { v[i].0.l as u64 }).collect::<Vec<_>>(), run);
        // the last block: what is left of the common read length (`common`), or its own length
        let len: Vec<i64> = v.iter().map(|x| x.0.total_len()).collect();
        let rl = common(&len);
        put_varint(b, rl as u64);
        put_col(b, &v.iter().zip(&len).map(|(x, l)| if rl > 0 { zz64(rl - l) } else { x.0.r as u64 }).collect::<Vec<_>>());
        put_col(b, &v.iter().map(|x| x.1 as u64).collect::<Vec<_>>());
        put_col(b, &v.iter().map(|x| x.0.bc as u64).collect::<Vec<_>>());
        // the indels, only in a block that has some: which patterns, their net bases, per junction (left, right, before)
        if v.iter().any(|x| x.0.ind.is_some()) {
            put_col(b, &v.iter().map(|x| x.0.ind.is_some() as u64).collect::<Vec<_>>());
            let ind: Vec<&Indel> = v.iter().filter_map(|x| x.0.ind.as_deref()).collect();
            put_col(b, &ind.iter().map(|x| zz(x.net)).collect::<Vec<_>>());
            put_col(b, &ind.iter().flat_map(|x| x.cut.iter().map(|c| c.0 as u64)).collect::<Vec<_>>());
            put_col(b, &ind.iter().flat_map(|x| x.cut.iter().map(|c| c.1 as u64)).collect::<Vec<_>>());
            put_col(b, &ind.iter().flat_map(|x| x.cut.iter().map(|c| zz(c.2))).collect::<Vec<_>>());
        }
    }
    fn get_block(b: &[u8], n: usize, ref_id: u32, out: &mut Vec<(SpKey, u32)>) -> Result<()> {
        let (lay, at) = layout(b);
        if lay == 9 {
            return crate::keys_v9::splice_block(b, n, ref_id, out);
        }
        let mut r = Cur::new(&b[at..]);
        let dict = get_dict::<4>(&mut r, n)?;
        let same = get_col(&mut r, n)?;
        if same.first().is_some_and(|&x| x != 0) {
            bail!("sjc: bad splice block");
        }
        let m = same.iter().filter(|&&x| x == 0).count();
        let nj = get_col(&mut r, m)?;
        // no read has as many junctions: a damaged block, not a size to allocate
        if nj.iter().any(|&x| x == 0 || x > MAX_JUNCTIONS) {
            bail!("sjc: splice pattern without junction, or with too many");
        }
        let tj: usize = nj.iter().map(|&x| x as usize).sum();
        let mut js = if m > 0 { r.varint()? as u32 } else { 0 };
        let step = get_col(&mut r, m.saturating_sub(1))?;
        let intr = get_col(&mut r, tj)?;
        let inner = get_col(&mut r, tj.saturating_sub(m))?;
        // the tuple before it carried along a chain (0 = no change); a run: chain, tuple and clip of the one before
        let mut idx = get_split(&mut r, n, |i| same[i] != 0)?;
        let mut run = vec![false; n];
        let mut last = 0;
        for i in 0..n {
            run[i] = same[i] != 0 && idx[i] == 0;
            last = if run[i] { last } else { idx[i].wrapping_sub(same[i]) };
            idx[i] = last;
        }
        known(&idx, dict.len())?;
        let clip = get_split(&mut r, n, |i| dict[idx[i] as usize][2] & flags::CLIPPED != 0)?;
        let sides = get_sides(&mut r, lay, &clip, |i| dict[idx[i] as usize][2] & flags::CLIPPED != 0)?;
        (1..n).for_each(|i| run[i] &= clip[i] == clip[i - 1]);
        let mut l = get_split(&mut r, n, |i| run[i])?;
        sum_runs(&mut l, |i| run[i]);
        let rl = r.varint()? as i64;
        let (rr, cnt, bc) = (get_col(&mut r, n)?, get_col(&mut r, n)?, get_col(&mut r, n)?);
        // the indels (a block without any has none)
        let has = if r.done() { Vec::new() } else { get_col(&mut r, n)? };
        let ni = has.iter().filter(|&&x| x != 0).count();
        let net = get_col(&mut r, ni)?;
        let tj_ind = if ni == 0 {
            0
        } else {
            let mut chain = usize::MAX;
            (0..n).map(|i| {
                chain = chain.wrapping_add((same[i] == 0) as usize);
                if has[i] != 0 { nj[chain] as usize } else { 0 }
            }).sum()
        };
        let (cl, cr, cb) = (get_col(&mut r, tj_ind)?, get_col(&mut r, tj_ind)?, get_col(&mut r, tj_ind)?);
        if !r.done() {
            bail!("sjc: bad splice block");
        }
        let (mut a_ind, mut a_cut) = (0usize, 0usize);
        let (mut c, mut ii, mut ie) = (0usize, 0usize, 0usize);
        let mut j: Vec<(u32, u32)> = Vec::new();
        // aligned bases between the junctions of the chain
        let mut mid = 0i64;
        out.reserve(n);
        for i in 0..n {
            if same[i] == 0 {
                if c > 0 {
                    js = js.wrapping_add(step[c - 1] as u32);
                }
                let k = nj[c] as usize;
                j.clear();
                mid = 0;
                let mut s0 = js;
                for w in 0..k {
                    if w > 0 {
                        s0 = j[w - 1].1.wrapping_add(inner[ie] as u32);
                        mid += inner[ie] as i64;
                        ie += 1;
                    }
                    j.push((s0, s0.wrapping_add(intr[ii] as u32)));
                    ii += 1;
                }
                c += 1;
            }
            let [ori, xs, flags, pq] = dict[idx[i] as usize];
            let (pair, qual) = qual::unpack(pq);
            let ind = if ni > 0 && has[i] != 0 {
                let cut = (0..j.len()).map(|w| (cl[a_cut + w] as u16, cr[a_cut + w] as u16, unzz(cb[a_cut + w]))).collect();
                a_cut += j.len();
                a_ind += 1;
                Some(Box::new(Indel { net: unzz(net[a_ind - 1]), cut }))
            } else {
                None
            };
            let clip = clip[i] as u16;
            let r = if rl > 0 {
                rl - unzz64(rr[i]) - l[i] as i64 - mid - if clip == MERGED_CLIP { 0 } else { clip as i64 } - ind.as_ref().map_or(0, |x| x.net as i64)
            } else {
                rr[i] as i64
            };
            let (lclip, tail) = sides[i];
            out.push((SpKey { ref_id, ori, xs, flags, pair, qual, clip, lclip, tail, l: l[i] as u32, r: r as u32, j: Juncs::from(&j[..]), bc: bc[i] as u32, ind }, cnt[i] as u32));
        }
        Ok(())
    }
}

impl Rec for ExKey {
    const BLOCK: usize = 8192;
    fn ref_id(&self) -> u32 {
        self.ref_id
    }
    fn span(&self) -> (i64, i64) {
        (self.start0 as i64, self.end0())
    }
    fn put_block(v: &[(ExKey, u32)], b: &mut Vec<u8>) {
        b.extend_from_slice(&[0, 0]);
        let (dict, idx) = combos(v.iter().map(|x| [x.0.ori, x.0.flags, qual::pack(x.0.pair, x.0.qual)]));
        put_varint(b, dict.len() as u64);
        dict.iter().for_each(|c| b.extend_from_slice(c));
        put_varint(b, v[0].0.start0 as u64);
        put_col(b, &v.windows(2).map(|w| w[1].0.start0.wrapping_sub(w[0].0.start0) as u64).collect::<Vec<_>>());
        let same = |i: usize| i > 0 && v[i].0.start0 == v[i - 1].0.start0;
        put_split(b, &idx, same);
        put_split(b, &v.iter().map(|x| x.0.clip as u64).collect::<Vec<_>>(), |i| v[i].0.flags & flags::CLIPPED != 0);
        put_col(b, &v.iter().filter(|x| x.0.flags & flags::CLIPPED != 0).map(|x| side_code(x.0.clip, x.0.lclip, x.0.tail)).collect::<Vec<_>>());
        // the length: what is missing of the common read length (`common`); without one it ascends within a start: the step
        let len: Vec<i64> = v.iter().map(|x| x.0.total_len()).collect();
        let rl = common(&len);
        put_varint(b, rl as u64);
        if rl > 0 {
            put_col(b, &len.iter().map(|l| zz64(rl - l)).collect::<Vec<_>>());
        } else {
            put_split(b, &(0..v.len()).map(|i| if same(i) { v[i].0.alen.wrapping_sub(v[i - 1].0.alen) as u64 } else { v[i].0.alen as u64 }).collect::<Vec<_>>(), same);
        }
        put_col(b, &v.iter().map(|x| x.1 as u64).collect::<Vec<_>>());
        put_col(b, &v.iter().map(|x| x.0.bc as u64).collect::<Vec<_>>());
        // net indel bases, only in a block that has some
        if v.iter().any(|x| x.0.net != 0) {
            put_col(b, &v.iter().map(|x| zz(x.0.net)).collect::<Vec<_>>());
        }
    }
    fn get_block(b: &[u8], n: usize, ref_id: u32, out: &mut Vec<(ExKey, u32)>) -> Result<()> {
        let (lay, at) = layout(b);
        if lay == 9 {
            return crate::keys_v9::exon_block(b, n, ref_id, out);
        }
        let mut r = Cur::new(&b[at..]);
        let dict = get_dict::<3>(&mut r, n)?;
        let mut start0 = if n > 0 { r.varint()? as u32 } else { 0 };
        let step = get_col(&mut r, n.saturating_sub(1))?;
        let same = |i: usize| i > 0 && step[i - 1] == 0;
        let idx = get_split(&mut r, n, same)?;
        known(&idx, dict.len())?;
        let clip = get_split(&mut r, n, |i| dict[idx[i] as usize][1] & flags::CLIPPED != 0)?;
        let sides = get_sides(&mut r, lay, &clip, |i| dict[idx[i] as usize][1] & flags::CLIPPED != 0)?;
        let rl = r.varint()? as i64;
        let alen = if rl > 0 {
            get_col(&mut r, n)?
        } else {
            let mut a = get_split(&mut r, n, same)?;
            sum_runs(&mut a, same);
            a
        };
        let (cnt, bc) = (get_col(&mut r, n)?, get_col(&mut r, n)?);
        let net = if r.done() { vec![0; n] } else { get_col(&mut r, n)? };
        if !r.done() {
            bail!("sjc: bad exon block");
        }
        let steps = std::iter::once(0).chain(step.iter().copied());
        let it = idx.iter().zip(&clip).zip(&alen).zip(&cnt).zip(&bc).zip(&net).zip(steps).zip(&sides);
        out.extend(it.map(|(((((((&i, &clip), &a), &cnt), &bc), &net), step), &(lclip, tail))| {
            start0 = start0.wrapping_add(step as u32);
            let [ori, flags, pq] = dict[i as usize];
            let (pair, qual) = qual::unpack(pq);
            let (clip, net) = (clip as u16, unzz(net));
            let alen = if rl > 0 { (rl - unzz64(a) - if clip == MERGED_CLIP { 0 } else { clip as i64 } - net as i64) as u32 } else { a as u32 };
            (ExKey { ref_id, ori, flags, pair, qual, clip, lclip, tail, start0, alen, bc: bc as u32, net }, cnt as u32)
        }));
        Ok(())
    }
}

/// The distinct flag tuples of a block in order of appearance, and the index of each pattern's tuple
fn combos<T: PartialEq + Copy>(it: impl Iterator<Item = T>) -> (Vec<T>, Vec<u64>) {
    let mut dict: Vec<T> = Vec::new();
    let idx = it
        .map(|c| match dict.iter().position(|x| *x == c) {
            Some(i) => i as u64,
            None => {
                dict.push(c);
                (dict.len() - 1) as u64
            }
        })
        .collect();
    (dict, idx)
}
