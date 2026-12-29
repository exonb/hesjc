//! The spliced pairs of the pair section (`Sjc::fpair`) as a file holds them: both mates of a pair are patterns of the mate
//! tables already, so what is new is only which belongs to which. The mates that can have a partner (not merged, primary) are
//! rows, by strand and start; a pair is a step to its left mate and the rank of its right mate among the rows that start after
//! it ends. A row whose reads all have their partner is not counted any more, so the steps and ranks stay small (4-6 bits a pair,
//! where the joined blocks take 26-32).
//!
//! `pairs__links` is exact by construction: a pattern goes into the links only where two rows give this very pattern
//! (`joined`), with reads left; the others stay patterns (`Pairs::rest`). `links__pairs` gives the same table back.
use crate::col::{get_long, put_long, put_varint};
use crate::types::{flags, Blk, Canon, Cur, ExKey, PairLinks, Pairs, Sjc, SpKey, Tab, TabBuilder, MERGED_CLIP};
use anyhow::{bail, ensure, Result};
use std::sync::Arc;

/// A mate that can have a partner: its first and last base (exclusive), its junctions (`Rows::j`), its marks, its reads.
struct Mate {
    s: u32,
    e: u32,
    j: u32,
    nj: u32,
    ori: u8,
    xs: u8,
    flags: u8,
    qual: u8,
    tail: u8,
    bc: u32,
    n: u32,
    /// its place in the tables of the reference: the unspliced patterns, then the spliced ones
    at: u32,
}

/// The mates of a reference by strand, start and end, and their junctions.
struct Rows {
    m: Vec<Mate>,
    j: Vec<(u32, u32)>,
}

impl Rows {
    fn new(sp: &Tab<SpKey>, ex: &Tab<ExKey>, r: u32) -> Rows {
        let single = |f: u8| f & (flags::MERGED | flags::SECONDARY | flags::SUPPL) == 0;
        let (mut m, mut j) = (Vec::new(), Vec::new());
        for ((k, n), at) in ex.iter_ref(r).zip(0u32..).filter(|x| single(x.0 .0.flags)) {
            m.push(Mate { s: k.start0, e: k.end0() as u32, j: 0, nj: 0, ori: k.ori, xs: 0, flags: k.flags, qual: k.qual, tail: k.tail, bc: k.bc, n, at });
        }
        let unspliced: u32 = ex.blocks().iter().filter(|b| b.ref_id == r).map(|b| b.n as u32).sum();
        for ((k, n), at) in sp.iter_ref(r).zip(unspliced..).filter(|x| single(x.0 .0.flags)) {
            m.push(Mate { s: k.start0() as u32, e: k.end0() as u32, j: j.len() as u32, nj: k.j.len() as u32, ori: k.ori, xs: k.xs, flags: k.flags, qual: k.qual, tail: k.tail, bc: k.bc, n, at });
            j.extend_from_slice(&k.j);
        }
        // stable: rows of one place keep the order of their tables, so writer and reader number them alike
        m.sort_by_key(|x| (x.ori, x.s, x.e));
        Rows { m, j }
    }
    fn junctions(&self, a: &Mate) -> &[(u32, u32)] {
        &self.j[a.j as usize..(a.j + a.nj) as usize]
    }
    /// the rows of strand `ori`
    fn of_strand(&self, ori: u8) -> std::ops::Range<usize> {
        self.m.partition_point(|x| x.ori < ori)..self.m.partition_point(|x| x.ori <= ori)
    }
    /// The pattern of the pair of `a` and, after it, `b` (`hesjc_scan`'s `pair_frag` over the union of their blocks).
    fn joined(&self, ref_id: u32, a: &Mate, b: &Mate) -> SpKey {
        let mut j = Vec::with_capacity((a.nj + b.nj + 1) as usize);
        j.extend_from_slice(self.junctions(a));
        j.push((a.e, b.s));
        j.extend_from_slice(self.junctions(b));
        let (l, r) = (j[0].0 - a.s, b.e - j[j.len() - 1].1);
        let incons = if a.nj >= 2 && b.nj >= 2 { flags::INCONS } else { 0 };
        SpKey {
            ref_id,
            ori: a.ori,
            xs: if a.xs == b.xs || b.xs == 0 { a.xs } else if a.xs == 0 { b.xs } else { 0 },
            flags: (a.flags | b.flags) & (flags::INDEL | flags::CLIPPED | flags::MULTI) | incons,
            pair: 0,
            qual: a.qual | b.qual,
            clip: MERGED_CLIP,
            lclip: 0,
            tail: a.tail | b.tail,
            l,
            r,
            j: j.into(),
            bc: a.bc,
            ind: None,
        }
    }
}

/// The rows of a strand that have reads without a partner, counted over any stretch (a Fenwick tree).
struct Open {
    left: Vec<u32>,
    tree: Vec<u32>,
}

impl Open {
    fn new(m: &[Mate]) -> Open {
        let mut tree = vec![1u32; m.len() + 1];
        tree[0] = 0;
        for i in 1..tree.len() {
            let up = i + (i & i.wrapping_neg());
            if up < tree.len() {
                tree[up] += tree[i];
            }
        }
        Open { left: m.iter().map(|x| x.n).collect(), tree }
    }
    /// open rows before row `i`
    fn before(&self, mut i: usize) -> u32 {
        let mut n = 0;
        while i > 0 {
            n += self.tree[i];
            i &= i - 1;
        }
        n
    }
    /// the row with `k` open ones before it, open itself (the number of rows when there is none)
    fn nth(&self, mut k: u32) -> usize {
        let n = self.tree.len() - 1;
        let (mut at, mut w) = (0, (n + 1).next_power_of_two());
        while w > 0 {
            if at + w <= n && self.tree[at + w] <= k {
                at += w;
                k -= self.tree[at];
            }
            w >>= 1;
        }
        at
    }
    /// `c` reads of row `i` have their partner
    fn take(&mut self, i: usize, c: u32) {
        self.left[i] -= c;
        if self.left[i] == 0 {
            let mut k = i + 1;
            while k < self.tree.len() {
                self.tree[k] -= 1;
                k += k & k.wrapping_neg();
            }
        }
    }
}

/// The links of one strand, sorted by left and right row: strand, then five columns: open rows passed over to the next left row
/// (after a left row with reads left: 0 = the same row again, else 1 + the rows; after a closed one: the rows), the rank of the
/// first right row and the rows passed over to a further one, the reads of a link where both rows have more than one left
fn put_strand(rows: &[Mate], ori: u8, links: &[(u32, u32, u32)]) -> Vec<u8> {
    let mut open = Open::new(rows);
    let mut col: [Vec<u64>; 5] = Default::default();
    // the left row and the right one of the link before
    let mut last: Option<(usize, usize)> = None;
    for &(a, z, c) in links {
        let (a, z) = (a as usize, z as usize);
        let more = last.is_some_and(|x| open.left[x.0] > 0);
        let again = last.is_some_and(|x| x.0 == a);
        if again {
            col[0].push(0);
            col[3].push((open.before(z) - open.before(last.unwrap().1 + 1)) as u64);
        } else {
            let skip = (open.before(a) - last.map_or(0, |x| open.before(x.0 + 1))) as u64;
            col[if more { 0 } else { 1 }].push(skip + more as u64);
            let lo = rows.partition_point(|x| x.s <= rows[a].e);
            col[2].push((open.before(z) - open.before(lo)) as u64);
        }
        if open.left[a].min(open.left[z]) > 1 {
            col[4].push(c as u64);
        }
        open.take(a, c);
        open.take(z, c);
        last = Some((a, z));
    }
    let mut b = vec![ori];
    for c in &col {
        put_varint(&mut b, c.len() as u64);
        put_long(&mut b, c);
    }
    b
}

/// `put_strand` read back: its `n` links to `link`.
fn get_strand(rows: &[Mate], r: &mut Cur, n: usize, mut link: impl FnMut(u32, u32, u32)) -> Result<()> {
    let mut open = Open::new(rows);
    let mut col = Vec::with_capacity(5);
    for _ in 0..5 {
        let k = r.varint()? as usize;
        ensure!(k <= n, "sjc: bad pair links");
        col.push(get_long(r, k)?.into_iter());
    }
    ensure!(r.done(), "sjc: bad pair links");
    let mut last: Option<(usize, usize)> = None;
    for _ in 0..n {
        let mut next = |k: usize| col[k].next().ok_or_else(|| anyhow::anyhow!("sjc: bad pair links"));
        let more = last.is_some_and(|x| open.left[x.0] > 0);
        let step = next(if more { 0 } else { 1 })?;
        let (a, z) = match last {
            Some(x) if more && step == 0 => (x.0, open.nth(open.before(x.1 + 1).saturating_add(next(3)? as u32))),
            _ => {
                let a = open.nth(last.map_or(0, |x| open.before(x.0 + 1)).saturating_add((step - more as u64) as u32));
                ensure!(a < rows.len(), "sjc: a pair without its left mate");
                let lo = rows.partition_point(|x| x.s <= rows[a].e);
                (a, open.nth(open.before(lo).saturating_add(next(2)? as u32)))
            }
        };
        ensure!(z < rows.len() && rows[z].s > rows[a].e, "sjc: a pair without its right mate");
        let most = open.left[a].min(open.left[z]);
        let c = if most > 1 { next(4)? } else { 1 };
        ensure!(c >= 1 && c <= most as u64, "sjc: a pair with more reads than its mates");
        open.take(a, c as u32);
        open.take(z, c as u32);
        link(a as u32, z as u32, c as u32);
        last = Some((a, z));
    }
    Ok(())
}

/// The rows of a pattern: every split of it into two mates that gives it back, taken as far as they have reads. False (nothing
/// taken) when they do not make up its `n` pairs.
fn split(rows: &Rows, left: &mut [u32], k: &SpKey, n: u32, links: &mut Vec<(u32, u32, u32)>) -> bool {
    let at = links.len();
    let mut need = n;
    let place = |s: u32, e: u32| {
        let a = rows.m.partition_point(|x| (x.ori, x.s, x.e) < (k.ori, s, e));
        a..a + rows.m[a..].iter().take_while(|x| (x.ori, x.s, x.e) == (k.ori, s, e)).count()
    };
    let (s, e) = (k.start0() as u32, k.end0() as u32);
    'found: for (g, gap) in k.j.iter().enumerate() {
        let lefts = place(s, gap.0);
        if lefts.is_empty() {
            continue;
        }
        let rights = place(gap.1, e);
        for a in lefts {
            if left[a] == 0 || rows.junctions(&rows.m[a]) != &k.j[..g] {
                continue;
            }
            for z in rights.clone() {
                let c = left[a].min(left[z]).min(need);
                if c == 0 || a == z || rows.junctions(&rows.m[z]) != &k.j[g + 1..] || rows.m[z].bc != k.bc || rows.joined(k.ref_id, &rows.m[a], &rows.m[z]) != *k {
                    continue;
                }
                left[a] -= c;
                left[z] -= c;
                need -= c;
                links.push((a as u32, z as u32, c));
                if need == 0 {
                    break 'found;
                }
            }
        }
    }
    if need > 0 {
        for (a, z, c) in links.drain(at..) {
            left[a as usize] += c;
            left[z as usize] += c;
        }
    }
    need == 0
}

/// The spliced pairs of a sample as links to its mates, and the patterns left over.
pub(crate) fn pairs__links(sp: &Tab<SpKey>, ex: &Tab<ExKey>, pairs: &Tab<SpKey>) -> Pairs {
    let n_refs = pairs.blocks.last().map_or(0, |b| b.ref_id as usize + 1);
    let parts = he_par::map_range(n_refs, |r| {
        let r = r as u32;
        let (mut rest, mut links, mut out) = (TabBuilder::new(), Vec::new(), Vec::new());
        let t = pairs.of_ref(r);
        if t.is_empty() {
            return (rest.finish(), out);
        }
        let rows = Rows::new(sp, ex, r);
        let mut left: Vec<u32> = rows.m.iter().map(|x| x.n).collect();
        for (k, n) in t.iter() {
            if !split(&rows, &mut left, &k, n, &mut links) {
                rest.push(&k, n);
            }
        }
        links.sort_unstable();
        for ori in 0..=2u8 {
            let of = rows.of_strand(ori);
            let (a, z) = (links.partition_point(|x| (x.0 as usize) < of.start), links.partition_point(|x| (x.0 as usize) < of.end));
            if a < z {
                let v: Vec<(u32, u32, u32)> = links[a..z].iter().map(|x| (x.0 - of.start as u32, x.1 - of.start as u32, x.2)).collect();
                out.push((r, v.len(), put_strand(&rows.m[of], ori, &v)));
            }
        }
        (rest.finish(), out)
    });
    let (mut rest, mut data, mut blocks) = (Vec::new(), Vec::new(), Vec::new());
    for (t, links) in parts {
        rest.push(t);
        for (ref_id, n, b) in links {
            blocks.push(Blk { off: data.len() as u64, len: b.len(), n, ref_id, lo: 0, hi: 0 });
            data.extend_from_slice(&b);
        }
    }
    Pairs { rest: Tab::concat(rest), links: PairLinks { blocks, data: Arc::new(data) }, whole: Default::default() }
}

/// The table of the spliced pairs again. A pattern is made only when its turn comes: what is sorted are the links (20 bytes each),
/// by the first junction, which leads the order of the table.
fn links__pairs(sp: &Tab<SpKey>, ex: &Tab<ExKey>, p: &Pairs) -> Result<Tab<SpKey>> {
    let n_refs = p.links.blocks.iter().chain(&p.rest.blocks).map(|b| b.ref_id as usize + 1).max().unwrap_or(0);
    let parts = he_par::map_range(n_refs, |r| ref__pairs(sp, ex, p, r as u32));
    Ok(Tab::concat(parts.into_iter().collect::<Result<_>>()?))
}

/// The links of reference `r` read back: (left row, right row, reads) in `rows`.
fn ref__links(rows: &Rows, p: &Pairs, r: u32, mut link: impl FnMut(u32, u32, u32)) -> Result<()> {
    for b in p.links.blocks.iter().filter(|b| b.ref_id == r) {
        let mut c = Cur::new(&p.links.data[b.off as usize..b.off as usize + b.len]);
        let m = rows.of_strand(c.u8()?);
        if b.n as u64 > rows.m[m.clone()].iter().map(|x| x.n as u64).sum::<u64>() {
            bail!("sjc: more pairs than mates");
        }
        let at = m.start as u32;
        get_strand(&rows.m[m], &mut c, b.n, |a, z, n| link(a + at, z + at, n))?;
    }
    Ok(())
}

/// The spliced pairs of one reference.
fn ref__pairs(sp: &Tab<SpKey>, ex: &Tab<ExKey>, p: &Pairs, r: u32) -> Result<Tab<SpKey>> {
    let of: Vec<&Blk> = p.links.blocks.iter().filter(|b| b.ref_id == r).collect();
    if of.is_empty() {
        return Ok(p.rest.of_ref(r));
    }
    let rows = Rows::new(sp, ex, r);
    // (first junction, left row, right row, reads)
    let mut v: Vec<((u32, u32), u32, u32, u32)> = Vec::with_capacity(of.iter().map(|b| b.n).sum());
    ref__links(&rows, p, r, |a, z, n| {
        let (x, y) = (&rows.m[a as usize], &rows.m[z as usize]);
        v.push((rows.junctions(x).first().copied().unwrap_or((x.e, y.s)), a, z, n));
    })?;
    v.sort_unstable();
    let mut rest = p.rest.iter_ref(r).peekable();
    let mut out = TabBuilder::new();
    let mut same: Vec<(SpKey, u32)> = Vec::new();
    for g in v.chunk_by(|a, b| a.0 == b.0) {
        // the patterns left over that come before this junction, then all of it together
        while let Some((k, n)) = rest.next_if(|x| x.0.j[0] < g[0].0) {
            out.push(&k, n);
        }
        same.extend(g.iter().map(|x| (rows.joined(r, &rows.m[x.1 as usize], &rows.m[x.2 as usize]), x.3)));
        while let Some(x) = rest.next_if(|x| x.0.j[0] == g[0].0) {
            same.push(x);
        }
        same.sort_unstable_by(|a, b| a.0.canon(&b.0));
        // one pattern from several rows (mates that differ in their clip)
        same.dedup_by(|b, a| {
            let same = a.0 == b.0;
            a.1 += if same { b.1 } else { 0 };
            same
        });
        same.drain(..).for_each(|(k, n)| out.push(&k, n));
    }
    rest.for_each(|(k, n)| out.push(&k, n));
    Ok(out.finish())
}

impl From<Tab<SpKey>> for Pairs {
    fn from(t: Tab<SpKey>) -> Pairs {
        Pairs { rest: t, ..Default::default() }
    }
}

impl Sjc {
    /// The spliced pairs of the pair section (empty without it). A file holds them as links to its mates: the first call makes the
    /// table (seconds for a large file), which the sample then keeps. Tasks that run side by side take `fpair_of`: each would make
    /// the whole table.
    pub fn fpair(&self) -> &Tab<SpKey> {
        self.try_fpair().expect("pair links of a .sjc file")
    }
    /// `fpair`, an error when the links of the file are damaged.
    pub fn try_fpair(&self) -> Result<&Tab<SpKey>> {
        let p = &self.pairs;
        if p.links.blocks.is_empty() {
            return Ok(&p.rest);
        }
        if p.whole.get().is_none() {
            let t = links__pairs(&self.splice, &self.exon, p)?;
            let _ = p.whole.set(t);
        }
        Ok(p.whole.get().unwrap())
    }
    /// Which mates of reference `r` the pair section links: (left mate, right mate, pairs), a mate as its place in `exon.iter_ref(r)`
    /// followed by `splice.iter_ref(r)`. The pairs that are not links are the patterns of `pairs.rest`.
    pub fn pair_links_of(&self, r: u32) -> Result<Vec<(u32, u32, u32)>> {
        let mut v = Vec::new();
        if self.pairs.links.blocks.iter().any(|b| b.ref_id == r) {
            let rows = Rows::new(&self.splice, &self.exon, r);
            ref__links(&rows, &self.pairs, r, |a, z, n| v.push((rows.m[a as usize].at, rows.m[z as usize].at, n)))?;
        }
        Ok(v)
    }
    /// The spliced pairs of reference `r`, made for the caller and not kept.
    pub fn fpair_of(&self, r: u32) -> Tab<SpKey> {
        match self.pairs.whole.get() {
            Some(t) => t.of_ref(r),
            None => ref__pairs(&self.splice, &self.exon, &self.pairs, r).expect("pair links of a .sjc file"),
        }
    }
}
