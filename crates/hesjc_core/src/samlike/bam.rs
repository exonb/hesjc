//! `export bam`: a BAM file made from the patterns, for programs that read nothing else. Every stored alignment is there with its
//! place, blocks, strand and marks. The bases are those of the genome, changed where an allele link says so. What a `.sjc` does not
//! hold is filled in the same way for every read: names are numbers, qualities are 30.
//!
//! Mates get their partner back in two ways. The pair section links those that do not overlap (`Sjc::pair_links_of`). A merged pair
//! is a fragment whose ends are the start of one mate and the end of the other: `Finder` takes mates whose union is
//! the fragment, first those that no other fragment can use. Reads of one pattern are alike, so which of them it takes makes no difference.
use crate::indexer::jcdb::fasta::Fasta;
use crate::indexer::sjc::{flags, pair, qual, tail, ExKey, Indel, LKey, RefRegions, Sjc, SpKey};
use anyhow::{ensure, Context, Result};
use he_hash::AHashMap;
use hesjc_bam::record::{flag, CIGAR_D, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S};
use hesjc_bam::{BamOut, Core, Piece, Raw};
use hesjc_scan::{merge_blocks, union_blocks};
use std::cmp::Reverse;
use std::path::Path;

const NONE: u32 = u32::MAX;
/// uncompressed bytes of a piece, about
const PIECE: usize = 2 << 20;
/// reads of one item at most: a deep pattern is shared out among pieces
const COPIES: u32 = 4096;
/// mates tried for a fragment at most
const TRIES: usize = 4096;
/// mates looked at for one that is left over
const NEAR: usize = 64;
/// references planned at a time
const PLANS: usize = 12;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Done {
    pub reads: u64,
    /// reads that have their mate in the file
    pub paired: u64,
    /// primary reads of a paired library whose mate is on the same reference, as far as the file tells, but is not known
    pub alone: u64,
    pub indexed: bool,
}

/// A mate-level pattern
struct Row {
    s: u32,
    e: u32,
    /// its blocks in `Plan::blocks`
    b: (u32, u32),
    n: u32,
    /// reads given out already
    used: u32,
    /// its alleles in `Plan::alts`, and its first read among those they are counted over
    alt: u32,
    alt_at: u32,
    ori: u8,
    xs: u8,
    flags: u8,
    pair: u8,
    qual: u8,
    clip: u16,
    /// clipped bases before the alignment (`SpKey::lclip`; of a file without clip sides: all of them on a '+' read, as before)
    lclip: u16,
    tail: u8,
    net: i16,
    ind: Option<Box<Indel>>,
}

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
    Alone,
}

/// `n` reads of a pattern in a row: their first name, their first place among the reads of the pattern
#[derive(Clone, Copy)]
struct Item {
    row: u32,
    mate: u32,
    side: Side,
    n: u32,
    name: u32,
    copy: u32,
}

/// The non-reference bases of a pattern
#[derive(Default)]
struct Alts {
    /// position, base, reads
    v: Vec<(u32, u8, u32)>,
    /// reads of the pattern
    n: u32,
}

/// The reads of one reference in the order of the file
#[derive(Default)]
struct Plan {
    rows: Vec<Row>,
    blocks: Vec<(u32, u32)>,
    alts: Vec<Alts>,
    items: Vec<Item>,
}

impl Plan {
    fn of(&self, r: &Row) -> &[(u32, u32)] {
        &self.blocks[r.b.0 as usize..r.b.1 as usize]
    }
    fn row(&mut self, blocks: &[(u32, u32)], r: Row) {
        let at = self.blocks.len() as u32;
        self.blocks.extend_from_slice(blocks);
        self.rows.push(Row { b: (at, at + blocks.len() as u32), ..r });
    }
}

/// The patterns as rows, in the order `pair_links_of` counts them
fn rows(s: &Sjc, r: u32) -> Plan {
    let mut p = Plan::default();
    let blank = Row { s: 0, e: 0, b: (0, 0), n: 0, used: 0, alt: NONE, alt_at: 0, ori: 0, xs: 0, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, net: 0, ind: None };
    let blank = || Row { ind: None, ..blank };
    let lclip = |clip: u16, lclip: u16, ori: u8| if s.clip_info { lclip } else if ori == 1 { clip } else { 0 };
    for (k, n) in s.exon.iter_ref(r) {
        let b = (k.start0, k.end0() as u32);
        p.row(&[b], Row { s: b.0, e: b.1, n, ori: k.ori, flags: k.flags, pair: k.pair, qual: k.qual, clip: k.clip, lclip: lclip(k.clip, k.lclip, k.ori), tail: k.tail, net: k.net, ..blank() });
    }
    for (k, n) in s.splice.iter_ref(r) {
        p.row(&blocks_of(&k), Row { s: k.start0() as u32, e: k.end0() as u32, n, ori: k.ori, xs: k.xs, flags: k.flags, pair: k.pair, qual: k.qual, clip: k.clip, lclip: lclip(k.clip, k.lclip, k.ori), tail: k.tail, net: k.ind.as_ref().map_or(0, |i| i.net), ind: k.ind, ..blank() });
    }
    p
}

fn blocks_of(k: &SpKey) -> Vec<(u32, u32)> {
    k.blocks().iter().map(|b| (b.0 as u32, b.1 as u32)).collect()
}

/// The allele links of the rows. A link knows its pattern without the bits of pair resolution, so rows that differ only there share
/// their alleles, one after the other.
fn alleles(s: &Sjc, r: u32, p: &mut Plan) {
    let Some(links) = &s.links else { return };
    let mut ids: AHashMap<LKey, u32> = AHashMap::new();
    for (mut l, n) in links.iter_ref(r) {
        // the rows do not tell the cells apart: the links of a pattern's cells, one after the other, as one
        l.key.bc = 0;
        let id = *ids.entry(l.key).or_insert_with(|| {
            p.alts.push(Alts::default());
            p.alts.len() as u32 - 1
        });
        let v = &mut p.alts[id as usize].v;
        match v.last_mut() {
            Some(x) if (x.0, x.1) == (l.pos, l.base) => x.2 += n,
            _ => v.push((l.pos, l.base, n)),
        }
    }
    if ids.is_empty() {
        return;
    }
    for i in 0..p.rows.len() {
        let x = &p.rows[i];
        let key = LKey { ori: x.ori, xs: x.xs, flags: x.flags & !(flags::MERGED | flags::INCONS), pair: x.pair, qual: x.qual, clip: x.clip, blocks: p.of(x).to_vec(), bc: 0 };
        if let Some(&id) = ids.get(&key) {
            let a = &mut p.alts[id as usize];
            let x = &mut p.rows[i];
            (x.alt, x.alt_at) = (id, a.n);
            a.n += x.n;
        }
    }
}

/// Mates by where they start and by where they end; first those that fit no pattern with their other end, then the longest
struct Finder {
    /// (strand, start, may be a right mate too, longest first)
    left: Vec<u32>,
    /// (strand, end, may be a left mate too, longest first)
    right: Vec<u32>,
}

/// A pattern of two mates
struct Whole {
    ori: u8,
    flags: u8,
    qual: u8,
    blocks: Vec<(u32, u32)>,
}

impl From<SpKey> for Whole {
    fn from(k: SpKey) -> Whole {
        Whole { ori: k.ori, flags: k.flags, qual: k.qual, blocks: blocks_of(&k) }
    }
}
impl From<ExKey> for Whole {
    fn from(k: ExKey) -> Whole {
        Whole { ori: k.ori, flags: k.flags, qual: k.qual, blocks: vec![(k.start0, k.end0() as u32)] }
    }
}

impl Whole {
    fn span(&self) -> (u32, u32) {
        (self.blocks[0].0, self.blocks[self.blocks.len() - 1].1)
    }
}

impl Finder {
    /// For the patterns `v` of two mates: merged ones (`m`) or not
    fn new(p: &Plan, v: &[(Whole, u32)], m: bool) -> Finder {
        // how far the patterns reach that start, and that end, at a place
        let (mut to, mut from): (AHashMap<(u8, u32), u32>, AHashMap<(u8, u32), u32>) = Default::default();
        for w in v.iter().map(|x| &x.0) {
            let (s, e) = w.span();
            to.entry((w.ori, s)).and_modify(|x| *x = e.max(*x)).or_insert(e);
            from.entry((w.ori, e)).and_modify(|x| *x = s.min(*x)).or_insert(s);
        }
        let may = |i: &u32| {
            let x = &p.rows[*i as usize];
            (to.get(&(x.ori, x.s)).is_some_and(|&e| x.e <= e), from.get(&(x.ori, x.e)).is_some_and(|&s| x.s >= s))
        };
        let mates = || (0..p.rows.len() as u32).filter(|&i| p.rows[i as usize].flags & (flags::MERGED | flags::SECONDARY | flags::SUPPL) == if m { flags::MERGED } else { 0 }).map(|i| (i, may(&i)));
        let mut left: Vec<(u32, bool)> = mates().filter(|x| x.1 .0).map(|x| (x.0, x.1 .1)).collect();
        let mut right: Vec<(u32, bool)> = mates().filter(|x| x.1 .1).map(|x| (x.0, x.1 .0)).collect();
        left.sort_unstable_by_key(|&(i, both)| { let x = &p.rows[i as usize]; (x.ori, x.s, both, Reverse(x.e), i) });
        right.sort_unstable_by_key(|&(i, both)| { let x = &p.rows[i as usize]; (x.ori, x.e, both, x.s, i) });
        Finder { left: left.into_iter().map(|x| x.0).collect(), right: right.into_iter().map(|x| x.0).collect() }
    }
    /// Reads for `need` pairs of `w`, given to `take` as (left row, right row, pairs). `strict`: the marks of the two give those of the
    /// pair too. Returns the pairs without mates.
    fn find(&self, p: &mut Plan, w: &Whole, mut need: u32, strict: bool, take: &mut impl FnMut(&mut Plan, u32, u32, u32)) -> u32 {
        let (s, e) = w.span();
        let marks = if strict { flags::INDEL | flags::CLIPPED | flags::MULTI } else { flags::MULTI };
        let a0 = self.left.partition_point(|&i| { let x = &p.rows[i as usize]; (x.ori, x.s) < (w.ori, s) });
        let z0 = self.right.partition_point(|&i| { let x = &p.rows[i as usize]; (x.ori, x.e) < (w.ori, e) });
        let mut tries = 0;
        for &a in &self.left[a0..] {
            let x = &p.rows[a as usize];
            if (x.ori, x.s) != (w.ori, s) {
                break;
            }
            if x.used == x.n || x.e > e {
                continue;
            }
            for &z in &self.right[z0..] {
                let (x, y) = (&p.rows[a as usize], &p.rows[z as usize]);
                if (y.ori, y.e) != (w.ori, e) || x.used == x.n {
                    break;
                }
                let c = need.min(if a == z { (x.n - x.used) / 2 } else { (x.n - x.used).min(y.n - y.used) });
                if c == 0 || y.s < s || (x.flags | y.flags) & marks != w.flags & marks || (strict && x.qual | y.qual != w.qual) {
                    continue;
                }
                tries += 1;
                let (b, d) = (p.of(x), p.of(y));
                let fits = if b.len() == 1 && d.len() == 1 && w.blocks.len() == 1 { x.e >= y.s } else { union_blocks(b, d) == w.blocks };
                if fits {
                    take(p, a, z, c);
                    need -= c;
                }
                if need == 0 || tries > TRIES {
                    return need;
                }
            }
        }
        need
    }
}

/// The reads of reference `r`: the pairs, then the mates left over; those that overlap `reg`, by their start.
fn plan(s: &Sjc, r: u32, reg: Option<&RefRegions>) -> Result<(Plan, Done)> {
    let mut p = rows(s, r);
    alleles(s, r, &mut p);
    let (mut items, mut names, mut done) = (Vec::new(), 0u32, Done::default());
    let mut give = |p: &mut Plan, i: u32, mate: u32, side: Side, name: u32, n: u32| {
        let x = &mut p.rows[i as usize];
        let copy = x.used;
        x.used += n;
        if reg.is_none_or(|g| g.hits(r, x.s as i64, x.e as i64)) {
            items.extend((0..n).step_by(COPIES as usize).map(|k| Item { row: i, mate, side, n: COPIES.min(n - k), name: name + k, copy: copy + k }));
            done.reads += n as u64;
            match side {
                Side::Alone => done.alone += if s.paired && x.pair == 0 && x.flags & (flags::SECONDARY | flags::SUPPL) == 0 { n as u64 } else { 0 },
                _ => done.paired += n as u64,
            }
        }
    };
    let mut take = |p: &mut Plan, a: u32, z: u32, n: u32| {
        give(p, a, z, Side::Left, names, n);
        give(p, z, a, Side::Right, names, n);
        names += n;
    };
    s.pair_links_of(r)?.into_iter().for_each(|(a, z, n)| take(&mut p, a, z, n));
    let whole = |ex: &crate::indexer::sjc::Tab<ExKey>, sp: &crate::indexer::sjc::Tab<SpKey>| -> Vec<(Whole, u32)> { ex.iter_ref(r).map(|(k, n)| (k.into(), n)).chain(sp.iter_ref(r).map(|(k, n)| (k.into(), n))).collect() };
    for (m, mut v) in [(true, whole(&s.fexon, &s.fsplice)), (false, whole(&s.fpair_ex, &s.pairs.rest))] {
        let f = Finder::new(&p, &v, m);
        for strict in [true, false] {
            for (w, n) in v.iter_mut().filter(|x| x.1 > 0) {
                *n = f.find(&mut p, w, *n, strict, &mut take);
            }
        }
    }
    // merged mates whose fragment found others: neighbours that agree, so that their number of fragments stays right
    let mut over: Vec<u32> = (0..p.rows.len() as u32).filter(|&i| { let x = &p.rows[i as usize]; x.flags & flags::MERGED != 0 && x.used < x.n }).collect();
    over.sort_unstable_by_key(|&i| { let x = &p.rows[i as usize]; (x.ori, x.flags & flags::MULTI, x.s, x.e, i) });
    for k in 0..over.len() {
        for &z in over[k..].iter().take(NEAR) {
            let a = over[k];
            let (x, y) = (&p.rows[a as usize], &p.rows[z as usize]);
            let n = if a == z { (x.n - x.used) / 2 } else { (x.n - x.used).min(y.n - y.used) };
            if n > 0 && (x.ori, x.flags & flags::MULTI) == (y.ori, y.flags & flags::MULTI) && y.s < x.e && merge_blocks(p.of(x), p.of(y)).is_some() {
                take(&mut p, a, z, n);
            }
        }
    }
    for i in 0..p.rows.len() as u32 {
        let n = p.rows[i as usize].n - p.rows[i as usize].used;
        if n > 0 {
            give(&mut p, i, NONE, Side::Alone, names, n);
            names += n;
        }
    }
    items.sort_unstable_by_key(|x| (p.rows[x.row as usize].s, p.rows[x.row as usize].e, x.row, x.copy));
    p.items = items;
    Ok((p, done))
}

/// The CIGAR of a row. An insertion or deletion goes where the anchors of the junctions beside it say (`Indel::cut`), in an unspliced
/// read to the middle; clipped bases to their side (`Row::lclip`).
fn cigar(p: &Plan, x: &Row, out: &mut Vec<(u8, u32)>) {
    out.clear();
    let (cl, cr) = (x.lclip as u32, x.clip.saturating_sub(x.lclip) as u32);
    out.extend((cl > 0).then_some((CIGAR_S, cl)));
    let b = p.of(x);
    for (i, &(s, e)) in b.iter().enumerate() {
        if i > 0 {
            out.push((CIGAR_N, s - b[i - 1].1));
        }
        let len = e - s;
        // the inserted - deleted bases in this block, and its aligned bases after the last of them
        let (net, tail) = match &x.ind {
            Some(d) if d.cut.len() + 1 == b.len() => {
                let before = |k: usize| if k < d.cut.len() { d.cut[k].2 } else { d.net };
                let net = before(i) - if i > 0 { d.cut[i - 1].2 } else { 0 };
                let gone = (-net).max(0) as u32;
                let (l, r) = (d.cut.get(i).map(|c| c.0 as u32), i.checked_sub(1).map(|k| d.cut[k].1 as u32));
                match (l, r) {
                    (Some(l), _) if l < len => (Some(net), l),
                    (_, Some(r)) if r < len => (Some(net), len.saturating_sub(r + gone)),
                    _ if net != 0 => (Some(net), len / 2),
                    _ => (None, 0),
                }
            }
            _ if b.len() == 1 && x.flags & flags::INDEL != 0 => (Some(x.net), len / 2),
            _ => (None, 0),
        };
        // as many inserted as deleted bases: one of each
        let (ins, del) = net.map_or((0, 0), |n| if n == 0 { (1, 1) } else { (n.max(0) as u32, (-n).max(0) as u32) });
        if ins + del == 0 || tail == 0 || tail + del >= len {
            out.push((CIGAR_M, len));
            continue;
        }
        out.push((CIGAR_M, len - tail - del));
        out.extend([(CIGAR_D, del), (CIGAR_I, ins)].into_iter().filter(|c| c.1 > 0));
        out.push((CIGAR_M, tail));
    }
    out.extend((cr > 0).then_some((CIGAR_S, cr)));
}

/// The FLAG of a read: the strand code read backwards (`hesjc_scan::ori_code`), a pair as a left mate forwards and a right one reverse
fn flag_of(x: &Row, side: Side, paired: bool) -> u16 {
    let on = |c: bool, f: u16| if c { f } else { 0 };
    let marks = on(x.flags & flags::SECONDARY != 0, flag::SECONDARY) | on(x.flags & flags::SUPPL != 0, flag::SUPPLEMENTARY) | on(x.qual & qual::DUP != 0, flag::DUP) | on(x.qual & qual::QCFAIL != 0, flag::QCFAIL);
    if !paired {
        return marks | on(x.ori == 1, flag::REVERSE);
    }
    let known = x.ori != 0;
    let (rev, mate_rev, first) = match side {
        Side::Left => (false, known, x.ori != 1),
        Side::Right => (known, false, x.ori == 1),
        Side::Alone => (x.ori == 1, x.ori == 2, true),
    };
    marks
        | flag::PAIRED
        | on(x.flags & flags::NONPROPER == 0, flag::PROPER_PAIR)
        | on(x.pair & pair::MATE_UNMAPPED != 0, flag::MATE_UNMAPPED)
        | on(rev, flag::REVERSE)
        | on(mate_rev, flag::MATE_REVERSE)
        | if first { flag::READ1 } else { flag::READ2 }
}

/// A mapping quality with the marks of the row; none of them: 255, as STAR gives a unique read
fn mapq(q: u8) -> u8 {
    match q {
        q if q & qual::MAPQ_LT1 != 0 => 0,
        q if q & qual::MAPQ_LT10 != 0 => 3,
        q if q & qual::MAPQ_LT30 != 0 => 20,
        _ => 255,
    }
}

/// A base as BAM writes it
fn code(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    }
}

/// The non-reference bases of read `c` of a pattern: (position, code). A file does not say which reads of a pattern they are, so at
/// every site the count starts at another one: two sites in one pattern then look independent and not like a haplotype.
fn changes(a: &Alts, c: u32) -> impl Iterator<Item = (u32, u8)> + '_ {
    a.v.chunk_by(|x, y| x.0 == y.0).filter_map(move |site| {
        let n = a.n as u64;
        let at = ((c as u64 + (site[0].0 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) % n) % n) as u32;
        let mut sum = 0;
        site.iter().find(|x| { sum += x.2; at < sum }).map(|x| (x.0, 1 << x.1))
    })
}

/// The records of `items`
fn piece(p: &Plan, items: &[Item], r: u32, chrom: &str, paired: bool, fa: Option<&Fasta>) -> Result<Piece> {
    let row = |i: u32| &p.rows[i as usize];
    let lo = row(items[0].row).s;
    let hi = items.iter().map(|x| row(x.row).e).max().unwrap_or(lo);
    let bases = fa.map(|f| f.fetch(chrom, lo as i64, hi as i64).with_context(|| format!("the genome has no {chrom}:{}-{hi}", lo + 1))).transpose()?;
    let (mut raw, mut cig, mut seq, mut tail, mut copy, mut name) = (Raw::default(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for it in items {
        let x = row(it.row);
        cigar(p, x, &mut cig);
        // the bases of the genome under the read, N for what was inserted or clipped, A / T for a poly(A) clip
        seq.clear();
        if let Some(g) = &bases {
            let mut at = (x.s - lo) as usize;
            for (i, &(op, n)) in cig.iter().enumerate() {
                let n = n as usize;
                match op {
                    CIGAR_M => seq.extend(g[at..at + n].iter().map(|&b| code(b))),
                    CIGAR_S if i == 0 && x.tail & tail::T_LEFT != 0 => seq.resize(seq.len() + n, 8),
                    CIGAR_S if i + 1 == cig.len() && x.tail & tail::A_RIGHT != 0 => seq.resize(seq.len() + n, 1),
                    CIGAR_S | CIGAR_I => seq.resize(seq.len() + n, 15),
                    _ => {}
                }
                at += if matches!(op, CIGAR_S | CIGAR_I) { 0 } else { n };
            }
        }
        tail.clear();
        cig.iter().for_each(|&(op, n)| tail.extend_from_slice(&(n << 4 | op as u32).to_le_bytes()));
        let seq_at = tail.len();
        tail.extend(seq.chunks(2).map(|b| b[0] << 4 | b.get(1).unwrap_or(&0)));
        tail.resize(tail.len() + seq.len(), 30);
        tail.extend_from_slice(&[b'N', b'H', b'C', 1 + (x.flags & flags::MULTI != 0) as u8]);
        if x.xs > 0 {
            tail.extend_from_slice(&[b'X', b'S', b'A', if x.xs == 1 { b'+' } else { b'-' }]);
        }
        let mate = (it.mate != NONE).then(|| row(it.mate));
        let (mate_ref, mate_pos) = match mate {
            Some(m) => (r as i32, m.s as i32),
            None if !paired || x.pair & pair::MATE_OTHER_REF != 0 => (-1, -1),
            None => (r as i32, x.s as i32),
        };
        let tlen = mate.map_or(0, |m| (x.e.max(m.e) - x.s.min(m.s)) as i32) * if it.side == Side::Right { -1 } else { 1 };
        let core = Core { ref_id: r as i32, pos: x.s as i32, end: x.e as i32, mapq: mapq(x.qual), flag: flag_of(x, it.side, paired), mate_ref, mate_pos, tlen };
        let alts = (x.alt != NONE && !seq.is_empty()).then(|| &p.alts[x.alt as usize]);
        let front = cig.first().filter(|c| c.0 == CIGAR_S).map_or(0, |c| c.1);
        for k in 0..it.n {
            name.clear();
            _ = std::io::Write::write_fmt(&mut name, format_args!("{}:{}", r + 1, it.name + k));
            let mut t = &tail;
            if let Some(a) = alts {
                copy.clone_from(&tail);
                for (pos, base) in changes(a, x.alt_at + it.copy + k) {
                    // linked reads have no insertion or deletion
                    let mut q = front;
                    for b in p.of(x) {
                        if pos < b.1 {
                            q += pos - b.0;
                            break;
                        }
                        q += b.1 - b.0;
                    }
                    let y = &mut copy[seq_at + q as usize / 2];
                    *y = if q % 2 == 0 { *y & 0x0f | base << 4 } else { *y & 0xf0 | base };
                }
                t = &copy;
            }
            raw.push(&core, &name, cig.len() as u16, seq.len() as u32, t);
        }
    }
    Ok(raw.pack())
}

/// The items cut into pieces of about `PIECE` bytes
fn pieces(p: &Plan) -> Vec<&[Item]> {
    let (mut out, mut from, mut size) = (Vec::new(), 0, 0);
    for (i, it) in p.items.iter().enumerate() {
        let len: u32 = p.of(&p.rows[it.row as usize]).iter().map(|b| b.1 - b.0).sum();
        size += it.n as usize * (64 + len as usize * 3 / 2);
        if size >= PIECE {
            out.push(&p.items[from..=i]);
            (from, size) = (i + 1, 0);
        }
    }
    if from < p.items.len() {
        out.push(&p.items[from..]);
    }
    out
}

fn header(s: &Sjc, fa: Option<&Path>) -> String {
    let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    s.refs.iter().for_each(|(n, l)| t += &format!("@SQ\tSN:{n}\tLN:{l}\n"));
    t += "@PG\tID:hesjc\tPN:hesjc\tCL:hesjc export bam\n";
    t += &format!("@CO\tMade by hesjc from the read patterns of {}, not by an aligner: read names, qualities and the choice of mates are not those of the reads.\n", s.sample);
    t += &match (fa, &s.links) {
        (None, _) => "@CO\tWithout bases.\n".to_string(),
        (Some(f), l) => format!("@CO\tBases of the genome {}{}\n", f.file_name().unwrap_or_default().to_string_lossy(), if l.is_some() { ", with the alleles of the reads where they were counted." } else { "; differences of the reads from it are not shown." }),
    };
    t
}

/// The reads of `s` as a BAM file with its index, or to the standard output without one (`path` None); `reg`: only those over these
/// regions.
pub fn write(s: &Sjc, genome: Option<&Path>, reg: Option<&RefRegions>, path: Option<&Path>) -> Result<Done> {
    ensure!(s.bc.is_none(), "export bam: {} holds cells; only files of bulk samples can be written as BAM", s.sample);
    let fa = genome.map(Fasta::open).transpose()?;
    let want: Vec<u32> = (0..s.refs.len() as u32).filter(|&r| reg.is_none_or(|g| g.by.get(r as usize).is_some_and(|v| !v.is_empty()))).filter(|&r| [s.exon.blocks(), s.splice.blocks()].iter().any(|b| b.iter().any(|k| k.ref_id == r))).collect();
    if let Some(f) = &fa {
        for (n, l) in want.iter().map(|&r| &s.refs[r as usize]) {
            ensure!(f.len_of(n) == Some(*l as u64), "export bam: {n} is {l} bases long in {} and {} in the genome: give the genome of the alignments", s.sample, f.len_of(n).map_or("missing".into(), |x| x.to_string()));
        }
    }
    let text = header(s, genome);
    let mut out = match path {
        Some(p) => BamOut::create(p, &text, &s.refs)?,
        None => BamOut::stream(Box::new(std::io::stdout()), &text, &s.refs)?,
    };
    let mut done = Done::default();
    for group in want.chunks(PLANS) {
        for (&r, got) in group.iter().zip(he_par::map(group, |&r| plan(s, r, reg))) {
            let (p, d) = got?;
            done = Done { reads: done.reads + d.reads, paired: done.paired + d.paired, alone: done.alone + d.alone, indexed: false };
            for some in pieces(&p).chunks(4 * he_par::width()) {
                for x in he_par::map(some, |v| piece(&p, v, r, &s.refs[r as usize].0, s.paired, fa.as_ref())) {
                    out.add(&x?)?;
                }
            }
        }
    }
    done.indexed = out.finish()?;
    Ok(done)
}

#[cfg(test)]
mod tests {
    use super::*;
    use hesjc_scan::{bam__sjc, ScanOpts};

    /// A small BAM, its scan, the BAM made from that, its scan: the same patterns, fragments and pairs; and the index written with the
    /// file is that of `hesjc_bam::index`.
    #[test]
    fn there_and_back() {
        let d = std::env::temp_dir().join(format!("hesjc_export_bam_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let (m, n, i, e) = (CIGAR_M, CIGAR_N, CIGAR_I, CIGAR_D);
        // (start of the first mate, its CIGAR, start of the second, its CIGAR)
        let kinds: [(i32, Vec<(u8, u32)>, i32, Vec<(u8, u32)>); 6] = [
            (0, vec![(m, 100)], 60, vec![(m, 100)]),
            (0, vec![(m, 80), (CIGAR_S, 20)], 0, vec![(m, 80), (CIGAR_S, 20)]),
            (0, vec![(m, 50), (n, 300), (m, 50)], 370, vec![(m, 100)]),
            (0, vec![(m, 100)], 400, vec![(m, 60), (n, 200), (m, 40)]),
            (0, vec![(m, 30), (e, 2), (m, 20), (n, 300), (m, 50)], 900, vec![(m, 48), (i, 3), (m, 49)]),
            (0, vec![(m, 100)], 700, vec![(m, 100)]),
        ];
        let mut recs: Vec<(Core, String, Vec<(u8, u32)>)> = Vec::new();
        for t in 0..600i32 {
            let (a, ca, b, cb) = &kinds[(t % 6) as usize];
            let base = 1000 + (t / 7) * 53;
            let end = |s: i32, c: &[(u8, u32)]| s + c.iter().filter(|x| matches!(x.0, CIGAR_M | CIGAR_N | CIGAR_D)).map(|x| x.1 as i32).sum::<i32>();
            let turned = t % 4 < 2;
            for (pos, mate, c, left) in [(base + a, base + b, ca, true), (base + b, base + a, cb, false)] {
                let f = flag::PAIRED | flag::PROPER_PAIR | if left { flag::MATE_REVERSE } else { flag::REVERSE } | if left != turned { flag::READ1 } else { flag::READ2 };
                recs.push((Core { ref_id: 0, pos, end: end(pos, c), mapq: 255, flag: f, mate_ref: 0, mate_pos: mate, tlen: 0 }, format!("t{t}"), c.clone()));
            }
        }
        recs.sort_by_key(|x| x.0.pos);
        let refs = vec![("1".to_string(), 1_000_000u32)];
        let mut raw = Raw::default();
        for (c, name, cig) in &recs {
            let mut tail: Vec<u8> = cig.iter().flat_map(|&(op, n)| (n << 4 | op as u32).to_le_bytes()).collect();
            tail.extend_from_slice(b"NHC\x01");
            raw.push(c, name.as_bytes(), cig.len() as u16, 0, &tail);
        }
        let first = d.join("a.bam");
        let mut out = BamOut::create(&first, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000000\n", &refs).unwrap();
        out.add(&raw.pack()).unwrap();
        out.finish().unwrap();
        let o = ScanOpts { pairs: true, ..Default::default() };
        let one = bam__sjc(&first, "a", &o).unwrap();
        let again = d.join("b.bam");
        let done = write(&one, None, None, Some(&again)).unwrap();
        assert_eq!((done.reads, done.paired, done.alone, done.indexed), (1200, 1200, 0, true));
        let two = bam__sjc(&again, "b", &o).unwrap();
        fn all<K: crate::indexer::sjc::Rec>(t: &crate::indexer::sjc::Tab<K>) -> Vec<(K, u32)> {
            t.iter().collect()
        }
        assert!(all(&one.splice) == all(&two.splice) && all(&one.exon) == all(&two.exon));
        assert!(all(&one.fsplice) == all(&two.fsplice) && all(&one.fexon) == all(&two.fexon));
        assert!(all(one.fpair()) == all(two.fpair()) && !one.fpair().is_empty());
        let bai = d.join("b.bam.bai");
        let with = std::fs::read(&bai).unwrap();
        assert_eq!(hesjc_bam::index::write(&again).unwrap(), 1200);
        assert_eq!(with, std::fs::read(&bai).unwrap());
        let _ = std::fs::remove_dir_all(&d);
    }
}
