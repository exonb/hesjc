//! The count tables of a scan: each batch counts its patterns in maps (`Tables`), hands them on sorted (`Counts`), and the
//! assembler merges the batches in file order, encoding every pattern the scan has passed (`assemble`). Memory holds the batches
//! in flight and the patterns that may still grow, not the whole sample. [S-6, S-P3]
use crate::types::{Appenders, Assembler, Counts, Frag, Mode, Part, ScanTabs, TabStage, Tables};
use he_par::{Group, Ordered, HIGH, ORDER};
use hesjc_sjc::{Rec, Tab, TabBuilder, ReadTally};
use hesjc_sjc::{Canon, ExKey, SpKey};
use he_hash::AHashMap;
use std::sync::Arc;

/// The key of an alignment (or of a merged / paired fragment) made of several `blocks`, `or` added to its flags
pub(crate) fn sp_key(f: &Frag, blocks: &[(u32, u32)], or: u8) -> SpKey {
    let n = blocks.len();
    SpKey {
        ref_id: f.ref_id,
        ori: f.ori,
        xs: f.xs,
        flags: f.flags | or,
        pair: f.pair,
        qual: f.qual,
        clip: f.clip,
        lclip: f.lclip,
        tail: f.tail,
        l: blocks[0].1 - blocks[0].0,
        r: blocks[n - 1].1 - blocks[n - 1].0,
        j: (0..n - 1).map(|i| (blocks[i].1, blocks[i + 1].0)).collect(),
        bc: f.bc,
        ind: f.ind.clone(),
    }
}

/// The key of an alignment made of one block, `or` added to its flags
pub(crate) fn ex_key(f: &Frag, b: (u32, u32), or: u8) -> ExKey {
    ExKey { ref_id: f.ref_id, ori: f.ori, flags: f.flags | or, pair: f.pair, qual: f.qual, clip: f.clip, lclip: f.lclip, tail: f.tail, start0: b.0, alen: b.1 - b.0, bc: f.bc, net: f.ind.as_ref().map_or(0, |x| x.net) }
}

/// the count maps a pattern goes into: mate level, merged fragments, unmerged pairs
pub(crate) type Maps = fn(&mut Tables) -> (&mut AHashMap<SpKey, u32>, &mut AHashMap<ExKey, u32>);

pub(crate) const MATES: Maps = |t| (&mut t.sp, &mut t.ex);

pub(crate) const FRAGS: Maps = |t| (&mut t.fsp, &mut t.fex);

pub(crate) const PAIRS: Maps = |t| (&mut t.fpr, &mut t.fpx);

/// Add a pattern made of `blocks` to the maps `to`, `or` added to its flags.
pub(crate) fn add(t: &mut Tables, to: Maps, f: &Frag, blocks: &[(u32, u32)], or: u8) {
    let (sp, ex) = to(t);
    if blocks.len() == 1 {
        *ex.entry(ex_key(f, blocks[0], or)).or_insert(0) += 1;
    } else {
        *sp.entry(sp_key(f, blocks, or)).or_insert(0) += 1;
    }
}

pub(crate) fn add_mate(t: &mut Tables, f: &Frag, mode: Mode) {
    add_mate_as(t, f, 0, mode);
}

/// a mate with `or` added to its flags (the bits pair resolution sets)
pub(crate) fn add_mate_as(t: &mut Tables, f: &Frag, or: u8, mode: Mode) {
    if !mode.only_pairs {
        add(t, MATES, f, &f.blocks, or);
    }
}

/// The maps of a batch, emptied into canonical order. A map about as full as its room keeps it for the next batch; a mostly empty
/// one is given up (emptying walks the whole room: a pairer's maps, grown once in a deep region, would cost that every batch).
pub(crate) fn tables__counts(t: &mut Tables) -> Counts {
    fn one<K: Canon + std::hash::Hash + Eq>(m: &mut AHashMap<K, u32>) -> Vec<(K, u32)> {
        let mut v: Vec<(K, u32)> = if m.capacity() > 4 * m.len() + 1024 { std::mem::take(m).into_iter().collect() } else { m.drain().collect() };
        v.sort_unstable_by(|a, b| a.0.canon(&b.0));
        v
    }
    Counts { sp: one(&mut t.sp), ex: one(&mut t.ex), fsp: one(&mut t.fsp), fex: one(&mut t.fex), fpr: one(&mut t.fpr), fpx: one(&mut t.fpx) }
}

/// One table's patterns of the buffered batches that lead in [from, to) (None: open), merged: sorted, the counts of equal keys added.
fn segment_one<K: Canon + Clone>(runs: &[Arc<Counts>], pick: fn(&Counts) -> &Vec<(K, u32)>, from: Option<(u32, u32)>, to: Option<(u32, u32)>) -> Vec<(K, u32)> {
    let mut v: Vec<(K, u32)> = Vec::new();
    for r in runs {
        let s = pick(r);
        let lo = from.map_or(0, |f| s.partition_point(|x| x.0.lead() < f));
        let hi = to.map_or(s.len(), |t| s.partition_point(|x| x.0.lead() < t));
        if lo < hi {
            v.extend_from_slice(&s[lo..hi]);
        }
    }
    // the runs are sorted each: a stable sort merges them instead of sorting anew
    v.sort_by(|a, b| a.0.canon(&b.0));
    let mut out: Vec<(K, u32)> = Vec::with_capacity(v.len());
    for (k, n) in v {
        match out.last_mut() {
            Some(l) if l.0.canon(&k) == std::cmp::Ordering::Equal => l.1 += n,
            _ => out.push((k, n)),
        }
    }
    out
}

/// A batch's counts all lead before `w`: no later segment takes from it.
fn spent(c: &Counts, w: (u32, u32)) -> bool {
    fn one<K: Canon>(v: &[(K, u32)], w: (u32, u32)) -> bool {
        v.last().is_none_or(|x| x.0.lead() < w)
    }
    one(&c.sp, w) && one(&c.ex, w) && one(&c.fsp, w) && one(&c.fex, w) && one(&c.fpr, w) && one(&c.fpx, w)
}

/// Hand the segment from the bound settled so far to `to` (None: the rest) to merge tasks, one per table, whose results go to the
/// tables' appenders; let go of the batches it spends.
fn dispatch(a: &mut Assembler, to: Option<(u32, u32)>) {
    if to.is_some() && to <= a.done {
        return;
    }
    type Count<K> = fn(&mut ReadTally, &K, u32);
    fn one<K: Rec + Canon + 'static>(g: &Group, rs: &Arc<Vec<Arc<Counts>>>, pick: fn(&Counts) -> &Vec<(K, u32)>, count: Count<K>, w: (Option<(u32, u32)>, Option<(u32, u32)>), st: &TabStage<K>, id: u64) {
        let (rs, st) = (rs.clone(), st.clone());
        g.spawn(HIGH, "sjc-merge", move || {
            let v = segment_one(&rs, pick, w.0, w.1);
            let mut t = ReadTally::default();
            v.iter().for_each(|(k, c)| count(&mut t, k, *c));
            st.send(id, (v, t))
        });
    }
    let (rs, ap, id, w, g) = (Arc::new(a.runs.clone()), &a.appenders, a.nseg, (a.done, to), &a.group);
    one(g, &rs, |c| &c.sp, |t, k, c| t.mate(k.flags, k.clip, k.total_len(), c, true), w, &ap.sp, id);
    one(g, &rs, |c| &c.ex, |t, k, c| t.mate(k.flags, k.clip, k.alen as i64, c, false), w, &ap.ex, id);
    one(g, &rs, |c| &c.fsp, |t, k, c| t.frag(k.total_len(), c), w, &ap.fsp, id);
    one(g, &rs, |c| &c.fex, |t, k, c| t.frag(k.alen as i64, c), w, &ap.fex, id);
    one(g, &rs, |c| &c.fpr, |_, _, _| (), w, &ap.fpr, id);
    one(g, &rs, |c| &c.fpx, |_, _, _| (), w, &ap.fpx, id);
    a.nseg += 1;
    a.done = to;
    if let Some(w) = to {
        a.runs.retain(|r| !spent(r, w));
    }
}

/// The parts of one batch: what leads before both its start and every mate the pairers held after the previous batch is final.
fn take_parts(a: &mut Assembler, parts: Vec<Part>) {
    let start = parts.iter().find(|p| !p.pairer).and_then(|p| p.bound);
    let w = match (start, a.held) {
        (Some(s), Some(h)) => Some(s.min(h)),
        (Some(s), None) => Some(s),
        (None, h) => h,
    };
    if w.is_some() {
        dispatch(a, w);
    }
    a.held = parts.iter().filter(|p| p.pairer).filter_map(|p| p.bound).min();
    a.runs.extend(parts.into_iter().filter(|p| !counts__empty(&p.counts)).map(|p| Arc::new(p.counts)));
}

fn counts__empty(c: &Counts) -> bool {
    c.sp.is_empty() && c.ex.is_empty() && c.fsp.is_empty() && c.fex.is_empty() && c.fpr.is_empty() && c.fpx.is_empty()
}

/// The assembler stage: the parts of every batch (one from its batch task, one from each pairer) taken in file order. Before batch k
/// is added, the segment up to its bound is settled (merged by a task from the buffered batches, appended in order by the appender).
pub(crate) fn assemble(a: &mut Assembler, p: Part) {
    if a.cur.first().is_some_and(|c| c.seq != p.seq) {
        let parts = std::mem::take(&mut a.cur);
        take_parts(a, parts);
    }
    a.cur.push(p);
    if a.cur.len() == a.npair + 1 {
        let parts = std::mem::take(&mut a.cur);
        take_parts(a, parts);
    }
}

/// The end of the scan (after the stage's `flush`: the pairers' last parts, and the gaps a failed scan leaves): the rest.
pub(crate) fn assemble_finish(a: &mut Assembler) {
    let parts = std::mem::take(&mut a.cur);
    if !parts.is_empty() {
        take_parts(a, parts);
    }
    dispatch(a, None);
    a.runs.clear();
}

/// The appenders of a scan.
pub(crate) fn appenders(g: &Group) -> Appenders {
    fn st<K: Rec + 'static>(g: &Group, tag: &'static str) -> TabStage<K> {
        // one table's merged segments added in their order (their blocks encoded in parallel), with what they tell `reads:`
        Ordered::new(g, ORDER, tag, (TabBuilder::new(), ReadTally::default()), |b: &mut (TabBuilder<K>, ReadTally), (v, t)| {
            b.0.extend(v);
            b.1.add(t)
        })
    }
    Appenders { sp: st(g, "sjc-append-sp"), ex: st(g, "sjc-append-ex"), fsp: st(g, "sjc-append-fsp"), fex: st(g, "sjc-append-fex"), fpr: st(g, "sjc-append-fpr"), fpx: st(g, "sjc-append-fpx") }
}

/// The tables the appenders built (when they are idle), and the tallies of the mate-level and of the fragment tables; `remap`: the
/// final id of each provisional barcode id of a scan without a list.
pub(crate) fn appenders__tabs(a: &Appenders, remap: Option<&[u32]>) -> (ScanTabs, (ReadTally, ReadTally)) {
    // a table at a time: its old blocks are let go before the next is renumbered
    fn take<K: Rec + Canon + 'static>(s: &TabStage<K>, rm: Option<&[u32]>) -> (Tab<K>, ReadTally) {
        let (b, n) = s.with(std::mem::take);
        let t = b.finish();
        (match rm {
            Some(rm) => t.renumbered(rm),
            None => t,
        }, n)
    }
    let ((sp, mut r), (ex, re)) = (take(&a.sp, remap), take(&a.ex, remap));
    let ((fsp, mut f), (fex, fe)) = (take(&a.fsp, remap), take(&a.fex, remap));
    r.add(re);
    f.add(fe);
    ((sp, ex, fsp, fex, take(&a.fpr, remap).0, take(&a.fpx, remap).0), (r, f))
}
