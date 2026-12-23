//! Running a query: the units of its table are shared out among the threads, each folds its records into rows or groups, and the
//! parts are joined in the order of the units.
use super::tables;
use super::types::*;
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::{self, lib_of_counts};
use crate::query::{bare, Locus, Places};
use anyhow::{bail, ensure, Context, Result};
use std::cmp::Ordering;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

/// rows a thread adds before it looks whether they are still wanted
const LOOK: usize = 4096;

/// Open the files (named after their stems) and the annotation: headers and block indexes only.
pub fn open(files: &[PathBuf], jcdb: Option<&Path>) -> Result<Set> {
    let samples: Vec<Sample> = he_par::map(files, |f| -> Result<Sample> {
        let s = sjc::open(f).with_context(|| f.display().to_string())?;
        let (a, d) = s.strand();
        Ok(Sample { name: f.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default(), lib: lib_of_counts(a, d), sjc: s })
    })
    .into_iter()
    .collect::<Result<_>>()?;
    let mut names: Vec<&str> = samples.iter().map(|s| s.name.as_str()).collect();
    names.sort_unstable();
    if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) {
        bail!("two files share the name '{}'", w[0]);
    }
    Ok(Set { samples, anno: jcdb.map(|j| JcDb::open(j).with_context(|| j.display().to_string())).transpose()? })
}

/// Run `q` and give its rows to `emit`, in order; at most `max` of them (the report says when there were more).
pub fn run<'s>(set: &'s Set, q: &Query, max: Option<usize>, emit: &mut dyn FnMut(&[Val<'s>]) -> Result<()>) -> Result<Report> {
    let (loci, ids) = places(set, q)?;
    let chroms: Vec<Cond> = q.conds.iter().filter(|c| on(q, c, "chrom")).map(bare_cond).collect();
    let x = Ctx {
        set,
        q,
        conds: q.conds.iter().filter(|c| !on(q, c, "chrom") && !(on(q, c, "sample") && q.view.table != Table::Samples)).collect(),
        near: loci.iter().map(|l| Places::index(l)).collect(),
        ids,
        span: span(q),
    };
    let mut rep = Report::default();
    let keep = |c: &str| chroms.iter().all(|k| chrom_passes(k, c));
    let samples: Vec<usize> = (0..set.samples.len()).filter(|&i| q.conds.iter().filter(|c| on(q, c, "sample")).all(|c| passes(c, &Val::Str(&set.samples[i].name)))).collect();
    let units = tables::units(&x, &samples, &keep, &mut rep.notes)?;

    let (w, shown, limit) = (q.items.len(), q.names.len(), q.limit.unwrap_or(usize::MAX));
    // one more than the caller takes shows that there are more
    let cap = limit.min(max.map_or(usize::MAX, |m| m.saturating_add(1)));
    let mut put = |cells: &[Val<'s>]| -> Result<bool> {
        rep.truncated = rep.rows < limit && Some(rep.rows) == max;
        if rep.rows >= limit || rep.truncated {
            return Ok(false);
        }
        emit(&cells[..shown])?;
        rep.rows += 1;
        Ok(true)
    };
    if q.grouped() || !q.order.is_empty() {
        let mut rows = if q.grouped() {
            let parts = he_par::map_range(units.len(), |i| fold(&x, &units, i, Want { cap: usize::MAX, held: &[], nth: 0 }).map(|f| f.groups)).into_iter().collect::<Result<Vec<_>>>()?;
            groups__rows(q, join(q, parts))
        } else {
            // with a limit only the best rows are kept, here and in each unit
            let all = Mutex::new(Rows::default());
            he_par::map_range(units.len(), |i| -> Result<()> {
                let part = fold(&x, &units, i, Want { cap, held: &[], nth: 0 })?.rows;
                let mut a = all.lock().expect("no thread fails while it adds rows");
                a.cells.extend(part.cells);
                a.at.extend(part.at);
                if a.at.len() / 2 >= cap.max(LOOK) {
                    best(q, &mut a, cap);
                }
                Ok(())
            })
            .into_iter()
            .collect::<Result<()>>()?;
            all.into_inner().expect("no thread fails while it adds rows")
        };
        if !q.order.is_empty() {
            best(q, &mut rows, cap);
        }
        for r in rows.cells.chunks(w) {
            if !put(r)? {
                break;
            }
        }
    } else {
        // in waves, so that a whole table passes through without being held
        let wave = 2 * he_par::width();
        let mut left = cap;
        'all: for first in (0..units.len()).step_by(wave) {
            let n = wave.min(units.len() - first);
            let held: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
            for part in he_par::map_range(n, |i| fold(&x, &units, first + i, Want { cap: left, held: &held, nth: i }).map(|f| f.rows)) {
                let part = part?;
                left = left.saturating_sub(part.at.len());
                for r in part.cells.chunks(w) {
                    if !put(r)? {
                        break 'all;
                    }
                }
            }
            if left == 0 {
                break;
            }
        }
    }
    Ok(rep)
}

/// Unit `i` read
fn fold<'c, 's>(x: &'c Ctx<'c, 's>, units: &[Unit], i: usize, want: Want<'c>) -> Result<Fold<'c, 's>> {
    let mut f = Fold { q: x.q, conds: &x.conds, unit: i as u32, seq: 0, rows: Rows::default(), groups: Groups::default(), last: 0, key: Vec::new(), cut: false, want };
    if !want.enough() {
        tables::scan(x, units[i], &mut f)?;
    }
    Ok(f)
}

fn on(q: &Query, c: &Cond, name: &str) -> bool {
    q.view.cols[c.col].name == name
}

/// The places of each `Near`; for an annotation table the ids of the genes named, which are meant themselves, not what overlaps them
fn places(set: &Set, q: &Query) -> Result<(Vec<Vec<Locus>>, Option<Vec<String>>)> {
    let anno = matches!(q.view.table, Table::Genes | Table::Transcripts | Table::Exons);
    ensure!(!anno || set.anno.is_some(), "table {} needs the annotation (--jcdb)", q.view.name);
    let mut ids: Option<Vec<String>> = None;
    let loci = q
        .near
        .iter()
        .map(|n| match n {
            Near::Regions(l) => Ok(l.clone()),
            Near::Genes(names) => {
                let db = set.anno.as_ref().context("gene = '...' needs the annotation (--jcdb)")?;
                let mut out = Vec::new();
                let mut own = Vec::new();
                for n in names {
                    let found = db.by_name(n)?;
                    ensure!(!found.is_empty(), "no gene {n} in the annotation");
                    for g in found {
                        let (s, e) = g.span();
                        out.push(Locus { id: String::new(), chrom: g.chrom.name().to_string(), s, e });
                        own.push(g.id);
                    }
                }
                if anno {
                    if let Some(before) = &ids {
                        own.retain(|g| before.contains(g));
                    }
                    ids = Some(own);
                }
                Ok(out)
            }
        })
        .collect::<Result<_>>()?;
    Ok((loci, ids))
}

/// The positions a record must reach for the conditions on `start`, `end` and `pos`. A run of `depth` is cut by its neighbours, so
/// there only conditions that leave the ends of the kept runs alone count: the lowest start and the highest end.
fn span(q: &Query) -> (i64, i64) {
    let num = |v: &Val| match v {
        Val::Int(x) => (*x, *x),
        Val::Real(x) => (x.floor() as i64, x.ceil() as i64),
        _ => (i64::MIN, i64::MAX),
    };
    let (mut lo, mut hi) = (i64::MIN, i64::MAX);
    for c in q.conds.iter().filter(|c| !c.not) {
        let name = q.view.cols[c.col].name;
        if !matches!(name, "start" | "end" | "pos") {
            continue;
        }
        let (a, b) = match &c.test {
            Test::Cmp(Op::Eq, v) => num(v),
            Test::Cmp(Op::Lt | Op::Le, v) => (i64::MIN, num(v).1),
            Test::Cmp(Op::Gt | Op::Ge, v) => (num(v).0, i64::MAX),
            Test::Between(a, b) => (num(a).0, num(b).1),
            Test::In(v) => v.iter().map(num).fold((i64::MAX, i64::MIN), |m, x| (m.0.min(x.0), m.1.max(x.1))),
            _ => continue,
        };
        let depth = q.view.table == Table::Depth;
        if !depth || name == "start" {
            lo = lo.max(a);
        }
        if !depth || name == "end" {
            hi = hi.min(b);
        }
    }
    (lo, hi)
}

// ------------------------------------------------------------------------------------------------------------------------------
// conditions
// ------------------------------------------------------------------------------------------------------------------------------

pub(super) fn passes(c: &Cond, v: &Val) -> bool {
    if c.test == Test::IsNull {
        return v.is_null() != c.not;
    }
    if v.is_null() {
        return false;
    }
    let y = match &c.test {
        Test::Cmp(op, x) => {
            let o = v.order(x);
            match op {
                Op::Eq => o == Ordering::Equal,
                Op::Ne => o != Ordering::Equal,
                Op::Lt => o == Ordering::Less,
                Op::Le => o != Ordering::Greater,
                Op::Gt => o == Ordering::Greater,
                Op::Ge => o != Ordering::Less,
            }
        }
        Test::In(l) => l.iter().any(|x| x == v),
        Test::Between(a, b) => v.order(a) != Ordering::Less && v.order(b) != Ordering::Greater,
        Test::Like(p) => v.text().is_some_and(|t| like(p, t)),
        Test::IsNull => unreachable!("answered above"),
    };
    y != c.not
}

/// `%`: any text, `_`: any one character; upper and lower case differ
fn like(p: &str, t: &str) -> bool {
    let (p, t): (Vec<char>, Vec<char>) = (p.chars().collect(), t.chars().collect());
    // on a mismatch the last % takes one character more
    let (mut i, mut j, mut back) = (0, 0, None);
    while j < t.len() {
        if p.get(i) == Some(&'%') {
            back = Some((i, j));
            i += 1;
        } else if p.get(i).is_some_and(|&c| c == '_' || c == t[j]) {
            (i, j) = (i + 1, j + 1);
        } else if let Some((a, b)) = back {
            back = Some((a, b + 1));
            (i, j) = (a + 1, b + 1);
        } else {
            return false;
        }
    }
    p[i..].iter().all(|&c| c == '%')
}

/// A condition on chromosomes with their names without "chr": files and queries may differ in it
fn bare_cond(c: &Cond) -> Cond {
    let b = |v: &Val<'static>| v.text().map_or(Val::Null, |t| Val::Text(bare(t).into()));
    let test = match &c.test {
        Test::Cmp(o, v) => Test::Cmp(*o, b(v)),
        Test::In(l) => Test::In(l.iter().map(b).collect()),
        Test::Between(x, y) => Test::Between(b(x), b(y)),
        t => t.clone(),
    };
    Cond { test, ..c.clone() }
}

fn chrom_passes(c: &Cond, name: &str) -> bool {
    let n = bare(name);
    match &c.test {
        Test::Like(p) => (like(p, n) || like(p, &format!("chr{n}"))) != c.not,
        _ => passes(c, &Val::Str(n)),
    }
}

impl<'s> Ctx<'_, 's> {
    /// the places on a chromosome, one index per condition; None: a condition has none there
    pub fn at(&self, chrom: &str) -> Option<Vec<&Places>> {
        self.near.iter().map(|m| m.get(bare(chrom))).collect()
    }
    /// can a record of a block over [lo, hi) meet the conditions on its position?
    pub fn reaches(&self, at: &[&Places], lo: i64, hi: i64) -> bool {
        hi >= self.span.0 && lo <= self.span.1 && at.iter().all(|p| p.over(lo, hi).next().is_some())
    }
}

// ------------------------------------------------------------------------------------------------------------------------------
// rows and groups
// ------------------------------------------------------------------------------------------------------------------------------

impl Want<'_> {
    /// The units before this one hold all the rows wanted: what it finds is not used, so it may stop anywhere.
    pub fn enough(&self) -> bool {
        self.held[..self.nth].iter().map(|n| n.load(Relaxed)).sum::<usize>() >= self.cap
    }
}

impl<'s> Fold<'_, 's> {
    pub fn passes(&self, get: &impl Fn(usize) -> Val<'s>) -> bool {
        self.conds.iter().all(|c| passes(c, &get(c.col)))
    }
    /// A record, by the values of its columns; false: no more are needed from this unit.
    pub fn take(&mut self, get: impl Fn(usize) -> Val<'s>) -> bool {
        if !self.passes(&get) {
            return true;
        }
        let q = self.q;
        if q.grouped() {
            self.key.clear();
            self.key.extend(q.group.iter().map(|&c| get(c)));
            if self.groups.keys.get(self.last) != Some(&self.key) {
                self.last = self.groups.slot(q, &self.key);
            }
            let w = q.items.len();
            for (i, a) in q.items.iter().zip(&mut self.groups.accs[self.last * w..]) {
                match i {
                    Item::Agg(_, None) => a.n += 1,
                    Item::Agg(g, Some(c)) => a.add(*g, get(*c)),
                    Item::Col(_) => {}
                }
            }
            return true;
        }
        let cap = self.want.cap;
        if self.cut {
            let last = &self.rows.cells[(cap - 1) * q.items.len()..];
            let o = q.order.iter().map(|&(k, desc)| {
                let Item::Col(c) = q.items[k] else { unreachable!("an aggregate makes groups") };
                let o = get(c).order(&last[k]);
                if desc { o.reverse() } else { o }
            });
            // on a tie the earlier record stays
            if o.into_iter().find(|o| o.is_ne()) != Some(Ordering::Less) {
                return true;
            }
        }
        self.rows.at.push((self.unit, self.seq));
        self.seq += 1;
        let n = self.rows.at.len();
        self.rows.cells.extend(q.items.iter().map(|i| match i {
            Item::Col(c) => get(*c),
            Item::Agg(..) => unreachable!("an aggregate makes groups"),
        }));
        if !q.order.is_empty() {
            if n / 2 >= cap.max(LOOK) {
                best(q, &mut self.rows, cap);
                self.cut = true;
            }
            return true;
        }
        if let Some(h) = self.want.held.get(self.want.nth) {
            h.store(n, Relaxed);
        }
        n < cap && (n % LOOK != 0 || !self.want.enough())
    }
}

impl<'s> Groups<'s> {
    fn slot(&mut self, q: &Query, key: &Vec<Val<'s>>) -> usize {
        if let Some(&i) = self.at.get(key) {
            return i;
        }
        self.at.insert(key.clone(), self.keys.len());
        self.keys.push(key.clone());
        self.accs.extend(q.items.iter().map(|_| Acc { n: 0, int: 0, real: 0.0, best: Val::Null }));
        self.keys.len() - 1
    }
}

impl<'s> Acc<'s> {
    fn better(&mut self, g: Agg, v: Val<'s>) {
        let want = if g == Agg::Min { Ordering::Less } else { Ordering::Greater };
        if !v.is_null() && (self.best.is_null() || v.order(&self.best) == want) {
            self.best = v;
        }
    }
    fn add(&mut self, g: Agg, v: Val<'s>) {
        self.n += !v.is_null() as u64;
        match (g, v) {
            (Agg::Min | Agg::Max, v) => self.better(g, v),
            (Agg::Sum | Agg::Avg, Val::Int(x)) => self.int += x,
            (Agg::Sum | Agg::Avg, Val::Real(x)) => self.real += x,
            _ => {}
        }
    }
    fn join(&mut self, g: Agg, o: Acc<'s>) {
        self.n += o.n;
        self.int += o.int;
        self.real += o.real;
        self.better(g, o.best);
    }
    fn value(self, g: Agg, kind: Kind) -> Val<'s> {
        match g {
            Agg::Count => Val::Int(self.n as i64),
            _ if self.n == 0 => Val::Null,
            Agg::Min | Agg::Max => self.best,
            Agg::Sum if kind == Kind::Int => Val::Int(self.int),
            Agg::Sum => Val::Real(self.real),
            Agg::Avg => Val::Real((self.int as f64 + self.real) / self.n as f64),
        }
    }
}

/// The groups of all units; without GROUP BY there is one, also when no record was met
fn join<'s>(q: &Query, parts: Vec<Groups<'s>>) -> Groups<'s> {
    let mut all = Groups::default();
    if q.group.is_empty() {
        all.slot(q, &Vec::new());
    }
    let w = q.items.len();
    for p in parts {
        let mut accs = p.accs.into_iter();
        for k in &p.keys {
            let i = all.slot(q, k);
            for (a, (item, b)) in all.accs[i * w..].iter_mut().zip(q.items.iter().zip(accs.by_ref().take(w))) {
                if let Item::Agg(g, _) = item {
                    a.join(*g, b);
                }
            }
        }
    }
    all
}

fn groups__rows<'s>(q: &Query, g: Groups<'s>) -> Rows<'s> {
    let mut accs = g.accs.into_iter();
    let mut cells = Vec::with_capacity(accs.len());
    for k in &g.keys {
        cells.extend(q.items.iter().zip(accs.by_ref()).map(|(i, a)| match i {
            Item::Col(c) => k[q.group.iter().position(|x| x == c).expect("checked by the parser")].clone(),
            Item::Agg(g, c) => a.value(*g, c.map_or(Kind::Int, |c| q.view.cols[c].kind)),
        }));
    }
    Rows { cells, at: (0..g.keys.len() as u32).map(|i| (0, i)).collect() }
}

/// The first `k` rows in the order asked for, ties as they came
fn best(q: &Query, r: &mut Rows, k: usize) {
    let w = q.items.len();
    let mut ix: Vec<u32> = (0..r.at.len() as u32).collect();
    he_par::sort_unstable_by(&mut ix, |&a, &b| {
        let (a, b) = (a as usize, b as usize);
        let by = |&(c, desc): &(usize, bool)| {
            let o = r.cells[a * w + c].order(&r.cells[b * w + c]);
            if desc { o.reverse() } else { o }
        };
        q.order.iter().map(by).find(|o| o.is_ne()).unwrap_or(Ordering::Equal).then(r.at[a].cmp(&r.at[b]))
    });
    ix.truncate(k);
    let mut cells = Vec::with_capacity(ix.len() * w);
    for &i in &ix {
        cells.extend(r.cells[i as usize * w..][..w].iter_mut().map(|c| std::mem::replace(c, Val::Null)));
    }
    *r = Rows { cells, at: ix.iter().map(|&i| r.at[i as usize]).collect() };
}
