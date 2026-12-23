//! The data of a query; the other modules of `sql` are functions over them.
use crate::indexer::jcdb::file::JcFile;
use crate::indexer::sjc::{LibType, Sjc};
use crate::query::{Locus, Places};
use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

// ------------------------------------------------------------------------------------------------------------------------------
// schema
// ------------------------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Table {
    Samples,
    Junctions,
    Reads,
    Depth,
    Alleles,
    Genes,
    Transcripts,
    Exons,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Int,
    Real,
    Text,
}

/// A column of a table
#[derive(Debug)]
pub struct Col {
    pub name: &'static str,
    pub kind: Kind,
    pub doc: &'static str,
}

/// A table as a query sees it
#[derive(Debug)]
pub struct View {
    pub table: Table,
    pub name: &'static str,
    pub doc: &'static str,
    pub cols: &'static [Col],
}

/// A value; text of the open files is borrowed from them
#[derive(Clone, Debug)]
pub enum Val<'s> {
    Null,
    Int(i64),
    Real(f64),
    Str(&'s str),
    Text(Box<str>),
}

impl Val<'_> {
    pub fn text(&self) -> Option<&str> {
        match self {
            Val::Str(s) => Some(s),
            Val::Text(s) => Some(s),
            _ => None,
        }
    }
    pub fn is_null(&self) -> bool {
        matches!(self, Val::Null)
    }
    /// a total order for sorting and grouping: nothing, numbers, text
    pub fn order(&self, o: &Val) -> Ordering {
        let class = |v: &Val| match v {
            Val::Null => 0,
            Val::Int(_) | Val::Real(_) => 1,
            _ => 2,
        };
        match (self, o) {
            (Val::Int(a), Val::Int(b)) => a.cmp(b),
            (Val::Int(a), Val::Real(b)) => (*a as f64).total_cmp(b),
            (Val::Real(a), Val::Int(b)) => a.total_cmp(&(*b as f64)),
            (Val::Real(a), Val::Real(b)) => a.total_cmp(b),
            _ => match (self.text(), o.text()) {
                (Some(a), Some(b)) => a.cmp(b),
                _ => class(self).cmp(&class(o)),
            },
        }
    }
}

impl PartialEq for Val<'_> {
    fn eq(&self, o: &Self) -> bool {
        self.order(o) == Ordering::Equal
    }
}
impl Eq for Val<'_> {}
/// Equal values of one column hash alike (a column has one kind)
impl Hash for Val<'_> {
    fn hash<H: Hasher>(&self, h: &mut H) {
        match self {
            Val::Null => 0u8.hash(h),
            Val::Int(x) => x.hash(h),
            Val::Real(x) => x.to_bits().hash(h),
            v => v.text().hash(h),
        }
    }
}

// ------------------------------------------------------------------------------------------------------------------------------
// the query
// ------------------------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Agg {
    Count,
    Sum,
    Min,
    Max,
    Avg,
}

/// What a column of the result holds: a column of the table, or an aggregate of one (`count(*)`: of none)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Item {
    Col(usize),
    Agg(Agg, Option<usize>),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Test {
    Cmp(Op, Val<'static>),
    In(Vec<Val<'static>>),
    Between(Val<'static>, Val<'static>),
    Like(String),
    IsNull,
}

/// A condition on a column. A test of a missing value is false, negated or not (`IsNull` apart)
#[derive(Clone, Debug, PartialEq)]
pub struct Cond {
    pub col: usize,
    pub not: bool,
    pub test: Test,
}

/// A condition on where a row lies: it overlaps one of the places
#[derive(Clone, Debug, PartialEq)]
pub enum Near {
    Regions(Vec<Locus>),
    Genes(Vec<String>),
}

/// A checked query: columns are indexes into `view.cols`
#[derive(Clone, Debug)]
pub struct Query {
    pub view: &'static View,
    /// the first `names.len()` are the result, the others only order it
    pub items: Vec<Item>,
    pub names: Vec<String>,
    pub conds: Vec<Cond>,
    pub near: Vec<Near>,
    pub group: Vec<usize>,
    /// (index into `items`, descending)
    pub order: Vec<(usize, bool)>,
    pub limit: Option<usize>,
}

// ------------------------------------------------------------------------------------------------------------------------------
// running it
// ------------------------------------------------------------------------------------------------------------------------------

/// An opened sample
pub struct Sample {
    pub name: String,
    /// None: too few informative reads to tell
    pub lib: Option<LibType>,
    pub sjc: Sjc,
}

/// What queries run on: the samples in the order given and the annotation, headers and indexes in memory, blocks on disk
pub struct Set {
    pub samples: Vec<Sample>,
    pub anno: Option<JcFile>,
}

/// What a query says beside its rows
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub rows: usize,
    /// rows were left out because of the caller's `max` (not the query's own LIMIT)
    pub truncated: bool,
    /// what a reader of the rows must know (samples without the table asked for)
    pub notes: Vec<String>,
}

/// A piece of the table, in the order of the result: chromosome `r` of sample `s`, or block `r` of the annotation
#[derive(Clone, Copy, Debug)]
pub(super) struct Unit {
    pub s: usize,
    pub r: usize,
}

/// What every unit of a query reads
pub(super) struct Ctx<'q, 's> {
    pub set: &'s Set,
    pub q: &'q Query,
    /// the conditions left to test on a record: those on sample and chromosome are answered by the choice of units
    pub conds: Vec<&'q Cond>,
    /// one index of places per `Near`
    pub near: Vec<std::collections::HashMap<&'q str, Places>>,
    /// ids of the genes named in the query (annotation tables)
    pub ids: Option<Vec<String>>,
    /// a record that ends before the first or starts after the second fails a condition on its position
    pub span: (i64, i64),
}

/// Rows, flat; `at` is where each came from (unit, number in it), which breaks ties of an order
#[derive(Default)]
pub(super) struct Rows<'s> {
    pub cells: Vec<Val<'s>>,
    pub at: Vec<(u32, u32)>,
}

/// A running aggregate
#[derive(Clone, Debug)]
pub(super) struct Acc<'s> {
    pub n: u64,
    pub int: i64,
    pub real: f64,
    pub best: Val<'s>,
}

/// Groups in the order they were first seen
#[derive(Default)]
pub(super) struct Groups<'s> {
    pub at: he_hash::AHashMap<Vec<Val<'s>>, usize>,
    pub keys: Vec<Vec<Val<'s>>>,
    /// one per item, `items.len()` for each group
    pub accs: Vec<Acc<'s>>,
}

/// How many rows are wanted, and what the units running beside this one hold so far
#[derive(Clone, Copy)]
pub(super) struct Want<'c> {
    pub cap: usize,
    /// rows of each unit of the wave (nothing: the order of the units does not decide which rows are kept)
    pub held: &'c [std::sync::atomic::AtomicUsize],
    pub nth: usize,
}

/// Where the records of one unit go: rows or groups
pub(super) struct Fold<'c, 's> {
    pub q: &'c Query,
    pub conds: &'c [&'c Cond],
    pub unit: u32,
    /// rows taken so far, those cut since included
    pub seq: u32,
    pub rows: Rows<'s>,
    pub groups: Groups<'s>,
    /// the group of the last record: records of one group come in runs
    pub last: usize,
    pub key: Vec<Val<'s>>,
    /// with ORDER BY and LIMIT: the first `cap` rows are sorted, a record after the last of them is out
    pub cut: bool,
    pub want: Want<'c>,
}
