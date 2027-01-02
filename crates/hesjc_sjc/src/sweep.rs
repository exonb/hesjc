//! Sweeps: every sample's tables read once, chromosome after chromosome, for many readers together. A reader
//! (`Sink`) has its own read policy and its own accumulator; the sweep decodes each block once and gives its accepted patterns to
//! every reader of its table. Only the chromosome being read is held: a reader folds a chromosome into its result as soon as every
//! sample's tasks of it are done.
use crate::types::{table, ExKey, Level, Open, Opened, Read, Reader, RefRegions, Sink, Sjc, SpKey, Tab};
use std::sync::Mutex;

impl<S: Sink> Reader<S> {
    pub fn new(sink: S) -> Reader<S> {
        Reader { sink, got: Mutex::new(Vec::new()) }
    }
    /// the sink, after the sweep
    pub fn into_inner(self) -> S {
        self.sink
    }
}

/// the splice tables a policy level reads (`ReadPolicy::splice_tables`), and the exon tables
fn splice_codes(l: Level) -> &'static [u8] {
    match l {
        Level::Mate => &[table::SPLICE],
        Level::Fragment => &[table::SPLICE, table::FSPLICE],
        Level::Pair => &[table::FSPLICE, table::FPAIR],
    }
}
fn exon_codes(l: Level) -> &'static [u8] {
    match l {
        Level::Mate => &[table::EXON],
        Level::Fragment => &[table::EXON, table::FEXON],
        Level::Pair => &[table::FEXON, table::FPAIR_EX],
    }
}

impl<S: Sink> Read for Reader<S> {
    fn reads(&self, t: u8) -> bool {
        let l = self.sink.policy().level;
        splice_codes(l).contains(&t) || (self.sink.exons() && exon_codes(l).contains(&t))
    }
    fn begin(&self, s: usize, chrom: u32) -> Box<dyn Open + '_> {
        Box::new(Opened { r: self, p: self.sink.part(s, chrom) })
    }
    fn chrom_done(&self, chrom: u32, n: usize) {
        let mut got = std::mem::take(&mut *self.got.lock().unwrap_or_else(|e| e.into_inner()));
        got.sort_unstable_by_key(|x| (x.0, x.1));
        let mut parts: Vec<Vec<S::Part>> = (0..n).map(|_| Vec::new()).collect();
        for (s, _, p) in got {
            parts[s].push(p);
        }
        self.sink.chrom(chrom, parts);
    }
}

impl<S: Sink> Open for Opened<'_, S> {
    fn splice(&mut self, pats: &[(SpKey, u32)]) {
        let sink = &self.r.sink;
        let pol = sink.policy();
        for (k, c) in pats {
            if let Some(st) = pol.splice(k) {
                sink.splice(&mut self.p, k, *c, st);
            }
        }
    }
    fn exon(&mut self, pats: &[(ExKey, u32)]) {
        let sink = &self.r.sink;
        let pol = sink.policy();
        for (k, c) in pats {
            if let Some(st) = pol.exon(k) {
                sink.exon(&mut self.p, k, *c, st);
            }
        }
    }
    fn end(self: Box<Self>, s: usize, task: usize) {
        self.r.got.lock().unwrap_or_else(|e| e.into_inner()).push((s, task, self.p));
    }
}

/// A table of a sample, by its kind of record.
enum Table<'a> {
    Splice(&'a Tab<SpKey>),
    Exon(&'a Tab<ExKey>),
}

fn tab(s: &Sjc, t: u8) -> Table<'_> {
    match t {
        table::SPLICE => Table::Splice(&s.splice),
        table::FSPLICE => Table::Splice(&s.fsplice),
        table::FPAIR => Table::Splice(s.fpair()),
        table::EXON => Table::Exon(&s.exon),
        table::FEXON => Table::Exon(&s.fexon),
        _ => Table::Exon(&s.fpair_ex),
    }
}

/// Sweep `sjcs` for `readers`: chromosome `c` of the sweep is reference `r` of sample `s` where `maps[s][r] == c` (`nchrom`
/// chromosomes). Each block is decoded once and its patterns go to every reader of its table; a reader's tasks are folded in
/// parallel, its chromosomes in order.
pub fn sweep(sjcs: &[&Sjc], maps: &[Vec<u32>], nchrom: usize, readers: &[&dyn Read]) {
    sweep_in(sjcs, maps, nchrom, None, readers)
}

/// `sweep` over the blocks that overlap `only` (by sample its regions; a block whose patterns all lie outside them, by its span in the
/// block index, is not decoded). The patterns of the blocks read are all passed on: a reader keeps those it wants.
pub fn sweep_in(sjcs: &[&Sjc], maps: &[Vec<u32>], nchrom: usize, only: Option<&[RefRegions]>, readers: &[&dyn Read]) {
    let n = sjcs.len();
    // the tables some reader wants, per sample
    let codes: Vec<u8> = [table::SPLICE, table::FSPLICE, table::FPAIR, table::EXON, table::FEXON, table::FPAIR_EX].into_iter().filter(|&t| readers.iter().any(|r| r.reads(t))).collect();
    // the blocks of every (sample, table) per chromosome, in block order
    let blocks = |s: usize, t: &Table, c: u32| -> Vec<usize> {
        let bs = match t {
            Table::Splice(x) => x.blocks(),
            Table::Exon(x) => x.blocks(),
        };
        bs.iter().enumerate().filter(|(_, b)| maps[s].get(b.ref_id as usize) == Some(&c) && only.is_none_or(|o| o[s].hits(b.ref_id, b.lo, b.hi))).map(|(i, _)| i).collect()
    };
    let width = he_par::width();
    for c in 0..nchrom as u32 {
        // tasks: (sample, table code, the blocks of one run), about four per thread over the chromosome
        let per: Vec<(usize, u8, Vec<usize>)> = (0..n).flat_map(|s| codes.iter().map(move |&t| (s, t))).map(|(s, t)| (s, t, blocks(s, &tab(sjcs[s], t), c))).filter(|x| !x.2.is_empty()).collect();
        let total: usize = per.iter().map(|x| x.2.len()).sum();
        let size = total.div_ceil(4 * width).max(1);
        let tasks: Vec<(usize, u8, &[usize])> = per.iter().flat_map(|(s, t, b)| b.chunks(size).map(move |ch| (*s, *t, ch))).collect();
        he_par::global().for_range(tasks.len(), |i| {
            let (s, t, bs) = tasks[i];
            // each block decoded once, given to every reader of the table
            let mut open: Vec<Box<dyn Open + '_>> = readers.iter().filter(|r| r.reads(t)).map(|r| r.begin(s, c)).collect();
            match tab(sjcs[s], t) {
                Table::Splice(x) => {
                    let mut buf = Vec::new();
                    for &b in bs {
                        x.decode_block(b, &mut buf);
                        open.iter_mut().for_each(|o| o.splice(&buf));
                    }
                }
                Table::Exon(x) => {
                    let mut buf = Vec::new();
                    for &b in bs {
                        x.decode_block(b, &mut buf);
                        open.iter_mut().for_each(|o| o.exon(&buf));
                    }
                }
            }
            open.into_iter().for_each(|o| o.end(s, i));
        });
        readers.iter().for_each(|r| r.chrom_done(c, n));
    }
}
