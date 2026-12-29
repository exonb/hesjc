//! `bam__sjc`: streaming BAM scan -> `.sjc`.
//!
//! One pass, as tasks of the process's pool (`he_par`): reading, inflating, every batch, the pairers, merging and appending. Each batch counts its patterns, the assembler merges the
//! batches in file order and encodes every pattern the scan has passed, so memory holds the batches in flight and the patterns
//! that may still grow, not the sample's tables. Nothing usable is dropped but unspliced secondary alignments (the
//! primary of a multi-mapped read is kept, flags::MULTI; spliced secondaries stay for regtools-like junction counts): every
//! alignment goes into the mate tables with its flags; overlapping clean mate pairs also go merged into the fragment tables
//! (their mates flagged MERGED). With `ScanOpts::pairs`, the other clean pairs on one reference go once into the pair section
//! (`fpair` / `fpair_ex`, the union of both mates' blocks); the other tables stay as without it.
//! `bam__pairs` makes the pair section alone (`Sjc::append_pairs` adds it to a stored file).
use crate::types::{AlLocal, AlStage, AsmStage, Assembler, BatchOut, BcOpts, Genome, Live, Local, Loose, Merger, Mode, PairStage, Pairer, Part, ScanCtx, ScanOpts, SjcFeed};
use anyhow::Result;
use he_par::{Ordered, ORDER};
use hesjc_bam::{order, Record, StreamOpts, Work};
use hesjc_sjc::{BcIds, BcMeta, Sjc};
use hesjc_util::util::cache::Fp;
use std::path::Path;
use std::sync::{Arc, Mutex};
use crate::{pair::*, record::*, tables::*};

pub const SCAN_VERSION: u64 = 4;

impl Default for BcOpts {
    fn default() -> Self {
        BcOpts { tag: *b"CB", umi_tag: Some(*b"UB"), umi_dedup: true }
    }
}

impl Default for ScanOpts {
    fn default() -> Self {
        ScanOpts { mate_merge: true, pairs: false, multi: false, long: false, batch_bytes: 8 << 20, bc: None, bc_list: None, snp: None }
    }
}

impl ScanOpts {
    /// Fingerprint of the options that change the content (thread counts do not).
    /// The pair section enters only when asked for (`pairs`): a scan without it has the fingerprint of the scans before it.
    pub fn fp(&self) -> Fp {
        let f = self.fp_tables();
        if self.records_molecules() {
            return f.str("molecules");
        }
        if self.records_pairs() { f.str("pairs") } else { f }
    }
    /// `fp` without the pair section: the fingerprint of the four read tables (a file with the pair section appended by
    /// `Sjc::append_pairs` keeps the fingerprint of its scan)
    pub fn fp_tables(&self) -> Fp {
        let f = Fp::new("scan").u64(SCAN_VERSION).u64(self.mate_merge as u64);
        let f = if self.long { f.str("long") } else { f };
        let f = if self.records_multi() { f.str("multi") } else { f };
        match &self.bc {
            None => f,
            Some(b) => {
                let f = f.str("bc").bytes(&b.tag).bytes(&b.umi_tag.unwrap_or([0, 0])).u64((b.umi_dedup && b.umi_tag.is_some()) as u64);
                match &self.bc_list {
                    None => f,
                    Some(l) => f.str("list").u64(l.fp),
                }
            }
        }
    }
    /// A barcode scan that counts UMIs: its pair section holds the molecules, each once, as the union of its reads' blocks
    /// (`pair::take_mols`), so `Level::Pair` counts molecules; the read tables stay as they are
    pub fn records_molecules(&self) -> bool {
        self.bc.as_ref().is_some_and(|b| b.umi_dedup && b.umi_tag.is_some())
    }
    /// the scan records the pair section (pairs are resolved only with mate merging)
    pub fn records_pairs(&self) -> bool {
        self.pairs && self.mate_merge
    }
    /// The multi-set table is asked for and the scan is of bulk short reads.
    pub fn records_multi(&self) -> bool {
        self.multi && !self.long && self.bc.is_none()
    }
}

/// `bam:` of the metadata: the BAM's file name and size and its header lines other than the references (`@HD`, `@RG`, `@PG`
/// with the aligner and its command line, `@CO`)
fn bam_meta(path: &Path, text: &str) -> String {
    use he_yml::{Mapping, Value};
    let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with("@SQ") && !l.trim().is_empty()).collect();
    let mut b = Mapping::new();
    b.insert(Value::String("file".into()), Value::String(path.file_name().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default()));
    if let Ok(m) = std::fs::metadata(path) {
        b.insert(Value::String("bytes".into()), Value::Number(m.len().into()));
    }
    b.insert(Value::String("header".into()), Value::Sequence(lines.iter().map(|l| Value::String(l.to_string())).collect()));
    let mut top = Mapping::new();
    top.insert(Value::String("bam".into()), Value::Mapping(b));
    he_yml::yml::to_string(&Value::Mapping(top)).unwrap_or_default()
}

/// Stage function: scan one BAM into an in-memory `Sjc`.
pub fn bam__sjc(path: &Path, sample: &str, opts: &ScanOpts) -> Result<Sjc> {
    scan(path, sample, opts, Mode { pairs: opts.records_pairs(), long: opts.long, multi: opts.records_multi(), ..Default::default() })
}

/// The pair section of a BAM alone (`fpair` / `fpair_ex` of `Sjc`; its other tables empty, no allele counts): what a scan with
/// `pairs` adds, for `Sjc::append_pairs` on a file scanned without. `opts`: the options of that scan (`mate_merge` must be on);
/// barcode scans (`.ssjc`) are not supported.
pub fn bam__pairs(path: &Path, sample: &str, opts: &ScanOpts) -> Result<Sjc> {
    anyhow::ensure!(opts.mate_merge, "pairs: the scan of {} did not resolve mate pairs (no mate merge)", path.display());
    anyhow::ensure!(opts.bc.is_none(), "pairs: barcode scans (.ssjc) are not supported");
    let o = ScanOpts { snp: None, pairs: true, ..opts.clone() };
    scan(path, sample, &o, Mode { pairs: true, only_pairs: true, ..Default::default() })
}

fn scan(path: &Path, sample: &str, opts: &ScanOpts, mode: Mode) -> Result<Sjc> {
    let header = hesjc_bam::header(path)?;
    // segments are settled, molecules and allele pages closed as the stream passes them: only a sorted file is read right
    order::check_start(path)?;
    let l = begin(header.refs.clone(), sample, opts, mode, None)?;
    hesjc_bam::stream_work(path, &StreamOpts { batch_bytes: opts.batch_bytes.max(1 << 12) }, &l.group, l.ctx.clone())?;
    end(l, Fp::default().file_content(path).0, bam_meta(path, &header.text), || order::unsorted(path))
}

impl SjcFeed {
    /// A scan of the records of an alignment against `refs` (name, length), to be fed by `push`. `genome`: the reference of the allele
    /// counts, held already (an aligner's), instead of the fasta of `opts.snp`, whose rules it follows (`Genome::of`).
    pub fn new(refs: Vec<(String, u32)>, sample: &str, opts: &ScanOpts, genome: Option<Genome>) -> Result<SjcFeed> {
        anyhow::ensure!(opts.bc.is_none() && !opts.long, "a fed scan takes bulk short reads");
        anyhow::ensure!(genome.is_none() || opts.snp.is_some(), "a reference for the allele counts, but no allele options");
        let live = begin(refs, sample, opts, Mode { pairs: opts.records_pairs(), multi: opts.records_multi(), ..Default::default() }, genome.map(Arc::new))?;
        let feed = hesjc_bam::Feed::new(&live.group, live.ctx.clone());
        Ok(SjcFeed { live, feed })
    }

    /// The next records in coordinate order: whole BAM records, each `[u32 block_size][body]`.
    pub fn push(&mut self, buf: Vec<u8>) -> Result<()> {
        self.feed.push(buf)
    }

    /// The tables. `input`: the fingerprint of what the records came from (it stands where a scan keeps its BAM's: reads, index,
    /// aligner and its options); `meta`: the metadata (YAML), as a scan keeps the BAM's header.
    pub fn finish(self, input: u64, meta: String) -> Result<Sjc> {
        self.feed.end();
        end(self.live, input, meta, || anyhow::anyhow!("records fed to the scan are not sorted by coordinate"))
    }
}

/// The stages of a scan, ready for its records.
fn begin(refs: Vec<(String, u32)>, sample: &str, opts: &ScanOpts, mode: Mode, held: Option<Arc<Genome>>) -> Result<Live> {
    let pool = he_par::global();
    let ids: Option<Arc<BcIds>> = opts.bc.as_ref().map(|_| Arc::new(BcIds::new(opts.bc_list.clone())));
    let t0 = std::time::Instant::now();
    // allele counts: the reference in memory, a stage adding the batches' pages in file order
    let genome: Option<Arc<Genome>> = match held {
        Some(g) => Some(g),
        None => opts.snp.as_ref().map(|o| Genome::shared(o, &refs)).transpose()?,
    };
    let t_ref = t0.elapsed().as_secs_f64();
    let t1 = std::time::Instant::now();

    // the stages: every batch a task; mates whose partner lies in another batch to the pairers (a share of the names each); the
    // tables assembled in file order while the stream runs (without a barcode list under provisional ids, renumbered at the end)
    let group = pool.group();
    let npair = pool.width().max(1);
    let apps = appenders(&group);
    let asm: AsmStage = Ordered::new(
        &group,
        ORDER,
        "sjc-assemble",
        Assembler { runs: Vec::new(), cur: Vec::new(), nseg: 0, held: None, done: None, npair, group: group.clone(), appenders: apps.clone() },
        assemble,
    );
    let pairers: Vec<PairStage> = (0..npair).map(|k| Ordered::new(&group, ORDER, "sjc-pair", Pairer::new(mode, asm.clone(), k, npair), pair_batch)).collect();
    let alleles: Option<AlStage> = genome.clone().map(|g| Ordered::new(&group, ORDER, "sjc-alleles", Merger::new(g, &group), Merger::add));
    let ctx = Arc::new(ScanCtx {
        opts: opts.clone(),
        mode,
        ids,
        genome,
        locals: Mutex::new(Vec::new()),
        totals: Mutex::new(Default::default()),
        spans: Mutex::new(Vec::new()),
        pairers,
        asm,
        alleles,
        multi: Mutex::new(Vec::new()),
        err: Mutex::new(None),
    });
    Ok(Live { ctx, group, apps, refs, sample: sample.to_string(), t_ref, t1 })
}

/// The stream is over: the last parts of every stage, then the tables.
fn end(l: Live, input: u64, meta: String, unsorted: impl FnOnce() -> anyhow::Error) -> Result<Sjc> {
    let Live { ctx, group, apps, refs, sample, t_ref, t1 } = l;
    let (opts, mode, ids, asm) = (&ctx.opts, ctx.mode, ctx.ids.clone(), &ctx.asm);
    let sample = sample.as_str();
    group.wait();
    let t_stream = t1.elapsed().as_secs_f64();
    // the end: the pairers' last parts, then the rest of the tables
    for p in &ctx.pairers {
        p.flush();
        p.with(pair_finish);
    }
    group.wait();
    asm.flush();
    asm.with(assemble_finish);
    if let Some(a) = &ctx.alleles {
        a.with(Merger::close_all);
    }
    group.wait();
    if let Some(e) = ctx.err.lock().unwrap().take() {
        return Err(e);
    }
    let mut spans = std::mem::take(&mut *ctx.spans.lock().unwrap());
    spans.sort_unstable_by_key(|s| s.0);
    if !order::in_order(spans.into_iter().map(|s| s.1)) {
        return Err(unsorted());
    }

    let (mut stats, n_umi_dup, n_no_bc, n_off_list) = std::mem::take(&mut *ctx.totals.lock().unwrap());
    let mut n_unres = 0usize;
    for p in &ctx.pairers {
        p.with(|p| {
            stats.add(&p.st);
            n_unres += p.n;
        });
    }
    let (barcodes, remap) = ids.as_ref().map(|i| i.finish()).transpose()?.unwrap_or_default();
    let (t, tally) = appenders__tabs(&apps, remap.as_deref());
    let t_finish = t1.elapsed().as_secs_f64() - t_stream;
    if let Some(i) = ctx.alleles.as_ref().and_then(|a| a.gap()) {
        anyhow::bail!("allele counts: batch {i} never arrived");
    }
    let al_out = ctx.alleles.as_ref().map(|a| a.with(|m| m.tables(opts.bc.is_some(), remap.as_deref())));
    let mut s = Sjc {
        sample: sample.to_string(),
        paired: stats.n_paired > 0,
        long: opts.long,
        bam_fp: input,
        opts_fp: opts.fp().0,
        pair_info: true,
        qual_info: true,
        indel_info: true,
        clip_info: true,
        fpair_info: mode.pairs || opts.records_molecules(),
        refs,
        stats,
        bc: opts.bc.as_ref().map(|b| BcMeta {
            tag: String::from_utf8_lossy(&b.tag).into_owned(),
            umi_tag: b.umi_tag.map(|t| String::from_utf8_lossy(&t).into_owned()).unwrap_or_default(),
            umi_dedup: b.umi_dedup && b.umi_tag.is_some(),
            n_umi_dup,
            n_no_bc,
            n_off_list,
            barcodes,
        }),
        meta,
        tally: Some(tally),
        ..Default::default()
    };
    (s.splice, s.exon, s.fsplice, s.fexon, s.pairs.rest, s.fpair_ex) = t;
    if mode.multi {
        let m = hesjc_sjc::multi::sets_of(std::mem::take(&mut *ctx.multi.lock().unwrap()));
        eprintln!("  [scan {}] multi-mapped reads {} in {} sets of places", sample, m.iter().map(|x| x.n as u64).sum::<u64>(), m.len());
        s.multi = Some(m);
    }
    if s.bc.is_some() {
        let reads = s.count_cells();
        if let Some(m) = &mut s.bc {
            m.barcodes = m.barcodes.with_reads(&reads);
        }
    }
    if let Some((a, links, cells)) = al_out {
        if let Some(l) = &links {
            eprintln!("  [scan {}] allele links {}", sample, l.n);
        }
        if let Some(c) = &cells {
            eprintln!("  [scan {}] alleles by cell {}", sample, c.n);
        }
        (s.links, s.cell_alleles) = (links, cells);
        eprintln!(
            "  [scan {}] alleles: reference {:.1}s, bases {}, mismatches {:.3}%, sites {}",
            sample,
            t_ref,
            a.0.bases,
            100.0 * a.0.mismatches as f64 / a.0.bases.max(1) as f64,
            a.1.len()
        );
        s.alleles = Some(a);
    }
    eprintln!(
        "  [scan {}] stream {:.1}s, tables finished {:.1}s, cross-batch mates {}, barcodes {}, umi duplicates {}, reads without barcode {}, off the list {}",
        sample,
        t_stream,
        t_finish,
        n_unres,
        s.bc.as_ref().map_or(0, |m| m.barcodes.len()),
        n_umi_dup,
        n_no_bc,
        n_off_list
    );
    Ok(s)
}

/// The batches of a scan (`hesjc_bam::Work`): a batch counts its records (on the thread that inflated them, as a rule), then
/// hands on its allele pages to the allele stage, its loose mates to the pairers, its patterns to the assembler. A scan
/// without a barcode list changes the shared barcode ids: its batches are not worked ahead.
impl Work for ScanCtx {
    type Run = Local;
    type Out = BatchOut;

    fn ahead(&self) -> bool {
        self.ids.as_ref().is_none_or(|i| i.is_final())
    }

    /// UMI deduplication: the copies of a molecule share a place (`record.rs`), so a batch holding whole places sees them all
    fn whole_places(&self) -> bool {
        self.opts.bc.as_ref().is_some_and(|b| b.umi_dedup && b.umi_tag.is_some())
    }

    /// The working state from the batches before (its maps keep their room).
    fn begin(&self) -> Local {
        self.locals.lock().unwrap().pop().unwrap_or_else(|| Local { ids: self.ids.clone(), al: self.genome.clone().map(|g| AlLocal::new(g, self.opts.bc.is_some())), mode: self.mode, ..Default::default() })
    }

    fn record(&self, lc: &mut Local, rec: Record<'_>) {
        lc.span.see(rec);
        let f = *lc.first.get_or_insert((rec.ref_id(), rec.pos()));
        process(rec, &self.opts, lc, f);
    }

    /// The batch's counts sorted, its loose mates by pairer (one list each, empty too: every pairer takes every batch), its
    /// tallies; the working state back for the next batch.
    fn finish(&self, mut lc: Local) -> BatchOut {
        // the batch's start (the unplaced reads at the end of the file after every reference)
        let bound = lc.first.take().map(|(r, p)| if r < 0 { (u32::MAX, 0) } else { (r as u32, p.max(0) as u32) });
        let np = self.pairers.len();
        let mut loose: Vec<(Vec<_>, Vec<_>, Vec<_>)> = (0..np).map(|_| Default::default()).collect();
        for (k, f) in lc.unresolved.drain(..) {
            loose[(k.0 % np as u64) as usize].0.push((k, f));
        }
        for (k, f) in lc.pending.drain() {
            loose[(k.0 % np as u64) as usize].1.push((k, f));
        }
        for (k, f) in lc.mols.drain(..) {
            loose[(k % np as u64) as usize].2.push((k, f));
        }
        lc.seen.clear();
        let out = BatchOut {
            bound,
            span: std::mem::take(&mut lc.span),
            counts: tables__counts(&mut lc.t),
            loose,
            al: lc.al.as_mut().map(|a| a.take(bound)),
            multi: std::mem::take(&mut lc.multi),
            stats: std::mem::take(&mut lc.stats),
            n_umi_dup: std::mem::take(&mut lc.n_umi_dup),
            n_no_bc: std::mem::take(&mut lc.n_no_bc),
            n_off_list: std::mem::take(&mut lc.n_off_list),
        };
        self.locals.lock().unwrap().push(lc);
        out
    }

    fn commit(&self, o: BatchOut, seq: u64) {
        if let (Some(mut a), Some(st)) = (o.al, &self.alleles) {
            a.seq = seq;
            st.send(seq, a);
        }
        self.spans.lock().unwrap().push((seq, o.span));
        if !o.multi.is_empty() {
            self.multi.lock().unwrap().extend(o.multi);
        }
        let start = o.bound.unwrap_or((u32::MAX, 0));
        for (p, (rights, held, mols)) in self.pairers.iter().zip(o.loose) {
            p.send(seq, Loose { seq, start, rights, held, mols });
        }
        self.asm.send(seq * (self.pairers.len() as u64 + 1), Part { seq, pairer: false, bound: o.bound, counts: o.counts });
        let mut t = self.totals.lock().unwrap();
        t.0.add(&o.stats);
        t.1 += o.n_umi_dup;
        t.2 += o.n_no_bc;
        t.3 += o.n_off_list;
    }

    fn fail(&self, e: anyhow::Error) {
        self.err.lock().unwrap().get_or_insert(e);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testbam;
    use hesjc_sjc::{flags, ExKey, Level, LibType, ReadPolicy, SpKey, Tab};

    fn same4(a: &Sjc, b: &Sjc) -> bool {
        let sp = |x: &Tab<SpKey>, y: &Tab<SpKey>| x.iter().collect::<Vec<_>>() == y.iter().collect::<Vec<_>>();
        let ex = |x: &Tab<ExKey>, y: &Tab<ExKey>| x.iter().collect::<Vec<_>>() == y.iter().collect::<Vec<_>>();
        sp(&a.splice, &b.splice) && ex(&a.exon, &b.exon) && sp(&a.fsplice, &b.fsplice) && ex(&a.fexon, &b.fexon) && a.stats == b.stats
    }
    fn same_pairs(a: &Sjc, b: &Sjc) -> bool {
        a.fpair().iter().collect::<Vec<_>>() == b.fpair().iter().collect::<Vec<_>>() && a.fpair_ex.iter().collect::<Vec<_>>() == b.fpair_ex.iter().collect::<Vec<_>>()
    }
    fn total(p: &ReadPolicy, s: &Sjc) -> u64 {
        p.iter_splice(s).map(|x| x.1 as u64).sum::<u64>() + p.iter_exon(s).map(|x| x.1 as u64).sum::<u64>()
    }

    /// Alleles of a barcode scan: the sites and links of all cells are those of a bulk scan, with a list of barcodes or without, in
    /// large batches or small; the cells of a group give what a bulk scan of their reads alone gives; the file reads back the same.
    #[test]
    fn alleles_by_cell_add_up() {
        use hesjc_sjc::{BcList, Ssjc};
        let dir = std::env::temp_dir().join(format!("hesjc_cell_alleles_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let refs = [("1", 200_000), ("2", 200_000)];
        let (bam, sub, fa) = (dir.join("t.bam"), dir.join("sub.bam"), dir.join("g.fa"));
        testbam::write(&bam, &refs, testbam::sample(4000));
        testbam::write(&sub, &refs, testbam::sample(4000).into_iter().filter(|a| matches!(testbam::cell(a), 2 | 5)).collect());
        // the reference is A but for a C at every 37th position
        let seq: String = (0..200_000).map(|i| if i % 37 == 5 { 'C' } else { 'A' }).collect();
        std::fs::write(&fa, format!(">1\n{seq}\n>2\n{seq}\n")).unwrap();
        std::fs::write(dir.join("g.fa.fai"), "1\t200000\t3\t200000\t200001\n2\t200000\t200007\t200000\t200001\n").unwrap();
        std::fs::write(dir.join("list"), (3..10).map(|i| format!("C{i}\n")).collect::<String>()).unwrap();
        let bulk = ScanOpts { snp: Some(crate::SnpOpts { links: true, ..crate::SnpOpts::new(fa) }), ..Default::default() };
        let cells = ScanOpts { bc: Some(BcOpts { umi_tag: None, umi_dedup: false, ..Default::default() }), batch_bytes: 1 << 13, ..bulk.clone() };
        let listed = ScanOpts { bc_list: Some(Arc::new(BcList::read(&dir.join("list")).unwrap())), batch_bytes: 1 << 20, ..cells.clone() };
        let al = |s: &Sjc| (s.alleles.as_ref().unwrap().1.iter().collect::<Vec<_>>(), s.links.as_ref().unwrap().iter().collect::<Vec<_>>());

        let (all, part) = (bam__sjc(&bam, "S", &bulk).unwrap(), bam__sjc(&sub, "S", &bulk).unwrap());
        let (c, l) = (bam__sjc(&bam, "S", &cells).unwrap(), bam__sjc(&bam, "S", &listed).unwrap());
        assert!(al(&all).0.len() > 1000 && al(&all).1.len() > 1000 && all.cell_alleles.is_none());
        assert_eq!(al(&c).0, al(&all).0);
        assert_eq!(c.cell_alleles.as_ref().unwrap().iter().collect::<Vec<_>>(), l.cell_alleles.as_ref().unwrap().iter().collect::<Vec<_>>());
        assert_eq!(al(&c), al(&l));

        let p = dir.join("S.ssjc");
        c.write(&p).unwrap();
        let s = Ssjc::of(Sjc::open(&p).unwrap(), &p).unwrap();
        assert_eq!((al(&s.0), s.0.cell_alleles.as_ref().unwrap().n), (al(&c), c.cell_alleles.as_ref().unwrap().n));
        // barcodes C3 - C9 are ids 1 - 7: cell k has id 7 - k
        let of = |f: &dyn Fn(u32) -> bool| (0..8).map(|i| (i > 0 && f(7 - i)) as u32).collect::<Vec<u32>>();
        assert_eq!(al(&s.select_groups(&of(&|_| true), &["all".into()])[0]), al(&all));
        assert_eq!(al(&s.select_groups(&of(&|k| k == 2 || k == 5), &["two".into()])[0]), al(&part));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The pair section: a scan with it has the four tables of a scan without; appended later (`bam__pairs` + `append_pairs`) it is
    /// the same section; the pair level counts every clean pair on one reference once, contradicting pairs in `fpair_ex`; many
    /// small batches give the same.
    #[test]
    fn pair_section_scan_and_append() {
        let dir = std::env::temp_dir().join(format!("hesjc_pairs_scan_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("t.bam");
        let alns = testbam::sample(3000);
        let n_pairs = alns.iter().filter(|a| a.flag & 0x940 == 0x40 && a.flag & 0x8 == 0 && a.mref == a.ref_id && !a.name.ends_with('x')).count() as u64;
        // unspliced secondary alignments are not kept
        let n_aln = alns.iter().filter(|a| a.flag & 0x100 == 0 || a.cigar.len() > 1).count() as u64;
        testbam::write(&bam, &[("1", 1_000_000), ("2", 1_000_000)], alns);
        if let Some(keep) = std::env::var_os("HESJC_TEST_BAM_OUT") {
            std::fs::copy(&bam, keep).unwrap();
        }
        let o = ScanOpts::default();
        let po = ScanOpts { pairs: true, ..o.clone() };
        let plain = bam__sjc(&bam, "S", &o).unwrap();
        let with = bam__sjc(&bam, "S", &po).unwrap();
        assert!(same4(&plain, &with) && !plain.has_pairs() && with.has_pairs());
        assert_eq!((plain.opts_fp, with.opts_fp), (o.fp_tables().0, po.fp().0));
        assert_ne!(plain.opts_fp, with.opts_fp);
        // many small batches (mates across batches, tables settled while the stream runs): the same tables
        for bb in [1 << 12, 1 << 13] {
            let small = bam__sjc(&bam, "S", &ScanOpts { batch_bytes: bb, ..po.clone() }).unwrap();
            assert!(same4(&with, &small) && same_pairs(&with, &small), "batch {bb}");
        }

        // every alignment at mate level, every clean pair once at pair level
        let all = flags::INDEL | flags::MULTI | flags::NONPROPER | flags::SECONDARY | flags::CLIPPED;
        let mate = ReadPolicy { level: Level::Mate, allow: all, read_length: None, lib: LibType::Unstranded, pair_deny: 0, qual_deny: 0 };
        let pairs = ReadPolicy { level: Level::Pair, allow: flags::INDEL | flags::MULTI | flags::CLIPPED, ..mate };
        assert_eq!((total(&mate, &plain), total(&mate, &with)), (n_aln, n_aln));
        assert_eq!(total(&pairs, &with), n_pairs);
        assert!(with.fpair_ex.iter().any(|(k, _)| k.flags & flags::INCONS != 0 && k.merged()));
        assert!(with.fpair().iter().all(|(k, _)| k.merged()) && with.fpair().len() > 100);

        // appended to the file of the plain scan
        let f = dir.join("S.sjc");
        plain.write(&f).unwrap();
        let p = bam__pairs(&bam, "S", &o).unwrap();
        assert!(p.splice.is_empty() && p.exon.is_empty() && p.fsplice.is_empty() && same_pairs(&p, &with));
        Sjc::append_pairs(&f, &p, false).unwrap();
        let r = Sjc::open(&f).unwrap();
        assert!(same4(&plain, &r) && same_pairs(&with, &r) && r.has_pairs() && r.opts_fp == plain.opts_fp);
        assert_eq!(total(&pairs, &r), n_pairs);
        // a cache asking for pairs takes the appended file
        assert!(crate::load::cached(&bam, "S", &dir, &po) && Sjc::peek_has_pairs(&f));
        drop(r);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
