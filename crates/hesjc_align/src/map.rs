//! The alignment pipeline (`hesjc align`).
//!
//! source (reads: FASTQ files or an SRA run, as batches of pairs) -> pairing stage (trimming and sequence keys,
//! reads::Prep) -> prepare (this thread: sample-wide dense sequence ids; only unseen sequences become work) -> mapper (batches in flight on the he_par
//! pool: cache lookup or map_read, labels) -> intake (in batch order: results into the memo of shared
//! per-batch segments, cache records) -> output tasks (one pool task per batch, several at once:
//! per-read lines, pairing, BAM records, label and gene tallies) -> sink (in batch order: writers,
//! sorter, microexon and gene tallies; gives the batch token back). At the end: sorted BAM, SJ.out.tab,
//! counts, summary, me.tsv. Every alignment is checked base by base against the genome.

use crate::cache::*;
use crate::classify::*;
use crate::genome::Ref;
use crate::loci::Annot;
use crate::search::*;
use crate::{Index, motif::Motif};
use anyhow::{Result, ensure};
use he_par::prelude::*;
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

pub use crate::search::Cfg;

pub use crate::reads::Input;

pub struct RunOpts<'a> {
    pub index: &'a Path,
    pub annot: &'a Path,
    pub input: Input<'a>,
    pub out: &'a Path,
    pub max_pairs: Option<u64>,
    /// per-read table: all | novel (mates with novel structure) | none
    pub reads: &'a str,
    /// a single-cell library: read 1 is barcode and UMI, read 2 is mapped; the alignments make a `.ssjc`
    pub solo: Option<crate::solo::Solo>,
    /// cross-sample result cache file
    pub cache: Option<&'a Path>,
    /// unsorted | coord | none
    pub bam: &'a str,
    /// the `.sjc` of the alignments (PREFIX.sjc), scanned with these options as the records leave the sort; None: no .sjc
    pub sjc: Option<hesjc_scan::ScanOpts>,
    /// the allele counts of the `.sjc` (`sjc.snp` holds their rules) against the genome of the index, not a fasta read again
    pub snp_index: bool,
    pub bam_level: he_zip::Level,
    /// bytes of records held for coordinate sorting before runs are spilled to disk
    pub sort_mem: usize,
    pub max_multi: usize,
    /// command line for the BAM @PG header
    pub cmdline: String,
    /// variant table accepted as matches
    pub var: Option<&'a Path>,
    /// BAM tags: all | minimal
    pub tags: &'a str,
    /// write mates without a proper partner (else the pair is unmapped, as STAR)
    pub unpaired: bool,
    /// trim poly(G) tails and adapters (as fastp) before mapping
    pub trim: bool,
    /// drop the pairs fastp's read filters drop (a mate with > 40 % of its bases below Q15, > 5 N or < 15 bases), so that the
    /// input is what a fastp + aligner pipeline maps
    pub filter: bool,
    /// count multi-locus pairs whose loci all lie in one gene for that gene
    pub count_same: bool,
    /// motif tables restricted to genes
    pub low_mem: bool,
    /// map index files (shared page cache) instead of private copies
    pub mmap: bool,
    /// approximate bytes of per-sequence results kept for reuse; beyond it they are dropped and
    /// recomputed when seen again (same output)
    pub memo_mem: Option<usize>,
    /// bytes of seed-window hit lists kept for reuse (repeat families); 0: off
    pub win_memo: usize,
    pub cfg: Cfg,
}

impl RunOpts<'_> {
    /// both mates of a pair are mapped
    fn paired(&self) -> bool {
        self.input.paired() && self.solo.is_none()
    }
}

/// Result of one distinct sequence, kept for the whole run (compact: tens of millions of them).
struct Out {
    label: Box<str>,
    n_expl: u32,
    loci: u32,
    /// shared microexons (text and values); None for most mates
    sh: Option<Box<str>>,
    shv: Option<Box<[SharedMe]>>,
    /// explanations text for the per-read table, when the mate is written there
    ex: Option<Box<str>>,
    /// first block of the first explanation (duplicate / start counting)
    start: u64,
    /// encoded MateResult (pairing decodes it)
    enc: Box<[u8]>,
}

impl Out {
    /// approximate heap bytes (with the dictionary key: see prepare)
    fn bytes(&self) -> u64 {
        let opt = |x: &Option<Box<str>>| x.as_ref().map_or(0, |s| s.len());
        (std::mem::size_of::<Out>()
            + 32
            + self.label.len()
            + opt(&self.sh)
            + opt(&self.ex)
            + self.shv.as_ref().map_or(0, |v| std::mem::size_of_val(&v[..]))
            + self.enc.len()) as u64
    }
}

/// result of one distinct sequence, map time and whether it came from the cache
struct Fresh {
    out: Out,
    ns: u64,
    hit: bool,
}

/// A batch of pairs after the pairing stage (trimmed when asked) with the keys of its mates.
struct Paired {
    /// pairs of the input up to the end of this batch, those the filters drop included
    seen: u64,
    pairs: Vec<crate::reads::Pair>,
    keys: crate::reads::Keys,
}

/// One batch travelling through the stages.
struct Job {
    id: u64,
    /// `Paired::seen`
    seen: u64,
    /// (name, seq1, seq2, qual1, qual2)
    pairs: Vec<crate::reads::Pair>,
    /// sample-wide dense id of each mate's sequence (single-end: mate 2 = mate 1); a batch's new ids are given
    /// dictionary shard by shard, first-seen order inside a shard
    ids: Vec<[u32; 2]>,
    /// sequences not seen in any earlier pair, in id order, as (pair index, mate); their keys; the first's id
    miss: Vec<(u32, u8)>,
    mkeys: Vec<Box<[u8]>>,
    first: u32,
    /// mates looked up in the dictionary
    looked: u64,
    /// the memo was cleared before this batch: its ids start again at 0
    reset: bool,
}

impl Job {
    fn seq(&self, (pi, m): (u32, u8)) -> &[u8] {
        if m == 0 { &self.pairs[pi as usize].1 } else { &self.pairs[pi as usize].2 }
    }
}

/// Records and tallies of one chunk of pairs (output stage).
#[derive(Default)]
struct EmitChunk<'a> {
    bc: he_hash::AHashMap<(u8, &'a str), u64>,
    bp: he_hash::AHashMap<(&'a str, &'a str), u64>,
    buf: Vec<u8>,
    keys: Vec<(u64, u32)>,
    q: crate::count::QAgg,
    viol: u64,
    mols: crate::solo::Mols,
}

#[derive(Default)]
struct MeAgg {
    gene: Option<u32>,
    mates: u64,
    bins: [u64; 3],
    starts: std::collections::HashSet<u64>,
    starts12: std::collections::HashSet<u64>,
    flanks: HashMap<(u32, u32), u64>,
}

#[derive(Default)]
struct Collected {
    counts: std::collections::BTreeMap<String, u64>,
    pair_counts: std::collections::BTreeMap<String, u64>,
    cpu: HashMap<String, (u64, u64)>,
    memo_hits: u64,
    cache_hits: u64,
    cache_new: u64,
    agg: HashMap<(u32, u16), MeAgg>,
    idx: u64,
    memo_len: usize,
    memo_resets: u64,
    /// gene counts
    q: crate::count::QAgg,
    /// alignments whose bases disagree with the genome beyond what their explanation allows
    viol: u64,
}

#[allow(clippy::too_many_arguments)]
fn compute(r: &Ref, an: &Annot, mo: &Motif, o: &RunOpts, s: &[u8], key: &[u8], cache: &Cache, first: Option<crate::search::Seeds>) -> Fresh {
    let (m, ns, cached) = match cache.get(key) {
        Some(v) => (dec_result(v), 0, Some(*v)),
        None => {
            let t = std::time::Instant::now();
            let m = crate::search::map_read_on(r, an, mo, &o.cfg, s, first);
            (m, t.elapsed().as_nanos() as u64, None)
        }
    };
    let enc: Box<[u8]> = match cached {
        Some(v) => v.into(),
        None => enc_result(&m).into(),
    };
    let label = mate_label(an, &m, o.cfg.max_me);
    let shv = shared_me(an, &m, o.cfg.max_me, s.len());
    let novel = ["me", "nsite", "nexon", "combo", "frag", "alt"].iter().any(|t| label.contains(t));
    let keep = o.reads == "all" || (o.reads == "novel" && novel);
    let ex = keep.then(|| m.expl.iter().take(4).map(|e| fmt_expl(r, an, e, o.cfg.max_me, s.len())).collect::<Vec<_>>().join(";").into());
    let out = Out {
        label: label.into(),
        n_expl: m.expl.len() as u32,
        loci: core_loci(&m) as u32,
        sh: (!shv.is_empty()).then(|| fmt_shared(r, &shv).into()),
        shv: (!shv.is_empty()).then(|| shv.into()),
        ex,
        start: m.expl.first().map(|e| ((e.rc as u64) << 32) | e.blocks[0].g as u64).unwrap_or(u64::MAX),
        enc,
    };
    Fresh { out, ns, hit: cached.is_some() }
}

/// Shared, read-only state of the output stage.
struct Emit<'a> {
    o: &'a RunOpts<'a>,
    r: &'a Ref<'a>,
    an: &'a Annot,
    /// gene counts (ReadsPerGene): the annotation has transcripts.tsv
    count: bool,
    t1: std::time::Instant,
    /// pairs in the input, when that is known beforehand
    total: Option<u64>,
}

/// where a batch's BAM records go: the writer of the unsorted BAM, the sort (coordinate BAM, .sjc), both or neither
struct BamSink<'a> {
    unsorted: Option<&'a std::sync::mpsc::SyncSender<Vec<Vec<u8>>>>,
    sorter: Option<&'a mut crate::sorter::Sorter>,
}

/// Results of distinct sequences by dense id: one shared segment per batch (ids are given in first-seen
/// order, so the new ids of a batch are consecutive). Each output task holds a snapshot (a list of
/// segments), so batches are emitted while later ones are still being taken in.
#[derive(Clone, Default)]
struct Memo {
    segs: Vec<(u32, std::sync::Arc<[Out]>)>,
    len: u32,
}

impl Memo {
    fn get(&self, id: u32) -> &Out {
        let i = self.segs.partition_point(|s| s.0 <= id) - 1;
        &self.segs[i].1[(id - self.segs[i].0) as usize]
    }
    fn push(&mut self, v: Vec<Out>) {
        if !v.is_empty() {
            let n = v.len() as u32;
            self.segs.push((self.len, v.into()));
            self.len += n;
        }
    }
}

/// One batch after its output task, waiting for its turn in the sink.
struct Emitted {
    job: Job,
    memo: Memo,
    /// per-read table lines
    blob: String,
    /// per chunk of pairs: BAM records, their sort keys, gene tallies, genome-check violations
    chunks: Vec<(Vec<u8>, Vec<(u64, u32)>, crate::count::QAgg, u64)>,
    /// mate labels and label pairs, as summary lines
    counts: Vec<(String, u64)>,
    pair_counts: Vec<(String, u64)>,
}

/// Output task of one batch (a pool task, several batches at once): per-read lines, and per chunk of
/// pairs pairing, BAM records, label and gene tallies and the genome check. `base`: pairs before it.
fn emit_task(e: &Emit, job: Job, memo: Memo, base: u64, write_bam: bool) -> Emitted {
    let (o, an) = (e.o, e.an);
    let se = !o.paired();
    let nm = if se { 1 } else { 2 };
    let (blob, chunks, counts, pair_counts) = {
        let blob: String = job
            .pairs
            .par()
            .zip(job.ids.par())
            .enumerate()
            .map(|(i, ((name, ..), id))| {
                let mut lines = String::new();
                for (mate, &k) in [1, 2].iter().zip(id).take(nm) {
                    let x = memo.get(k);
                    if let Some(ex) = &x.ex {
                        lines.push_str(&format!("{}\t{name}\t{mate}\t{}\t{}\t{}\t{}\t{ex}\n", base + i as u64, x.label, x.n_expl, x.loci, x.sh.as_deref().unwrap_or(".")));
                    }
                }
                lines
            })
            .collect::<Vec<String>>()
            .concat();
        let do_pairs = write_bam || e.count;
        let pc = crate::pair::Ctx { ix: e.r.ix, an, max_multi: o.max_multi, max_me: o.cfg.max_me, var: &e.r.var, minimal: o.tags == "minimal", unpaired: o.unpaired };
        let chunks: Vec<EmitChunk> = job
            .pairs
            .par_chunks(2048)
            .zip(job.ids.par_chunks(2048))
            .map(|(ps, ids)| {
                let mut ch = EmitChunk::default();
                for (p, id) in ps.iter().zip(ids) {
                    let (o1, o2) = (memo.get(id[0]), memo.get(id[1]));
                    *ch.bc.entry((1, &*o1.label)).or_default() += 1;
                    if !se {
                        *ch.bc.entry((2, &*o2.label)).or_default() += 1;
                        *ch.bp.entry((&*o1.label, &*o2.label)).or_default() += 1;
                    }
                    if !do_pairs {
                        continue;
                    }
                    let d1 = dec_result(&o1.enc);
                    let x1 = crate::pair::MateIn { seq: &p.1, qual: &p.3, m: &d1, label: &o1.label, sh: o1.sh.as_deref().unwrap_or(".") };
                    let sum = if se {
                        crate::pair::records_se(&pc, &p.0, &x1, &mut ch.buf, &mut ch.keys, o.solo.as_ref().map(|s| (s, &p.5[..], &mut ch.mols)))
                    } else {
                        let d2 = dec_result(&o2.enc);
                        let x2 = crate::pair::MateIn { seq: &p.2, qual: &p.4, m: &d2, label: &o2.label, sh: o2.sh.as_deref().unwrap_or(".") };
                        crate::pair::records(&pc, &p.0, &x1, &x2, &mut ch.buf, &mut ch.keys)
                    };
                    ch.viol += sum.viol as u64;
                    if e.count {
                        ch.q.add(crate::count::classify(an, &sum, o.count_same));
                    }
                }
                if let Some(s) = &o.solo {
                    s.add(std::mem::take(&mut ch.mols));
                }
                if !write_bam {
                    ch.buf = vec![];
                    ch.keys = vec![];
                }
                ch
            })
            .collect();
        let mut bc: he_hash::AHashMap<(u8, &str), u64> = Default::default();
        let mut bp: he_hash::AHashMap<(&str, &str), u64> = Default::default();
        let mut out = Vec::with_capacity(chunks.len());
        for ch in chunks {
            for (k, v) in ch.bc {
                *bc.entry(k).or_default() += v;
            }
            for (k, v) in ch.bp {
                *bp.entry(k).or_default() += v;
            }
            out.push((ch.buf, ch.keys, ch.q, ch.viol));
        }
        let k = |l: &str| l.split('.').take(2).collect::<Vec<_>>().join(".");
        let counts = bc.into_iter().map(|((m, l), v)| (format!("R{m}\t{l}"), v)).collect();
        let pair_counts = bp.into_iter().map(|((x, y), v)| (format!("{}\t{}", k(x), k(y)), v)).collect();
        (blob, out, counts, pair_counts)
    };
    Emitted { job, memo, blob, chunks, counts, pair_counts }
}

/// The in-order rest of a batch's output (the sink): per-read lines to their writer, microexon tallies,
/// BAM records to the sorter or writer, and the run's tallies.
fn emit_sink(e: &Emit, c: &mut Collected, x: Emitted, wtx: &std::sync::mpsc::SyncSender<String>, sink: &mut BamSink) -> Result<()> {
    let (o, an) = (e.o, e.an);
    let se = !o.paired();
    let nm = if se { 1 } else { 2 };
    let Emitted { job, memo, blob, chunks, counts, pair_counts } = x;
    if !blob.is_empty() {
        wtx.send(blob).map_err(|_| anyhow::anyhow!("writer thread stopped"))?;
    }
    for id in &job.ids {
        for (mate, &k) in id.iter().enumerate().take(nm) {
            let x = memo.get(k);
            for m in x.shv.iter().flat_map(|v| v.iter()) {
                let a = c.agg.entry((m.g, m.len)).or_default();
                a.gene = a.gene.or(m.gene);
                a.mates += 1;
                a.bins[if m.anchor >= 12 { 0 } else if m.anchor >= 8 { 1 } else { 2 }] += 1;
                a.starts.insert(((mate as u64) << 63) | x.start);
                if m.anchor >= 12 {
                    a.starts12.insert(((mate as u64) << 63) | x.start);
                }
                *a.flanks.entry((m.up, m.down)).or_default() += 1;
            }
        }
    }
    let ng = an.genes.len();
    let mut bufs = vec![];
    for (buf, keys, q, viol) in chunks {
        c.q.merge(ng, q);
        c.viol += viol;
        match (sink.unsorted.is_some(), sink.sorter.as_mut()) {
            (true, Some(s)) => {
                s.push(buf.clone(), &keys)?;
                bufs.push(buf);
            }
            (false, Some(s)) => s.push(buf, &keys)?,
            (true, None) => bufs.push(buf),
            (false, None) => {}
        }
    }
    for (k, v) in counts {
        *c.counts.entry(k).or_default() += v;
    }
    for (k, v) in pair_counts {
        *c.pair_counts.entry(k).or_default() += v;
    }
    if let Some(t) = sink.unsorted
        && !bufs.is_empty()
    {
        t.send(bufs).map_err(|_| anyhow::anyhow!("BAM writer stopped"))?;
    }
    c.idx += job.pairs.len() as u64;
    let seen = job.seen;
    // the batch (reads, records) is freed elsewhere: the sink is the stage everything waits for
    std::thread::spawn(move || drop((job, memo)));
    let el = e.t1.elapsed().as_secs_f64();
    let (rss, hwm) = rss_gb();
    let unit = if se { "reads" } else { "pairs" };
    // read of the input so far; the count and the speed are of the pairs the filters pass
    let (of, left) = match e.total.filter(|&t| t > 0) {
        Some(t) => {
            let f = (seen as f64 / t as f64).min(1.0);
            (format!("{:.0}% of {:.1} M {unit}, ", (100.0 * f).floor(), t as f64 / 1e6), format!(", {} left", span(el * (1.0 - f) / f)))
        }
        None => Default::default(),
    };
    eprintln!("[align] {of}{:.1} M aligned in {}, {:.0} {unit}/s{left}, memory {rss:.1} GB (peak {hwm:.1})", c.idx as f64 / 1e6, span(el), c.idx as f64 / el);
    Ok(())
}

/// (current, peak) resident memory in GB
fn rss_gb() -> (f64, f64) {
    let (a, b) = he_par::rss().unwrap_or_default();
    (a as f64 / 1e9, b as f64 / 1e9)
}

/// a time for the eye: 45 s, 12 min, 1 h 05 min
fn span(s: f64) -> String {
    match s as u64 {
        x @ 0..=99 => format!("{x} s"),
        x @ 100..=5999 => format!("{} min", x.div_ceil(60)),
        x => format!("{} h {:02} min", x / 3600, x % 3600 / 60),
    }
}

pub fn run(o: &RunOpts) -> Result<()> {
    ensure!(matches!(o.bam, "unsorted" | "coord" | "none"), "--bam must be unsorted, coord or none");
    ensure!(matches!(o.tags, "all" | "minimal"), "--tags must be all or minimal");
    let t0 = std::time::Instant::now();
    let cache_load = o.cache.filter(|p| p.exists()).map(|p| {
        let p = p.to_path_buf();
        std::thread::spawn(move || load_cache(&p))
    });
    crate::store::set_mmap(o.mmap);
    crate::prepare(o.index)?;
    // the repeat guard knows 16-mer counts from HEAVY_MIN on only
    ensure!(64 * o.cfg.max_hits >= crate::HEAVY_MIN as usize, "--max-hits must be >= 16");
    let ix = Index::open(o.index)?;
    let mut r = Ref::new(&ix)?;
    r.wmemo = crate::wmemo::WinMemo::new(o.win_memo);
    if let Some(v) = o.var {
        r.var = load_var(&ix, v)?;
        eprintln!("[align] {} variant positions from {}", r.var.len(), v.display());
    }
    let an_owned = Annot::load(&r, o.annot)?;
    let spans: Option<Vec<(u32, u32)>> = o.low_mem.then(|| an_owned.genes.iter().map(|g| (g.start, g.end)).collect());
    let mo_owned = Motif::open(&crate::tables_dir(o.index), spans.as_deref(), ix.meta.genome_len)?;
    if o.low_mem {
        eprintln!("[align] low memory: {} motif positions inside genes", mo_owned.positions());
    }
    let (an, mo) = (&an_owned, &mo_owned);
    let count = o.annot.join("transcripts.tsv").exists();
    if !count {
        eprintln!("[align] {} missing (rerun `hesjc align annot`): no gene counts", o.annot.join("transcripts.tsv").display());
    }
    let mut cache_owned: Cache = Default::default();
    let mut cache_w: Option<std::io::BufWriter<std::fs::File>> = None;
    if let Some(cp) = o.cache {
        let fp = fingerprint(&ix, o)?;
        if let Some(h) = cache_load {
            let (cfp, m) = h.join().map_err(|_| anyhow::anyhow!("cache loader panicked"))??;
            ensure!(cfp == fp, "{} was made with another index, annotation or parameters; use another cache file", cp.display());
            eprintln!("[align] cache: {} sequences", m.len());
            cache_owned = m;
            cache_w = Some(std::io::BufWriter::with_capacity(1 << 24, std::fs::OpenOptions::new().append(true).open(cp)?));
        } else {
            let mut f = std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(cp)?);
            f.write_all(CACHE_MAGIC)?;
            f.write_all(&CACHE_VERSION.to_le_bytes())?;
            f.write_all(&fp.to_le_bytes())?;
            cache_w = Some(f);
        }
    }
    let cache = &cache_owned;
    eprintln!("[align] loaded in {:.1}s, memory {:.1} GB", t0.elapsed().as_secs_f64(), rss_gb().0);
    let t1 = std::time::Instant::now();
    let src = crate::reads::source(&o.input, o.max_pairs)?;
    // per-read table writer (no file with --reads none)
    let mut wf = match o.reads {
        "none" => None,
        _ => {
            let mut f = std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(o.out.with_extension("reads.tsv"))?);
            writeln!(f, "idx\tname\tmate\tlabel\tn\tloci\tshared_me\texplanations")?;
            Some(f)
        }
    };
    let (wtx, wrx) = std::sync::mpsc::sync_channel::<String>(4);
    let writer = std::thread::spawn(move || -> std::io::Result<()> {
        for blob in wrx {
            if let Some(f) = wf.as_mut() {
                f.write_all(blob.as_bytes())?;
            }
        }
        wf.as_mut().map_or(Ok(()), |f| f.flush())
    });
    // BAM: header now; unsorted chunks are compressed and written by a writer thread as they come,
    // coordinate mode goes through the sorter
    let mut bf = None;
    if o.bam != "none" {
        let contigs: Vec<(String, u64)> = ix.meta.contigs.iter().map(|c| (c.name.clone(), c.len)).collect();
        let mut f = std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(o.out.with_extension("bam"))?);
        f.write_all(&crate::bam::compress(&crate::bam::header(&contigs, o.bam == "coord", &o.cmdline), o.bam_level))?;
        bf = Some(f);
    }
    let (btx, bwriter) = if o.bam == "unsorted" {
        let mut f = bf.take().unwrap();
        let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<Vec<u8>>>(4);
        let level = o.bam_level;
        let h = std::thread::spawn(move || -> std::io::Result<std::io::BufWriter<std::fs::File>> {
            for raws in rx {
                let z: Vec<Vec<u8>> = raws.par().map(|b| crate::bam::compress(b, level)).collect();
                for b in z {
                    f.write_all(&b)?;
                }
            }
            Ok(f)
        });
        (Some(tx), Some(h))
    } else {
        (None, None)
    };
    let mut sorter = (o.bam == "coord" || o.sjc.is_some()).then(|| crate::sorter::Sorter::new(o.sort_mem, o.out));

    let (map_tx, map_rx) = std::sync::mpsc::sync_channel::<Job>(2);
    let (post_tx, post_rx) = std::sync::mpsc::channel::<(Job, Vec<Fresh>)>();
    let rr = &r;
    // a device seeds reads beside the pool when there is one (its tables upload meanwhile)
    let gtabs = crate::gpu::tabs(rr);
    let gt = gtabs.as_ref();
    // bytes / count of all results ever stored (prepare estimates the memo size from them)
    let (out_bytes, out_n) = (std::sync::atomic::AtomicU64::new(0), std::sync::atomic::AtomicU64::new(0));
    let (out_bytes, out_n) = (&out_bytes, &out_n);
    let em = Emit { o, r: rr, an, count, t1, total: o.input.total(o.max_pairs) };
    let em = &em;
    // a batch holds a token from mapping until the sink has emitted it: at most IN_FLIGHT
    // batches (with their reads and results) exist at any time
    const IN_FLIGHT: usize = 6;
    let (tok_tx, tok_rx) = std::sync::mpsc::sync_channel::<()>(IN_FLIGHT);
    for _ in 0..IN_FLIGHT {
        tok_tx.send(()).unwrap();
    }
    let st = &StageTimes::default();
    let mut prep = crate::reads::Prep::new(o.trim, o.filter, true);
    let collected = std::thread::scope(|scope| -> Result<Collected> {
        let mapper = scope.spawn(move || {
            he_par::global().scope(move |sc| {
                for job in map_rx {
                    let w = std::time::Instant::now();
                    if tok_rx.recv().is_err() {
                        break; // sink stopped
                    }
                    st.tok.fetch_add(w.elapsed().as_nanos() as u64, RLX);
                    let post_tx = post_tx.clone();
                    // a batch is a NORMAL-lane task: the pieces of running batches (JOIN lane) go first
                    sc.spawn_in(he_par::NORMAL, "map", move |_| {
                        let fresh: Vec<Fresh> = match gt {
                            // the reads the run's memo holds need no seeds; the others go through the device and the pool
                            Some(t) => {
                                let n = job.miss.len();
                                let hit: Vec<bool> = he_par::map_range(n, |i| cache.get(&job.mkeys[i][..]).is_some());
                                let todo: Vec<usize> = (0..n).filter(|&i| !hit[i]).collect();
                                let seqs: Vec<&[u8]> = todo.iter().map(|&i| job.seq(job.miss[i])).collect();
                                let mapped = crate::gpu::map_batch(t, rr, &o.cfg, &seqs, |k, first| compute(rr, an, mo, o, seqs[k], &job.mkeys[todo[k]], cache, first));
                                let mut got: Vec<Option<Fresh>> = he_par::map_range(n, |i| hit[i].then(|| compute(rr, an, mo, o, job.seq(job.miss[i]), &job.mkeys[i], cache, None)));
                                for (&i, f) in todo.iter().zip(mapped) {
                                    got[i] = Some(f);
                                }
                                got.into_iter().map(Option::unwrap).collect()
                            }
                            None => job.miss.par().zip(job.mkeys.par()).map(|(&x, k)| compute(rr, an, mo, o, job.seq(x), k, cache, None)).collect(),
                        };
                        let _ = post_tx.send((job, fresh));
                    });
                }
            });
        });
        let sorter = &mut sorter;
        let write_bam = btx.is_some() || sorter.is_some();
        // emitted batches, in any order: the sink takes them in batch order
        let (sink_tx, sink_rx) = std::sync::mpsc::channel::<(u64, Emitted)>();
        let sink = scope.spawn(move || -> Result<Collected> {
            let mut c = Collected::default();
            let mut bs = BamSink { unsorted: btx.as_ref(), sorter: sorter.as_mut() };
            let mut pending: std::collections::BTreeMap<u64, Emitted> = Default::default();
            let mut next = 0u64;
            let mut w = std::time::Instant::now();
            for (i, x) in sink_rx {
                st.sink_in.fetch_add(w.elapsed().as_nanos() as u64, RLX);
                let busy = std::time::Instant::now();
                pending.insert(i, x);
                while let Some(x) = pending.remove(&next) {
                    next += 1;
                    emit_sink(em, &mut c, x, &wtx, &mut bs)?;
                    let _ = tok_tx.send(());
                }
                st.sink_work.fetch_add(busy.elapsed().as_nanos() as u64, RLX);
                w = std::time::Instant::now();
            }
            drop(wtx);
            drop(btx);
            Ok(c)
        });
        // intake: results in batch order into the memo, cache records; each batch's output is then a
        // pool task (HIGH lane: ahead of mapping, so that batches leave the pipeline and free their token)
        let intake = scope.spawn(move || -> Result<Collected> {
            he_par::global().scope(move |sc| -> Result<Collected> {
                let mut c = Collected::default();
                let mut memo = Memo::default();
                let mut pending: std::collections::BTreeMap<u64, (Job, Vec<Fresh>)> = Default::default();
                let (mut next, mut base) = (0u64, 0u64);
                let mut w = std::time::Instant::now();
                for (job, fresh) in post_rx {
                    st.take_in.fetch_add(w.elapsed().as_nanos() as u64, RLX);
                    let busy = std::time::Instant::now();
                    pending.insert(job.id, (job, fresh));
                    while let Some((job, fresh)) = pending.remove(&next) {
                        next += 1;
                        if job.reset {
                            // the old segments are freed with the last snapshot that holds them
                            memo = Memo::default();
                            c.memo_resets += 1;
                        }
                        ensure!(job.miss.is_empty() || job.first == memo.len, "sequence ids out of order");
                        let mut cblob: Vec<u8> = vec![];
                        let mut outs = Vec::with_capacity(fresh.len());
                        for (f, key) in fresh.into_iter().zip(&job.mkeys) {
                            if f.hit {
                                c.cache_hits += 1;
                            } else {
                                let l = &f.out.label;
                                let k = l.split('.').next().unwrap_or("").to_string() + if l.ends_with("partial") { ".partial" } else { "" };
                                let e = c.cpu.entry(k).or_insert((0u64, 0u64));
                                e.0 += 1;
                                e.1 += f.ns;
                            }
                            // only exact-tier results go to the cache
                            if o.cache.is_some() && !f.hit && key.len() <= 255 && f.out.enc[0] & 16 == 0 {
                                let v = &f.out.enc;
                                cblob.push(key.len() as u8);
                                cblob.extend_from_slice(key);
                                cblob.extend_from_slice(&(v.len() as u16).to_le_bytes());
                                cblob.extend_from_slice(v);
                                c.cache_new += 1;
                            }
                            out_bytes.fetch_add(f.out.bytes(), RLX);
                            out_n.fetch_add(1, RLX);
                            c.memo_len += 1;
                            outs.push(f.out);
                        }
                        memo.push(outs);
                        if let Some(w) = cache_w.as_mut() {
                            w.write_all(&cblob)?;
                        }
                        c.memo_hits += job.looked - job.miss.len() as u64;
                        let (snap, b0, i, sink_tx) = (memo.clone(), base, job.id, sink_tx.clone());
                        base += job.pairs.len() as u64;
                        sc.spawn_in(he_par::HIGH, "emit", move |_| {
                            let t = std::time::Instant::now();
                            let x = emit_task(em, job, snap, b0, write_bam);
                            st.emit.fetch_add(t.elapsed().as_nanos() as u64, RLX);
                            let _ = sink_tx.send((i, x));
                        });
                    }
                    st.take_work.fetch_add(busy.elapsed().as_nanos() as u64, RLX);
                    w = std::time::Instant::now();
                }
                drop(sink_tx);
                if let Some(mut w) = cache_w {
                    w.flush()?;
                }
                // freeing tens of millions of entries takes seconds; the process ends soon after
                std::mem::forget(memo);
                Ok(c)
            })
        });
        // pairing stage: batches from the source, trimmed, with the keys of their mates (reads::Prep, on its own
        // threads), ahead of the prepare stage so that it never holds up the dictionary
        let (pair_tx, pair_rx) = std::sync::mpsc::sync_channel::<Paired>(2);
        let prep = &mut prep;
        let pairer = scope.spawn(move || -> Result<()> {
            let mut w = std::time::Instant::now();
            let mut seen = 0;
            for b in src {
                let mut pairs = b?;
                seen += pairs.len() as u64;
                st.pair_in.fetch_add(w.elapsed().as_nanos() as u64, RLX);
                let tt = std::time::Instant::now();
                if let Some(s) = &o.solo {
                    crate::reads::take_solo(s, &mut pairs);
                }
                let keys = prep.batch(&mut pairs).passed(&mut pairs);
                st.p_trim.fetch_add(tt.elapsed().as_nanos() as u64, RLX);
                if pair_tx.send(Paired { seen, pairs, keys }).is_err() {
                    break;
                }
                w = std::time::Instant::now();
            }
            Ok(())
        });
        // prepare stage
        let mut dict: he_hash::ShardInterner<Box<[u8]>> = Default::default();
        let mut dict_bytes = 0u64;
        let mut id: u64 = 0;
        let res = (|| -> Result<()> {
            let mut w = std::time::Instant::now();
            for Paired { seen, pairs, keys } in pair_rx.iter() {
                st.prep_in.fetch_add(w.elapsed().as_nanos() as u64, RLX);
                let busy = std::time::Instant::now();
                let td = std::time::Instant::now();
                // memo over its budget: start again (results are recomputed when seen again)
                let mut reset = false;
                if let Some(cap) = o.memo_mem {
                    let n = out_n.load(RLX);
                    let avg = out_bytes.load(RLX).checked_div(n).unwrap_or(256);
                    if dict_bytes + dict.len() as u64 * avg > cap as u64 {
                        dict.clear();
                        dict_bytes = 0;
                        reset = true;
                    }
                }
                // one dictionary pass over the mates: a sequence seen before (in any pair) reuses its id,
                // a new one gets the next id and is mapped (once per sample, or memo period)
                let first = dict.len() as u32;
                let single = !o.paired();
                let keys: Vec<Option<&[u8]>> = (0..pairs.len()).flat_map(|i| [Some(keys.get(2 * i)), (!single).then(|| keys.get(2 * i + 1))]).collect();
                let b = dict.intern(&keys);
                let looked = keys.iter().filter(|k| k.is_some()).count() as u64;
                let ids: Vec<[u32; 2]> = b.ids.chunks_exact(2).map(|c| [c[0], if single { c[0] } else { c[1] }]).collect();
                let miss: Vec<(u32, u8)> = b.new.iter().map(|&p| (p >> 1, (p & 1) as u8)).collect();
                let mkeys: Vec<Box<[u8]>> = b.new.iter().map(|&p| Box::from(keys[p as usize].unwrap())).collect();
                dict_bytes += mkeys.iter().map(|k| k.len() as u64 + 48).sum::<u64>();
                st.p_dict.fetch_add(td.elapsed().as_nanos() as u64, RLX);
                st.prep_work.fetch_add(busy.elapsed().as_nanos() as u64, RLX);
                let ws = std::time::Instant::now();
                map_tx.send(Job { id, seen, pairs, ids, miss, mkeys, first, looked, reset }).map_err(|_| anyhow::anyhow!("mapper stopped"))?;
                st.prep_out.fetch_add(ws.elapsed().as_nanos() as u64, RLX);
                id += 1;
                w = std::time::Instant::now();
            }
            Ok(())
        })();
        std::mem::forget(dict);
        drop(map_tx);
        drop(pair_rx);
        let pr = pairer.join().map_err(|_| anyhow::anyhow!("pairing stage panicked"))?;
        mapper.join().map_err(|_| anyhow::anyhow!("mapper panicked"))?;
        let ci = intake.join().map_err(|_| anyhow::anyhow!("intake panicked"))??;
        let mut c = sink.join().map_err(|_| anyhow::anyhow!("sink panicked"))??;
        (c.cpu, c.memo_hits, c.cache_hits, c.cache_new, c.memo_len, c.memo_resets) = (ci.cpu, ci.memo_hits, ci.cache_hits, ci.cache_new, ci.memo_len, ci.memo_resets);
        res?;
        pr?;
        Ok(c)
    })?;
    writer.join().map_err(|_| anyhow::anyhow!("writer thread panicked"))??;
    let c = collected;
    if let Some(h) = bwriter {
        bf = Some(h.join().map_err(|_| anyhow::anyhow!("BAM writer panicked"))??);
    }
    // the scan of the .sjc takes the sorted records; its reference (allele counts) is made now, after the mapping's peak
    let mut feed = match &o.sjc {
        Some(so) => {
            let refs: Vec<(String, u32)> = ix.meta.contigs.iter().map(|c| (c.name.clone(), c.len as u32)).collect();
            let g = (o.snp_index && so.snp.is_some()).then(|| r.allele_ref(so.snp.as_ref().unwrap()));
            Some(hesjc_scan::SjcFeed::new(refs, &sample_name(o.out), so, g)?)
        }
        None => None,
    };
    if let Some(s) = sorter {
        let (level, mut coord) = (o.bam_level, bf.as_mut().filter(|_| o.bam == "coord"));
        if let Some(x) = &o.solo {
            x.settle();
        }
        s.finish(&mut |raw| {
            let raw = match &o.solo {
                Some(x) => x.resolve(raw),
                None => raw,
            };
            if let Some(f) = coord.as_mut() {
                f.write_all(&crate::bam::compress(&raw, level))?;
            }
            feed.as_mut().map_or(Ok(()), |fd| fd.push(raw))
        })?;
    }
    if let Some(mut f) = bf {
        f.write_all(&crate::bam::EOF)?;
        f.flush()?;
    }
    if count {
        crate::count::write(an, &c.q, o.out)?;
    }
    write_summary(&c, t1, o)?;
    let trim = prep.report(&o.out.with_extension(""))?;
    if let Some(l) = &trim {
        eprintln!("[align] trim: {l}");
    }
    if let Some(fd) = feed {
        let t = std::time::Instant::now();
        let s = fd.finish(input_fp(&ix, o)?, align_meta(o, c.idx, trim.as_deref()))?;
        let p = o.out.with_extension(if o.solo.is_some() { "ssjc" } else { "sjc" });
        s.write_safe(&p)?;
        eprintln!("[align] {} in {:.1}s after the sort", p.display(), t.elapsed().as_secs_f64());
    }
    if let Some(x) = &o.solo {
        eprintln!("[align] cells: {}", x.report(o.out)?);
    }
    write_me(&ix, an, c.agg, o)?;
    st.report();
    let (wn, wb) = r.wmemo.size();
    eprintln!("[align] window memo: {wn} 32-mers, {:.1} MB", wb as f64 / 1e6);
    eprintln!("[align] done {} {} in {:.1}s", c.idx, if o.paired() { "pairs" } else { "reads" }, t1.elapsed().as_secs_f64());
    ensure!(
        c.viol == 0,
        "self-check: {} alignments disagree with the genome beyond their explanation (outputs written; this is a bug)",
        c.viol
    );
    // unmapping tens of GB of index and annotation tables is left to process exit
    std::mem::forget(an_owned);
    std::mem::forget(mo_owned);
    if let Some(d) = he_gpu::device().filter(|_| gtabs.is_some()) {
        eprintln!("[align] seeding shared with {d}");
    }
    drop(gtabs);
    std::mem::forget(r);
    std::mem::forget(ix);
    Ok(())
}

/// the sample of a run: the file name of its output prefix
fn sample_name(out: &Path) -> String {
    out.file_name().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "sample".into())
}

/// What a run's `.sjc` stands for, where a scan keeps its BAM's fingerprint: the reads (size, first and last MB of every input
/// file), the index, annotation and mapping options (`fingerprint`), and the options that change the records but not the cache.
fn input_fp(ix: &Index, o: &RunOpts) -> Result<u64> {
    use hesjc_util::util::cache::Fp;
    let f = Fp::new("align").u64(fingerprint(ix, o)?).u64(o.max_multi as u64).u64(o.unpaired as u64).u64(o.trim as u64).u64(o.filter as u64);
    let f = f.u64(o.max_pairs.unwrap_or(u64::MAX)).str(o.tags);
    Ok(o.input.files().iter().fold(f, |f, p| f.file_content(p)).0)
}

/// `align:` of the `.sjc` metadata: the inputs, index and command line, as a scan keeps the BAM's header
fn align_meta(o: &RunOpts, n: u64, trim: Option<&str>) -> String {
    use he_yml::{Mapping, Value};
    let s = |x: &str| Value::String(x.into());
    let name = |p: &Path| p.file_name().map_or_else(|| p.display().to_string(), |x| x.to_string_lossy().into_owned());
    let mut m = Mapping::new();
    m.insert(s("program"), s(concat!("hesjc align ", env!("CARGO_PKG_VERSION"))));
    m.insert(s("input"), Value::Sequence(o.input.files().iter().map(|p| s(&name(p))).collect()));
    m.insert(s("index"), s(&name(o.index)));
    m.insert(s(if o.paired() { "pairs" } else { "reads" }), Value::Number(n.into()));
    if let Some(t) = trim {
        m.insert(s("trim"), s(t));
    }
    m.insert(s("command"), s(&o.cmdline));
    let mut top = Mapping::new();
    top.insert(s("align"), Value::Mapping(m));
    he_yml::yml::to_string(&Value::Mapping(top)).unwrap_or_default()
}

const RLX: std::sync::atomic::Ordering = std::sync::atomic::Ordering::Relaxed;

/// Where the pipeline waits (ns): a stage that neither waits for its input nor for the next stage
/// is the one the others wait for.
#[derive(Default)]
struct StageTimes {
    /// pairing stage: waiting for the source (reading, pairing); trimming and keys
    pair_in: std::sync::atomic::AtomicU64,
    p_trim: std::sync::atomic::AtomicU64,
    prep_in: std::sync::atomic::AtomicU64,
    prep_work: std::sync::atomic::AtomicU64,
    prep_out: std::sync::atomic::AtomicU64,
    /// mapper waiting for a batch token (given back by the sink)
    tok: std::sync::atomic::AtomicU64,
    take_in: std::sync::atomic::AtomicU64,
    take_work: std::sync::atomic::AtomicU64,
    /// output tasks, summed (several run at once)
    emit: std::sync::atomic::AtomicU64,
    sink_in: std::sync::atomic::AtomicU64,
    sink_work: std::sync::atomic::AtomicU64,
    /// inside prepare: the sample-wide dictionary
    p_dict: std::sync::atomic::AtomicU64,
}

impl StageTimes {
    fn report(&self) {
        let s = |x: &std::sync::atomic::AtomicU64| x.load(RLX) as f64 / 1e9;
        eprintln!(
            "[align] stages (s): pairing wait-reads {:.1} trim+keys {:.1} | prepare wait {:.1} work {:.1} wait-mapper {:.1} | mapper wait-token {:.1} | intake wait {:.1} work {:.1} | output tasks {:.1} (summed) | sink wait {:.1} work {:.1} | prepare: dict {:.1}",
            s(&self.pair_in),
            s(&self.p_trim),
            s(&self.prep_in),
            s(&self.prep_work),
            s(&self.prep_out),
            s(&self.tok),
            s(&self.take_in),
            s(&self.take_work),
            s(&self.emit),
            s(&self.sink_in),
            s(&self.sink_work),
            s(&self.p_dict)
        );
    }
}

/// PREFIX.summary.tsv
fn write_summary(c: &Collected, t1: std::time::Instant, o: &RunOpts) -> Result<()> {
    let idx = c.idx;
    let mut s = std::io::BufWriter::new(std::fs::File::create(o.out.with_extension("summary.tsv"))?);
    writeln!(
        s,
        "# pairs={idx} layout={} seconds={:.1} distinct_sequences={} memo_hits={} memo_resets={} cache_hits={} cache_new={} check_violations={}",
        if o.paired() { "PE" } else { "SE" },
        t1.elapsed().as_secs_f64(),
        c.memo_len,
        c.memo_hits,
        c.memo_resets,
        c.cache_hits,
        c.cache_new,
        c.viol
    )?;
    for (k, v) in &c.counts {
        writeln!(s, "mate\t{k}\t{v}\t{:.4}", *v as f64 / idx as f64)?;
    }
    let tot_ns: u64 = c.cpu.values().map(|x| x.1).sum::<u64>().max(1);
    let (ts, te) = (T_SEED.load(std::sync::atomic::Ordering::Relaxed), T_ENUM.load(std::sync::atomic::Ordering::Relaxed));
    let other = tot_ns.saturating_sub(ts + te);
    writeln!(s, "phase\tseed+extend\t{:.1}s\t{:.3}", ts as f64 / 1e9, ts as f64 / tot_ns as f64)?;
    writeln!(s, "phase\tenumerate\t{:.1}s\t{:.3}", te as f64 / 1e9, te as f64 / tot_ns as f64)?;
    writeln!(s, "phase\tother\t{:.1}s\t{:.3}", other as f64 / 1e9, other as f64 / tot_ns as f64)?;
    let mut cv: Vec<_> = c.cpu.iter().collect();
    cv.sort_by_key(|x| std::cmp::Reverse(x.1.1));
    for (k, (n, ns)) in cv {
        writeln!(s, "cpu\t{k}\t{n} seqs\t{:.1}s\t{:.3}\t{:.1}us/seq", *ns as f64 / 1e9, *ns as f64 / tot_ns as f64, *ns as f64 / 1e3 / *n as f64)?;
    }
    for (k, v) in &c.pair_counts {
        writeln!(s, "pair\t{k}\t{v}\t{:.4}", *v as f64 / idx as f64)?;
    }
    s.flush()?;
    Ok(())
}

/// PREFIX.me.tsv: microexon loci, most supported first
fn write_me(ix: &Index, an: &Annot, agg: HashMap<(u32, u16), MeAgg>, o: &RunOpts) -> Result<()> {
    let mut mw = std::io::BufWriter::new(std::fs::File::create(o.out.with_extension("me.tsv"))?);
    writeln!(
        mw,
        "gene\tgene_id\tstrand\tlocus\tlen\tlen_mod3\tmates\tmates_a12\tmates_a8_11\tmates_lt8\tstarts\tstarts_a12\tup_exon_end\tdown_exon_start\tflank_mates\tme_chance"
    )?;
    let mut rows: Vec<_> = agg.into_iter().collect();
    rows.sort_by_key(|(k, a)| (std::cmp::Reverse(a.starts12.len()), std::cmp::Reverse(a.mates), k.0, k.1));
    for ((g, len), a) in rows {
        let (ci, p) = ix.locate(g as u64);
        let cn = &ix.meta.contigs[ci].name;
        let (gn, gid, st) = match a.gene {
            Some(gi) => {
                let ge = &an.genes[gi as usize];
                (ge.name.as_str(), ge.id.as_str(), if ge.plus { "+" } else { "-" })
            }
            None => (".", ".", "."),
        };
        let ((up, down), fm) = a.flanks.iter().max_by_key(|x| (*x.1, std::cmp::Reverse(*x.0))).map(|(k, v)| (*k, *v)).unwrap();
        let loc = |x: u32| ix.locate(x as u64).1;
        writeln!(
            mw,
            "{gn}\t{gid}\t{st}\t{cn}:{}-{}\t{len}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{fm}\t{:.2e}",
            p + 1,
            p + len as u64,
            len % 3,
            a.mates,
            a.bins[0],
            a.bins[1],
            a.bins[2],
            a.starts.len(),
            a.starts12.len(),
            loc(up),
            loc(down) + 1,
            crate::search::me_chance(len as usize, down - up)
        )?;
    }
    mw.flush()?;
    Ok(())
}
