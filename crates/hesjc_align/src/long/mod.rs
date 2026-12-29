//! Long cDNA reads to `.lsjc` (and BAM): `hesjc align --long`.
//!
//! source -> inserts (`ltrim`: primers and tails cut, in the transcript's sense) -> anchors and chains (`chain`) -> every good
//! chain aligned base by base (`fill`) -> the best one -> new introns judged by all their reads (`found`) -> the inserts that touch
//! an accepted one aligned again, with it known -> records -> the sort -> the scan of the `.lsjc`, the BAM.
//! One read cannot tell a new intron from a chance hit, many can: the first pass finds them, the second gives them their reads. The input
//! is read twice; of the first pass the alignments stay in memory (~150 bytes an insert).
//! Samples that are to be compared go through together: a site with 4 % of the reads in one and 8 % in the other is judged once, by
//! the reads of all, and then holds for each. Judged by sample it would be a difference between them.
//! A read has one record, its best place. Places that score (nearly) as well give it NH > 1 and MAPQ 0.
mod chain;
mod dp;
mod fill;
mod found;

use crate::bam::{self, OP_I, OP_M, OP_N, OP_S};
use crate::genome::Ref;
use crate::loci::Annot;
use crate::{Index, enc};
use anyhow::{Result, ensure};
use fill::{Aln, Cx, Work};
use he_par::prelude::*;
use std::io::Write;
use std::path::Path;

/// a sample: its reads and the prefix of its files
pub struct Sample<'a> {
    pub input: crate::reads::Input<'a>,
    pub out: std::path::PathBuf,
}

pub struct LongOpts<'a> {
    pub index: &'a Path,
    pub annot: &'a Path,
    pub samples: Vec<Sample<'a>>,
    pub max_reads: Option<u64>,
    /// write PREFIX.lsjc, PREFIX.bam
    pub sjc: bool,
    pub bam: bool,
    pub bam_level: he_zip::Level,
    pub sort_mem: usize,
    pub trim: bool,
    pub mmap: bool,
    /// kept in the `.lsjc` as `scan long` does
    pub study: &'a str,
    pub platform: &'a str,
    pub cmdline: String,
}

/// least score of an alignment: 30 bases that match
const SCORE_MIN: i32 = 60;
/// a second place this close is as good (one base that differs is 6)
const TIE: i32 = 5;
/// what a place with an annotated intron has over one without. A processed copy of a gene holds the read as well as the gene
/// does, but is transcribed far less: 1000 to 1 is worth 1.5 bases that differ. A read of the copy tells by more than that.
const PARENT: i32 = 8;
/// chains aligned of any read
const FEW: usize = 8;
/// what the score of a chain says no more of: errors take an anchor or two from any
const NOISE: f32 = 2.5 * crate::K as f32;
/// score per base of a read at its true place, with 6.5 % errors, or a little less
const FAIR: f32 = 1.4;
/// inserts of this length on are counted apart: a short piece is often a repeat's
const LONG: usize = 200;
/// the lengths of PREFIX.length.csv start here
const LENGTHS: [usize; 8] = [0, 75, 100, 150, 200, 300, 500, 1000];

/// reads per task
const CHUNK: usize = 256;

/// Tallies of a run.
#[derive(Clone, Copy, Default)]
struct Tally {
    inserts: u64,
    mapped: u64,
    unique: u64,
    /// aligned twice
    again: u64,
    /// inserts of `LONG` bases on: mapped, unique
    long: [u64; 2],
    spliced: u64,
    /// per orientation of the read (+ - ?): introns, annotated ones
    introns: [[u64; 2]; 3],
    /// bases of the inserts; aligned, matching, inserted, deleted ones
    bases: [u64; 5],
    /// per length (`LENGTHS`): inserts, mapped, unique, spliced ones
    lengths: [[u64; 4]; LENGTHS.len()],
}

impl Tally {
    fn merge(&mut self, o: &Tally) {
        self.inserts += o.inserts;
        self.mapped += o.mapped;
        self.unique += o.unique;
        self.again += o.again;
        (0..2).for_each(|i| self.long[i] += o.long[i]);
        self.spliced += o.spliced;
        (0..6).for_each(|i| self.introns[i / 2][i % 2] += o.introns[i / 2][i % 2]);
        (0..5).for_each(|i| self.bases[i] += o.bases[i]);
        self.lengths.iter_mut().flatten().zip(o.lengths.iter().flatten()).for_each(|(a, b)| *a += b);
    }
    fn length_csv(&self) -> String {
        let rows = LENGTHS.iter().zip(&self.lengths);
        rows.fold(String::from("length_from,inserts,mapped,unique,spliced\n"), |s, (l, x)| s + &format!("{l},{},{},{},{}\n", x[0], x[1], x[2], x[3]))
    }
    fn rows(&self) -> Vec<(&'static str, String)> {
        let pct = |x: u64, n: u64| format!("{:.2}", 100.0 * x as f64 / n.max(1) as f64);
        let i = &self.introns;
        vec![
            ("inserts", self.inserts.to_string()),
            ("mapped_pct", pct(self.mapped, self.inserts)),
            ("unique_pct_of_mapped", pct(self.unique, self.mapped)),
            ("unique_pct_of_mapped_200nt", pct(self.long[1], self.long[0])),
            ("spliced_pct_of_mapped", pct(self.spliced, self.mapped)),
            ("introns", (i[0][0] + i[1][0] + i[2][0]).to_string()),
            ("introns_annotated_pct_sense", pct(i[0][1], i[0][0])),
            ("introns_annotated_pct_reversed", pct(i[1][1], i[1][0])),
            ("introns_annotated_pct_unknown", pct(i[2][1], i[2][0])),
            ("aligned_again_pct", pct(self.again, self.inserts)),
            ("bases_aligned_pct", pct(self.bases[1], self.bases[0])),
            ("mismatch_pct", pct(self.bases[1] - self.bases[2] - self.bases[3], self.bases[1])),
            ("insertion_pct", pct(self.bases[3], self.bases[1])),
            ("deletion_pct", pct(self.bases[4], self.bases[1])),
        ]
    }
}

/// The best place of a read (codes, both strands), and how many places are as good; MAPQ.
fn place(cx: &Cx, q: [&[u8]; 2], sense: bool, codes: &mut Vec<u32>, w: &mut Work) -> Option<Hit> {
    let (chains, more) = chain::chains(cx.r, q, codes);
    let worth = |a: &Aln| a.score + if a.known { PARENT } else { 0 };
    let (mut v, mut top): (Vec<Aln>, [i32; 2]) = (vec![], [i32::MIN / 2; 2]);
    for (k, c) in chains.iter().enumerate() {
        // past the first few only chains about as good, for a rival of a read that has none yet,
        // or for a better place of one whose places are worse than errors make them
        if k >= FEW && (c.score + NOISE < chains[0].score || top[0] - top[1] <= TIE && top[0] as f32 >= FAIR * q[0].len() as f32) {
            break;
        }
        if let Some(a) = cx.align(q[c.rc as usize], c, sense, w).filter(|a| a.score >= SCORE_MIN) {
            let x = worth(&a);
            top = if x > top[0] { [x, top[0]] } else { [top[0], top[1].max(x)] };
            v.push(a);
        }
    }
    // ties: the first in genome order, whatever the order of the chains
    v.sort_by_key(|a| (std::cmp::Reverse(worth(a)), a.g, a.rc));
    let n = q[0].len();
    let span = |a: &Aln| if a.rc { (a.clip[1], n - a.clip[0]) } else { (a.clip[0], n - a.clip[1]) };
    let mut it = v.into_iter();
    let best = it.next()?;
    let (s, e) = span(&best);
    // rivals: the same part of the read elsewhere (another part is another molecule, the same place another path)
    let rival: Vec<(i32, [u32; 2])> = it
        .filter(|a| a.rc != best.rc || a.g >= best.end || best.g >= a.end)
        .filter(|a| {
            let (x, y) = span(a);
            2 * (e.min(y).saturating_sub(s.max(x))) >= y - x
        })
        .map(|a| (worth(&best) - worth(&a), room(a.g, a.end, a.clip.map(|x| x as u32))))
        .collect();
    let near = rival.iter().filter(|x| x.0 <= TIE).count();
    // places left out unseen are as good as any
    let near = near + more as usize;
    let next = rival.iter().min();
    let q = if more { Some(0) } else { next.map(|x| x.0) }.map_or(60, |d| if d <= TIE { 0 } else { d.min(60) as u8 });
    Some(Hit {
        g: best.g,
        end: best.end,
        score: best.score,
        clip: best.clip.map(|x| x as u32),
        near: near as u32 + 1,
        next: next.map(|x| x.1),
        mapq: q,
        rc: best.rc,
        strand: best.strand,
        ops: best.ops.iter().map(|&(op, n)| n << 4 | op).collect(),
    })
}

/// where an alignment lies, with what it left off and a little more: a new intron there may change it
fn room(g: u32, end: u32, clip: [u32; 2]) -> [u32; 2] {
    [g.saturating_sub(clip[0] + 10), end + clip[1] + 10]
}

/// The place of an insert, as kept between the passes.
struct Hit {
    g: u32,
    end: u32,
    score: i32,
    /// bases of the read (as aligned) before and after the alignment
    clip: [u32; 2],
    /// places as good, this one among them
    near: u32,
    /// the best other place, as `room` has it
    next: Option<[u32; 2]>,
    mapq: u8,
    rc: bool,
    strand: Option<u8>,
    /// as in BAM, without the clips
    ops: Box<[u32]>,
}

/// The inserts of a read.
fn cut(p: &crate::reads::Pair, trim: bool) -> Vec<crate::ltrim::Insert> {
    if trim { crate::ltrim::inserts(&p.1, &p.3) } else { vec![crate::ltrim::Insert { seq: p.1.clone(), qual: p.3.clone(), ori: b'?' }] }
}

/// The codes of an insert, both strands. A base not read counts as A: a mismatch at most.
fn strands(x: &crate::ltrim::Insert) -> [Vec<u8>; 2] {
    let s: Vec<u8> = x.seq.iter().map(|&b| enc(b).unwrap_or(0)).collect();
    let r = s.iter().rev().map(|&b| 3 - b).collect();
    [s, r]
}

/// An insert to place: both strands, and whether it is in the transcript's sense.
struct Query {
    q: [Vec<u8>; 2],
    sense: bool,
}

impl Query {
    fn new(x: &crate::ltrim::Insert) -> Self {
        Query { q: strands(x), sense: x.ori != b'?' }
    }
}

/// The places of inserts.
fn places(cx: &Cx, v: &[Query]) -> Vec<Option<Hit>> {
    thread_local!(static WORK: std::cell::RefCell<(Work, Vec<u32>)> = Default::default());
    he_par::map_range(v.len(), |i| WORK.with_borrow_mut(|(w, codes)| place(cx, [&v[i].q[0], &v[i].q[1]], v[i].sense, codes, w)))
}

/// First pass: the places of the inserts of some reads, and their introns.
fn find(cx: &Cx, reads: &[crate::reads::Pair], trim: bool) -> (Vec<Option<Hit>>, found::Seen) {
    let v: Vec<Vec<Query>> = reads.par_chunks(CHUNK).map(|c| c.iter().flat_map(|p| cut(p, trim)).map(|x| Query::new(&x)).collect()).collect();
    let v: Vec<Query> = v.into_iter().flatten().collect();
    let hits = places(cx, &v);
    let parts: Vec<found::Seen> = hits
        .par_chunks(CHUNK)
        .zip(v.par_chunks(CHUNK))
        .map(|(h, v)| {
            let mut seen = found::Seen::default();
            h.iter().zip(v).filter_map(|(h, x)| Some((h.as_ref()?, x))).for_each(|(h, x)| found::see(cx.r, cx.an, &x.q[h.rc as usize], h, &mut seen));
            seen
        })
        .collect();
    let mut seen = found::Seen::default();
    parts.into_iter().for_each(|s| found::merge(&mut seen, s));
    (hits, seen)
}

struct Out {
    buf: Vec<u8>,
    keys: Vec<(u64, u32)>,
    t: Tally,
    trim: crate::ltrim::Stats,
}

/// The records of some reads and their inserts, `hits` being the places of these.
fn records(cx: &Cx, reads: &[crate::reads::Pair], cuts: &[Vec<crate::ltrim::Insert>], hits: &[Option<Hit>]) -> Out {
    let mut o = Out { buf: Vec::with_capacity(reads.len() * 900), keys: vec![], t: Tally::default(), trim: Default::default() };
    let (mut cigar, mut tags) = (vec![], vec![]);
    let mut hits = hits.iter();
    for (p, v) in reads.iter().zip(cuts) {
        o.trim.add(p.1.len(), v);
        for (k, x) in v.iter().enumerate() {
            o.t.inserts += 1;
            o.t.bases[0] += x.seq.len() as u64;
            let len = LENGTHS.partition_point(|&l| l <= x.seq.len()) - 1;
            o.t.lengths[len][0] += 1;
            let q = strands(x);
            let Some(a) = hits.next().expect("a place for every insert") else { continue };
            let (ci, pos) = cx.r.ix.locate(a.g as u64);
            let q = &q[a.rc as usize];
            // the path against the genome: edits and introns
            let ori = b"+-?".iter().position(|&c| c == x.ori).unwrap();
            let (mut i, mut g, mut nm, mut juncs) = (a.clip[0] as usize, a.g, 0u32, 0u32);
            for &c in &a.ops {
                let (op, n) = (c & 15, c >> 4);
                match op {
                    OP_M => {
                        let mm = (0..n).filter(|&t| q[i + t as usize] != cx.r.b(g + t)).count() as u32;
                        nm += mm;
                        o.t.bases[1] += n as u64;
                        o.t.bases[2] += (n - mm) as u64;
                    }
                    OP_N => {
                        juncs += 1;
                        o.t.introns[ori][0] += 1;
                        o.t.introns[ori][1] += cx.an.is_intron(g, g + n) as u64;
                    }
                    _ => {
                        nm += n;
                        o.t.bases[if op == OP_I { 3 } else { 4 }] += n as u64;
                        o.t.bases[1] += if op == OP_I { n as u64 } else { 0 };
                    }
                }
                i += if matches!(op, OP_M | OP_I) { n as usize } else { 0 };
                g += if op == OP_I { 0 } else { n };
            }
            debug_assert!(i + a.clip[1] as usize == q.len() && g == a.end);
            o.t.mapped += 1;
            o.t.unique += (a.near == 1) as u64;
            if x.seq.len() >= LONG {
                o.t.long[0] += 1;
                o.t.long[1] += (a.near == 1) as u64;
            }
            o.t.spliced += (juncs > 0) as u64;
            [true, a.near == 1, juncs > 0].iter().enumerate().for_each(|(i, &x)| o.t.lengths[len][i + 1] += x as u64);
            cigar.clear();
            let clip = |n: u32| (n > 0).then_some(n << 4 | OP_S);
            cigar.extend(clip(a.clip[0]));
            cigar.extend_from_slice(&a.ops);
            cigar.extend(clip(a.clip[1]));
            if cigar.len() > u16::MAX as usize {
                continue;
            }
            tags.clear();
            bam::tag_int(&mut tags, b"NH", a.near as i64);
            bam::tag_int(&mut tags, b"AS", a.score as i64);
            bam::tag_int(&mut tags, b"NM", nm as i64);
            if let Some(s) = a.strand {
                // relative to the read, as minimap2's
                bam::tag_char(&mut tags, b"ts", if (s == 1) == a.rc { b'+' } else { b'-' });
            }
            bam::tag_char(&mut tags, b"or", x.ori);
            let name = if k == 0 { p.0.clone() } else { format!("{}_{}", p.0, k + 1) };
            o.keys.push(((ci as u64) << 32 | (pos + 1), o.buf.len() as u32));
            bam::put(
                &mut o.buf,
                &bam::Rec { name: &name, flag: if a.rc { 16 } else { 0 }, ref_id: ci as i32, pos: pos as i32, mapq: a.mapq, cigar: &cigar, next_ref: -1, next_pos: -1, tlen: 0, seq: &x.seq, qual: &x.qual, rev: a.rc, tags: &tags },
            );
        }
    }
    o
}

pub fn run(o: &LongOpts) -> Result<()> {
    ensure!(o.samples.iter().all(|s| !s.input.paired()), "long reads are single reads");
    ensure!(o.sjc || o.bam, "neither .lsjc nor BAM asked for");
    let t0 = std::time::Instant::now();
    crate::store::set_mmap(o.mmap);
    crate::prepare(o.index)?;
    let ix = Index::open(o.index)?;
    let r = Ref::new(&ix)?;
    let mut an = Annot::load(&r, o.annot)?;
    eprintln!("[align long] loaded in {:.1}s", t0.elapsed().as_secs_f64());
    let t1 = std::time::Instant::now();
    let cx = Cx::new(&r, &an, None);
    let (mut placed, mut seen) = (vec![], found::Seen::default());
    for s in &o.samples {
        let mut hits = vec![];
        for b in crate::reads::source(&s.input, o.max_reads)? {
            let (h, x) = find(&cx, &b?, o.trim);
            hits.push(h);
            found::merge(&mut seen, x);
        }
        eprintln!("[align long] pass 1, {}, {:.1}s", s.out.display(), t1.elapsed().as_secs_f64());
        placed.push(hits);
    }
    let new = found::accept(&r, &an, &seen);
    drop(cx);
    an.add(&r, &new);
    let cx = Cx::new(&r, &an, Some(found::strong(&an, &seen)));
    let mut sites: Vec<u32> = new.iter().flat_map(|x| [x.0, x.1]).collect();
    sites.sort_unstable();
    eprintln!("[align long] {} introns seen, {} new ones accepted, {:.1}s", seen.len(), new.len(), t1.elapsed().as_secs_f64());
    // an insert whose alignment, or what it left off, comes near a new site, or whose next best place does (a read of a gene on its
    // processed copy, as long as the introns were not known), or that has a new intron not accepted, which the first pass took cheaply
    let site = |x: [u32; 2]| sites.get(sites.partition_point(|&p| p < x[0])).is_some_and(|&p| p <= x[1]);
    let again = |h: &Hit| {
        site(room(h.g, h.end, h.clip)) || h.next.is_some_and(site) || {
            let mut g = h.g;
            h.ops.iter().any(|&c| {
                let (op, e) = (c & 15, g);
                g += if op == OP_I { 0 } else { c >> 4 };
                op == OP_N && !cx.an.is_known(e, g)
            })
        }
    };
    for (s, hits) in o.samples.iter().zip(placed) {
        write(o, &ix, &cx, s, hits, again, new.len())?;
        eprintln!("[align long] {} done, {:.1}s", s.out.display(), t1.elapsed().as_secs_f64());
    }
    // unmapping the index is left to process exit
    drop(cx);
    std::mem::forget(an);
    std::mem::forget(r);
    std::mem::forget(ix);
    Ok(())
}

/// Second pass of a sample, `hits` being the places its batches had in the first, those `again` says looked for again: its files.
fn write(o: &LongOpts, ix: &Index, cx: &Cx, s: &Sample, hits: Vec<Vec<Option<Hit>>>, again: impl Fn(&Hit) -> bool + Copy + Sync, new: usize) -> Result<()> {
    let mut sorter = crate::sorter::Sorter::new(o.sort_mem, &s.out);
    let (mut t, mut trim) = (Tally::default(), crate::ltrim::Stats::default());
    let mut hits = hits.into_iter();
    for b in crate::reads::source(&s.input, o.max_reads)? {
        let b = b?;
        let cuts: Vec<Vec<crate::ltrim::Insert>> = b.par_chunks(CHUNK).map(|c| c.iter().map(|p| cut(p, o.trim)).collect::<Vec<_>>()).collect::<Vec<_>>().into_iter().flatten().collect();
        let mut h = hits.next().unwrap_or_default();
        ensure!(h.len() == cuts.iter().map(Vec::len).sum::<usize>(), "the input gave other reads the first time");
        let redo: Vec<(usize, &crate::ltrim::Insert)> = h.iter().zip(cuts.iter().flatten()).enumerate().filter(|(_, (h, _))| h.as_ref().is_some_and(again)).map(|(i, (_, x))| (i, x)).collect();
        let v: Vec<Query> = he_par::map_range(redo.len(), |i| Query::new(redo[i].1));
        t.again += v.len() as u64;
        for ((i, _), x) in redo.into_iter().zip(places(cx, &v)) {
            h[i] = x;
        }
        // the first insert of every chunk of reads
        let at: Vec<usize> = cuts.chunks(CHUNK).scan(0, |n, c| Some(std::mem::replace(n, *n + c.iter().map(Vec::len).sum::<usize>()))).collect();
        let parts: Vec<Out> = b.par_chunks(CHUNK).zip(cuts.par_chunks(CHUNK)).zip(at).map(|((c, x), i)| records(cx, c, x, &h[i..])).collect();
        for p in parts {
            t.merge(&p.t);
            trim.merge(&p.trim);
            sorter.push(p.buf, &p.keys)?;
        }
    }
    let sample = s.out.file_name().map_or_else(|| "sample".into(), |x| x.to_string_lossy().into_owned());
    let file = |e: &str| std::path::PathBuf::from(format!("{}.{e}", s.out.display()));
    let contigs: Vec<(String, u64)> = ix.meta.contigs.iter().map(|c| (c.name.clone(), c.len)).collect();
    let mut bf = None;
    if o.bam {
        let mut f = std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(file("bam"))?);
        f.write_all(&bam::compress(&bam::header(&contigs, true, &o.cmdline), o.bam_level))?;
        bf = Some(f);
    }
    let refs = contigs.iter().map(|c| (c.0.clone(), c.1 as u32)).collect();
    let mut feed = o.sjc.then(|| hesjc_scan::SjcFeed::new(refs, &sample, &hesjc_scan::ScanOpts { long: true, ..Default::default() }, None)).transpose()?;
    sorter.finish(&mut |raw| {
        if let Some(f) = bf.as_mut() {
            f.write_all(&bam::compress(&raw, o.bam_level))?;
        }
        feed.as_mut().map_or(Ok(()), |f| f.push(raw))
    })?;
    if let Some(mut f) = bf {
        f.write_all(&bam::EOF)?;
        f.flush()?;
    }
    if let Some(f) = feed {
        use hesjc_util::util::cache::Fp;
        let fp = Fp::new("align long").file_content(&o.annot.join("introns.tsv")).u64(ix.meta.genome_len).u64(o.trim as u64).u64(o.max_reads.unwrap_or(u64::MAX));
        // all samples have a say in what is an intron; its own reads first
        let all = o.samples.iter().filter(|_| o.samples.len() > 1);
        let fp = std::iter::once(s).chain(all).flat_map(|s| s.input.files()).fold(fp, |f, p| f.file_content(p)).0;
        let q = |s: &str| s.replace('\'', "''");
        let with: Vec<String> = o.samples.iter().map(|s| s.out.file_name().map_or_else(String::new, |x| x.to_string_lossy().into_owned())).collect();
        let meta = format!(
            "align:\n  program: 'hesjc align --long {}'\n  command: '{}'\nlong:\n  study: '{}'\n  platform: '{}'\n  introns_judged_with: '{}'\n",
            env!("CARGO_PKG_VERSION"),
            q(&o.cmdline),
            q(o.study),
            q(o.platform),
            q(&with.join(" "))
        );
        f.finish(fp, meta)?.write_safe(&file("lsjc"))?;
    }
    if o.trim {
        trim.write(&s.out)?;
        eprintln!("[align long] trim: {}", trim.line());
    }
    let mut rows = t.rows();
    rows.push(("introns_new_accepted", new.to_string()));
    std::fs::write(file("summary.csv"), rows.iter().fold(String::from("item,value\n"), |s, (k, v)| s + &format!("{k},{v}\n")))?;
    std::fs::write(file("length.csv"), t.length_csv())?;
    eprintln!("[align long] {}", rows.iter().map(|(k, v)| format!("{k} {v}")).collect::<Vec<_>>().join(", "));
    Ok(())
}
