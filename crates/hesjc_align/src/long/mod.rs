//! Long cDNA reads to `.lsjc` (and BAM): `hesjc align --long`.
//!
//! source -> inserts (`ltrim`: primers and tails cut, in the transcript's sense) -> anchors and chains (`chain`) -> every good
//! chain aligned base by base (`fill`) -> the best one -> new introns judged by all their reads (`found`) -> the inserts that touch
//! an accepted one aligned again, with it known -> records -> the sort -> the scan of the `.lsjc`, the BAM.
//! One read cannot tell a new intron from a chance hit, many can: the first pass finds them, the second gives them their reads. The input
//! is read twice; of the first pass the alignments stay in memory (~150 bytes an insert).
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

pub struct LongOpts<'a> {
    pub index: &'a Path,
    pub annot: &'a Path,
    pub input: crate::reads::Input<'a>,
    pub out: &'a Path,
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
    let rival: Vec<i32> = it
        .filter(|a| a.rc != best.rc || a.g >= best.end || best.g >= a.end)
        .filter(|a| {
            let (x, y) = span(a);
            2 * (e.min(y).saturating_sub(s.max(x))) >= y - x
        })
        .map(|a| worth(&best) - worth(&a))
        .collect();
    let near = rival.iter().filter(|&&d| d <= TIE).count();
    // places left out unseen are as good as any
    let near = near + more as usize;
    let q = if more { Some(&0) } else { rival.iter().min() }.map_or(60, |&d| if d <= TIE { 0 } else { d.min(60) as u8 });
    Some(Hit {
        g: best.g,
        end: best.end,
        score: best.score,
        clip: best.clip.map(|x| x as u32),
        near: near as u32 + 1,
        mapq: q,
        rc: best.rc,
        strand: best.strand,
        ops: best.ops.iter().map(|&(op, n)| n << 4 | op).collect(),
    })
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

/// First pass: the places of the inserts of some reads, and their introns.
fn find(cx: &Cx, reads: &[crate::reads::Pair], trim: bool) -> (Vec<Option<Hit>>, found::Seen) {
    let (mut w, mut codes, mut seen, mut v) = (Work::default(), vec![], found::Seen::default(), vec![]);
    for x in reads.iter().flat_map(|p| cut(p, trim)) {
        let q = strands(&x);
        let h = place(cx, [&q[0], &q[1]], x.ori != b'?', &mut codes, &mut w);
        if let Some(h) = &h {
            found::see(cx.r, cx.an, &q[h.rc as usize], h, &mut seen);
        }
        v.push(h);
    }
    (v, seen)
}

struct Out {
    buf: Vec<u8>,
    keys: Vec<(u64, u32)>,
    t: Tally,
    trim: crate::ltrim::Stats,
}

/// Second pass: the records of some reads, `hits` being the places of their inserts; those `again` says are looked for again.
fn records(cx: &Cx, reads: &[crate::reads::Pair], trim: bool, hits: Vec<Option<Hit>>, again: impl Fn(&Hit) -> bool) -> Out {
    let mut o = Out { buf: Vec::with_capacity(reads.len() * 900), keys: vec![], t: Tally::default(), trim: Default::default() };
    let (mut w, mut codes, mut cigar, mut tags) = (Work::default(), vec![], vec![], vec![]);
    let mut hits = hits.into_iter();
    for p in reads {
        let v = cut(p, trim);
        o.trim.add(p.1.len(), &v);
        for (k, x) in v.iter().enumerate() {
            o.t.inserts += 1;
            o.t.bases[0] += x.seq.len() as u64;
            let q = strands(x);
            let Some(mut a) = hits.next().expect("the input gave fewer reads the first time") else { continue };
            if again(&a) {
                o.t.again += 1;
                let Some(b) = place(cx, [&q[0], &q[1]], x.ori != b'?', &mut codes, &mut w) else { continue };
                a = b;
            }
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
    ensure!(!o.input.paired(), "long reads are single reads");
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
    let (mut hits, mut seen) = (vec![], found::Seen::default());
    for b in crate::reads::source(&o.input, o.max_reads)? {
        let parts: Vec<_> = b?.par_chunks(CHUNK).map(|c| find(&cx, c, o.trim)).collect();
        for (h, s) in parts {
            hits.push(h);
            found::merge(&mut seen, s);
        }
        eprintln!("[align long] pass 1, {:.1}s", t1.elapsed().as_secs_f64());
    }
    let new = found::accept(&r, &an, &seen);
    drop(cx);
    an.add(&r, &new);
    let cx = Cx::new(&r, &an, Some(found::strong(&an, &seen)));
    let mut sites: Vec<u32> = new.iter().flat_map(|x| [x.0, x.1]).collect();
    sites.sort_unstable();
    eprintln!("[align long] {} introns seen, {} new ones accepted, {:.1}s", seen.len(), new.len(), t1.elapsed().as_secs_f64());
    // an insert whose alignment, or what it left off, comes near a new site, or that has a new intron
    // not accepted, which the first pass took cheaply
    let again = |h: &Hit| {
        let i = sites.partition_point(|&p| p + 10 + h.clip[0] < h.g);
        sites.get(i).is_some_and(|&p| p <= h.end + h.clip[1] + 10) || {
            let mut g = h.g;
            h.ops.iter().any(|&c| {
                let (op, e) = (c & 15, g);
                g += if op == OP_I { 0 } else { c >> 4 };
                op == OP_N && !cx.an.is_known(e, g)
            })
        }
    };
    let mut sorter = crate::sorter::Sorter::new(o.sort_mem, o.out);
    let (mut t, mut trim) = (Tally::default(), crate::ltrim::Stats::default());
    let mut hits = hits.into_iter();
    for b in crate::reads::source(&o.input, o.max_reads)? {
        let b = b?;
        let h: Vec<_> = hits.by_ref().take(b.len().div_ceil(CHUNK)).collect();
        ensure!(h.len() == b.len().div_ceil(CHUNK), "the input gave fewer reads the first time");
        let parts: Vec<Out> = b.par_chunks(CHUNK).zip(h).map(|(c, h)| records(&cx, c, o.trim, h, again)).collect();
        for p in parts {
            t.merge(&p.t);
            trim.merge(&p.trim);
            sorter.push(p.buf, &p.keys)?;
        }
        eprintln!("[align long] {} reads, {:.1}s", trim.reads, t1.elapsed().as_secs_f64());
    }
    let sample = o.out.file_name().map_or_else(|| "sample".into(), |x| x.to_string_lossy().into_owned());
    let file = |e: &str| std::path::PathBuf::from(format!("{}.{e}", o.out.display()));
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
        let fp = o.input.files().iter().fold(fp, |f, p| f.file_content(p)).0;
        let q = |s: &str| s.replace('\'', "''");
        let meta = format!(
            "align:\n  program: 'hesjc align --long {}'\n  command: '{}'\nlong:\n  study: '{}'\n  platform: '{}'\n",
            env!("CARGO_PKG_VERSION"),
            q(&o.cmdline),
            q(o.study),
            q(o.platform)
        );
        f.finish(fp, meta)?.write_safe(&file("lsjc"))?;
    }
    if o.trim {
        trim.write(o.out)?;
        eprintln!("[align long] trim: {}", trim.line());
    }
    let mut rows = t.rows();
    rows.push(("introns_new_accepted", new.len().to_string()));
    std::fs::write(file("summary.csv"), rows.iter().fold(String::from("item,value\n"), |s, (k, v)| s + &format!("{k},{v}\n")))?;
    eprintln!("[align long] {}", rows.iter().map(|(k, v)| format!("{k} {v}")).collect::<Vec<_>>().join(", "));
    eprintln!("[align long] done {} reads in {:.1}s", trim.reads, t1.elapsed().as_secs_f64());
    // unmapping the index is left to process exit
    drop(cx);
    std::mem::forget(an);
    std::mem::forget(r);
    std::mem::forget(ix);
    Ok(())
}
