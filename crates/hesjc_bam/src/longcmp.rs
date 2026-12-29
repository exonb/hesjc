//! Two BAM files of the same long reads (two aligners, two versions of one) compared read by read: where each has the read's
//! primary record, its introns, and which of the two alignments is better under one scoring: match 2, mismatch -4, a gap of k bases
//! -4 - 2k, an intron nothing (a tie within 5). Mismatches come from NM.
use crate::cmp::{mate_key, run};
use crate::record::Record;
use crate::{Work, header};
use anyhow::{Context, Result};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::Path;
use std::sync::{Arc, Mutex};

/// the primary record of a read
struct Al {
    ref_id: i32,
    pos: i32,
    end: i32,
    rev: bool,
    unique: bool,
    score: i32,
    introns: Box<[(i32, i32)]>,
    name: Box<[u8]>,
}

struct Primary {
    all: Mutex<HashMap<u64, Al>>,
}

fn al(r: &Record) -> Al {
    let (mut p, mut m, mut gaps, mut gap_cost, mut introns) = (r.pos(), 0i64, 0i64, 0i64, vec![]);
    for (op, n) in r.cigar() {
        let k = n as i64;
        match op {
            0 | 7 | 8 => m += k,
            1 | 2 => {
                gaps += k;
                gap_cost += 4 + 2 * k;
            }
            3 => introns.push((p, p + n as i32)),
            _ => {}
        }
        if matches!(op, 0 | 2 | 3 | 7 | 8) {
            p += n as i32;
        }
    }
    let mm = (r.aux_int(*b"NM").unwrap_or(gaps) - gaps).max(0);
    let unique = r.aux_int(*b"NH").map_or(r.mapq() > 0, |n| n == 1);
    let score = (2 * (m - mm) - 4 * mm - gap_cost) as i32;
    Al { ref_id: r.ref_id(), pos: r.pos(), end: p, rev: r.flag() & 16 != 0, unique, score, introns: introns.into(), name: r.name().into() }
}

impl Work for Primary {
    type Run = Vec<(u64, Al)>;
    type Out = Vec<(u64, Al)>;
    fn begin(&self) -> Self::Run {
        Vec::new()
    }
    fn record(&self, run: &mut Self::Run, r: Record<'_>) {
        if r.ref_id() >= 0 && r.flag() & 0x904 == 0 {
            run.push((mate_key(r.name(), 0), al(&r)));
        }
    }
    fn finish(&self, run: Self::Run) -> Self::Out {
        run
    }
    fn commit(&self, out: Self::Out, _seq: u64) {
        self.all.lock().unwrap().extend(out);
    }
    fn fail(&self, e: anyhow::Error) {
        eprintln!("longcmp: {e:#}");
    }
}

fn primaries(bam: &Path) -> Result<HashMap<u64, Al>> {
    let w = Arc::new(Primary { all: Default::default() });
    run(bam, w.clone())?;
    let v = std::mem::take(&mut *w.all.lock().unwrap());
    Ok(v)
}

#[derive(Default, Clone, Copy)]
struct Tally {
    reads: u64,
    score: [i64; 2],
    introns: [u64; 2],
    known: [u64; 2],
}

/// Compare the reads of A and B. `introns`: the annotated ones (tab-separated: gene, chromosome, start, end). `out.summary.csv`: per
/// place (same: overlapping, on either strand, as one of the files may hold turned reads; other; a_only; b_only), introns (same chain, none, a_more, b_more: the one chain holds the other,
/// differ), uniqueness and the better score: reads, mean scores, introns and annotated ones of either. `out.sample.csv`: reads of
/// every class but the plain agreement, spread over the file.
pub fn longcmp(a: &Path, b: &Path, introns: Option<&Path>, out: &Path) -> Result<()> {
    const SAMPLE: u64 = 40;
    let refs: Vec<String> = header(a)?.refs.into_iter().map(|r| r.0).collect();
    let rb: Vec<String> = header(b)?.refs.into_iter().map(|r| r.0).collect();
    let bare = |s: &str| s.trim_start_matches("chr").to_string();
    let id: HashMap<String, i32> = refs.iter().enumerate().map(|(i, n)| (bare(n), i as i32)).collect();
    let mut known: HashSet<(i32, i32, i32)> = HashSet::new();
    if let Some(p) = introns {
        for l in std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(f.len() >= 4, "{}: gene, chromosome, start, end", p.display());
            if let Some(&r) = id.get(&bare(f[1])) {
                known.insert((r, f[2].parse()?, f[3].parse()?));
            }
        }
    }
    let ka = primaries(a)?;
    let mut kb = primaries(b)?;
    let to_a: Vec<i32> = rb.iter().map(|n| id.get(&bare(n)).copied().unwrap_or(-1)).collect();
    kb.values_mut().for_each(|x| x.ref_id = to_a[x.ref_id as usize]);
    let ann = |x: &Al| x.introns.iter().filter(|i| known.contains(&(x.ref_id, i.0, i.1))).count() as u64;
    let holds = |x: &Al, y: &Al| y.introns.iter().all(|i| x.introns.contains(i));
    let class = |x: Option<&Al>, y: Option<&Al>| -> [&'static str; 4] {
        let (Some(p), Some(q)) = (x, y) else {
            let one = x.or(y).unwrap();
            return [if x.is_some() { "a_only" } else { "b_only" }, if one.introns.is_empty() { "none" } else { "spliced" }, if one.unique { "unique" } else { "multi" }, "."];
        };
        let same = p.ref_id == q.ref_id && p.pos < q.end && q.pos < p.end;
        let j = match (p.introns.is_empty() && q.introns.is_empty(), holds(p, q), holds(q, p)) {
            (true, ..) => "none",
            (_, true, true) => "same",
            (_, true, _) => "a_more",
            (_, _, true) => "b_more",
            _ => "differ",
        };
        let u = match (p.unique, q.unique) {
            (true, true) => "unique",
            (true, _) => "a_unique",
            (_, true) => "b_unique",
            _ => "multi",
        };
        [if same { "same" } else { "other" }, j, u, if (p.score - q.score).abs() <= 5 { "tie" } else if p.score > q.score { "a" } else { "b" }]
    };
    let mut t: HashMap<[&str; 4], Tally> = HashMap::new();
    let mut keys: Vec<u64> = ka.keys().chain(kb.keys().filter(|k| !ka.contains_key(k))).copied().collect();
    // hash order is as good as random, and the same every time
    keys.sort_unstable();
    let mut s = std::io::BufWriter::new(std::fs::File::create(format!("{}.sample.csv", out.display()))?);
    writeln!(s, "place,introns,unique,better,name,a,a_score,a_introns,b,b_score,b_introns")?;
    for k in keys {
        let (x, y) = (ka.get(&k), kb.get(&k));
        let c = class(x, y);
        let e = t.entry(c).or_default();
        e.reads += 1;
        for (i, z) in [x, y].into_iter().enumerate() {
            if let Some(z) = z {
                e.score[i] += z.score as i64;
                e.introns[i] += z.introns.len() as u64;
                e.known[i] += ann(z);
            }
        }
        if e.reads <= SAMPLE && !(c[0] == "same" && matches!(c[1], "same" | "none")) {
            let show = |z: Option<&Al>| {
                z.map_or(",,".into(), |z| {
                    let j: Vec<String> = z.introns.iter().map(|i| format!("{}-{}{}", i.0, i.1, if known.contains(&(z.ref_id, i.0, i.1)) { "*" } else { "" })).collect();
                    format!("{}:{}-{}{},{},{}", refs[z.ref_id.max(0) as usize], z.pos + 1, z.end, if z.rev { '-' } else { '+' }, z.score, j.join(";"))
                })
            };
            writeln!(s, "{},{},{},{}", c.join(","), String::from_utf8_lossy(&x.or(y).unwrap().name), show(x), show(y))?;
        }
    }
    s.flush()?;
    let mut v: Vec<_> = t.into_iter().collect();
    v.sort_by_key(|x| std::cmp::Reverse(x.1.reads));
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{}.summary.csv", out.display()))?);
    writeln!(w, "place,introns,unique,better,reads,a_score,b_score,a_introns,a_annotated,b_introns,b_annotated")?;
    for (c, e) in v {
        let m = |x: i64| x as f64 / e.reads as f64;
        writeln!(w, "{},{},{:.1},{:.1},{},{},{},{}", c.join(","), e.reads, m(e.score[0]), m(e.score[1]), e.introns[0], e.known[0], e.introns[1], e.known[1])?;
    }
    w.flush()?;
    eprintln!("[longcmp] primary records: A {}, B {}", ka.len(), kb.len());
    Ok(())
}
