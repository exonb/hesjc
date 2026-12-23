//! `coverage` and `depth`: the changes of the depth from the read patterns, swept once per reference and sample (`feat::cov::runs_in`).
use super::near;
use super::types::{Area, Chrom, Cover, Rule};
use crate::feat::cov::runs_in;
use crate::indexer::sjc::Sjc;
use crate::query::{bare, Places};
use crate::sql::types::Sample;
use anyhow::Result;
use std::collections::HashMap;
use std::io::Write;

/// By sample and place of `area.loci`.
pub fn coverage(samples: &[Sample], area: &Area, rule: Rule) -> Vec<Vec<Cover>> {
    let index = Places::index(&area.loci);
    let tasks: Vec<(usize, &Chrom, u32)> = samples.iter().enumerate().flat_map(|(i, _)| area.chroms.iter().filter_map(move |c| c.refs[i].map(|r| (i, c, r)))).collect();
    let parts = he_par::map(&tasks, |&(i, c, r)| covers(&samples[i].sjc, r, &c.win, &index[bare(&c.name)], rule));
    let mut out = vec![vec![Cover::default(); area.loci.len()]; samples.len()];
    for ((i, ..), p) in tasks.iter().zip(parts) {
        p.into_iter().for_each(|(l, c)| out[*i][l as usize] = c);
    }
    out
}

/// The places `at` of reference `r` that have reads
fn covers(s: &Sjc, r: u32, win: &[(i64, i64)], at: &Places, rule: Rule) -> HashMap<u32, Cover> {
    #[derive(Default)]
    struct Part {
        ev: Vec<(u32, i32)>,
        reads: HashMap<u32, u64>,
        seen: Vec<u32>,
    }
    let parts = near(s, r, win, &rule.policy(), Part::default, |p, blocks, n| {
        p.seen.clear();
        for &(a, b) in blocks.iter().filter(|x| x.0 < x.1) {
            let mut inside = false;
            for (.., l) in at.over(a, b) {
                inside = true;
                if !p.seen.contains(&l) {
                    p.seen.push(l);
                    *p.reads.entry(l).or_default() += n as u64;
                }
            }
            if inside {
                p.ev.extend([(a as u32, n as i32), (b as u32, -(n as i32))]);
            }
        }
    });
    let mut out: HashMap<u32, Cover> = HashMap::new();
    let mut ev = Vec::with_capacity(parts.iter().map(|p| p.ev.len()).sum());
    for p in parts {
        ev.extend(p.ev);
        p.reads.into_iter().for_each(|(l, n)| out.entry(l).or_default().reads += n);
    }
    runs_in(&ev, win, |a, b, d| {
        for (x, y, l) in at.over(a, b) {
            let (o, n) = (out.entry(l).or_default(), (b.min(y) - a.max(x)) as u64);
            o.covered += n;
            o.bases += n * d as u64;
        }
        true
    });
    out
}

/// start, end, depth
type Run = (u32, u32, u32);

fn runs_of(s: &Sjc, r: u32, win: &[(i64, i64)], rule: Rule) -> Vec<Run> {
    let ev = near(s, r, win, &rule.policy(), Vec::new, |ev: &mut Vec<(u32, i32)>, blocks, n| {
        for &(a, b) in blocks.iter().filter(|x| x.0 < x.1 && win.get(win.partition_point(|w| w.1 <= x.0)).is_some_and(|w| w.0 < x.1)) {
            ev.extend([(a as u32, n as i32), (b as u32, -(n as i32))]);
        }
    })
    .concat();
    let mut out = Vec::new();
    runs_in(&ev, win, |a, b, d| {
        out.push((a as u32, b as u32, d as u32));
        true
    });
    out
}

/// Positions a thread writes as text at once
const PIECE: i64 = 1 << 16;

/// The depth at each position of the places (1-based), a column per sample; positions without a read in any sample only with `all`. The
/// runs of equal depth of a few references are held at a time, never a value per base of more than some pieces.
pub fn depth(samples: &[Sample], area: &Area, rule: Rule, all: bool, w: &mut dyn Write) -> Result<()> {
    writeln!(w, "chrom,pos,{}", samples.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(","))?;
    let (n, width) = (samples.len(), he_par::width());
    for group in area.chroms.chunks(width.div_ceil(n.max(1))) {
        let tasks: Vec<(&Chrom, usize)> = group.iter().flat_map(|c| (0..n).map(move |i| (c, i))).collect();
        let runs = he_par::map(&tasks, |&(c, i)| c.refs[i].map_or_else(Vec::new, |r| runs_of(&samples[i].sjc, r, &c.win, rule)));
        for (c, of) in group.iter().zip(runs.chunks(n)) {
            let pieces: Vec<(i64, i64)> = c.win.iter().flat_map(|&(a, b)| (a..b).step_by(PIECE as usize).map(move |x| (x, (x + PIECE).min(b)))).collect();
            for some in pieces.chunks(4 * width) {
                he_par::map(some, |&(a, b)| lines(&c.name, of, a, b, all)).iter().try_for_each(|t| w.write_all(t))?;
            }
        }
    }
    Ok(())
}

/// The rows of [a, b): `runs` of each sample
fn lines(chrom: &str, runs: &[Vec<Run>], a: i64, b: i64, all: bool) -> Vec<u8> {
    let mut at: Vec<usize> = runs.iter().map(|r| r.partition_point(|x| x.1 as i64 <= a)).collect();
    let (mut out, mut tail) = (Vec::new(), String::new());
    let mut x = a;
    while x < b {
        // up to `next` no depth changes
        let (mut next, mut some) = (b, all);
        tail.clear();
        for (r, k) in runs.iter().zip(&mut at) {
            while r.get(*k).is_some_and(|y| y.1 as i64 <= x) {
                *k += 1;
            }
            let (to, d) = match r.get(*k) {
                Some(y) if y.0 as i64 <= x => (y.1 as i64, y.2),
                Some(y) => (y.0 as i64, 0),
                None => (b, 0),
            };
            next = next.min(to);
            some |= d > 0;
            tail += &format!(",{d}");
        }
        tail.push('\n');
        if some {
            for p in x..next {
                out.extend_from_slice(chrom.as_bytes());
                out.push(b',');
                put_int(&mut out, p as u64 + 1);
                out.extend_from_slice(tail.as_bytes());
            }
        }
        x = next;
    }
    out
}

/// A number as text, without the formatting machinery: a genome has billions of positions
fn put_int(out: &mut Vec<u8>, mut v: u64) {
    let (mut t, mut i) = ([0u8; 20], 20);
    loop {
        i -= 1;
        t[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&t[i..]);
}
