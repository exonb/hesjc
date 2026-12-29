//! `.sjc` without a BAM, from per-sample junction counts and coverage: for sources that publish only junction counts
//! and base coverage (recount3). Every junction count becomes one splice pattern with a single junction; the coverage that
//! the junction reads do not explain becomes exon patterns (reads of at most the read length that rebuild it exactly, see
//! `runs__reads`); all in the mate-level tables, flags 0, no orientation (use an unstranded library type).
use hesjc_sjc::{outcome, ExKey, Sjc, SpKey};
use hesjc_util::util::cache::Fp;
use anyhow::{anyhow, bail, Context, Result};
use std::collections::{HashMap, VecDeque};
use std::io::BufRead;
use std::path::Path;

/// Read the text form (gzip or plain, tab separated) and build the `.sjc`:
///
/// ```text
/// #sample  <name>
/// #read_len  <bases per mate>
/// #paired  0|1
/// #ref  <name>  <length>           one line per reference, in reference order
/// J  <ref>  <js0>  <je0>  <+|-|.>  <count>   intron, 0-based half-open
/// E  <ref>  <start0>  <count>                reads of read_len without a junction starting there
/// C  <ref>  <start0>  <end0>  <depth>        coverage not explained by the J reads (runs sorted by ref and start,
///                                             not overlapping): turned into reads by `runs__reads`
/// ```
///
/// Splice patterns get the anchors l = read_len / 2, r = read_len - l (the source gives no read positions).
pub fn import_counts(path: &Path) -> Result<Sjc> {
    let rd = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut s = Sjc { build: hesjc_util::build_info::build(), bam_fp: Fp::default().file(path).0, ..Default::default() };
    let mut read_len: Option<u32> = None;
    let mut ref_ix: HashMap<String, u32> = HashMap::new();
    let mut sp: HashMap<SpKey, u32> = HashMap::new();
    let mut ex: HashMap<ExKey, u32> = HashMap::new();
    let mut n_reads: u64 = 0;
    let mut runs: Vec<(u32, u32, u32, u32)> = Vec::new();
    for (ln, line) in rd.lines().enumerate() {
        let line = line?;
        let t: Vec<&str> = line.split('\t').collect();
        let bad = || anyhow!("{}:{}: cannot read '{}'", path.display(), ln + 1, line);
        let ref_of = |name: &str| ref_ix.get(name).copied().ok_or_else(|| anyhow!("{}:{}: reference {} not declared by #ref", path.display(), ln + 1, name));
        match t[0] {
            "#sample" => s.sample = t.get(1).ok_or_else(bad)?.to_string(),
            "#read_len" => read_len = Some(t.get(1).ok_or_else(bad)?.parse()?),
            "#paired" => s.paired = t.get(1).ok_or_else(bad)? == &"1",
            "#ref" => {
                let (name, len) = (t.get(1).ok_or_else(bad)?, t.get(2).ok_or_else(bad)?.parse::<u32>()?);
                ref_ix.insert(name.to_string(), s.refs.len() as u32);
                s.refs.push((name.to_string(), len));
            }
            "J" => {
                let rl = read_len.ok_or_else(|| anyhow!("{}: #read_len must come before the records", path.display()))?;
                if t.len() < 6 {
                    return Err(bad());
                }
                let (js, je, c): (u32, u32, u32) = (t[2].parse()?, t[3].parse()?, t[5].parse()?);
                if je <= js || c == 0 {
                    continue;
                }
                let l = rl / 2;
                if js < l {
                    continue;
                }
                let xs = match t[4] {
                    "+" => 1,
                    "-" => 2,
                    _ => 0,
                };
                let k = SpKey { ref_id: ref_of(t[1])?, ori: 0, xs, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, l, r: rl - l, j: vec![(js, je)].into(), bc: 0, ind: None };
                let e = sp.entry(k).or_insert(0);
                *e = e.saturating_add(c);
                n_reads += c as u64;
            }
            "E" => {
                let rl = read_len.ok_or_else(|| anyhow!("{}: #read_len must come before the records", path.display()))?;
                if t.len() < 4 {
                    return Err(bad());
                }
                let (st, c): (u32, u32) = (t[2].parse()?, t[3].parse()?);
                if c == 0 {
                    continue;
                }
                let k = ExKey { ref_id: ref_of(t[1])?, ori: 0, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: st, alen: rl, bc: 0, net: 0 };
                let e = ex.entry(k).or_insert(0);
                *e = e.saturating_add(c);
                n_reads += c as u64;
            }
            "C" => {
                if t.len() < 5 {
                    return Err(bad());
                }
                let (a, b, dep): (u32, u32, u32) = (t[2].parse()?, t[3].parse()?, t[4].parse()?);
                if b > a && dep > 0 {
                    runs.push((ref_of(t[1])?, a, b, dep));
                }
            }
            x if x.starts_with('#') || x.is_empty() => {}
            _ => return Err(bad()),
        }
    }
    if s.sample.is_empty() || read_len.is_none() || s.refs.is_empty() {
        bail!("{}: #sample, #read_len and #ref lines are required", path.display());
    }
    let rl = read_len.unwrap_or(0);
    let mut i = 0;
    while i < runs.len() {
        let mut k = i;
        while k < runs.len() && runs[k].0 == runs[i].0 {
            k += 1;
        }
        let rid = runs[i].0;
        let v: Vec<(u32, u32, u32)> = runs[i..k].iter().map(|x| (x.1, x.2, x.3)).collect();
        for (st, len, c) in runs__reads(&v, rl) {
            let e = ex.entry(ExKey { ref_id: rid, ori: 0, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: st, alen: len, bc: 0, net: 0 }).or_insert(0);
            *e = e.saturating_add(c);
            n_reads += c as u64;
        }
        i = k;
    }
    s.stats.n_records = n_reads;
    if s.paired {
        s.stats.n_paired = n_reads;
    }
    s.stats.outcomes[outcome::USED] = n_reads;
    s.set_tables(sp.into_iter().collect(), ex.into_iter().collect(), Vec::new(), Vec::new());
    Ok(s)
}

/// Reads that rebuild a coverage track exactly: `runs` = (start0, end0, depth), sorted, not overlapping (depth 0 between).
/// Reads are kept as cohorts (start, count) in start order: a rise starts a cohort, a fall ends the oldest reads there, a
/// cohort reaching `rl` bases ends and starts again at that base (the depth stays). Every read is at most `rl` long; the
/// sum of the reads' coverage equals the track. Returns (start0, length, count).
pub fn runs__reads(runs: &[(u32, u32, u32)], rl: u32) -> Vec<(u32, u32, u32)> {
    let rl = rl.max(1);
    let mut out: Vec<(u32, u32, u32)> = Vec::new();
    let mut q: VecDeque<(u32, u32)> = VecDeque::new();
    let mut depth: u32 = 0;
    // let time run to `to` at constant depth: full-length cohorts end and start again
    let advance = |q: &mut VecDeque<(u32, u32)>, out: &mut Vec<(u32, u32, u32)>, to: u32| {
        while let Some(&(st, c)) = q.front() {
            if st + rl > to {
                break;
            }
            q.pop_front();
            out.push((st, rl, c));
            q.push_back((st + rl, c));
        }
    };
    // change the depth at x
    let set = |q: &mut VecDeque<(u32, u32)>, out: &mut Vec<(u32, u32, u32)>, depth: &mut u32, x: u32, d: u32| {
        if d > *depth {
            q.push_back((x, d - *depth));
        } else {
            let mut drop = *depth - d;
            while drop > 0 {
                let (st, c) = q.front_mut().expect("cohorts hold the depth");
                let k = (*c).min(drop);
                if x > *st {
                    out.push((*st, x - *st, k));
                }
                *c -= k;
                drop -= k;
                if *c == 0 {
                    q.pop_front();
                }
            }
        }
        *depth = d;
    };
    let mut prev_end: Option<u32> = None;
    for &(a, b, d) in runs {
        if let Some(pe) = prev_end {
            if pe < a {
                advance(&mut q, &mut out, pe);
                set(&mut q, &mut out, &mut depth, pe, 0);
            }
        }
        advance(&mut q, &mut out, a);
        set(&mut q, &mut out, &mut depth, a, d);
        advance(&mut q, &mut out, b);
        prev_end = Some(b);
    }
    if let Some(pe) = prev_end {
        advance(&mut q, &mut out, pe);
        set(&mut q, &mut out, &mut depth, pe, 0);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::runs__reads;

    fn rebuild(reads: &[(u32, u32, u32)], n: usize) -> Vec<u32> {
        let mut c = vec![0u32; n];
        for &(s, l, k) in reads {
            for x in s..s + l {
                c[x as usize] += k;
            }
        }
        c
    }

    #[test]
    fn reads_rebuild_the_coverage_exactly_and_are_at_most_the_read_length() {
        let runs = vec![(5, 40, 3), (40, 41, 7), (41, 60, 2), (80, 300, 5), (300, 302, 1)];
        let reads = runs__reads(&runs, 25);
        let mut want = vec![0u32; 310];
        for &(a, b, d) in &runs {
            for x in a..b {
                want[x as usize] = d;
            }
        }
        assert_eq!(rebuild(&reads, 310), want);
        assert!(reads.iter().all(|r| r.1 >= 1 && r.1 <= 25));
        // a flat stretch is tiled by full-length reads
        let flat = runs__reads(&[(0, 100, 4)], 25);
        assert_eq!(flat, vec![(0, 25, 4), (25, 25, 4), (50, 25, 4), (75, 25, 4)]);
    }
}
