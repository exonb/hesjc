//! Read counts of junction-set events (`sjc_key`s) in many libraries at once, straight from the `.sjc` read tables or from plain
//! junction count tables (e.g. long-read junctions): per event and library the mean reads of the junctions of each side, and the
//! two-sided Fisher exact test of two libraries. One pass over each sample's splice tables, whatever the number of events; used for
//! checks against other data (thesis), not part of `run`.
use super::cov::cov_policy;
use anyhow::{anyhow, bail, Context, Result};
use he_math::function::gamma::ln_gamma;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::Path;

/// A junction: chromosome without a `chr` prefix, intron [s, e), 0-based.
type J = (String, i64, i64);

/// One event: its key and the junctions of its two sides, the inclusion side first (`swapped`: the key's sides were turned so that
/// the inclusion side keeps the row's region). `None` sides: a retained intron (no junction to count).
pub struct Event {
    pub key: String,
    pub swapped: bool,
    pub sides: Option<[Vec<J>; 2]>,
}

fn norm(c: &str) -> String {
    c.strip_prefix("chr").unwrap_or(c).to_string()
}

fn juncs(chrom: &str, side: &str) -> Option<Vec<J>> {
    let mut v = Vec::new();
    for x in side.split(',').filter(|x| !x.is_empty()) {
        if x.starts_with('R') {
            return None;
        }
        let (a, b) = x.split_once('-')?;
        v.push((norm(chrom), a.parse().ok()?, b.parse().ok()?));
    }
    (!v.is_empty()).then_some(v)
}

/// The event of `key` (`chrom:strand:a-b,c-d|e-f`). `region` (`chrom:strand:s-e,...`, the row's own stretches): the inclusion side is
/// the one none of whose introns covers a stretch; the key's sides are turned when only its first side covers one.
pub fn event(key: &str, region: Option<&str>) -> Result<Event> {
    let mut it = key.splitn(3, ':');
    let (c, _st, rest) = (it.next().unwrap_or(""), it.next().unwrap_or(""), it.next().ok_or_else(|| anyhow!("bad sjc_key {key}"))?);
    let (l, r) = rest.split_once('|').ok_or_else(|| anyhow!("bad sjc_key {key}"))?;
    let (Some(mut a), Some(mut b)) = (juncs(c, l), juncs(c, r)) else { return Ok(Event { key: key.to_string(), swapped: false, sides: None }) };
    let mut swapped = false;
    if let Some(rg) = region.filter(|x| !x.is_empty()) {
        let sts: Vec<(i64, i64)> = rg.splitn(3, ':').nth(2).unwrap_or("").split(',').filter_map(|x| x.split_once('-')).filter_map(|(s, e)| Some((s.parse().ok()?, e.parse().ok()?))).collect();
        let covers = |js: &[J]| js.iter().any(|(_, js_, je)| sts.iter().any(|&(s0, e0)| s0 < *je && *js_ < e0));
        if covers(&a) && !covers(&b) {
            std::mem::swap(&mut a, &mut b);
            swapped = true;
        }
    }
    Ok(Event { key: key.to_string(), swapped, sides: Some([a, b]) })
}

/// Junction reads of one library.
pub type Counts = HashMap<J, f64>;

/// Mean reads per sample of the `wanted` junctions in each library of `groups` (sample -> library) from `<sjc_dir>/<sample>.sjc`
/// (the splice tables under the coverage policy, as `hesjc plot sashimi`). Libraries in the order they first appear.
pub fn sjc_counts(sjc_dir: &Path, groups: &[(String, String)], wanted: &HashSet<J>) -> Result<Vec<(String, Counts)>> {
    let mut by_chrom: HashMap<&str, HashSet<(i64, i64)>> = HashMap::new();
    for (c, s, e) in wanted {
        by_chrom.entry(c.as_str()).or_default().insert((*s, *e));
    }
    let per: Vec<Counts> = he_par::map(&groups, |(smp, _)| -> Result<Counts> {
            let s = crate::indexer::sjc::open(&sjc_dir.join(format!("{smp}.sjc"))).map_err(|e| anyhow!("{smp}: {e}"))?;
            let pol = cov_policy();
            let mut out = Counts::new();
            for (ri, (name, _)) in s.refs.iter().enumerate() {
                let Some(want) = by_chrom.get(norm(name).as_str()) else { continue };
                let c = norm(name);
                for t in pol.splice_tables(&s) {
                    for (k, n) in t.iter_ref(ri as u32) {
                        if pol.splice(&k).is_none() {
                            continue;
                        }
                        for &(a, b) in &k.j {
                            let j = (a as i64, b as i64);
                            if want.contains(&j) {
                                *out.entry((c.clone(), j.0, j.1)).or_default() += n as f64;
                            }
                        }
                    }
                }
            }
            Ok(out)
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let mut libs: Vec<(String, Counts)> = Vec::new();
    for (i, (_, g)) in groups.iter().enumerate() {
        let k = match libs.iter().position(|x| &x.0 == g) {
            Some(k) => k,
            None => {
                libs.push((g.clone(), Counts::new()));
                libs.len() - 1
            }
        };
        for (j, n) in &per[i] {
            *libs[k].1.entry(j.clone()).or_default() += n;
        }
    }
    for (g, m) in libs.iter_mut() {
        let ns = groups.iter().filter(|x| &x.1 == g).count() as f64;
        m.values_mut().for_each(|v| *v /= ns);
    }
    Ok(libs)
}

/// Junction reads of a table `chrom<TAB>start<TAB>end<TAB>reads` (intron [start, end), 0-based; `.gz` read as gzip), the `wanted`
/// junctions only.
pub fn table_counts(path: &Path, wanted: &HashSet<J>) -> Result<Counts> {
    let rd = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut out = Counts::new();
    for line in rd.lines() {
        let line = line?;
        let mut it = line.split('\t');
        let (Some(c), Some(s), Some(e), Some(n)) = (it.next(), it.next(), it.next(), it.next()) else { continue };
        let (Ok(s), Ok(e), Ok(n)) = (s.parse::<i64>(), e.parse::<i64>(), n.trim().parse::<f64>()) else { continue };
        let j = (norm(c), s, e);
        if wanted.contains(&j) {
            *out.entry(j).or_default() += n;
        }
    }
    Ok(out)
}

fn lnc(n: f64, k: f64) -> f64 {
    ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0)
}

/// Two-sided Fisher exact p of `[[a, b], [c, d]]` as `scipy.stats.fisher_exact`: the probability of every table with the same margins
/// whose probability is at most the observed one's (relative tolerance 1e-7).
pub fn fisher(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let (r1, r2, c1) = ((a + b) as f64, (c + d) as f64, (a + c) as f64);
    if r1 == 0.0 || r2 == 0.0 || c1 == 0.0 || (b + d) == 0 {
        return 1.0;
    }
    let tot = lnc(r1 + r2, c1);
    let lp = |x: f64| lnc(r1, x) + lnc(r2, c1 - x) - tot;
    // ln(pmf(x + 1) / pmf(x))
    let up = |x: f64| (r1 - x).ln() + (c1 - x).ln() - (x + 1.0).ln() - (r2 - c1 + x + 1.0).ln();
    let (lo, hi) = ((c1 - r2).max(0.0), r1.min(c1));
    let mode = (((c1 + 1.0) * (r1 + 1.0)) / (r1 + r2 + 2.0)).floor().clamp(lo, hi);
    let x0 = a as f64;
    let lp0 = lp(x0);
    let thr = lp0 + (1e-7f64).ln_1p();
    if lp(mode) <= thr {
        return 1.0;
    }
    // sum of exp(lp(x) - lp0) over the x on one side, walking away from the mode from `start`, while lp(x) <= thr
    let walk = |start: f64, step: f64| -> f64 {
        let (mut x, mut l, mut s) = (start, lp(start), 0.0f64);
        loop {
            if l > thr || x < lo || x > hi {
                break;
            }
            let t = (l - lp0).exp();
            s += t;
            if t < 1e-18 * s.max(1.0) {
                break;
            }
            l += if step > 0.0 { up(x) } else { -up(x - 1.0) };
            x += step;
        }
        s
    };
    let (near_step, far_step) = if x0 < mode { (-1.0, 1.0) } else { (1.0, -1.0) };
    let near = walk(x0, near_step);
    // the far side: the first table past the mode whose probability is not above the observed one (bisection: lp falls away from the mode)
    let (mut a_, mut b_) = if far_step > 0.0 { (mode, hi) } else { (lo, mode) };
    let far = if far_step > 0.0 {
        if lp(hi) > thr {
            0.0
        } else {
            while b_ - a_ > 1.0 {
                let m = ((a_ + b_) / 2.0).floor();
                if lp(m) <= thr { b_ = m } else { a_ = m }
            }
            walk(b_, 1.0)
        }
    } else if lp(lo) > thr {
        0.0
    } else {
        while b_ - a_ > 1.0 {
            let m = ((a_ + b_) / 2.0).ceil();
            if lp(m) <= thr { a_ = m } else { b_ = m }
        }
        walk(a_, -1.0)
    };
    ((near + far) * lp0.exp()).min(1.0)
}

/// The smallest two-sided Fisher p the margins allow: row totals n1, n0, inclusion total m (the two extreme tables).
pub fn min_p(n1: u64, n0: u64, m: u64) -> f64 {
    let (lo, hi) = (m.saturating_sub(n0), n1.min(m));
    [lo, hi].into_iter().map(|x| fisher(x, n1 - x, m - x, n0 + x - m)).fold(1.0, f64::min)
}

/// Writes the table: sjc_key, swapped, per library `inc|<lib>` and `exc|<lib>` (mean reads of the side's junctions; empty for a
/// retained intron), with `junctions`: `inc_j|<lib>` / `exc_j|<lib>` (each junction's reads, `;` joined); per test `A:B`: `p|A:B`
/// (Fisher of the two libraries' side reads rounded half to even, as numpy) and `minp|A:B`.
pub fn write(out: &Path, evs: &[Event], libs: &[(String, Counts)], tests: &[(usize, usize)], junctions: bool) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {}", out.display()))?);
    let mut head = vec!["sjc_key".to_string(), "swapped".to_string()];
    for (l, _) in libs {
        head.push(format!("inc|{l}"));
        head.push(format!("exc|{l}"));
        if junctions {
            head.push(format!("inc_j|{l}"));
            head.push(format!("exc_j|{l}"));
        }
    }
    for &(a, b) in tests {
        head.push(format!("p|{}:{}", libs[a].0, libs[b].0));
        head.push(format!("minp|{}:{}", libs[a].0, libs[b].0));
    }
    writeln!(w, "{}", head.join(","))?;
    let q = |s: &str| crate::util::table::csv_field(s);
    let rows: Vec<String> = he_par::map(&evs, |e| {
            let mut v = vec![q(&e.key), (e.swapped as u8).to_string()];
            let Some(sides) = &e.sides else {
                v.extend(std::iter::repeat_n(String::new(), head.len() - 2));
                return v.join(",");
            };
            let mean = |m: &Counts, js: &[J]| js.iter().map(|j| m.get(j).copied().unwrap_or(0.0)).sum::<f64>() / js.len() as f64;
            for (_, m) in libs {
                v.push(format!("{}", mean(m, &sides[0])));
                v.push(format!("{}", mean(m, &sides[1])));
                if junctions {
                    for s in sides {
                        v.push(s.iter().map(|j| format!("{}", m.get(j).copied().unwrap_or(0.0))).collect::<Vec<_>>().join(";"));
                    }
                }
            }
            for &(a, b) in tests {
                let r = |m: &Counts, s: &[J]| mean(m, s).round_ties_even() as u64;
                let (i1, e1, i0, e0) = (r(&libs[a].1, &sides[0]), r(&libs[a].1, &sides[1]), r(&libs[b].1, &sides[0]), r(&libs[b].1, &sides[1]));
                // shortest round-trip text with an exponent for small values (a plain decimal of a tiny p is a long run of zeros that
                // fast CSV readers parse inexactly)
                v.push(format!("{:?}", fisher(i1, e1, i0, e0)));
                v.push(if i1 + e1 == 0 || i0 + e0 == 0 { String::new() } else { format!("{:?}", min_p(i1 + e1, i0 + e0, i1 + i0)) });
            }
            v.join(",")
        });
    for r in rows {
        writeln!(w, "{r}")?;
    }
    w.flush()?;
    Ok(())
}

/// Events from a CSV with `sjc_key` and, optionally, `region` (other columns ignored; `.gz` read as gzip).
pub fn read_events(path: &Path) -> Result<Vec<Event>> {
    let rd = he_zip::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut r = he_csv::Reader::from_reader(rd);
    let head = r.headers()?.clone();
    let ki = head.iter().position(|h| h == "sjc_key").ok_or_else(|| anyhow!("{}: no sjc_key column", path.display()))?;
    let gi = head.iter().position(|h| h == "region");
    let mut out = Vec::new();
    for rec in r.records() {
        let rec = rec?;
        out.push(event(&rec[ki], gi.map(|i| &rec[i]))?);
    }
    if out.is_empty() {
        bail!("{}: no events", path.display());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fisher_as_scipy() {
        // scipy.stats.fisher_exact([[8, 2], [1, 5]]).pvalue = 0.034965034965034975
        assert!((fisher(8, 2, 1, 5) - 0.034965034965034975).abs() < 1e-12);
        // [[10, 0], [0, 10]] -> 1.082508822446903e-05
        assert!((fisher(10, 0, 0, 10) / 1.082508822446903e-05 - 1.0).abs() < 1e-9);
        assert!((fisher(5, 5, 5, 5) - 1.0).abs() < 1e-12);
        assert_eq!(fisher(0, 0, 3, 4), 1.0);
    }

    #[test]
    fn sides_turn_to_keep_the_region() {
        // the first side's intron covers the stretch, the second side's does not: the second side keeps it (inclusion)
        let e = event("chr1:+:100-300|100-200", Some("chr1:+:250-260")).unwrap();
        assert!(e.swapped);
        assert_eq!(e.sides.unwrap()[0], vec![("1".to_string(), 100, 200)]);
        assert!(event("chr1:+:R100-200|100-200", None).unwrap().sides.is_none());
    }
}
