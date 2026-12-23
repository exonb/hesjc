//! `hesjc dev jprior`: the natural spread of every junction's use in a baseline of healthy samples, a prior of the dispersion for group
//! tests. A junction's use at its donor end = its reads over the reads of every junction from that donor; at its acceptor end likewise.
//! Its spread is the intra-class correlation rho of that share among the samples of one study around the study's own share (a study's
//! batch moves the share, not the spread between persons), the Pearson sums pooled over the studies: rho = (X2 - df) / (sum(n - 1)
//! df / used), the moment estimate of a binomial fit (as the group test's). A study counts on an end with >= 2 samples with reads there.
//!
//! Output (`he_bin` cache, section `jprior`, fingerprint 0, schema 1): chromosome names; per junction its chromosome, strand, start, end
//! (as in the .sjc), rho at the donor and at the acceptor end (f32, NaN: not estimable), the samples used at each end.
use crate::gridcheck::{cuts, junction_reads};
use crate::indexer::jcdb::JcDb;
use crate::indexer::sjc::LibType;
use anyhow::{anyhow, Result};
use he_hash::{AHashMap, StrCol};
use std::path::{Path, PathBuf};

/// (study, .sjc) pairs from a TSV of two columns
pub fn read_list(p: &Path) -> Result<Vec<(String, PathBuf)>> {
    let t = std::fs::read_to_string(p)?;
    t.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t');
            match (f.next(), f.next()) {
                (Some(s), Some(x)) => Ok((s.trim().to_string(), PathBuf::from(x.trim()))),
                _ => Err(anyhow!("{}: a line needs study <TAB> path: {l}", p.display())),
            }
        })
        .collect()
}

/// pooled within-study moment rho of one end: per study, the samples' (reads of the junction, reads at the end)
fn rho_of(studies: &[Vec<(f64, f64)>]) -> (f64, u32) {
    let (mut x2, mut df, mut mm, mut k) = (0f64, 0f64, 0f64, 0usize);
    for st in studies {
        let used: Vec<&(f64, f64)> = st.iter().filter(|x| x.1 > 0.0).collect();
        if used.len() < 2 {
            continue;
        }
        let (sy, sn): (f64, f64) = used.iter().fold((0.0, 0.0), |a, x| (a.0 + x.0, a.1 + x.1));
        if sy <= 0.0 || sy >= sn {
            // a share of 0 or 1 in every sample: no spread seen, but the study's samples count (a constant end is a steady one)
            df += (used.len() - 1) as f64;
            mm += used.iter().map(|x| x.1 - 1.0).sum::<f64>();
            k += used.len();
            continue;
        }
        let p = sy / sn;
        for x in &used {
            x2 += (x.0 - x.1 * p).powi(2) / (x.1 * p * (1.0 - p));
            mm += x.1 - 1.0;
        }
        df += (used.len() - 1) as f64;
        k += used.len();
    }
    if df <= 0.0 || mm <= 0.0 {
        return (f64::NAN, k as u32);
    }
    ((x2 - df) / (mm * df / k as f64), k as u32)
}

pub fn jprior(db: &JcDb, list: &[(String, PathBuf)], lib: Option<LibType>, min_k: u32, out: &Path) -> Result<()> {
    let cut = cuts(db);
    let per: Vec<AHashMap<(u32, u8, i64, i64), f64>> = he_par::map(&list, |(_, p)| -> Result<_> {
            let s = crate::indexer::sjc::open(p)?;
            let (a, d) = s.strand();
            let l = lib.unwrap_or_else(|| crate::indexer::sjc::lib_of_counts(a, d).unwrap_or(LibType::Unstranded));
            Ok(junction_reads(db, &cut, None, &s, l))
        })
        .into_iter()
        .collect::<Result<_>>()?;
    let ns = per.len();
    // studies as sample index lists
    let mut sid: Vec<String> = list.iter().map(|x| x.0.clone()).collect();
    sid.sort();
    sid.dedup();
    let studies: Vec<Vec<usize>> = sid.iter().map(|s| (0..ns).filter(|&i| &list[i].0 == s).collect()).collect();
    // reads per junction and sample; the end totals
    let mut jr: AHashMap<(u32, u8, i64, i64), Vec<f32>> = AHashMap::new();
    for (i, m) in per.iter().enumerate() {
        for (&k, &w) in m {
            jr.entry(k).or_insert_with(|| vec![0.0; ns])[i] = w as f32;
        }
    }
    drop(per);
    let mut don: AHashMap<(u32, u8, i64), Vec<f64>> = AHashMap::new();
    let mut acc: AHashMap<(u32, u8, i64), Vec<f64>> = AHashMap::new();
    for (&(c, sd, js, je), r) in &jr {
        // the donor of a + strand junction is its start, of a - strand junction its end
        let (d, a) = if sd == b'-' { (je, js) } else { (js, je) };
        let dv = don.entry((c, sd, d)).or_insert_with(|| vec![0.0; ns]);
        for i in 0..ns {
            dv[i] += r[i] as f64;
        }
        let av = acc.entry((c, sd, a)).or_insert_with(|| vec![0.0; ns]);
        for i in 0..ns {
            av[i] += r[i] as f64;
        }
    }
    let mut keys: Vec<(u32, u8, i64, i64)> = jr.keys().copied().collect();
    keys.sort_unstable();
    let rows: Vec<(f64, u32, f64, u32)> = he_par::map(&keys, |k| {
            let r = &jr[k];
            let (d, a) = if k.1 == b'-' { (k.3, k.2) } else { (k.2, k.3) };
            let (dt, at) = (&don[&(k.0, k.1, d)], &acc[&(k.0, k.1, a)]);
            let st = |tot: &Vec<f64>| -> Vec<Vec<(f64, f64)>> { studies.iter().map(|s| s.iter().map(|&i| (r[i] as f64, tot[i])).collect()).collect() };
            let (rd, kd) = rho_of(&st(dt));
            let (ra, ka) = rho_of(&st(at));
            (rd, kd, ra, ka)
        });
    let mut enc = he_bin::Enc::new();
    let chroms: StrCol = db.chroms.iter().map(|s| s.as_str()).collect();
    let (mut c, mut sd, mut js, mut je, mut rd, mut ra, mut kd, mut ka) = (vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    for (k, &(a, b, x, y)) in keys.iter().zip(&rows) {
        if b < min_k && y < min_k {
            continue;
        }
        c.push(k.0);
        sd.push(k.1);
        js.push(k.2);
        je.push(k.3);
        rd.push(if b >= min_k { a as f32 } else { f32::NAN });
        ra.push(if y >= min_k { x as f32 } else { f32::NAN });
        kd.push(b);
        ka.push(y);
    }
    enc.strs(&chroms).u32s(&c).u8s(&sd).i64s(&js).i64s(&je).f32s(&rd).f32s(&ra).u32s(&kd).u32s(&ka);
    if out.exists() {
        std::fs::remove_file(out)?;
    }
    he_bin::Store::open(out)?.put1("jprior", 0, 1, enc)?;
    let mut s: Vec<f32> = rd.iter().chain(&ra).copied().filter(|x| x.is_finite()).collect();
    s.sort_by(f32::total_cmp);
    eprintln!("{} samples in {} studies: {} junctions with a prior (median rho {:.4}) -> {}", ns, studies.len(), c.len(), s.get(s.len() / 2).copied().unwrap_or(f32::NAN), out.display());
    Ok(())
}
