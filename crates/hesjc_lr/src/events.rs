//! Long-read results in the form of the bulk splice tools' tables (`tool,source,event_key,event_type,chrom,strand,region_full_0b,
//! inc_junctions_0b,exc_junctions_0b,in_complex,p,padj,dpsi,p_change,called,called_plus`), so that a tool reading those tables
//! and everything that reads such tables take them without a special case. Every event is a pair of paths (two isoform units of a gene, or two
//! junctions at one splice site); dpsi = psi(case) - psi(control) of the inclusion path, psi = inc / (inc + exc).
use crate::annot::Annot;
use crate::assign::{Assignment, UKey};
use crate::compare::{bh, g_test, CompareOpts};
use he_hash::{AHashMap, AHashSet};
use std::fmt::Write as _;

pub struct Ev {
    source: String,
    key: String,
    typ: &'static str,
    chrom: String,
    strand: char,
    region: String,
    inc: String,
    exc: String,
    p: f64,
    dpsi: f64,
    /// reads of the inclusion path (case) and total of the pair, per sample
    big: f64,
    conf: bool,
    robust_dpsi: Option<f64>,
}

fn jstr(j: &[(u32, u32)]) -> String {
    j.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(";")
}

fn keystr(chrom: &str, strand: char, inc: &[(u32, u32)], exc: &[(u32, u32)]) -> String {
    format!("{}:{}:{}|{}", chrom, strand, inc.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(","), exc.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(","))
}

fn psi(inc: f64, exc: f64) -> f64 {
    if inc + exc > 0.0 {
        inc / (inc + exc)
    } else {
        f64::NAN
    }
}

/// Events of one comparison. `null` = the same events of the control pair (their dpsi keys by event_key) for the `called_plus` column.
pub fn events(an: &Annot, a: &Assignment, b: &Assignment, fa: &AHashMap<(u32, i64, i64), f64>, fb: &AHashMap<(u32, i64, i64), f64>, o: &CompareOpts) -> Vec<Ev> {
    let mut out: Vec<Ev> = Vec::new();
    // ---- isoform pairs: every unit against the gene's major unit (most reads of both samples)
    let mut genes: AHashMap<u32, Vec<&UKey>> = AHashMap::new();
    let mut keys: AHashSet<&UKey> = AHashSet::new();
    keys.extend(a.units.keys());
    keys.extend(b.units.keys());
    for k in keys {
        genes.entry(k.0).or_default().push(k);
    }
    let cnt = |m: &Assignment, k: &UKey| m.units.get(k).map_or((0.0, 0.0), |u| (u.n_tx, u.n_txj));
    for (g, ks) in &genes {
        if ks.len() < 2 {
            continue;
        }
        let tot = |k: &UKey| {
            let (x, y) = (cnt(a, k), cnt(b, k));
            x.0 + x.1 + y.0 + y.1
        };
        let major = *ks.iter().max_by(|x, y| tot(x).partial_cmp(&tot(y)).unwrap().then(y.1.cmp(&x.1))).unwrap();
        let ge = &an.genes[*g as usize];
        let chrom = format!("chr{}", an.chroms[ge.cid as usize].trim_start_matches("chr"));
        for &k in ks {
            if k == major {
                continue;
            }
            let ((ai, ax), (bi, bx)) = ((cnt(a, k), cnt(a, major)), (cnt(b, k), cnt(b, major)));
            let (ai_, ax_, bi_, bx_) = (ai.0 + ai.1, ax.0 + ax.1, bi.0 + bi.1, bx.0 + bx.1);
            if ai_ + ax_ < o.min_gene || bi_ + bx_ < o.min_gene || (ai_.max(bi_)) < o.min_unit {
                continue;
            }
            let (_, p) = g_test(ai_, ai_ + ax_, bi_, bi_ + bx_);
            let strand = ge.strand as char;
            let region = chrom.clone() + ":" + &format!("{}-{}", k.1.first().map_or(0, |x| x.0).min(major.1.first().map_or(u32::MAX, |x| x.0)), k.1.last().map_or(0, |x| x.1).max(major.1.last().map_or(0, |x| x.1)));
            out.push(Ev {
                source: ge.id.clone(),
                key: keystr(&chrom, strand, &k.1, &major.1),
                typ: "ISO",
                chrom: chrom.clone(),
                strand,
                region,
                inc: jstr(&k.1),
                exc: jstr(&major.1),
                p,
                dpsi: psi(bi_, bx_) - psi(ai_, ax_),
                big: ai_.max(bi_),
                conf: ai.0.max(bi.0) >= o.min_confident,
                robust_dpsi: None,
            });
        }
    }
    // ---- junction level: junctions with reads the cascade left to this level against the strongest competitor at the same splice site
    let mut left: AHashMap<(u32, i64), Vec<(i64, f64, f64)>> = AHashMap::new();
    let mut right: AHashMap<(u32, i64), Vec<(i64, f64, f64)>> = AHashMap::new();
    let mut all: AHashSet<(u32, i64, i64)> = AHashSet::new();
    all.extend(fa.keys().copied());
    all.extend(fb.keys().copied());
    for &(c, js, je) in &all {
        let (x, y) = (fa.get(&(c, js, je)).copied().unwrap_or(0.0), fb.get(&(c, js, je)).copied().unwrap_or(0.0));
        left.entry((c, js)).or_default().push((je, x, y));
        right.entry((c, je)).or_default().push((js, x, y));
    }
    let mut rj: AHashSet<(u32, i64, i64)> = AHashSet::new();
    rj.extend(a.resid_junc.keys().copied());
    rj.extend(b.resid_junc.keys().copied());
    for &(c, js, je) in &rj {
        let (ja, jb) = (fa.get(&(c, js, je)).copied().unwrap_or(0.0), fb.get(&(c, js, je)).copied().unwrap_or(0.0));
        for donor in [true, false] {
            let grp = if donor { left.get(&(c, js)) } else { right.get(&(c, je)) };
            let Some(grp) = grp else { continue };
            let other = grp.iter().filter(|x| if donor { x.0 != je } else { x.0 != js }).max_by(|x, y| (x.1 + x.2).partial_cmp(&(y.1 + y.2)).unwrap());
            let Some(&(oe, oa, ob)) = other else { continue };
            if ja + oa < o.min_gene || jb + ob < o.min_gene || ja.max(jb) < o.min_unit {
                continue;
            }
            let (_, p) = g_test(ja, ja + oa, jb, jb + ob);
            let chrom = format!("chr{}", an.chroms[c as usize].trim_start_matches("chr"));
            let (i0, i1) = (js as u32, je as u32);
            let ex = if donor { (js as u32, oe as u32) } else { (oe as u32, je as u32) };
            let strand = an.genes_overlapping(c, js, je).first().map_or('.', |&g| an.genes[g as usize].strand as char);
            let gid = an.genes_overlapping(c, js, je).first().map_or("NA".to_string(), |&g| an.genes[g as usize].id.clone());
            let (lo, hi) = (i0.min(ex.0), i1.max(ex.1));
            out.push(Ev {
                source: gid,
                key: keystr(&chrom, strand, &[(i0, i1)], &[ex]),
                typ: if (donor && strand == '+') || (!donor && strand == '-') { "A3SS" } else { "A5SS" },
                chrom: chrom.clone(),
                strand,
                region: format!("{}:{}-{}", chrom, lo, hi),
                inc: jstr(&[(i0, i1)]),
                exc: jstr(&[ex]),
                p,
                dpsi: psi(jb, ob) - psi(ja, oa),
                big: ja.max(jb),
                conf: true,
                robust_dpsi: None,
            });
        }
    }
    out
}

/// Retained-intron events: pure annotated introns (no exon of another isoform inside) with reads that cover them with >= 20 bp of exon on both sides
/// (retained path, `IR:js-je`) against the spliced reads of the junction; psi = retained / (retained + spliced).
pub fn ri_events(an: &Annot, ra: &crate::count::UnsplicedReport, rb: &crate::count::UnsplicedReport, la: &crate::reads::Reads, lb: &crate::reads::Reads, o: &CompareOpts) -> Vec<Ev> {
    let spl = |l: &crate::reads::Reads| {
        let cids: Vec<Option<u32>> = l.refs.iter().map(|r| an.cid_of(&r.0)).collect();
        let mut m: AHashMap<(u32, i64, i64), f64> = AHashMap::new();
        for (k, c) in &l.juncs {
            if let Some(cid) = cids.get(k.0 as usize).copied().flatten() {
                *m.entry((cid, k.1 as i64, k.2 as i64)).or_default() += c.all as f64;
            }
        }
        m
    };
    let (sa, sb) = (spl(la), spl(lb));
    let mut keys: AHashSet<crate::count::RiKey> = AHashSet::new();
    keys.extend(ra.covering.keys().copied());
    keys.extend(rb.covering.keys().copied());
    let mut out = Vec::new();
    for k in keys {
        let (cid, js, je, g) = k;
        let ge = &an.genes[g as usize];
        if je - js < 80 || ge.exons.iter().any(|x| x.0 < je - 20 && x.1 > js + 20) {
            continue;
        }
        let (ta, tb) = (ra.covering.get(&k).copied().unwrap_or(0.0), rb.covering.get(&k).copied().unwrap_or(0.0));
        let (pa, pb) = (sa.get(&(cid, js, je)).copied().unwrap_or(0.0), sb.get(&(cid, js, je)).copied().unwrap_or(0.0));
        if ta + pa < o.min_gene || tb + pb < o.min_gene || ta.max(tb) < o.min_unit {
            continue;
        }
        let (_, p) = g_test(ta, ta + pa, tb, tb + pb);
        let chrom = format!("chr{}", an.chroms[cid as usize].trim_start_matches("chr"));
        let strand = ge.strand as char;
        out.push(Ev {
            source: ge.id.clone(),
            key: format!("{}:{}:IR:{}-{}|{}-{}", chrom, strand, js, je, js, je),
            typ: "RI",
            chrom: chrom.clone(),
            strand,
            region: format!("{}:{}-{}", chrom, js, je),
            inc: format!("IR:{}-{}", js, je),
            exc: format!("{}-{}", js, je),
            p,
            dpsi: psi(tb, pb) - psi(ta, pa),
            big: ta.max(tb),
            conf: true,
            robust_dpsi: None,
        });
    }
    out
}

/// CSV text; `null` = events of the control pair, whose dpsi decides `called_plus` (1 when the case dpsi is more than twice as large).
pub fn to_csv(ev: &mut [Ev], null: Option<&[Ev]>, o: &CompareOpts) -> String {
    if let Some(n) = null {
        let m: AHashMap<&str, f64> = n.iter().map(|e| (e.key.as_str(), e.dpsi)).collect();
        for e in ev.iter_mut() {
            e.robust_dpsi = m.get(e.key.as_str()).copied();
        }
    }
    let q = bh(&ev.iter().map(|e| e.p).collect::<Vec<_>>());
    let mut s = String::from("tool,source,event_key,event_type,chrom,strand,region_full_0b,inc_junctions_0b,exc_junctions_0b,in_complex,p,padj,dpsi,p_change,called,called_plus\n");
    let mut ix: Vec<usize> = (0..ev.len()).collect();
    ix.sort_by(|&x, &y| q[x].partial_cmp(&q[y]).unwrap());
    for i in ix {
        let e = &ev[i];
        let called = q[i] < o.fdr && e.dpsi.abs() >= o.min_dpsi_events() && e.big >= o.min_reads && e.conf;
        let plus = called && e.robust_dpsi.map_or(false, |n| n.abs() < 0.5 * e.dpsi.abs());
        let _ = writeln!(s, "lr,{},\"{}\",{},{},{},{},{},{},0,{:.6e},{:.6e},{:.4},NA,{},{}", e.source, e.key, e.typ, e.chrom, e.strand, e.region, e.inc, e.exc, e.p, q[i], e.dpsi, called as u8, if null.is_some() { (plus as u8).to_string() } else { "NA".into() });
    }
    s
}

/// Per-unit counts of both samples (the transcript-count table).
pub fn tx_counts(an: &Annot, a: &Assignment, b: &Assignment, na: &str, nb: &str) -> String {
    let mut keys: Vec<&UKey> = a.units.keys().chain(b.units.keys()).collect::<AHashSet<_>>().into_iter().collect();
    keys.sort_unstable();
    let mut s = format!("gene_id,gene,chrom,strand,unit,novel,{na}_tx,{na}_txj,{nb}_tx,{nb}_txj,{na}_count,{nb}_count\n");
    for k in keys {
        let g = &an.genes[k.0 as usize];
        let (ua, ub) = (a.units.get(k), b.units.get(k));
        let info = ua.or(ub).unwrap();
        let (x, y) = (ua.map_or((0.0, 0.0), |u| (u.n_tx, u.n_txj)), ub.map_or((0.0, 0.0), |u| (u.n_tx, u.n_txj)));
        let _ = writeln!(s, "{},{},{},{},{},{},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2}", g.id, g.name, an.chroms[g.cid as usize], g.strand as char, info.tx, !info.annot, x.0, x.1, y.0, y.1, x.0 + x.1, y.0 + y.1);
    }
    s
}
