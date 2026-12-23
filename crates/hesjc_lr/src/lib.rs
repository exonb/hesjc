//! Long-read splicing on `.lsjc` files (an ordinary `Sjc` scanned with `ScanOpts::long`): junction noise filter, transcript/junction evidence cascade, single-sample comparison.
//! `reads` makes what the analyses take from the tables of the file.
pub mod annot;
pub mod assign;
pub mod cells;
pub mod compare;
pub mod count;
pub mod events;
pub mod filter;
pub mod proj;
pub mod reads;
pub mod support;
pub mod vgtf;

use anyhow::Result;
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct Params {
    pub filter: filter::FilterOpts,
    pub assign: assign::AssignOpts,
    pub compare: compare::CompareOpts,
}

/// filter + cascade of one sample
pub fn analyse(l: &reads::Reads, an: &annot::Annot, p: &Params) -> (filter::Filtered, assign::Assignment) {
    let f = filter::filter(l, an, &p.filter);
    let a = assign::assign(&f, an, &p.assign);
    (f, a)
}

/// B (case) against A (control); optional control pair (C, D) for `dpi_null`. Writes `lr_result.csv` and `lr_summary.txt` into `out`.
pub fn run_compare(a: &reads::Reads, b: &reads::Reads, null: Option<(&reads::Reads, &reads::Reads)>, an: &annot::Annot, p: &Params, out: &Path) -> Result<String> {
    std::fs::create_dir_all(out)?;
    let (fa, aa) = analyse(a, an, p);
    let (fb, ab) = analyse(b, an, p);
    let mut sum = String::new();
    sum += &fa.report.text(&a.sample);
    sum += &aa.text(&a.sample);
    sum += &fb.report.text(&b.sample);
    sum += &ab.text(&b.sample);
    let mut null_ev: Option<Vec<events::Ev>> = None;
    let mut rows = compare::compare(an, &aa, &ab, &fa.junc, &fb.junc, &p.compare);
    if let Some((c, d)) = null {
        let (fc, ac) = analyse(c, an, p);
        let (fd, ad) = analyse(d, an, p);
        let mut nev = events::events(an, &ac, &ad, &fc.junc, &fd.junc, &p.compare);
        nev.extend(events::ri_events(an, &count::unspliced_report(c, an, &count::CountOpts::default()), &count::unspliced_report(d, an, &count::CountOpts::default()), c, d, &p.compare));
        null_ev = Some(nev);
        let nr = compare::compare(an, &ac, &ad, &fc.junc, &fd.junc, &p.compare);
        compare::attach_null(&mut rows, &nr);
        sum += &format!("control pair {} v {}: isoform calls {}\n", c.sample, d.sample, nr.iter().filter(|r| r.call && r.level == "isoform").count());
    }
    sum += &format!("comparison {} (case) v {} (control)\n", b.sample, a.sample);
    sum += &compare::summary(&rows);
    compare::write_csv(&rows, &out.join("lr_result.csv"))?;
    // the same comparison as pairs of paths in the table form of the bulk splice tools, and the transcript counts
    let co = count::CountOpts::default();
    let mut ev = events::events(an, &aa, &ab, &fa.junc, &fb.junc, &p.compare);
    ev.extend(events::ri_events(an, &count::unspliced_report(a, an, &co), &count::unspliced_report(b, an, &co), a, b, &p.compare));
    let nev = null_ev.as_ref().map(|x| x.as_slice());
    let text = events::to_csv(&mut ev, nev, &p.compare);
    std::fs::write(out.join("lr_events.csv"), &text)?;
    std::fs::write(out.join("lr_tx_counts.csv"), events::tx_counts(an, &aa, &ab, &a.sample, &b.sample))?;
    std::fs::write(out.join("lr_summary.txt"), &sum)?;
    Ok(sum)
}
