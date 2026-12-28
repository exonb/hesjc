//! The metadata of a `.sjc` (YAML, in the header or appended): `scan:` and `reads:` made from the file, the other sections kept.
use crate::types::{outcome, Sjc, ReadTally};
use anyhow::Result;

pub(crate) fn pairs_word(on: bool) -> &'static str {
    if on { "recorded" } else { "not recorded" }
}

/// The metadata text with `scan.pairs` set (the other values kept)
pub(crate) fn set_scan_pairs(meta: &str, on: bool) -> Result<String> {
    let mut m = match he_yml::yml::from_str::<he_yml::Value>(meta) {
        Ok(he_yml::Value::Mapping(m)) => m,
        _ => he_yml::Mapping::new(),
    };
    let v = he_yml::Value::String(pairs_word(on).into());
    match m.get_mut("scan").and_then(|x| x.as_mapping_mut()) {
        Some(sm) => {
            sm.insert(he_yml::Value::String("pairs".into()), v);
        }
        None => {
            let mut sm = he_yml::Mapping::new();
            sm.insert(he_yml::Value::String("pairs".into()), v);
            m.insert(he_yml::Value::String("scan".into()), he_yml::Value::Mapping(sm));
        }
    }
    Ok(he_yml::yml::to_string(&he_yml::Value::Mapping(m))?)
}

impl Sjc {
    /// The metadata of the file (YAML): `scan:` (the scan's fields) and `reads:` (what the tables show of the reads) made now, the
    /// other sections kept from `meta` (`bam:` the BAM header of the scan, `qc:` measures written later, ...).
    pub fn meta_text(&self) -> String {
        use std::fmt::Write as _;
        let mut t = String::from("scan:\n");
        let _ = writeln!(t, "  bam_fp: '{:016x}'", self.bam_fp);
        let _ = writeln!(t, "  opts_fp: '{:016x}'", self.opts_fp);
        let _ = writeln!(t, "  records: {}", self.stats.n_records);
        let _ = writeln!(t, "  paired_records: {}", self.stats.n_paired);
        let (agree, dis) = self.strand();
        let _ = writeln!(t, "  strand: {{agree: {agree}, disagree: {dis}}}");
        let _ = writeln!(t, "  indels: {}", if self.indel_info { "recorded" } else { "not recorded" });
        let _ = writeln!(t, "  quality: {}", if self.qual_info { "recorded" } else { "not recorded" });
        let _ = writeln!(t, "  clip_sides: {}", if self.clip_info { "recorded" } else { "not recorded" });
        let _ = writeln!(t, "  pairs: {}", pairs_word(self.fpair_info));
        t.push_str("  outcomes:\n");
        for (i, n) in self.stats.outcomes.iter().enumerate() {
            let _ = writeln!(t, "    {}: {}", outcome::NAMES[i], n);
        }
        t.push_str(&self.reads_meta());
        let rest = match he_yml::yml::from_str::<he_yml::Value>(&self.meta) {
            Ok(he_yml::Value::Mapping(mut m)) => {
                m.remove("scan");
                m.remove("reads");
                if m.is_empty() { String::new() } else { he_yml::yml::to_string(&he_yml::Value::Mapping(m)).unwrap_or_default() }
            }
            _ => String::new(),
        };
        t + &rest
    }

    /// `reads:` of the metadata: from the primary mate-level patterns (weighted by their reads) the read length (unclipped
    /// patterns without indels: aligned length), the spliced and multi-mapped shares; the fragment length of the merged pairs.
    /// Counted by the scan, or folded from the tables.
    fn reads_meta(&self) -> String {
        let folded;
        let (rt, ft) = match &self.tally {
            Some((r, f)) => (r, f),
            None => {
                folded = self.fold_tally();
                (&folded.0, &folded.1)
            }
        };
        let (sp, all, multi) = (rt.spliced, rt.all, rt.multi);
        let stats = |t: &ReadTally| -> String {
            let mut h: Vec<(i64, u64)> = t.len.iter().map(|(&l, &c)| (l, c)).collect();
            h.sort_unstable();
            let n: u64 = h.iter().map(|x| x.1).sum();
            if n == 0 {
                return "{}".into();
            }
            let mode = h.iter().max_by_key(|x| (x.1, std::cmp::Reverse(x.0))).map_or(0, |x| x.0);
            let mean = h.iter().map(|&(l, c)| l as f64 * c as f64).sum::<f64>() / n as f64;
            let (mut acc, mut med) = (0u64, 0i64);
            for &(l, c) in &h {
                acc += c;
                if acc * 2 >= n {
                    med = l;
                    break;
                }
            }
            let (lo, hi) = (h[0].0, h[h.len() - 1].0);
            format!("{{mode: {mode}, median: {med}, mean: {mean:.1}, min: {lo}, max: {hi}, n: {n}}}")
        };
        let share = |a: u64| if all > 0 { format!("{:.4}", a as f64 / all as f64) } else { "null".into() };
        let paired = if self.stats.n_records > 0 { format!("{:.4}", self.stats.n_paired as f64 / self.stats.n_records as f64) } else { "null".into() };
        format!(
            "reads:\n  paired_share: {paired}\n  read_length: {}\n  fragment_length_merged: {}\n  spliced_share: {}\n  multi_share: {}\n",
            stats(rt),
            stats(ft),
            share(sp),
            share(multi)
        )
    }

    /// The tallies of the mate-level and of the fragment tables, their blocks decoded.
    fn fold_tally(&self) -> (ReadTally, ReadTally) {
        let join = |mut a: ReadTally, b: ReadTally| {
            a.add(b);
            a
        };
        let ((mut r, re), (mut f, fe)) = he_par::join(
            || {
                he_par::join(
                    || self.splice.par_fold(ReadTally::default, |a, k, c| a.mate(k.flags, k.clip, k.total_len(), c, true), join),
                    || self.exon.par_fold(ReadTally::default, |a, k, c| a.mate(k.flags, k.clip, k.alen as i64, c, false), join),
                )
            },
            || {
                he_par::join(
                    || self.fsplice.par_fold(ReadTally::default, |a, k, c| a.frag(k.total_len(), c), join),
                    || self.fexon.par_fold(ReadTally::default, |a, k, c| a.frag(k.alen as i64, c), join),
                )
            },
        );
        r.add(re);
        f.add(fe);
        (r, f)
    }
}
