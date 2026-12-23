//! What a sample shows in one region: the mean depth of given bins and the reads of the junctions (a sashimi plot). Only the blocks that
//! overlap the region are read, so it is quick on a file left on disk (`Sjc::open`).
use crate::types::{flags, Level, LibType, ReadPolicy, Rec, Sjc, Tab};
use std::collections::BTreeMap;

/// One region of one sample.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Window {
    /// mean depth of each bin
    pub cov: Vec<f32>,
    /// junctions (start, end: the intron, 0-based half-open) with an end in the region, sorted; their reads
    pub junc: Vec<(u32, u32, u32)>,
}

impl ReadPolicy {
    /// Depth as a coverage plot shows it: fragments, unique primary alignments, any strand.
    pub fn coverage() -> ReadPolicy {
        ReadPolicy { level: Level::Fragment, allow: flags::INDEL | flags::CLIPPED | flags::NONPROPER, read_length: None, lib: LibType::Unstranded, pair_deny: 0, qual_deny: 0 }
    }
}

/// The reference named `chrom`, with or without "chr".
pub fn ref_of(s: &Sjc, chrom: &str) -> Option<u32> {
    let bare = |c: &str| c.strip_prefix("chr").unwrap_or(c).to_string();
    let c = bare(chrom);
    s.refs.iter().position(|(n, _)| bare(n) == c).map(|i| i as u32)
}

fn each<K: Rec>(tables: Vec<&Tab<K>>, r: u32, lo: i64, hi: i64, mut f: impl FnMut(&K, u32)) {
    let mut buf = Vec::new();
    for t in tables {
        for (b, k) in t.blocks().iter().enumerate() {
            if k.ref_id == r && k.lo < hi && k.hi > lo {
                t.decode_block(b, &mut buf);
                buf.iter().for_each(|(k, c)| f(k, *c));
            }
        }
    }
}

/// The bins between consecutive `edges` (ascending, at least two) of reference `r`.
pub fn window(s: &Sjc, r: u32, edges: &[u32]) -> Window {
    windows(s, r, edges, 1, |_| 1).pop().unwrap_or_default()
}

/// The same for `ng` groups of barcodes in one pass; `group_of` a barcode: 1 to `ng`, 0 = left out.
pub fn windows(s: &Sjc, r: u32, edges: &[u32], ng: usize, group_of: impl Fn(u32) -> u32) -> Vec<Window> {
    let (pol, n) = (ReadPolicy::coverage(), edges.len().saturating_sub(1));
    let (Some(&lo), Some(&hi)) = (edges.first(), edges.last()) else { return vec![Window::default(); ng] };
    let mut sum = vec![0f64; n * ng];
    let mut add = |g: usize, a: i64, b: i64, c: u32| {
        let sum = &mut sum[g * n..(g + 1) * n];
        let (a, b) = (a.max(lo as i64), b.min(hi as i64));
        let mut i = edges.partition_point(|&e| e as i64 <= a).saturating_sub(1);
        while i < n && (edges[i] as i64) < b {
            sum[i] += (b.min(edges[i + 1] as i64) - a.max(edges[i] as i64)).max(0) as f64 * c as f64;
            i += 1;
        }
    };
    let mut junc: Vec<BTreeMap<(u32, u32), u32>> = vec![BTreeMap::new(); ng];
    let group = |bc: u32| (group_of(bc) as usize).checked_sub(1);
    let inside = |x: u32| x >= lo && x <= hi;
    each(pol.splice_tables(s), r, lo as i64, hi as i64, |k, c| {
        let Some(g) = group(k.bc).filter(|_| pol.splice(k).is_some()) else { return };
        k.blocks().into_iter().for_each(|(a, b)| add(g, a, b, c));
        for &(a, b) in k.j.iter().filter(|x| inside(x.0) || inside(x.1)) {
            *junc[g].entry((a, b)).or_default() += c;
        }
    });
    each(pol.exon_tables(s), r, lo as i64, hi as i64, |k, c| {
        if let Some(g) = group(k.bc).filter(|_| pol.exon(k).is_some()) {
            add(g, k.start0 as i64, k.end0(), c);
        }
    });
    junc.into_iter()
        .enumerate()
        .map(|(g, j)| {
            let cov = sum[g * n..(g + 1) * n].iter().zip(edges.windows(2)).map(|(x, e)| (x / (e[1] - e[0]).max(1) as f64) as f32).collect();
            Window { cov, junc: j.into_iter().map(|((a, b), c)| (a, b, c)).collect() }
        })
        .collect()
}
