//! Classification of explanations: types, mate labels, shared microexons, text formats.

use crate::genome::*;
use crate::loci::*;
use crate::search::*;

/// Junction annotation status per pair of consecutive blocks: (left end annotated, right end annotated,
/// intron annotated); an indel between them counts as annotated (no splice site there).
pub(crate) fn junctions(an: &Annot, e: &Expl) -> Vec<(bool, bool, bool)> {
    let gi = e.gene.unwrap_or(0);
    e.blocks
        .windows(2)
        .map(|w| {
            if !is_jx(&w[0], &w[1]) {
                return (true, true, true);
            }
            let (x, y) = (w[0].g + w[0].len as u32, w[1].g);
            (an.is_l(gi, x), an.is_r(gi, y), an.introns.contains(&(((x as u64) << 32) | y as u64)))
        })
        .collect()
}

/// Internal blocks with a novel end: (block index, is microexon: len <= max_me and inside the
/// gene's introns, i.e. overlapping no annotated exon of the gene).
pub(crate) fn novel_internal(an: &Annot, e: &Expl, max_me: usize) -> Vec<(usize, bool)> {
    let j = junctions(an, e);
    let gi = e.gene.unwrap_or(0);
    (1..e.blocks.len().saturating_sub(1))
        .filter(|&i| !j[i - 1].1 || !j[i].0)
        .map(|i| {
            let b = e.blocks[i];
            (i, b.len as usize <= max_me && !an.in_exon(gi, b.g, b.g + b.len as u32))
        })
        .collect()
}

/// short internal novel blocks overlapping an annotated exon (alternative splice sites)
pub(crate) fn alt_internal(an: &Annot, e: &Expl, max_me: usize) -> bool {
    let gi = e.gene.unwrap_or(0);
    novel_internal(an, e, max_me).iter().any(|&(i, me)| {
        let b = e.blocks[i];
        !me && b.len as usize <= max_me && an.in_exon(gi, b.g, b.g + b.len as u32)
    })
}

/// ctg | known (all introns annotated) | combo (annotated ends, new pairing) | nsite (novel splice
/// site at a terminal block) | me (internal novel block <= max_me) | nexon (longer internal novel block)
/// | frag (contains weak blocks, see weak_blocks) | alt (short novel internal block overlapping an
/// annotated exon: alternative splice site; a microexon must lie in the introns)
pub fn expl_type(an: &Annot, e: &Expl, max_me: usize) -> &'static str {
    if !e.blocks.windows(2).any(|w| is_jx(&w[0], &w[1])) {
        return "ctg";
    }
    if weak_blocks(e) > 0 {
        return "frag";
    }
    let ni = novel_internal(an, e, max_me);
    if ni.iter().any(|x| x.1) {
        return "me";
    }
    if alt_internal(an, e, max_me) {
        return "alt";
    }
    if !ni.is_empty() {
        return "nexon";
    }
    let j = junctions(an, e);
    if j.iter().all(|x| x.2) {
        "known"
    } else if j.iter().all(|x| x.0 && x.1) {
        "combo"
    } else {
        "nsite"
    }
}

pub fn mate_label(an: &Annot, m: &MateResult, max_me: usize) -> String {
    if m.has_n {
        return "hasN".into();
    }
    if m.short {
        return "short".into();
    }
    if m.expl.is_empty() {
        return if m.overflow { "overflow".into() } else if m.repeat_skipped { "repeat_skipped".into() } else { "none".into() };
    }
    let mut types: Vec<&str> = m.expl.iter().map(|e| expl_type(an, e, max_me)).collect();
    types.sort();
    types.dedup();
    let mult = if m.expl.len() == 1 { "uniq" } else { "multi" };
    let mut s = format!("{}.{mult}", types.join("+"));
    if types == ["ctg"] {
        let inl = m.expl.iter().filter(|e| an.in_locus(e.blocks[0].g)).count();
        s.push_str(if inl == m.expl.len() { ".in" } else if inl == 0 { ".out" } else { ".inout" });
    }
    if m.loose {
        s.push_str(if m.wide { ".wide" } else { ".loose" });
    } else if m.tier {
        if m.expl.iter().any(|e| (e.mm.is_some() || e.xmm > 0) && !has_indel(&e.blocks)) {
            s.push_str(".mm");
        }
        if m.expl.iter().any(|e| has_indel(&e.blocks)) {
            s.push_str(".indel");
        }
        if m.expl.iter().any(|e| {
            let l = e.blocks[e.blocks.len() - 1];
            e.blocks[0].q > 0 || l.q + l.len < m.n
        }) {
            s.push_str(".clip");
        }
    }
    if m.overflow || m.repeat_skipped {
        s.push_str(".partial");
    }
    s
}

/// A microexon present in every explanation of a mate.
#[derive(Clone, Copy, Debug)]
pub struct SharedMe {
    pub g: u32,
    pub len: u16,
    /// shorter of the two blocks next to the microexon, minimum over all explanations
    pub anchor: usize,
    pub gene: Option<u32>,
    /// end of the upstream block and start of the downstream block (genome), from the first explanation
    pub up: u32,
    pub down: u32,
}

/// Microexons (internal novel blocks <= max_me) present in every explanation.
pub fn shared_me(an: &Annot, m: &MateResult, max_me: usize, n: usize) -> Vec<SharedMe> {
    if m.expl.is_empty() || m.overflow {
        return vec![];
    }
    let sets: Vec<Vec<SharedMe>> = m
        .expl
        .iter()
        .map(|e| {
            let l = e.blocks[e.blocks.len() - 1];
            let clipped = e.blocks[0].q > 0 || (l.q + l.len) as usize != n;
            let near_mm = |i: usize| {
                e.mm.is_some_and(|p| {
                    let (a, z) = (e.blocks[i - 1].q, e.blocks[i + 1].q + e.blocks[i + 1].len);
                    a <= p && p < z
                })
            };
            // evidence only from exact, unclipped explanations (an indel near a junction can pose as a
            // short block)
            if clipped || weak_blocks(e) > 0 || has_indel(&e.blocks) {
                return vec![];
            }
            novel_internal(an, e, max_me)
                .into_iter()
                .filter(|x| x.1 && !near_mm(x.0))
                .map(|(i, _)| {
                    let b = e.blocks[i];
                    let (p, nx) = (e.blocks[i - 1], e.blocks[i + 1]);
                    SharedMe {
                        g: b.g,
                        len: b.len,
                        // the two blocks next to the microexon
                        anchor: (p.len as usize).min(nx.len as usize),
                        gene: e.gene,
                        up: p.g + p.len as u32,
                        down: nx.g,
                    }
                })
                .collect()
        })
        .collect();
    let mut out: Vec<SharedMe> = vec![];
    for x in &sets[0] {
        if out.iter().any(|y| y.g == x.g && y.len == x.len) {
            continue;
        }
        let mut best = *x;
        let ok = sets.iter().all(|st| match st.iter().filter(|y| y.g == x.g && y.len == x.len).map(|y| y.anchor).min() {
            Some(a) => {
                best.anchor = best.anchor.min(a);
                true
            }
            None => false,
        });
        if ok {
            out.push(best);
        }
    }
    out.sort_by_key(|x| (x.g, x.len));
    out
}

/// Number of distinct genome places of a mate: the longest block of each explanation, overlapping
/// longest blocks counted once. 0 when unexplained.
pub fn core_loci(m: &MateResult) -> usize {
    let mut v: Vec<(u32, u32)> = m
        .expl
        .iter()
        .map(|e| {
            let b = e.blocks.iter().max_by_key(|b| b.len).unwrap();
            (b.g, b.g + b.len as u32)
        })
        .collect();
    v.sort_unstable();
    let mut n = 0;
    let mut end = 0u32;
    for (s, e) in v {
        if n == 0 || s >= end {
            n += 1;
            end = e;
        } else {
            end = end.max(e);
        }
    }
    n
}

pub fn fmt_shared(r: &Ref, v: &[SharedMe]) -> String {
    if v.is_empty() {
        return ".".into();
    }
    v.iter()
        .map(|x| {
            let (ci, p) = r.ix.locate(x.g as u64);
            format!("{}:{}-{}@{}", r.ix.meta.contigs[ci].name, p + 1, p + x.len as u64, x.anchor)
        })
        .collect::<Vec<_>>()
        .join(",")
}

pub fn fmt_expl(r: &Ref, an: &Annot, e: &Expl, max_me: usize, n: usize) -> String {
    let (ci, p) = r.ix.locate(e.blocks[0].g as u64);
    let mut cig = String::new();
    if e.blocks[0].q > 0 {
        cig.push_str(&format!("{}S", e.blocks[0].q));
    }
    let indel = has_indel(&e.blocks);
    for (i, b) in e.blocks.iter().enumerate() {
        if i > 0 {
            let prev = e.blocks[i - 1];
            let (gg, qg) = (b.g - (prev.g + prev.len as u32), b.q - (prev.q + prev.len));
            if is_jx(&prev, b) {
                cig.push_str(&format!("{gg}N"));
            } else if qg > 0 {
                cig.push_str(&format!("{qg}I"));
            } else {
                cig.push_str(&format!("{gg}D"));
            }
        }
        match e.mm.filter(|_| !indel).map(|x| x as usize).filter(|&x| x >= b.q as usize && x < (b.q + b.len) as usize) {
            Some(x) => {
                let (a, z) = (x - b.q as usize, (b.q + b.len) as usize - x - 1);
                if a > 0 {
                    cig.push_str(&format!("{a}M"));
                }
                cig.push_str("1X");
                if z > 0 {
                    cig.push_str(&format!("{z}M"));
                }
            }
            None => cig.push_str(&format!("{}M", b.len)),
        }
    }
    let last = e.blocks[e.blocks.len() - 1];
    if ((last.q + last.len) as usize) < n {
        cig.push_str(&format!("{}S", n - (last.q + last.len) as usize));
    }
    let mes: Vec<String> = novel_internal(an, e, max_me)
        .into_iter()
        .map(|(i, _)| {
            let (_, mp) = r.ix.locate(e.blocks[i].g as u64);
            format!("{}-{}", mp + 1, mp + e.blocks[i].len as u64)
        })
        .collect();
    let gene = e.gene.map(|g| an.genes[g as usize].name.as_str()).unwrap_or(".");
    format!(
        "{}:{}:{}:{}:{}:{}:{}",
        r.ix.meta.contigs[ci].name,
        p + 1,
        cig,
        if e.rc { '-' } else { '+' },
        gene,
        {
            let alts: u32 = e.blocks.iter().map(|b| b.alts).max().unwrap_or(1);
            if alts > 1 { format!("{}~{alts}", expl_type(an, e, max_me)) } else { expl_type(an, e, max_me).to_string() }
        },
        if mes.is_empty() { ".".to_string() } else { mes.join(",") }
    )
}
