//! Check the allele links of a scan: `linkcheck ON.sjc OFF.sjc`.
//! 1. ON without its links has the bytes of OFF (same tables, same allele table).
//! 2. At every linked site, each pattern's linked reads do not exceed the reads of its table keys covering the site.
//! 3. Per site, linked non-reference reads of the clean patterns against the alt bases of the allele table.
use hesjc_core::indexer::sjc::{self, covers, flags, LKey};
use std::collections::HashMap;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let on = sjc::read(std::path::Path::new(&a[1]))?;
    let off = sjc::read(std::path::Path::new(&a[2]))?;
    let mut stripped = on.clone();
    stripped.links = None;
    let (x, y) = (stripped.to_bytes()?, off.to_bytes()?);
    println!("1. without links == off: {} ({} vs {} bytes; on file {} bytes)", x == y, x.len(), y.len(), on.to_bytes()?.len());
    let links: Vec<(sjc::Link, u32)> = on.links.as_ref().expect("no links").iter().collect();
    let al = on.alleles.as_ref().unwrap();
    let trim = al.0.trim as u32;
    println!("links {} at {} sites", links.len(), { let mut s: Vec<_> = links.iter().map(|(l, _)| (l.ref_id, l.pos)).collect(); s.dedup(); s.len() });
    // table reads per reduced key, only for the keys that have links
    let strip = !(flags::MERGED | flags::INCONS);
    let mut want: HashMap<(u32, LKey), u64> = HashMap::new();
    for (l, _) in &links {
        let mut k = l.key.clone();
        k.flags &= strip;
        want.insert((l.ref_id, k), 0);
    }
    for (k, c) in on.splice.iter() {
        let mut b = Vec::with_capacity(k.j.len() + 1);
        let mut s = (k.j[0].0 - k.l) as u32;
        for j in &k.j {
            b.push((s, j.0));
            s = j.1;
        }
        b.push((s, s + k.r));
        let lk = LKey { ori: k.ori, xs: k.xs, flags: k.flags & strip, pair: k.pair, qual: k.qual, clip: k.clip, blocks: b, bc: k.bc };
        if let Some(v) = want.get_mut(&(k.ref_id, lk)) {
            *v += c as u64;
        }
    }
    for (k, c) in on.exon.iter() {
        let lk = LKey { ori: k.ori, xs: 0, flags: k.flags & strip, pair: k.pair, qual: k.qual, clip: k.clip, blocks: vec![(k.start0, k.start0 + k.alen)], bc: k.bc };
        if let Some(v) = want.get_mut(&(k.ref_id, lk)) {
            *v += c as u64;
        }
    }
    let missing = want.values().filter(|&&v| v == 0).count();
    // linked reads per (site, key) against the key's covering reads
    let mut per: HashMap<(u32, u32, LKey), u64> = HashMap::new();
    let mut not_cov = 0usize;
    for (l, n) in &links {
        if !covers(&l.key.blocks, l.pos, trim) {
            not_cov += 1;
        }
        let mut k = l.key.clone();
        k.flags &= strip;
        *per.entry((l.ref_id, l.pos, k)).or_default() += *n as u64;
    }
    let mut over = 0usize;
    let (mut refr, mut altr) = (0u64, 0u64);
    for ((r, _p, k), n) in &per {
        let c = want[&(*r, k.clone())];
        if *n > c {
            over += 1;
        }
        refr += c.saturating_sub(*n);
    }
    for (_, n) in &links {
        altr += *n as u64;
    }
    println!("2. keys without table reads {missing}, links outside the covered part {not_cov}, (site, key) with more links than reads {over}");
    println!("   derived: ref (with low-quality bases) {refr}, alt {altr}");
    // 3. clean patterns (no multi / secondary / supplementary) vs allele table alt
    let bad = flags::MULTI | flags::SECONDARY | flags::SUPPL;
    let mut lalt: HashMap<(u32, u32), u64> = HashMap::new();
    for (l, n) in &links {
        if l.key.flags & bad == 0 {
            *lalt.entry((l.ref_id, l.pos)).or_default() += *n as u64;
        }
    }
    let sites: Vec<sjc::Site> = al.1.iter().map(|x| x.0).collect();
    let (mut lo, mut hi, mut eq, mut sum_t, mut sum_l) = (0, 0, 0, 0u64, 0u64);
    for s in &sites {
        let t = s.alt() as u64;
        let v = lalt.get(&(s.ref_id, s.pos)).copied().unwrap_or(0);
        sum_t += t;
        sum_l += v;
        match v.cmp(&t) {
            std::cmp::Ordering::Less => lo += 1,
            std::cmp::Ordering::Greater => hi += 1,
            _ => eq += 1,
        }
    }
    println!("3. sites {}: linked clean alt == table alt {eq}, below {lo}, above {hi}; totals linked {sum_l} table {sum_t}", sites.len());
    // 4. usable for allele-specific splicing: heterozygous-looking sites (depth >= 20, share 0.2-0.8) with linked alt reads on
    //    spliced patterns (>= 2 blocks) of the clean kind
    let het: std::collections::HashSet<(u32, u32)> = sites
        .iter()
        .filter(|s| s.depth() >= 20 && (0.2..=0.8).contains(&(s.alt() as f64 / s.depth() as f64)))
        .map(|s| (s.ref_id, s.pos))
        .collect();
    let mut sp: HashMap<(u32, u32), u64> = HashMap::new();
    for (l, n) in &links {
        if l.key.flags & bad == 0 && l.key.blocks.len() > 1 && het.contains(&(l.ref_id, l.pos)) {
            *sp.entry((l.ref_id, l.pos)).or_default() += *n as u64;
        }
    }
    let n5 = sp.values().filter(|&&v| v >= 5).count();
    println!("4. het sites {}: with spliced alt reads {} (>= 5 reads {n5})", het.len(), sp.len());
    Ok(())
}
