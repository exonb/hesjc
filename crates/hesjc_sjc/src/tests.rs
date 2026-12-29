//! Tests of the file: tables, header, index, appends, alleles and links written and read back.
use crate::index::MAGIC;
use crate::types::*;
use crate::types::{Indel, LKey, MERGED_CLIP};

fn sp(ref_id: u32, ori: u8, xs: u8, js: u32) -> (SpKey, u32) {
    (SpKey { ref_id, ori, xs, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, l: 50, r: 50, j: vec![(js, js + 300), (js + 400, js + 900)].into(), bc: 0, ind: None }, 3)
}
fn ex(ref_id: u32, start0: u32) -> (ExKey, u32) {
    (ExKey { ref_id, ori: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0, alen: 100, bc: 0, net: 0 }, 2)
}

fn small() -> Sjc {
    let mut s = Sjc { sample: "S1".into(), paired: true, bam_fp: 7, opts_fp: 9, refs: vec![("1".into(), 1000), ("2".into(), 2000), ("3".into(), 500)], ..Default::default() };
    s.set_tables(
        vec![sp(0, 1, 1, 100), sp(0, 1, 2, 5000), sp(2, 2, 1, 10), sp(2, 0, 1, 90)],
        vec![ex(0, 5), ex(0, 90), ex(2, 7)],
        vec![sp(1, 1, 1, 40)],
        vec![],
    );
    // a mate with an unmapped mate keeps its pair bits; the file says whether they are meaningful
    s.pair_info = true;
    let mut sp1 = s.splice.iter().collect::<Vec<_>>();
    sp1[0].0.pair = pair::MATE_UNMAPPED;
    let mut sx = s.exon.iter().collect::<Vec<_>>();
    sx[1].0.pair = pair::MATE_OTHER_REF;
    s.set_tables(sp1, sx, s.fsplice.iter().collect(), vec![]);
    s
}

fn same_tabs(a: &Sjc, b: &Sjc) -> bool {
    let sp = |x: &Tab<SpKey>, y: &Tab<SpKey>| x.iter().collect::<Vec<_>>() == y.iter().collect::<Vec<_>>();
    let ex = |x: &Tab<ExKey>, y: &Tab<ExKey>| x.iter().collect::<Vec<_>>() == y.iter().collect::<Vec<_>>();
    sp(&a.splice, &b.splice) && ex(&a.exon, &b.exon) && sp(&a.fsplice, &b.fsplice) && ex(&a.fexon, &b.fexon) && sp(a.fpair(), b.fpair()) && ex(&a.fpair_ex, &b.fpair_ex) && a.fpair_info == b.fpair_info
}

#[test]
fn roundtrip_memory_file_and_lazy() {
    let s = small();
    let z = s.to_bytes().unwrap();
    assert_eq!(z[..8], MAGIC);
    let t = Sjc::via_file(&z);
    assert!(t.pair_info && same_tabs(&s, &t));
    assert_eq!(t.splice.iter().filter(|(k, _)| k.pair == pair::MATE_UNMAPPED).count(), 1);
    assert_eq!(t.exon.iter().filter(|(k, _)| k.pair == pair::MATE_OTHER_REF).count(), 1);
    assert_eq!((t.sample.as_str(), t.paired, t.bam_fp, t.opts_fp), ("S1", true, 7, 9));
    assert_eq!(t.refs, s.refs);
    assert_eq!(t.fexon.len(), 0);
    // (ori,xs): (1,1) agrees, (1,2) and (2,1) disagree, ori 0 is skipped; 3 reads each
    assert_eq!((s.strand_counts(), t.strand_counts(), t.strand_hdr), ((3, 6), (3, 6), Some((3, 6))));
    assert!(t.meta.contains("reads:") && t.meta.contains("paired_share"));
    let p = std::env::temp_dir().join(format!("hesjc_file_{}.sjc", std::process::id()));
    s.write(&p).unwrap();
    assert_eq!(Sjc::version(&p), Some(VERSION));
    let r = Sjc::read(&p).unwrap();
    assert!(same_tabs(&s, &r) && !r.splice.on_disk());
    {
        let o = Sjc::open(&p).unwrap();
        assert!(o.splice.on_disk() && same_tabs(&r, &o));
        for i in 0..4u32 {
            assert_eq!(r.splice.iter_ref(i).collect::<Vec<_>>(), o.splice.iter_ref(i).collect::<Vec<_>>());
            assert_eq!(r.exon.iter_ref(i).collect::<Vec<_>>(), o.exon.iter_ref(i).collect::<Vec<_>>());
        }
        assert_eq!((o.sample.as_str(), o.bam_fp, o.refs.len(), o.pair_info), ("S1", 7, 3, true));
        // a file read lazily is written again with the same tables
        let again = Sjc::via_file(&o.to_bytes().unwrap());
        assert!(same_tabs(&s, &again));
    }
    assert_eq!(Sjc::peek_fps(&p), Some((7, 9)));
    assert_eq!(Sjc::peek_strand(&p), Some((3, 6)));
    assert!(Sjc::newer_than_us(&p).is_none());
    // metadata: a section set later is kept, `scan` / `reads` are made again
    Sjc::set_meta(&p, "qc.rin", "8.5").unwrap();
    let m = Sjc::read(&p).unwrap();
    assert!(same_tabs(&s, &m));
    let v: he_yml::Value = he_yml::yml::from_str(&m.meta).unwrap();
    assert_eq!(v.get("qc").and_then(|x| x.get("rin")).and_then(|x| x.as_f64()), Some(8.5));
    assert!(v.get("scan").is_some() && v.get("reads").is_some());
    // appended, not rewritten: a second value adds about the text and the index, both values are there
    let before = std::fs::metadata(&p).unwrap().len();
    Sjc::set_meta(&p, "qc.tin", "61").unwrap();
    let grew = std::fs::metadata(&p).unwrap().len() - before;
    let m2 = Sjc::open(&p).unwrap();
    let v2: he_yml::Value = he_yml::yml::from_str(&m2.meta).unwrap();
    assert_eq!(v2.get("qc").and_then(|x| x.get("rin")).and_then(|x| x.as_f64()), Some(8.5));
    assert_eq!(v2.get("qc").and_then(|x| x.get("tin")).and_then(|x| x.as_i64()), Some(61));
    assert!(grew < 4096 + m2.meta.len() as u64 && same_tabs(&s, &m2));
    assert!(Sjc::set_meta(&p, "scan.x", "1").is_err());
    let _ = std::fs::remove_file(&p);
}

#[test]
fn blocks_of_many_patterns() {
    // patterns over several references and blocks: chains repeating and new, several junctions, mixed flags and counts
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = |m: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x % m
    };
    let (mut sp_v, mut ex_v) = (Vec::new(), Vec::new());
    for r in 0..5u32 {
        let mut js = 1000u32;
        for _ in 0..3000 {
            js += rnd(50) as u32;
            let nj = 1 + rnd(3) as usize;
            let mut j = Vec::new();
            let mut a = js;
            for _ in 0..nj {
                let b = a + 60 + rnd(5000) as u32;
                j.push((a, b));
                a = b + 20 + rnd(300) as u32;
            }
            for _ in 0..1 + rnd(3) {
                let mut k = SpKey { ref_id: r, ori: rnd(3) as u8, xs: rnd(3) as u8, flags: [0, 2, 64][rnd(3) as usize], pair: rnd(2) as u8, qual: 0, clip: [0, 0, 5, MERGED_CLIP][rnd(4) as usize], lclip: 0, tail: 0, l: 1 + rnd(150) as u32, r: 1 + rnd(150) as u32, j: j.clone().into(), bc: 0, ind: None };
                // clip sides (v11): only clipped patterns carry them, a merged fragment its mates' tails alone
                if k.flags == 64 {
                    k.lclip = if k.clip == MERGED_CLIP { 0 } else { rnd(k.clip as u64 + 1) as u16 };
                    k.tail = rnd(4) as u8;
                }
                sp_v.push((k, 1 + rnd(4) as u32 * rnd(2) as u32 * 100));
            }
        }
        let mut st = 0u32;
        for _ in 0..20_000 {
            st += rnd(30) as u32;
            ex_v.push((ExKey { ref_id: r, ori: 1 + rnd(2) as u8, flags: [0, 1, 2][rnd(3) as usize], pair: 0, qual: 0, clip: [0, 0, 0, 7][rnd(4) as usize], lclip: 0, tail: 0, start0: st, alen: [150, 150, 150, 1 + rnd(150)][rnd(4) as usize] as u32, bc: 0, net: 0 }, 1 + rnd(2) as u32 * rnd(1000) as u32));
        }
    }
    let mut s = Sjc { sample: "R".into(), refs: (0..5).map(|i| (format!("c{i}"), 1 << 30)).collect(), ..Default::default() };
    s.set_tables(sp_v.clone(), ex_v.clone(), sp_v[..500].to_vec(), ex_v[..700].to_vec());
    let t = Sjc::via_file(&s.to_bytes().unwrap());
    assert!(same_tabs(&s, &t));
    assert!(t.splice.len() == s.splice.len() && t.splice.nblocks() >= 5 && t.exon.nblocks() > 10);
}

/// The pair section: written with the file or added to it (same tables, the four tables untouched, `append_meta` after it
/// keeps it, replacing needs `force`); a file without it reads with empty pair tables
#[test]
fn pair_section_written_or_appended() {
    let s = small();
    assert!(!s.has_pairs());
    let t = Sjc::via_file(&s.to_bytes().unwrap());
    assert!(same_tabs(&s, &t) && !t.has_pairs() && t.fpair().is_empty() && t.fpair_ex.is_empty());
    assert!(t.meta.contains("pairs: not recorded"));
    let mut w = small();
    w.set_pairs(vec![sp(0, 1, 0, 700)], vec![ex(2, 40), ex(0, 3)]);
    let t = Sjc::via_file(&w.to_bytes().unwrap());
    assert!(same_tabs(&w, &t) && t.has_pairs() && t.fpair_ex.len() == 2 && t.meta.contains("pairs: recorded"));
    // the file of `s` with the pair section of `w` appended reads as `w`
    let p = std::env::temp_dir().join(format!("hesjc_pairs_{}.sjc", std::process::id()));
    s.write(&p).unwrap();
    let before = std::fs::read(&p).unwrap();
    Sjc::append_pairs(&p, &w, false).unwrap();
    let after = std::fs::read(&p).unwrap();
    // the header and the blocks of the four tables are copied as bytes: the file up to the old index is unchanged
    let io = u64::from_le_bytes(before[before.len() - 16..before.len() - 8].try_into().unwrap()) as usize;
    assert_eq!(&after[..io], &before[..io]);
    for r in [Sjc::read(&p).unwrap(), Sjc::open(&p).unwrap()] {
        assert!(same_tabs(&w, &r) && r.has_pairs());
        let v: he_yml::Value = he_yml::yml::from_str(&r.meta).unwrap();
        assert_eq!(v.get("scan").and_then(|x| x.get("pairs")).and_then(|x| x.as_str()), Some("recorded"));
    }
    Sjc::set_meta(&p, "qc.rin", "7").unwrap();
    let r = Sjc::open(&p).unwrap();
    assert!(same_tabs(&w, &r) && r.meta.contains("rin") && r.meta.contains("pairs: recorded"));
    drop(r);
    assert!(Sjc::append_pairs(&p, &w, false).is_err());
    let mut x = small();
    x.set_pairs(vec![], vec![ex(1, 9)]);
    Sjc::append_pairs(&p, &x, true).unwrap();
    let r = Sjc::read(&p).unwrap();
    assert!(same_tabs(&x, &r) && r.meta.contains("rin"));
    let _ = std::fs::remove_file(&p);
}

/// The indels of some patterns (anchors to the nearest insertion / deletion, net bases) survive a write and a read, in
/// blocks with and without them
#[test]
fn indel_roundtrip() {
    let mut sp: Vec<(SpKey, u32)> = Vec::new();
    let mut ex: Vec<(ExKey, u32)> = Vec::new();
    for i in 0..5000u32 {
        let js = 1000 + i * 37;
        let j = if i % 3 == 0 { vec![(js, js + 200), (js + 260, js + 900)] } else { vec![(js, js + 200)] };
        let ind = (i % 7 == 0 && i < 4000).then(|| Box::new(Indel { net: (i % 5) as i16 - 2, cut: j.iter().enumerate().map(|(w, _)| (1 + (i % 9) as u16, 3 + w as u16, -(w as i16))).collect() }));
        sp.push((SpKey { ref_id: 0, ori: 1, xs: 0, flags: ind.is_some() as u8, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, l: 40, r: 60, j: j.into(), bc: 0, ind }, 1 + i % 4));
        ex.push((ExKey { ref_id: 0, ori: 1, flags: (i % 11 == 0) as u8, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: js, alen: 150, bc: 0, net: if i % 11 == 0 && i < 4000 { -3 } else { 0 } }, 2));
    }
    let mut s = Sjc { sample: "S".into(), refs: vec![("1".into(), 1_000_000)], ..Default::default() };
    s.set_tables(sp.clone(), ex.clone(), vec![], vec![]);
    let t = Sjc::via_file(&s.to_bytes().unwrap());
    assert!(same_tabs(&s, &t));
    let k = t.splice.iter().find(|(k, _)| k.j.len() == 2 && k.ind.is_some()).unwrap().0;
    assert_eq!(k.anchors_contig(1).1, 4);
    assert_eq!(k.total_len(), 100 + 60 + k.ind.as_ref().unwrap().net as i64);
    // the block spans come back from the index, the same as when the table was built
    let spans = |x: &Tab<SpKey>| x.blocks().iter().map(|b| (b.ref_id, b.lo, b.hi)).collect::<Vec<_>>();
    assert_eq!(spans(&t.splice), spans(&s.splice));
    assert!(t.splice.blocks().iter().all(|b| b.lo <= b.hi));
}

fn site(ref_id: u32, pos: u32, refb: u8, n: [u32; 4]) -> (Site, u32) {
    let s = Site { ref_id, pos, refb, n };
    (s, s.depth())
}

/// The allele table and the links: written, read whole and lazily, written again to the same bytes; a file without them
#[test]
fn alleles_and_links_round_trip() {
    let _g = hesjc_util::build_info::test_lock();
    let sites: Vec<(Site, u32)> = (0..70_000u32).map(|i| site(i / 50_000, i * 7 + 3, (i % 4) as u8, [i % 5, 1, 2, i % 3])).collect();
    let spec = AlleleSpec { fasta: "g.fa".into(), ref_fp: 42, min_q: 20, trim: 3, min_alt: 2, bases: 1000, mismatches: 9 };
    let mut links: Vec<(Link, u32)> = Vec::new();
    for (i, (st, _)) in sites.iter().enumerate().step_by(7000) {
        for k in 0..3u32 {
            let key = LKey { ori: 1, xs: (k % 2) as u8, flags: 0, pair: 0, qual: 0, clip: 0, blocks: vec![(st.pos.saturating_sub(50) + k, st.pos + 20), (st.pos + 900, st.pos + 950)], bc: 0 };
            links.push((Link { ref_id: st.ref_id, pos: st.pos, base: k as u8 + 1, key }, i as u32 + k + 1));
        }
    }
    let s = Sjc { sample: "x".into(), refs: vec![("1".into(), 1_000_000), ("2".into(), 1_000_000)], alleles: Some((spec.clone(), Tab::from_slice(&sites))), links: Some(Tab::from_slice(&links)), ..Default::default() };
    let b = s.to_bytes().unwrap();
    let r = Sjc::via_file(&b);
    let (rs, rt) = r.alleles.as_ref().unwrap();
    assert_eq!(*rs, spec);
    assert_eq!(rt.iter().collect::<Vec<_>>(), sites);
    assert_eq!(rt.iter_ref(1).collect::<Vec<_>>(), sites[50_000..].to_vec());
    assert_eq!(r.links.as_ref().unwrap().iter().collect::<Vec<_>>(), links);
    let p = std::env::temp_dir().join(format!("hesjc_allele_{}.sjc", std::process::id()));
    s.write(&p).unwrap();
    let o = Sjc::open(&p).unwrap();
    assert_eq!(o.alleles.as_ref().unwrap().1.iter().collect::<Vec<_>>(), sites);
    assert_eq!(o.to_bytes().unwrap(), b);
    assert!(Sjc::peek(&p).unwrap().alleles.is_some());
    let s0 = Sjc { alleles: None, links: None, ..s.clone() };
    let r0 = Sjc::via_file(&s0.to_bytes().unwrap());
    assert!(r0.alleles.is_none() && r0.links.is_none());
    std::fs::remove_file(&p).ok();
}

/// The pairs as links to the mates: mates that share a place and differ in their clip, a pair seen several times, pairs of spliced
/// mates, one whose mates are not in the tables; read back whole and by reference
#[test]
fn pairs_are_links_to_mates() {
    let mut seed = 7u64;
    let mut rnd = |n: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) % n
    };
    let (mut sps, mut exs, mut prs) = (std::collections::BTreeMap::new(), std::collections::BTreeMap::new(), std::collections::BTreeMap::new());
    let m0 = ExKey { ref_id: 0, ori: 1, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: 0, alen: 75, bc: 0, net: 0 };
    for i in 0..20_000u32 {
        let r = i % 3;
        let ori = 1 + rnd(2) as u8;
        let a = 1000 + rnd(20_000) as u32;
        let clip = [0u16, 0, 0, 5][rnd(4) as usize];
        let fl = if clip > 0 { flags::CLIPPED } else { 0 };
        let left = ExKey { ref_id: r, ori, start0: a, alen: 75 - clip as u32, clip, lclip: 0, tail: 0, flags: fl, ..m0.clone() };
        let b = left.end0() as u32 + 1 + rnd(300) as u32;
        exs.entry(format!("{left:?}")).or_insert((left.clone(), 0)).1 += 1u32;
        let k = SpKey { ref_id: r, ori, xs: 0, flags: fl, pair: 0, qual: 0, clip: MERGED_CLIP, lclip: 0, tail: 0, l: left.alen, r: 75, j: vec![(left.end0() as u32, b)].into(), bc: 0, ind: None };
        let k = if i % 4 == 0 {
            // a spliced right mate
            let s = SpKey { xs: 1, flags: 0, clip: 0, lclip: 0, tail: 0, l: 40, r: 35, j: vec![(b + 40, b + 900)].into(), ..k.clone() };
            sps.entry(format!("{s:?}")).or_insert((s, 0)).1 += 1u32;
            SpKey { xs: 1, r: 35, j: vec![k.j[0], (b + 40, b + 900)].into(), ..k }
        } else {
            let right = ExKey { ref_id: r, ori, start0: b, ..m0.clone() };
            exs.entry(format!("{right:?}")).or_insert((right, 0)).1 += 1;
            k
        };
        prs.entry(format!("{k:?}")).or_insert((k, 0)).1 += 1u32;
    }
    let odd = SpKey { ref_id: 1, ori: 1, xs: 2, flags: 0, pair: 0, qual: 0, clip: MERGED_CLIP, lclip: 0, tail: 0, l: 7, r: 9, j: vec![(500, 600)].into(), bc: 0, ind: None };
    prs.insert("odd".into(), (odd, 3));
    let mut s = Sjc { sample: "P".into(), refs: (0..3).map(|i| (format!("c{i}"), 1 << 30)).collect(), ..Default::default() };
    s.set_tables(sps.into_values().collect(), exs.into_values().collect(), vec![], vec![]);
    s.set_pairs(prs.into_values().collect(), vec![]);
    let t = Sjc::via_file(&s.to_bytes().unwrap());
    let n: usize = t.pairs.links.blocks.iter().map(|b| b.n).sum();
    assert!(n > 10_000 && t.pairs.rest.len() < s.fpair().len() / 10, "{n} links, {} left over", t.pairs.rest.len());
    for r in 0..3 {
        assert!(t.fpair_of(r).iter().eq(s.fpair().iter_ref(r)));
    }
    assert!(same_tabs(&s, &t));
}
