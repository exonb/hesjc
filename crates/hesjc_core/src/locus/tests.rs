use super::*;
use crate::indexer::sjc::{ExKey, LibType, Sjc, SpKey, Tab, MERGED_CLIP};

// exons E1 [100, 200), E2 [300, 350), E3 [500, 600); junctions a = E1-E2 (200, 300), b = E2-E3 (350, 500), skip c = (200, 500);
// a junction of another locus d = (10000, 10500)
const A: (i64, i64) = (200, 300);
const B: (i64, i64) = (350, 500);
const C: (i64, i64) = (200, 500);

fn sp(j: &[(u32, u32)], l: u32, r: u32, merged: bool) -> SpKey {
    SpKey { ref_id: 0, ori: 0, xs: 0, flags: 0, pair: 0, qual: 0, clip: if merged { MERGED_CLIP } else { 0 }, lclip: 0, tail: 0, l, r, j: j.to_vec(), bc: 0, ind: None }
}

fn ex(s: u32, len: u32) -> ExKey {
    ExKey { ref_id: 0, ori: 0, flags: 0, pair: 0, qual: 0, clip: 0, lclip: 0, tail: 0, start0: s, alen: len, bc: 0, net: 0 }
}

fn sample(name: &str, k: u32) -> Sjc {
    let splice = vec![
        // a alone (5), a + b in one read (3: an observation, counted once), the skip c (4), d (2)
        (sp(&[(200, 300)], 50, 40, false), 5 * k),
        (sp(&[(200, 300), (350, 500)], 50, 50, false), 3 * k),
        (sp(&[(200, 500)], 50, 50, false), 4 * k),
        (sp(&[(10000, 10500)], 50, 50, false), 2 * k),
    ];
    Sjc {
        sample: name.into(),
        refs: vec![("chr1".into(), 1_000_000)],
        splice: Tab::from_slice(&splice),
        // a read across the site 350 (the donor of E2): continues into the intron b (2)
        exon: Tab::from_slice(&[(ex(330, 50), 2 * k)]),
        // a merged mate pair using b (1)
        fsplice: Tab::from_slice(&[(sp(&[(350, 500)], 40, 60, true), k)]),
        fexon: Tab::default(),
        ..Default::default()
    }
}

fn set() -> LocusSet {
    let (s1, s2) = (sample("s1", 1), sample("s2", 2));
    // the reads of the example are few: no admission rule here (`filter` has its own tests)
    let mut p = LocusParams::new(LibType::Unstranded, 8);
    p.admit = JunctionFilter::none();
    sjcs__loci(&[&s1, &s2], &p, None, None)
}

fn locus_of(ls: &LocusSet, j: (i64, i64)) -> &Locus {
    ls.loci.iter().find(|l| l.junc_index(j).is_some()).expect("locus of the junction")
}

#[test]
fn loci_join_junctions_that_share_a_site() {
    let ls = set();
    assert_eq!(ls.loci.len(), 2);
    let l = locus_of(&ls, A);
    assert_eq!(l.juncs, vec![A, C, B]);
    assert_eq!(l.sites, vec![200, 300, 350, 500]);
    assert_eq!(l.n_features(), 7);
}

#[test]
fn an_observation_is_one_pattern_per_locus() {
    let ls = set();
    let l = locus_of(&ls, A);
    let (a, b) = (l.junc_index(A).unwrap(), l.junc_index(B).unwrap());
    let ab = l.patterns.iter().find(|p| p.feats == vec![a, b] && !p.merged).expect("the read over a and b");
    assert_eq!(ab.counts, vec![3.0, 6.0]);
    let merged = l.patterns.iter().find(|p| p.merged).expect("the merged pair");
    assert_eq!(merged.feats, vec![b]);
    assert_eq!(merged.counts, vec![1.0, 2.0]);
    let cont = l.patterns.iter().find(|p| p.feats == vec![l.cont_index(350).unwrap()]).expect("the read across 350");
    assert_eq!(cont.counts, vec![2.0, 4.0]);
}

#[test]
fn two_sided_counts_an_observation_once() {
    let ls = set();
    let l = locus_of(&ls, A);
    let b = two_sided(l, 300, 350).unwrap();
    // inclusion: a (5) + a+b once (3) + merged b (1); exclusion: the skip c (4)
    assert_eq!(b.inc, vec![9.0, 18.0]);
    assert_eq!(b.exc, vec![4.0, 8.0]);
    assert_eq!(b.both, vec![0.0, 0.0]);
}

#[test]
fn site_unit_sorts_the_ways_through_a_site() {
    let ls = set();
    let l = locus_of(&ls, A);
    let (cls, conflict) = site_unit(l, 350).unwrap();
    assert_eq!(cls.len(), 2);
    assert_eq!(cls[0].feature, Feature::Junc(350, 500));
    assert_eq!(cls[0].counts, vec![4.0, 8.0]);
    assert_eq!(cls[1].feature, Feature::Cont(350));
    assert_eq!(cls[1].counts, vec![2.0, 4.0]);
    assert_eq!(conflict, vec![0.0, 0.0]);
    // the acceptor 500: b and c come in, nothing crosses it
    let (cls, _) = site_unit(l, 500).unwrap();
    assert_eq!(cls.iter().map(|c| c.counts[0]).collect::<Vec<_>>(), vec![4.0, 4.0, 0.0]);
}

#[test]
fn retention_reads_crossing_against_splicing_at_the_borders() {
    let ls = set();
    let l = locus_of(&ls, A);
    // intron b [350, 500): crossing 350 (2) against every observation that splices at 350 or 500: a+b (3), c (4), merged b (1)
    let r = retention(l, &[350, 500]).unwrap();
    assert_eq!(r.inc, vec![2.0, 4.0]);
    assert_eq!(r.exc, vec![8.0, 16.0]);
    assert_eq!(r.other, vec![0.0, 0.0]);
    assert_eq!(r.sides, (1, 1));
}

#[test]
fn junction_reading_leaves_out_observations_with_a_foreign_junction() {
    let ls = set();
    let l = locus_of(&ls, A);
    // a against c over the span [200, 500): b lies inside it and belongs to neither side; a read of a and b goes to `other`, the
    // merged pair of b alone is not counted
    let r = junctions(l, &[A], &[C]).unwrap();
    assert_eq!(r.inc, vec![5.0, 10.0]);
    assert_eq!(r.exc, vec![4.0, 8.0]);
    assert_eq!(r.other, vec![3.0, 6.0]);
    assert_eq!(r.sides, (1, 1));
}

#[test]
fn alternative_acceptor_reads_the_two_sites_only() {
    // E1 [100, 200) spliced to the acceptor 300 (long form, 6) or 320 (short form, 4), or past both to 400 (a skip, 3)
    let s = Sjc {
        sample: "s".into(),
        refs: vec![("chr1".into(), 1_000_000)],
        splice: Tab::from_slice(&[(sp(&[(200, 300)], 50, 50, false), 6), (sp(&[(200, 320)], 50, 50, false), 4), (sp(&[(200, 400)], 50, 50, false), 3)]),
        ..Default::default()
    };
    let mut p = LocusParams::new(LibType::Unstranded, 8);
    p.admit = JunctionFilter::none();
    let ls = sjcs__loci(&[&s], &p, None, None);
    let l = locus_of(&ls, (200, 300));
    let b = alt_site(l, 300, 320, false).unwrap();
    assert_eq!(b.inc, vec![6.0]);
    // the skip to 400 spans both sites and uses neither: no part of the choice
    assert_eq!(b.exc, vec![4.0]);
    assert_eq!(b.sides, (1, 1));
    // the two-sided reading of the stretch counts the skip against it
    assert_eq!(two_sided(l, 300, 320).unwrap().exc, vec![7.0]);
}

#[test]
fn border_reads_the_crossing_against_the_junctions_over_it() {
    let ls = set();
    let l = locus_of(&ls, A);
    // the intron of b retained from its donor side: crossing 350 (2) against every junction over [350, 500): b and c
    let b = border(l, &[350], 350, 500).unwrap();
    assert_eq!(b.inc, vec![2.0, 4.0]);
    assert_eq!(b.exc, vec![8.0, 16.0]);
}

#[test]
fn cluster_unit_counts_an_observation_once() {
    let ls = set();
    let l = locus_of(&ls, A);
    let cls = cluster_unit(l);
    let at = |j: (i64, i64)| cls.iter().find(|c| c.feature == Feature::Junc(j.0, j.1)).unwrap().counts[0];
    // a: 5 + half of a+b (1.5); b: half of a+b (1.5) + merged b (1); c: 4. Total = the 13 observations of the junctions
    assert_eq!(at(A), 6.5);
    assert_eq!(at(B), 2.5);
    assert_eq!(at(C), 4.0);
}

#[test]
fn an_alternative_terminal_pair_reads_each_end_in_its_own_locus() {
    // two last exons: E1 [100, 200) spliced to 300 (form a, 6 reads) or to 900 (form b, 2 reads); the ends share no site, so each
    // junction is its own locus
    let s = Sjc {
        sample: "s".into(),
        refs: vec![("chr1".into(), 1_000_000)],
        splice: Tab::from_slice(&[(sp(&[(200, 300)], 50, 50, false), 6), (sp(&[(250, 900)], 50, 50, false), 2)]),
        ..Default::default()
    };
    let mut p = LocusParams::new(LibType::Unstranded, 8);
    p.admit = JunctionFilter::none();
    let ls = sjcs__loci(&[&s], &p, None, None);
    assert_eq!(ls.loci.len(), 2);
    let ix = JunctionIndex::new(&ls);
    let b = junctions_across(&ls, &ix, "chr1", ls.loci[0].strand, &[(200, 300)], &[(250, 900)]).unwrap();
    assert_eq!((b.inc, b.exc), (vec![6.0], vec![2.0]));
}

#[test]
fn a_frozen_catalog_counts_a_sample_alone_as_in_the_batch() {
    let (s1, s2) = (sample("s1", 1), sample("s2", 2));
    let mut p = LocusParams::new(LibType::Unstranded, 8);
    p.admit = JunctionFilter::none();
    let ls = sjcs__loci(&[&s1, &s2], &p, None, None);
    let cat = ls.catalog();
    // the batch on the catalog: the loci and counts of the regular run
    let fx = sjcs__loci_fixed(&[&s1, &s2], &p, None, &cat);
    assert_eq!(fx.loci.len(), ls.loci.len());
    for (a, b) in fx.loci.iter().zip(&ls.loci) {
        assert_eq!((a.chrom, a.strand, &a.juncs, &a.sites), (b.chrom, b.strand, &b.juncs, &b.sites));
        let pa: Vec<_> = a.patterns.iter().map(|x| (&x.feats, x.merged, &x.counts)).collect();
        let pb: Vec<_> = b.patterns.iter().map(|x| (&x.feats, x.merged, &x.counts)).collect();
        assert_eq!(pa, pb);
    }
    // one sample alone: the same loci, its column of the batch
    let one = sjcs__loci_fixed(&[&s2], &p, None, &cat);
    assert_eq!(one.catalog(), cat);
    for (a, b) in one.loci.iter().zip(&fx.loci) {
        assert_eq!(a.juncs, b.juncs);
        let pa: Vec<_> = a.patterns.iter().map(|x| (&x.feats, x.merged, x.counts[0])).collect();
        let pb: Vec<_> = b.patterns.iter().filter(|x| x.counts[1] > 0.0).map(|x| (&x.feats, x.merged, x.counts[1])).collect();
        assert_eq!(pa, pb);
    }
}
