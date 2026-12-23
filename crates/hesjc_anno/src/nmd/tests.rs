use super::*;
use hesjc_core::indexer::jcdb::{gtf::bio, Gene, JcDb};

/// Exons (plus strand):
/// E1 [0,30) 5'UTR CCC + ATG + (GCA)x8 | E2 [50,80) (GCA)x10 | E3 [100,111) 11 nt, NMD transcript only
/// | E4 [120,150) a TGA in the +2 frame | E7 [155,164) novel, in-frame TAA | E5 [170,230) | E6 [250,310) stop at 265.
const L: i64 = 320;

fn plus_seq() -> Vec<u8> {
    let mut v = vec![b'A'; L as usize];
    let mut put = |s: usize, x: &str| v[s..s + x.len()].copy_from_slice(x.as_bytes());
    put(0, &format!("CCCATG{}", "GCA".repeat(8)));
    put(50, &"GCA".repeat(10));
    // intron after E2: an in-frame TAA if E2 is extended by an alternative donor
    put(80, "GTATAAAAAA");
    put(100, "GCAGCAGCAGC");
    put(120, "GCAGCAGCACTGAGCAGCAGCAGCAGCAGC");
    put(155, "GCATAAGCA");
    put(170, &"GCA".repeat(20));
    put(250, &format!("{}TAA{}", "GCA".repeat(5), "GCA".repeat(14)));
    v
}

const EXONS: [(i64, i64); 6] = [(0, 30), (50, 80), (100, 111), (120, 150), (170, 230), (250, 310)];

struct Src(Vec<u8>);
impl SeqSrc for Src {
    fn seq(&self, _: &str, s: i64, e: i64) -> Option<Vec<u8>> {
        self.0.get(s as usize..e as usize).map(|x| x.to_vec())
    }
}

/// The gene on `strand`; on '-' every coordinate is mirrored and the sequence reverse-complemented.
fn setup(strand: u8) -> (JcDb, Src, Extra, impl Fn((i64, i64)) -> (i64, i64)) {
    let m = move |(s, e): (i64, i64)| if strand == b'-' { (L - e, L - s) } else { (s, e) };
    let mut exons: Vec<(i64, i64)> = EXONS.iter().map(|&x| m(x)).collect();
    exons.sort_unstable();
    let idx = |x: (i64, i64)| exons.binary_search(&m(x)).unwrap() as u32;
    let tx = |ids: &[usize]| {
        let mut v: Vec<u32> = ids.iter().map(|&i| idx(EXONS[i])).collect();
        v.sort_unstable();
        v
    };
    let g = Gene {
        id: "g1".into(),
        name: "G1".into(),
        chrom: "chr1".into(),
        strand,
        exons: exons.clone(),
        txs: vec![tx(&[0, 1, 3, 4, 5]), tx(&[0, 1, 2, 3, 4, 5])],
        tx_bio: vec![bio::CODING, bio::NMD],
        tx_flags: vec![0, 0],
        tx_cds: vec![Some(m((3, 265))), None],
        ..Default::default()
    };
    let mut db = JcDb { chroms: vec!["chr1".into()], genes: vec![g], ..Default::default() };
    db.finish();
    let seq = plus_seq();
    let seq = if strand == b'-' { revcomp(&seq) } else { seq };
    let extra = Extra { exons: vec![m((155, 164))], junctions: vec![m((30, 120)), m((150, 155)), m((164, 170)), m((90, 120)), m((82, 120))] };
    (db, Src(seq), extra, m)
}

fn rows(strand: u8) -> (GeneNmd, impl Fn((i64, i64)) -> (i64, i64)) {
    let (db, src, extra, m) = setup(strand);
    let g = Graph::build(&db, 0, &extra, &src, &NmdParams::default()).unwrap();
    (g.evaluate(), m)
}

fn junction<'a>(gf: &'a GeneNmd, j: (i64, i64)) -> &'a JRow {
    gf.junctions.iter().find(|r| (r.js, r.je) == j).unwrap_or_else(|| panic!("no row for {:?}", j))
}

#[test]
fn junction_labels_on_both_strands() {
    for strand in [b'+', b'-'] {
        let (gf, m) = rows(strand);
        assert_eq!(gf.status, "ok");
        // a coding junction stays on the frame
        let r = junction(&gf, m((30, 50)));
        assert_eq!((r.frame.as_str(), r.nmd, r.basis), ("in_frame", "none", "coding_tx"));
        // novel skip of E2 (30 nt): in frame, labelled from the graph
        let r = junction(&gf, m((30, 120)));
        assert_eq!((r.frame.as_str(), r.mechanism.as_str(), r.basis), ("in_frame", "none", "graph"));
        // inclusion of the 11 nt exon: the frame shifts; TGA at E4 +10..13 ends 11 + 13 nt past the acceptor, 17 + 60 nt before the last junction
        let r = junction(&gf, m((80, 100)));
        assert_eq!((r.frame.as_str(), r.mechanism.as_str(), r.nmd), ("to_noncoding", "frameshift", "nmd"));
        assert_eq!(r.on.dist(), Some((24, 24)));
        // leaving the shifted exon: downstream of the trigger, no on-frame state
        let r = junction(&gf, m((111, 120)));
        assert_eq!((r.donor.as_str(), r.nmd), ("offframe", "NA"));
        assert!(r.off.mask & oc::PTC_NMD != 0);
        // the novel 9 nt exon carries an in-frame TAA
        let r = junction(&gf, m((150, 155)));
        assert_eq!((r.frame.as_str(), r.mechanism.as_str(), r.nmd, r.annotated), ("to_noncoding", "inserted_ptc", "nmd", false));
        // alternative donor 10 nt into the intron: E2 extended, the TAA there is charged to this donor
        let r = junction(&gf, m((90, 120)));
        assert_eq!((r.frame.as_str(), r.mechanism.as_str(), r.nmd, r.ext), ("donor_extension", "inserted_ptc", "nmd", true));
        assert_eq!(r.on.dist(), Some((-4, -4)));
        // alternative donor 2 nt into the intron, no stop there: the 2 extra nt shift the frame into E4
        let r = junction(&gf, m((82, 120)));
        assert_eq!((r.frame.as_str(), r.mechanism.as_str(), r.nmd), ("donor_extension+shift+2", "frameshift", "nmd"));
    }
}

#[test]
fn transcripts_find_their_trigger() {
    for strand in [b'+', b'-'] {
        let (gf, m) = rows(strand);
        let c = gf.txs.iter().find(|t| t.biotype == bio::CODING).unwrap();
        assert!(c.stop_normal && !c.nmd_rule);
        assert_eq!(c.mechanism, "none");
        let n = gf.txs.iter().find(|t| t.biotype == bio::NMD).unwrap();
        assert_eq!(n.start, "gene");
        assert_eq!((n.mechanism, n.trigger, n.trigger_frame, n.nmd_rule), ("frameshift", Some(m((80, 100))), "to_noncoding", true));
    }
}

#[test]
fn stop_near_the_last_junction_escapes() {
    let (db, src, _, _) = setup(b'+');
    // with a 100 nt threshold the stop in E4 (80 nt before the last junction) escapes
    let p = NmdParams { nmd_distance: 100, ..Default::default() };
    let gf = Graph::build(&db, 0, &Extra::default(), &src, &p).unwrap().evaluate();
    assert_eq!(junction(&gf, (80, 100)).nmd, "escape");
}
