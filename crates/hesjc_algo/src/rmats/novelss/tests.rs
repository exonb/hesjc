use super::*;
use crate::{indexer::jcdb::{Gene,JcDb},rmats::events};

fn fixture(strand:u8)->JcDb {
    let g=Gene {id:"g".into(),name:"g".into(),chrom:"chr1".into(),strand,
        exons:vec![(0,100),(300,400),(600,700)],txs:vec![vec![0,1,2],vec![0,2]],..Default::default()};
    let mut db=JcDb{chroms:vec!["chr1".into()],genes:vec![g],..Default::default()};db.finish();db
}
fn keys(st:u8)->Vec<JKey> {
    vec![(100,200),(250,300),(250,600)].into_iter().map(|(js,je)|JKey {chrom:0,strand:st,js,je}).collect()
}

#[test]
fn single_observation_adds_cassette_and_site_candidates_on_both_strands() {
    for strand in [b'+',b'-'] {
        let db=fixture(strand);let p=EvParams::default();
        let models=vec![GeneModel::new(db.genes[0].clone())];
        let base=events::detect_all(&models,p.read_length,p.anchor);
        let expanded=expand_models(&models,&db.chroms,&keys(strand),&p);
        let mut es=events::detect_all(&expanded,p.read_length,p.anchor);mark_and_preserve(&mut es,&base);
        assert!(es.ev[0].iter().any(|e|e.c[0]==200 && e.c[1]==250 && e.novel_ss));
        assert!(es.ev[1].iter().any(|e|e.novel_ss));
        assert!(es.ev[2].iter().chain(&es.ev[3]).any(|e|e.novel_ss));
        for e in base.ev.iter().flatten() {
            let n=es.ev[e.kind.idx()].iter().find(|n|signature(&es,n)==signature(&base,e)).unwrap();
            assert_eq!(n.c,e.c);assert_eq!(n.lens,e.lens);assert!(!n.novel_ss);
        }
        let opposite=expand_models(&models,&db.chroms,&keys(if strand==b'+'{b'-'}else{b'+'}),&p);
        assert_eq!(opposite[0].gene.exons,models[0].gene.exons);
    }
}

#[test]
fn graph_is_deterministic_and_structural_limits_are_explicit() {
    let db=fixture(b'+');let models=vec![GeneModel::new(db.genes[0].clone())];let mut js=keys(b'+');
    let run=|js:&[JKey]| {
        let m=expand_models(&models,&db.chroms,js,&EvParams::default());
        events::detect_all(&m,150,1).ev.iter().flatten().map(|e|(e.kind.idx(),e.c)).collect::<Vec<_>>()
    };
    let a=run(&js);js.reverse();assert_eq!(a,run(&js));
    let mut p=EvParams::default();p.min_intron=1000;
    assert_eq!(expand_models(&models,&db.chroms,&js,&p)[0].gene.exons,models[0].gene.exons);
}

#[test]
fn two_anchor_maximum_matches_rmats_inclusive_coordinate_limit() {
    let db=fixture(b'+');let mut gene=db.genes[0].clone();
    gene.exons[2]=(1000,1100);gene.reindex();let models=vec![GeneModel::new(gene)];
    let p=EvParams::default();
    for (end,expected) in [(699,true),(700,true),(701,false)] {
        let js=vec![JKey{chrom:0,strand:b'+',js:100,je:200},
                    JKey{chrom:0,strand:b'+',js:end,je:1000}];
        let expanded=expand_models(&models,&db.chroms,&js,&p);
        assert_eq!(expanded[0].gene.exons.contains(&(200,end)),expected);
    }
}

#[test]
fn raw_event_roundtrip_keeps_novel_site_provenance() {
    let db=fixture(b'+');let p=EvParams::default();let m=vec![GeneModel::new(db.genes[0].clone())];
    let base=events::detect_all(&m,150,1);
    let expanded=expand_models(&m,&db.chroms,&keys(b'+'),&p);
    let mut es=events::detect_all(&expanded,150,1);mark_and_preserve(&mut es,&base);
    let dir=std::env::temp_dir().join(format!("hesjc_algo_nss_roundtrip_{}",std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();events::write_from_gtf(&he_rec::dest::Files,&dir,&db,&es,true).unwrap();let rows=events::gene_rows(&db);
    let mut read=EventSet::new();
    for kind in Kind::ALL {events::read_from_gtf(&dir.join(format!("fromGTF.{}.txt",kind.name())),&rows,kind,&mut read,150,1).unwrap();}
    events::read_novel_flags(&dir,&mut read).unwrap();
    let flagged=|s:&EventSet|s.ev.iter().flatten().filter(|e|e.novel_ss).count();
    assert!(flagged(&es)>0);assert_eq!(flagged(&es),flagged(&read));
    assert!(read.ev.iter().flatten().filter(|e|e.novel_ss).all(|e|e.bam_tx));
    std::fs::remove_dir_all(dir).unwrap();
}
