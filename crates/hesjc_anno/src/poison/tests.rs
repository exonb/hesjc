use super::*;
use hesjc_core::indexer::jcdb::{gtf::bio, Gene, JcDb};
use hesjc_core::jmat::{Junc, JuncMatrix};

fn db() -> JcDb {
    let g=Gene {id:"g1".into(),name:"Gene1".into(),chrom:"chr1".into(),strand:b'+',
        exons:vec![(0,90),(100,130),(100,140),(150,180),(200,290),(400,490),(550,580)],
        txs:vec![vec![0,1,4,5],vec![0,1,3,4,5],vec![0,2,4,5],vec![0,1,4,6]],
        tx_bio:vec![bio::CODING,bio::NMD,bio::NMD,bio::NMD],
        tx_cds:vec![Some((0,490)),None,None,None],..Default::default()};
    let mut d=JcDb {chroms:vec!["chr1".into()],genes:vec![g],..Default::default()}; d.finish(); d
}
fn matrix(mut rows:Vec<(u8,i64,i64,u32)>) -> JuncMatrix {
    rows.sort_by_key(|x|(x.0,x.1,x.2));
    JuncMatrix {chroms:vec!["chr1".into()],raw_chroms:vec!["1".into()],samples:vec!["sample".into()],
        juncs:rows.iter().map(|&(strand,js,je,_)|Junc{chrom:0,strand,js,je}).collect(),
        counts:rows.iter().map(|x|x.3).collect()}
}

#[test]
fn keeps_legacy_candidates_and_explains_strict_subset() {
    let d=db(); let cat=detect::annotation__catalogue(&d);
    assert_eq!(cat.exons.len(),3);
    assert_eq!(cat.exons.iter().filter(|e|e.strict_annotation).count(),1);
    assert!(cat.exons.iter().any(|e|e.start==100 && e.coding_overlap));
    let terminal=cat.exons.iter().position(|e|e.start==550).unwrap();
    assert!(cat.exons[terminal].terminal);
    assert!(!cat.contexts.iter().any(|c|c.candidate==terminal));
}

#[test]
fn psi_retains_zero_one_sided_and_unstranded_evidence() {
    let d=db(); let m=matrix(vec![(b'.',130,150,10),(b'.',130,200,5)]);
    let cat=detect::annotation__catalogue(&d);
    let ms=quantify::catalogue__psi(&d,&cat,&m);
    let i=cat.contexts.iter().position(|c|cat.exons[c.candidate].start==150).unwrap();
    assert_eq!(ms[i][0].psi(),Some(0.5));
    assert!(ms[i][0].one_sided() && ms[i][0].unresolved_strand);
    assert!(ms.iter().any(|r|r[0].psi().is_none()));
    let other=matrix(vec![(b'-',130,150,10),(b'-',180,200,10)]);
    assert!(quantify::catalogue__psi(&d,&cat,&other).iter().all(|r|r[0].psi().is_none()));
    let xs_missing=matrix(vec![(b'?',130,150,10),(b'?',130,200,5)]);
    let q=quantify::catalogue__psi(&d,&cat,&xs_missing);
    assert_eq!(q[i][0].psi(),Some(0.5));
    assert!(q[i][0].unresolved_strand);
}

#[test]
fn existing_export_reorders_samples_and_rejects_duplicate_junctions() {
    let dir=std::env::temp_dir().join(format!("hesjc_poison_input_{}",std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let text="chrom,strand,js_0b,je_0b,B,A\n1,?,180,200,4,8\nchr1,?,130,150,2,6\n";
    let path=dir.join("junctions.csv.gz");
    std::fs::write(&path,he_zip::gzip(text.as_bytes())).unwrap();
    let wanted=vec!["A".into(),"B".into()];
    let m=input::read_junctions(&path,Some(&wanted)).unwrap();
    assert_eq!(m.samples,wanted);
    assert_eq!(m.chroms,vec!["chr1"]);
    assert_eq!(m.counts,vec![6,2,8,4]);
    let cat=detect::annotation__catalogue(&db());
    assert!(cat.exons.iter().all(|e|e.annotated));
    let q=quantify::catalogue__psi(&db(),&cat,&m);
    assert!(q.iter().flatten().any(|r|r.psi()==Some(1.0) && r.unresolved_strand));
    assert!(input::read_junctions(&path,Some(&["missing".into()])).is_err());
    let bad=dir.join("duplicate.csv");
    std::fs::write(&bad,format!("{text}1,?,130,150,2,6\n")).unwrap();
    assert!(input::read_junctions(&bad,None).is_err());
    std::fs::remove_dir_all(dir).unwrap();
}

fn reference() -> Vec<u8> {
    let mut v=b"ATG".to_vec(); v.extend(b"CAA".repeat(80)); v.extend(b"TAA"); v.extend(b"CAA".repeat(30)); v
}

#[test]
fn in_frame_poison_is_not_missed_and_boundary_rule_is_strict() {
    let v=reference(); let cds=(0,243);
    let r=consequence::insertion__consequence(&v,b"TAA",cds,30,150,50);
    assert_eq!(r.status,"ptc_nmd_predicted"); assert!(!r.frameshift); assert_eq!(r.stop,Some(30));
    let escape=consequence::insertion__consequence(&v,b"TAA",cds,30,80,50);
    assert_eq!(escape.distance,Some(50)); assert_eq!(escape.status,"ptc_nmd_escape");
    let terminal=consequence::insertion__consequence(&v,b"TAA",cds,210,150,50);
    assert_eq!(terminal.status,"ptc_nmd_escape");
}

#[test]
fn sequence_assessment_does_not_equate_frameshift_with_nmd() {
    let v=reference();
    let coding=consequence::insertion__consequence(&v,b"CAA",(0,243),30,150,50);
    assert_eq!(coding.status,"no_premature_stop");
    let shift=consequence::insertion__consequence(&v,b"C",(0,243),30,150,50);
    assert!(shift.frameshift); assert_ne!(shift.status,"ptc_nmd_predicted");
    let amb=consequence::insertion__consequence(&v,b"NAA",(0,243),30,150,50);
    assert_eq!(amb.status,"ambiguous_sequence");
    let u=consequence::insertion__consequence(&v,b"TAA",(0,243),250,270,50);
    assert_eq!(u.status,"outside_cds");
}

#[test]
fn minus_strand_and_missing_fasta_remain_explicit() {
    assert_eq!(consequence::revcomp(&consequence::revcomp(b"ATGTAA")),b"ATGTAA");
    let mut d=db(); d.genes[0].strand=b'-'; d.finish();
    let cat=detect::annotation__catalogue(&d);
    assert!(cat.exons.iter().all(|e|e.annotated));
    let c=output::load_consequences(&d,&cat,None,&PoisonParams::default());
    assert!(c.iter().flatten().all(|(_,r)|r.status=="no_fasta"));
}

#[test]
fn indexed_fasta_and_csv_output_work_on_both_strands() {
    use hesjc_core::indexer::jcdb::fasta::Fasta;
    let root=std::env::temp_dir().join(format!("hesjc_poison_test_{}_{}",std::process::id(),
        std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos()));
    std::fs::create_dir_all(&root).unwrap();
    for strand in [b'+',b'-'] {
        let exons=vec![(10,122),(200,312),(400,512)];
        let reference=reference(); assert_eq!(reference.len(),336);
        let mut genome=vec![b'N';600];
        for k in 0..3 {
            let (s,e)=exons[if strand==b'+' {k} else {2-k}];
            let seq=&reference[k*112..(k+1)*112];
            genome[s as usize..e as usize].copy_from_slice(&if strand==b'+' {seq.to_vec()} else {consequence::revcomp(seq)});
        }
        let (s,e,a,b,cds)=if strand==b'+' {(140,143,122,200,(10,419))}
            else {(350,353,312,400,(103,512))};
        // The intron interrupts a codon after its first base: CAT creates TAA
        // across the insertion/reference boundary, at transcript position 114.
        genome[s as usize..e as usize].copy_from_slice(&if strand==b'+' {b"CAT".to_vec()} else {b"ATG".to_vec()});
        let path=root.join("genome.fa");
        let mut bytes=b">chr1\n".to_vec(); bytes.extend(genome); bytes.push(b'\n');
        std::fs::write(&path,bytes).unwrap();
        std::fs::write(root.join("genome.fa.fai"),"chr1\t600\t6\t600\t601\n").unwrap();
        let g=Gene {id:"g".into(),name:"g".into(),chrom:"chr1".into(),strand,exons,
            txs:vec![vec![0,1,2]],tx_bio:vec![bio::CODING],tx_cds:vec![Some(cds)],..Default::default()};
        let mut d=JcDb {chroms:vec!["chr1".into()],genes:vec![g],..Default::default()}; d.finish();
        let cat=Catalogue {exons:vec![Candidate {gene:0,start:s,end:e,annotated:false,
            strict_annotation:false,coding_overlap:false,terminal:false,nmd_transcripts:0}],
            contexts:vec![Context{candidate:0,upstream_end:a,downstream_start:b,annotated_context:false,coding_paths:vec![0]}]};
        let fa=Fasta::open(&path).unwrap();
        let pred=output::load_consequences(&d,&cat,Some(&fa),&PoisonParams::default());
        assert_eq!(pred[0][0].1.status,"ptc_nmd_predicted","strand {}",strand as char);
        assert_eq!(pred[0][0].1.stop,Some(114));
        let m=vec![vec![Measurement {left:2,right:2,skipping:2,unresolved_strand:false}]];
        let out=root.join(format!("out_{}",strand as char));
        output::write_tables(&out,&d,&cat,&["sample".into()],&m,&pred,None,None).unwrap();
        let mut rd=he_csv::Reader::from_path(out.join("psi.csv")).unwrap();
        let heads=rd.headers().unwrap().clone();
        let col=heads.iter().position(|x|x=="psi").unwrap();
        assert_eq!(&rd.records().next().unwrap().unwrap()[col],"0.500000");
        drop(fa);
    }
    std::fs::remove_dir_all(root).unwrap();
}
