//! Annotation-only catalogue construction; does not inspect reads or junction rows. [P-1, P-2]
use super::{Candidate, Catalogue, Context};
use hesjc_core::indexer::jcdb::gtf::{bio, exf};
use hesjc_core::indexer::jcdb::{Gene, JcDb};
use std::collections::BTreeMap;

pub fn coding_paths(g: &Gene, a: i64, b: i64) -> Vec<usize> {
    g.txs.iter().enumerate().filter_map(|(i, tx)| {
        (g.tx_bio.get(i) == Some(&bio::CODING)
            && tx.windows(2).any(|w| g.exons[w[0] as usize].1 == a && g.exons[w[1] as usize].0 == b))
            .then_some(i)
    }).collect()
}

/// NMD-only exon bodies and annotated NMD transcript triplets, independent of abundance.
/// No novel discovery, observed-junction search or sequence prediction is performed.
pub fn annotation__catalogue(db: &JcDb) -> Catalogue {
    type Entry = (Candidate, BTreeMap<(i64, i64), bool>);
    let per_gene: Vec<Vec<Entry>> = he_par::map(&(0..db.genes.len()).collect::<Vec<_>>(),|&gi| {
        let g=&db.genes[gi];
        let mut memberships=vec![0;g.exons.len()];
        let mut contexts=vec![BTreeMap::new();g.exons.len()];
        for (ti,tx) in g.txs.iter().enumerate() {
            if g.tx_bio.get(ti) != Some(&bio::NMD) {continue;}
            for &x in tx {memberships[x as usize]+=1;}
            for w in tx.windows(3) {
                contexts[w[1] as usize].insert((g.exons[w[0] as usize].1,g.exons[w[2] as usize].0),true);
            }
        }
        g.exons.iter().enumerate().filter_map(|(x,&(s,e))| {
            let flags=g.exon_flags[x];
            if flags & exf::NMD == 0 || flags & exf::CODING != 0 {return None;}
            Some((Candidate {gene:gi,start:s,end:e,annotated:true,
                strict_annotation:flags & exf::POISON != 0,
                coding_overlap:g.exons.iter().enumerate().any(|(y,&(a,b))|
                    g.exon_flags[y] & exf::CODING != 0 && a<e && s<b),
                terminal:flags & exf::TERMINAL != 0,nmd_transcripts:memberships[x]},
                std::mem::take(&mut contexts[x])))
        }).collect()
    });
    let mut out=Catalogue::default();
    // he_par::map preserves gene/coordinate order across thread counts.
    for entries in per_gene {
        for (exon,contexts) in entries {
            let candidate=out.exons.len();
            for ((a,b),annotated_context) in contexts {
                out.contexts.push(Context {candidate,upstream_end:a,downstream_start:b,annotated_context,
                    coding_paths:coding_paths(&db.genes[exon.gene],a,b)});
            }
            out.exons.push(exon);
        }
    }
    out
}
