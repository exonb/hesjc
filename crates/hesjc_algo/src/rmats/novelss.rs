//! Unannotated splice-site candidate graph, independent of abundance confidence.
//! [NSS-1..NSS-3] Pure graph transformations over already collected read junctions.
use super::{events::{Event,EventSet,Kind},graph::{GeneModel,JKey},EvParams};
use crate::util::index::BucketIndex;
use he_hash::{AHashMap,AHashSet};
use he_par::prelude::*;
use std::collections::{BTreeMap,BTreeSet};

type Exon=(i64,i64);
type Signature=(String,u8,usize,[i64;6]);
pub fn signature(es:&EventSet,e:&Event)->Signature {
    let c=e.c; let g=&es.genes[e.gene as usize];
    let k=match e.kind {
        Kind::SE=>[c[3],c[4],c[0],c[1],0,0],
        Kind::MXE=>[c[5],c[6],c[0],c[1],c[2],c[3]],
        Kind::A3SS|Kind::A5SS=>if c[0]==c[2] {[c[3],c[1],c[4],0,0,0]} else {[c[5],c[0],c[2],0,0,0]},
        Kind::RI=>[c[3],c[4],0,0,0,0],
    };
    (g.chrom.to_string(),g.strand,e.kind.idx(),k)
}

/// Merge complete event definitions, not statistical calls or credible discoveries.
pub fn append_events(out:&mut EventSet,src:&EventSet,only_novel_ss:bool) {
    let mut have:AHashSet<_>=out.ev.iter().flatten().map(|e|signature(out,e)).collect();
    for kind in Kind::ALL {for e in &src.ev[kind.idx()] {
        if (only_novel_ss && !e.novel_ss) || !have.insert(signature(src,e)) {continue;}
        let g=&src.genes[e.gene as usize];
        let mut e=e.clone();
        e.gene=out.gene_index(g.gene,g.chrom,g.strand);
        e.id=out.ev[kind.idx()].len() as u32;
        out.ev[kind.idx()].push(e);
    }}
}

/// Preserve original definitions and effective lengths; mark additions explicitly.
pub fn mark_and_preserve(ext:&mut EventSet,base:&EventSet) {
    let old:AHashMap<_,_>=base.ev.iter().flatten().map(|e|(signature(base,e),e)).collect();
    let keys:Vec<Vec<_>>=ext.ev.iter().map(|v|v.iter().map(|e|signature(ext,e)).collect()).collect();
    for (v,keys) in ext.ev.iter_mut().zip(keys) {for (e,key) in v.iter_mut().zip(keys) {
        if let Some(b)=old.get(&key) {
            e.c=b.c;e.lens=b.lens;e.bam_tx=b.bam_tx;e.novel_ss=false;
        } else {e.novel_ss=true; e.bam_tx=true;}
    }}
    append_events(ext,base,false);
}

pub fn expand_models(models:&[GeneModel],chroms:&[String],junctions:&[JKey],p:&EvParams)->Vec<GeneModel> {
    // no reads: every junction, no limit (rMATS)
    let q=EvParams{novel_ss_min_reads:0,novel_ss_max_partners:0,..p.clone()};
    expand_models_with_reads(models,chroms,junctions,None,&q)
}

/// `expand_models` with the reads of each junction (all samples; same order as `junctions`). With reads, the novel sites are bounded
/// (`novel_ss_min_reads`, `novel_ss_max_partners`); without, every junction counts (rMATS).
pub fn expand_models_with_reads(models:&[GeneModel],chroms:&[String],junctions:&[JKey],reads:Option<&[u64]>,p:&EvParams)->Vec<GeneModel> {
    let mut ix=BucketIndex::new();
    for (i,m) in models.iter().enumerate() {let (a,b)=m.gene.span();ix.insert(&m.gene.chrom,a,b,i as u32);}
    let mut by_gene=vec![Vec::new();models.len()];
    for (ji,j) in junctions.iter().enumerate() {
        let r=reads.map_or(u64::MAX,|v|v[ji]);
        let Some(cid)=ix.chrom_id_of(&chroms[j.chrom as usize]) else {continue};
        for &i in ix.query(cid,j.js) {
            let g=&models[i as usize].gene;let (a,b)=g.span();
            if a<j.js && j.je<b && (j.strand==b'.' || j.strand==g.strand) {
                by_gene[i as usize].push((j.js,j.je,r));
            }
        }
    }
    models.par().zip(by_gene).map(|(m,js)|expand_gene(m,&js,p)).collect()
}

fn expand_gene(m:&GeneModel,js:&[(i64,i64,u64)],p:&EvParams)->GeneModel {
    let g=&m.gene;
    // novel sites with their reads (u64::MAX: no reads given, rMATS); a junction seen on both strands keeps its larger count
    let mut lc:BTreeMap<(u32,i64),u64>=BTreeMap::new();let mut rc:BTreeMap<(i64,u32),u64>=BTreeMap::new();
    for &(a,b,r) in js {
        if b-a<p.min_intron || r<p.novel_ss_min_reads {continue;}
        let u=g.by_end.get(&a).and_then(|v|v.last());
        let d=g.by_start.get(&b).and_then(|v|v.last());
        match (u,d) {
            (Some(&u),None)=>{let x=lc.entry((u,b)).or_default();*x=(*x).max(r);},
            (None,Some(&d))=>{let x=rc.entry((a,d)).or_default();*x=(*x).max(r);},
            _=>{},
        }
    }
    // [convergence] at most novel_ss_max_partners novel sites per annotated site, the best supported first (ties: by position). Every
    // candidate exon and event below is built from one annotated site and one of its partners, so the expansion is linear in the sites.
    let left:BTreeSet<(u32,i64)>=cap_partners(lc.into_iter().map(|((u,b),r)|(u,b,r)),p.novel_ss_max_partners).into_iter().collect();
    let right:BTreeSet<(i64,u32)>=cap_partners(rc.into_iter().map(|((a,d),r)|(d,a,r)),p.novel_ss_max_partners).into_iter().map(|(d,a)|(a,d)).collect();
    if left.is_empty() && right.is_empty() {return m.clone();}
    // Contexts include original transcript paths and existing read-derived paths.
    let mut paths:BTreeSet<Vec<u32>>=g.txs.iter().cloned().collect();
    paths.extend(m.edge_bam.iter().map(|&(a,b)|vec![a,b]));
    paths.extend(m.tri_bam.iter().map(|&(a,b,c)|vec![a,b,c]));
    let mut ends:BTreeMap<i64,BTreeSet<(u32,Option<u32>)>>=BTreeMap::new();
    let mut starts:BTreeMap<i64,BTreeSet<(Option<u32>,u32)>>=BTreeMap::new();
    for tx in &paths {for (i,&x) in tx.iter().enumerate() {
        ends.entry(g.exons[x as usize].1).or_default().insert((x,tx.get(i+1).copied()));
        starts.entry(g.exons[x as usize].0).or_default().insert((i.checked_sub(1).map(|k|tx[k]),x));
    }}
    let mut extra:BTreeSet<Vec<Exon>>=BTreeSet::new();
    for &(u,s) in &left {
        for (&e,contexts) in ends.range((s+1)..s.saturating_add(p.max_exon)) {
            for &(_,next) in contexts {
                let mut path=vec![g.exons[u as usize],(s,e)];
                if let Some(n)=next {path.push(g.exons[n as usize]);}
                extra.insert(path);
            }
        }
        // rMATS compares end-start in 1-based coordinates for two anchors:
        // its 0 < length < mel therefore means 2 <= half-open length <= mel.
        for &(e,d) in right.range((s+2,0)..=(s.saturating_add(p.max_exon),u32::MAX)) {
            extra.insert(vec![g.exons[u as usize],(s,e),g.exons[d as usize]]);
        }
    }
    for &(e,d) in &right {
        for (&s,contexts) in starts.range(e.saturating_sub(p.max_exon).saturating_add(1)..e) {
            for &(prev,_) in contexts {
                let mut path=Vec::new();if let Some(u)=prev {path.push(g.exons[u as usize]);}
                path.push((s,e));path.push(g.exons[d as usize]);extra.insert(path);
            }
        }
    }
    let exons:BTreeSet<_>=g.exons.iter().copied().chain(extra.iter().flatten().copied()).collect();
    let exons:Vec<_>=exons.into_iter().collect();
    let idx=|e:Exon|exons.binary_search(&e).unwrap() as u32;
    let remap=|i:u32|idx(g.exons[i as usize]);
    let mut gene=g.clone();gene.exons=exons.clone();
    gene.txs=g.txs.iter().map(|tx|tx.iter().map(|&i|remap(i)).collect()).collect();gene.reindex();
    let mut out=GeneModel::new(gene);
    out.known=m.known.clone();
    out.edge_bam=m.edge_bam.iter().map(|&(a,b)|(remap(a),remap(b))).collect();
    out.tri_bam=m.tri_bam.iter().map(|&(a,b,c)|(remap(a),remap(b),remap(c))).collect();
    for path in extra {
        let tx:Vec<_>=path.into_iter().map(idx).collect();
        for w in tx.windows(2) {out.edge_bam.insert((w[0],w[1]));}
        for w in tx.windows(3) {out.tri_bam.insert((w[0],w[1],w[2]));}
    }
    out.rebuild_adj();out
}

/// Keep, per annotated site, its `k` best supported novel partner sites (most reads, then position); `k` = 0 keeps all.
fn cap_partners(it:impl Iterator<Item=(u32,i64,u64)>,k:usize)->Vec<(u32,i64)> {
    let mut by:BTreeMap<u32,Vec<(u64,i64)>>=BTreeMap::new();
    for (anchor,site,r) in it {by.entry(anchor).or_default().push((r,site));}
    let mut out=Vec::new();
    for (anchor,mut v) in by {
        if k>0 && v.len()>k {
            v.sort_unstable_by(|x,y|y.0.cmp(&x.0).then(x.1.cmp(&y.1)));
            v.truncate(k);
        }
        out.extend(v.into_iter().map(|(_,site)|(anchor,site)));
    }
    out
}

#[cfg(test)]
mod tests;
