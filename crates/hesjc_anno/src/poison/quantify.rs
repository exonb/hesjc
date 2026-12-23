//! Pure junction measurements; no significance/abundance filter. [P-3, P-4]
use super::{Catalogue, Measurement};
use hesjc_core::indexer::jcdb::JcDb;
use hesjc_core::jmat::{Junc, JuncMatrix};

pub fn catalogue__psi(db: &JcDb, cat: &Catalogue, m: &JuncMatrix) -> Vec<Vec<Measurement>> {
    he_par::map(&cat.contexts,|ctx| {
        let e = &cat.exons[ctx.candidate];
        let g = &db.genes[e.gene];
        let cid = m.chroms.iter().position(|c| c == &g.chrom).map(|x| x as u32);
        // Resolve only nine keys per context; every sample reuses those indices.
        let locate=|a,b| [g.strand,b'.',b'?'].map(|strand|
            cid.and_then(|chrom|m.find(&Junc {chrom,strand,js:a,je:b})));
        let left_rows=locate(ctx.upstream_end,e.start);
        let right_rows=locate(e.end,ctx.downstream_start);
        let skip_rows=locate(ctx.upstream_end,ctx.downstream_start);
        let get = |rows:&[Option<usize>;3],sample:usize| -> (u64,bool) {
            let mut n=0; let mut unresolved=false;
            for (k,row) in rows.iter().enumerate() {
                if let Some(i) = row {
                    let v = m.row(*i)[sample] as u64;
                    n += v;
                    unresolved |= k>0 && v>0;
                }
            }
            (n,unresolved)
        };
        (0..m.n_samples()).map(|s| {
            let (left,lu)=get(&left_rows,s);
            let (right,ru)=get(&right_rows,s);
            let (skipping,su)=get(&skip_rows,s);
            Measurement { left,right,skipping,unresolved_strand:lu||ru||su }
        }).collect()
    })
}
