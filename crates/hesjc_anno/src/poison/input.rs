//! Read the existing lc/junctions.csv[.gz] export. Never opens BAM or SJC.
use crate::JmatKey;
use hesjc_core::jmat::{Junc,JuncMatrix};
use hesjc_core::util::fmt::norm_chrom;
use anyhow::{bail,Context,Result};
use std::collections::{BTreeMap,BTreeSet};
use std::path::Path;

pub fn read_junctions(path:&Path, samples:Option<&[String]>) -> Result<JuncMatrix> {
    let mut rd=he_csv::Reader::from_reader(he_zip::open(path)?);
    let h=rd.headers()?.clone();
    if h.len()<5 || h.iter().take(4).collect::<Vec<_>>() != hesjc_core::util::table::header::<JmatKey>() {
        bail!("poison: expected lc/junctions.csv export with chrom,strand,js_0b,je_0b,samples");
    }
    let available:Vec<String>=h.iter().skip(4).map(str::to_owned).collect();
    if available.iter().collect::<BTreeSet<_>>().len()!=available.len() {bail!("poison: duplicate sample columns");}
    let samples=samples.unwrap_or(&available).to_vec();
    if samples.is_empty() || samples.iter().collect::<BTreeSet<_>>().len()!=samples.len() {bail!("poison: empty or duplicate requested samples");}
    let columns:Vec<usize>=samples.iter().map(|s|
        h.iter().position(|x|x==s).filter(|&i|i>=4).with_context(||format!("poison: sample {s} absent from matrix")))
        .collect::<Result<_>>()?;
    let mut m=JuncMatrix {samples,..Default::default()};
    let mut chroms=BTreeMap::new();
    let mut rows=Vec::new();
    let lay=he_rec::table::Layout::<JmatKey>::of(h.iter());
    for record in rd.records() {
        let r=record?;
        // the key columns by name (the struct of lc/junctions.csv), the sample columns by position
        let k:JmatKey=lay.read(r.iter().map(str::as_bytes))?;
        let name=norm_chrom(&k.chrom);
        let chrom=*chroms.entry(name.clone()).or_insert_with(|| {
            m.chroms.push(name);m.raw_chroms.push(k.chrom.clone()); (m.chroms.len()-1) as u32
        });
        if !"+-.?".contains(k.strand) {bail!("poison: invalid junction strand {}",k.strand);}
        let (js,je)=(k.js_0b,k.je_0b);
        if js<0 || js>=je {bail!("poison: invalid intron {js}-{je}");}
        let counts=columns.iter().map(|&i|r[i].parse::<u32>().map_err(Into::into)).collect::<Result<Vec<_>>>()?;
        rows.push((Junc {chrom,strand:k.strand as u8,js,je},counts));
    }
    rows.sort_by(|a,b|a.0.cmp(&b.0));
    if rows.windows(2).any(|w|w[0].0==w[1].0) {bail!("poison: duplicate junction rows");}
    for (j,c) in rows {m.juncs.push(j);m.counts.extend(c);}
    Ok(m)
}
