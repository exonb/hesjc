//! `alleles`: the base counts of the positions with non-reference bases.
use super::{columns, over, records};
use crate::sql::types::*;

columns! {
    SAMPLE Text "sample" "name of the file"
    CHROM Text "chrom" "chromosome, as the file names it"
    POS Int "pos" "position (0-based)"
    REF Text "ref" "reference base"
    A Int "a" "reads with A"
    C Int "c" "reads with C"
    G Int "g" "reads with G"
    T Int "t" "reads with T"
    DEPTH Int "depth" "a + c + g + t"
    ALT Int "alt" "reads with another base than the reference"
}

pub(super) fn scan<'s>(x: &Ctx<'_, 's>, u: Unit, f: &mut Fold<'_, 's>) {
    let p = &x.set.samples[u.s];
    let chrom = &p.sjc.refs[u.r].0;
    let (Some((_, t)), Some(at)) = (&p.sjc.alleles, x.at(chrom)) else { return };
    for (k, _) in records(x, t, u.r, &at, f.want) {
        let more = !over(&at, k.pos as i64, k.pos as i64 + 1)
            || f.take(|c| match c {
                SAMPLE => Val::Str(&p.name),
                CHROM => Val::Str(chrom),
                POS => Val::Int(k.pos as i64),
                REF => Val::Str(["A", "C", "G", "T"][k.refb as usize]),
                A | C | G | T => Val::Int(k.n[c - A] as i64),
                DEPTH => Val::Int(k.depth() as i64),
                ALT => Val::Int(k.alt() as i64),
                _ => unreachable!("a column of the table"),
            });
        if !more {
            return;
        }
    }
}
