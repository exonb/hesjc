//! Coordinate conventions. Internally everything is 0-based half-open:
//! exon `[s, e)`, intron / junction `[js, je)` with `js` = end of the upstream exon and
//! `je` = start of the downstream exon. Conversions to other conventions live only here.

/// 0-based half-open region string `chr:s-e`.
pub fn region(chrom: &str, s: i64, e: i64) -> String {
    format!("{}:{}-{}", chrom, s, e)
}

/// Several regions joined by ';'.
pub fn regions(chrom: &str, iv: &[(i64, i64)]) -> String {
    iv.iter().map(|&(s, e)| region(chrom, s, e)).collect::<Vec<_>>().join(";")
}

/// Junction list `js-je;js-je` (0-based half-open intron coordinates).
pub fn junctions(j: &[(i64, i64)]) -> String {
    j.iter().map(|&(a, b)| format!("{}-{}", a, b)).collect::<Vec<_>>().join(";")
}

/// LeafCutter intron name part `A:B` (A = js, B = je + 1, as leafcutter writes it).
pub fn lc_intron(js: i64, je: i64) -> String {
    format!("{}:{}", js, je + 1)
}

/// 1-based inclusive `s-e` of a 0-based half-open interval (MAJIQ / UCSC style).
pub fn one_based(s: i64, e: i64) -> String {
    format!("{}-{}", s + 1, e)
}

pub use crate::geom::overlaps;

/// Strand character.
pub fn strand_char(s: u8) -> char {
    match s {
        b'+' | b'-' => s as char,
        _ => '.',
    }
}
