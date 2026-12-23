//! Library strandedness handling. The scan only records a neutral read orientation code (`ori`: 0 = no strand check
//! possible, 1 / 2 = '+' / '-' under the fr-firststrand rule); the library type is applied here, at view time.

use crate::types::LibType;

impl LibType {
    pub fn parse(s: &str) -> Option<LibType> {
        match s {
            "fr-unstranded" => Some(LibType::Unstranded),
            "fr-firststrand" => Some(LibType::FirstStrand),
            "fr-secondstrand" => Some(LibType::SecondStrand),
            _ => None,
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            LibType::Unstranded => "fr-unstranded",
            LibType::FirstStrand => "fr-firststrand",
            LibType::SecondStrand => "fr-secondstrand",
        }
    }
}

/// Strand requirement of a read under a library type.
///   Ok(None)       -> read is usable for genes of any strand (unstranded library)
///   Ok(Some(b'+'/b'-')) -> read only counts for genes on that strand
///   Err(())        -> read must be dropped (strand check failed in a stranded library)
pub fn read_strand(ori: u8, lib: LibType) -> Result<Option<u8>, ()> {
    match lib {
        LibType::Unstranded => Ok(None),
        LibType::FirstStrand => match ori {
            1 => Ok(Some(b'+')),
            2 => Ok(Some(b'-')),
            _ => Err(()),
        },
        LibType::SecondStrand => match ori {
            1 => Ok(Some(b'-')),
            2 => Ok(Some(b'+')),
            _ => Err(()),
        },
    }
}

/// The strand a read shows: b'+' / b'-' from the splice motif (XS), else from its orientation under the library type of its sample,
/// b'.' when neither tells.
pub fn strand_of(xs: u8, ori: u8, lib: Option<LibType>) -> u8 {
    match xs {
        1 => b'+',
        2 => b'-',
        _ => read_strand(ori, lib.unwrap_or(LibType::Unstranded)).ok().flatten().unwrap_or(b'.'),
    }
}

/// Fractions of strand-informative reads, used to guess the library type of a sample from
/// reads on annotated genes: (reads matching '+' under first-strand, reads matching '-').
pub fn guess_lib(plus_first: u64, minus_first: u64) -> LibType {
    let tot = plus_first + minus_first;
    if tot == 0 {
        return LibType::Unstranded;
    }
    let f = plus_first as f64 / tot as f64;
    if f >= 0.8 {
        LibType::FirstStrand
    } else if f <= 0.2 {
        LibType::SecondStrand
    } else {
        LibType::Unstranded
    }
}

/// Library type of one sample from its `.sjc` strand counts (`Sjc::strand`: spliced reads whose orientation under the fr-firststrand rule
/// agrees / disagrees with the aligner's XS strand). None = too few informative reads (fewer than 1000) to tell.
pub fn lib_of_counts(agree: u64, disagree: u64) -> Option<LibType> {
    if agree + disagree < 1000 {
        return None;
    }
    Some(guess_lib(agree, disagree))
}
