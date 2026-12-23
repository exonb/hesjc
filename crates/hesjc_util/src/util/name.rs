//! Names of fixed sets (rules, levels, families) as `&'static str`, kept once each (`he_rec::intern`, which also reads them back from
//! he_rec records).

/// A name of a fixed set.
pub type Name = &'static str;

/// `s` as a `&'static str`: each distinct name is kept once.
pub fn stat(s: String) -> Name {
    he_rec::intern(&s)
}
