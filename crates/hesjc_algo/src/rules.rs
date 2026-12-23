//! Rules more than one tool shares, as pure functions of exons and introns (rMATS A3SS / A5SS / RI, Shiba AFE / ALE / MXE). Coordinates
//! are the caller's: 0-based starts, or 1-based as Shiba writes them.

pub type Ex = (i64, i64);

/// What a rule may look up. Coordinates are those of the caller (Shiba-like uses 1-based exon starts, the others 0-based).
pub trait Model {
    fn has_exon(&self, e: Ex) -> bool;
    fn has_intron(&self, i: Ex) -> bool;
    /// some transcript contains both exons
    fn tx_has_both(&self, a: Ex, b: Ex) -> bool;
}

/// Two exons that share exactly one boundary are the long and short forms of one exon: shared start -> the end varies (an alternative
/// 5' site on '+', 3' on '-'), shared end -> the start varies (3' on '+', 5' on '-'). Returns (5' site, long, short).
pub fn alt35(strand: u8, a: Ex, b: Ex) -> Option<(bool, Ex, Ex)> {
    let minus = strand == b'-';
    if a.0 == b.0 && a.1 != b.1 {
        let (long, short) = if a.1 > b.1 { (a, b) } else { (b, a) };
        Some((!minus, long, short))
    } else if a.1 == b.1 && a.0 != b.0 {
        let (long, short) = if a.0 < b.0 { (a, b) } else { (b, a) };
        Some((minus, long, short))
    } else {
        None
    }
}

/// The retained form of the intron between `up` and `down`: the exon (up.start, down.end) with both ends aligned.
pub fn ri_exon(has_exon: impl Fn(Ex) -> bool, up: Ex, down: Ex) -> Option<Ex> {
    let long = (up.0, down.1);
    (up.1 < down.0 && has_exon(long)).then_some(long)
}

/// Two terminal exons, walking from the terminal end inward (`asc`: upwards along the genome): both start and end shift in
/// the same direction. Some(true) when `f1` is the distal one (farther from the shared exon), None when they do not shift.
pub fn terminal_shift(asc: bool, f1: Ex, f2: Ex) -> Option<bool> {
    let lower1 = if f1.0 < f2.0 && f1.1 < f2.1 {
        true
    } else if f1.0 > f2.0 && f1.1 > f2.1 {
        false
    } else {
        return None;
    };
    Some(lower1 == asc)
}

/// Is any exon of `ea` joined to any exon of `eb` by an intron of the model?
pub fn exons_connected<M: Model + ?Sized>(m: &M, ea: &[Ex], eb: &[Ex]) -> bool {
    ea.iter().any(|&x| {
        eb.iter().any(|&y| {
            let i = if x.1 < y.0 {
                (x.1, y.0)
            } else if y.1 < x.0 {
                (y.1, x.0)
            } else {
                return false;
            };
            m.has_intron(i)
        })
    })
}

/// Exons `a` < `b` between the sites `p` (upstream exon end) and `q` (downstream exon start) are mutually exclusive: both
/// paths p->a->q and p->b->q exist, (a.start, b.end) is not an exon, no intron joins a to b, no intron skips both, and no
/// transcript contains both.
pub fn mxe<M: Model + ?Sized>(m: &M, a: Ex, b: Ex, p: i64, q: i64) -> bool {
    a.1 < b.0
        && p < a.0
        && b.1 < q
        && m.has_intron((p, a.0))
        && m.has_intron((a.1, q))
        && m.has_intron((p, b.0))
        && m.has_intron((b.1, q))
        && !m.has_exon((a.0, b.1))
        && !m.has_intron((a.1, b.0))
        && !m.has_intron((p, q))
        && !m.tx_has_both(a, b)
}
