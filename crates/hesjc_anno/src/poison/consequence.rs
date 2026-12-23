//! Pure sequence-based insertion assessment, separate from NMD annotation. [P-6, P-7]

#[derive(Clone, Debug)]
pub struct Consequence {
    pub status: &'static str,
    /// Transcript-oriented, 0-based stop start / distance from stop end to last junction.
    pub stop: Option<usize>,
    pub distance: Option<i64>,
    pub frameshift: bool,
}

pub fn revcomp(v: &[u8]) -> Vec<u8> {
    v.iter().rev().map(|c| match c.to_ascii_uppercase() {
        b'A'=>b'T', b'C'=>b'G', b'G'=>b'C', b'T'=>b'A', _=>b'N'
    }).collect()
}

fn stop(v: &[u8], start: usize) -> Option<usize> {
    v.get(start..)?.chunks_exact(3).position(|c| matches!(c, b"TAA" | b"TAG" | b"TGA")).map(|i| start+3*i)
}

/// Reference is the complete mature coding transcript (including UTRs); insertion is in
/// transcript orientation. The annotated CDS may include or exclude its terminal stop.
pub fn insertion__consequence(reference: &[u8], inserted: &[u8], cds: (usize,usize), at: usize,
    last_junction: usize, threshold: i64) -> Consequence {
    let mut out = Consequence { status:"reference_orf_unresolved",stop:None,distance:None,frameshift:inserted.len()%3!=0 };
    let (start,end)=cds;
    if start >= end || end > reference.len() || at > reference.len() || (end-start)%3!=0
        || reference.get(start..start+3) != Some(&b"ATG"[..]) { return out; }
    if reference.iter().chain(inserted).any(|c| !matches!(c,b'A'|b'C'|b'G'|b'T')) {
        out.status="ambiguous_sequence"; return out;
    }
    let Some(normal_stop)=stop(reference,start) else { return out };
    if normal_stop != end && normal_stop+3 != end { return out; }
    if at <= start || at >= end { out.status="outside_cds"; return out; }
    let mut alt=Vec::with_capacity(reference.len()+inserted.len());
    alt.extend_from_slice(&reference[..at]); alt.extend_from_slice(inserted); alt.extend_from_slice(&reference[at..]);
    let Some(ptc)=stop(&alt,start) else { out.status="no_stop"; return out };
    out.stop=Some(ptc);
    let last=(last_junction+inserted.len()).max(at+inserted.len());
    let distance=last as i64-(ptc+3) as i64;
    out.distance=Some(distance);
    out.status=if ptc >= normal_stop+inserted.len() { "no_premature_stop" }
        else if distance > threshold { "ptc_nmd_predicted" } else { "ptc_nmd_escape" };
    out
}
