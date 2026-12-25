//! Is a BAM sorted by coordinate? Told by its records, not by its header (`SO:` may be missing or wrong).
use crate::{BamStream, Record, StreamOpts};
use anyhow::{anyhow, Result};
use std::path::Path;

/// The places (reference, start) a run of records spans; records without a reference come last.
#[derive(Clone, Copy, Default)]
pub struct Span {
    ends: Option<((u32, i32), (u32, i32))>,
    broken: bool,
}

impl Span {
    #[inline]
    pub fn see(&mut self, rec: Record<'_>) {
        let here = (rec.ref_id() as u32, rec.pos());
        match &mut self.ends {
            Some((_, last)) => {
                self.broken |= here < *last;
                *last = here;
            }
            None => self.ends = Some((here, here)),
        }
    }
}

/// The runs of a file, given in its order, are sorted and follow each other.
pub fn in_order(spans: impl IntoIterator<Item = Span>) -> bool {
    let mut end = None;
    spans.into_iter().all(|s| {
        let ok = !s.broken && s.ends.is_none_or(|e| Some(e.0) >= end);
        end = s.ends.map(|e| e.1).or(end);
        ok
    })
}

/// The error for a BAM that is not sorted, with the command that sorts it.
pub fn unsorted(path: &Path) -> anyhow::Error {
    let p = path.display();
    anyhow!("{p}: not sorted by coordinate. Sort it first: hesjc sam sort \"{p}\" -o \"{}\"", path.with_extension("sorted.bam").display())
}

/// Look at the first records only: an unsorted file shows there, before hours of reading.
pub fn check_start(path: &Path) -> Result<()> {
    let mut s = BamStream::open(path, &StreamOpts { batch_bytes: 1 << 19 })?;
    let Some(b) = s.next().transpose()? else { return Ok(()) };
    let mut span = Span::default();
    b.records().for_each(|r| span.see(r));
    if in_order([span]) { Ok(()) } else { Err(unsorted(path)) }
}
