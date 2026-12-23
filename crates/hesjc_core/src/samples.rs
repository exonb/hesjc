//! The `.sjc` scans of a run: all loaded, or read from their files one at a time (a pipeline that only needs one sample at once keeps
//! its memory to the samples being read).
use crate::indexer::sjc::Sjc;

#[derive(Clone, Copy)]
pub enum Samples<'a> {
    Loaded(&'a [Sjc]),
    Files(&'a (dyn Fn(usize) -> anyhow::Result<Sjc> + Sync)),
}

/// samples read at the same time from files, at least (more with more threads: one sample per thread of the run)
pub const LOAD_AT_ONCE: usize = 8;

impl Samples<'_> {
    /// `f` of each sample of `idx` (design indexes), in parallel; from files one sample per thread of the calling pool (at least
    /// `LOAD_AT_ONCE`) read at a time, each dropped after. Every sample is a task of its own (a free thread takes the next one).
    pub fn map<T: Send>(&self, idx: &[usize], f: &(dyn Fn(&Sjc) -> T + Sync)) -> anyhow::Result<Vec<T>> {
        match self {
            Samples::Loaded(v) => Ok(he_par::map(idx, |&i| f(&v[i]))),
            Samples::Files(load) => he_par::map(idx, |&i| load(i).map(|s| f(&s))).into_iter().collect(),
        }
    }
}
