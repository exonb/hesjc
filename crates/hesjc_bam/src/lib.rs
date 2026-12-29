//! Streaming BAM reading as tasks of the process's pool (`he_par`), memory bounded by the batches in flight.
//!
//! he_zip inflates the BGZF blocks in parallel and hands out chunks in file order; a framer cuts the records into batches and
//! hands each to the consumer (`stream::stream`), or to an iterator (`BamStream`).
pub mod cmp;
pub mod longcmp;
pub mod index;
pub mod order;
pub mod record;
pub mod sort;
pub mod stream;
pub mod types;
pub mod write;

pub use record::{Aux, AuxIter, Record};
pub use write::{BamOut, Core, Piece, Raw};
pub use types::Site;
pub use stream::{header, stream_work, BamStream, Batch, Feed, Header, StreamOpts, Work};
