//! SQL on `.sjc` files and the annotation: `parse` a text into a typed `Query`, `run` it on an opened `Set`. A query reads one table
//! (`tables`: one function each, from a unit of the table to its records); conditions on sample, chromosome, position, region and gene
//! choose the units and blocks that are read, the others are tested on the decoded record, aggregates fold where the records are
//! decoded. The rows do not depend on the number of threads. Coordinates are 0-based half-open.
mod exec;
mod parse;
mod tables;
pub mod text;
pub mod types;

pub use exec::{open, run};
pub use parse::parse;
pub use tables::VIEWS;
pub use types::{Query, Report, Set, Val};

#[cfg(test)]
mod tests;
