//! The preparation step of the published splicing tools, from `.sjc` reads and a `.jcdb` annotation: their events (or clusters,
//! exonic bins) and the counts of every sample, in memory and as the files the tools read. One module per tool,
//! each with the same parts:
//!
//! - `EvParams`: what decides the events and the counts, with the tool's defaults;
//! - the types of its events and counts;
//! - `prep(annotation, samples, params)`: both at once, the samples in parallel;
//! - `export`: the files of the tool, into any [`he_rec::dest::Dest`].
//!
//! There is no group, test or threshold on a difference here: a program that tests the events takes the types of `prep`.
#![allow(non_snake_case)]
#![allow(clippy::too_many_arguments)]
pub mod dexseq;
pub mod epbam;
pub mod lc;
pub mod lsv;
pub mod rmats;
pub mod rules;
pub mod shiba;

pub(crate) use hesjc_core::{geom, indexer, jmat, util};
