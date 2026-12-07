//! Shared sequence foundations for the himt-rs pipeline.
//!
//! Provides fastx streaming IO, 2-bit encoded k-mers, parallel k-mer counting
//! with prefix filtering, six-frame translation and protein alignment
//! primitives. Higher-level crates (`himt-extract`, `himt-correct`,
//! `himt-assemble`) build on these types.

pub mod count;
pub mod fastx;
pub mod kmer;
pub mod protein;
pub mod util;
