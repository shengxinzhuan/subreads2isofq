//! Error-correction building blocks: Myers bit-parallel aligner, trace
//! data structures (Rust port of hifiasm 0.25.0's `Levenshtein_distance.h`),
//! overlap types, and windowed overlap realignment (port of hifiasm's
//! `gen_hc_r_alin` error-correction stage).

pub mod align;
pub mod chain;
pub mod consensus;
pub mod count;
pub mod driver;
pub mod ecbin;
pub mod overlap;
pub mod packed;
pub mod paf;
pub mod phase;
pub mod phase_dp;
pub mod phase_lidel;
pub mod qstore;
pub mod qual;
pub mod realign;
pub mod trace;
pub mod tunables;
