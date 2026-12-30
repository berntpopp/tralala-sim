//! tralala-core: the pure, deterministic engine of tralala.
//!
//! Rules (enforced by review and tests):
//! - no file, network or process I/O, no clock, no threads: callers pass bytes and structs;
//! - every random draw comes from [`rng::Stream`], derived from (master seed, stream path);
//! - no locus-specific code: everything locus-specific is data in a [`pack::Pack`].
//!
//! Data flow: [`config::RunConfig`] + [`pack::Pack`] → [`sample::resolve`] (genotype) →
//! [`grammar`] (unit chains) → [`allele::assemble`] (sequence + coordinate map) →
//! [`library`] (per-haplotype read quantities; [`artefact`] molecules) → [`adapter::ReadSimulator`] → [`truth`].

pub mod adapter;
pub mod aligner;
pub mod allele;
pub mod artefact;
pub mod assay;
pub mod capture;
pub mod cas9;
pub mod config;
pub mod emit;
pub mod error;
pub mod fingerprint;
pub mod fit;
pub mod grammar;
pub mod library;
pub mod meiosis;
pub mod pack;
pub mod pedigree;
pub mod rng;
pub mod sample;
pub mod snp;
pub mod somatic;
pub mod sweep;
pub mod truth;

pub use error::{Error, Result};
