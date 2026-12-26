// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

// Allow unwrap/expect in tests and internal trusted code (e.g. wire format deserializers,
// test fixtures). Production paths should prefer ? or explicit error mapping.
#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]
// The unit tests take reference values from the standard library.
#![cfg_attr(test, allow(clippy::disallowed_methods))]
#![warn(missing_docs)]

//! Core library for RADSex: sex-determination analysis from RAD-Sequencing data.
//!
//! This crate provides the computational core for analyzing RAD-seq data to
//! identify sex-linked markers. It exposes both a Rust API and a C-compatible
//! FFI layer (via cbindgen) for integration with C++, R, and other languages.
//!
//! # Key types
//!
//! - [`markers_table::MarkersTableStream`]: streaming / bounded-memory reader over
//!   marker depth tables (the central data structure for all commands).
//! - [`commands`]: implementations of `process`, `distrib`, `signif`, `pca`, `merge`, etc.
//! - [`stats`]: Bayesian and frequentist tests (Bayes factor, posterior, chi2, Fisher, G-test).
//!
//! All commands are designed to run with O(n_individuals) or bounded temporary
//! memory even on 50 GB+ tables.

pub mod bayes_profile;
pub mod bitset;
pub mod c_api;
pub mod citations;
pub mod commands;
pub mod compute_backend;
pub mod copy_model;
/// Default of every setting, one constant for each.
///
/// cbindgen:ignore
pub mod defaults;
pub mod eft;
pub mod exposure;
pub mod io;
pub mod kmer;
mod ln_reduced;
pub mod marker;
pub mod markers_table;
pub mod ozaki_exact;
pub mod ozaki_ii;
pub mod popmap;
#[cfg(test)]
mod random;
mod read_model;
pub mod run_profile;
pub mod smallest_p;
pub mod source;
mod special;
pub mod stats;
pub mod status;
pub mod test_method;
pub mod versions;
