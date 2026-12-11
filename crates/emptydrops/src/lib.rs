//! DropletUtils 1.30.0's `emptyDrops`, as the workflow's `emptydrops.R` calls it (docs/PLAN.md Part E).
//! Milestone M29: the deterministic stages of E5, each a port of the R and C code on the call's path;
//! M30: the Monte Carlo, the library entry point and the files.
//!
//! - [`ambient`] (R1): `round`, `.intColSums`, `.get_putative_empty`, `.compute_ambient_stats` and
//!   `.safe_good_turing`;
//! - [`goodturing`] (R1): edgeR 4.8.2's `goodTuring` (the C `good_turing`) and `goodTuringProportions`;
//! - [`logprob`] (R2): `.compute_multinom_prob_data` and `.compute_multinom_prob_rest`, with `alpha = Inf`;
//! - [`knee`] (R4): `barcodeRanks`' knee and inflection (`.barcode_ranks`, `.interpolate_on_curve`);
//! - [`calls`] (R5): `retain`, the p-values given to `p.adjust`, the FDR and the cells;
//! - [`montecarlo`] (R3): `.permute_counter` and the C++ `montecarlo_pval` (dqrng's seeds and `pcg32`,
//!   Boost's alias table), split across threads with the same result;
//! - [`run`]: the library entry point (A3), from the raw counts in memory to every output;
//! - [`output`]: the files, as text.
//!
//! Matrices are `scio::sparse::CscMatrix` in R's `dgCMatrix` layout
//! (features x barcodes). Nothing here uses BLAS, so every stage is exact on any machine.

pub mod ambient;
pub mod calls;
pub mod goodturing;
pub mod knee;
pub mod logprob;
pub mod montecarlo;
pub mod output;
pub mod run;

use std::fmt;

/// The original implementation this crate reproduces (docs/PLAN.md E1).
pub const REFERENCE: &str = "DropletUtils 1.30.0 emptyDrops (every default), with edgeR 4.8.2, dqrng 0.3.2, BH 1.90.0-1 and R 4.5.3, as emptydrops.R calls it";

/// The errors R's code raises on the call's path.
#[derive(Debug, Clone, PartialEq)]
pub enum EmptyDropsError {
    /// `as.integer` of a column total beyond R's integer range (R gives `NA` with a warning, which the
    /// Monte Carlo cannot use).
    TotalOutOfRange { barcode: usize },
    /// `.compute_ambient_stats`: "no counts available to estimate the ambient profile".
    NoAmbientCounts,
    /// `barcodeRanks`: "insufficient unique points for computing knee/inflection points".
    InsufficientPoints,
    /// `findInterval`'s check in `barcodeRanks`: "'vec' must be sorted non-decreasingly and not contain NAs".
    NotSorted,
}

impl fmt::Display for EmptyDropsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EmptyDropsError::TotalOutOfRange { barcode } => {
                write!(f, "the total of barcode {} is beyond R's integer range", barcode + 1)
            }
            EmptyDropsError::NoAmbientCounts => write!(f, "no counts available to estimate the ambient profile"),
            EmptyDropsError::InsufficientPoints => {
                write!(f, "insufficient unique points for computing knee/inflection points")
            }
            EmptyDropsError::NotSorted => write!(f, "'vec' must be sorted non-decreasingly and not contain NAs"),
        }
    }
}

impl std::error::Error for EmptyDropsError {}
