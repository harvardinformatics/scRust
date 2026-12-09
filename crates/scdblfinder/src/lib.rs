//! scDblFinder 1.24.10's single-sample, cluster-free path, as the workflow's `scdblfinder.R` calls it
//! (docs/PLAN.md Part D). Milestones M20-M22: stages Q1-Q6 of D5.
//!
//! - [`features`] (Q1): the input checks, the ks, the selected features;
//! - [`doublets`] (Q2): the artificial doublets (`getArtificialDoublets`, `createDoublets`);
//! - [`cxds`] (Q3): the matrix `e`, its sizes, and `cxds2`;
//! - [`processing`] (Q4): `.defaultProcessing`: scuttle's normalisation and scater's PCA (BiocSingular's
//!   centre and irlba with implicit centring on the sparse matrix);
//! - [`knn`] (Q5, M21): `.evaluateKNN`: Annoy's neighbours (knncolle's self-removal) and the kNN features;
//! - [`xgbtrain`] (Q6, M22): `.xgbtrain` (xgboost's cross-validation, the rounds, the final fit) and the
//!   predictions, with the `xgboost` crate.
//!
//! Matrices are `scio::sparse::CscMatrix` in R's `dgCMatrix` layout (features x cells), every stored
//! entry as R stores it: explicit zeros matter (cxds2's density test counts them).

pub mod cxds;
pub mod doublets;
pub mod features;
pub mod knn;
pub mod output;
pub mod processing;
pub mod run;
pub mod score;
pub mod threshold;
pub mod xgbtrain;

/// The original implementation this crate reproduces (docs/PLAN.md D1).
pub const REFERENCE: &str = "scDblFinder 1.24.10 (single sample, no clusters) with xgboost 3.2.0.1, BiocSingular 1.26.1 (irlba 2.4.1), scuttle 1.20.0, scater 1.38.1, BiocNeighbors 2.4.0 (Annoy), as scdblfinder.R calls it";
