//! decontX 1.8.0's `decontX`, as the workflow's `decontx.R` calls it, and what the script does with the
//! decontaminated counts (docs/PLAN.md Part F).
//!
//! Milestone M35: the decontamination with the cells' clusters given (decontX's `z`):
//! - [`em`]: the background profile, `decontXInitialize`, `decontXEM` (with MCMCprecision's `fit_dirichlet`,
//!   [`rcompat::dirichlet`]), `decontXLogLik` and `calculateNativeMatrix`, statement by statement;
//! - [`run`]: the library entry point (A3): the label renumbering, `rbeta`'s start from R's stream, the EM's
//!   loop, the decontaminated counts and the workflow's `drop0(round())` and dropped cells;
//! - [`output`]: the files, as text.
//!
//! Nothing here uses BLAS, so every value is R's bit for bit on any machine. decontX's UMAP and its own
//! clustering (M37, M38) are not here yet.

pub mod em;
pub mod umap;
pub mod output;
pub mod run;

use std::fmt;

/// The original implementation this crate reproduces (docs/PLAN.md F1).
pub const REFERENCE: &str = "decontX 1.8.0 decontX (every default, z given, with a background), with MCMCprecision 0.4.2 and R 4.5.3, as decontx.R calls it, then drop0(round())";

/// The errors R's code raises on the call's path, and the port's own refusals.
#[derive(Debug, Clone, PartialEq)]
pub enum DecontxError {
    /// `.processCellLabels`: "No need to decontaminate when only one cluster is in the dataset."
    OneCluster,
    /// `.processCellLabels`: "'z' must be of the same length as the number of cells in the 'counts' matrix."
    LabelsLength { labels: usize, cells: usize },
    /// `.checkCountsDecon`: "Missing value in 'counts' matrix."
    MissingValue,
    /// `.checkDelta`: "'delta' needs to be a numeric vector of length 2 containing positive values."
    Delta,
    /// The background's features are not the counts' (the script selects the raw matrix's rows by the
    /// counts' row names; the port requires the same feature lines).
    FeaturesDiffer,
    /// `fit_dirichlet` failed (a cell without counts makes its contamination NaN).
    Dirichlet(rcompat::dirichlet::DirichletError),
    /// `max(abs(theta.previous - theta))` is NaN: R's `if` stops ("missing value where TRUE/FALSE needed").
    Divergence { iteration: usize },
}

impl fmt::Display for DecontxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DecontxError::OneCluster => write!(f, "no need to decontaminate when only one cluster is in the dataset (decontX's own clustering, the fallback, comes in milestone M38)"),
            DecontxError::LabelsLength { labels, cells } => write!(f, "{labels} labels for {cells} cells"),
            DecontxError::MissingValue => write!(f, "missing value in 'counts' matrix"),
            DecontxError::Delta => write!(f, "'delta' needs to be a numeric vector of length 2 containing positive values"),
            DecontxError::FeaturesDiffer => write!(f, "the background's feature lines are not the counts'"),
            DecontxError::Dirichlet(e) => write!(f, "{e}"),
            DecontxError::Divergence { iteration } => write!(f, "iteration {iteration}: the change in theta is NaN (missing value where TRUE/FALSE needed)"),
        }
    }
}

impl std::error::Error for DecontxError {}
