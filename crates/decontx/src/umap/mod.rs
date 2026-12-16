//! decontX's UMAP (docs/PLAN.md F1 step 4, F3; milestone M37): `.decontxInitializeZ`'s `logNormCounts` and
//! `scater::calculateUMAP(sce, ntop = 5000, n_threads = 1)`, which calls uwot 0.2.5's `umap(X, n_neighbors =
//! 15, n_components = 2, pca = 50, n_threads = 1)`, inside `withr::with_seed(12345, ...)`. Stage by stage, as
//! M33's instrumented runs dump them:
//! - [`topgenes`] (U0): the logcounts' `rowVars` (DelayedArray's blocks) and the top genes;
//! - [`pca`] (U1): `pca_init`, irlba's `prcomp_irlba` with implicit centring.

pub mod fnn;
pub mod graph;
pub mod nn;
pub mod pca;
pub mod sgd;
pub mod spectra;
pub mod spectral;
pub mod topgenes;
