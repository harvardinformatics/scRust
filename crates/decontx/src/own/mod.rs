//! decontX's own clustering (docs/PLAN.md F1 step 4, F3 source (c); milestone M38): `.decontxInitializeZ` with
//! `z = NULL`. On decontX's UMAP ([`crate::umap`]), `dbscan::dbscan(umap, eps)` with `eps` cut by a quarter
//! while one label results (at most nine calls; the noise label 0 counts as a cluster); [`dbscan`] ports dbscan
//! 1.2.7's `dbscan_int` with ANN's fixed-radius search.
//!
//! If every call gives one label, decontX falls back to `stats::kmeans(t(logcounts(sce)), 2)`. The logcounts
//! are a `dgCMatrix`, and decontX does not import Matrix's `t`, so base R's `t.default` stops with "argument is
//! not a matrix": decontX 1.8.0 never returns from that path on sparse counts (M38's R runs with
//! `dbscanEps = 1e-6`, on tiers T and P in both profiles). The port stops there too (the user's decision of
//! 2026-12-16), so it has no `kmeans`.

pub mod dbscan;

/// What decontX's own clustering did.
#[derive(Debug, Clone, PartialEq)]
pub struct Own {
    /// Each `dbscan` call: its `eps` and labels (0 for noise).
    pub dbscan: Vec<(f64, Vec<i32>)>,
    /// The labels decontX takes as `z`: the last `dbscan` call's.
    pub z: Vec<i32>,
}

/// R's error on the `kmeans` fallback (`t.default` on the sparse logcounts).
pub const KMEANS_ERROR: &str = "DBSCAN gave one label at every eps, and decontX's fallback, stats::kmeans(t(logcounts(sce)), 2), stops in R (decontX 1.8.0 calls base R's t on the sparse logcounts: \"argument is not a matrix\"); try a larger --dbscan-eps, or give clusters";

/// `.decontxInitializeZ`'s clustering, after its UMAP (`umap`, `n x 2` column-major), from `dbscanEps = eps`.
/// Nothing draws from R's stream. Err with [`KMEANS_ERROR`] where decontX reaches `kmeans`.
pub fn own_clusters(umap: &[f64], n: usize, eps: f64) -> Result<Own, String> {
    let mut eps = eps;
    let mut total = 1usize;
    let mut iter = 1;
    let mut calls: Vec<(f64, Vec<i32>)> = Vec::new();
    // while (totalClusters <= 1 & dbscanEps > 0 & iter < 10)
    while total <= 1 && eps > 0.0 && iter < 10 {
        let lab = dbscan::dbscan(umap, n, 2, eps);
        let used = eps;
        eps -= 0.25 * eps;
        total = lab.iter().collect::<std::collections::HashSet<_>>().len();
        calls.push((used, lab));
        iter += 1;
    }
    // if (totalClusters == 1) kmeans; else resDbscan$cluster (more than one label needs a call)
    if total == 1 || calls.is_empty() {
        return Err(KMEANS_ERROR.into());
    }
    let z = calls.last().expect("a call").1.clone();
    Ok(Own { dbscan: calls, z })
}
