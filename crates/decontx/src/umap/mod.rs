//! decontX's UMAP (docs/PLAN.md F1 step 4, F3; milestone M37): `.decontxInitializeZ`'s `logNormCounts` and
//! `scater::calculateUMAP(sce, ntop = 5000, n_threads = 1)`, which calls uwot 0.2.5's `umap(X, n_neighbors =
//! 15, n_components = 2, pca = 50, n_threads = 1)`, inside `withr::with_seed(12345, ...)`. Stage by stage, as
//! M33's instrumented runs dump them:
//! - [`topgenes`] (U0): the logcounts' `rowVars` (DelayedArray's blocks) and the top genes;
//! - [`pca`] (U1): `pca_init`, irlba's `prcomp_irlba` with implicit centring;
//! - [`nn`] and [`fnn`] (U2): FNN's kd-tree or Annoy;
//! - [`graph`] (U3, U5): the fuzzy graph, the pruning and the epochs per sample;
//! - [`spectral`] and [`spectra`] (U4): the spectral initialisation, RSpectra's Lanczos;
//! - [`sgd`] (U6): the float SGD with uwot's PCG32 seeding;
//! - [`umap`]: the stages chained, then centred.

pub mod fnn;
pub mod graph;
pub mod nn;
pub mod pca;
pub mod sgd;
pub mod spectra;
pub mod spectral;
pub mod topgenes;
use rcompat::rng::RRng;
use scio::CscMatrix;

/// uwot's `find_ab_params(spread = 1, min_dist = 0.01)`: `nls` on fixed data, so always these two numbers
/// (`a`, `b`). The tests check them against every instrumented run's `u5_ab.json`.
pub const AB: (f64, f64) = (1.8956058658800192, 0.80063784415825956);

/// decontX's UMAP and its stages.
#[derive(Debug, Clone)]
pub struct Umap {
    /// `DecontX_UMAP_1` and `DecontX_UMAP_2`, `n x 2` column-major.
    pub coords: Vec<f64>,
    pub top: Vec<usize>,
    pub nn_method: &'static str,
    pub init_method: &'static str,
    pub n_epochs: u32,
    pub edges: usize,
}

/// `.decontxInitializeZ`'s `logNormCounts(sce)` and `calculateUMAP(sce, ntop = var_genes, n_threads = 1)`
/// inside `with_seed(seed, ...)`, for the cells' counts (`genes x cells`). R's stream is the one `with_seed`
/// sets (`RRng::new(seed)`): the outer stream is untouched. `threads` only changes the speed.
pub fn umap(counts: &CscMatrix, var_genes: usize, seed: i32, threads: usize) -> Result<Umap, String> {
    let sf = scdblfinder::processing::library_size_factors(counts);
    let lc = scdblfinder::processing::normalize_counts(counts, &sf)?;
    let mut rng = RRng::new(seed);
    // U0
    let rv = topgenes::delayed_row_vars(&lc);
    let top = topgenes::top_rows(&rv, var_genes);
    let n = lc.ncol;
    let x = topgenes::dense_cells_by_rows(&lc, &top);
    drop(lc);
    // U1: pca = min(50, dim(x)), used when ncol(X) > pca
    let d = top.len();
    let ndim = 50.min(n).min(d);
    let (x, d) = if d > ndim { (pca::pca_init(&x, n, d, ndim, &mut rng, threads)?, ndim) } else { (x, d) };
    // U2, U3
    let k = 15;
    if n < k {
        return Err(format!("{n} cells: fewer than n_neighbors = 15"));
    }
    let nnr = nn::find_nn(&x, n, d, k, threads)?;
    let (v, _) = graph::fuzzy_simplicial_set(&nnr.idx, &nnr.dist, n, k);
    // U4
    let ini = spectral::init(&v, &x, &mut rng)?;
    // U5, U6
    let n_epochs: u32 = if n <= 10000 { 500 } else { 200 };
    let pruned = graph::prune(&v, n_epochs as f64);
    let tail: Vec<u32> = (0..pruned.ncol).flat_map(|j| std::iter::repeat_n(j as u32, pruned.p[j + 1] - pruned.p[j])).collect();
    let eps = graph::epochs_per_sample(&pruned.x, n_epochs as f64);
    // t(embedding): 2 x n
    let mut emb = vec![0.0; 2 * n];
    for i in 0..n {
        emb[2 * i] = ini.coords[i];
        emb[2 * i + 1] = ini.coords[n + i];
    }
    let out = sgd::optimize_layout(&emb, n, &sgd::Graph { head: &pruned.i, tail: &tail, epochs_per_sample: &eps }, n_epochs, AB.0, AB.1, &mut rng);
    // t(), then scale(center = TRUE, scale = FALSE)
    let mut coords = vec![0.0; 2 * n];
    for c in 0..2 {
        let col: Vec<f64> = (0..n).map(|i| out[2 * i + c]).collect();
        let mean = rcompat::summary::col_means(&col, n, 1)[0];
        for i in 0..n {
            coords[c * n + i] = col[i] - mean;
        }
    }
    Ok(Umap { coords, top, nn_method: nnr.method, init_method: ini.method, n_epochs, edges: pruned.nnz() })
}
