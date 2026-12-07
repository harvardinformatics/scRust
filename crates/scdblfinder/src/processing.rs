//! Stage Q4: scDblFinder's `.defaultProcessing(e)` (`R/misc.R`; docs/PLAN.md D1 step 5), the
//! normalisation and the PCA of `e` (features x cells: the real cells, then the artificial
//! doublets).
//!
//! The code path, read in the pinned sources:
//!
//! 1. `doNorm <- ncol(e) <= 50000`. If so, `e <- normalizeCounts(e)` inside a `tryCatch` that
//!    turns an error into a warning and keeps `e` as it was. scuttle 1.20.0 (`normalizeCounts`
//!    "ANY" method, then the `dgCMatrix` `.internal_transformer`):
//!    - `librarySizeFactors`: `lib.sizes <- colSums(x)` (Matrix's `Csparse_colsum`: each column's
//!      stored values added in order, in double, from 0), `lib.sizes / mean(lib.sizes)`;
//!    - `.center.size.factors`: `sf / mean(sf)` (`mean()` is R's: long-double sum over n plus
//!      the mean residual);
//!    - stops with "size factors should be positive" unless every factor is finite and > 0;
//!    - `.transform_sparse`: `x@x <- x@x / rep(sf, diff(x@p))`, then `log1p(x@x) / log(2)` (glibc
//!      `log1p` and `log`), on the stored values only; explicit zeros stay stored.
//! 2. `scater::calculatePCA(e, ncomponents = dims, subset_row = seq_len(nrow(e)), ntop =
//!    nrow(e), BSPARAM = IrlbaParam())` (scater 1.38.1): `.get_mat_for_reddim` computes row
//!    variances only for `percentVar` (no effect on the PCs), keeps every row in order and
//!    transposes (`t(e)`, a `dgCMatrix`, cells x features). BiocSingular 1.26.1's `runPCA` →
//!    `runSVD` → `runIrlbaSVD(k = nu = nv = dims, center = TRUE, extra.work = 7)`: with one
//!    worker, `compute_center` (column means of `t(e)`, [`pca::sparse::compute_center`]) and
//!    `irlba(work = dims + 7, nu = dims, nv = dims, A = t(e), center = those means)`, irlba's R
//!    loop with implicit centring and Matrix's sparse products ([`pca::sparse`]); then
//!    `res$v[, 1:nv]`, `head(res$d, k)`.
//! 3. The PCs: `sweep(u, 2, d, "*")`, each `u[i, j] * d[j]` (`sdev` and the rotation are not
//!    used by scDblFinder).
//!
//! No BLAS call is made by the normalisation or the centre; irlba's dense products (the norms,
//! the reorthogonalisations, the restarts, `svd(B)`) are OpenBLAS's, as in R.

use pca::sparse::{compute_center, transpose, SparseCentered};
use pca::{irlba_op, Irlba, IrlbaParams, PcaError};
use rcompat::RRng;
use scio::sparse::CscMatrix;
use std::fmt;

/// `.defaultProcessing`'s threshold: normalise when `ncol(e) <= 50000`.
pub const NORM_MAX_COLS: usize = 50_000;

/// Why `.defaultProcessing` stops.
#[derive(Debug)]
pub enum ProcessingError {
    Input(String),
    Pca(PcaError),
}

impl fmt::Display for ProcessingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ProcessingError::Input(m) => f.write_str(m),
            ProcessingError::Pca(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for ProcessingError {}

impl From<PcaError> for ProcessingError {
    fn from(e: PcaError) -> Self {
        ProcessingError::Pca(e)
    }
}

/// `.defaultProcessing`'s results and its intermediate values.
#[derive(Debug, Clone)]
pub struct Processed {
    /// `doNorm` (`ncol(e) <= 50000`)
    pub do_norm: bool,
    /// the centred library-size factors, one per column of `e`, when `doNorm` (also when
    /// `normalizeCounts` then stopped on them)
    pub size_factors: Option<Vec<f64>>,
    /// R's warning when `normalizeCounts` stopped (`e` is then used unnormalised)
    pub norm_warning: Option<String>,
    /// `e` as given to the PCA (normalised when `doNorm` and no error), features x cells
    pub e: CscMatrix,
    /// BiocSingular's centre: the column means of `t(e)`, one per feature
    pub center: Vec<f64>,
    /// irlba's value (`d`, `u` (cells x dims), `v` (features x dims), `iter`, `mprod`, ...)
    pub irlba: Irlba,
    /// `ncol(e)`
    pub ncells: usize,
    /// number of components
    pub dims: usize,
    /// the PCs, `sweep(u, 2, d, "*")`: `ncells x dims`, column-major
    pub pca: Vec<f64>,
    /// R's `.Random.seed` when irlba starts
    pub rng_irlba_entry: Vec<i32>,
}

impl Processed {
    /// Component `c` (0-based) of the PCs.
    pub fn pc(&self, c: usize) -> &[f64] {
        &self.pca[c * self.ncells..(c + 1) * self.ncells]
    }
}

/// scuttle's centred library-size factors of `e`: `colSums(e) / mean(colSums(e))`, then divided
/// by their own `mean()`.
pub fn library_size_factors(e: &CscMatrix) -> Vec<f64> {
    let lib: Vec<f64> = (0..e.ncol)
        .map(|j| {
            let mut s = 0.0f64;
            for &v in e.col(j).1 {
                s += v;
            }
            s
        })
        .collect();
    let m = rcompat::mean(&lib, false);
    let sf: Vec<f64> = lib.iter().map(|l| l / m).collect();
    let m2 = rcompat::mean(&sf, false);
    sf.iter().map(|s| s / m2).collect()
}

/// `normalizeCounts(e)` on a `dgCMatrix` with size factors `sf`: `log1p(x / sf) / log(2)` on the
/// stored values. Errors as scuttle stops.
pub fn normalize_counts(e: &CscMatrix, sf: &[f64]) -> Result<CscMatrix, String> {
    if e.nrow == 0 {
        // return(x + 0)
        return Ok(e.clone());
    }
    if sf.len() != e.ncol {
        return Err("number of size factors does not equal 'ncol(x)'".into());
    }
    if !sf.iter().all(|s| s.is_finite() && *s > 0.0) {
        return Err("size factors should be positive".into());
    }
    let ln2 = rcompat::libm::log(2.0);
    let mut out = e.clone();
    for j in 0..e.ncol {
        for x in &mut out.x[e.p[j]..e.p[j + 1]] {
            *x = rcompat::libm::log1p(*x / sf[j]) / ln2;
        }
    }
    Ok(out)
}

/// `.defaultProcessing(e, dims)` with `doNorm` as scDblFinder sets it (`ncol(e) <= 50000`):
/// `e` is features x cells (a valid `dgCMatrix`); draws irlba's start vector (and any further
/// vectors) from `rng` as R does. `threads` only changes the speed.
pub fn default_processing(e: &CscMatrix, dims: usize, rng: &mut RRng, threads: usize) -> Result<Processed, ProcessingError> {
    e.validate().map_err(|m| ProcessingError::Input(format!("default_processing: e is not a valid dgCMatrix: {m}")))?;
    let do_norm = e.ncol <= NORM_MAX_COLS;
    let mut size_factors = None;
    let mut norm_warning = None;
    let mut normed = None;
    if do_norm {
        let sf = library_size_factors(e);
        match normalize_counts(e, &sf) {
            Ok(x) => normed = Some(x),
            // tryCatch(..., error = function(er) warning("Error in calculating norm factors:", er))
            Err(m) => norm_warning = Some(format!("Error in calculating norm factors:{m}")),
        }
        size_factors = Some(sf);
    }
    let e = normed.unwrap_or_else(|| e.clone());

    // calculatePCA: t(e), cells x features
    let a = transpose(&e);
    if dims == 0 {
        return Err(ProcessingError::Input("default_processing: dims must be positive".into()));
    }
    // check_numbers(limit = min(dim(x)) - 1): fewer components, with a warning, if too many
    let limit = a.nrow.min(a.ncol).saturating_sub(1);
    let k = dims.min(limit);
    if k == 0 {
        return Err(ProcessingError::Input(format!("default_processing: a {} x {} matrix has no components", a.nrow, a.ncol)));
    }
    let center = compute_center(&a);
    let op = SparseCentered::new(&a, Some(&center), threads);
    let params = IrlbaParams { work: Some(k + 7), ..IrlbaParams::default() };
    let rng_irlba_entry = rng.random_seed();
    let ir = irlba_op(&op, k, &params, rng)?;
    let ncells = a.nrow;
    // sweep(u, 2, d, "*")
    let mut pca = ir.u.clone();
    for (c, d) in ir.d.iter().enumerate() {
        for x in &mut pca[c * ncells..(c + 1) * ncells] {
            *x *= d;
        }
    }
    Ok(Processed { do_norm, size_factors, norm_warning, e, center, irlba: ir, ncells, dims: k, pca, rng_irlba_entry })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn size_factors_and_log() {
        let e = CscMatrix { nrow: 3, ncol: 2, p: vec![0, 2, 4], i: vec![0, 2, 1, 2], x: vec![1.0, 3.0, 0.0, 2.0] };
        let sf = library_size_factors(&e);
        assert!((sf[0] - 4.0 / 3.0).abs() < 1e-15 && (sf[1] - 2.0 / 3.0).abs() < 1e-15);
        let n = normalize_counts(&e, &sf).unwrap();
        assert_eq!(n.x[2], 0.0);
        assert_eq!(n.x[3], rcompat::libm::log1p(2.0 / sf[1]) / rcompat::libm::log(2.0));
        let z = CscMatrix { nrow: 2, ncol: 2, p: vec![0, 1, 1], i: vec![0], x: vec![1.0] };
        assert!(normalize_counts(&z, &library_size_factors(&z)).is_err());
    }
}
