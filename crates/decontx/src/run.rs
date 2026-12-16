//! The library entry point (docs/PLAN.md A3, F3; milestone M35): `decontX(x, z, background, seed)` as the
//! workflow's `decontx.R` calls it, then the script's `drop0(round())` and the cells left with no counts, from
//! the counts in memory to everything the files hold, with no file I/O. `scrust decontx` reads, calls [`run`]
//! and writes.

use crate::em::{self, Profile, Step};
use crate::DecontxError;
use rcompat::beta::RBeta;
use rcompat::dirichlet::FitDirichlet;
use rcompat::rng::RRng;
use scio::{Counts, CscMatrix};
use std::borrow::Cow;
use std::collections::HashSet;

/// The call's parameters: `decontX`'s (the `"ANY"` method's defaults: `maxIter = 500`, `delta = c(10, 10)`,
/// `estimateDelta = TRUE`, `convergence = 0.001`, `iterLogLik = 10`, `varGenes = 5000`, `dbscanEps = 1`,
/// `seed = 12345`).
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    pub max_iter: usize,
    pub delta: [f64; 2],
    pub estimate_delta: bool,
    pub convergence: f64,
    pub iter_loglik: usize,
    /// `varGenes` and `dbscanEps`: decontX's UMAP (M37) and own clustering (M38).
    pub var_genes: usize,
    pub dbscan_eps: f64,
    pub seed: i32,
    /// Compute decontX's UMAP (`--umap`, decision F-3; milestone M37). decontX always computes it, but with the
    /// clusters given nothing else uses it.
    pub umap: bool,
}

impl Params {
    /// The workflow's call: every default, `seed = WORKFLOW_SEED` (12345).
    pub fn workflow() -> Params {
        Params { max_iter: 500, delta: [10.0, 10.0], estimate_delta: true, convergence: 0.001, iter_loglik: 10, var_genes: 5000, dbscan_eps: 1.0, seed: 12345, umap: false }
    }
}

/// Where the cells' clusters come from (docs/PLAN.md F3).
#[derive(Debug, Clone, PartialEq)]
pub enum Labels {
    /// One label per cell, in the counts' column order (source (a), `--clusters`, or (b), computed by the caller
    /// through the clustering chain): decontX's `z`. Only the partition and the cells' order matter.
    Given(Vec<String>),
    /// decontX's own clustering (source (c), `--own-clusters`, `z = NULL`; milestone M38): its UMAP, then DBSCAN
    /// (and an error where decontX's `kmeans` fallback stops in R).
    Own,
}

/// Sees each stage as it ends, and each EM iteration.
pub trait Observer {
    fn phase(&mut self, _name: &str) {}
    /// After iteration `iter` (1-based): `decontXEM`'s result, and the divergence the loop computed.
    fn iteration(&mut self, _iter: usize, _step: &Step, _divergence: f64) {}
}

/// An observer that does nothing.
pub struct NoObserver;

impl Observer for NoObserver {}

/// The background (`.checkBackground`, then the profile).
#[derive(Debug, Clone, PartialEq)]
pub struct Background {
    /// The raw matrix's barcodes, and those dropped as cells' (`colnames(background) %in% colnames(x)`).
    pub barcodes_before: usize,
    pub barcodes_in_cells: usize,
    /// `sum(colSums(background))` of the barcodes kept (R's long-double `sum` of Matrix's column sums).
    pub total: f64,
    /// `rowSums(background) + 1e-20`.
    pub eta_tilda: Vec<f64>,
}

impl Background {
    pub fn barcodes(&self) -> usize {
        self.barcodes_before - self.barcodes_in_cells
    }
}

/// What decontX takes from the background (the raw matrix): `.checkBackground` drops the barcodes that are
/// the cells' (`colnames(background) %in% colnames(x)`), then `rowSums(background)` (Matrix's
/// `Csparse_rowsum`: a `double` per row from 0, the stored entries added column by column in stored order)
/// and the kept columns' `colSums` (each a `double` from 0 in stored order). Entries go in with
/// [`add`](Self::add) in the matrix's stored order (column-major, rows increasing within a column), so a
/// reader can add them as it reads the raw matrix: the sums are those of the whole matrix in memory.
#[derive(Debug, Clone, PartialEq)]
pub struct BackgroundSums {
    /// The raw matrix's feature lines (they must be the counts').
    pub feature_lines: Vec<String>,
    pub barcodes_before: usize,
    pub barcodes_in_cells: usize,
    /// Per row of the raw matrix.
    pub rowsum: Vec<f64>,
    /// Per kept column, in order.
    pub colsums: Vec<f64>,
    /// Per raw column: its place among the kept ones (`usize::MAX` for a cell's barcode).
    kept: Vec<usize>,
}

impl BackgroundSums {
    /// Empty sums for a raw matrix with these barcodes and feature lines, the cells' barcodes dropped.
    pub fn new(cells: &[String], raw_barcodes: &[String], feature_lines: Vec<String>) -> BackgroundSums {
        let cells: HashSet<&str> = cells.iter().map(|b| b.as_str()).collect();
        let mut n = 0;
        let kept: Vec<usize> = raw_barcodes
            .iter()
            .map(|b| {
                if cells.contains(b.as_str()) {
                    usize::MAX
                } else {
                    n += 1;
                    n - 1
                }
            })
            .collect();
        BackgroundSums { rowsum: vec![0.0; feature_lines.len()], feature_lines, barcodes_before: raw_barcodes.len(), barcodes_in_cells: raw_barcodes.len() - n, colsums: vec![0.0; n], kept }
    }

    /// Adds the raw matrix's entry (`row`, `col`; 0-based), the next in stored order.
    #[inline]
    pub fn add(&mut self, row: u32, col: u32, x: f64) {
        let k = self.kept[col as usize];
        if k != usize::MAX {
            self.rowsum[row as usize] += x;
            self.colsums[k] += x;
        }
    }

    /// The sums of a raw matrix in memory.
    pub fn from_counts(raw: &Counts, cells: &[String]) -> BackgroundSums {
        let mut s = BackgroundSums::new(cells, &raw.barcodes, raw.feature_lines.clone());
        for j in 0..raw.n_cells() {
            let (rows, xs) = raw.matrix.col(j);
            for (&i, &x) in rows.iter().zip(xs) {
                s.add(i, j as u32, x);
            }
        }
        s
    }
}

/// One EM iteration, as the loop saw it.
#[derive(Debug, Clone, PartialEq)]
pub struct Iteration {
    pub divergence: f64,
    pub delta: Vec<f64>,
    /// `fit_dirichlet`'s fixed-point steps, and whether it restarted from `runif` (both `None` without
    /// `estimateDelta`).
    pub fit_steps: Option<i32>,
    pub fit_restarted: Option<bool>,
    pub fit_constant: Option<f64>,
}

/// Everything the call computes and the files hold.
#[derive(Debug, Clone)]
pub struct Decontaminated {
    pub params: Params,
    /// The cells (decontX's `x`), in input order.
    pub barcodes: Vec<String>,
    pub feature_lines: Vec<String>,
    /// The labels given (`z`), and decontX's (`.processCellLabels`: renumbered 1..K by first appearance).
    pub labels: Vec<String>,
    pub z: Vec<u32>,
    pub k: usize,
    pub background: Option<Background>,
    /// `rbeta(nC, delta[1], delta[2])`, and R's `.Random.seed` after `with_seed(seed)`, after `rbeta` and
    /// after the EM (it differs from the one after `rbeta` only if a `fit_dirichlet` restarted).
    pub theta0: Vec<f64>,
    pub rng_before: Vec<i32>,
    pub rng_after_rbeta: Vec<i32>,
    pub rng_after_em: Vec<i32>,
    /// `estimates$all_cells`.
    pub phi: Profile,
    pub eta: Profile,
    pub theta: Vec<f64>,
    pub delta: Vec<f64>,
    pub contamination: Vec<f64>,
    pub loglik: Vec<f64>,
    /// `iteration` (`iter - 1`), whether the loop stopped on convergence, and each iteration.
    pub iteration: usize,
    pub converged: bool,
    pub iterations: Vec<Iteration>,
    /// `decontXcounts`: the input's stored pattern, unrounded.
    pub unrounded: Counts,
    /// The script's `drop0(round(decontXcounts))` without the cells left with no counts; `dropped` flags
    /// those, one per input cell.
    pub decontaminated: Counts,
    pub dropped: Vec<bool>,
    /// decontX's UMAP (`estimates$all_cells$UMAP`), with `--umap` or decontX's own clustering.
    pub umap: Option<crate::umap::Umap>,
    /// decontX's own clustering (`Labels::Own`): each DBSCAN call.
    pub own: Option<crate::own::Own>,
}

impl Decontaminated {
    pub fn n_cells(&self) -> usize {
        self.barcodes.len()
    }

    pub fn n_features(&self) -> usize {
        self.feature_lines.len()
    }

    pub fn n_dropped(&self) -> usize {
        self.dropped.iter().filter(|&&d| d).count()
    }
}

/// `.processCellLabels(z)`: an error below two clusters; otherwise `plyr::mapvalues(z, unique(z),
/// seq_along(unique(z)))` then `as.factor`, whose codes are the new values (1..K). Returned 0-based, with K.
pub fn renumber(labels: &[String]) -> Result<(Vec<u32>, usize), DecontxError> {
    let mut seen: Vec<&str> = Vec::new();
    let mut index = std::collections::HashMap::new();
    let z = labels
        .iter()
        .map(|l| {
            *index.entry(l.as_str()).or_insert_with(|| {
                seen.push(l.as_str());
                (seen.len() - 1) as u32
            })
        })
        .collect();
    if seen.len() < 2 {
        return Err(DecontxError::OneCluster);
    }
    Ok((z, seen.len()))
}

/// R's `round(x)` (digits 0: `nearbyint`, ties to even) and `Matrix::drop0`, then the cells whose rounded
/// counts are all zero dropped (`colSums(.) > 0`; the values are positive). Returns the counts and the flags.
pub fn round_and_drop(m: &CscMatrix, values: &[f64]) -> (CscMatrix, Vec<bool>) {
    let mut p = vec![0usize];
    let (mut i, mut x) = (Vec::new(), Vec::new());
    let mut dropped = Vec::with_capacity(m.ncol);
    for j in 0..m.ncol {
        let start = i.len();
        for k in m.p[j]..m.p[j + 1] {
            let v = values[k].round_ties_even();
            if v != 0.0 {
                i.push(m.i[k]);
                x.push(v);
            }
        }
        let sum: f64 = x[start..].iter().fold(0.0, |s, &v| s + v);
        if sum > 0.0 {
            p.push(i.len());
            dropped.push(false);
        } else {
            i.truncate(start);
            x.truncate(start);
            dropped.push(true);
        }
    }
    (CscMatrix { nrow: m.nrow, ncol: p.len() - 1, p, i, x }, dropped)
}

/// `R`'s `max()` of doubles (`rmax`): `NA` if any is `NA`, else `NaN` if any is `NaN`, else the largest.
fn r_max(x: &[f64]) -> f64 {
    let mut m = f64::NEG_INFINITY;
    let mut nan = None;
    for &v in x {
        if rcompat::summary::is_na(v) {
            return v;
        }
        if v.is_nan() {
            nan.get_or_insert(v);
        } else if v > m {
            m = v;
        }
    }
    nan.unwrap_or(m)
}

/// `decontX(x = counts, z = labels, background = background, seed = params.seed, verbose = FALSE)`, then the
/// script's rounding. `background` is the raw matrix (its feature lines must be the counts'); its barcodes that
/// are the cells' are dropped. `threads` splits the E-step and the decontaminated counts; no result depends
/// on it.
pub fn run(counts: Cow<'_, Counts>, background: Option<&Counts>, labels: Labels, params: &Params, threads: usize, obs: &mut dyn Observer) -> Result<Decontaminated, DecontxError> {
    let sums = background.map(|raw| BackgroundSums::from_counts(raw, &counts.barcodes));
    run_with_sums(counts, sums, labels, params, threads, obs)
}

/// [`run`] with the background given by its sums ([`BackgroundSums`]), which a caller can gather
/// while it reads the raw matrix, without holding it.
pub fn run_with_sums(counts: Cow<'_, Counts>, background: Option<BackgroundSums>, labels: Labels, params: &Params, threads: usize, obs: &mut dyn Observer) -> Result<Decontaminated, DecontxError> {
    if params.delta.iter().any(|d| !(*d >= 0.0)) {
        return Err(DecontxError::Delta);
    }
    let n = counts.n_cells();
    if let Labels::Given(labels) = &labels {
        if labels.len() != n {
            return Err(DecontxError::LabelsLength { labels: labels.len(), cells: n });
        }
    }
    let own_wanted = matches!(labels, Labels::Own);
    if own_wanted && !(params.dbscan_eps >= 0.0) {
        return Err(DecontxError::DbscanEps);
    }
    if counts.matrix.x.iter().any(|v| v.is_nan()) {
        return Err(DecontxError::MissingValue);
    }

    // .checkBackground and the profile
    let bg = match background {
        Some(raw) => {
            if raw.feature_lines != counts.feature_lines {
                return Err(DecontxError::FeaturesDiffer);
            }
            let (eta_tilda, eta) = em::background_profile(&raw.rowsum);
            Some((Background { barcodes_before: raw.barcodes_before, barcodes_in_cells: raw.barcodes_in_cells, total: rcompat::summary::sum(&raw.colsums, false), eta_tilda }, eta))
        }
        None => None,
    };
    obs.phase("background");

    // .decontxInitializeZ's UMAP, inside its own with_seed(seed): the outer stream is untouched; its dense
    // matrix is freed before the EM
    // (always computed for decontX's own clustering)
    let umap = if params.umap || own_wanted { Some(crate::umap::umap(&counts.matrix, params.var_genes, params.seed, threads).map_err(DecontxError::Umap)?) } else { None };
    obs.phase("umap");

    // decontX's own clustering on the UMAP: DBSCAN draws nothing
    let (labels, own) = match labels {
        Labels::Given(l) => (l, None),
        Labels::Own => {
            let u = umap.as_ref().expect("computed above");
            let own = crate::own::own_clusters(&u.coords, n, params.dbscan_eps).map_err(DecontxError::Own)?;
            (own.z.iter().map(|v| v.to_string()).collect(), Some(own))
        }
    };
    obs.phase("own_clusters");

    let (z, k) = renumber(&labels)?;
    // with_seed(seed, .decontXoneBatch(...)): nothing draws before rbeta (F2)
    let mut rng = RRng::new(params.seed);
    let rng_before = rng.random_seed();
    let members = em::members(&z, k);
    let groups = em::groups(&counts.matrix, &members, threads);
    obs.phase("labels");

    let theta0 = RBeta::new().rbeta(&mut rng, n, &params.delta[..1], &params.delta[1..]);
    let rng_after_rbeta = rng.random_seed();
    let m = &counts.matrix;
    let (mut phi, mut eta) = em::initialize(m, &theta0, &z, k);
    let background = bg.map(|(b, profile)| {
        eta = Profile::repeated(&profile, k);
        b
    });
    let estimate_eta = background.is_none();
    obs.phase("initialize");

    // the EM
    let colsums = em::col_sums(m);
    let mut theta = theta0.clone();
    let mut theta_previous = theta.clone();
    let mut delta = params.delta.to_vec();
    let mut converged = false;
    let mut iter = 1usize;
    let mut loglik = Vec::new();
    let mut iterations = Vec::new();
    let mut contamination = Vec::new();
    while iter <= params.max_iter && !converged {
        let step = em::em_step(m, &colsums, &theta, estimate_eta, &eta, &phi, &members, &groups, params.estimate_delta, &delta, &mut rng).map_err(DecontxError::Dirichlet)?;
        let divergence = r_max(&theta_previous.iter().zip(&step.theta).map(|(a, b)| (a - b).abs()).collect::<Vec<_>>());
        if divergence.is_nan() {
            return Err(DecontxError::Divergence { iteration: iter });
        }
        obs.iteration(iter, &step, divergence);
        let fit: Option<&FitDirichlet> = step.fit.as_ref();
        iterations.push(Iteration {
            divergence,
            delta: step.delta.clone(),
            fit_steps: fit.map(|f| f.fixed_point.iterations),
            fit_restarted: fit.map(|f| f.restart.is_some()),
            fit_constant: fit.and_then(|f| f.constant),
        });
        let Step { phi: p, eta: e, theta: t, delta: d, contamination: c, .. } = step;
        theta = t;
        phi = p;
        eta = e;
        delta = d;
        contamination = c;
        if divergence < params.convergence {
            converged = true;
        }
        theta_previous.clone_from(&theta);
        if (params.iter_loglik > 0 && iter % params.iter_loglik == 0) || converged {
            loglik.push(em::loglik(m, &theta, &eta, &phi, &z));
        }
        iter += 1;
    }
    let rng_after_em = rng.random_seed();
    obs.phase("em");

    // calculateNativeMatrix, then the script's rounding
    let values = em::native_values(m, &theta, &eta, &phi, &z, threads);
    obs.phase("native");
    let (rounded, dropped) = round_and_drop(m, &values);
    let kept: Vec<String> = counts.barcodes.iter().zip(&dropped).filter(|(_, &d)| !d).map(|(b, _)| b.clone()).collect();
    let decontaminated = Counts { matrix: rounded, barcodes: kept, feature_lines: counts.feature_lines.clone() };
    let counts = counts.into_owned();
    let unrounded = Counts { matrix: CscMatrix { x: values, ..counts.matrix }, barcodes: counts.barcodes.clone(), feature_lines: counts.feature_lines.clone() };
    obs.phase("rounded");

    Ok(Decontaminated {
        params: params.clone(),
        barcodes: counts.barcodes,
        feature_lines: counts.feature_lines,
        labels,
        z,
        k,
        background,
        theta0,
        rng_before,
        rng_after_rbeta,
        rng_after_em,
        phi,
        eta,
        theta,
        delta,
        contamination,
        loglik,
        iteration: iter - 1,
        converged,
        iterations,
        unrounded,
        decontaminated,
        dropped,
        umap,
        own,
    })
}
