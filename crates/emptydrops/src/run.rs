//! The library entry point (docs/PLAN.md A3, E3): `emptyDrops(counts(raw))` with every default after
//! `set.seed(seed)`, then the workflow's cut, from the raw counts in memory to everything the files hold,
//! with no file I/O. `scrust emptydrops` reads, calls [`run`] and writes.

use crate::ambient::{ambient_stats, putative_empty, rounded, totals, Ambient};
use crate::calls::{cells, fdr, pvalues_for_bh};
use crate::knee::{barcode_ranks, BarcodeRanks, KneeParams};
use crate::logprob::{obs_p, rest_p};
use crate::montecarlo::{limited, permute_counter, pvalues, Permuted};
use crate::EmptyDropsError;
use rcompat::rng::RRng;
use rcompat::summary::NA_REAL;
use scio::features::make_unique;
use scio::Counts;
use std::borrow::Cow;

/// The call's parameters: `emptyDrops`' `lower` and `niters` (every other argument at its default:
/// `retain = NULL`, `test.ambient = FALSE`, `ignore = NULL`, `alpha = Inf`, `round = TRUE`,
/// `by.rank = NULL`, `known.empty = NULL`, `barcode.args = list()`), the seed set before it, and the
/// workflow's FDR cut.
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    pub lower: f64,
    pub niters: usize,
    pub seed: i32,
    /// The cells are `!is.na(FDR) & FDR < fdr`.
    pub fdr: f64,
}

impl Params {
    /// The workflow's call: `set.seed(12345)`, `emptyDrops(m)`, `FDR < 0.001` (since pipeline `665b78d`).
    pub fn workflow() -> Params {
        Params { lower: 100.0, niters: 10000, seed: 12345, fdr: 0.001 }
    }
}

/// Sees each stage as it ends (for timings and memory).
pub trait Observer {
    fn phase(&mut self, _name: &str) {}
}

/// An observer that does nothing.
pub struct NoObserver;

impl Observer for NoObserver {}

/// A kept gene of the ambient profile: its row (0-based), id, symbol and the name `emptydrops.R` gives it
/// (`make.unique(Symbol)`).
#[derive(Debug, Clone, PartialEq)]
pub struct Gene {
    pub row: usize,
    pub id: String,
    pub symbol: String,
    pub name: String,
}

/// Everything the call computes and the files hold.
#[derive(Debug, Clone)]
pub struct Called {
    pub params: Params,
    /// The raw matrix's size.
    pub n_features: usize,
    /// Every barcode, in input order (the table's rows).
    pub barcodes: Vec<String>,
    /// `Total`.
    pub totals: Vec<i32>,
    /// `LogProb`, `PValue`, `Limited` (NA, `None`, for the untested) and `FDR`, one per barcode.
    pub log_prob: Vec<f64>,
    pub pvalue: Vec<f64>,
    pub limited: Vec<Option<bool>>,
    pub fdr: Vec<f64>,
    /// The tested droplets (`keep`), their `obs.P` and `rest.P`.
    pub tested: Vec<bool>,
    pub obs_p: Vec<f64>,
    pub rest_p: Vec<f64>,
    /// The ambient profile and its proportions (the metadata's `ambient`), with the kept genes.
    pub ambient: Ambient,
    pub genes: Vec<Gene>,
    /// The Monte Carlo's ordering, runs and `n.above`.
    pub permuted: Permuted,
    /// `barcodeRanks`' curve, knee and inflection; `retain` is the knee.
    pub ranks: BarcodeRanks,
    pub retain: Option<f64>,
    /// The p-values given to `p.adjust`.
    pub pvalue_for_bh: Vec<f64>,
    /// R's `.Random.seed` after `set.seed` and after the call.
    pub rng_before: Vec<i32>,
    pub rng_after: Vec<i32>,
    /// The cells: `!is.na(FDR) & FDR < fdr`.
    pub is_cell: Vec<bool>,
    /// The cells' raw counts, every column exactly as stored, with the input's feature lines.
    pub cells: Counts,
}

impl Called {
    pub fn n_barcodes(&self) -> usize {
        self.barcodes.len()
    }

    pub fn n_tested(&self) -> usize {
        self.obs_p.len()
    }

    pub fn n_limited(&self) -> usize {
        self.limited.iter().filter(|l| **l == Some(true)).count()
    }

    /// `sum(Total >= retain)` (0 without a knee: R's comparison with `numeric(0)` is empty).
    pub fn n_retained(&self) -> usize {
        self.retain.map_or(0, |r| self.totals.iter().filter(|&&t| t as f64 >= r).count())
    }

    pub fn n_cells(&self) -> usize {
        self.cells.n_cells()
    }

    /// The cells at another cut, from the same `FDR`.
    pub fn cells_at(&self, cut: f64) -> Vec<bool> {
        cells(&self.fdr, cut)
    }
}

/// `set.seed(params.seed); emptyDrops(counts(raw), lower, niters)`, then the cells at `params.fdr`.
/// `threads` splits the Monte Carlo's iterations; no result depends on it.
pub fn run(raw: Cow<'_, Counts>, params: &Params, threads: usize, obs: &mut dyn Observer) -> Result<Called, EmptyDropsError> {
    let n_features = raw.n_features();
    let barcodes = raw.barcodes.clone();
    let (all_totals, tested, ambient, obsp, rest, permuted, rng_before, rng_after, ranks) = {
        let m = rounded(&raw.matrix);
        let all_totals = totals(&m)?;
        let assumed_empty = putative_empty(&all_totals, params.lower);
        let ambient = ambient_stats(&m, &assumed_empty)?;
        obs.phase("ambient");
        let tested: Vec<bool> = assumed_empty.iter().map(|&e| !e).collect();
        let obs_totals: Vec<i32> = all_totals.iter().zip(&tested).filter(|(_, &k)| k).map(|(&t, _)| t).collect();
        let obsp = obs_p(&m, &ambient.kept, &tested, &ambient.proportions);
        let rest = rest_p(&obs_totals);
        obs.phase("logprob");
        let mut rng = RRng::new(params.seed);
        let rng_before = rng.random_seed();
        let permuted = permute_counter(&obs_totals, &obsp, &ambient.proportions, params.niters, &mut rng, threads);
        let rng_after = rng.random_seed();
        obs.phase("montecarlo");
        let ranks = barcode_ranks(&all_totals, KneeParams::with_lower(params.lower))?;
        obs.phase("knee");
        (all_totals, tested, ambient, obsp, rest, permuted, rng_before, rng_after, ranks)
    };

    // the DataFrame's columns over every barcode
    let n = barcodes.len();
    let (mut log_prob, mut pvalue, mut lim) = (vec![NA_REAL; n], vec![NA_REAL; n], vec![None; n]);
    let pv = pvalues(&permuted.n_above, params.niters);
    let lm = limited(&permuted.n_above);
    for (k, j) in (0..n).filter(|&j| tested[j]).enumerate() {
        log_prob[j] = obsp[k] + rest[k];
        pvalue[j] = pv[k];
        lim[j] = Some(lm[k]);
    }
    let retain = ranks.knee;
    let pvalue_for_bh = pvalues_for_bh(&pvalue, &all_totals, retain);
    let fdr_all = fdr(&pvalue_for_bh);
    let is_cell = cells(&fdr_all, params.fdr);
    obs.phase("calls");

    let features = raw.features();
    let names = make_unique(&features.iter().map(|f| f.name.clone()).collect::<Vec<_>>());
    let genes = ambient
        .kept
        .iter()
        .map(|&r| Gene { row: r, id: features[r].id.clone(), symbol: features[r].name.clone(), name: names[r].clone() })
        .collect();
    let cell_counts = raw.into_owned().keep_cells(&is_cell);
    obs.phase("cells");

    Ok(Called {
        params: params.clone(),
        n_features,
        barcodes,
        totals: all_totals,
        log_prob,
        pvalue,
        limited: lim,
        fdr: fdr_all,
        tested,
        obs_p: obsp,
        rest_p: rest,
        ambient,
        genes,
        permuted,
        ranks,
        retain,
        pvalue_for_bh,
        rng_before,
        rng_after,
        is_cell,
        cells: cell_counts,
    })
}
