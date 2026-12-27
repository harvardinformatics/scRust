//! CellBender 0.3.2's `SingleCellRNACountsDataset` (docs/PLAN.md H1 steps 1–3): the features kept, the
//! priors (`data/priors.py`), the features trimmed as noiseless, the barcodes analysed and the empty pool,
//! and the ambient profile. Every step follows numpy's and scipy's order of operations ([`crate::npnum`]).
//!
//! Source: CellBender 0.3.2 `cellbender/remove_background/data/dataset.py`, `data/priors.py`, `consts.py`
//! (BSD-3-Clause), as installed in the workflow's image.

use crate::npnum::{self, log, exp};
use crate::npsort;

/// `consts.MAX_TOTAL_DROPLETS_GUESSED`.
pub const MAX_TOTAL_DROPLETS_GUESSED: i64 = 70000;
/// `consts.MAX_EMPTIES_TO_INCLUDE`.
pub const MAX_EMPTIES_TO_INCLUDE: i64 = 20000;
/// `consts.EMPIRICAL_LOW_UMI_TO_EMPTY_DROPLET_THRESHOLD`.
pub const EMPIRICAL_LOW_UMI_TO_EMPTY_DROPLET_THRESHOLD: f64 = 0.5;
/// `consts.AMBIENT_COUNTS_IN_CELLS_LOW_LIMIT`.
pub const AMBIENT_COUNTS_IN_CELLS_LOW_LIMIT: f64 = 0.1;

/// The options of `remove-background` that this stage reads, at CellBender's defaults.
#[derive(Clone, Debug)]
pub struct Options {
    /// `--low-count-threshold` (default 5).
    pub low_count_threshold: i64,
    /// `--fraction-empties` (default 0.2).
    pub fraction_empties: f64,
    /// `--ambient-counts-in-cells-low-limit` (default 0.1).
    pub ambient_counts_in_cells_low_limit: f64,
}

impl Default for Options {
    fn default() -> Options {
        Options { low_count_threshold: 5, fraction_empties: 0.2, ambient_counts_in_cells_low_limit: AMBIENT_COUNTS_IN_CELLS_LOW_LIMIT }
    }
}

/// The priors dict, in CellBender's keys.
#[derive(Clone, Debug, PartialEq)]
pub struct Priors {
    pub cell_counts: f64,
    pub empty_counts: f64,
    pub empty_count_upper_limit: f64,
    pub expected_cells: i64,
    pub total_droplets: i64,
    pub transition_point: i64,
    pub log_counts_crossover: f64,
    pub surely_empty_counts: i64,
    pub d_std: f64,
    pub d_empty_std: f64,
    pub cell_logit: f64,
}

/// The dataset after trimming.
#[derive(Clone, Debug)]
pub struct Dataset {
    /// Barcodes x all features, CSR: `indptr`, feature `indices`, integer `data`.
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
    pub data: Vec<i64>,
    pub n_features: usize,
    /// Features with any count (`_clean_features`).
    pub n_features_nonzero: usize,
    pub priors: Priors,
    /// `analyzed_gene_inds`, ascending.
    pub analyzed_gene_inds: Vec<usize>,
    /// `analyzed_barcode_inds`: the top `total_droplets` barcodes by count, in numpy's order.
    pub analyzed_barcode_inds: Vec<usize>,
    /// `empty_barcode_inds`: the empty pool, next in the same order.
    pub empty_barcode_inds: Vec<usize>,
    pub low_count_cutoff: i64,
    pub empty_umi_threshold: i64,
    pub max_umi_count: i64,
    pub chi_ambient: Vec<f32>,
    pub chi_bar: Vec<f32>,
}

/// `_threshold_otsu(umi_counts, n_bins=256)` on (log) values.
fn threshold_otsu(v: &[f64]) -> f64 {
    let (hist, edges) = npnum::histogram(v, 256);
    let counts: Vec<f32> = hist.iter().map(|&c| c as f32).collect();
    let centers: Vec<f64> = (0..256).map(|i| (edges[i] + edges[i + 1]) / 2.0).collect();
    let weight1 = npnum::cumsum_f32(&counts);
    let rev: Vec<f32> = counts.iter().rev().copied().collect();
    let mut weight2 = npnum::cumsum_f32(&rev);
    weight2.reverse();
    let cb: Vec<f64> = counts.iter().zip(&centers).map(|(&c, &b)| c as f64 * b).collect();
    let cs1 = npnum::cumsum_f64(&cb);
    let mean1: Vec<f64> = cs1.iter().zip(&weight1).map(|(&s, &w)| s / w as f64).collect();
    let cbr: Vec<f64> = cb.iter().rev().copied().collect();
    let cs2 = npnum::cumsum_f64(&cbr);
    // (cumsum(rev) / weight2[::-1])[::-1]
    let w2r: Vec<f32> = weight2.iter().rev().copied().collect();
    let mut mean2: Vec<f64> = cs2.iter().zip(&w2r).map(|(&s, &w)| s / w as f64).collect();
    mean2.reverse();
    let mut best = 0usize;
    let mut best_v = f64::NEG_INFINITY;
    for i in 0..255 {
        let w = weight1[i] * weight2[i + 1];
        let d = mean1[i] - mean2[i + 1];
        let var = w as f64 * (d * d);
        // np.argmax: the first maximum; a NaN wins at once
        if var.is_nan() {
            best = i;
            break;
        }
        if var > best_v {
            best_v = var;
            best = i;
        }
    }
    centers[best]
}

fn sorted_desc(v: &[i64]) -> Vec<i64> {
    let mut s = v.to_vec();
    s.sort_unstable();
    s.reverse();
    s
}

fn argmax(v: &[f64]) -> usize {
    let mut best = 0;
    for i in 1..v.len() {
        if v[best].is_nan() {
            break;
        }
        if v[i] > v[best] || v[i].is_nan() {
            best = i;
        }
    }
    best
}

/// `_peak_density_given_cutoff`.
fn peak_density_given_cutoff(umi_desc: &[i64], cutoff: f64, cell_count_low_limit: f64) -> (f64, f64) {
    let noncell: Vec<i64> = umi_desc.iter().copied().filter(|&c| (c as f64) <= cutoff).collect();
    let n_cells = umi_desc.iter().filter(|&&c| (c as f64) > cell_count_low_limit).count() as i64;
    let n_empties = noncell.len() as i64;
    let lo = (n_cells as f64).log10();
    let hi = ((n_cells + n_empties) as f64).log10();
    let inds = npnum::logspace10(lo, hi, 1000);
    let last = noncell.len() as i64 - 1;
    let sorted = sorted_desc(&noncell);
    let picked: Vec<i64> = inds.iter().map(|&ind| {
        let k = (ind - n_cells as f64).trunc() as i64;
        let k = 0.max(k.min(last));
        sorted[k as usize]
    }).collect();
    let logs = npnum::log_i64(&picked);
    let (mut mn, mut mx) = (f64::INFINITY, f64::NEG_INFINITY);
    for &v in &logs {
        mn = mn.min(v);
        mx = mx.max(v);
    }
    let x = npnum::arange_f64(mn.floor() - 0.01, mx.ceil() + 0.01, 0.1);
    let density = npnum::gaussian_kde_1d(&logs, &x);
    let i = argmax(&density);
    let empty_count_prior = exp(x[i]);
    let peak = density[i];
    let one_std = 0.6 * peak;
    let tail = &density[i..];
    let j = tail.iter().position(|&d| d < one_std).unwrap_or(tail.len() - 1);
    let upper = exp(x[i + j]);
    (empty_count_prior, upper)
}

/// `get_cell_count_empty_count`: (cell_counts, empty_counts, empty_count_upper_limit).
fn cell_count_empty_count(umi: &[i64], low_count_threshold: f64) -> (f64, f64, f64) {
    let rs = sorted_desc(umi);
    let n_above = umi.iter().filter(|&&c| (c as f64) > low_count_threshold).count();
    let for_otsu = npnum::log_i64(&rs[..n_above / 4]);
    let log_low = threshold_otsu(&for_otsu);
    let low_limit = exp(log_low);
    let above: Vec<i64> = umi.iter().copied().filter(|&c| (c as f64) > low_limit).collect();
    let mut cell_count_prior = npnum::mean_i64(&above);
    let for_kde: Vec<i64> = rs.iter().copied().filter(|&c| (c as f64) > low_count_threshold).collect();
    let back = for_kde[for_kde.len() - 100] as f64;
    let mut cutoff = if 0.1 * low_limit >= back { 0.1 * low_limit } else { back };
    let mut empty_prior = -100.0f64;
    let mut upper = f64::NAN;
    let mut delta = f64::INFINITY;
    let mut a = 0;
    while delta > 10.0 {
        let (new_prior, up) = peak_density_given_cutoff(&for_kde, cutoff, low_limit);
        upper = up;
        cutoff = 0.75 * (cell_count_prior * new_prior).sqrt();
        delta = (new_prior - empty_prior).abs();
        empty_prior = new_prior;
        a += 1;
        if a >= 5 {
            break;
        }
    }
    let crossover = (cell_count_prior * empty_prior).sqrt();
    let above: Vec<i64> = umi.iter().copied().filter(|&c| (c as f64) > crossover).collect();
    cell_count_prior = npnum::median_i64(&above);
    (cell_count_prior, empty_prior, upper)
}

/// `get_expected_cells_and_total_droplets`: (expected_cells, total_droplets, transition_point).
fn expected_cells_and_total_droplets(umi: &[i64], cell: f64, empty: f64, upper: f64) -> (i64, i64, i64) {
    let ge = |t: f64| umi.iter().filter(|&&c| c as f64 >= t).count() as i64;
    let expected = ge(cell);
    let total = ge((empty * upper).sqrt());
    let transition = ge((cell * empty).sqrt());
    (expected, total.min(transition + MAX_EMPTIES_TO_INCLUDE), transition)
}

/// `get_priors` with `compute_crossover_surely_empty_and_stds` (everything but `cell_logit`).
pub fn get_priors(umi: &[i64], low_count_threshold: i64) -> Priors {
    let (mut cell, mut empty, mut upper) = cell_count_empty_count(umi, low_count_threshold as f64);
    let (mut expected, mut total, mut transition) = expected_cells_and_total_droplets(umi, cell, empty, upper);
    let mut a = 0;
    while total > MAX_TOTAL_DROPLETS_GUESSED {
        let r = cell_count_empty_count(umi, upper);
        cell = r.0;
        empty = r.1;
        upper = r.2;
        let e = expected_cells_and_total_droplets(umi, cell, empty, upper);
        expected = e.0;
        total = e.1;
        transition = e.2;
        a += 1;
        if a > 5 {
            break;
        }
    }
    let mut p = Priors {
        cell_counts: cell,
        empty_counts: empty,
        empty_count_upper_limit: upper,
        expected_cells: expected,
        total_droplets: total,
        transition_point: transition,
        log_counts_crossover: 0.0,
        surely_empty_counts: 0,
        d_std: 0.0,
        d_empty_std: 0.01,
        cell_logit: f64::NAN,
    };
    crossover_surely_empty_and_stds(umi, &mut p);
    p
}

/// `compute_crossover_surely_empty_and_stds`.
pub fn crossover_surely_empty_and_stds(umi: &[i64], p: &mut Priors) {
    let rs = sorted_desc(umi);
    let surely = rs[p.total_droplets as usize];
    p.surely_empty_counts = surely;
    p.log_counts_crossover = (log(surely as f64) + log(p.cell_counts)) / 2.0;
    let nz: Vec<i64> = umi.iter().copied().filter(|&c| c > 0).collect();
    let logs = npnum::log_i64(&nz);
    let sel: Vec<f64> = logs.into_iter().filter(|&v| v > p.log_counts_crossover).collect();
    p.d_std = npnum::std_f64(&sel) / 5.0;
    p.d_empty_std = 0.01;
}

/// Row sums over the features in `keep`.
fn row_sums(indptr: &[usize], indices: &[u32], data: &[i64], keep: &[bool]) -> Vec<i64> {
    (0..indptr.len() - 1)
        .map(|r| (indptr[r]..indptr[r + 1]).filter(|&k| keep[indices[k] as usize]).map(|k| data[k]).sum())
        .collect()
}

impl Dataset {
    /// Builds the dataset from the raw matrix (genes x barcodes, CSC as Cell Ranger stores it; each column
    /// a barcode), as `SingleCellRNACountsDataset.__init__` does with no feature types excluded, no genes
    /// ignored and no priors given.
    pub fn new(m: &scio::CscMatrix, opt: &Options) -> Dataset {
        let n_features = m.nrow;
        let indptr = m.p.clone();
        let indices = m.i.clone();
        let data: Vec<i64> = m.x.iter().map(|&v| v as i64).collect();

        // _clean_features: features with counts
        let mut col = vec![0i64; n_features];
        for (k, &g) in indices.iter().enumerate() {
            col[g as usize] += data[k];
        }
        let mut logic: Vec<bool> = col.iter().map(|&c| c > 0).collect();
        let n_features_nonzero = logic.iter().filter(|&&b| b).count();

        // the priors, on the counts over those features
        let counts = row_sums(&indptr, &indices, &data, &logic);
        let mut priors = get_priors(&counts, opt.low_count_threshold);
        crossover_surely_empty_and_stds(&counts, &mut priors);

        // _trim_noiseless_features: the features' mean count in empties x max(expected_cells, 5000)
        let cutoff = priors.empty_count_upper_limit;
        let low = opt.low_count_threshold;
        let rows: Vec<usize> = (0..counts.len()).filter(|&r| (counts[r] as f64) < cutoff && counts[r] > low).collect();
        let inv = 1.0 / rows.len() as f64;
        let mut mean = vec![0f64; n_features];
        for &r in &rows {
            for k in indptr[r]..indptr[r + 1] {
                let g = indices[k] as usize;
                if logic[g] {
                    mean[g] += (data[k] as f64 * inv) * 1.0;
                }
            }
        }
        let scale = priors.expected_cells.max(5000) as f64;
        for g in 0..n_features {
            if logic[g] && !(scale * mean[g] > opt.ambient_counts_in_cells_low_limit) {
                logic[g] = false;
            }
        }
        let analyzed_gene_inds: Vec<usize> = (0..n_features).filter(|&g| logic[g]).collect();

        // _trim_droplets
        let umi = row_sums(&indptr, &indices, &data, &logic);
        let mut order = npsort::argsort_i64(&umi);
        order.reverse();
        let n_cells = priors.expected_cells;
        let total = priors.total_droplets as usize;
        let empirical = (priors.empty_counts * EMPIRICAL_LOW_UMI_TO_EMPTY_DROPLET_THRESHOLD) as i64;
        let low_count_cutoff = low.max(empirical);
        let num_above = umi.iter().filter(|&&c| c > low_count_cutoff).count();
        let analyzed_barcode_inds = order[..total.min(order.len())].to_vec();
        let empty_barcode_inds = if num_above > total { order[total..num_above].to_vec() } else { Vec::new() };
        let empty_umi_threshold = umi[order[total]];
        let max_umi_count = umi.iter().copied().max().unwrap_or(0);
        let cell_prob = (n_cells as f64 / total as f64) * (1.0 - opt.fraction_empties);
        priors.cell_logit = log(cell_prob) - log(1.0 - cell_prob);

        // _estimate_chi_ambient
        let eps = f32::EPSILON as f64;
        let mut amb = vec![0i64; analyzed_gene_inds.len()];
        let mut bar = vec![0i64; analyzed_gene_inds.len()];
        let mut pos = vec![usize::MAX; n_features];
        for (j, &g) in analyzed_gene_inds.iter().enumerate() {
            pos[g] = j;
        }
        for r in 0..umi.len() {
            let empty = (umi[r] as f64) < priors.surely_empty_counts as f64 && umi[r] > low_count_cutoff;
            for k in indptr[r]..indptr[r + 1] {
                let j = pos[indices[k] as usize];
                if j != usize::MAX {
                    bar[j] += data[k];
                    if empty {
                        amb[j] += data[k];
                    }
                }
            }
        }
        let norm = |v: &[i64]| -> Vec<f32> {
            let x: Vec<f64> = v.iter().map(|&c| c as f64 + eps).collect();
            let s = npnum::sum_f64(&x);
            x.iter().map(|&a| (a / s) as f32).collect()
        };
        let chi_ambient = norm(&amb);
        let chi_bar = norm(&bar);

        Dataset {
            indptr,
            indices,
            data,
            n_features,
            n_features_nonzero,
            priors,
            analyzed_gene_inds,
            analyzed_barcode_inds,
            empty_barcode_inds,
            low_count_cutoff,
            empty_umi_threshold,
            max_umi_count,
            chi_ambient,
            chi_bar,
        }
    }
}
