//! R4 (docs/PLAN.md E1 step 6): `barcodeRanks(m, lower)`'s knee and inflection (DropletUtils 1.30.0,
//! R/barcodeRanks.R: `.barcode_ranks`, `.interpolate_on_curve`, `.interpolate_simple`), with its defaults
//! `exclude.from = 50, window = 1, gradient.threshold = -1`.
//!
//! The arithmetic is R's, vector operation by vector operation: `log10` is glibc's (R's `logbase` for base
//! 10), `x^2` is `x * x`, `cumsum` runs in long double ([`rcompat::summary::cumsum`]), `10^y` is `R_pow`, and
//! comparisons with NaN give `NA`, which `which()` drops.

use crate::EmptyDropsError;
use rcompat::arith::r_pow;
use rcompat::findinterval::{find_interval, FindIntervalOptions};
use rcompat::libm::log10;
use rcompat::order::NA_INTEGER;
use rcompat::rle::rle_int;
use rcompat::summary::{cumsum, NA_REAL};

/// `barcodeRanks`' parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KneeParams {
    pub lower: f64,
    pub exclude_from: f64,
    pub window: f64,
    pub gradient_threshold: f64,
}

impl KneeParams {
    /// `barcodeRanks(m, lower)` with the other arguments at their defaults, as `emptyDrops` calls it.
    pub fn with_lower(lower: f64) -> KneeParams {
        KneeParams { lower, exclude_from: 50.0, window: 1.0, gradient_threshold: -1.0 }
    }
}

/// `.interpolate_on_curve`'s targets and results.
#[derive(Debug, Clone, PartialEq)]
pub struct Interpolated {
    pub target: Vec<f64>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

/// What `.barcode_ranks` computes on the way to the knee: the curve (the kept runs on log10 scales), the
/// windows' right ends and midpoints, and the two points.
#[derive(Debug, Clone, PartialEq)]
pub struct BarcodeRanks {
    /// `x`: `log10` of the kept runs' mid-ranks.
    pub x: Vec<f64>,
    /// `y`: `log10` of the kept runs' totals.
    pub y: Vec<f64>,
    /// `dist.along.curve`: 0, then the distance between consecutive points.
    pub dist: Vec<f64>,
    /// `cumdist`: `cumsum(dist.along.curve)`.
    pub cumdist: Vec<f64>,
    /// The windows' right ends (`right.info`) and midpoints (`mid.info`); `None` when no window fits on the
    /// curve.
    pub right: Option<Interpolated>,
    pub mid: Option<Interpolated>,
    /// `knee` and `inflection`: `None` where R's would be `numeric(0)` (no window qualifies).
    pub knee: Option<f64>,
    pub inflection: Option<f64>,
}

/// `.barcode_ranks(m, lower, exclude.from, window, gradient.threshold)` from the barcodes' totals
/// (`.intColSums(m)`).
pub fn barcode_ranks(totals: &[i32], p: KneeParams) -> Result<BarcodeRanks, EmptyDropsError> {
    // o <- order(totals, decreasing = TRUE); rle(totals[o]): only the sorted values matter here
    let mut sorted = totals.to_vec();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let (lengths, values) = rle_int(&sorted);

    // run.rank <- cumsum(stuff$lengths) - (stuff$lengths - 1)/2: an integer cumsum, then doubles
    let mut cum: i32 = 0;
    let mut run_rank = Vec::with_capacity(lengths.len());
    for &l in &lengths {
        cum += l;
        run_rank.push(cum as f64 - (l as f64 - 1.0) / 2.0);
    }

    // keep <- run.totals > lower; keep[run.rank <= exclude.from] <- FALSE
    let keep: Vec<bool> =
        values.iter().zip(&run_rank).map(|(&v, &r)| v as f64 > p.lower && !(r <= p.exclude_from)).collect();
    if keep.iter().filter(|&&k| k).count() < 2 {
        return Err(EmptyDropsError::InsufficientPoints);
    }
    let y: Vec<f64> = values.iter().zip(&keep).filter(|(_, &k)| k).map(|(&v, _)| r_log10(v as f64)).collect();
    let x: Vec<f64> = run_rank.iter().zip(&keep).filter(|(_, &k)| k).map(|(&r, _)| r_log10(r)).collect();
    let n = x.len();

    // dist.along.curve <- c(0, sqrt(diff(x)^2 + diff(y)^2)); cumdist <- cumsum(dist.along.curve)
    let mut dist = Vec::with_capacity(n);
    dist.push(0.0);
    for i in 1..n {
        let dx = x[i] - x[i - 1];
        let dy = y[i] - y[i - 1];
        dist.push((dx * dx + dy * dy).sqrt());
    }
    let cumdist = cumsum(&dist);
    let rhs_loc: Vec<f64> = cumdist.iter().map(|&c| c + p.window).collect();
    let end = cumdist[n - 1];
    let to_scan: Vec<usize> = (0..n).filter(|&i| rhs_loc[i] <= end).collect();

    if to_scan.is_empty() {
        let v = r_pow(10.0, y[n - 1]);
        return Ok(BarcodeRanks { x, y, dist, cumdist, right: None, mid: None, knee: Some(v), inflection: Some(v) });
    }

    let left_x: Vec<f64> = to_scan.iter().map(|&i| x[i]).collect();
    let left_y: Vec<f64> = to_scan.iter().map(|&i| y[i]).collect();
    let right = interpolate_on_curve(to_scan.iter().map(|&i| rhs_loc[i]).collect(), &cumdist, &dist, &x, &y);

    let w = left_x.len();
    let mut gap = Vec::with_capacity(w);
    let mut gradient = Vec::with_capacity(w);
    let mut intercept = Vec::with_capacity(w);
    for k in 0..w {
        let (dx, dy) = (left_x[k] - right.x[k], left_y[k] - right.y[k]);
        gap.push((dx * dx + dy * dy).sqrt());
        let g = (right.y[k] - left_y[k]) / (right.x[k] - left_x[k]);
        gradient.push(g);
        intercept.push(right.y[k] - g * right.x[k]);
    }

    let half = p.window / 2.0;
    let mid = interpolate_on_curve(to_scan.iter().map(|&i| cumdist[i] + half).collect(), &cumdist, &dist, &x, &y);

    // mid.above <- mid.y > window.gradient * mid.x + window.intercept (NA if anything is NaN)
    let mid_above: Vec<Option<bool>> =
        (0..w).map(|k| gt(mid.y[k], gradient[k] * mid.x[k] + intercept[k])).collect();
    // which(!mid.above & window.gradient < gradient.threshold)
    let has_elbow: Vec<usize> = (0..w)
        .filter(|&k| and(mid_above[k].map(|a| !a), lt(gradient[k], p.gradient_threshold)) == Some(true))
        .collect();

    let (infl_window, maybe_knee): (Option<usize>, Vec<usize>) = if has_elbow.is_empty() {
        (which_min(&gradient), (0..w).filter(|&k| mid_above[k] == Some(true)).collect())
    } else {
        let first = has_elbow[0];
        let maybe: Vec<usize> = (0..=first).filter(|&k| mid_above[k] == Some(true)).collect();
        // before.first.elbow <- findInterval(mid.x[first.elbow.window], left.x)
        let before = find_interval(&[mid.x[first]], &left_x, FindIntervalOptions::r_default())
            .map_err(|_| EmptyDropsError::NotSorted)?[0];
        assert!(before != NA_INTEGER, "findInterval of a NaN midpoint: head() would fail in R");
        (which_min(&gradient[..before as usize]), maybe)
    };

    // knee.window <- maybe.knee[which.min(window.gap[maybe.knee])], else the inflection's window
    let gaps: Vec<f64> = maybe_knee.iter().map(|&k| gap[k]).collect();
    let knee_window = which_min(&gaps).map(|k| maybe_knee[k]).or(infl_window);

    let knee = knee_window.map(|k| r_pow(10.0, mid.y[k]));
    let inflection = infl_window.map(|k| r_pow(10.0, mid.y[k]));
    Ok(BarcodeRanks { x, y, dist, cumdist, right: Some(right), mid: Some(mid), knee, inflection })
}

/// `.interpolate_on_curve(target.distance, cumulative.distance, stepwise.distance, x, y)`.
fn interpolate_on_curve(target: Vec<f64>, cumdist: &[f64], stepdist: &[f64], x: &[f64], y: &[f64]) -> Interpolated {
    let opt = FindIntervalOptions { left_open: true, check_sorted: false, check_na: false, ..Default::default() };
    let index = find_interval(&target, cumdist, opt).expect("findInterval without checkSorted");
    let n = cumdist.len();
    let (mut xo, mut yo) = (Vec::with_capacity(target.len()), Vec::with_capacity(target.len()));
    for (&t, &ix) in target.iter().zip(&index) {
        // R's 1-based index and index + 1; beyond the end R reads NA
        if ix == NA_INTEGER || ix as usize >= n {
            xo.push(NA_REAL);
            yo.push(NA_REAL);
            continue;
        }
        assert!(ix >= 1, "a target at or before the curve's start");
        let (a, b) = (ix as usize - 1, ix as usize);
        let prop = (t - cumdist[a]) / stepdist[b];
        xo.push(x[a] + prop * (x[b] - x[a]));
        yo.push(y[a] + prop * (y[b] - y[a]));
    }
    Interpolated { target, x: xo, y: yo }
}

/// R's `log10(x)` (`logbase(x, 10)`): glibc's `log10` for positive `x`, `-Inf` at 0, NaN below.
fn r_log10(x: f64) -> f64 {
    if x > 0.0 {
        log10(x)
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else {
        f64::NAN
    }
}

/// `which.min(x)`: the first index of the smallest value, NaN skipped; `None` for `integer(0)`.
fn which_min(x: &[f64]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, &v) in x.iter().enumerate() {
        if !v.is_nan() && best.is_none_or(|b| v < x[b]) {
            best = Some(i);
        }
    }
    best
}

fn gt(a: f64, b: f64) -> Option<bool> {
    if a.is_nan() || b.is_nan() { None } else { Some(a > b) }
}

fn lt(a: f64, b: f64) -> Option<bool> {
    if a.is_nan() || b.is_nan() { None } else { Some(a < b) }
}

/// R's `&` on logicals with `NA`.
fn and(a: Option<bool>, b: Option<bool>) -> Option<bool> {
    match (a, b) {
        (Some(false), _) | (_, Some(false)) => Some(false),
        (Some(true), Some(true)) => Some(true),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn which_min_skips_nan_and_keeps_the_first() {
        assert_eq!(which_min(&[f64::NAN, 3.0, 1.0, 1.0]), Some(2));
        assert_eq!(which_min(&[]), None);
        assert_eq!(which_min(&[f64::NAN]), None);
    }

    #[test]
    fn too_few_points() {
        assert_eq!(barcode_ranks(&[500, 500, 3], KneeParams::with_lower(100.0)), Err(EmptyDropsError::InsufficientPoints));
    }
}
