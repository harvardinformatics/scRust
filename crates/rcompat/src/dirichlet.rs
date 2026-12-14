//! MCMCprecision 0.4.2's maximum-likelihood fit of a Dirichlet distribution (`R/dirichlet_mle.R`,
//! `src/dirichlet_minka.cpp`), milestone M34: decontX's EM calls `fit_dirichlet` on every iteration to
//! estimate `delta` from the cells' native and contamination fractions.
//!
//! - [`fit_dirichlet`], the R function: zeros shifted by a constant, the rows renormalised, the mean
//!   logarithms, a moment-matching start, then [`dirichlet_fp`]; a random restart (`runif`) if that gives
//!   NA. Base R's `rowSums` and `colMeans` accumulate in long double ([`crate::summary`]).
//! - [`dirichlet_fp`] and [`inv_digamma`], the C++ (Rcpp): Minka's fixed point, with Rcpp sugar's `double`
//!   sum and NaN-first `max` ([`crate::rcpp`]), and five Newton steps of the inverse digamma.
//!   `R::psigamma(x, 0)` and `R::psigamma(x, 1)` equal [`digamma`] and [`trigamma`] bit for bit (nmath's
//!   `psigamma` negates `dpsifn`'s value, then multiplies by `-1` for the first derivative).
//!
//! Matrices are column-major, `nrow` observations by `ncol` components.

use crate::arith::{r_pow, R_NAN};
use crate::gamma::{digamma, trigamma};
use crate::libm;
use crate::rcpp;
use crate::rng::RRng;
use crate::summary::{col_means, row_sums, sum};
use std::fmt;

/// `inv_digamma(y, iter)`: Minka's start (`exp(y) + 0.5`, or `-1/(y + gamma)` below -2.22), then `iter`
/// Newton steps `x - (digamma(x) - y) / trigamma(x)`.
pub fn inv_digamma(y: &[f64], iter: i32) -> Vec<f64> {
    let gamma = -digamma(1.0);
    y.iter()
        .map(|&yi| {
            let mut x = libm::exp(yi) + 0.5;
            if yi < -2.22 {
                x = -1.0 / (yi + gamma);
            }
            for _ in 0..iter {
                x = x - (digamma(x) - yi) / trigamma(x);
            }
            x
        })
        .collect()
}

/// [`dirichlet_fp`]'s result.
#[derive(Clone, Debug, PartialEq)]
pub struct FixedPoint {
    pub alpha: Vec<f64>,
    /// The fixed-point steps taken (`cnt`).
    pub iterations: i32,
    /// `cnt == maxit`: the C++ warns "Maximum number of iterations reached."
    pub max_iter_reached: bool,
}

/// `dirichlet_fp(alpha, logx_mean, maxit, abstol)`: `alpha <- inv_digamma(digamma(sum(alpha)) +
/// logx_mean)` while `max(abs(alpha0 - alpha)) > abstol` and fewer than `maxit` steps. A NaN difference
/// ends the loop.
pub fn dirichlet_fp(alpha: &[f64], logx_mean: &[f64], maxit: i32, abstol: f64) -> FixedPoint {
    let mut alpha = alpha.to_vec();
    let mut cnt = 0;
    let mut diff = 1.0;
    while diff > abstol && cnt < maxit {
        let alpha0 = alpha;
        let d = digamma(rcpp::sum(&alpha0));
        let y: Vec<f64> = logx_mean.iter().map(|&l| d + l).collect();
        alpha = inv_digamma(&y, 5);
        cnt += 1;
        assert_eq!(alpha0.len(), alpha.len(), "dirichlet_fp: alpha and logx_mean differ in length");
        let a: Vec<f64> = alpha0.iter().zip(&alpha).map(|(&p, &q)| (p - q).abs()).collect();
        diff = rcpp::max(&a);
    }
    FixedPoint { alpha, iterations: cnt, max_iter_reached: cnt == maxit }
}

/// R's `log()` of a double (`R_log`): `log(x)` for positive x, `-Inf` at zero, else NaN.
fn r_log(x: f64) -> f64 {
    if x > 0.0 {
        libm::log(x)
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else {
        R_NAN
    }
}

/// `pmax(.01, alpha0)`: NaN stays NaN.
fn pmax_001(v: f64) -> f64 {
    let ra = 0.01;
    if v.is_nan() || v > ra { v } else { ra }
}

/// The R function's failure: `if (min(x) == 0)` meets a missing value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DirichletError {
    MissingValue,
}

impl fmt::Display for DirichletError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DirichletError::MissingValue => write!(f, "fit_dirichlet: missing value where TRUE/FALSE needed"),
        }
    }
}

impl std::error::Error for DirichletError {}

/// [`fit_dirichlet`]'s result, with the steps before the fixed point (as M33's instrumented runs record
/// them).
#[derive(Clone, Debug, PartialEq)]
pub struct FitDirichlet {
    /// `$alpha`.
    pub alpha: Vec<f64>,
    /// `$sum`: R's `sum(alpha)`, in long double.
    pub sum: f64,
    /// The constant added to every entry when `min(x) == 0`; `None` when `x` has no zero.
    pub constant: Option<f64>,
    pub logx_mean: Vec<f64>,
    pub x_mean: Vec<f64>,
    pub x_squares: Vec<f64>,
    /// `pmax(.01, alpha0)`, the first fixed point's start.
    pub start: Vec<f64>,
    /// The first fixed point gave NA: the start drawn by `runif(length(alpha), 0.5, 1)` from `rng`.
    pub restart: Option<Vec<f64>>,
    /// The fixed point that gave `alpha` (the restart's when there was one).
    pub fixed_point: FixedPoint,
}

/// `fit_dirichlet(x, const, maxit, abstol)` on a column-major `nrow x ncol` matrix. `constant` is the
/// argument `const` (`None` when missing: `min(x[x > 0]) * .01`). Draws from `rng` only on the restart.
pub fn fit_dirichlet(
    x: &[f64],
    nrow: usize,
    ncol: usize,
    constant: Option<f64>,
    maxit: i32,
    abstol: f64,
    rng: &mut RRng,
) -> Result<FitDirichlet, DirichletError> {
    assert_eq!(x.len(), nrow * ncol, "fit_dirichlet: x is not nrow x ncol");
    // min(x) == 0; R's min() is NA/NaN if any entry is, and if() then fails
    if x.iter().any(|v| v.is_nan()) {
        return Err(DirichletError::MissingValue);
    }
    let mut x = x.to_vec();
    let mut used = None;
    let min = x.iter().copied().fold(f64::INFINITY, f64::min);
    if min == 0.0 {
        let c = constant.unwrap_or_else(|| {
            // min(x[x > 0]) * .01; Inf (with a warning) when nothing is positive
            x.iter().copied().filter(|&v| v > 0.0).fold(f64::INFINITY, f64::min) * 0.01
        });
        let d = 1.0 + 2.0 * c;
        for v in x.iter_mut() {
            *v = (*v + c) / d;
        }
        used = Some(c);
    }
    let rs = row_sums(&x, nrow, ncol);
    for j in 0..ncol {
        for i in 0..nrow {
            x[j * nrow + i] /= rs[i];
        }
    }
    let logx: Vec<f64> = x.iter().map(|&v| r_log(v)).collect();
    let logx_mean = col_means(&logx, nrow, ncol);
    let x_mean = col_means(&x, nrow, ncol);
    let sq: Vec<f64> = x.iter().map(|&v| r_pow(v, 2.0)).collect();
    let x_squares = col_means(&sq, nrow, ncol);
    let start: Vec<f64> = (0..ncol)
        .map(|k| {
            let xi = (x_mean[k] - x_squares[k]) / (x_squares[k] - r_pow(x_mean[k], 2.0));
            pmax_001(xi * x_mean[k])
        })
        .collect();
    let mut fp = dirichlet_fp(&start, &logx_mean, maxit, abstol);
    let mut restart = None;
    if fp.alpha.iter().any(|v| v.is_nan()) {
        let s: Vec<f64> = (0..fp.alpha.len()).map(|_| rng.runif(0.5, 1.0)).collect();
        fp = dirichlet_fp(&s, &logx_mean, maxit, abstol);
        restart = Some(s);
    }
    Ok(FitDirichlet {
        sum: sum(&fp.alpha, false),
        alpha: fp.alpha.clone(),
        constant: used,
        logx_mean,
        x_mean,
        x_squares,
        start,
        restart,
        fixed_point: fp,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_of_digamma() {
        for &a in &[0.05, 0.7, 3.0, 25.0, 400.0] {
            let x = inv_digamma(&[digamma(a)], 5)[0];
            assert!((x - a).abs() <= 1e-10 * a, "{a}: {x}");
        }
    }

    #[test]
    fn missing_value_is_an_error() {
        let mut rng = RRng::new(1);
        assert_eq!(fit_dirichlet(&[0.5, f64::NAN], 1, 2, None, 100000, 0.1, &mut rng),
                   Err(DirichletError::MissingValue));
    }
}
