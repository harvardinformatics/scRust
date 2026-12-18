//! pbinom and pbeta (R 4.5.3 src/nmath/pbinom.c, pbeta.c), through TOMS 708's `bratio`
//! (`crate::toms708`). Ported statement by statement; warnings have no effect on values and are
//! dropped, NaN returns are kept.

use crate::toms708::bratio;
use std::f64::consts::LN_2;

/// `ML_NAN`: R's `R_NaN`, 0.0/0.0 computed at run time on x86-64 (the default quiet NaN).
const ML_NAN: f64 = f64::from_bits(0xfff8_0000_0000_0000);

/// `R_D__0`
#[inline]
fn r_d_0(log_p: bool) -> f64 {
    if log_p { f64::NEG_INFINITY } else { 0. }
}

/// `R_D__1`
#[inline]
fn r_d_1(log_p: bool) -> f64 {
    if log_p { 0. } else { 1. }
}

/// `R_DT_0`
#[inline]
fn r_dt_0(lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail { r_d_0(log_p) } else { r_d_1(log_p) }
}

/// `R_DT_1`
#[inline]
fn r_dt_1(lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail { r_d_1(log_p) } else { r_d_0(log_p) }
}

/// `fmax2` (R src/nmath/fmax2.c).
#[inline]
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}

/// `R_forceint(x)`: `nearbyint(x)`, round half to even.
#[inline]
fn r_forceint(x: f64) -> f64 {
    x.round_ties_even()
}

/// `R_nonint(x)`
#[inline]
fn r_nonint(x: f64) -> bool {
    (x - r_forceint(x)).abs() > 1e-9 * fmax2(1., x.abs())
}

/// `pbinom`: the distribution function of the binomial distribution.
pub fn pbinom(x: f64, n: f64, p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || n.is_nan() || p.is_nan() {
        return x + n + p;
    }
    if !n.is_finite() || !p.is_finite() {
        return ML_NAN;
    }

    if r_nonint(n) {
        return ML_NAN;
    }
    let n = r_forceint(n);
    // PR#8560: n=0 is a valid value
    if n < 0. || p < 0. || p > 1. {
        return ML_NAN;
    }

    if x < 0. {
        return r_dt_0(lower_tail, log_p);
    }
    let x = (x + 1e-7).floor();
    if n <= x {
        return r_dt_1(lower_tail, log_p);
    }
    pbeta(p, x + 1., n - x, !lower_tail, log_p)
}

/// `pbeta_raw`: the incomplete beta ratio I_x(a, b) by `bratio`, for a, b >= 0.
pub fn pbeta_raw(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x >= 1. {
        // may happen when called from qbeta()
        return r_dt_1(lower_tail, log_p);
    }
    // treat limit cases correctly here:
    if a == 0. || b == 0. || !a.is_finite() || !b.is_finite() {
        // NB:  0 <= x < 1 :
        if a == 0. && b == 0. {
            // point mass 1/2 at each of {0,1} :
            return if log_p { -LN_2 } else { 0.5 };
        }
        if a == 0. || a / b == 0. {
            // point mass 1 at 0 ==> P(X <= x) = 1, all x >= 0
            return r_dt_1(lower_tail, log_p);
        }
        if b == 0. || b / a == 0. {
            // point mass 1 at 1 ==> P(X <= x) = 0, all x < 1
            return r_dt_0(lower_tail, log_p);
        }
        // else, remaining case:  a = b = Inf : point mass 1 at 1/2
        return if x < 0.5 { r_dt_0(lower_tail, log_p) } else { r_dt_1(lower_tail, log_p) };
    }
    if x <= 0. {
        return r_dt_0(lower_tail, log_p);
    }

    // Now:  0 < a < Inf;  0 < b < Inf  and  0 < x < 1

    let x1 = 0.5 - x + 0.5;
    let (w, wc, _ierr) = bratio(a, b, x, x1, log_p);
    // (ierr only gives a warning in R)
    if lower_tail { w } else { wc }
}

/// `pbeta`: the distribution function of the beta distribution.
pub fn pbeta(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() {
        return x + a + b;
    }

    if a < 0. || b < 0. {
        return ML_NAN;
    }
    // allowing a==0 and b==0  <==> treat as one- or two-point mass

    pbeta_raw(x, a, b, lower_tail, log_p)
}
