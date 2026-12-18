//! The binomial and hypergeometric distributions as R 4.5.3 computes them, milestone M42 (SoupX's S0;
//! docs/PLAN.md G3): `pow1p` and `dbinom_raw` (`src/nmath/dbinom.c`, both the log and the plain
//! density), `dhyper` (`dhyper.c`), and `phyper` with `pdhyper` (`phyper.c`), whose sum R keeps in
//! long double (`LDOUBLE`, the x87 80-bit format: [`crate::ldouble::F80`]). Each is translated
//! statement by statement; warnings have no effect on values and are dropped, NaN returns are kept.
//! `stirlerr` and `bd0` are [`crate::nbinom`]'s.
//!
//! SoupX's `quickMarkers` calls `phyper(nObs - 1, nTot, ncol(toc) - nTot, clCnts, lower.tail = FALSE)`.

use crate::ldouble::F80;
use crate::libm::{exp, log, log1p, pow};
use crate::nbinom::{bd0, stirlerr};

const M_LN_2PI: f64 = 1.837877066409345483560659472811;

#[inline]
fn d0(log_p: bool) -> f64 {
    if log_p {
        f64::NEG_INFINITY
    } else {
        0.0
    }
}
#[inline]
fn d1(log_p: bool) -> f64 {
    if log_p {
        0.0
    } else {
        1.0
    }
}
/// R's `R_forceint`: `nearbyint`, ties to even.
#[inline]
fn forceint(x: f64) -> f64 {
    x.round_ties_even()
}
/// R's `R_nonint(x)`: `fabs(x - R_forceint(x)) > 1e-9 * fmax2(1., fabs(x))`.
#[inline]
fn nonint(x: f64) -> bool {
    let ax = x.abs();
    let m = if ax.is_nan() { 1.0 + ax } else if 1.0 < ax { ax } else { 1.0 };
    (x - forceint(x)).abs() > 1e-9 * m
}
#[inline]
fn neg_or_nonint(x: f64) -> bool {
    x < 0.0 || nonint(x)
}

/// `pow1p(x, y) = (1 + x)^y`, accurately also for `|x| << 1` (`dbinom.c`).
pub fn pow1p(x: f64, y: f64) -> f64 {
    if y.is_nan() {
        return if x == 0.0 { 1.0 } else { y };
    }
    if 0.0 <= y && y == y.trunc() && y <= 4.0 {
        match y as i32 {
            0 => return 1.0,
            1 => return x + 1.0,
            2 => return x * (x + 2.0) + 1.0,
            3 => return x * (x * (x + 3.0) + 3.0) + 1.0,
            4 => return x * (x * (x * (x + 4.0) + 6.0) + 4.0) + 1.0,
            _ => {}
        }
    }
    let xp1 = std::hint::black_box(x + 1.0);
    let x_ = std::hint::black_box(xp1 - 1.0);
    if x_ == x || x.abs() > 0.5 || x.is_nan() {
        pow(xp1, y)
    } else {
        exp(y * log1p(x))
    }
}

/// `dbinom_raw(x, n, p, q, give_log)` (`dbinom.c`).
pub fn dbinom_raw(x: f64, mut n: f64, p: f64, q: f64, give_log: bool) -> f64 {
    if p == 0.0 {
        return if x == 0.0 { d1(give_log) } else { d0(give_log) };
    }
    if q == 0.0 {
        return if x == n { d1(give_log) } else { d0(give_log) };
    }
    if x == 0.0 {
        if n == 0.0 {
            return d1(give_log);
        }
        return if p > q {
            if give_log {
                n * log(q)
            } else {
                pow(q, n)
            }
        } else if give_log {
            n * log1p(-p)
        } else {
            pow1p(-p, n)
        };
    }
    if x == n {
        return if p > q {
            if give_log {
                n * log1p(-q)
            } else {
                pow1p(-q, n)
            }
        } else if give_log {
            n * log(p)
        } else {
            pow(p, n)
        };
    }
    if x < 0.0 || x > n {
        return d0(give_log);
    }
    if !n.is_finite() {
        if x.is_finite() {
            return d0(give_log);
        }
        n = f64::MAX;
    }
    let lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    let lf = M_LN_2PI + log(x) + log1p(-x / n);
    let v = lc - 0.5 * lf;
    if give_log {
        v
    } else {
        exp(v)
    }
}

/// `dhyper(x, r, b, n, give_log)` (`dhyper.c`).
pub fn dhyper(mut x: f64, mut r: f64, mut b: f64, mut n: f64, give_log: bool) -> f64 {
    if x.is_nan() || r.is_nan() || b.is_nan() || n.is_nan() {
        return x + r + b + n;
    }
    if neg_or_nonint(r) || neg_or_nonint(b) || neg_or_nonint(n) || n > r + b {
        return f64::NAN;
    }
    if x < 0.0 {
        return d0(give_log);
    }
    if nonint(x) {
        return d0(give_log); // R_D_nonint_check (with a warning)
    }
    x = forceint(x);
    r = forceint(r);
    b = forceint(b);
    n = forceint(n);
    if n < x || r < x || n - x > b {
        return d0(give_log);
    }
    if n == 0.0 {
        return if x == 0.0 { d1(give_log) } else { d0(give_log) };
    }
    let p = n / (r + b);
    let q = (r + b - n) / (r + b);
    let p1 = dbinom_raw(x, r, p, q, give_log);
    let p2 = dbinom_raw(n - x, b, p, q, give_log);
    let p3 = dbinom_raw(n, r + b, p, q, give_log);
    if give_log {
        p1 + p2 - p3
    } else {
        p1 * p2 / p3
    }
}

/// `pdhyper(x, NR, NB, n, log_p)` (`phyper.c`): `phyper(x, ..., TRUE, FALSE) / dhyper(x, ...)`, its
/// sum in long double.
fn pdhyper(mut x: f64, nr: f64, nb: f64, n: f64, log_p: bool) -> f64 {
    let mut sum = F80::ZERO;
    let mut term = F80::from_f64(1.0);
    let eps = F80::from_f64(f64::EPSILON);
    while x > 0.0 && term >= eps * sum {
        // the factor in double (SSE), then the product in long double
        term = term * F80::from_f64(x * (nb - n + x) / (n + 1.0 - x) / (nr + 1.0 - x));
        sum = sum + term;
        x -= 1.0;
    }
    let ss = sum.to_f64();
    if log_p {
        log1p(ss)
    } else {
        1.0 + ss
    }
}

/// `phyper(x, NR, NB, n, lower_tail, log_p)` (`phyper.c`): `x` red balls in a sample of `n` from `NR`
/// red and `NB` black.
pub fn phyper(mut x: f64, mut nr: f64, mut nb: f64, mut n: f64, mut lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || nr.is_nan() || nb.is_nan() || n.is_nan() {
        return x + nr + nb + n;
    }
    x = (x + 1e-7).floor();
    nr = forceint(nr);
    nb = forceint(nb);
    n = forceint(n);
    if nr < 0.0 || nb < 0.0 || !(nr + nb).is_finite() || n < 0.0 || n > nr + nb {
        return f64::NAN;
    }
    if x * (nr + nb) > n * nr {
        // swap tails
        let old_nb = nb;
        nb = nr;
        nr = old_nb;
        x = n - x - 1.0;
        lower_tail = !lower_tail;
    }
    let dt0 = if lower_tail { d0(log_p) } else { d1(log_p) };
    let dt1 = if lower_tail { d1(log_p) } else { d0(log_p) };
    if x < 0.0 || x < n - nb {
        return dt0;
    }
    if x >= nr || x >= n {
        return dt1;
    }
    let d = dhyper(x, nr, nb, n, log_p);
    if (!log_p && d == 0.0) || (log_p && d == f64::NEG_INFINITY) {
        return dt0;
    }
    let pd = pdhyper(x, nr, nb, n, log_p);
    if log_p {
        // R_DT_Log(d + pd)
        if lower_tail {
            d + pd
        } else {
            crate::gammadist::log1_exp(d + pd)
        }
    } else {
        // R_D_Lval(d * pd)
        if lower_tail {
            d * pd
        } else {
            0.5 - d * pd + 0.5
        }
    }
}
