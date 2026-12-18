//! TOMS 708 (R 4.5.3 src/nmath/toms708.c): `bratio`, the incomplete beta ratio I_x(a, b), and the
//! ancillary routines on its call path. Ported statement by statement, keeping R's evaluation order
//! and every intermediate a `double`; the C `goto`s become labelled blocks and a small state machine.
//! TOMS 708 deliberately uses its own ancillary routines (gamln, alnrel, rlog1, ...), not R's: so
//! does this port. Every C math call goes through `crate::libm` (glibc), as R's does.
//! Warnings (MATHLIB_WARNING) do not change values and are dropped. Loop exits are written as the
//! negation of the C `while` condition, so that NaNs behave as in C.
//! Lints that would rewrite the C: constants as written in it (truncated, not the std consts),
//! its late initialisations, `u = log(c) + u`, and its branch structure.
#![allow(
    clippy::approx_constant,
    clippy::excessive_precision,
    clippy::manual_range_contains,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_late_init,
    clippy::assign_op_pattern,
    clippy::if_same_then_else
)]

use crate::libm::{cos, exp, expm1, ldexp, log, log1p, pow, sin};
use std::f64::consts::LN_2;


const ML_NEGINF: f64 = f64::NEG_INFINITY;
/// `ML_NAN`: R's `R_NaN`, 0.0/0.0 computed at run time on x86-64 (the default quiet NaN).
const ML_NAN: f64 = f64::from_bits(0xfff8_0000_0000_0000);
/// DBL_MIN
const DBL_MIN: f64 = f64::MIN_POSITIVE;
/// M_LN_SQRT_2PI (Rmath.h)
const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
/// M_SQRT_PI (Rmath.h)
const M_SQRT_PI: f64 = 1.772453850905516027298167483341;

/// The `min` macro of toms708.c: `((a < b)?a:b)`.
#[inline]
fn min(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}

/// The `max` macro of toms708.c: `((a > b)?a:b)`.
#[inline]
fn max(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

/// `R_D__0`
#[inline]
fn r_d_0(log_p: bool) -> f64 {
    if log_p { ML_NEGINF } else { 0. }
}

/// `R_D__1`
#[inline]
fn r_d_1(log_p: bool) -> f64 {
    if log_p { 0. } else { 1. }
}

/// `R_D_exp(x)`
#[inline]
fn r_d_exp(x: f64, log_p: bool) -> f64 {
    if log_p { x } else { exp(x) }
}

/// `R_Log1_Exp(x)` as redefined in toms708.c (in terms of `rexpm1`).
#[inline]
fn r_log1_exp(x: f64) -> f64 {
    if x > -LN_2 { log(-rexpm1(x)) } else { log1p(-exp(x)) }
}

/// `fmax2` (R src/nmath/fmax2.c).
#[inline]
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}

/// `logspace_add` (R src/nmath/pgamma.c).
#[inline]
fn logspace_add(logx: f64, logy: f64) -> f64 {
    fmax2(logx, logy) + log1p(exp(-(logx - logy).abs()))
}

/// The labels of `bratio` that are reached by `goto`.
#[derive(Clone, Copy)]
enum Go {
    WBpser,
    W1Bpser,
    Bfrac,
    L140,
    EndFromW,
    EndFromW1,
    EndFromW1Log,
    End,
}

/// `bratio`: evaluation of the incomplete beta function I_x(a, b). Returns `(w, w1, ierr)` with
/// w = I_x(a,b) and w1 = 1 - I_x(a,b) (on the log scale when `log_p`); `y` must be `1 - x`.
pub fn bratio(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> (f64, f64, i32) {
    let do_swap: bool;
    let mut n: i32;
    let mut ierr1: i32 = 0;
    let z: f64;
    let mut a0: f64;
    let mut b0: f64;
    let x0: f64;
    let y0: f64;
    let mut lambda: f64 = 0.;

    // eps = 2. * Rf_d1mach(3) == DBL_EPSILON
    let mut eps = 2. * (0.5 * f64::EPSILON);

    let mut w = r_d_0(log_p);
    let mut w1 = r_d_0(log_p);
    let mut ierr: i32;

    if x.is_nan() || y.is_nan() || a.is_nan() || b.is_nan() {
        return (w, w1, 9);
    }
    if a < 0. || b < 0. {
        return (w, w1, 1);
    }
    if a == 0. && b == 0. {
        return (w, w1, 2);
    }
    if x < 0. || x > 1. {
        return (w, w1, 3);
    }
    if y < 0. || y > 1. {
        return (w, w1, 4);
    }

    // check that 'y == 1 - x' :
    z = x + y - 0.5 - 0.5;

    if z.abs() > eps * 3. {
        return (w, w1, 5);
    }

    ierr = 0;
    if x == 0. {
        // L200:
        if a == 0. {
            return (w, w1, 6);
        }
        // L201:
        return (r_d_0(log_p), r_d_1(log_p), ierr);
    }
    if y == 0. {
        // L210:
        if b == 0. {
            return (w, w1, 7);
        }
        // L211:
        return (r_d_1(log_p), r_d_0(log_p), ierr);
    }

    if a == 0. {
        // L211:
        return (r_d_1(log_p), r_d_0(log_p), ierr);
    }
    if b == 0. {
        // L201:
        return (r_d_0(log_p), r_d_1(log_p), ierr);
    }

    eps = max(eps, 1e-15);
    let a_lt_b = a < b;
    if (if a_lt_b { b } else { a }) < eps * 0.001 {
        // L230: procedure for a and b < 0.001 * eps
        if log_p {
            if a_lt_b {
                w = log1p(-a / (a + b));
                w1 = log(a / (a + b));
            } else {
                w = log(b / (a + b));
                w1 = log1p(-b / (a + b));
            }
        } else {
            w = b / (a + b);
            w1 = a / (a + b);
        }
        return (w, w1, ierr);
    }

    let mut go: Go = 'pre: {
        if min(a, b) <= 1. {
            // ------------------------ a <= 1  or  b <= 1 ----
            do_swap = x > 0.5;
            if do_swap {
                a0 = b;
                x0 = y;
                b0 = a;
                y0 = x;
            } else {
                a0 = a;
                x0 = x;
                b0 = b;
                y0 = y;
            }
            // now have  x0 <= 1/2 <= y0  (still  x0+y0 == 1)

            if b0 < min(eps, eps * a0) {
                // L80:
                w = fpser(a0, b0, x0, eps, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                break 'pre Go::End;
            }

            if a0 < min(eps, eps * b0) && b0 * x0 <= 1. {
                // L90:
                w1 = apser(a0, b0, x0, eps);
                break 'pre Go::EndFromW1;
            }

            let mut did_bup = false;
            let to_l131: bool;
            if max(a0, b0) > 1. {
                // L20:  min(a,b) <= 1 < max(a,b)
                if b0 <= 1. {
                    break 'pre Go::WBpser;
                }

                if x0 >= 0.29 {
                    break 'pre Go::W1Bpser;
                }

                if x0 < 0.1 && pow(x0 * b0, a0) <= 0.7 {
                    break 'pre Go::WBpser;
                }

                if b0 > 15. {
                    w1 = 0.;
                    to_l131 = true;
                } else {
                    to_l131 = false;
                }
            } else {
                //  a, b <= 1
                if a0 >= min(0.2, b0) {
                    break 'pre Go::WBpser;
                }

                if pow(x0, a0) <= 0.9 {
                    break 'pre Go::WBpser;
                }

                if x0 >= 0.3 {
                    break 'pre Go::W1Bpser;
                }
                to_l131 = false;
            }
            n = 0; // (uninitialized in C when going straight to L131; only used after bup)
            if !to_l131 {
                n = 20; // goto L130;
                w1 = bup(b0, a0, y0, x0, n, eps, false);
                did_bup = true;
                b0 += n as f64;
            }
            // L131:
            bgrat(b0, a0, y0, x0, &mut w1, 15. * eps, &mut ierr1, false);
            if w1 == 0. || (0. < w1 && w1 < DBL_MIN) {
                // w1=0 or very close: "almost surely" from underflow, try more
                if did_bup {
                    // re-do that part on log scale:
                    w1 = bup(b0 - n as f64, a0, y0, x0, n, eps, true);
                } else {
                    w1 = ML_NEGINF; // = 0 on log-scale
                }
                bgrat(b0, a0, y0, x0, &mut w1, 15. * eps, &mut ierr1, true);
                if ierr1 != 0 {
                    ierr = 10 + ierr1;
                }
                break 'pre Go::EndFromW1Log;
            }
            // else
            if ierr1 != 0 {
                ierr = 10 + ierr1;
            }
            break 'pre Go::EndFromW1;
        } else {
            // L30: -------------------- both  a, b > 1  {a0 > 1  &  b0 > 1} ---

            // lambda := a y - b x  =  (a + b)y - b  =  a - (a+b)x    {using x + y == 1}
            lambda = if (a + b).is_finite() {
                if a > b { (a + b) * y - b } else { a - (a + b) * x }
            } else {
                a * y - b * x
            };
            do_swap = lambda < 0.;
            if do_swap {
                lambda = -lambda;
                a0 = b;
                x0 = y;
                b0 = a;
                y0 = x;
            } else {
                a0 = a;
                x0 = x;
                b0 = b;
                y0 = y;
            }

            if b0 < 40. {
                if b0 * x0 <= 0.7 || (log_p && lambda > 650.) {
                    break 'pre Go::WBpser;
                } else {
                    break 'pre Go::L140;
                }
            } else if a0 > b0 {
                // ----  a0 > b0 >= 40  ----
                if b0 <= 100. || lambda > b0 * 0.03 {
                    break 'pre Go::Bfrac;
                }
            } else if a0 <= 100. {
                break 'pre Go::Bfrac;
            } else if lambda > a0 * 0.03 {
                break 'pre Go::Bfrac;
            }

            // else if none of the above    L180:
            w = basym(a0, b0, lambda, eps * 100., log_p);
            w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
            break 'pre Go::End;
        }
    };

    // EVALUATION OF THE APPROPRIATE ALGORITHM, and TERMINATION OF THE PROCEDURE
    loop {
        match go {
            Go::WBpser => {
                // was L100
                w = bpser(a0, b0, x0, eps, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                go = Go::End;
            }
            Go::W1Bpser => {
                // was L110
                w1 = bpser(b0, a0, y0, eps, log_p);
                w = if log_p { r_log1_exp(w1) } else { 0.5 - w1 + 0.5 };
                go = Go::End;
            }
            Go::Bfrac => {
                w = bfrac(a0, b0, x0, y0, lambda, eps * 15., log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                go = Go::End;
            }
            Go::L140 => {
                // b0 := fractional_part( b0 )  in (0, 1]
                n = b0 as i32;
                b0 -= n as f64;
                if b0 == 0. {
                    n -= 1;
                    b0 = 1.;
                }

                w = bup(b0, a0, y0, x0, n, eps, false);

                if w < DBL_MIN && log_p {
                    // do not believe it; try bpser() :
                    b0 += n as f64;
                    go = Go::WBpser;
                    continue;
                }
                if x0 <= 0.7 {
                    w += bpser(a0, b0, x0, eps, false);
                    go = Go::EndFromW;
                    continue;
                }
                // L150:
                if a0 <= 15. {
                    n = 20;
                    w += bup(a0, b0, x0, y0, n, eps, false);
                    a0 += n as f64;
                }
                bgrat(a0, b0, x0, y0, &mut w, 15. * eps, &mut ierr1, false);
                if ierr1 != 0 {
                    ierr = 10 + ierr1;
                }
                go = Go::EndFromW;
            }
            Go::EndFromW => {
                if log_p {
                    w1 = log1p(-w);
                    w = log(w);
                } else {
                    w1 = 0.5 - w + 0.5;
                }
                go = Go::End;
            }
            Go::EndFromW1 => {
                if log_p {
                    w = log1p(-w1);
                    w1 = log(w1);
                } else {
                    w = 0.5 - w1 + 0.5;
                }
                go = Go::End;
            }
            Go::EndFromW1Log => {
                // *w1 = log(w1) already; w = 1 - w1  ==> log(w) = log(1 - exp(*w1))
                if log_p {
                    w = r_log1_exp(w1);
                } else {
                    w = -expm1(w1);
                    w1 = exp(w1);
                }
                go = Go::End;
            }
            Go::End => {
                if do_swap {
                    std::mem::swap(&mut w, &mut w1);
                }
                return (w, w1, ierr);
            }
        }
    }
}

/// `fpser`: evaluation of I_x(a,b) for b < min(eps, eps*a) and x <= 0.5.
fn fpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
    let mut ans: f64;
    let mut c: f64;
    let mut s: f64;
    let mut t: f64;
    let mut an: f64;

    // SET  ans := x^a :
    if log_p {
        ans = a * log(x);
    } else if a > eps * 0.001 {
        t = a * log(x);
        if t < exparg(1) {
            // exp(t) would underflow
            return 0.;
        }
        ans = exp(t);
    } else {
        ans = 1.;
    }

    // NOTE THAT 1/B(A,B) = B
    if log_p {
        ans += log(b) - log(a);
    } else {
        ans *= b / a;
    }

    let tol = eps / a;
    an = a + 1.;
    t = x;
    s = t / an;
    loop {
        an += 1.;
        t *= x;
        c = t / an;
        s += c;
        if !(c.abs() > tol) {
            break;
        }
    }

    if log_p {
        ans += log1p(a * s);
    } else {
        ans *= a * s + 1.;
    }
    ans
}

/// `apser`: yields the incomplete beta ratio I_{1-x}(b,a) for a <= min(eps,eps*b), b*x <= 1 and
/// x <= 0.5, i.e., a is very small.
fn apser(a: f64, b: f64, x: f64, eps: f64) -> f64 {
    const G: f64 = 0.577215664901533;

    let c: f64;
    let mut j: f64;
    let mut s: f64;
    let mut t: f64;
    let mut aj: f64;
    let bx = b * x;

    t = x - bx;
    if b * eps <= 0.02 {
        c = log(x) + psi(b) + G + t;
    } else {
        // b > 2e13 : psi(b) ~= log(b)
        c = log(bx) + G + t;
    }

    let tol = eps * 5. * c.abs();
    j = 1.;
    s = 0.;
    loop {
        j += 1.;
        t *= x - bx / j;
        aj = t / j;
        s += aj;
        if !(aj.abs() > tol) {
            break;
        }
    }

    -a * (c + s)
}

/// `bpser`: power series expansion for evaluating I_x(a,b) when b <= 1 or b*x <= 0.7.
fn bpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
    if x == 0. {
        return r_d_0(log_p);
    }
    // compute the factor  x^a/(a*Beta(a,b))
    let mut ans: f64;
    let mut c: f64;
    let z: f64;
    let a0 = min(a, b);
    if a0 >= 1. {
        // ------	 1 <= a0 <= b0  ------
        let z = a * log(x) - betaln(a, b);
        ans = if log_p { z - log(a) } else { exp(z) / a };
    } else {
        let t: f64;
        let mut u: f64;
        let apb: f64;
        let mut b0 = max(a, b);
        if b0 < 8. {
            if b0 <= 1. {
                // ------  a0 < 1  and  a0 <= b0 <= 1  ------
                if log_p {
                    ans = a * log(x);
                } else {
                    ans = pow(x, a);
                    if ans == 0. {
                        // once underflow, always underflow ..
                        return ans;
                    }
                }
                let apb = a + b;
                let z;
                if apb > 1. {
                    u = a + b - 1.;
                    z = (gam1(u) + 1.) / apb;
                } else {
                    z = gam1(apb) + 1.;
                }
                c = (gam1(a) + 1.) * (gam1(b) + 1.) / z;

                if log_p {
                    ans += log(c * (b / apb));
                } else {
                    ans *= c * (b / apb);
                }
            } else {
                // ------	a0 < 1 < b0 < 8	 ------
                u = gamln1(a0);
                let m = (b0 - 1.) as i32;
                if m >= 1 {
                    c = 1.;
                    for _i in 1..=m {
                        b0 += -1.;
                        c *= b0 / (a0 + b0);
                    }
                    u += log(c);
                }

                z = a * log(x) - u;
                b0 += -1.; // => b0 in (0, 7)
                apb = a0 + b0;
                if apb > 1. {
                    u = a0 + b0 - 1.;
                    t = (gam1(u) + 1.) / apb;
                } else {
                    t = gam1(apb) + 1.;
                }

                if log_p {
                    ans = z + log(a0 / a) + log1p(gam1(b0)) - log(t);
                } else {
                    ans = exp(z) * (a0 / a) * (gam1(b0) + 1.) / t;
                }
            }
        } else {
            // ------  a0 < 1 < 8 <= b0  ------
            u = gamln1(a0) + algdiv(a0, b0);
            z = a * log(x) - u;

            if log_p {
                ans = z + log(a0 / a);
            } else {
                ans = a0 / a * exp(z);
            }
        }
    }
    if ans == r_d_0(log_p) || (!log_p && a <= eps * 0.1) {
        return ans;
    }

    // COMPUTE THE SERIES
    let tol = eps / a;
    let mut n = 0.;
    let mut sum = 0.;
    let mut w: f64;
    c = 1.;
    loop {
        // sum is alternating as long as n < b (<==> 1 - b/n < 0)
        n += 1.;
        c *= (0.5 - b / n + 0.5) * x;
        w = c / (a + n);
        sum += w;
        if !(n < 1e7 && w.abs() > tol) {
            break;
        }
    }
    // (a warning when the series did not converge in time: no effect on the value)
    if log_p {
        if a * sum > -1. {
            ans += log1p(a * sum);
        } else {
            ans = ML_NEGINF;
        }
    } else if a * sum > -1. {
        ans *= a * sum + 1.;
    } else {
        // underflow to
        ans = 0.;
    }
    ans
}

/// `bup`: evaluation of I_x(a,b) - I_x(a+n,b) where n is a positive integer; eps is the tolerance.
#[allow(clippy::too_many_arguments)]
fn bup(a: f64, b: f64, x: f64, y: f64, n: i32, eps: f64, give_log: bool) -> f64 {
    let mut ret_val: f64;
    let mut k: i32;
    let mut mu: i32;
    let mut d: f64;
    let mut l: f64;

    // Obtain the scaling factor exp(-mu) and exp(mu)*(x^a * y^b / beta(a,b))/a
    let apb = a + b;
    let ap1 = a + 1.;
    if n > 1 && a >= 1. && apb >= ap1 * 1.1 {
        mu = exparg(1).abs() as i32;
        k = exparg(0) as i32;
        if mu > k {
            mu = k;
        }
        d = exp(-(mu as f64));
    } else {
        mu = 0;
        d = 1.;
    }

    // L10:
    ret_val = if give_log {
        brcmp1(mu, a, b, x, y, true) - log(a)
    } else {
        brcmp1(mu, a, b, x, y, false) / a
    };
    if n == 1 || (give_log && ret_val == ML_NEGINF) || (!give_log && ret_val == 0.) {
        return ret_val;
    }

    let nm1 = n - 1;
    let mut w = d;

    // LET K BE THE INDEX OF THE MAXIMUM TERM
    k = 0;
    if b > 1. {
        if y > 1e-4 {
            let r = (b - 1.) * x / y - a;
            if r >= 1. {
                k = if r < nm1 as f64 { r as i32 } else { nm1 };
            }
        } else {
            k = nm1;
        }

        // ADD THE INCREASING TERMS OF THE SERIES - if k > 0
        // L30:
        for i in 0..k {
            l = i as f64;
            d *= (apb + l) / (ap1 + l) * x;
            w += d;
        }
    }

    // L40:     ADD THE REMAINING TERMS OF THE SERIES
    for i in k..nm1 {
        l = i as f64;
        d *= (apb + l) / (ap1 + l) * x;
        w += d;
        if d <= eps * w {
            // relativ convergence (eps)
            break;
        }
    }

    // L50: TERMINATE THE PROCEDURE
    if give_log {
        ret_val += log(w);
    } else {
        ret_val *= w;
    }

    ret_val
}

/// `bfrac`: continued fraction expansion for I_x(a,b) when a, b > 1. It is assumed that
/// lambda = (a + b)*y - b.
fn bfrac(a: f64, b: f64, x: f64, y: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
    if !lambda.is_finite() {
        return ML_NAN;
    }
    let brc = brcomp(a, b, x, y, log_p);
    if brc.is_nan() {
        return ML_NAN;
    }
    if !log_p && brc == 0. {
        return 0.;
    }

    let c = lambda + 1.;
    let c0 = b / a;
    let c1 = 1. / a + 1.;
    let yp1 = y + 1.;
    let mut n = 0.;
    let mut p = 1.;
    let mut s = a + 1.;
    let mut an = 0.;
    let mut bn = 1.;
    let mut anp1 = 1.;
    let mut bnp1 = c / c1;
    let mut r = c1 / c;
    let mut r0: f64;

    // CONTINUED FRACTION CALCULATION
    const BFRAC_MAXIT: f64 = 1000.;
    loop {
        n += 1.;
        let mut w = n * x * (b - n); // overflows when b is almost DBL_MAX !
        let rescale = !w.is_finite();
        if rescale {
            w = n * x * ldexp(b - n, -20);
        }
        let mut t = n / a;
        let mut e = a / s;
        let alpha = p * (p + c0) * e * e * (w * x);
        e = (t + 1.) / (c1 + t + t);
        let beta = w / s
            + if rescale { ldexp(n + e * (c + n * yp1), -20) } else { n + e * (c + n * yp1) };
        p = t + 1.;
        s += 2.;

        // update an, bn, anp1, and bnp1
        t = alpha * an + beta * anp1;
        an = anp1;
        anp1 = t;
        t = alpha * bn + beta * bnp1;
        bn = bnp1;
        bnp1 = t;

        r0 = r;
        r = anp1 / bnp1;
        if (r - r0).abs() <= eps * r {
            break;
        }

        // rescale an, bn, anp1, and bnp1
        an /= bnp1;
        bn /= bnp1;
        anp1 = r;
        bnp1 = 1.;
        if n >= BFRAC_MAXIT {
            break;
        }
    }
    let _ = r0; // (only used in the non-convergence warning)
    if log_p { brc + log(r) } else { brc * r }
}

/// `brcomp`: evaluation of x^a * y^b / Beta(a,b).
fn brcomp(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> f64 {
    if x == 0. || y == 0. {
        return r_d_0(log_p);
    }
    let a0 = min(a, b);
    if a0 < 8. {
        let lnx: f64;
        let lny: f64;
        if x <= 0.375 {
            lnx = log(x);
            lny = alnrel(-x);
        } else if y > 0.375 {
            lnx = log(x);
            lny = log(y);
        } else {
            lnx = alnrel(-y);
            lny = log(y);
        }

        let mut z = a * lnx + b * lny;
        if a0 >= 1. {
            z -= betaln(a, b);
            return r_d_exp(z, log_p);
        }
        // else : PROCEDURE FOR a < 1 OR b < 1
        let mut b0 = max(a, b);
        if b0 >= 8. {
            // L80:
            let u = gamln1(a0) + algdiv(a0, b0);
            return if log_p { log(a0) + (z - u) } else { a0 * exp(z - u) };
        }
        // else :
        if b0 <= 1. {
            // algorithm for max(a,b) = b0 <= 1
            let e_z = r_d_exp(z, log_p);
            if !log_p && e_z == 0. {
                // exp() underflow
                return 0.;
            }

            let apb = a + b;
            if apb > 1. {
                z = (gam1(apb - 1.) + 1.) / apb;
            } else {
                z = gam1(apb) + 1.;
            }
            let c = (gam1(a) + 1.) * (gam1(b) + 1.) / z;
            return if log_p {
                e_z + log(a0 * c) - log1p(a0 / b0)
            } else {
                e_z * (a0 * c) / (a0 / b0 + 1.)
            };
        }

        // else : 		  ALGORITHM FOR 1 < b0 < 8
        let mut u = gamln1(a0);
        let n = (b0 - 1.) as i32;
        if n >= 1 {
            let mut c = 1.;
            for _i in 1..=n {
                b0 += -1.;
                c *= b0 / (a0 + b0);
            }
            u = log(c) + u;
        }
        z -= u;
        b0 += -1.;
        let apb = a0 + b0;
        let t;
        if apb > 1. {
            u = a0 + b0 - 1.;
            t = (gam1(u) + 1.) / apb;
        } else {
            t = gam1(apb) + 1.;
        }

        if log_p {
            log(a0) + z + log1p(gam1(b0)) - log(t)
        } else {
            a0 * exp(z) * (gam1(b0) + 1.) / t
        }
    } else {
        // PROCEDURE FOR a >= 8 AND b >= 8
        const CONST: f64 = 0.398942280401433; // == 1/sqrt(2*pi);
        let h: f64;
        let x0: f64;
        let y0: f64;
        let apb = a + b;
        let lambda = if apb.is_finite() {
            if a <= b { a - apb * x } else { apb * y - b }
        } else {
            a * y - b * x
        };
        if a <= b {
            h = a / b;
            x0 = h / (h + 1.);
            y0 = 1. / (h + 1.);
        } else {
            h = b / a;
            x0 = 1. / (h + 1.);
            y0 = h / (h + 1.);
        }

        let mut e = -lambda / a;
        let u: f64;
        let v: f64;
        if e.abs() > 0.6 {
            u = e - log(x / x0);
        } else {
            u = rlog1(e);
        }

        e = lambda / b;
        if e.abs() <= 0.6 {
            v = rlog1(e);
        } else {
            v = e - log(y / y0);
        }

        let z = if log_p { -(a * u + b * v) } else { exp(-(a * u + b * v)) };
        if log_p {
            -M_LN_SQRT_2PI + 0.5 * log(b * x0) + z - bcorr(a, b)
        } else {
            CONST * (b * x0).sqrt() * z * exp(-bcorr(a, b))
        }
    }
}

/// `brcmp1`: evaluation of exp(mu) * x^a * y^b / Beta(a,b).
fn brcmp1(mu: i32, a: f64, b: f64, x: f64, y: f64, give_log: bool) -> f64 {
    let a0 = min(a, b);
    if a0 < 8. {
        let lnx: f64;
        let lny: f64;
        if x <= 0.375 {
            lnx = log(x);
            lny = alnrel(-x);
        } else if y > 0.375 {
            // L11:
            lnx = log(x);
            lny = log(y);
        } else {
            lnx = alnrel(-y);
            lny = log(y);
        }

        // L20:
        let mut z = a * lnx + b * lny;
        if a0 >= 1. {
            z -= betaln(a, b);
            return esum(mu, z, give_log);
        }
        // else : PROCEDURE FOR a < 1 OR b < 1
        // L30:
        let mut b0 = max(a, b);
        if b0 >= 8. {
            // L80:                  ALGORITHM FOR b0 >= 8
            let u = gamln1(a0) + algdiv(a0, b0);
            return if give_log {
                log(a0) + esum(mu, z - u, true)
            } else {
                a0 * esum(mu, z - u, false)
            };
        } else if b0 <= 1. {
            //                   a0 < 1, b0 <= 1
            let ans = esum(mu, z, give_log);
            if ans == (if give_log { ML_NEGINF } else { 0. }) {
                return ans;
            }

            let apb = a + b;
            let z;
            if apb > 1. {
                // L40:
                z = (gam1(apb - 1.) + 1.) / apb;
            } else {
                z = gam1(apb) + 1.;
            }
            // L50:
            let c = if give_log {
                log1p(gam1(a)) + log1p(gam1(b)) - log(z)
            } else {
                (gam1(a) + 1.) * (gam1(b) + 1.) / z
            };
            return if give_log {
                ans + log(a0) + c - log1p(a0 / b0)
            } else {
                ans * (a0 * c) / (a0 / b0 + 1.)
            };
        }
        // else:               algorithm for	a0 < 1 < b0 < 8
        // L60:
        let mut u = gamln1(a0);
        let n = (b0 - 1.) as i32; // have n <= 6
        if n >= 1 {
            let mut c = 1.;
            for _i in 1..=n {
                b0 += -1.;
                c *= b0 / (a0 + b0);
                // L61:
            }
            u += log(c);
        }
        // L70:
        z -= u;
        b0 += -1.;
        let apb = a0 + b0;
        let t = if apb > 1. {
            // L71:
            (gam1(apb - 1.) + 1.) / apb
        } else {
            gam1(apb) + 1.
        };
        // L72:
        if give_log {
            log(a0) + esum(mu, z, true) + log1p(gam1(b0)) - log(t)
        } else {
            a0 * esum(mu, z, false) * (gam1(b0) + 1.) / t
        }
    } else {
        // PROCEDURE FOR A >= 8 AND B >= 8
        const CONST: f64 = 0.398942280401433; // == 1/sqrt(2*pi);
        // L100:
        let h: f64;
        let x0: f64;
        let y0: f64;
        let apb = a + b;
        let lambda = if apb.is_finite() {
            if a <= b { a - apb * x } else { apb * y - b }
        } else {
            a * y - b * x
        };
        if a > b {
            // L101:
            h = b / a;
            x0 = 1. / (h + 1.);
            y0 = h / (h + 1.);
        } else {
            h = a / b;
            x0 = h / (h + 1.);
            y0 = 1. / (h + 1.);
        }
        let lx0 = -log1p(b / a); // in both cases

        // L110:
        let mut e = -lambda / a;
        let u: f64;
        let v: f64;
        if e.abs() > 0.6 {
            // L111:
            u = e - log(x / x0);
        } else {
            u = rlog1(e);
        }

        // L120:
        e = lambda / b;
        if e.abs() > 0.6 {
            // L121:
            v = e - log(y / y0);
        } else {
            v = rlog1(e);
        }

        // L130:
        let z = esum(mu, -(a * u + b * v), give_log);
        if give_log {
            log(CONST) + (log(b) + lx0) / 2. + z - bcorr(a, b)
        } else {
            CONST * (b * x0).sqrt() * z * exp(-bcorr(a, b))
        }
    }
}

/// `bgrat`: asymptotic expansion for I_x(a,b) when a is larger than b. Computes w := w + I_x(a,b)
/// (on the log scale, `*w := log(exp(*w) + I_x(a,b))`, when `log_w`). It is assumed a >= 15 and
/// b <= 1; eps is the tolerance used; ierr reports the status of the results.
#[allow(clippy::too_many_arguments)]
fn bgrat(a: f64, b: f64, x: f64, y: f64, w: &mut f64, eps: f64, ierr: &mut i32, log_w: bool) {
    const N_TERMS_BGRAT: usize = 30;
    let mut c = [0f64; N_TERMS_BGRAT];
    let mut d = [0f64; N_TERMS_BGRAT];
    let bm1 = b - 0.5 - 0.5;
    let nu = a + bm1 * 0.5; // nu = a + (b-1)/2
    let lnx = if y > 0.375 { log(x) } else { alnrel(-y) };
    let z = -nu * lnx; // z =: u in (9.1) of D.&M.(1992)

    if b * z == 0. {
        // L_Error:    THE EXPANSION CANNOT BE COMPUTED
        *ierr = 1;
        return;
    }

    // COMPUTATION OF THE EXPANSION
    let log_r = log(b) + log1p(gam1(b)) + b * log(z) + nu * lnx;
    let log_u = log_r - (algdiv(b, a) + b * log(nu));
    let u = exp(log_u);

    if log_u == ML_NEGINF {
        // L_Error:    THE EXPANSION CANNOT BE COMPUTED
        *ierr = 2;
        return;
    }

    let u_0 = u == 0.; // underflow --> do work with log(u) == log_u !
    let l = if log_w {
        if *w == ML_NEGINF { 0. } else { exp(*w - log_u) }
    } else if *w == 0. {
        0.
    } else {
        exp(log(*w) - log_u)
    };

    let q_r = grat_r(b, z, log_r, eps); // = q/r of former grat1(b,z, r, &p, &q)
    let v = 0.25 / (nu * nu);
    let t2 = lnx * 0.25 * lnx;
    let mut j = q_r;
    let mut sum = j;
    let mut t = 1.;
    let mut cn = 1.;
    let mut n2 = 0.;
    for n in 1..=(N_TERMS_BGRAT as i32) {
        let bp2n = b + n2;
        j = (bp2n * (bp2n + 1.) * j + (z + bp2n + 1.) * t) * v;
        n2 += 2.;
        t *= t2;
        cn /= n2 * (n2 + 1.);
        let nm1 = (n - 1) as usize;
        c[nm1] = cn;
        let mut s = 0.;
        if n > 1 {
            let mut coef = b - n as f64;
            for i in 1..=nm1 {
                s += coef * c[i - 1] * d[nm1 - i];
                coef += b;
            }
        }
        d[nm1] = bm1 * cn + s / n as f64;
        let dj = d[nm1] * j;
        sum += dj;
        if sum <= 0. {
            // L_Error:    THE EXPANSION CANNOT BE COMPUTED
            *ierr = 3;
            return;
        }
        if dj.abs() <= eps * (sum + l) {
            *ierr = 0;
            break;
        } else if n == N_TERMS_BGRAT as i32 {
            // e.g. from pbeta(..., 0.001, 1e200)
            *ierr = 4;
        }
    }

    // ADD THE RESULTS TO W
    if log_w {
        // *w is in log space already:
        *w = logspace_add(*w, log_u + log(sum));
    } else {
        *w += if u_0 { exp(log_u + log(sum)) } else { u * sum };
    }
}

/// `grat_r`: scaled complement of the incomplete gamma ratio function, Q(a,x) / r with
/// r = e^(-x)* x^a / Gamma(a) == exp(log_r). It is assumed that a <= 1.
fn grat_r(a: f64, x: f64, log_r: f64, eps: f64) -> f64 {
    if a * x == 0. {
        // L130:
        if x <= a {
            // L100:
            exp(-log_r)
        } else {
            // L110:
            0.
        }
    } else if a == 0.5 {
        // L120:
        if x < 0.25 {
            let p = erf__(x.sqrt());
            (0.5 - p + 0.5) * exp(-log_r)
        } else {
            let sx = x.sqrt();
            erfc1(1, sx) / sx * M_SQRT_PI
        }
    } else if x < 1.1 {
        // L10:  Taylor series for  P(a,x)/x^a
        let mut an = 3.;
        let mut c = x;
        let mut sum = x / (a + 3.);
        let tol = eps * 0.1 / (a + 1.);
        let mut t: f64;
        loop {
            an += 1.;
            c *= -(x / an);
            t = c / (a + an);
            sum += t;
            if !(t.abs() > tol) {
                break;
            }
        }

        let j = a * x * ((sum / 6. - 0.5 / (a + 2.)) * x + 1. / (a + 1.));
        let z = a * log(x);
        let h = gam1(a);
        let g = h + 1.;

        if (x >= 0.25 && (a < x / 2.59)) || (z > -0.13394) {
            // L40:
            let l = rexpm1(z);
            let q = ((l + 0.5 + 0.5) * j - l) * g - h;
            if q <= 0. {
                // L110:
                0.
            } else {
                q * exp(-log_r)
            }
        } else {
            let p = exp(z) * g * (0.5 - j + 0.5);
            (0.5 - p + 0.5) * exp(-log_r)
        }
    } else {
        // L50: ----  (x >= 1.1)  ---- Continued Fraction Expansion
        let mut a2n_1 = 1.;
        let mut a2n = 1.;
        let mut b2n_1 = x;
        let mut b2n = x + (1. - a);
        let mut c = 1.;
        let mut am0: f64;
        let mut an0: f64;

        loop {
            a2n_1 = x * a2n + c * a2n_1;
            b2n_1 = x * b2n + c * b2n_1;
            am0 = a2n_1 / b2n_1;
            c += 1.;
            let c_a = c - a;
            a2n = a2n_1 + c_a * a2n;
            b2n = b2n_1 + c_a * b2n;
            an0 = a2n / b2n;
            if !((an0 - am0).abs() >= eps * an0) {
                break;
            }
        }

        an0
    }
}

/// `basym`: asymptotic expansion for I_x(a,b) for large a and b. lambda := a y - b x >= 0;
/// eps is the tolerance used. It is assumed that both a, b >= 15.
fn basym(a: f64, b: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
    // NUM IS THE MAXIMUM VALUE THAT N CAN TAKE IN THE DO LOOP ENDING AT STATEMENT 50.
    const NUM_IT: usize = 20;

    const E0: f64 = 1.12837916709551; // e0 == 2/sqrt(pi)
    const E1: f64 = 0.353553390593274; // e1 == 2^(-3/2)
    const LN_E0: f64 = 0.120782237635245; // == ln(e0)

    let mut a0 = [0f64; NUM_IT + 1];
    let mut b0 = [0f64; NUM_IT + 1];
    let mut c = [0f64; NUM_IT + 1];
    let mut d = [0f64; NUM_IT + 1];

    let f = a * rlog1(-lambda / a) + b * rlog1(lambda / b);
    let t: f64;
    if log_p {
        t = -f;
    } else {
        t = exp(-f);
        if t == 0. {
            return 0.; // once underflow, always underflow ..
        }
    }
    let z0 = f.sqrt();
    let z = z0 / E1 * 0.5;
    let z2 = f + f;
    let h: f64;
    let r0: f64;
    let r1: f64;
    let w0: f64;

    if a < b {
        h = a / b;
        r0 = 1. / (h + 1.);
        r1 = (b - a) / b;
        w0 = 1. / (a * (h + 1.)).sqrt();
    } else {
        h = b / a;
        r0 = 1. / (h + 1.);
        r1 = (b - a) / a;
        w0 = 1. / (b * (h + 1.)).sqrt();
    }

    a0[0] = r1 * 0.66666666666666663;
    c[0] = a0[0] * -0.5;
    d[0] = -c[0];
    let mut j0 = 0.5 / E0 * erfc1(1, z0);
    let mut j1 = E1;
    let mut sum = j0 + d[0] * w0 * j1;

    let mut s = 1.;
    let h2 = h * h;
    let mut hn = 1.;
    let mut w = w0;
    let mut znm1 = z;
    let mut zn = z2;
    let mut n = 2usize;
    while n <= NUM_IT {
        hn *= h2;
        a0[n - 1] = r0 * 2. * (h * hn + 1.) / (n as f64 + 2.);
        let np1 = n + 1;
        s += hn;
        a0[np1 - 1] = r1 * 2. * s / (n as f64 + 3.);

        for i in n..=np1 {
            let r = (i as f64 + 1.) * -0.5;
            b0[0] = r * a0[0];
            for m in 2..=i {
                let mut bsum = 0.;
                for j in 1..=(m - 1) {
                    let mmj = m - j;
                    bsum += (j as f64 * r - mmj as f64) * a0[j - 1] * b0[mmj - 1];
                }
                b0[m - 1] = r * a0[m - 1] + bsum / m as f64;
            }
            c[i - 1] = b0[i - 1] / (i as f64 + 1.);

            let mut dsum = 0.;
            for j in 1..=(i - 1) {
                dsum += d[i - j - 1] * c[j - 1];
            }
            d[i - 1] = -(dsum + c[i - 1]);
        }

        j0 = E1 * znm1 + (n as f64 - 1.) * j0;
        j1 = E1 * zn + n as f64 * j1;
        znm1 *= z2;
        zn *= z2;
        w *= w0;
        let t0 = d[n - 1] * w * j0;
        w *= w0;
        let t1 = d[np1 - 1] * w * j1;
        sum += t0 + t1;
        if t0.abs() + t1.abs() <= eps * sum {
            break;
        }
        n += 2;
    }

    if log_p {
        LN_E0 + t - bcorr(a, b) + log(sum)
    } else {
        let u = exp(-bcorr(a, b));
        E0 * t * u * sum
    }
}

/// `exparg`: l = 0: the largest positive W for which exp(W) can be computed; l != 0: the largest
/// negative W for which the computed value of exp(W) is nonzero (both with 0.99999 fuzz).
fn exparg(l: i32) -> f64 {
    const LNB: f64 = 0.69314718055995;
    // Rf_i1mach(16) = DBL_MAX_EXP = 1024;  Rf_i1mach(15) = DBL_MIN_EXP = -1021
    let m: i32 = if l == 0 { 1024 } else { -1021 - 1 };

    m as f64 * LNB * 0.99999
}

/// `esum`: evaluation of exp(mu + x).
fn esum(mu: i32, x: f64, give_log: bool) -> f64 {
    if give_log {
        return x + mu as f64;
    }

    // else :
    let w: f64;
    if x > 0. {
        // L10:
        if mu > 0 {
            return exp(mu as f64) * exp(x);
        }
        w = mu as f64 + x;
        if w < 0. {
            return exp(mu as f64) * exp(x);
        }
    } else {
        // x <= 0
        if mu < 0 {
            return exp(mu as f64) * exp(x);
        }
        w = mu as f64 + x;
        if w > 0. {
            return exp(mu as f64) * exp(x);
        }
    }
    exp(w)
}

/// `rexpm1`: evaluation of the function exp(x) - 1.
pub fn rexpm1(x: f64) -> f64 {
    const P1: f64 = 9.14041914819518e-10;
    const P2: f64 = 0.0238082361044469;
    const Q1: f64 = -0.499999999085958;
    const Q2: f64 = 0.107141568980644;
    const Q3: f64 = -0.0119041179760821;
    const Q4: f64 = 5.95130811860248e-4;

    if x.abs() <= 0.15 {
        x * (((P2 * x + P1) * x + 1.) / ((((Q4 * x + Q3) * x + Q2) * x + Q1) * x + 1.))
    } else {
        // |x| > 0.15 :
        let w = exp(x);
        if x > 0. { w * (0.5 - 1. / w + 0.5) } else { w - 0.5 - 0.5 }
    }
}

/// `alnrel`: evaluation of the function ln(1 + a).
fn alnrel(a: f64) -> f64 {
    if a.abs() > 0.375 {
        return log(1. + a);
    }
    // else : |a| <= 0.375
    const P1: f64 = -1.29418923021993;
    const P2: f64 = 0.405303492862024;
    const P3: f64 = -0.0178874546012214;
    const Q1: f64 = -1.62752256355323;
    const Q2: f64 = 0.747811014037616;
    const Q3: f64 = -0.0845104217945565;
    let t = a / (a + 2.);
    let t2 = t * t;
    let w = (((P3 * t2 + P2) * t2 + P1) * t2 + 1.) / (((Q3 * t2 + Q2) * t2 + Q1) * t2 + 1.);
    t * 2. * w
}

/// `rlog1`: evaluation of the function x - ln(1 + x).
fn rlog1(x: f64) -> f64 {
    const A: f64 = 0.0566749439387324;
    const B: f64 = 0.0456512608815524;
    const P0: f64 = 0.333333333333333;
    const P1: f64 = -0.224696413112536;
    const P2: f64 = 0.00620886815375787;
    const Q1: f64 = -1.27408923933623;
    const Q2: f64 = 0.354508718369557;

    let mut h: f64;
    let w1: f64;
    if x < -0.39 || x > 0.57 {
        // direct evaluation
        let w = x + 0.5 + 0.5;
        return x - log(w);
    }
    // else
    if x < -0.18 {
        // L10:
        h = x + 0.3;
        h /= 0.7;
        w1 = A - h * 0.3;
    } else if x > 0.18 {
        // L20:
        h = x * 0.75 - 0.25;
        w1 = B + h / 3.;
    } else {
        // Argument Reduction
        h = x;
        w1 = 0.;
    }

    // L30:              	Series Expansion
    let r = h / (h + 2.);
    let t = r * r;
    let w = ((P2 * t + P1) * t + P0) / ((Q2 * t + Q1) * t + 1.);
    t * 2. * (1. / (1. - r) - r * w) + w1
}

const ERF_C: f64 = 0.564189583547756;
const ERF_A: [f64; 5] =
    [7.7105849500132e-5, -0.00133733772997339, 0.0323076579225834, 0.0479137145607681, 0.128379167095513];
const ERF_B: [f64; 3] = [0.00301048631703895, 0.0538971687740286, 0.375795757275549];
const ERF_P: [f64; 8] = [
    -1.36864857382717e-7,
    0.564195517478974,
    7.21175825088309,
    43.1622272220567,
    152.98928504694,
    339.320816734344,
    451.918953711873,
    300.459261020162,
];
const ERF_Q: [f64; 8] = [
    1.,
    12.7827273196294,
    77.0001529352295,
    277.585444743988,
    638.980264465631,
    931.35409485061,
    790.950925327898,
    300.459260956983,
];
const ERF_R: [f64; 5] =
    [2.10144126479064, 26.2370141675169, 21.3688200555087, 4.6580782871847, 0.282094791773523];
const ERF_S: [f64; 4] = [94.153775055546, 187.11481179959, 99.0191814623914, 18.0124575948747];

/// `erf__`: evaluation of the real error function. (Same coefficients as `erfc1`.)
fn erf__(x: f64) -> f64 {
    let (c, a, b, p, q, r, s) = (ERF_C, ERF_A, ERF_B, ERF_P, ERF_Q, ERF_R, ERF_S);
    let mut t: f64;
    let x2: f64;
    let bot: f64;
    let top: f64;

    let ax = x.abs();
    if ax <= 0.5 {
        t = x * x;
        let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.;
        let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.;

        return x * (top / bot);
    }

    // else:  |x| > 0.5
    if ax <= 4. {
        //  |x| in (0.5, 4]
        let top = ((((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5]) * ax
            + p[6])
            * ax
            + p[7];
        let bot = ((((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5]) * ax
            + q[6])
            * ax
            + q[7];
        let rr = 0.5 - exp(-x * x) * top / bot + 0.5;
        return if x < 0. { -rr } else { rr };
    }

    // else:  |x| > 4
    if ax >= 5.8 {
        return if x > 0. { 1. } else { -1. };
    }

    // else:  4 < |x| < 5.8
    x2 = x * x;
    t = 1. / x2;
    top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
    bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.;
    t = (c - top / (x2 * bot)) / ax;
    let rr = 0.5 - exp(-x2) * t + 0.5;
    if x < 0. { -rr } else { rr }
}

/// `erfc1`: evaluation of the complementary error function: erfc1(0, x) = erfc(x),
/// erfc1(ind != 0, x) = exp(x*x)*erfc(x), the scaled erfc().
fn erfc1(ind: i32, x: f64) -> f64 {
    let (c, a, b, p, q, r, s) = (ERF_C, ERF_A, ERF_B, ERF_P, ERF_Q, ERF_R, ERF_S);
    let mut ret_val: f64;
    let e: f64;
    let mut t: f64;
    let w: f64;

    let ax = x.abs();
    //				|X| <= 0.5
    if ax <= 0.5 {
        let t = x * x;
        let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.;
        let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.;
        ret_val = 0.5 - x * (top / bot) + 0.5;
        if ind != 0 {
            ret_val *= exp(t);
        }
        return ret_val;
    }
    // else (L10:):		0.5 < |X| <= 4
    if ax <= 4. {
        let top = ((((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5]) * ax
            + p[6])
            * ax
            + p[7];
        let bot = ((((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5]) * ax
            + q[6])
            * ax
            + q[7];
        ret_val = top / bot;
    } else {
        //			|X| > 4
        // L20:
        if x <= -5.6 {
            // L50:            	LIMIT VALUE FOR "LARGE" NEGATIVE X
            ret_val = 2.;
            if ind != 0 {
                ret_val = exp(x * x) * 2.;
            }
            return ret_val;
        }
        if ind == 0 && (x > 100. || x * x > -exparg(1)) {
            // Underflow to limit for large positive x   when ind = 0
            // L60:
            return 0.;
        }

        // L30:  -5.6 < x < -4  or  4 < x <= 26.6286..
        t = 1. / (x * x);
        let top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
        let bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.;
        ret_val = (c - t * top / bot) / ax;
    }

    // L40:                 FINAL ASSEMBLY
    if ind != 0 {
        if x < 0. {
            ret_val = exp(x * x) * 2. - ret_val;
        }
    } else {
        // L41:  ind == 0 :
        w = x * x;
        t = w;
        e = w - t;
        ret_val = (0.5 - e + 0.5) * exp(-t) * ret_val;
        if x < 0. {
            ret_val = 2. - ret_val;
        }
    }
    ret_val
}

/// `gam1`: computation of 1/gamma(a+1) - 1 for -0.5 <= a <= 1.5.
fn gam1(a: f64) -> f64 {
    let d = a - 0.5;
    // t := if(a > 1/2)  a-1  else  a  ==>  in [-0.5, 0.5]  <==>  |t| <= 0.5
    let t = if d > 0. { d - 0.5 } else { a };

    if t < 0. {
        // L30:
        const R: [f64; 9] = [
            -0.422784335098468,
            -0.771330383816272,
            -0.244757765222226,
            0.118378989872749,
            9.30357293360349e-4,
            -0.0118290993445146,
            0.00223047661158249,
            2.66505979058923e-4,
            -1.32674909766242e-4,
        ];
        const S1: f64 = 0.273076135303957;
        const S2: f64 = 0.0559398236957378;
        let r = R;

        let top = (((((((r[8] * t + r[7]) * t + r[6]) * t + r[5]) * t + r[4]) * t + r[3]) * t + r[2])
            * t
            + r[1])
            * t
            + r[0];
        let bot = (S2 * t + S1) * t + 1.;
        let w = top / bot;
        if d > 0. { t * w / a } else { a * (w + 0.5 + 0.5) }
    } else if t == 0. {
        // L10: a in {0, 1}
        0.
    } else {
        // t > 0;  L20:
        const P: [f64; 7] = [
            0.577215664901533,
            -0.409078193005776,
            -0.230975380857675,
            0.0597275330452234,
            0.0076696818164949,
            -0.00514889771323592,
            5.89597428611429e-4,
        ];
        const Q: [f64; 5] =
            [1., 0.427569613095214, 0.158451672430138, 0.0261132021441447, 0.00423244297896961];
        let (p, q) = (P, Q);

        let top = (((((p[6] * t + p[5]) * t + p[4]) * t + p[3]) * t + p[2]) * t + p[1]) * t + p[0];
        let bot = (((q[4] * t + q[3]) * t + q[2]) * t + q[1]) * t + 1.;
        let w = top / bot;
        if d > 0. {
            // L21:
            t / a * (w - 0.5 - 0.5)
        } else {
            a * w
        }
    }
}

/// `gamln1`: evaluation of ln(gamma(1 + a)) for -0.2 <= a <= 1.25.
fn gamln1(a: f64) -> f64 {
    let w: f64;
    if a < 0.6 {
        const P0: f64 = 0.577215664901533;
        const P1: f64 = 0.844203922187225;
        const P2: f64 = -0.168860593646662;
        const P3: f64 = -0.780427615533591;
        const P4: f64 = -0.402055799310489;
        const P5: f64 = -0.0673562214325671;
        const P6: f64 = -0.00271935708322958;
        const Q1: f64 = 2.88743195473681;
        const Q2: f64 = 3.12755088914843;
        const Q3: f64 = 1.56875193295039;
        const Q4: f64 = 0.361951990101499;
        const Q5: f64 = 0.0325038868253937;
        const Q6: f64 = 6.67465618796164e-4;
        w = ((((((P6 * a + P5) * a + P4) * a + P3) * a + P2) * a + P1) * a + P0)
            / ((((((Q6 * a + Q5) * a + Q4) * a + Q3) * a + Q2) * a + Q1) * a + 1.);
        -a * w
    } else {
        // 0.6 <= a <= 1.25
        const R0: f64 = 0.422784335098467;
        const R1: f64 = 0.848044614534529;
        const R2: f64 = 0.565221050691933;
        const R3: f64 = 0.156513060486551;
        const R4: f64 = 0.017050248402265;
        const R5: f64 = 4.97958207639485e-4;
        const S1: f64 = 1.24313399877507;
        const S2: f64 = 0.548042109832463;
        const S3: f64 = 0.10155218743983;
        const S4: f64 = 0.00713309612391;
        const S5: f64 = 1.16165475989616e-4;
        let x = a - 0.5 - 0.5;
        w = (((((R5 * x + R4) * x + R3) * x + R2) * x + R1) * x + R0)
            / (((((S5 * x + S4) * x + S3) * x + S2) * x + S1) * x + 1.);
        x * w
    }
}

/// `psi`: evaluation of the digamma function psi(x) (0 when it cannot be computed).
fn psi(mut x: f64) -> f64 {
    const PIOV4: f64 = 0.785398163397448; // == pi / 4
    // dx0 = zero of psi() to extended precision :
    const DX0: f64 = 1.461632144968362341262659542325721325;

    // COEFFICIENTS FOR RATIONAL APPROXIMATION OF PSI(X) / (X - X0),  0.5 <= X <= 3.
    const P1: [f64; 7] = [
        0.0089538502298197,
        4.77762828042627,
        142.441585084029,
        1186.45200713425,
        3633.51846806499,
        4138.10161269013,
        1305.60269827897,
    ];
    const Q1: [f64; 6] =
        [44.8452573429826, 520.752771467162, 2210.0079924783, 3641.27349079381, 1908.310765963, 6.91091682714533e-6];

    // COEFFICIENTS FOR RATIONAL APPROXIMATION OF PSI(X) - LN(X) + 1 / (2*X),  X > 3.
    const P2: [f64; 4] = [-2.12940445131011, -7.01677227766759, -4.48616543918019, -0.648157123766197];
    const Q2: [f64; 4] = [32.2703493791143, 89.2920700481861, 54.6117738103215, 7.77788548522962];

    let mut m: i32;
    let mut n: i32;
    let mut nq: i32;
    let mut w: f64;
    let z: f64;
    let mut den: f64;
    let mut aug: f64;
    let mut sgn: f64;
    let mut upper: f64;

    // XMAX1 = THE SMALLEST POSITIVE FLOATING POINT CONSTANT WITH ENTIRELY INT REPRESENTATION.
    let mut xmax1 = i32::MAX as f64;
    let d2 = 0.5 / (0.5 * f64::EPSILON); // 0.5 / Rf_d1mach(3) = 2^52
    if xmax1 > d2 {
        xmax1 = d2;
    }

    // XSMALL = ABSOLUTE ARGUMENT BELOW WHICH PI*COTAN(PI*X) MAY BE REPRESENTED BY 1/X.
    let xsmall = 1e-9;
    aug = 0.;
    if x < 0.5 {
        // X < 0.5,  USE REFLECTION FORMULA  PSI(1-X) = PSI(X) + PI * COTAN(PI*X)
        if x.abs() <= xsmall {
            if x == 0. {
                return 0.; // L_err
            }
            // 0 < |X| <= XSMALL.  USE 1/X AS A SUBSTITUTE FOR  PI*COTAN(PI*X)
            aug = -1. / x;
        } else {
            // |x| > xsmall: REDUCTION OF ARGUMENT FOR COTAN
            // L100:
            w = -x;
            sgn = PIOV4;
            if w <= 0. {
                w = -w;
                sgn = -sgn;
            }
            // MAKE AN ERROR EXIT IF |X| >= XMAX1
            if w >= xmax1 {
                return 0.; // L_err
            }
            nq = w as i32;
            w -= nq as f64;
            nq = (w * 4.) as i32;
            w = (w - nq as f64 * 0.25) * 4.;
            // W IS NOW RELATED TO THE FRACTIONAL PART OF  4. * X. ADJUST ARGUMENT TO CORRESPOND
            // TO VALUES IN FIRST QUADRANT AND DETERMINE SIGN
            n = nq / 2;
            if n + n != nq {
                w = 1. - w;
            }
            z = PIOV4 * w;
            m = n / 2;
            if m + m != n {
                sgn = -sgn;
            }
            // DETERMINE FINAL VALUE FOR  -PI*COTAN(PI*X)
            n = (nq + 1) / 2;
            m = n / 2;
            m += m;
            if m == n {
                // CHECK FOR SINGULARITY
                if z == 0. {
                    return 0.; // L_err
                }
                // USE COS/SIN AS A SUBSTITUTE FOR COTAN, AND SIN/COS AS A SUBSTITUTE FOR TAN
                aug = sgn * (cos(z) / sin(z) * 4.);
            } else {
                // L140:
                aug = sgn * (sin(z) / cos(z) * 4.);
            }
        }

        x = 1. - x;
    }
    // L200:
    if x <= 3. {
        // 0.5 <= X <= 3.
        den = x;
        upper = P1[0] * x;

        for i in 1..=5 {
            den = (den + Q1[i - 1]) * x;
            upper = (upper + P1[i]) * x;
        }

        den = (upper + P1[6]) / (den + Q1[5]);
        let xmx0 = x - DX0;
        return den * xmx0 + aug;
    }

    // IF X >= XMAX1, PSI = LN(X)
    if x < xmax1 {
        // 3. < X < XMAX1
        w = 1. / (x * x);
        den = w;
        upper = P2[0] * w;

        for i in 1..=3 {
            den = (den + Q2[i - 1]) * w;
            upper = (upper + P2[i]) * w;
        }

        aug = upper / (den + Q2[3]) - 0.5 / x + aug;
    }
    aug + log(x)
}

/// `betaln`: evaluation of the logarithm of the beta function ln(beta(a0,b0)).
fn betaln(a0: f64, b0: f64) -> f64 {
    let mut a = min(a0, b0);
    let mut b = max(a0, b0);

    if a < 8. {
        if a < 1. {
            // A < 1
            if b < 8. {
                return gamln(a) + (gamln(b) - gamln(a + b));
            } else {
                return gamln(a) + algdiv(a, b);
            }
        }
        // else: 1 <= A < 8
        let mut w: f64;
        if a < 2. {
            if b <= 2. {
                return gamln(a) + gamln(b) - gsumln(a, b);
            }
            // else
            if b < 8. {
                w = 0.;
                // goto L40;
            } else {
                return gamln(a) + algdiv(a, b);
            }
        } else if b <= 1e3 {
            // L30:    REDUCTION OF A WHEN B <= 1000
            let n = (a - 1.) as i32;
            w = 1.;
            for _i in 1..=n {
                a += -1.;
                let h = a / b;
                w *= h / (h + 1.);
            }
            w = log(w);

            if b >= 8. {
                return w + gamln(a) + algdiv(a, b);
            }
            // else: goto L40
        } else {
            // L50:	reduction of A when  B > 1000
            let n = (a - 1.) as i32;
            w = 1.;
            for _i in 1..=n {
                a += -1.;
                w *= a / (a / b + 1.);
            }
            return log(w) - n as f64 * log(b) + (gamln(a) + algdiv(a, b));
        }
        // L40: 	1 < A <= B < 8 :  reduction of B
        let n = (b - 1.) as i32;
        let mut z = 1.;
        for _i in 1..=n {
            b += -1.;
            z *= b / (a + b);
        }
        w + log(z) + (gamln(a) + (gamln(b) - gsumln(a, b)))
    } else {
        // L60:			A >= 8
        const E: f64 = 0.918938533204673; // e == 0.5*LN(2*PI)
        let w = bcorr(a, b);
        let h = a / b;
        let u = -(a - 0.5) * log(h / (h + 1.));
        let v = b * alnrel(h);
        if u > v {
            log(b) * -0.5 + E + w - v - u
        } else {
            log(b) * -0.5 + E + w - u - v
        }
    }
}

/// `gsumln`: evaluation of the function ln(gamma(a + b)) for 1 <= a <= 2 and 1 <= b <= 2.
fn gsumln(a: f64, b: f64) -> f64 {
    let x = a + b - 2.; // in [0, 2]

    if x <= 0.25 {
        return gamln1(x + 1.);
    }

    // else
    if x <= 1.25 {
        return gamln1(x) + alnrel(x);
    }
    // else x > 1.25 :
    gamln1(x - 1.) + log(x * (x + 1.))
}

/// `bcorr`: evaluation of del(a0) + del(b0) - del(a0 + b0) where
/// ln(gamma(a)) = (a - 0.5)*ln(a) - a + 0.5*ln(2*pi) + del(a). It is assumed a0 >= 8 and b0 >= 8.
fn bcorr(a0: f64, b0: f64) -> f64 {
    const C0: f64 = 0.0833333333333333;
    const C1: f64 = -0.00277777777760991;
    const C2: f64 = 7.9365066682539e-4;
    const C3: f64 = -5.9520293135187e-4;
    const C4: f64 = 8.37308034031215e-4;
    const C5: f64 = -0.00165322962780713;

    let a = min(a0, b0);
    let b = max(a0, b0);

    let h = a / b;
    let c = h / (h + 1.);
    let x = 1. / (h + 1.);
    let x2 = x * x;

    // SET s<n> := (1 - x^n)/(1 - x)
    let s3 = x + x2 + 1.;
    let s5 = x + x2 * s3 + 1.;
    let s7 = x + x2 * s5 + 1.;
    let s9 = x + x2 * s7 + 1.;
    let s11 = x + x2 * s9 + 1.;

    // SET W = DEL(B) - DEL(A + B)
    let mut t = 1. / b;
    t *= t; // t := 1 / b^2
    let mut w = ((((C5 * s11 * t + C4 * s9) * t + C3 * s7) * t + C2 * s5) * t + C1 * s3) * t + C0;
    w *= c / b;

    // COMPUTE  DEL(A) + W
    t = 1. / a;
    t *= t; // t:= 1 / a^2
    (((((C5 * t + C4) * t + C3) * t + C2) * t + C1) * t + C0) / a + w
}

/// `algdiv`: computation of ln(gamma(b)/gamma(a+b)) when b >= 8.
fn algdiv(a: f64, b: f64) -> f64 {
    const C0: f64 = 0.0833333333333333;
    const C1: f64 = -0.00277777777760991;
    const C2: f64 = 7.9365066682539e-4;
    const C3: f64 = -5.9520293135187e-4;
    const C4: f64 = 8.37308034031215e-4;
    const C5: f64 = -0.00165322962780713;

    let c: f64;
    let d: f64;
    let h: f64;
    let x: f64;
    if a > b {
        h = b / a;
        c = 1. / (h + 1.);
        x = h / (h + 1.);
        d = a + (b - 0.5);
    } else {
        h = a / b;
        c = h / (h + 1.);
        x = 1. / (h + 1.);
        d = b + (a - 0.5);
    }

    // Set s<n> = (1 - x^n)/(1 - x) :
    let x2 = x * x;
    let s3 = x + x2 + 1.;
    let s5 = x + x2 * s3 + 1.;
    let s7 = x + x2 * s5 + 1.;
    let s9 = x + x2 * s7 + 1.;
    let s11 = x + x2 * s9 + 1.;

    // w := Del(b) - Del(a + b)
    let t = 1. / (b * b);
    let mut w = ((((C5 * s11 * t + C4 * s9) * t + C3 * s7) * t + C2 * s5) * t + C1 * s3) * t + C0;
    w *= c / b;

    // COMBINE THE RESULTS
    let u = d * alnrel(a / b);
    let v = a * (log(b) - 1.);
    if u > v { w - v - u } else { w - u - v }
}

/// `gamln`: evaluation of ln(gamma(a)) for positive a.
fn gamln(a: f64) -> f64 {
    const D: f64 = 0.418938533204673; // d == 0.5*(LN(2*PI) - 1)

    const C0: f64 = 0.0833333333333333;
    const C1: f64 = -0.00277777777760991;
    const C2: f64 = 7.9365066682539e-4;
    const C3: f64 = -5.9520293135187e-4;
    const C4: f64 = 8.37308034031215e-4;
    const C5: f64 = -0.00165322962780713;

    if a <= 0.8 {
        gamln1(a) - log(a) // ln(G(a+1)) - ln(a) == ln(G(a+1)/a) = ln(G(a))
    } else if a <= 2.25 {
        gamln1(a - 0.5 - 0.5)
    } else if a < 10. {
        let n = (a - 1.25) as i32;
        let mut t = a;
        let mut w = 1.;
        for _i in 1..=n {
            t += -1.;
            w *= t;
        }
        gamln1(t - 1.) + log(w)
    } else {
        // a >= 10
        let t = 1. / (a * a);
        let w = (((((C5 * t + C4) * t + C3) * t + C2) * t + C1) * t + C0) / a;
        D + w + (a - 0.5) * (log(a) - 1.)
    }
}
