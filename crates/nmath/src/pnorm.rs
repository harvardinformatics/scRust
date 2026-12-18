//! `pnorm()` (R 4.5.3, `src/nmath/pnorm.c`: `pnorm5` and `pnorm_both`, Cody's algorithm with R's
//! extensions), milestone M42: `pgamma`'s asymptotic expansion (`ppois_asymp`) calls it, and through
//! it `ppois`, which SoupX's `estimateNonExpressingCells` and `autoEstCont` call. Ported statement by
//! statement; `NO_DENORMS` is not defined in R, so denormalised results are returned.

use crate::libm::{exp, ldexp, log, log1p};

const M_SQRT_32: f64 = 5.656854249492380195206754896838;
const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;

const A: [f64; 5] = [
    2.2352520354606839287,
    161.02823106855587881,
    1067.6894854603709582,
    18154.981253343561249,
    0.065682337918207449113,
];
const B: [f64; 4] = [47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956];
const C: [f64; 9] = [
    0.39894151208813466764,
    8.8831497943883759412,
    93.506656132177855979,
    597.27027639480026226,
    2494.5375852903726711,
    6848.1904505362823326,
    11602.651437647350124,
    9842.7148383839780218,
    1.0765576773720192317e-8,
];
const D: [f64; 8] = [
    22.266688044328115691,
    235.38790178262499861,
    1519.377599407554805,
    6485.558298266760755,
    18615.571640885098091,
    34900.952721145977266,
    38912.003286093271411,
    19685.429676859990727,
];
const P: [f64; 6] = [
    0.21589853405795699,
    0.1274011611602473639,
    0.022235277870649807,
    0.001421619193227893466,
    2.9112874951168792e-5,
    0.02307344176494017303,
];
const Q: [f64; 5] = [
    1.28426009614491121,
    0.468238212480865118,
    0.0659881378689285515,
    0.00378239633202758244,
    7.29751555083966205e-5,
];

/// `pnorm(x, mu, sigma, lower_tail, log_p)` (`pnorm5`).
pub fn pnorm(x: f64, mu: f64, sigma: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN; // x - mu is NaN
    }
    let dt0 = if lower_tail { d0(log_p) } else { d1(log_p) };
    let dt1 = if lower_tail { d1(log_p) } else { d0(log_p) };
    if sigma <= 0.0 {
        if sigma < 0.0 {
            return f64::NAN; // ML_WARN_return_NAN
        }
        return if x < mu { dt0 } else { dt1 };
    }
    let p = (x - mu) / sigma;
    if !p.is_finite() {
        return if x < mu { dt0 } else { dt1 };
    }
    let (cum, ccum) = pnorm_both(p, if lower_tail { 0 } else { 1 }, log_p);
    if lower_tail {
        cum
    } else {
        ccum
    }
}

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

#[inline]
fn d_2(x: f64) -> f64 {
    ldexp(x, -1)
}

/// `pnorm_both(x, &cum, &ccum, i_tail, log_p)`: `(cum, ccum)`, of which `i_tail` (0 lower, 1 upper,
/// 2 both) says which are computed; the other keeps the value R's code leaves in it (0 here, as the
/// callers never read it).
pub fn pnorm_both(x: f64, i_tail: i32, log_p: bool) -> (f64, f64) {
    let mut cum = 0.0;
    let mut ccum = 0.0;
    if x.is_nan() {
        return (x, x);
    }
    let eps = f64::EPSILON * 0.5;
    let lower = i_tail != 1;
    let upper = i_tail != 0;

    let y = x.abs();
    let mut temp;
    let mut xnum;
    let mut xden;
    // do_del(X) and swap_tail, as macros in R
    let do_del = |xx: f64, temp: f64, cum: &mut f64, ccum: &mut f64| {
        let xsq = ldexp(ldexp(xx, 4).trunc(), -4);
        let del = (xx - xsq) * (xx + xsq);
        if log_p {
            *cum = (-xsq * d_2(xsq)) - d_2(del) + log(temp);
            if (lower && x > 0.0) || (upper && x <= 0.0) {
                *ccum = log1p(-exp(-xsq * d_2(xsq)) * exp(-d_2(del)) * temp);
            }
        } else {
            *cum = exp(-xsq * d_2(xsq)) * exp(-d_2(del)) * temp;
            *ccum = 1.0 - *cum;
        }
    };
    let swap_tail = |cum: &mut f64, ccum: &mut f64| {
        if x > 0.0 {
            let t = *cum;
            if lower {
                *cum = *ccum;
            }
            *ccum = t;
        }
    };

    if y <= 0.67448975 {
        if y > eps {
            let xsq = x * x;
            xnum = A[4] * xsq;
            xden = xsq;
            for i in 0..3 {
                xnum = (xnum + A[i]) * xsq;
                xden = (xden + B[i]) * xsq;
            }
        } else {
            xnum = 0.0;
            xden = 0.0;
        }
        temp = x * (xnum + A[3]) / (xden + B[3]);
        if lower {
            cum = 0.5 + temp;
        }
        if upper {
            ccum = 0.5 - temp;
        }
        if log_p {
            if lower {
                cum = log(cum);
            }
            if upper {
                ccum = log(ccum);
            }
        }
    } else if y <= M_SQRT_32 {
        xnum = C[8] * y;
        xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        temp = (xnum + C[7]) / (xden + D[7]);
        do_del(y, temp, &mut cum, &mut ccum);
        swap_tail(&mut cum, &mut ccum);
    } else if (log_p && y < 1e170)
        || (lower && -38.4674 < x && x < 8.2924)
        || (upper && -8.2924 < x && x < 38.4674)
    {
        let xsq = 1.0 / (x * x);
        xnum = P[5] * xsq;
        xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        do_del(x, temp, &mut cum, &mut ccum);
        swap_tail(&mut cum, &mut ccum);
    } else if x > 0.0 {
        cum = d1(log_p);
        ccum = d0(log_p);
    } else {
        cum = d0(log_p);
        ccum = d1(log_p);
    }
    (cum, ccum)
}
