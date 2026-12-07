//! `exp_rand()` and `rexp()` (R 4.5.3, `src/nmath/sexp.c`, `rexp.c`), milestone M19: Ahrens and
//! Dieter's (1972) algorithm SA for standard exponential deviates, as `rpois` uses it.

use crate::rng::RRng;

/// `q[k-1] = sum(log(2)^k / k!)`, k = 1..16, exactly as written in `sexp.c`.
const Q: [f64; 16] = [
    0.6931471805599453,
    0.9333736875190459,
    0.9888777961838675,
    0.9984959252914960,
    0.9998292811061389,
    0.9999833164100727,
    0.9999985691438767,
    0.9999998906925558,
    0.9999999924734159,
    0.9999999995283275,
    0.9999999999728814,
    0.9999999999985598,
    0.9999999999999289,
    0.9999999999999968,
    0.9999999999999999,
    1.0000000000000000,
];

/// `exp_rand()`: one standard exponential deviate. Draws one uniform, plus (when the fractional part
/// exceeds log 2) as many more as the series needs.
pub fn exp_rand(rng: &mut RRng) -> f64 {
    let mut a = 0.0;
    let mut u = rng.unif_rand(); // precaution if u = 0 is ever returned
    while u <= 0.0 || u >= 1.0 {
        u = rng.unif_rand();
    }
    loop {
        u += u;
        if u > 1.0 {
            break;
        }
        a += Q[0];
    }
    u -= 1.0;

    if u <= Q[0] {
        return a + u;
    }

    let mut i = 0;
    let mut ustar = rng.unif_rand();
    let mut umin = ustar;
    loop {
        ustar = rng.unif_rand();
        if umin > ustar {
            umin = ustar;
        }
        i += 1;
        if u <= Q[i] {
            break;
        }
    }
    a + umin * Q[0]
}

/// `rexp(1, rate)` as R's `rexp(scale)` computes it with `scale = 1/rate`: NaN if the scale is not
/// finite or not positive (0 gives 0 without a draw); else `scale * exp_rand()`.
pub fn rexp_one(rng: &mut RRng, rate: f64) -> f64 {
    let scale = 1.0 / rate;
    if !scale.is_finite() || scale <= 0.0 {
        if scale == 0.0 {
            return 0.0;
        }
        return f64::NAN;
    }
    scale * exp_rand(rng)
}

/// `rexp(n, rate)` with a scalar rate.
pub fn rexp(rng: &mut RRng, n: usize, rate: f64) -> Vec<f64> {
    (0..n).map(|_| rexp_one(rng, rate)).collect()
}
