//! `rbeta()` (R 4.5.3, `src/nmath/rbeta.c`; `random2` in `src/library/stats/src/random.c`), milestone
//! M34: Cheng's (1978) algorithms, BB when both shapes exceed 1 and BC otherwise, each trial drawing two
//! uniforms and rejecting until it accepts. decontX starts its EM from `rbeta(nC, 10, 10)` (algorithm BB).
//!
//! The C function keeps its set-up constants in `static` variables between calls, with the last pair of
//! shapes: a repeated pair skips the set-up. The constants depend only on the shapes, so the draws do not
//! depend on that state; it is kept as a value here, [`RBeta`], as R's process keeps it, so that the
//! arithmetic is R's step for step. Every function of the C math library is glibc's ([`crate::libm`]).

use crate::arith::R_NAN;
use crate::libm;
use crate::rng::RRng;
use crate::summary::NA_REAL;

/// `expmax` in `rbeta.c`: `DBL_MAX_EXP * M_LN2`, `log(DBL_MAX)`.
const EXPMAX: f64 = 1024.0 * std::f64::consts::LN_2;

/// The state `rbeta.c` keeps in `static` variables: the set-up constants and the last shapes.
#[derive(Clone, Debug)]
pub struct RBeta {
    beta: f64,
    gamma: f64,
    delta: f64,
    k1: f64,
    k2: f64,
    olda: f64,
    oldb: f64,
}

impl Default for RBeta {
    fn default() -> Self {
        RBeta::new()
    }
}

/// `fmin2`: NaN if either is NaN, else the smaller.
fn fmin2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { x } else { y }
}

/// `fmax2`: NaN if either is NaN, else the larger.
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}

impl RBeta {
    /// The state of a fresh R process: no earlier call (`olda = oldb = -1`, the constants zero).
    pub fn new() -> RBeta {
        RBeta { beta: 0.0, gamma: 0.0, delta: 0.0, k1: 0.0, k2: 0.0, olda: -1.0, oldb: -1.0 }
    }

    /// `v_w_from__u1_bet(AA)`: `v = beta * log(u1 / (1 - u1))`, and `w = AA * exp(v)`, `DBL_MAX` when
    /// `v` exceeds `expmax` or the product is not finite.
    fn v_w(&self, u1: f64, aa: f64) -> (f64, f64) {
        let v = self.beta * libm::log(u1 / (1.0 - u1));
        let w = if v <= EXPMAX {
            let w = aa * libm::exp(v);
            if w.is_finite() { w } else { f64::MAX }
        } else {
            f64::MAX
        };
        (v, w)
    }

    /// One draw, `rbeta(aa, bb)` in C. NaN (R's `NaN`) for a NaN or negative shape; the degenerate
    /// shapes return without drawing (both 0 draws one uniform) and leave the state unchanged.
    pub fn draw(&mut self, rng: &mut RRng, aa: f64, bb: f64) -> f64 {
        if aa.is_nan() || bb.is_nan() || aa < 0. || bb < 0. {
            return R_NAN;
        }
        if !aa.is_finite() && !bb.is_finite() {
            return 0.5;
        }
        if aa == 0. && bb == 0. {
            return if rng.unif_rand() < 0.5 { 0. } else { 1. };
        }
        if !aa.is_finite() || bb == 0. {
            return 1.0;
        }
        if !bb.is_finite() || aa == 0. {
            return 0.0;
        }

        let qsame = self.olda == aa && self.oldb == bb;
        if !qsame {
            self.olda = aa;
            self.oldb = bb;
        }

        let a = fmin2(aa, bb);
        let b = fmax2(aa, bb); // a <= b
        let alpha = a + b;

        if a <= 1.0 {
            // Algorithm BC
            if !qsame {
                self.beta = 1.0 / a;
                self.delta = 1.0 + b - a;
                self.k1 = self.delta * (0.0138889 + 0.0416667 * a) / (b * self.beta - 0.777778);
                self.k2 = 0.25 + (0.5 + 0.25 / self.delta) * a;
            }
            let w = loop {
                let u1 = rng.unif_rand();
                let u2 = rng.unif_rand();
                let z;
                if u1 < 0.5 {
                    let y = u1 * u2;
                    z = u1 * y;
                    if 0.25 * u2 + z - y >= self.k1 {
                        continue;
                    }
                } else {
                    z = u1 * u1 * u2;
                    if z <= 0.25 {
                        break self.v_w(u1, b).1;
                    }
                    if z >= self.k2 {
                        continue;
                    }
                }
                let (v, w) = self.v_w(u1, b);
                if alpha * (libm::log(alpha / (a + w)) + v) - 1.3862944 >= libm::log(z) {
                    break w;
                }
            };
            if aa == a { a / (a + w) } else { w / (a + w) }
        } else {
            // Algorithm BB
            if !qsame {
                self.beta = ((alpha - 2.0) / (2.0 * a * b - alpha)).sqrt();
                self.gamma = a + 1.0 / self.beta;
            }
            // do { ... } while (r + alpha * log(alpha / (b + w)) < t), with two early exits
            let w = loop {
                let u1 = rng.unif_rand();
                let u2 = rng.unif_rand();
                let (v, w) = self.v_w(u1, a);
                let z = u1 * u1 * u2;
                let r = self.gamma * v - 1.3862944;
                let s = a + r - w;
                if s + 2.609438 >= 5.0 * z {
                    break w;
                }
                let t = libm::log(z);
                if s > t {
                    break w;
                }
                if !(r + alpha * libm::log(alpha / (b + w)) < t) {
                    break w;
                }
            };
            if aa != a { b / (b + w) } else { w / (b + w) }
        }
    }

    /// `rbeta(n, shape1, shape2)` (`random2`): `n` draws, the shapes recycled; all `NA` if either shape
    /// vector is empty.
    pub fn rbeta(&mut self, rng: &mut RRng, n: usize, shape1: &[f64], shape2: &[f64]) -> Vec<f64> {
        if shape1.is_empty() || shape2.is_empty() {
            return vec![NA_REAL; n];
        }
        (0..n).map(|i| self.draw(rng, shape1[i % shape1.len()], shape2[i % shape2.len()])).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degenerate_shapes() {
        let mut rng = RRng::new(1);
        let mut st = RBeta::new();
        assert!(st.draw(&mut rng, -1.0, 2.0).is_nan());
        assert_eq!(st.draw(&mut rng, f64::INFINITY, f64::INFINITY), 0.5);
        assert_eq!(st.draw(&mut rng, f64::INFINITY, 2.0), 1.0);
        assert_eq!(st.draw(&mut rng, 2.0, 0.0), 1.0);
        assert_eq!(st.draw(&mut rng, 0.0, 2.0), 0.0);
        assert_eq!(st.olda, -1.0);
        let x = st.draw(&mut rng, 10.0, 10.0);
        assert!(x > 0.0 && x < 1.0);
        assert_eq!((st.olda, st.oldb), (10.0, 10.0));
    }
}
