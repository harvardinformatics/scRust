//! `rpois()` (R 4.5.3, `src/nmath/rpois.c`), milestone M19: Ahrens and Dieter's (1982) algorithm, by
//! table inversion for means below 10 and by the normal approximation with squeeze, quotient and hat
//! acceptance from 10 up.
//!
//! The C function keeps its state in `static` variables between calls: the last mean, the table of
//! cumulative probabilities built so far for it, and the constants of the normal approximation. The
//! draws of one call depend on that state (a repeated small mean reuses and extends the table; a
//! repeated large mean skips the set-up), so the state is a value here, [`RPois`], kept for as long as
//! R's process would keep it: one for the whole computation, starting from [`RPois::new`] (a fresh
//! process, no earlier call). The number of uniforms, normals and exponentials a draw consumes varies.

use crate::exponential::exp_rand;
use crate::libm;
use crate::normal::norm_rand;
use crate::rng::RRng;

const A0: f64 = -0.5;
const A1: f64 = 0.3333333;
const A2: f64 = -0.2500068;
const A3: f64 = 0.2000118;
const A4: f64 = -0.1661269;
const A5: f64 = 0.1421878;
const A6: f64 = -0.1384794;
const A7: f64 = 0.1250060;

const ONE_7: f64 = 0.1428571428571428571;
const ONE_12: f64 = 0.0833333333333333333;
const ONE_24: f64 = 0.0416666666666666667;

/// `M_1_SQRT_2PI` from Rmath.h.
const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;

/// Factorial table (0:9)!.
const FACT: [f64; 10] = [1., 1., 2., 6., 24., 120., 720., 5040., 40320., 362880.];

/// `fsign(x, y)`: |x| with the sign of y (`src/nmath/fsign.c`; NaN in either gives NaN).
fn fsign(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if y >= 0.0 {
        x.abs()
    } else {
        -x.abs()
    }
}

/// The `static` variables of `rpois.c`, as a fresh R process has them (zero-initialised).
#[derive(Clone, Debug)]
pub struct RPois {
    l: i32,
    m: i32,
    b1: f64,
    b2: f64,
    c: f64,
    c0: f64,
    c1: f64,
    c2: f64,
    c3: f64,
    pp: [f64; 36],
    p0: f64,
    p: f64,
    q: f64,
    s: f64,
    d: f64,
    omega: f64,
    big_l: f64,
    muprev: f64,
    muprev2: f64,
}

impl Default for RPois {
    fn default() -> Self {
        Self::new()
    }
}

/// Where the C code's `goto Step_F` lands: from step N (`kflag = 0`) or from step E (`kflag = 1`).
enum Entry {
    StepF,
    StepE,
}

impl RPois {
    /// The state of a process that has not called `rpois` yet.
    pub fn new() -> RPois {
        RPois {
            l: 0,
            m: 0,
            b1: 0.0,
            b2: 0.0,
            c: 0.0,
            c0: 0.0,
            c1: 0.0,
            c2: 0.0,
            c3: 0.0,
            pp: [0.0; 36],
            p0: 0.0,
            p: 0.0,
            q: 0.0,
            s: 0.0,
            d: 0.0,
            omega: 0.0,
            big_l: 0.0,
            muprev: 0.0,
            muprev2: 0.0,
        }
    }

    /// `rpois(mu)`: one Poisson deviate (a whole number as a double); NaN if `mu` is not finite or
    /// negative; 0 without a draw if `mu` is 0.
    pub fn draw(&mut self, rng: &mut RRng, mu: f64) -> f64 {
        let mut difmuk = 0.0;
        let mut fk = 0.0;
        let mut u = 0.0;
        let mut pois = -1.0;
        let mut new_big_mu = false;

        if !mu.is_finite() || mu < 0.0 {
            return f64::NAN;
        }
        if mu <= 0.0 {
            return 0.0;
        }

        let big_mu = mu >= 10.0;
        if big_mu {
            new_big_mu = false;
        }

        if !(big_mu && mu == self.muprev) {
            // maybe compute new persistent parameters
            if big_mu {
                new_big_mu = true;
                // Case A (recalculation of s, d, l because mu has changed)
                self.muprev = mu;
                self.s = mu.sqrt();
                self.d = 6.0 * mu * mu;
                self.big_l = (mu - 1.1484).floor();
            } else {
                // Case B (start new table and calculate p0 if necessary)
                if mu != self.muprev {
                    self.muprev = mu;
                    self.m = 1.max(mu as i32);
                    self.l = 0; // pp[] is already ok up to pp[l]
                    self.p0 = libm::exp(-mu);
                    self.q = self.p0;
                    self.p = self.p0;
                }

                loop {
                    // Step U. uniform sample for inversion method
                    u = rng.unif_rand();
                    if u <= self.p0 {
                        return 0.0;
                    }

                    // Step T. table comparison until the end pp[l] of the pp-table of cumulative
                    // poisson probabilities
                    if self.l != 0 {
                        let start = if u <= 0.458 { 1 } else { self.l.min(self.m) };
                        let mut k = start;
                        while k <= self.l {
                            if u <= self.pp[k as usize] {
                                return k as f64;
                            }
                            k += 1;
                        }
                        if self.l == 35 {
                            // u > pp[35]
                            continue;
                        }
                    }
                    // Step C. creation of new poisson probabilities p[l..] and their cumulatives
                    // q =: pp[k]
                    self.l += 1;
                    let mut k = self.l;
                    while k <= 35 {
                        self.p *= mu / k as f64;
                        self.q += self.p;
                        self.pp[k as usize] = self.q;
                        if u <= self.q {
                            self.l = k;
                            return k as f64;
                        }
                        k += 1;
                    }
                    self.l = 35;
                }
            }
        }

        // Only if mu >= 10:

        // Step N. normal sample
        let g = mu + self.s * norm_rand(rng);

        if g >= 0.0 {
            pois = g.floor();
            // Step I. immediate acceptance if pois is large enough
            if pois >= self.big_l {
                return pois;
            }
            // Step S. squeeze acceptance
            fk = pois;
            difmuk = mu - fk;
            u = rng.unif_rand();
            if self.d * u >= difmuk * difmuk * difmuk {
                return pois;
            }
        }

        // Step P. preparations for steps Q and H (recalculations of parameters if necessary)
        if new_big_mu || mu != self.muprev2 {
            self.muprev2 = mu;
            self.omega = M_1_SQRT_2PI / self.s;
            self.b1 = ONE_24 / mu;
            self.b2 = 0.3 * self.b1 * self.b1;
            self.c3 = ONE_7 * self.b1 * self.b2;
            self.c2 = self.b2 - 15. * self.c3;
            self.c1 = self.b1 - 6. * self.b2 + 45. * self.c3;
            self.c0 = 1. - self.b1 + 3. * self.b2 - 15. * self.c3;
            self.c = 0.1069 / mu; // guarantees majorization by the 'hat'-function
        }

        let mut entry = if g >= 0.0 { Entry::StepF } else { Entry::StepE };
        let mut e = 0.0;
        loop {
            let kflag;
            match entry {
                Entry::StepF => {
                    // 'Subroutine' F is called (kflag = 0 for correct return)
                    kflag = 0;
                }
                Entry::StepE => {
                    // Step E. Exponential Sample
                    e = exp_rand(rng);
                    // sample t from the laplace 'hat'
                    u = 2.0 * rng.unif_rand() - 1.0;
                    let t = 1.8 + fsign(e, u);
                    if t <= -0.6744 {
                        continue;
                    }
                    pois = (mu + self.s * t).floor();
                    fk = pois;
                    difmuk = mu - fk;
                    kflag = 1;
                }
            }
            entry = Entry::StepE;

            // Step_F: 'subroutine' F: calculation of px, py, fx, fy.
            let (px, py);
            if pois < 10.0 {
                // use factorials from table fact[]
                px = -mu;
                py = libm::pow(mu, pois) / FACT[pois as i32 as usize];
            } else {
                // Case pois >= 10 uses polynomial approximation a0-a7 for accuracy when advisable
                let mut del = ONE_12 / fk;
                del = del * (1. - 4.8 * del * del);
                let v = difmuk / fk;
                if v.abs() <= 0.25 {
                    px = fk * v * v * (((((((A7 * v + A6) * v + A5) * v + A4) * v + A3) * v + A2) * v + A1) * v + A0)
                        - del;
                } else {
                    // |v| > 1/4
                    px = fk * libm::log(1. + v) - difmuk - del;
                }
                py = M_1_SQRT_2PI / fk.sqrt();
            }
            let mut x = (0.5 - difmuk) / self.s;
            x *= x; // x^2
            let fx = -0.5 * x;
            let fy = self.omega * (((self.c3 * x + self.c2) * x + self.c1) * x + self.c0);
            if kflag > 0 {
                // Step H. Hat acceptance (E is repeated on rejection)
                if self.c * u.abs() <= py * libm::exp(px + e) - fy * libm::exp(fx + e) {
                    break;
                }
            } else {
                // Step Q. Quotient acceptance (rare case)
                if fy - u * fy <= py * libm::exp(px - fx) {
                    break;
                }
            }
        }
        pois
    }

    /// `rpois(n, lambda)`: `n` deviates, the means recycled (R's `random1`); NaN where R gives `NA`.
    pub fn rpois(&mut self, rng: &mut RRng, n: usize, lambda: &[f64]) -> Vec<f64> {
        if lambda.is_empty() {
            return vec![f64::NAN; n];
        }
        (0..n).map(|i| self.draw(rng, lambda[i % lambda.len()])).collect()
    }
}
