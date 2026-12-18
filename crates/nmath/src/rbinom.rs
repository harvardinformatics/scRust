//! `rbinom()` (R 4.5.3, `src/nmath/rbinom.c`; `random2` in `src/library/stats/src/random.c`), milestone
//! M42 (SoupX's S0, docs/PLAN.md G2): Kachitvichyanukul and Schmeiser's BTPE for `n*p >= 30`, and
//! inversion below. SoupX's `adjustCounts(roundToInt = TRUE)` draws `rbinom(length(x), 1, x - floor(x))`.
//!
//! nmath keeps the setup in static variables between calls and redoes it only when `n` or `p` changes
//! ([`RBinom`] holds them, as [`crate::poisson`]'s `RPois` does for `rpois`); the inversion's `qn` and
//! the static `psave` decide the result's tail, so the state matters. The branch for `n >= INT_MAX`
//! (`qbinom` of one uniform) is not ported: it stops with a message.

use crate::arith::r_pow_di;
use crate::libm::log;
use crate::rng::RRng;

/// nmath's static state of `rbinom`.
#[derive(Clone, Debug)]
pub struct RBinom {
    c: f64,
    fm: f64,
    npq: f64,
    p1: f64,
    p2: f64,
    p3: f64,
    p4: f64,
    qn: f64,
    xl: f64,
    xll: f64,
    xlr: f64,
    xm: f64,
    xr: f64,
    psave: f64,
    nsave: i32,
    m: i32,
}

impl Default for RBinom {
    fn default() -> Self {
        RBinom::new()
    }
}

impl RBinom {
    /// The state of a fresh R session: `psave = -1`, `nsave = -1`, the rest 0.
    pub fn new() -> RBinom {
        RBinom {
            c: 0.0,
            fm: 0.0,
            npq: 0.0,
            p1: 0.0,
            p2: 0.0,
            p3: 0.0,
            p4: 0.0,
            qn: 0.0,
            xl: 0.0,
            xll: 0.0,
            xlr: 0.0,
            xm: 0.0,
            xr: 0.0,
            psave: -1.0,
            nsave: -1,
            m: 0,
        }
    }

    /// One draw, `rbinom(nin, pp)` (`rbinom.c`).
    pub fn draw(&mut self, rng: &mut RRng, nin: f64, pp: f64) -> f64 {
        if !nin.is_finite() {
            return f64::NAN;
        }
        let r0 = nin.round_ties_even();
        if r0 != nin {
            return f64::NAN;
        }
        if !pp.is_finite() || r0 < 0.0 || pp < 0.0 || pp > 1.0 {
            return f64::NAN;
        }
        if r0 == 0.0 || pp == 0.0 {
            return 0.0;
        }
        if pp == 1.0 {
            return r0;
        }
        if r0 >= i32::MAX as f64 {
            panic!("rbinom: size {nin} >= INT_MAX takes R's qbinom branch, which is not ported");
        }
        let n = r0 as i32;
        let p = if pp < 1.0 - pp { pp } else { 1.0 - pp }; // fmin2(pp, 1 - pp)
        let q = 1.0 - p;
        let np = n as f64 * p;
        let r = p / q;
        let g = r * (n as f64 + 1.0);
        let mut ix: i32;

        let small;
        if pp != self.psave || n != self.nsave {
            self.psave = pp;
            self.nsave = n;
            if np < 30.0 {
                self.qn = r_pow_di(q, n);
                small = true;
            } else {
                let ffm = np + p;
                self.m = ffm as i32;
                self.fm = self.m as f64;
                self.npq = np * q;
                self.p1 = ((2.195 * self.npq.sqrt() - 4.6 * q) as i32) as f64 + 0.5;
                self.xm = self.fm + 0.5;
                self.xl = self.xm - self.p1;
                self.xr = self.xm + self.p1;
                self.c = 0.134 + 20.5 / (15.3 + self.fm);
                let mut al = (ffm - self.xl) / (ffm - self.xl * p);
                self.xll = al * (1.0 + 0.5 * al);
                al = (self.xr - ffm) / (self.xr * q);
                self.xlr = al * (1.0 + 0.5 * al);
                self.p2 = self.p1 * (1.0 + self.c + self.c);
                self.p3 = self.p2 + self.c / self.xll;
                self.p4 = self.p3 + self.c / self.xlr;
                small = false;
            }
        } else {
            small = np < 30.0;
        }

        if !small {
            // np = n*p >= 30
            'outer: loop {
                let u = rng.unif_rand() * self.p4;
                let mut v = rng.unif_rand();
                if u <= self.p1 {
                    ix = (self.xm - self.p1 * v + u) as i32;
                    break 'outer;
                }
                if u <= self.p2 {
                    let x = self.xl + (u - self.p1) / self.c;
                    v = v * self.c + 1.0 - (self.xm - x).abs() / self.p1;
                    if v > 1.0 || v <= 0.0 {
                        continue;
                    }
                    ix = x as i32;
                } else if u > self.p3 {
                    ix = (self.xr - log(v) / self.xlr) as i32;
                    if ix > n {
                        continue;
                    }
                    v = v * (u - self.p3) * self.xlr;
                } else {
                    ix = (self.xl + log(v) / self.xll) as i32;
                    if ix < 0 {
                        continue;
                    }
                    v = v * (u - self.p2) * self.xll;
                }
                let k = (ix - self.m).abs();
                if k as f64 <= 20.0 || k as f64 >= self.npq / 2.0 - 1.0 {
                    let mut f = 1.0;
                    if self.m < ix {
                        for i in (self.m + 1)..=ix {
                            f *= g / i as f64 - r;
                        }
                    } else if self.m != ix {
                        for i in (ix + 1)..=self.m {
                            f /= g / i as f64 - r;
                        }
                    }
                    if v <= f {
                        break 'outer;
                    }
                } else {
                    let kf = k as f64;
                    let amaxp = (kf / self.npq) * ((kf * (kf / 3.0 + 0.625) + 0.1666666666666) / self.npq + 0.5);
                    let ynorm = -kf * kf / (2.0 * self.npq);
                    let alv = log(v);
                    if alv < ynorm - amaxp {
                        break 'outer;
                    }
                    if alv <= ynorm + amaxp {
                        let x1 = ix as f64 + 1.0;
                        let f1 = self.fm + 1.0;
                        let z = n as f64 + 1.0 - self.fm;
                        let w = (n - ix) as f64 + 1.0;
                        let z2 = z * z;
                        let x2 = x1 * x1;
                        let f2 = f1 * f1;
                        let w2 = w * w;
                        if alv
                            <= self.xm * log(f1 / x1)
                                + ((n - self.m) as f64 + 0.5) * log(z / w)
                                + (ix - self.m) as f64 * log(w * p / (x1 * q))
                                + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / f2) / f2) / f2) / f2) / f1 / 166320.0
                                + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / z2) / z2) / z2) / z2) / z / 166320.0
                                + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / x2) / x2) / x2) / x2) / x1 / 166320.0
                                + (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / w2) / w2) / w2) / w2) / w / 166320.0
                        {
                            break 'outer;
                        }
                    }
                }
            }
        } else {
            // np = n*p < 30: inversion
            'outer: loop {
                ix = 0;
                let mut f = self.qn;
                let mut u = rng.unif_rand();
                loop {
                    if u < f {
                        break 'outer;
                    }
                    if ix > 110 {
                        break;
                    }
                    u -= f;
                    ix += 1;
                    f *= g / ix as f64 - r;
                }
            }
        }
        if self.psave > 0.5 {
            ix = n - ix;
        }
        ix as f64
    }

    /// `rbinom(n, size, prob)` (`random2`): `n` draws, `size` and `prob` recycled.
    pub fn rbinom(&mut self, rng: &mut RRng, n: usize, size: &[f64], prob: &[f64]) -> Vec<f64> {
        if n == 0 {
            return Vec::new();
        }
        if size.is_empty() || prob.is_empty() {
            return vec![f64::NAN; n];
        }
        (0..n).map(|i| self.draw(rng, size[i % size.len()], prob[i % prob.len()])).collect()
    }
}
