//! CellBender's optimiser (`run.py: get_optimizer`; docs/PLAN.md H1 step 5): pyro's `ClippedAdam`
//! (`clip_norm` 10, element-wise) inside torch 1.13.1's `OneCycleLR` (max learning rate 10x the given
//! one, `total_steps` = batches per epoch x epochs, the defaults otherwise: `pct_start` 0.3, cosine
//! annealing, `div_factor` 25, `final_div_factor` 1e4, and `cycle_momentum`, which moves Adam's beta1
//! between 0.95 and 0.85). pyro keeps one optimiser and one scheduler per parameter, all built at the
//! first step with the same settings, so one schedule serves every parameter.
//!
//! The schedule is Python float arithmetic (float64), as torch computes it; the update is float32 with
//! the scalars rounded to float32 as torch's CPU kernels take them.

/// `OneCycleLR` (two phases, cosine).
#[derive(Clone, Debug)]
pub struct OneCycle {
    pub total_steps: usize,
    pub initial_lr: f64,
    pub max_lr: f64,
    pub min_lr: f64,
    /// `last_epoch`: steps taken by the scheduler (0 after construction).
    pub step_num: usize,
    pub lr: f64,
    pub beta1: f64,
}

const PCT_START: f64 = 0.3;
const MAX_MOMENTUM: f64 = 0.95;
const BASE_MOMENTUM: f64 = 0.85;

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

fn dd_add(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (s, e) = two_sum(a.0, b.0);
    let e = e + a.1 + b.1;
    two_sum(s, e)
}

fn dd_mul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let p = a.0 * b.0;
    let e = a.0.mul_add(b.0, -p) + (a.0 * b.1 + a.1 * b.0);
    two_sum(p, e)
}

/// -(t / d) for a double-double t and a double d, in double-double.
fn dd_div_neg(t: (f64, f64), d: f64) -> (f64, f64) {
    let q = t.0 / d;
    let p = q * d;
    let e = q.mul_add(d, -p);
    let r = (((t.0 - p) - e) + t.1) / d;
    let (h, l) = two_sum(q, r);
    (-h, -l)
}

/// The correctly rounded cosine of x in [0, pi] (double-double reduction by pi/2, then the Taylor series
/// of cos or sin). Python's `math.cos` in CellBender's image is glibc 2.27's, which is correctly rounded;
/// glibc 2.28's (the cluster's) is not, and differs from it in the last bit at some arguments.
pub fn cos_cr(x: f64) -> f64 {
    const PIO2: (f64, f64) = (1.570_796_326_794_896_6, 6.123_233_995_736_766e-17);
    let k = (x / PIO2.0).round();
    let r = dd_add((x, 0.0), dd_mul((-k, 0.0), PIO2));
    let r2 = dd_mul(r, r);
    let (mut c, mut tc) = ((1.0, 0.0), (1.0, 0.0));
    let (mut sn, mut ts) = (r, r);
    for n in 1..16 {
        tc = dd_div_neg(dd_mul(tc, r2), ((2 * n - 1) * (2 * n)) as f64);
        c = dd_add(c, tc);
        ts = dd_div_neg(dd_mul(ts, r2), ((2 * n) * (2 * n + 1)) as f64);
        sn = dd_add(sn, ts);
    }
    let v = match k as i64 {
        0 => c,
        1 => (-sn.0, -sn.1),
        2 => (-c.0, -c.1),
        _ => sn,
    };
    v.0 + v.1
}

fn anneal_cos(start: f64, end: f64, pct: f64) -> f64 {
    let cos_out = cos_cr(std::f64::consts::PI * pct) + 1.0;
    end + (start - end) / 2.0 * cos_out
}

impl OneCycle {
    /// The scheduler as constructed (its first `step()` is taken by the constructor: step 0).
    pub fn new(learning_rate: f64, total_steps: usize) -> OneCycle {
        let max_lr = learning_rate * 10.0;
        let initial_lr = max_lr / 25.0;
        let min_lr = initial_lr / 1e4;
        let mut s = OneCycle { total_steps, initial_lr, max_lr, min_lr, step_num: 0, lr: 0.0, beta1: 0.0 };
        s.compute();
        s
    }

    fn compute(&mut self) {
        let step = self.step_num as f64;
        let end1 = PCT_START * self.total_steps as f64 - 1.0;
        let end2 = (self.total_steps - 1) as f64;
        // phase 1: initial -> max (momentum max -> base); phase 2: max -> min (base -> max)
        if step <= end1 {
            let pct = (step - 0.0) / (end1 - 0.0);
            self.lr = anneal_cos(self.initial_lr, self.max_lr, pct);
            self.beta1 = anneal_cos(MAX_MOMENTUM, BASE_MOMENTUM, pct);
        } else {
            let pct = (step - end1) / (end2 - end1);
            self.lr = anneal_cos(self.max_lr, self.min_lr, pct);
            self.beta1 = anneal_cos(BASE_MOMENTUM, MAX_MOMENTUM, pct);
        }
    }

    /// `scheduler.step()`.
    pub fn step(&mut self) {
        self.step_num += 1;
        assert!(self.step_num <= self.total_steps, "Tried to step {} times; total_steps {}", self.step_num + 1, self.total_steps);
        self.compute();
    }
}

/// `ClippedAdam`'s state for one parameter tensor.
#[derive(Clone, Debug)]
pub struct AdamState {
    pub step: u64,
    pub exp_avg: Vec<f32>,
    pub exp_avg_sq: Vec<f32>,
}

impl AdamState {
    pub fn new(n: usize) -> AdamState {
        AdamState { step: 0, exp_avg: vec![0.0; n], exp_avg_sq: vec![0.0; n] }
    }
}

pub const CLIP_NORM: f32 = 10.0;
pub const BETA2: f64 = 0.999;
pub const ADAM_EPS: f32 = 1e-8;

/// One `ClippedAdam.step()` on one parameter with the scheduler's current `lr` and `beta1`
/// (`lrd` 1, no weight decay). `grad` is clamped in place, as pyro does.
pub fn adam_step(p: &mut [f32], grad: &mut [f32], st: &mut AdamState, lr: f64, beta1: f64) {
    st.step += 1;
    let b1 = beta1 as f32;
    let one_m_b1 = (1.0 - beta1) as f32;
    let b2 = BETA2 as f32;
    let one_m_b2 = (1.0 - BETA2) as f32;
    let bc1 = 1.0 - beta1.powi(st.step as i32);
    let bc2 = 1.0 - BETA2.powi(st.step as i32);
    let step_size = lr * bc2.sqrt() / bc1;
    let neg = (-step_size) as f32;
    // independent elements, in chunks: the same result at any thread count
    let n = p.len();
    let chunk = 1 << 16;
    let (sp, sg, sm, sv) = (crate::par::Shared::new(p), crate::par::Shared::new(grad), crate::par::Shared::new(&mut st.exp_avg), crate::par::Shared::new(&mut st.exp_avg_sq));
    crate::par::for_each(n.div_ceil(chunk), |c| {
        let (a, e) = (c * chunk, ((c + 1) * chunk).min(n));
        let (p, grad, ea, es) = unsafe { (sp.slice(a, e - a), sg.slice(a, e - a), sm.slice(a, e - a), sv.slice(a, e - a)) };
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            unsafe { update_avx2(p, grad, ea, es, b1, one_m_b1, b2, one_m_b2, neg) }
        } else {
            update(p, grad, ea, es, b1, one_m_b1, b2, one_m_b2, neg)
        }
    });
}

/// `update` compiled for AVX2 and FMA (vectorised; the same operations, so the same results).
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2,fma")]
unsafe fn update_avx2(p: &mut [f32], grad: &mut [f32], exp_avg: &mut [f32], exp_avg_sq: &mut [f32], b1: f32, one_m_b1: f32, b2: f32, one_m_b2: f32, neg: f32) {
    update(p, grad, exp_avg, exp_avg_sq, b1, one_m_b1, b2, one_m_b2, neg)
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn update(p: &mut [f32], grad: &mut [f32], exp_avg: &mut [f32], exp_avg_sq: &mut [f32], b1: f32, one_m_b1: f32, b2: f32, one_m_b2: f32, neg: f32) {
    for i in 0..p.len() {
        let g = grad[i].clamp(-CLIP_NORM, CLIP_NORM);
        grad[i] = g;
        // exp_avg.mul_(beta1).add_(grad, alpha=1 - beta1): torch's vectorised add is a fused multiply-add
        let m = g.mul_add(one_m_b1, exp_avg[i] * b1);
        exp_avg[i] = m;
        // exp_avg_sq.mul_(beta2).addcmul_(grad, grad, value=1 - beta2)
        let v = exp_avg_sq[i] * b2;
        let v = v + one_m_b2 * g * g;
        exp_avg_sq[i] = v;
        let denom = v.sqrt() + ADAM_EPS;
        // p.addcdiv_(exp_avg, denom, value=-step_size)
        p[i] += neg * m / denom;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Against the correctly rounded values (a 60-digit decimal series) at a few arguments, and glibc's cos
    /// within one unit elsewhere.
    #[test]
    fn cos_correctly_rounded() {
        let cases: [(f64, f64); 4] = [(0.0, 1.0), (1.0, 0.540_302_305_868_139_8), (3.0, -0.989_992_496_600_445_4), (std::f64::consts::PI, -1.0)];
        for (x, want) in cases {
            assert_eq!(cos_cr(x).to_bits(), want.to_bits(), "cos({x})");
        }
        for i in 0..=100_000 {
            let x = std::f64::consts::PI * i as f64 / 100_000.0;
            let (a, b) = (cos_cr(x), x.cos());
            assert!((a.to_bits() as i64 - b.to_bits() as i64).abs() <= 1, "cos({x}): {a} vs {b}");
        }
    }
}
