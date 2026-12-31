//! CellBender 0.3.2's model `full` and its guide (`model.py`, `vae/`), one minibatch's surrogate loss
//! and its gradients (docs/PLAN.md Part H, M51), written for this one model rather than through a
//! general autodiff framework (H3).
//!
//! What pyro's `TraceEnum_ELBO` (pyro 1.8.6, `max_plate_nesting=1`) computes for CellBender's model
//! and guide, written out:
//! - **the guide** draws `phi` (Gamma), `rho` (Beta, through a Dirichlet), `d_empty` (LogNormal),
//!   `p_logit_reg` (Normal), `z` (Normal; its log-density masked by `y`), `d_cell` (LogNormal) and
//!   `epsilon` (Gamma), all reparameterised (torch's implicit gradients for the Gamma and the
//!   Dirichlet: `standard_gamma_grad_one`, `dirichlet_grad_one`), and **enumerates** `y` (Bernoulli):
//!   every term that depends on `y` is taken for y = 0 and y = 1;
//! - **the model** is replayed on the guide's values;
//! - **the expectation** (pyro's `Dice` with its log-space einsum): a term of the plate that depends
//!   on `y` is weighted by `q(y) = exp(log q(y))`; one that does not, by the marginal
//!   `exp(m + log sum_y exp(log q(y) - m))` (one, up to rounding); the global terms (`phi`, the two
//!   medians' regularisers) by one. The gradient flows through the weights as well as the terms.
//!
//! The random draws are inputs ([`Noise`]): the guide's standard normals, standard gammas, the
//! Dirichlet draw and the dropout mask. In M51 they are CellBender's own, recorded on the CPU
//! (`validation/python/m51_onebatch.py`), so the loss and gradients can be set against CellBender's.
//!
//! Parameters are pyro's unconstrained values, in the order of [`NAMES`]; the gradients are with
//! respect to those, as pyro's optimiser sees them.

use crate::par::{self, Shared};
use crate::probe::par_gemm as gemm;

/// z's dimension and the hidden width (CellBender's defaults, the workflow's).
pub const ZD: usize = 64;
pub const H: usize = 512;
/// Hand-made features added to the encoders' inputs.
pub const NX: usize = 4;

/// pyro's param store names, sorted as the store lists them.
pub const NAMES: [&str; 42] = [
    "chi_ambient",
    "d_cell_scale",
    "d_empty_loc",
    "d_empty_scale",
    "decoder$$$network.0.layer.0.bias",
    "decoder$$$network.0.layer.0.weight",
    "decoder$$$network.0.layer.1.bias",
    "decoder$$$network.0.layer.1.weight",
    "decoder$$$network.1.layer.0.bias",
    "decoder$$$network.1.layer.0.weight",
    "encoder_other$$$batchnorm0.bias",
    "encoder_other$$$batchnorm0.weight",
    "encoder_other$$$batchnorm1.bias",
    "encoder_other$$$batchnorm1.weight",
    "encoder_other$$$batchnorm2.bias",
    "encoder_other$$$batchnorm2.weight",
    "encoder_other$$$eps_network.0.bias",
    "encoder_other$$$eps_network.0.weight",
    "encoder_other$$$eps_network.1.bias",
    "encoder_other$$$eps_network.1.weight",
    "encoder_other$$$eps_network.3.bias",
    "encoder_other$$$eps_network.3.weight",
    "encoder_other$$$eps_network.4.bias",
    "encoder_other$$$eps_network.4.weight",
    "encoder_other$$$eps_network.6.bias",
    "encoder_other$$$eps_network.6.weight",
    "encoder_other$$$layer1.bias",
    "encoder_other$$$layer1.weight",
    "encoder_other$$$layer2.bias",
    "encoder_other$$$layer2.weight",
    "encoder_other$$$layer3.bias",
    "encoder_other$$$layer3.weight",
    "encoder_z$$$loc_out.bias",
    "encoder_z$$$loc_out.weight",
    "encoder_z$$$network.0.layer.0.bias",
    "encoder_z$$$network.0.layer.0.weight",
    "encoder_z$$$sig_out.bias",
    "encoder_z$$$sig_out.weight",
    "phi_loc",
    "phi_scale",
    "rho_alpha",
    "rho_beta",
];

// Indices into NAMES.
pub const CHI_AMBIENT: usize = 0;
pub const D_CELL_SCALE: usize = 1;
pub const D_EMPTY_LOC: usize = 2;
pub const D_EMPTY_SCALE: usize = 3;
pub const DEC0_B: usize = 4;
pub const DEC0_W: usize = 5;
pub const DECBN_B: usize = 6;
pub const DECBN_W: usize = 7;
pub const DEC1_B: usize = 8;
pub const DEC1_W: usize = 9;
pub const BN0_B: usize = 10;
pub const BN0_W: usize = 11;
pub const BN1_B: usize = 12;
pub const BN1_W: usize = 13;
pub const BN2_B: usize = 14;
pub const BN2_W: usize = 15;
pub const E0_B: usize = 16;
pub const E0_W: usize = 17;
pub const E1_B: usize = 18;
pub const E1_W: usize = 19;
pub const E3_B: usize = 20;
pub const E3_W: usize = 21;
pub const E4_B: usize = 22;
pub const E4_W: usize = 23;
pub const E6_B: usize = 24;
pub const E6_W: usize = 25;
pub const L1_B: usize = 26;
pub const L1_W: usize = 27;
pub const L2_B: usize = 28;
pub const L2_W: usize = 29;
pub const L3_B: usize = 30;
pub const L3_W: usize = 31;
pub const ZLOC_B: usize = 32;
pub const ZLOC_W: usize = 33;
pub const Z0_B: usize = 34;
pub const Z0_W: usize = 35;
pub const ZSIG_B: usize = 36;
pub const ZSIG_W: usize = 37;
pub const PHI_LOC: usize = 38;
pub const PHI_SCALE: usize = 39;
pub const RHO_ALPHA: usize = 40;
pub const RHO_BETA: usize = 41;

/// Each parameter's shape for G analysed genes (pyro's unconstrained shapes).
pub fn shapes(g: usize) -> Vec<Vec<usize>> {
    let gx = g + NX;
    vec![
        vec![g],
        vec![1],
        vec![],
        vec![],
        vec![H],
        vec![H, ZD],
        vec![H],
        vec![H],
        vec![g],
        vec![g, H],
        vec![g],
        vec![g],
        vec![H],
        vec![H],
        vec![H],
        vec![H],
        vec![H],
        vec![H, gx],
        vec![H],
        vec![H],
        vec![H],
        vec![H, H],
        vec![H],
        vec![H],
        vec![1],
        vec![1, H],
        vec![H],
        vec![H, gx],
        vec![H],
        vec![H, H + NX],
        vec![1],
        vec![1, H + NX],
        vec![ZD],
        vec![ZD, H],
        vec![H],
        vec![H, g],
        vec![ZD],
        vec![ZD, H],
        vec![],
        vec![],
        vec![],
        vec![],
    ]
}

pub fn numel(shape: &[usize]) -> usize {
    shape.iter().product()
}

// ---- constants (consts.py) ---------------------------------------------------------------------
const NBPC_EPS: f32 = 1e-10;
const POISSON_EPS: f32 = 1e-10;
const REG_SCALE_AMBIENT: f32 = 0.01;
const REG_SCALE_SOFT: f32 = 10.0;
const REG_LOGIT_MEAN: f32 = 10.0;
const P_LOGIT_SCALE: f32 = 2.0;
const EPSILON_PRIOR: f32 = 50.0;
const RHO_ALPHA_PRIOR: f32 = 1.5;
const RHO_BETA_PRIOR: f32 = 50.0;
const RHO_MIN: f32 = 0.001;
/// `1000. - 0.001` in Python, then a float32 scalar.
const RHO_RANGE: f32 = 999.999;
/// `math.log(math.sqrt(2 * math.pi))`.
const LOG_SQRT_2PI: f32 = 0.918_938_533_204_672_7;
/// `phi_loc_prior ** 2 / phi_scale_prior ** 2` and `phi_loc_prior / phi_scale_prior ** 2` (0.2, 0.2).
const PHI_CONC_PRIOR: f32 = 1.0;
const PHI_RATE_PRIOR: f32 = 5.0;
/// The decoder's BatchNorm (FullyConnectedLayer: momentum 0.01, eps 0.001) and the encoder's (torch's
/// defaults: eps 1e-5, momentum 0.1).
pub const DEC_BN_EPS: f64 = 1e-3;
pub const DEC_BN_MOMENTUM: f32 = 0.01;
const ENC_BN_EPS: f64 = 1e-5;
pub const ENC_BN_MOMENTUM: f32 = 0.1;

/// The model's fixed inputs: the dataset's priors as CellBender's model and encoder hold them.
#[derive(Clone, Debug)]
pub struct Consts {
    /// `torch.tensor(np.log1p(cell_counts)).float()`.
    pub d_cell_loc_prior: f32,
    /// `torch.tensor(d_std)`: float64 in CellBender (it enters float32 operations as a scalar).
    pub d_cell_scale_prior: f64,
    /// `np.log1p(empty_counts, dtype=np.float32)`.
    pub d_empty_loc_prior: f32,
    pub d_empty_scale_prior: f32,
    /// `cell_logit`.
    pub p_logit_prior: f32,
    /// `empty_UMI_threshold` as float32.
    pub empty_umi_threshold: f32,
    /// `log_counts_crossover` and `np.exp(log_counts_crossover)` (float64; scalars in float32 ops).
    pub log_counts_crossover: f64,
    pub counts_crossover: f64,
    /// The encoder's `prior_log_cell_counts` (`np.log1p(cell_counts)`) and
    /// `empty_log_count_threshold` (`np.log1p(empty_UMI_threshold)`), float64.
    pub prior_log_cell_counts: f64,
    pub empty_log_count_threshold: f64,
    /// `chi_bar` (the model's `avg_gene_expression`).
    pub chi_bar: Vec<f32>,
}

impl Consts {
    pub fn new(p: &crate::dataset::Priors, empty_umi_threshold: i64, chi_bar: &[f32]) -> Consts {
        Consts {
            d_cell_loc_prior: p.cell_counts.ln_1p() as f32,
            d_cell_scale_prior: p.d_std,
            d_empty_loc_prior: (p.empty_counts as f32).ln_1p(),
            d_empty_scale_prior: p.d_empty_std as f32,
            p_logit_prior: p.cell_logit as f32,
            empty_umi_threshold: empty_umi_threshold as f32,
            log_counts_crossover: p.log_counts_crossover,
            counts_crossover: p.log_counts_crossover.exp(),
            prior_log_cell_counts: p.cell_counts.ln_1p(),
            empty_log_count_threshold: (empty_umi_threshold as f64).ln_1p(),
            chi_bar: chi_bar.to_vec(),
        }
    }
}

/// The guide's random draws for one minibatch of B droplets, in CellBender's order.
#[derive(Clone, Debug)]
pub struct Noise {
    /// Standard normals: `d_empty` [B], `p_logit_reg` [B], `z` [B x 64], `d_cell` [B].
    pub n_d_empty: Vec<f32>,
    pub n_p_logit: Vec<f32>,
    pub n_z: Vec<f32>,
    pub n_d_cell: Vec<f32>,
    /// Standard gamma draws: `phi` (one) and `epsilon` [B], for the concentrations the guide passes.
    pub g_phi: f32,
    pub g_epsilon: Vec<f32>,
    /// The Dirichlet draw of `rho` [B x 2].
    pub dirichlet: Vec<f32>,
    /// `Dropout1d`'s mask over droplets (1 kept, 0 dropped) [B].
    pub keep: Vec<f32>,
}

/// The decoder's BatchNorm running statistics (buffers, not parameters).
#[derive(Clone, Debug)]
pub struct DecoderBuffers {
    pub running_mean: Vec<f32>,
    pub running_var: Vec<f32>,
    pub num_batches_tracked: i64,
}

/// `EncodeNonZLatents`' five BatchNorm running statistics, in the order `batchnorm0` [G],
/// `batchnorm1`, `batchnorm2`, `eps_network[1]`, `eps_network[4]` [H each]. They update at every
/// guide call (training steps and test passes: the encoders stay in training mode) and are used
/// once `Posterior` puts the encoders in eval mode (the latents map).
#[derive(Clone, Debug)]
pub struct EncoderBuffers {
    pub running_mean: Vec<Vec<f32>>,
    pub running_var: Vec<Vec<f32>>,
}

impl EncoderBuffers {
    /// torch's initial buffers: means 0, variances 1.
    pub fn new(g: usize) -> EncoderBuffers {
        let sizes = [g, H, H, H, H];
        EncoderBuffers { running_mean: sizes.iter().map(|&n| vec![0.0; n]).collect(), running_var: sizes.iter().map(|&n| vec![1.0; n]).collect() }
    }

    /// torch's running update from one batch's statistics (mean, unbiased variance), as for the decoder.
    pub fn update(&mut self, stats: &[(Vec<f32>, Vec<f32>)]) {
        let m = ENC_BN_MOMENTUM as f64;
        for (i, (mean, var)) in stats.iter().enumerate() {
            for j in 0..mean.len() {
                self.running_mean[i][j] = (m * mean[j] as f64 + (1.0 - m) * self.running_mean[i][j] as f64) as f32;
                self.running_var[i][j] = (m * var[j] as f64 + (1.0 - m) * self.running_var[i][j] as f64) as f32;
            }
        }
    }
}

/// The encoder's offsets (`EncodeNonZLatents.offset`), frozen from the first minibatch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Offset {
    pub logit_p: f32,
    pub epsilon: f32,
}

/// Per-site log-probability sums (for comparison with CellBender's traces): (site, sum over
/// everything, as pyro's packed `log_prob`, scaled and masked).
pub type Sites = Vec<(String, f64)>;

/// One minibatch's result.
pub struct Evaluation {
    /// The loss pyro returns: `-elbo_particle`, float32.
    pub loss: f32,
    /// Gradients of the loss with respect to every unconstrained parameter (NAMES' order).
    pub grads: Vec<Vec<f32>>,
    pub sites: Sites,
    /// The decoder's batch statistics (mean, unbiased variance) for the running update.
    pub dec_bn_mean: Vec<f32>,
    pub dec_bn_var_unbiased: Vec<f32>,
    /// The encoder's batch statistics (`EncoderBuffers`' order), for its running update.
    pub enc_bn: Vec<(Vec<f32>, Vec<f32>)>,
    /// The offset, set from this batch if it was unset.
    pub offset: Offset,
}

// ---- elementwise functions as torch's CPU float kernels compute them ----------------------------
extern "C" {
    fn lgammaf_r(x: f32, sign: *mut i32) -> f32;
}

#[inline]
pub fn lgammaf(x: f32) -> f32 {
    let mut s = 0i32;
    unsafe { lgammaf_r(x, &mut s) }
}

/// torch's `calc_digamma(float)` (aten/src/ATen/native/Math.h).
pub fn digammaf(mut x: f32) -> f32 {
    const PSI_10: f32 = 2.251_752_589_066_721_1;
    if x == 0.0 {
        return f32::INFINITY.copysign(-x);
    }
    let x_is_integer = x == x.trunc();
    if x < 0.0 {
        if x_is_integer {
            return f32::NAN;
        }
        let r = (x as f64).fract();
        let pi_over_tan = (std::f64::consts::PI / (std::f64::consts::PI * r).tan()) as f32;
        return digammaf(1.0 - x) - pi_over_tan;
    }
    let mut result = 0.0f32;
    while x < 10.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    if x == 10.0 {
        return result + PSI_10;
    }
    const A: [f32; 7] = [8.333_333_333_333_333e-2, -2.109_279_609_279_609_3e-2, 7.575_757_575_757_576e-3, -4.166_666_666_666_667e-3, 3.968_253_968_253_968e-3, -8.333_333_333_333_333e-3, 8.333_333_333_333_333e-2];
    let mut y = 0.0f32;
    if x < 1.0e17 {
        let z = 1.0 / (x * x);
        let mut p = 0.0f32;
        for a in A {
            p = p * z + a;
        }
        y = z * p;
    }
    result + x.ln() - (0.5 / x) - y
}

/// torch's `digamma_one<double, double>` (Distributions.h), used by the reparameterised gradients.
fn digamma_one(mut x: f64) -> f64 {
    const PSI_10: f64 = 2.251_752_589_066_721_1;
    if x == 0.0 {
        return f64::INFINITY;
    }
    let mut additional = 0.0;
    let x_is_integer = x == x.floor();
    if x < 0.0 {
        if x_is_integer {
            return f64::INFINITY;
        }
        additional = -std::f64::consts::PI / (std::f64::consts::PI * x).tan();
        x = 1.0 - x;
    }
    let mut result = 0.0;
    while x < 10.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    if x == 10.0 {
        return result + PSI_10 + additional;
    }
    const A: [f64; 7] = [8.333_333_333_333_333e-2, -2.109_279_609_279_609_3e-2, 7.575_757_575_757_576e-3, -4.166_666_666_666_667e-3, 3.968_253_968_253_968e-3, -8.333_333_333_333_333e-3, 8.333_333_333_333_333e-2];
    let mut y = 0.0;
    if x < 1.0e17 {
        let z = 1.0 / (x * x);
        let mut p = 0.0;
        for a in A {
            p = p * z + a;
        }
        y = z * p;
    }
    result + x.ln() - (0.5 / x) - y + additional
}

/// torch's `standard_gamma_grad_one<float, double>`: d x / d alpha for x ~ Gamma(alpha, 1).
pub fn standard_gamma_grad(alpha_: f32, x_: f32) -> f32 {
    let x = x_ as f64;
    let alpha = alpha_ as f64;
    if x < 0.8 {
        let mut numer = 1.0f64;
        let mut denom = alpha;
        let mut series1 = numer / denom;
        let mut series2 = numer / (denom * denom);
        for i in 1..=5 {
            numer *= -x / i as f64;
            denom += 1.0;
            series1 += numer / denom;
            series2 += numer / (denom * denom);
        }
        let pow_x_alpha = x.powf(alpha);
        let gamma_pdf = x.powf(alpha - 1.0) * (-x).exp();
        let gamma_cdf = pow_x_alpha * series1;
        let gamma_cdf_alpha = (x.ln() - digamma_one(alpha)) * gamma_cdf - pow_x_alpha * series2;
        let result = -gamma_cdf_alpha / gamma_pdf;
        return if result.is_nan() { 0.0 } else { result as f32 };
    }
    if alpha > 8.0 {
        if 0.9 * alpha <= x && x <= 1.1 * alpha {
            let numer_1 = 1.0 + 24.0 * alpha * (1.0 + 12.0 * alpha);
            let numer_2 = 1440.0 * (alpha * alpha) + 6.0 * x * (53.0 - 120.0 * x) - 65.0 * x * x / alpha + alpha * (107.0 + 3600.0 * x);
            let denom = 1_244_160.0 * (alpha * alpha) * (alpha * alpha);
            return (numer_1 * numer_2 / denom) as f32;
        }
        let denom = (8.0 * alpha).sqrt();
        let term2 = denom / (alpha - x);
        let term3 = (x - alpha - alpha * (x / alpha).ln()).powf(-1.5);
        let term23 = if x < alpha { term2 - term3 } else { term2 + term3 };
        let term1 = (x / alpha).ln() * term23 - (2.0 / alpha).sqrt() * (alpha + x) / ((alpha - x) * (alpha - x));
        let stirling = 1.0 + 1.0 / (12.0 * alpha) * (1.0 + 1.0 / (24.0 * alpha));
        let numer = x * term1;
        return (-stirling * numer / denom) as f32;
    }
    let u = (x / alpha).ln();
    let v = alpha.ln();
    const C: [[f64; 8]; 3] = [
        [0.16009398, -0.094634809, 0.025146376, -0.0030648343, 1.0, 0.32668115, 0.10406089, 0.0014179084],
        [0.53487893, 0.1298071, 0.065735949, -0.0015649758, 0.16639465, 0.020070113, -0.0035938915, -0.00058392623],
        [0.040121004, -0.0065914022, -0.0026286047, -0.0013441777, 0.017050642, -0.0021309326, 0.00085092367, -1.5247877e-07],
    ];
    let mut cv = [0.0f64; 8];
    for i in 0..8 {
        cv[i] = C[0][i] + u * (C[1][i] + u * C[2][i]);
    }
    let p = cv[0] + v * (cv[1] + v * (cv[2] + v * cv[3]));
    let q = cv[4] + v * (cv[5] + v * (cv[6] + v * cv[7]));
    (p / q).exp() as f32
}

fn beta_grad_alpha_small(x: f32, alpha: f32, beta: f32) -> f32 {
    let factor = (digamma_one(alpha as f64) as f32) - (digamma_one((alpha + beta) as f64) as f32) - x.ln();
    let mut numer = 1.0f32;
    let mut series = numer / alpha * (factor + 1.0 / alpha);
    for i in 1..=10 {
        let ci = i as f32;
        numer *= (ci - beta) * x / ci;
        let denom = alpha + ci;
        series += numer / denom * (factor + 1.0 / denom);
    }
    let result = x * (1.0 - x).powf(-beta) * series;
    if result.is_nan() {
        0.0
    } else {
        result
    }
}

fn beta_grad_beta_small(x: f32, alpha: f32, beta: f32) -> f32 {
    let factor = (digamma_one((alpha + beta) as f64) as f32) - (digamma_one(beta as f64) as f32);
    let (mut numer, mut betas, mut dbetas, mut series) = (1.0f32, 1.0f32, 0.0f32, factor / alpha);
    for i in 1..=8 {
        let ci = i as f32;
        numer *= -x / ci;
        dbetas = dbetas * (beta - ci) + betas;
        betas *= beta - ci;
        series += numer / (alpha + ci) * (dbetas + factor * betas);
    }
    let result = -(1.0 - x).powf(1.0 - beta) * series;
    if result.is_nan() {
        0.0
    } else {
        result
    }
}

fn beta_grad_alpha_mid(x: f64, alpha: f64, beta: f64) -> f32 {
    let total = alpha + beta;
    let mean = alpha / total;
    let std = (alpha * beta / (total + 1.0)).sqrt() / total;
    if mean - 0.1 * std <= x && x <= mean + 0.1 * std {
        let poly = 47.0 * x * (beta * beta) * (beta * beta)
            + alpha * ((43.0 + 20.0 * (16.0 + 27.0 * beta) * x) * (beta * beta) * beta + alpha * (3.0 * (59.0 + 180.0 * beta - 90.0 * x) * (beta * beta) + alpha * ((453.0 + 1620.0 * beta * (1.0 - x) - 455.0 * x) * beta + alpha * (8.0 * (1.0 - x) * (135.0 * beta - 11.0)))));
        let prefactor_num = (1.0 + 12.0 * alpha) * (1.0 + 12.0 * beta) / (total * total);
        let prefactor_den = 12960.0 * alpha * alpha * alpha * beta * beta * (1.0 + 12.0 * total);
        return (prefactor_num / (1.0 - x) * poly / prefactor_den) as f32;
    }
    let prefactor = -x / (2.0 * alpha * beta / total).sqrt();
    let stirling = (1.0 + 1.0 / (12.0 * alpha) + 1.0 / (288.0 * alpha * alpha)) * (1.0 + 1.0 / (12.0 * beta) + 1.0 / (288.0 * beta * beta)) / (1.0 + 1.0 / (12.0 * total) + 1.0 / (288.0 * total * total));
    let term1_num = 2.0 * (alpha * alpha) * (x - 1.0) + alpha * beta * (x - 1.0) - x * (beta * beta);
    let axbx = alpha * (x - 1.0) + beta * x;
    let term1_den = (2.0 * alpha / beta).sqrt() * total.powf(1.5) * axbx * axbx;
    let term1 = term1_num / term1_den;
    let term2 = 0.5 * (alpha / (total * x)).ln();
    let term3_num = (8.0 * alpha * beta / total).sqrt();
    let term3_den = beta * x + alpha * (x - 1.0);
    let term3 = term3_num / term3_den;
    let term4_base = beta * (beta / (total * (1.0 - x))).ln() + alpha * (alpha / (total * x)).ln();
    let term4 = term4_base.powf(-1.5);
    let term1234 = term1 + term2 * (term3 + if x < mean { term4 } else { -term4 });
    (stirling * prefactor * term1234) as f32
}

/// torch's `dirichlet_grad_one<float, double>`.
pub fn dirichlet_grad(x: f32, alpha: f32, total: f32) -> f32 {
    let (x_, alpha_, total_) = (x as f64, alpha as f64, total as f64);
    let beta = total - alpha;
    let beta_ = total_ - alpha_;
    let boundary = total * x * (1.0 - x);
    if x <= 0.5 && boundary < 2.5 {
        return beta_grad_alpha_small(x, alpha, beta);
    }
    if x >= 0.5 && boundary < 0.75 {
        return -beta_grad_beta_small(1.0 - x, beta, alpha);
    }
    if alpha > 6.0 && beta > 6.0 {
        return beta_grad_alpha_mid(x_, alpha_, beta_);
    }
    const C: [[[[f64; 4]; 3]; 3]; 2] = [
        [
            [[1.003668233, -0.01061107488, -0.0657888334, 0.01201642863], [0.6336835991, -0.3557432599, 0.05486251648, -0.001465281033], [-0.03276231906, 0.004474107445, 0.002429354597, -0.0001557569013]],
            [[0.221950385, -0.3187676331, 0.01799915743, 0.01074823814], [-0.2951249643, 0.06219954479, 0.01535556598, 0.001550077057], [0.02155310298, 0.004170831599, 0.001292462449, 6.976601077e-05]],
            [[-0.05980841433, 0.008441916499, 0.01085618172, 0.002319392565], [0.02911413504, 0.01400243777, -0.002721828457, 0.000751041181], [0.005900514878, -0.001936558688, -9.495446725e-06, 5.385558597e-05]],
        ],
        [
            [[1.0, -0.02924021934, -0.04438342661, 0.007285809825], [0.6357567472, -0.3473456711, 0.05454656494, -0.002407477521], [-0.03301322327, 0.004845219414, 0.00231480583, -0.0002307248149]],
            [[0.5925320577, -0.1757678135, 0.01505928619, 0.000564515273], [0.1014815858, -0.06589186703, 0.01272886114, -0.0007316646956], [-0.007258481865, 0.001096195486, 0.0003934994223, -4.12701925e-05]],
            [[0.06469649321, -0.0236701437, 0.002902096474, -5.896963079e-05], [0.001925008108, -0.002869809258, 0.0008000589141, -6.063713228e-05], [-0.0003477407336, 6.959756487e-05, 1.097287507e-05, -1.650964693e-06]],
        ],
    ];
    let u = x_.ln();
    let a = alpha_.ln() - u;
    let b = total_.ln() - a;
    let pow_u = [1.0, u, u * u];
    let pow_a = [1.0, a, a * a];
    let (mut p, mut q) = (0.0f64, 0.0f64);
    for i in 0..3 {
        for j in 0..3 {
            let ua = pow_u[i] * pow_a[j];
            p += ua * (C[0][i][j][0] + b * (C[0][i][j][1] + b * (C[0][i][j][2] + b * C[0][i][j][3])));
            q += ua * (C[1][i][j][0] + b * (C[1][i][j][1] + b * (C[1][i][j][2] + b * C[1][i][j][3])));
        }
    }
    let approx = x_ * (digamma_one(total_) - digamma_one(alpha_)) / beta_;
    (p / q * approx) as f32
}

#[inline]
fn sigmoid(x: f32) -> f32 {
    1.0 / (1.0 + (-x).exp())
}

/// torch's `_clipped_sigmoid`.
#[inline]
fn clipped_sigmoid(x: f32) -> f32 {
    sigmoid(x).clamp(f32::MIN_POSITIVE, 1.0 - f32::EPSILON)
}

/// `nn.Softplus()` (beta 1, threshold 20) and its derivative.
#[inline]
fn softplus(x: f32) -> f32 {
    if x > 20.0 {
        x
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
fn softplus_grad(x: f32) -> f32 {
    if x > 20.0 {
        1.0
    } else {
        let z = x.exp();
        z / (z + 1.0)
    }
}

#[inline]
fn xlogy(x: f32, y: f32) -> f32 {
    if x == 0.0 && !y.is_nan() {
        0.0
    } else {
        x * y.ln()
    }
}

/// `Normal(loc, scale).log_prob(value)` as torch writes it, with `2 * var` and `log(scale)` given.
#[inline]
fn normal_lp(value: f32, loc: f32, two_var: f32, log_scale: f32) -> f32 {
    let d = value - loc;
    -(d * d) / two_var - log_scale - LOG_SQRT_2PI
}

/// `binary_cross_entropy_with_logits(x, t)`, negated: Bernoulli(logits=x).log_prob(t).
#[inline]
fn bernoulli_lp(x: f32, t: f32) -> f32 {
    let max_val = (-x).max(0.0);
    let loss = (1.0 - t) * x + max_val + ((-max_val).exp() + (-x - max_val).exp()).ln();
    -loss
}

/// torch's backward of `Normal(loc, scale).log_prob(value)` for an upstream gradient `g`, given
/// `t = value - loc` and `2 * var` as the forward computed them: returns (d t, d scale). d value = d t,
/// d loc = -d t.
#[inline]
fn normal_back(g: f32, t: f32, two_var: f32, scale: f32, want_scale: bool) -> (f32, f32) {
    let neg = -(t * t);
    let dneg = g / two_var;
    let dsq = -dneg;
    let dt = dsq * (2.0 * t);
    if !want_scale {
        return (dt, 0.0);
    }
    let dtwovar = (-g * neg) / (two_var * two_var);
    let dvar = dtwovar * 2.0;
    let mut ds = (-g) / scale;
    ds += dvar * (2.0 * scale);
    (dt, ds)
}

/// torch's backward of `Gamma(conc, rate).log_prob(value)` (rate constant): (d value, d conc).
#[inline]
fn gamma_back(g: f32, v: f32, conc: f32, rate: f32, want_conc: bool) -> (f32, f32) {
    let mut dv = -g * rate;
    dv += (g * (conc - 1.0)) / v;
    if !want_conc {
        return (dv, 0.0);
    }
    let mut dc = -g * digammaf(conc);
    dc += g * v.ln();
    dc += g * rate.ln();
    (dv, dc)
}

/// As `gamma_back`, with the rate's gradient from the density (the draw's part is added by the caller).
#[inline]
fn gamma_back_rate(g: f32, v: f32, conc: f32, rate: f32) -> (f32, f32, f32) {
    let (dv, dc) = gamma_back(g, v, conc, rate, true);
    let mut dr = -g * v;
    dr += (g * conc) / rate;
    (dv, dc, dr)
}

/// torch's backward of `Beta(a, b).log_prob(value)` (through `Dirichlet([a, b])` at `[v, 1 - v]`):
/// (d value, d a, d b).
#[inline]
fn beta_back(g: f32, v: f32, a: f32, bb: f32, want_conc: bool) -> (f32, f32, f32) {
    let h1 = 1.0 - v;
    let dl0 = g * (a - 1.0);
    let dl1 = g * (bb - 1.0);
    let mut dv = dl0 / v;
    dv += -(dl1 / h1);
    if !want_conc {
        return (dv, 0.0, 0.0);
    }
    let pt = digammaf(a + bb);
    let mut da = -g * digammaf(a);
    da += g * pt;
    da += g * v.ln();
    let mut db = -g * digammaf(bb);
    db += g * pt;
    db += g * h1.ln();
    (dv, da, db)
}

/// Sum in float64 (CellBender's reductions are float32 but these sums enter only as totals).
fn sum64(v: &[f32]) -> f64 {
    v.iter().map(|&x| x as f64).sum()
}

// ---- small dense helpers -------------------------------------------------------------------------
/// Y [b x out] = X [b x in] W^T + bias.
fn linear(x: &[f32], w: &[f32], bias: &[f32], b: usize, nin: usize, nout: usize) -> Vec<f32> {
    let mut y = par::zeros(b * nout);
    for r in 0..b {
        y[r * nout..(r + 1) * nout].copy_from_slice(bias);
    }
    gemm(false, true, b, nout, nin, 1.0, x, w, 1.0, &mut y);
    y
}

/// Backward of `linear`: adds dW (out x in) and db, returns dX (if wanted).
fn linear_back(dy: &[f32], x: &[f32], w: &[f32], b: usize, nin: usize, nout: usize, dw: &mut [f32], db: &mut [f32], want_dx: bool) -> Option<Vec<f32>> {
    gemm(true, false, nout, nin, b, 1.0, dy, x, 1.0, dw);
    let chunks = par::col_chunks(nout, 1024);
    let sdb = Shared::new(db);
    par::for_each(chunks.len(), |c| {
        let (a, e) = chunks[c];
        let d = unsafe { sdb.slice(a, e - a) };
        for r in 0..b {
            for j in a..e {
                d[j - a] += dy[r * nout + j];
            }
        }
    });
    if want_dx {
        let mut dx = par::zeros(b * nin);
        gemm(false, false, b, nin, nout, 1.0, dy, w, 0.0, &mut dx);
        Some(dx)
    } else {
        None
    }
}

/// BatchNorm1d in training mode over the rows of x [b x c]: returns (y, xhat, invstd, mean,
/// unbiased variance).
struct Bn {
    xhat: Vec<f32>,
    invstd: Vec<f32>,
    mean: Vec<f32>,
    var_unbiased: Vec<f32>,
}

fn batchnorm(x: &[f32], w: &[f32], bias: &[f32], b: usize, c: usize, eps: f64) -> (Vec<f32>, Bn) {
    let mut mean = vec![0.0f32; c];
    let mut invstd = vec![0.0f32; c];
    let mut var_unbiased = vec![0.0f32; c];
    let mut y = par::zeros(b * c);
    let mut xhat = par::zeros(b * c);
    let chunks = par::col_chunks(c, 256);
    let (sm, si, sv, sy, sx) = (Shared::new(&mut mean), Shared::new(&mut invstd), Shared::new(&mut var_unbiased), Shared::new(&mut y), Shared::new(&mut xhat));
    par::for_each(chunks.len(), |ch| {
        let (a, e) = chunks[ch];
        for j in a..e {
            let mut s = 0.0f64;
            for r in 0..b {
                s += x[r * c + j] as f64;
            }
            let m = s / b as f64;
            let mut vs = 0.0f64;
            for r in 0..b {
                let d = x[r * c + j] as f64 - m;
                vs += d * d;
            }
            let (mf, is) = (m as f32, (1.0 / (vs / b as f64 + eps).sqrt()) as f32);
            unsafe {
                *sm.ptr().add(j) = mf;
                *si.ptr().add(j) = is;
                *sv.ptr().add(j) = (vs / (b as f64 - 1.0)) as f32;
                for r in 0..b {
                    let h = (x[r * c + j] - mf) * is;
                    *sx.ptr().add(r * c + j) = h;
                    *sy.ptr().add(r * c + j) = h * w[j] + bias[j];
                }
            }
        }
    });
    (y, Bn { xhat, invstd, mean, var_unbiased })
}

/// BatchNorm1d in eval mode: the running statistics.
#[allow(clippy::too_many_arguments)]
fn batchnorm_eval(x: &[f32], w: &[f32], bias: &[f32], rm: &[f32], rv: &[f32], b: usize, c: usize, eps: f64) -> (Vec<f32>, Bn) {
    let invstd: Vec<f32> = rv.iter().map(|&v| (1.0 / (v as f64 + eps).sqrt()) as f32).collect();
    let mut y = par::zeros(b * c);
    let mut xhat = par::zeros(b * c);
    let (sy, sx) = (Shared::new(&mut y), Shared::new(&mut xhat));
    par::for_each(b, |r| {
        for j in 0..c {
            let h = (x[r * c + j] - rm[j]) * invstd[j];
            unsafe {
                *sx.ptr().add(r * c + j) = h;
                *sy.ptr().add(r * c + j) = h * w[j] + bias[j];
            }
        }
    });
    (y, Bn { xhat, invstd, mean: rm.to_vec(), var_unbiased: rv.to_vec() })
}

/// Backward of `batchnorm`: adds dw, db; returns dx.
fn batchnorm_back(dy: &[f32], bn: &Bn, w: &[f32], b: usize, c: usize, dw: &mut [f32], db: &mut [f32]) -> Vec<f32> {
    let mut dx = par::zeros(b * c);
    let chunks = par::col_chunks(c, 256);
    let (sdw, sdb, sdx) = (Shared::new(dw), Shared::new(db), Shared::new(&mut dx));
    par::for_each(chunks.len(), |ch| {
        let (a, e) = chunks[ch];
        for j in a..e {
            let mut sdy = 0.0f64;
            let mut sdyx = 0.0f64;
            for r in 0..b {
                sdy += dy[r * c + j] as f64;
                sdyx += (dy[r * c + j] * bn.xhat[r * c + j]) as f64;
            }
            let k = w[j] * bn.invstd[j];
            let mdy = (sdy / b as f64) as f32;
            let mdyx = (sdyx / b as f64) as f32;
            unsafe {
                *sdw.ptr().add(j) += sdyx as f32;
                *sdb.ptr().add(j) += sdy as f32;
                for r in 0..b {
                    *sdx.ptr().add(r * c + j) = k * (dy[r * c + j] - mdy - bn.xhat[r * c + j] * mdyx);
                }
            }
        }
    });
    dx
}

// ---- the constrained globals ---------------------------------------------------------------------
/// `SoftmaxTransform` (pyro's `transform_to(constraints.simplex)`): unconstrained [n] -> simplex [n].
fn softmax_transform(u: &[f32]) -> Vec<f32> {
    let m = u.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
    let e: Vec<f32> = u.iter().map(|&v| (v - m).exp()).collect();
    let s: f32 = e.iter().sum();
    e.iter().map(|&v| v / s).collect()
}

/// Backward of `softmax_transform`.
fn softmax_transform_back(dy: &[f32], y: &[f32]) -> Vec<f32> {
    let dot: f64 = dy.iter().zip(y).map(|(a, b)| (a * b) as f64).sum();
    let dot = dot as f32;
    dy.iter().zip(y).map(|(&d, &v)| v * (d - dot)).collect()
}

/// The unconstrained `chi_ambient` for a simplex value (`SoftmaxTransform._inverse`: the log), as
/// pyro's param store sets it at the first step.
pub fn simplex_inverse(y: &[f32]) -> Vec<f32> {
    y.iter().map(|&v| v.ln()).collect()
}

/// The parameters and buffers of the model at one point.
#[derive(Clone)]
pub struct State {
    pub g: usize,
    pub params: Vec<Vec<f32>>,
    pub dec: DecoderBuffers,
    pub enc: EncoderBuffers,
    pub offset: Option<Offset>,
}

/// How a minibatch is evaluated.
#[derive(Clone, Copy, Debug)]
pub struct Mode {
    /// The decoder's BatchNorm in training mode (batch statistics; `model.train()`), or in eval mode
    /// (running statistics; the test passes, after `model.eval()`). The encoders are always in
    /// training mode here: CellBender keeps them in a dict, which `.train()` and `.eval()` do not
    /// reach (only `Posterior` sets them to eval mode: `cell_logits`).
    pub decoder_train: bool,
    /// Compute the gradients (`loss_and_grads`), or the loss only (`evaluate_loss`).
    pub grads: bool,
}

pub const TRAIN: Mode = Mode { decoder_train: true, grads: true };
pub const TEST: Mode = Mode { decoder_train: false, grads: false };

/// Draws epsilon's standard gammas once the guide has computed their concentrations.
pub type EpsilonDraw<'a> = &'a dyn Fn(&[f32]) -> Vec<f32>;

/// One minibatch: x [b x g] (dense counts, float32), its draws, the constants.
pub fn evaluate(st: &State, k: &Consts, x: &[f32], b: usize, nz: &Noise) -> Evaluation {
    evaluate_mode(st, k, x, b, nz, TRAIN, None)
}

/// `evaluate` in a given mode; epsilon's gammas from `eps_draw` when `nz.g_epsilon` is empty.
pub fn evaluate_mode(st: &State, k: &Consts, x: &[f32], b: usize, nz: &Noise, mode: Mode, eps_draw: Option<EpsilonDraw>) -> Evaluation {
    let g = st.g;
    let p = &st.params;
    let gx = g + NX;
    let mut gr: Vec<Vec<f32>> = p.iter().map(|t| par::zeros(t.len())).collect();
    let mut sites: Sites = Vec::new();
    let pb = b as f32;
    let _ = pb;

    // ---- the guide's globals
    let dcs = p[D_CELL_SCALE][0].exp();
    let del = p[D_EMPTY_LOC][0].exp();
    let des = p[D_EMPTY_SCALE][0].exp();
    let phl = p[PHI_LOC][0].exp();
    let phs = p[PHI_SCALE][0].exp();
    let sra = clipped_sigmoid(p[RHO_ALPHA][0]);
    let srb = clipped_sigmoid(p[RHO_BETA][0]);
    let ra = RHO_MIN + RHO_RANGE * sra;
    let rb = RHO_MIN + RHO_RANGE * srb;
    let chi_amb = softmax_transform(&p[CHI_AMBIENT]);

    // phi
    let phs2 = phs * phs;
    let conc_q = (phl * phl) / phs2;
    let rate_q = phl / phs2;
    let phi = (nz.g_phi / rate_q).max(f32::MIN_POSITIVE);
    let lq_phi = xlogy(conc_q, rate_q) + xlogy(conc_q - 1.0, phi) - rate_q * phi - lgammaf(conc_q);
    let lp_phi = xlogy(PHI_CONC_PRIOR, PHI_RATE_PRIOR) + xlogy(PHI_CONC_PRIOR - 1.0, phi) - PHI_RATE_PRIOR * phi - lgammaf(PHI_CONC_PRIOR);

    // rho
    let rho: Vec<f32> = (0..b).map(|i| nz.dirichlet[2 * i]).collect();
    let lg_q_rho = lgammaf(ra + rb) - (lgammaf(ra) + lgammaf(rb));
    let lg_p_rho = lgammaf(RHO_ALPHA_PRIOR + RHO_BETA_PRIOR) - (lgammaf(RHO_ALPHA_PRIOR) + lgammaf(RHO_BETA_PRIOR));
    let mut lq_rho = vec![0.0f32; b];
    let mut lp_rho = vec![0.0f32; b];
    for i in 0..b {
        let (l0, l1) = (rho[i].ln(), (1.0 - rho[i]).ln());
        lq_rho[i] = (l0 * (ra - 1.0) + l1 * (rb - 1.0)) + lg_q_rho;
        lp_rho[i] = (l0 * (RHO_ALPHA_PRIOR - 1.0) + l1 * (RHO_BETA_PRIOR - 1.0)) + lg_p_rho;
    }

    // d_empty
    let two_var_q_de = 2.0 * (des * des);
    let ls_q_de = des.ln();
    let two_var_p_de = 2.0 * (k.d_empty_scale_prior * k.d_empty_scale_prior);
    let ls_p_de = k.d_empty_scale_prior.ln();
    let mut de = vec![0.0f32; b];
    let mut lq_de = vec![0.0f32; b];
    let mut lp_de = vec![0.0f32; b];
    for i in 0..b {
        de[i] = (del + nz.n_d_empty[i] * des).exp();
        let lx = de[i].ln();
        lq_de[i] = -lx + normal_lp(lx, del, two_var_q_de, ls_q_de);
        lp_de[i] = -lx + normal_lp(lx, k.d_empty_loc_prior, two_var_p_de, ls_p_de);
    }

    // ---- the encoders
    let counts: Vec<f32> = (0..b).map(|r| x[r * g..(r + 1) * g].iter().sum::<f32>()).collect();
    let _t = std::time::Instant::now();
    let ez = encode_z(p, x, &counts, b, g);
    let eo = encode_other(p, x, &counts, &ez.loc, &chi_amb, del, k, nz, b, g, st.offset, None);
    par::prof::add("enc_fwd", _t);
    let enc_bn: Vec<(Vec<f32>, Vec<f32>)> = [&eo.bn0, &eo.bn1, &eo.bn2, &eo.e_bn1, &eo.e_bn4].iter().map(|bn| (bn.mean.clone(), bn.var_unbiased.clone())).collect();

    // p_logit_reg
    let mut v_plr = vec![0.0f32; b];
    let mut lq_plr = vec![0.0f32; b];
    let mut lp_plr = vec![0.0f32; b];
    let two_var_plr = 2.0 * (P_LOGIT_SCALE * P_LOGIT_SCALE);
    let ls_plr = P_LOGIT_SCALE.ln();
    for i in 0..b {
        v_plr[i] = eo.p_y[i] + nz.n_p_logit[i] * P_LOGIT_SCALE;
        lq_plr[i] = normal_lp(v_plr[i], eo.p_y[i], two_var_plr, ls_plr);
        lp_plr[i] = normal_lp(v_plr[i], k.p_logit_prior, two_var_plr, ls_plr);
    }
    // y: log q(y) [2 x b]
    let mut lqy = [vec![0.0f32; b], vec![0.0f32; b]];
    for i in 0..b {
        lqy[0][i] = bernoulli_lp(eo.p_y[i], 0.0);
        lqy[1][i] = bernoulli_lp(eo.p_y[i], 1.0);
    }
    let prob: Vec<f32> = eo.p_y.iter().map(|&v| sigmoid(v)).collect();
    // z
    let mut z = vec![0.0f32; b * ZD];
    let mut lq_z = vec![0.0f32; b];
    let mut lp_z = vec![0.0f32; b];
    for i in 0..b {
        let (mut sq, mut sp) = (0.0f32, 0.0f32);
        for j in 0..ZD {
            let t = i * ZD + j;
            let s = ez.scale[t];
            z[t] = ez.loc[t] + nz.n_z[t] * s;
            sq += normal_lp(z[t], ez.loc[t], 2.0 * (s * s), s.ln());
            sp += normal_lp(z[t], 0.0, 2.0, 0.0);
        }
        lq_z[i] = sq;
        lp_z[i] = sp;
    }
    // d_cell
    let two_var_q_dc = 2.0 * (dcs * dcs);
    let ls_q_dc = dcs.ln();
    let two_var_p_dc = (2.0 * (k.d_cell_scale_prior * k.d_cell_scale_prior)) as f32;
    let ls_p_dc = k.d_cell_scale_prior.ln() as f32;
    let mut loc_g = vec![0.0f32; b];
    let mut dcell = vec![0.0f32; b];
    let mut lq_dc = vec![0.0f32; b];
    let mut lp_dc = vec![0.0f32; b];
    for i in 0..b {
        loc_g[i] = prob[i] * eo.d_loc[i] + (1.0 - prob[i]) * k.d_cell_loc_prior;
        dcell[i] = (loc_g[i] + nz.n_d_cell[i] * dcs).exp();
        let lx = dcell[i].ln();
        lq_dc[i] = -lx + normal_lp(lx, loc_g[i], two_var_q_dc, ls_q_dc);
        lp_dc[i] = -lx + normal_lp(lx, k.d_cell_loc_prior, two_var_p_dc, ls_p_dc);
    }
    // epsilon
    let mut conc_e = vec![0.0f32; b];
    let mut eps = vec![0.0f32; b];
    let mut lq_eps = vec![0.0f32; b];
    let mut lp_eps = vec![0.0f32; b];
    for i in 0..b {
        let eg = prob[i] * eo.epsilon[i] + (1.0 - prob[i]) * 1.0;
        conc_e[i] = eg * EPSILON_PRIOR;
    }
    let g_epsilon: Vec<f32> = if nz.g_epsilon.is_empty() { (eps_draw.expect("epsilon's draws"))(&conc_e) } else { nz.g_epsilon.clone() };
    for i in 0..b {
        eps[i] = (g_epsilon[i] / EPSILON_PRIOR).max(f32::MIN_POSITIVE);
        lq_eps[i] = xlogy(conc_e[i], EPSILON_PRIOR) + xlogy(conc_e[i] - 1.0, eps[i]) - EPSILON_PRIOR * eps[i] - lgammaf(conc_e[i]);
        lp_eps[i] = xlogy(EPSILON_PRIOR, EPSILON_PRIOR) + xlogy(EPSILON_PRIOR - 1.0, eps[i]) - EPSILON_PRIOR * eps[i] - lgammaf(EPSILON_PRIOR);
    }

    // ---- the model
    // p_logit prior per droplet (get_p_logit_prior)
    let thr = (k.empty_umi_threshold.ln() + k.d_cell_loc_prior) / 2.0;
    let mut lpy = [vec![0.0f32; b], vec![0.0f32; b]];
    for i in 0..b {
        let lc = counts[i].ln();
        let mut pl = k.p_logit_prior;
        if lc <= thr {
            pl = -100.0;
        }
        if lc >= k.d_cell_loc_prior {
            pl = REG_LOGIT_MEAN;
        }
        lpy[0][i] = bernoulli_lp(pl, 0.0);
        lpy[1][i] = bernoulli_lp(pl, 1.0);
    }
    // the decoder
    let _t = std::time::Instant::now();
    let dec = decode(p, &st.dec, &z, b, g, mode.decoder_train);
    par::prof::add("dec_fwd", _t);
    // the likelihood and the empties' Poisson term, per droplet: [2 x b] sums and gradients
    let alpha = 1.0 / phi + NBPC_EPS;
    let _t = std::time::Instant::now();
    let lk = likelihood(x, &dec.chi, &chi_amb, &k.chi_bar, &rho, &eps, &dcell, &de, alpha, b, g);
    par::prof::add("lik_fwd", _t);
    // soft supervision of the cell logit (on detached p_y)
    let cc = k.counts_crossover as f32;
    let mut soft_e = vec![0.0f32; b];
    let mut soft_c = vec![0.0f32; b];
    for i in 0..b {
        let pe = counts[i] < cc;
        if pe {
            soft_e[i] = normal_lp(eo.p_y[i], -REG_LOGIT_MEAN, 2.0, 0.0) * REG_SCALE_SOFT;
        } else {
            soft_c[i] = normal_lp(eo.p_y[i], REG_LOGIT_MEAN, 2.0, 0.0) * REG_SCALE_SOFT;
        }
    }
    // the medians' regularisers (global)
    let surely_cell = counts.iter().filter(|&&c| c >= k.d_cell_loc_prior.exp()).count();
    let cell_idx: Vec<usize> = (0..b).filter(|&i| counts[i] >= cc).collect();
    let empty_idx: Vec<usize> = (0..b).filter(|&i| counts[i] < cc).collect();
    let median_of = |idx: &[usize]| -> Option<usize> {
        if idx.is_empty() {
            return None;
        }
        let mut v: Vec<(f32, usize)> = idx.iter().map(|&i| (eps[i], i)).collect();
        v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
        Some(v[(v.len() - 1) / 2].1)
    };
    let two_var_med = 2.0 * (0.01f32 * 0.01f32);
    let ls_med = 0.01f32.ln();
    let med_cell = if surely_cell >= 2 { median_of(&cell_idx) } else { None };
    let med_empty = median_of(&empty_idx);
    let lp_med_cell = med_cell.map(|i| normal_lp(1.0, eps[i], two_var_med, ls_med));
    let lp_med_empty = med_empty.map(|i| normal_lp(1.0, eps[i], two_var_med, ls_med));

    // ---- Dice weights
    let mut q = [vec![0.0f32; b], vec![0.0f32; b]];
    let mut pm = vec![0.0f32; b];
    let mut wm = [vec![0.0f32; b], vec![0.0f32; b]];
    for i in 0..b {
        q[0][i] = lqy[0][i].exp();
        q[1][i] = lqy[1][i].exp();
        let m = lqy[0][i].max(lqy[1][i]);
        let (a0, a1) = ((lqy[0][i] - m).exp(), (lqy[1][i] - m).exp());
        let s = a0 + a1;
        pm[i] = (s.ln() + m).exp();
        wm[0][i] = a0 / s;
        wm[1][i] = a1 / s;
    }
    // per-droplet cost sums
    let mut dsum = vec![0.0f32; b]; // terms without y
    let mut csum = [vec![0.0f32; b], vec![0.0f32; b]]; // terms with y
    for i in 0..b {
        dsum[i] = lp_dc[i] + lp_rho[i] + lp_eps[i] + lp_de[i] + lp_z[i] + lp_plr[i] - lq_rho[i] - lq_de[i] - lq_plr[i] - lq_dc[i] - lq_eps[i];
        for e in 0..2 {
            let zc = if e == 1 { -lq_z[i] } else { 0.0 };
            let oe = if e == 0 { lk.obs_empty[i] * REG_SCALE_AMBIENT } else { 0.0 };
            // soft supervision terms are the same for both values of y
            csum[e][i] = lpy[e][i] + lk.obs[e][i] + oe + soft_e[i] + soft_c[i] - lqy[e][i] + zc;
        }
    }
    // the ELBO (pyro's order: the global ordinal, then the plate's terms)
    let mut elbo = 0.0f64;
    elbo += lp_phi as f64 + lp_med_cell.unwrap_or(0.0) as f64 + lp_med_empty.unwrap_or(0.0) as f64 - lq_phi as f64;
    for i in 0..b {
        elbo += (pm[i] * dsum[i]) as f64;
        elbo += (q[0][i] * csum[0][i]) as f64 + (q[1][i] * csum[1][i]) as f64;
    }
    let loss = -(elbo as f32);
    // per-site sums for the comparison with CellBender's traces
    let site = |s: &mut Sites, n: &str, v: f64| s.push((n.to_string(), v));
    site(&mut sites, "model:phi", lp_phi as f64);
    site(&mut sites, "model:z", sum64(&lp_z));
    site(&mut sites, "model:d_cell", sum64(&lp_dc));
    site(&mut sites, "model:rho", sum64(&lp_rho));
    site(&mut sites, "model:epsilon", sum64(&lp_eps));
    site(&mut sites, "model:d_empty", sum64(&lp_de));
    site(&mut sites, "model:y", sum64(&lpy[0]) + sum64(&lpy[1]));
    site(&mut sites, "model:obs", sum64(&lk.obs[0]) + sum64(&lk.obs[1]));
    site(&mut sites, "model:p_logit_reg", sum64(&lp_plr));
    site(&mut sites, "model:obs_empty", sum64(&lk.obs_empty) * REG_SCALE_AMBIENT as f64);
    site(&mut sites, "model:obs_probably_empty_y", 2.0 * sum64(&soft_e));
    site(&mut sites, "model:obs_probably_cell_y", 2.0 * sum64(&soft_c));
    site(&mut sites, "model:epsilon_mean", lp_med_cell.unwrap_or(0.0) as f64);
    site(&mut sites, "model:epsilon_empty_mean", lp_med_empty.unwrap_or(0.0) as f64);
    site(&mut sites, "guide:phi", lq_phi as f64);
    site(&mut sites, "guide:rho", sum64(&lq_rho));
    site(&mut sites, "guide:d_empty", sum64(&lq_de));
    site(&mut sites, "guide:p_logit_reg", sum64(&lq_plr));
    site(&mut sites, "guide:y", sum64(&lqy[0]) + sum64(&lqy[1]));
    site(&mut sites, "guide:z", sum64(&lq_z));
    site(&mut sites, "guide:d_cell", sum64(&lq_dc));
    site(&mut sites, "guide:epsilon", sum64(&lq_eps));
    if !mode.grads {
        return Evaluation { loss, grads: Vec::new(), sites, dec_bn_mean: Vec::new(), dec_bn_var_unbiased: Vec::new(), enc_bn, offset: eo.offset };
    }

    // ================= backward: d ELBO, negated at the end =================
    // gradients of the intermediate values
    let mut g_py = vec![0.0f32; b];
    let mut g_zloc = vec![0.0f32; b * ZD];
    let mut g_zscale = vec![0.0f32; b * ZD];

    // The gradients below follow torch's autograd: each density's backward operation by operation,
    // and the contributions to a tensor used several times added in the engine's order (the latest
    // operation first: the guide's log-densities, then the model's, then the model's forward pass).
    // Upstream gradients: a site's cost is weighted by the Dice probability (pm or q) and enters the
    // ELBO with + for the model and - for the guide.

    // the Dice weights: d/d log q(y)
    for i in 0..b {
        let s_i = sigmoid(eo.p_y[i]);
        for e in 0..2 {
            let gl = q[e][i] * (csum[e][i] - 1.0) + dsum[i] * pm[i] * wm[e][i];
            let t = e as f32;
            g_py[i] += gl * (t - s_i);
        }
    }
    // the likelihood and the empties' term (weights q_e, q_0 * 0.01): contributions kept apart
    let mut g_chi = par::zeros(b * g);
    let mut g_chiamb = vec![0.0f32; g];
    let mut g_alpha = 0.0f32;
    let mut lk_rho = vec![0.0f32; b];
    let mut lk_eps = vec![0.0f32; b];
    let mut lk_dcell = vec![0.0f32; b];
    let mut lk_de = vec![0.0f32; b];
    let _t = std::time::Instant::now();
    lk.backward(x, &dec.chi, &chi_amb, &k.chi_bar, &rho, &eps, &dcell, &de, alpha, &q, b, g, &mut g_chi, &mut g_chiamb, &mut lk_rho, &mut lk_eps, &mut lk_dcell, &mut lk_de, &mut g_alpha);
    par::prof::add("lik_back", _t);
    // the decoder (its input z)
    let _t = std::time::Instant::now();
    let g_zdec = decode_back(p, &mut gr, &dec, &z, &g_chi, b, g);
    par::prof::add("dec_back", _t);

    let mut g_dloc = vec![0.0f32; b];
    let mut g_encps = vec![0.0f32; b];
    let mut s_del = 0.0f64;
    let mut s_des = 0.0f64;
    let mut s_dcs = 0.0f64;
    let mut s_ra = 0.0f64;
    let mut s_rb = 0.0f64;
    for i in 0..b {
        let w = pm[i];
        // ---- p_logit_reg: v = p_y + 2 n; guide's density (cost -lq), model's (lp)
        {
            let dd_g = normal_back(-w, v_plr[i] - eo.p_y[i], two_var_plr, P_LOGIT_SCALE, false).0;
            let dd_m = normal_back(w, v_plr[i] - k.p_logit_prior, two_var_plr, P_LOGIT_SCALE, false).0;
            let mut dv = dd_g;
            dv += dd_m;
            let mut gp = -dd_g;
            gp += dv;
            g_py[i] += gp;
        }
        // ---- d_cell: guide LogNormal(loc_g, dcs), model LogNormal(prior, d_std), the likelihood
        {
            let v = dcell[i];
            let lx = v.ln();
            let (dt_q, ds_q) = normal_back(-w, lx - loc_g[i], two_var_q_dc, dcs, true);
            let mut dx = dt_q;
            dx += w; // the guide's -x term, cost -lq: -(-w)
            let mut dv = dx / v;
            let (dt_p, _) = normal_back(w, lx - k.d_cell_loc_prior, two_var_p_dc, 0.0, false);
            let mut dxp = dt_p;
            dxp += -w;
            dv += dxp / v;
            dv += lk_dcell[i];
            // d_cell = exp(loc_g + n * dcs)
            let dbase = dv * v;
            let mut dl = -dt_q;
            dl += dbase;
            let mut dsc = ds_q;
            dsc += dbase * nz.n_d_cell[i];
            s_dcs += dsc as f64;
            g_dloc[i] = dl * prob[i];
        }
        // ---- d_empty
        {
            let v = de[i];
            let lx = v.ln();
            let (dt_q, ds_q) = normal_back(-w, lx - del, two_var_q_de, des, true);
            let mut dx = dt_q;
            dx += w;
            let mut dv = dx / v;
            let (dt_p, _) = normal_back(w, lx - k.d_empty_loc_prior, two_var_p_de, 0.0, false);
            let mut dxp = dt_p;
            dxp += -w;
            dv += dxp / v;
            dv += lk_de[i];
            let dbase = dv * v;
            let mut dl = -dt_q;
            dl += dbase;
            let mut dsc = ds_q;
            dsc += dbase * nz.n_d_empty[i];
            s_del += dl as f64;
            s_des += dsc as f64;
        }
        // ---- rho: guide Beta(ra, rb), model Beta(1.5, 50), the likelihood
        {
            let r = rho[i];
            let (dv_q, dca, dcb) = beta_back(-w, r, ra, rb, true);
            let (dv_p, _, _) = beta_back(w, r, RHO_ALPHA_PRIOR, RHO_BETA_PRIOR, false);
            let mut dv = dv_q;
            dv += dv_p;
            dv += lk_rho[i];
            // rho = Dirichlet([ra, rb]).rsample()[0]
            let x0 = nz.dirichlet[2 * i];
            let x1 = nz.dirichlet[2 * i + 1];
            let total = ra + rb;
            let dot = x0 * dv + x1 * 0.0;
            let r0 = dirichlet_grad(x0, ra, total) * (dv - dot);
            let r1 = dirichlet_grad(x1, rb, total) * (0.0 - dot);
            let mut ca = dca;
            ca += r0;
            let mut cb = dcb;
            cb += r1;
            s_ra += ca as f64;
            s_rb += cb as f64;
        }
        // ---- epsilon: guide Gamma(conc, 50), model Gamma(50, 50), the medians, the likelihood
        {
            let v = eps[i];
            let (dv_q, dc_q) = gamma_back(-w, v, conc_e[i], EPSILON_PRIOR, true);
            let (dv_p, _) = gamma_back(w, v, EPSILON_PRIOR, EPSILON_PRIOR, false);
            let mut dv = dv_q;
            dv += dv_p;
            if med_empty == Some(i) {
                dv += normal_back(1.0, 1.0 - eps[i], two_var_med, 0.01, false).0 * -1.0;
            }
            if med_cell == Some(i) {
                dv += normal_back(1.0, 1.0 - eps[i], two_var_med, 0.01, false).0 * -1.0;
            }
            dv += lk_eps[i];
            // epsilon = x / 50, x ~ Gamma(conc): conc's gradient from the density, then the draw
            let mut dc = dc_q;
            dc += (dv / EPSILON_PRIOR) * standard_gamma_grad(conc_e[i], g_epsilon[i]);
            g_encps[i] = (dc * EPSILON_PRIOR) * prob[i];
        }
        // ---- z: the guide's density (y = 1 only, weight q1), the model's, the decoder
        for j in 0..ZD {
            let t = i * ZD + j;
            let sc = ez.scale[t];
            let (dt_q, ds_q) = normal_back(-q[1][i], z[t] - ez.loc[t], 2.0 * (sc * sc), sc, true);
            let (dt_p, _) = normal_back(w, z[t], 2.0, 1.0, false);
            let mut dz = dt_q;
            dz += dt_p;
            dz += g_zdec[t];
            let mut dl = -dt_q;
            dl += dz;
            let mut dsc = ds_q;
            dsc += dz * nz.n_z[t];
            g_zloc[t] = dl;
            g_zscale[t] = dsc;
        }
    }
    // ---- phi: guide Gamma(conc_q, rate_q), model Gamma(1, 5), alpha = 1 / phi
    let (g_phl, g_phs) = {
        let (dv_q, dc_q, dr_q) = gamma_back_rate(-1.0, phi, conc_q, rate_q);
        let (dv_p, _) = gamma_back(1.0, phi, PHI_CONC_PRIOR, PHI_RATE_PRIOR, false);
        let mut dv = dv_q;
        dv += dv_p;
        let rcp = 1.0 / phi;
        dv += -g_alpha * (rcp * rcp);
        // phi = x / rate_q
        let mut dc = dc_q;
        dc += (dv / rate_q) * standard_gamma_grad(conc_q, nz.g_phi);
        let mut dr = dr_q;
        dr += (-dv * nz.g_phi) / (rate_q * rate_q);
        // conc_q = phl^2 / phs^2 (A / B), rate_q = phl / phs^2 (B2)
        let a_ = phl * phl;
        let da = dc / phs2;
        let db = (-dc * a_) / (phs2 * phs2);
        let db2 = (-dr * phl) / (phs2 * phs2);
        let mut gphl = dr / phs2;
        gphl += da * (2.0 * phl);
        let mut gphs = db2 * (2.0 * phs);
        gphs += db * (2.0 * phs);
        (gphl, gphs)
    };
    let (g_dcs, g_del, g_des, g_ra, g_rb) = (s_dcs as f32, s_del as f32, s_des as f32, s_ra as f32, s_rb as f32);

    // ---- the encoders
    let _t = std::time::Instant::now();
    encode_other_back(p, &mut gr, &eo, &g_py, &g_dloc, &g_encps, nz, b, g, gx);
    encode_z_back(p, &mut gr, &ez, x, &g_zloc, &g_zscale, b, g);

    par::prof::add("enc_back", _t);
    // ---- the globals' unconstrained gradients
    gr[D_CELL_SCALE][0] += g_dcs * dcs;
    gr[D_EMPTY_LOC][0] += g_del * del;
    gr[D_EMPTY_SCALE][0] += g_des * des;
    gr[PHI_LOC][0] += g_phl * phl;
    gr[PHI_SCALE][0] += g_phs * phs;
    // the interval transform: affine (x 999.999), then the sigmoid's backward ((g (1 - y)) y)
    gr[RHO_ALPHA][0] += ((g_ra * RHO_RANGE) * (1.0 - sra)) * sra;
    gr[RHO_BETA][0] += ((g_rb * RHO_RANGE) * (1.0 - srb)) * srb;
    let gu_chi = softmax_transform_back(&g_chiamb, &chi_amb);
    for (a, v) in gr[CHI_AMBIENT].iter_mut().zip(gu_chi) {
        *a += v;
    }
    // loss = -ELBO
    for t in gr.iter_mut() {
        for v in t.iter_mut() {
            *v = -*v;
        }
    }
    Evaluation { loss, grads: gr, sites, dec_bn_mean: dec.bn.mean.clone(), dec_bn_var_unbiased: dec.bn.var_unbiased.clone(), enc_bn, offset: eo.offset }
}

// ---- EncodeZ ---------------------------------------------------------------------------------------
struct Ez {
    xn: Vec<f32>,
    a: Vec<f32>,
    h: Vec<f32>,
    loc: Vec<f32>,
    scale: Vec<f32>,
}

fn encode_z(p: &[Vec<f32>], x: &[f32], counts: &[f32], b: usize, g: usize) -> Ez {
    let mut xn = par::zeros(b * g);
    par::rows_mut(&mut xn, g, |r, row| {
        let d = counts[r] + 1e-5;
        for j in 0..g {
            row[j] = x[r * g + j] / d;
        }
    });
    let a = linear(&xn, &p[Z0_W], &p[Z0_B], b, g, H);
    let h: Vec<f32> = a.iter().map(|&v| softplus(v)).collect();
    let loc = linear(&h, &p[ZLOC_W], &p[ZLOC_B], b, H, ZD);
    let sig = linear(&h, &p[ZSIG_W], &p[ZSIG_B], b, H, ZD);
    let scale = sig.iter().map(|&v| v.exp()).collect();
    Ez { xn, a, h, loc, scale }
}

#[allow(clippy::too_many_arguments)]
fn encode_z_back(p: &[Vec<f32>], gr: &mut [Vec<f32>], ez: &Ez, _x: &[f32], g_loc: &[f32], g_scale: &[f32], b: usize, g: usize) {
    let g_sig: Vec<f32> = g_scale.iter().zip(&ez.scale).map(|(a, s)| a * s).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[ZLOC_W]), std::mem::take(&mut gr[ZLOC_B]));
    let gh1 = linear_back(g_loc, &ez.h, &p[ZLOC_W], b, H, ZD, &mut dw, &mut db, true).unwrap();
    gr[ZLOC_W] = dw;
    gr[ZLOC_B] = db;
    let (mut dw, mut db) = (std::mem::take(&mut gr[ZSIG_W]), std::mem::take(&mut gr[ZSIG_B]));
    let gh2 = linear_back(&g_sig, &ez.h, &p[ZSIG_W], b, H, ZD, &mut dw, &mut db, true).unwrap();
    gr[ZSIG_W] = dw;
    gr[ZSIG_B] = db;
    let ga: Vec<f32> = (0..b * H).map(|t| (gh1[t] + gh2[t]) * softplus_grad(ez.a[t])).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[Z0_W]), std::mem::take(&mut gr[Z0_B]));
    linear_back(&ga, &ez.xn, &p[Z0_W], b, g, H, &mut dw, &mut db, false);
    gr[Z0_W] = dw;
    gr[Z0_B] = db;
}

// ---- EncodeNonZLatents -------------------------------------------------------------------------------
struct Eo {
    // inputs of the layers
    xin_p: Vec<f32>, // [b x gx]: p features then x_in
    xin_e: Vec<f32>, // [b x gx]: eps features then x_in
    bn0: Bn,
    pre_bn1: Vec<f32>,
    bn1: Bn,
    a1: Vec<f32>,
    h1x: Vec<f32>, // [b x (H + 4)]
    bn2: Bn,
    a2: Vec<f32>,
    h2x: Vec<f32>,
    e_bn1: Bn,
    e_a1: Vec<f32>,
    e_h1: Vec<f32>,
    e_bn4: Bn,
    e_a4: Vec<f32>,
    e_h4: Vec<f32>,
    // outputs and their pieces
    p_y: Vec<f32>,
    d_loc: Vec<f32>,
    epsilon: Vec<f32>,
    eps_out: Vec<f32>,
    alpha_c: Vec<f32>,
    alpha_e: Vec<f32>,
    counts: Vec<f32>,
    /// d_loc's pieces: u1 = counts / (epsilon + 0.01) - d_empty, u2 = log(softplus(u1) + 1e-10) - lcc.
    u1: Vec<f32>,
    u2: Vec<f32>,
    offset: Offset,
}

#[allow(clippy::too_many_arguments)]
fn encode_other(p: &[Vec<f32>], x: &[f32], counts: &[f32], zloc: &[f32], chi_amb: &[f32], del: f32, k: &Consts, nz: &Noise, b: usize, g: usize, offset: Option<Offset>, eval: Option<&EncoderBuffers>) -> Eo {
    // training mode: batch statistics and dropout; eval mode (`Posterior`): the running statistics, no dropout
    let bn = |i: usize, x: &[f32], w: &[f32], bias: &[f32], c: usize| match eval {
        None => batchnorm(x, w, bias, b, c, ENC_BN_EPS),
        Some(e) => batchnorm_eval(x, w, bias, &e.running_mean[i], &e.running_var[i], b, c, ENC_BN_EPS),
    };
    let gx = g + NX;
    let lcc = k.log_counts_crossover as f32;
    let log_sum: Vec<f32> = counts.iter().map(|&c| c.ln_1p()).collect();
    let mut log_nnz = vec![0.0f32; b];
    par::rows_mut(&mut log_nnz, 1, |r, o| o[0] = (x[r * g..(r + 1) * g].iter().filter(|&&v| v > 0.0).count() as f32).ln_1p());
    let overlap: Vec<f32> = log_sum
        .iter()
        .map(|&ls| {
            let t = (ls - del).max(0.0) / 0.1;
            -0.5 * (t * t)
        })
        .collect();
    let de_exp = del.exp();
    let x_amb: Vec<f32> = chi_amb.iter().map(|&c| de_exp * c).collect();
    let norm = (x_amb.iter().map(|&v| (v as f64) * (v as f64)).sum::<f64>()).sqrt() as f32;
    let x_amb_n: Vec<f32> = x_amb.iter().map(|&v| v / norm).collect();
    let mut eps_overlap = vec![0.0f32; b];
    par::rows_mut(&mut eps_overlap, 1, |r, o| o[0] = (0..g).map(|j| (x_amb_n[j] * x[r * g + j]) as f64).sum::<f64>() as f32);
    let znorm: Vec<f32> = (0..b).map(|r| (zloc[r * ZD..(r + 1) * ZD].iter().map(|&v| (v as f64) * (v as f64)).sum::<f64>()).sqrt() as f32).collect();
    // log_normalize, batchnorm0, dropout
    let mut xt = par::zeros(b * g);
    par::rows_mut(&mut xt, g, |r, row| {
        let d = counts[r] + 1e-5;
        for j in 0..g {
            row[j] = (x[r * g + j] / d).ln_1p();
        }
    });
    let (y0, bn0) = bn(0, &xt, &p[BN0_W], &p[BN0_B], g);
    let mut xin_p = par::zeros(b * gx);
    let mut xin_e = par::zeros(b * gx);
    par::rows_mut(&mut xin_p, gx, |r, row| {
        let kf = if eval.is_some() { 1.0 } else { nz.keep[r] * 2.0 };
        row[0] = log_sum[r];
        row[1] = log_nnz[r];
        row[2] = overlap[r];
        row[3] = znorm[r];
        for j in 0..g {
            row[NX + j] = y0[r * g + j] * kf;
        }
    });
    par::rows_mut(&mut xin_e, gx, |r, row| {
        row[..NX].copy_from_slice(&[log_sum[r], log_nnz[r], eps_overlap[r], znorm[r]]);
        row[NX..].copy_from_slice(&xin_p[r * gx + NX..(r + 1) * gx]);
    });
    // p network
    let pre_bn1 = linear(&xin_p, &p[L1_W], &p[L1_B], b, gx, H);
    let (a1, bn1) = bn(1, &pre_bn1, &p[BN1_W], &p[BN1_B], H);
    let mut h1x = vec![0.0f32; b * (H + NX)];
    for r in 0..b {
        h1x[r * (H + NX)..r * (H + NX) + NX].copy_from_slice(&xin_p[r * gx..r * gx + NX]);
        for j in 0..H {
            h1x[r * (H + NX) + NX + j] = softplus(a1[r * H + j]);
        }
    }
    let pre_bn2 = linear(&h1x, &p[L2_W], &p[L2_B], b, H + NX, H);
    let (a2, bn2) = bn(2, &pre_bn2, &p[BN2_W], &p[BN2_B], H);
    let mut h2x = vec![0.0f32; b * (H + NX)];
    for r in 0..b {
        h2x[r * (H + NX)..r * (H + NX) + NX].copy_from_slice(&xin_p[r * gx..r * gx + NX]);
        for j in 0..H {
            h2x[r * (H + NX) + NX + j] = softplus(a2[r * H + j]);
        }
    }
    let p_out = linear(&h2x, &p[L3_W], &p[L3_B], b, H + NX, 1);
    // eps network
    let pre_e1 = linear(&xin_e, &p[E0_W], &p[E0_B], b, gx, H);
    let (e_a1, e_bn1) = bn(3, &pre_e1, &p[E1_W], &p[E1_B], H);
    let e_h1: Vec<f32> = e_a1.iter().map(|&v| softplus(v)).collect();
    let pre_e4 = linear(&e_h1, &p[E3_W], &p[E3_B], b, H, H);
    let (e_a4, e_bn4) = bn(4, &pre_e4, &p[E4_W], &p[E4_B], H);
    let e_h4: Vec<f32> = e_a4.iter().map(|&v| softplus(v)).collect();
    let eps_out = linear(&e_h4, &p[E6_W], &p[E6_B], b, H, 1);
    // the offset, frozen from the first minibatch
    let offset = offset.unwrap_or_else(|| {
        let cells: Vec<usize> = (0..b).filter(|&r| log_sum[r] > lcc).collect();
        assert!(cells.len() > 4, "Fewer than 4 cells passed to encoder minibatch");
        let mp = (p_out.iter().map(|&v| v as f64).sum::<f64>() / b as f64) as f32;
        let me = (cells.iter().map(|&r| eps_out[r] as f64).sum::<f64>() / cells.len() as f64) as f32;
        Offset { logit_p: mp, epsilon: me }
    });
    let plc = k.prior_log_cell_counts as f32;
    let elt = k.empty_log_count_threshold as f32;
    let mut p_y = vec![0.0f32; b];
    let mut alpha_c = vec![0.0f32; b];
    let mut alpha_e = vec![0.0f32; b];
    let mut epsilon = vec![0.0f32; b];
    let mut d_loc = vec![0.0f32; b];
    let mut u1v = vec![0.0f32; b];
    let mut u2v = vec![0.0f32; b];
    let d_empty_det = del.exp();
    for r in 0..b {
        let dl = log_sum[r] - lcc;
        let sign = if dl > 0.0 { 1.0 } else if dl < 0.0 { -1.0 } else { 0.0 };
        let mut py = (p_out[r] - offset.logit_p) + dl.abs().sqrt() * sign * 10.0;
        let ac = sigmoid(50.0 * (log_sum[r] - plc));
        py = (1.0 - ac) * py + ac * REG_LOGIT_MEAN;
        let ae = sigmoid(50.0 * (log_sum[r] - elt));
        py = ae * py + (1.0 - ae) * (-REG_LOGIT_MEAN);
        p_y[r] = py;
        alpha_c[r] = ac;
        alpha_e[r] = ae;
        epsilon[r] = 2.0 * sigmoid(eps_out[r] * 0.2 - 1.098_612_288_668_109_8) + 0.5;
        let u1 = counts[r] / (epsilon[r] + 1e-2) - d_empty_det;
        let u2 = (softplus(u1) + 1e-10).ln() - lcc;
        d_loc[r] = softplus(u2) + lcc;
        u1v[r] = u1;
        u2v[r] = u2;
    }
    Eo { xin_p, xin_e, bn0, pre_bn1, bn1, a1, h1x, bn2, a2, h2x, e_bn1, e_a1, e_h1, e_bn4, e_a4, e_h4, p_y, d_loc, epsilon, eps_out, alpha_c, alpha_e, counts: counts.to_vec(), u1: u1v, u2: u2v, offset }
}

#[allow(clippy::too_many_arguments)]
fn encode_other_back(p: &[Vec<f32>], gr: &mut [Vec<f32>], eo: &Eo, g_py: &[f32], g_dloc: &[f32], g_eps_enc: &[f32], nz: &Noise, b: usize, g: usize, gx: usize) {
    // d_loc -> epsilon; epsilon -> eps_out; p_y -> p_out
    let mut g_pout = vec![0.0f32; b];
    let mut g_eout = vec![0.0f32; b];
    for r in 0..b {
        g_pout[r] = g_py[r] * eo.alpha_e[r] * (1.0 - eo.alpha_c[r]);
        let e1 = eo.epsilon[r] + 1e-2;
        let s1 = softplus(eo.u1[r]) + 1e-10;
        // d d_loc / d epsilon = softplus'(l1 - lcc) * (1 / s1) * softplus'(u1) * (-counts / e1^2)
        let g_e = g_eps_enc[r] + g_dloc[r] * softplus_grad(eo.u2[r]) * (1.0 / s1) * softplus_grad(eo.u1[r]) * (-(eo.counts[r] / (e1 * e1)));
        let s = sigmoid(eo.eps_out[r] * 0.2 - 1.098_612_288_668_109_8);
        g_eout[r] = g_e * 2.0 * s * (1.0 - s) * 0.2;
    }
    // p network back
    let (mut dw, mut db) = (std::mem::take(&mut gr[L3_W]), std::mem::take(&mut gr[L3_B]));
    let g_h2x = linear_back(&g_pout, &eo.h2x, &p[L3_W], b, H + NX, 1, &mut dw, &mut db, true).unwrap();
    gr[L3_W] = dw;
    gr[L3_B] = db;
    let g_a2: Vec<f32> = (0..b * H).map(|t| g_h2x[(t / H) * (H + NX) + NX + t % H] * softplus_grad(eo.a2[t])).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[BN2_W]), std::mem::take(&mut gr[BN2_B]));
    let g_pre2 = batchnorm_back(&g_a2, &eo.bn2, &p[BN2_W], b, H, &mut dw, &mut db);
    gr[BN2_W] = dw;
    gr[BN2_B] = db;
    let (mut dw, mut db) = (std::mem::take(&mut gr[L2_W]), std::mem::take(&mut gr[L2_B]));
    let g_h1x = linear_back(&g_pre2, &eo.h1x, &p[L2_W], b, H + NX, H, &mut dw, &mut db, true).unwrap();
    gr[L2_W] = dw;
    gr[L2_B] = db;
    let g_a1: Vec<f32> = (0..b * H).map(|t| g_h1x[(t / H) * (H + NX) + NX + t % H] * softplus_grad(eo.a1[t])).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[BN1_W]), std::mem::take(&mut gr[BN1_B]));
    let g_pre1 = batchnorm_back(&g_a1, &eo.bn1, &p[BN1_W], b, H, &mut dw, &mut db);
    gr[BN1_W] = dw;
    gr[BN1_B] = db;
    let _ = &eo.pre_bn1;
    let (mut dw, mut db) = (std::mem::take(&mut gr[L1_W]), std::mem::take(&mut gr[L1_B]));
    let g_xin_p = linear_back(&g_pre1, &eo.xin_p, &p[L1_W], b, gx, H, &mut dw, &mut db, true).unwrap();
    gr[L1_W] = dw;
    gr[L1_B] = db;
    // eps network back
    let (mut dw, mut db) = (std::mem::take(&mut gr[E6_W]), std::mem::take(&mut gr[E6_B]));
    let g_h4 = linear_back(&g_eout, &eo.e_h4, &p[E6_W], b, H, 1, &mut dw, &mut db, true).unwrap();
    gr[E6_W] = dw;
    gr[E6_B] = db;
    let g_a4: Vec<f32> = (0..b * H).map(|t| g_h4[t] * softplus_grad(eo.e_a4[t])).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[E4_W]), std::mem::take(&mut gr[E4_B]));
    let g_pre4 = batchnorm_back(&g_a4, &eo.e_bn4, &p[E4_W], b, H, &mut dw, &mut db);
    gr[E4_W] = dw;
    gr[E4_B] = db;
    let (mut dw, mut db) = (std::mem::take(&mut gr[E3_W]), std::mem::take(&mut gr[E3_B]));
    let g_h1 = linear_back(&g_pre4, &eo.e_h1, &p[E3_W], b, H, H, &mut dw, &mut db, true).unwrap();
    gr[E3_W] = dw;
    gr[E3_B] = db;
    let g_ea1: Vec<f32> = (0..b * H).map(|t| g_h1[t] * softplus_grad(eo.e_a1[t])).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[E1_W]), std::mem::take(&mut gr[E1_B]));
    let g_pre_e1 = batchnorm_back(&g_ea1, &eo.e_bn1, &p[E1_W], b, H, &mut dw, &mut db);
    gr[E1_W] = dw;
    gr[E1_B] = db;
    let (mut dw, mut db) = (std::mem::take(&mut gr[E0_W]), std::mem::take(&mut gr[E0_B]));
    let g_xin_e = linear_back(&g_pre_e1, &eo.xin_e, &p[E0_W], b, gx, H, &mut dw, &mut db, true).unwrap();
    gr[E0_W] = dw;
    gr[E0_B] = db;
    // x_in = dropout(batchnorm0(xt)): the features' columns carry no gradient (data, or z detached)
    let mut g_y0 = par::zeros(b * g);
    par::rows_mut(&mut g_y0, g, |r, row| {
        let kf = nz.keep[r] * 2.0;
        for j in 0..g {
            row[j] = (g_xin_p[r * gx + NX + j] + g_xin_e[r * gx + NX + j]) * kf;
        }
    });
    let (mut dw, mut db) = (std::mem::take(&mut gr[BN0_W]), std::mem::take(&mut gr[BN0_B]));
    batchnorm_back(&g_y0, &eo.bn0, &p[BN0_W], b, g, &mut dw, &mut db);
    gr[BN0_W] = dw;
    gr[BN0_B] = db;
}

/// The encoders' cell logits `p_y` for a batch of droplets (the latents map: `posterior._get_latents_map`
/// runs the encoders on the analysed droplets in batches of 500, after `Posterior.__init__` has put them
/// in eval mode: `EncodeNonZLatents`' BatchNorms use their running statistics and its dropout is off).
pub fn cell_logits(st: &State, k: &Consts, x: &[f32], b: usize) -> Vec<f32> {
    let g = st.g;
    let p = &st.params;
    let chi_amb = softmax_transform(&p[CHI_AMBIENT]);
    let del = p[D_EMPTY_LOC][0].exp();
    let counts: Vec<f32> = (0..b).map(|r| x[r * g..(r + 1) * g].iter().sum::<f32>()).collect();
    let ez = encode_z(p, x, &counts, b, g);
    let nz = Noise { n_d_empty: Vec::new(), n_p_logit: Vec::new(), n_z: Vec::new(), n_d_cell: Vec::new(), g_phi: 0.0, g_epsilon: Vec::new(), dirichlet: Vec::new(), keep: Vec::new() };
    let eo = encode_other(p, x, &counts, &ez.loc, &chi_amb, del, k, &nz, b, g, st.offset, Some(&st.enc));
    eo.p_y
}

/// The constrained `chi_ambient` (the output's `global_latents/ambient_expression`).
pub fn chi_ambient(st: &State) -> Vec<f32> {
    softmax_transform(&st.params[CHI_AMBIENT])
}

// ---- the decoder -------------------------------------------------------------------------------------
struct Dec {
    h0: Vec<f32>,
    bn: Bn,
    a: Vec<f32>,
    h: Vec<f32>,
    chi: Vec<f32>,
}

fn decode(p: &[Vec<f32>], buf: &DecoderBuffers, z: &[f32], b: usize, g: usize, train: bool) -> Dec {
    let h0 = linear(z, &p[DEC0_W], &p[DEC0_B], b, ZD, H);
    let (a, bn) = if train {
        batchnorm(&h0, &p[DECBN_W], &p[DECBN_B], b, H, DEC_BN_EPS)
    } else {
        // eval mode: the running statistics
        batchnorm_eval(&h0, &p[DECBN_W], &p[DECBN_B], &buf.running_mean, &buf.running_var, b, H, DEC_BN_EPS)
    };
    let h: Vec<f32> = a.iter().map(|&v| v.max(0.0)).collect();
    let logits = linear(&h, &p[DEC1_W], &p[DEC1_B], b, H, g);
    let mut chi = par::zeros(b * g);
    par::rows_mut(&mut chi, g, |r, out| {
        let row = &logits[r * g..(r + 1) * g];
        let m = row.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
        let mut s = 0.0f64;
        for j in 0..g {
            let e = (row[j] - m).exp();
            out[j] = e;
            s += e as f64;
        }
        let s = s as f32;
        for v in out.iter_mut() {
            *v /= s;
        }
    });
    Dec { h0, bn, a, h, chi }
}

fn decode_back(p: &[Vec<f32>], gr: &mut [Vec<f32>], dec: &Dec, z: &[f32], g_chi: &[f32], b: usize, g: usize) -> Vec<f32> {
    let mut g_logits = par::zeros(b * g);
    par::rows_mut(&mut g_logits, g, |r, out| {
        let mut dot = 0.0f64;
        for j in 0..g {
            dot += (g_chi[r * g + j] * dec.chi[r * g + j]) as f64;
        }
        let dot = dot as f32;
        for j in 0..g {
            out[j] = dec.chi[r * g + j] * (g_chi[r * g + j] - dot);
        }
    });
    let (mut dw, mut db) = (std::mem::take(&mut gr[DEC1_W]), std::mem::take(&mut gr[DEC1_B]));
    let g_h = linear_back(&g_logits, &dec.h, &p[DEC1_W], b, H, g, &mut dw, &mut db, true).unwrap();
    gr[DEC1_W] = dw;
    gr[DEC1_B] = db;
    let g_a: Vec<f32> = (0..b * H).map(|t| if dec.a[t] > 0.0 { g_h[t] } else { 0.0 }).collect();
    let (mut dw, mut db) = (std::mem::take(&mut gr[DECBN_W]), std::mem::take(&mut gr[DECBN_B]));
    let g_h0 = batchnorm_back(&g_a, &dec.bn, &p[DECBN_W], b, H, &mut dw, &mut db);
    gr[DECBN_W] = dw;
    gr[DECBN_B] = db;
    let _ = &dec.h0;
    let (mut dw, mut db) = (std::mem::take(&mut gr[DEC0_W]), std::mem::take(&mut gr[DEC0_B]));
    let g_z = linear_back(&g_h0, z, &p[DEC0_W], b, ZD, H, &mut dw, &mut db, true).unwrap();
    gr[DEC0_W] = dw;
    gr[DEC0_B] = db;
    g_z
}

// ---- the likelihood ------------------------------------------------------------------------------------
struct Lk {
    obs: [Vec<f32>; 2],
    obs_empty: Vec<f32>,
}

/// The NBPC approximation's log-density of one count (`NegativeBinomialPoissonConvApprox.log_prob`).
#[inline]
fn nbpc(v: f32, mu: f32, lam: f32, alpha: f32) -> f32 {
    if mu < 1e-5 * lam {
        // Poisson(lam): (lam.log() * value) - lam - (value + 1).lgamma()
        return (lam.ln() * v - lam) - if v == 0.0 { 0.0 } else { lgammaf(v + 1.0) };
    }
    let mh = mu + lam;
    let ah = ((mh * mh) * alpha) * mu.powi(-2);
    let e = (ah + mh).ln();
    // for a zero count, lgamma(0 + ah) - lgamma(1) - lgamma(ah) is exactly 0
    let lg = if v == 0.0 { 0.0 } else { (lgammaf(v + ah) - lgammaf(v + 1.0)) - lgammaf(ah) };
    (lg + ah * (ah.ln() - e)) + v * (mh.ln() - e)
}

/// The gradient of `nbpc` for an upstream gradient `gl`, as torch's autograd computes it: each
/// operation's backward in turn, the contributions to a tensor used twice added in the engine's
/// order (later operations first). Returns (d mu, d lam, d alpha).
#[inline]
fn nbpc_back(v: f32, mu: f32, lam: f32, alpha: f32, gl: f32) -> (f32, f32, f32) {
    if mu < 1e-5 * lam {
        // d lam: the subtraction's -gl, then log's (gl * v) / lam
        let mut dl = -gl;
        dl += (gl * v) / lam;
        return (0.0, dl, 0.0);
    }
    let mh = mu + lam;
    let t1 = mh * mh;
    let t2 = t1 * alpha;
    let t3 = mu.powi(-2);
    let ah = t2 * t3;
    let apm = ah + mh;
    let d_e = ah.ln() - apm.ln();
    // d ah: E2 (value * (log mh - log(ah + mh))), F (ah * (D - E)), E, D, C (lgamma(ah)), A (lgamma(v + ah))
    let g_e2 = -(gl * v) / apm;
    let mut dah = g_e2;
    dah += gl * d_e;
    let g_dd = gl * ah;
    let g_e = -g_dd / apm;
    dah += g_e;
    dah += g_dd / ah;
    if v != 0.0 {
        dah += -gl * digammaf(ah);
        dah += gl * digammaf(v + ah);
    } else {
        // digamma(0 + ah) == digamma(ah): the two contributions cancel exactly
        let d = digammaf(ah);
        dah += -gl * d;
        dah += gl * d;
    }
    // d mh: E2, log mh, E, then t1 = mh^2
    let mut dmh = g_e2;
    dmh += (gl * v) / mh;
    dmh += g_e;
    let dt2 = dah * t3;
    let dt3 = dah * t2;
    let dt1 = dt2 * alpha;
    let dal = dt2 * t1;
    dmh += dt1 * (2.0 * mh);
    // mu: t3 = mu^-2 first, then mean_hat = mu + lam
    let mut dmu = dt3 * (-2.0 * mu.powi(-3));
    dmu += dmh;
    (dmu, dmh, dal)
}

#[allow(clippy::too_many_arguments)]
fn likelihood(x: &[f32], chi: &[f32], chi_amb: &[f32], chi_bar: &[f32], rho: &[f32], eps: &[f32], dcell: &[f32], de: &[f32], alpha: f32, b: usize, g: usize) -> Lk {
    let mut sums = vec![0.0f32; 3 * b];
    par::rows_mut(&mut sums, 3, |i, out| {
        let a1 = (((1.0 - rho[i]) * 1.0) * eps[i]) * dcell[i];
        let (mut s0, mut s1, mut se) = (0.0f64, 0.0f64, 0.0f64);
        for j in 0..g {
            let v = x[i * g + j];
            let k0 = (1.0 - rho[i]) * chi_amb[j] * de[i];
            let lam0 = eps[i] * (k0 + rho[i] * chi_bar[j] * (0.0 * dcell[i] + de[i])) + NBPC_EPS;
            let lam1 = eps[i] * (k0 + rho[i] * chi_bar[j] * (1.0 * dcell[i] + de[i])) + NBPC_EPS;
            let mu0 = 0.0 * chi[i * g + j] + NBPC_EPS;
            let mu1 = a1 * chi[i * g + j] + NBPC_EPS;
            s0 += nbpc(v, mu0, lam0, alpha) as f64;
            s1 += nbpc(v, mu1, lam1, alpha) as f64;
            let lame = 1.0 * (k0 + rho[i] * chi_bar[j] * (0.0 * dcell[i] + de[i])) + POISSON_EPS;
            se += (xlogy(v, lame) - lame - if v == 0.0 { 0.0 } else { lgammaf(v + 1.0) }) as f64;
        }
        out[0] = s0 as f32;
        out[1] = s1 as f32;
        out[2] = se as f32;
    });
    Lk { obs: [(0..b).map(|i| sums[3 * i]).collect(), (0..b).map(|i| sums[3 * i + 1]).collect()], obs_empty: (0..b).map(|i| sums[3 * i + 2]).collect() }
}

impl Lk {
    #[allow(clippy::too_many_arguments)]
    fn backward(&self, x: &[f32], chi: &[f32], chi_amb: &[f32], chi_bar: &[f32], rho: &[f32], eps: &[f32], dcell: &[f32], de: &[f32], alpha: f32, q: &[Vec<f32>; 2], b: usize, g: usize, g_chi: &mut [f32], g_chiamb: &mut [f32], g_rho: &mut [f32], g_eps: &mut [f32], g_dcell: &mut [f32], g_de: &mut [f32], g_alpha: &mut f32) {
        // per row: g_chi's row, chi_ambient's contributions (a row of `camb`), and five scalars
        let mut camb = par::zeros(b * g);
        let mut scal = vec![0.0f64; 5 * b];
        let (sch, sca, ssc) = (Shared::new(g_chi), Shared::new(&mut camb), Shared::new(&mut scal));
        par::for_each(b, |i| {
            let gc = unsafe { sch.slice(i * g, g) };
            let ca = unsafe { sca.slice(i * g, g) };
            let sc = unsafe { ssc.slice(5 * i, 5) };
            let one_m_rho = 1.0 - rho[i];
            let a1 = ((one_m_rho * 1.0) * eps[i]) * dcell[i];
            let (w0, w1) = (q[0][i], q[1][i]);
            let we = q[0][i] * REG_SCALE_AMBIENT;
            let (mut g_a1, mut g_e, mut g_r, mut g_dc, mut g_d, mut ga) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for j in 0..g {
                let v = x[i * g + j];
                let k0 = one_m_rho * chi_amb[j] * de[i];
                let kb = chi_bar[j];
                let k_0 = k0 + rho[i] * kb * (0.0 * dcell[i] + de[i]);
                let k_1 = k0 + rho[i] * kb * (1.0 * dcell[i] + de[i]);
                let lam0 = eps[i] * k_0 + NBPC_EPS;
                let lam1 = eps[i] * k_1 + NBPC_EPS;
                let mu0 = 0.0 * chi[i * g + j] + NBPC_EPS;
                let mu1 = a1 * chi[i * g + j] + NBPC_EPS;
                let (_dmu0, gl0, dal0) = nbpc_back(v, mu0, lam0, alpha, w0);
                let (gm1, gl1, dal1) = nbpc_back(v, mu1, lam1, alpha, w1);
                ga += dal0 as f64 + dal1 as f64;
                // mu1 = a1 * chi
                gc[j] += gm1 * a1;
                g_a1 += (gm1 * chi[i * g + j]) as f64;
                // lam_e = eps * K_e
                g_e += (gl0 * k_0 + gl1 * k_1) as f64;
                let gk = (gl0 + gl1) * eps[i];
                // K_e = (1 - rho) chi_amb de + rho chi_bar (y dcell + de)
                g_r += (gk * (-chi_amb[j] * de[i]) + gl0 * eps[i] * (kb * de[i]) + gl1 * eps[i] * (kb * (dcell[i] + de[i]))) as f64;
                let mut c = gk * one_m_rho * de[i];
                g_d += (gk * (one_m_rho * chi_amb[j] + rho[i] * kb)) as f64;
                g_dc += (gl1 * eps[i] * rho[i] * kb) as f64;
                // the empties' Poisson term: lam_E = (1 - r) chi_amb de + r chi_bar de (r, dcell detached)
                let lame = 1.0 * (k0 + rho[i] * kb * (0.0 * dcell[i] + de[i])) + POISSON_EPS;
                // xlogy(value, rate) - rate: the subtraction's -g first, then xlogy's g * value / rate
                let mut gle = -we;
                gle += (we * v) / lame;
                c += gle * one_m_rho * de[i];
                ca[j] = c;
                g_d += (gle * (one_m_rho * chi_amb[j] + rho[i] * kb)) as f64;
            }
            // a1 = (1 - rho) eps dcell
            let g_a1 = g_a1 as f32;
            g_r += (-g_a1 * eps[i] * dcell[i]) as f64;
            g_e += (g_a1 * one_m_rho * dcell[i]) as f64;
            g_dc += (g_a1 * one_m_rho * eps[i]) as f64;
            sc.copy_from_slice(&[g_r, g_e, g_dc, g_d, ga]);
        });
        let mut ga = 0.0f64;
        for i in 0..b {
            g_rho[i] += scal[5 * i] as f32;
            g_eps[i] += scal[5 * i + 1] as f32;
            g_dcell[i] += scal[5 * i + 2] as f32;
            g_de[i] += scal[5 * i + 3] as f32;
            ga += scal[5 * i + 4];
        }
        *g_alpha += ga as f32;
        // chi_ambient: column sums over the rows, in row order
        let chunks = par::col_chunks(g, 1024);
        let sga = Shared::new(g_chiamb);
        par::for_each(chunks.len(), |c| {
            let (a, e) = chunks[c];
            let out = unsafe { sga.slice(a, e - a) };
            for i in 0..b {
                for j in a..e {
                    out[j - a] += camb[i * g + j];
                }
            }
        });
    }
}
