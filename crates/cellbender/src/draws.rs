//! The guide's random draws in the port (docs/PLAN.md H3: "the Gamma, Beta and normal draws from one
//! seeded stream, designed for reproducibility across threads").
//!
//! CellBender draws them from torch's CUDA Philox stream, which a CPU cannot reproduce (H2), so the
//! port's training is graded against CellBender's own seed-to-seed floor, not matched draw for draw.
//! Each draw here is a pure function of (seed, step, site, element): Philox-4x32-10 (Salmon et al.
//! 2011, the generator CUDA's stream is also built on) keyed by the seed, with the counter holding the
//! step, the site and the element. No draw depends on another's, so the draws are the same at any
//! thread count and in any order of evaluation.
//!
//! - standard normals: Box-Muller on two uniforms;
//! - standard gammas: Marsaglia and Tsang (2000), with its rejection loop on the element's own
//!   counter, and `Gamma(a) = Gamma(a + 1) U^(1/a)` for a < 1 (as torch's `sample_gamma`);
//! - Dirichlet: normalised gammas (torch's `_sample_dirichlet`);
//! - the dropout mask: one uniform per droplet, kept if below 1 - p.

use crate::model::{Noise, ZD};

const M0: u32 = 0xD251_1F53;
const M1: u32 = 0xCD9E_8D57;
const W0: u32 = 0x9E37_79B9;
const W1: u32 = 0xBB67_AE85;

/// Philox-4x32-10: four 32-bit words from a 128-bit counter and a 64-bit key.
pub fn philox(ctr: [u32; 4], key: [u32; 2]) -> [u32; 4] {
    let (mut c, mut k) = (ctr, key);
    for r in 0..10 {
        if r > 0 {
            k[0] = k[0].wrapping_add(W0);
            k[1] = k[1].wrapping_add(W1);
        }
        let p0 = (M0 as u64) * (c[0] as u64);
        let p1 = (M1 as u64) * (c[2] as u64);
        c = [((p1 >> 32) as u32) ^ c[1] ^ k[0], p1 as u32, ((p0 >> 32) as u32) ^ c[3] ^ k[1], p0 as u32];
    }
    c
}

/// The guide's sites, as counter words.
#[derive(Clone, Copy, Debug)]
#[repr(u32)]
pub enum Site {
    Phi = 1,
    Rho = 2,
    DEmpty = 3,
    PLogitReg = 4,
    Dropout = 5,
    Z = 6,
    DCell = 7,
    Epsilon = 8,
}

/// One stream: (seed, step, site, element); `iter` numbers successive 128-bit blocks of one element.
#[derive(Clone, Copy, Debug)]
pub struct Stream {
    pub key: [u32; 2],
    pub step: u64,
}

impl Stream {
    pub fn new(seed: u64, step: u64) -> Stream {
        Stream { key: [seed as u32, (seed >> 32) as u32], step }
    }

    fn block(&self, site: Site, element: u64, iter: u32) -> [u32; 4] {
        // counter: step (low 32 bits), step's high bits and the site, element, iteration
        let ctr = [self.step as u32, ((self.step >> 32) as u32 & 0x00FF_FFFF) | ((site as u32) << 24), element as u32, iter ^ (((element >> 32) as u32) << 16)];
        philox(ctr, self.key)
    }

    /// Uniforms in (0, 1) from 24-bit words (never 0, never 1).
    fn uniforms(&self, site: Site, element: u64, iter: u32) -> [f64; 4] {
        let w = self.block(site, element, iter);
        w.map(|v| ((v >> 8) as f64 + 0.5) / 16_777_216.0)
    }

    pub fn normal(&self, site: Site, element: u64) -> f32 {
        let u = self.uniforms(site, element, 0);
        ((-2.0 * u[0].ln()).sqrt() * (2.0 * std::f64::consts::PI * u[1]).cos()) as f32
    }

    pub fn uniform(&self, site: Site, element: u64) -> f64 {
        self.uniforms(site, element, 0)[0]
    }

    /// A standard gamma draw for shape `alpha` (> 0).
    pub fn gamma(&self, site: Site, element: u64, alpha: f32) -> f32 {
        let a = alpha as f64;
        let (shape, boost) = if a < 1.0 { (a + 1.0, true) } else { (a, false) };
        let d = shape - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        let mut iter = 0u32;
        loop {
            let u = self.uniforms(site, element, iter);
            iter += 1;
            let x = (-2.0 * u[0].ln()).sqrt() * (2.0 * std::f64::consts::PI * u[1]).cos();
            let v = 1.0 + c * x;
            if v <= 0.0 {
                continue;
            }
            let v = v * v * v;
            let uu = u[2];
            if uu < 1.0 - 0.0331 * x * x * x * x || uu.ln() < 0.5 * x * x + d * (1.0 - v + v.ln()) {
                let mut g = d * v;
                if boost {
                    g *= u[3].powf(1.0 / a);
                }
                return (g as f32).max(f32::MIN_POSITIVE);
            }
        }
    }
}

/// The draws of one minibatch of `b` droplets, given the guide's concentrations (`phi`'s, and
/// `epsilon`'s per droplet, which the guide computes before drawing) and `rho`'s two.
pub struct Concentrations<'a> {
    pub phi: f32,
    pub rho: (f32, f32),
    pub epsilon: &'a [f32],
}

/// Fills a `Noise` for one step. `epsilon`'s concentrations depend on the encoder, so the gamma draws
/// for it are made by `draw_epsilon` once they are known.
pub fn noise(st: &Stream, b: usize, phi_conc: f32, rho: (f32, f32)) -> Noise {
    let n = |site: Site, k: usize| -> Vec<f32> { (0..k as u64).map(|i| st.normal(site, i)).collect() };
    let mut dirichlet = vec![0.0f32; 2 * b];
    for i in 0..b {
        let ga = st.gamma(Site::Rho, 2 * i as u64, rho.0);
        let gb = st.gamma(Site::Rho, 2 * i as u64 + 1, rho.1);
        let s = ga + gb;
        dirichlet[2 * i] = (ga / s).max(f32::MIN_POSITIVE);
        dirichlet[2 * i + 1] = (gb / s).max(f32::MIN_POSITIVE);
    }
    Noise {
        n_d_empty: n(Site::DEmpty, b),
        n_p_logit: n(Site::PLogitReg, b),
        n_z: n(Site::Z, b * ZD),
        n_d_cell: n(Site::DCell, b),
        g_phi: st.gamma(Site::Phi, 0, phi_conc),
        g_epsilon: Vec::new(),
        dirichlet,
        keep: (0..b as u64).map(|i| if st.uniform(Site::Dropout, i) < 0.5 { 1.0 } else { 0.0 }).collect(),
    }
}

/// Epsilon's standard gamma draws for the concentrations the guide computed.
pub fn draw_epsilon(st: &Stream, conc: &[f32]) -> Vec<f32> {
    conc.iter().enumerate().map(|(i, &c)| st.gamma(Site::Epsilon, i as u64, c)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Philox-4x32-10's known-answer vectors (Random123's kat_vectors).
    #[test]
    fn philox_known_answers() {
        assert_eq!(philox([0, 0, 0, 0], [0, 0]), [0x6627_e8d5, 0xe169_c58d, 0xbc57_ac4c, 0x9b00_dbd8]);
        assert_eq!(philox([0xffff_ffff; 4], [0xffff_ffff; 2]), [0x408f_276d, 0x41c8_3b0e, 0xa20b_c7c6, 0x6d54_51fd]);
        assert_eq!(philox([0x243f_6a88, 0x85a3_08d3, 0x1319_8a2e, 0x0370_7344], [0xa409_3822, 0x299f_31d0]), [0xd16c_fe09, 0x94fd_cceb, 0x5001_e420, 0x2412_6ea1]);
    }

    #[test]
    fn gamma_and_normal_moments() {
        let st = Stream::new(1234, 7);
        for &a in &[0.3f32, 1.0, 2.5, 50.0] {
            let n = 200_000u64;
            let xs: Vec<f64> = (0..n).map(|i| st.gamma(Site::Epsilon, i, a) as f64).collect();
            let m = xs.iter().sum::<f64>() / n as f64;
            let v = xs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / n as f64;
            assert!((m / a as f64 - 1.0).abs() < 0.02, "gamma({a}) mean {m}");
            assert!((v / a as f64 - 1.0).abs() < 0.05, "gamma({a}) variance {v}");
        }
        let n = 200_000u64;
        let xs: Vec<f64> = (0..n).map(|i| st.normal(Site::Z, i) as f64).collect();
        let m = xs.iter().sum::<f64>() / n as f64;
        let v = xs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / n as f64;
        assert!(m.abs() < 0.01 && (v - 1.0).abs() < 0.01, "normal mean {m} variance {v}");
    }
}
