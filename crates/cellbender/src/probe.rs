//! P4, the speed probe (docs/PLAN.md Part H, M48; decision H-1): the arithmetic of one training
//! step of CellBender 0.3.2's model (`full`, the workflow's), at a sample's real sizes, on CPU, so its
//! time per epoch can be set against the production A100 runs before the port is committed to.
//!
//! This is not the port: the values are not CellBender's. It does the same amount and kind of work,
//! in single precision as torch does on the GPU, on a batch of the sample's own counts:
//! - **the eleven G-wide products** of a step (B rows, G genes, H = 512 hidden units): forward,
//!   the three input layers (`EncodeZ`'s first layer, `EncodeNonZLatents.layer1` and the first layer
//!   of its `eps_network`, each G (+ 4) -> H) and the decoder's output layer (H -> G); backward, the
//!   three input layers' weight gradients, the decoder's weight and input gradients, and the input
//!   gradients of `layer1` and `eps_network` (the input passes through `batchnorm0`, whose scale and
//!   shift are learned, so the gradient flows back through both). OpenBLAS's `sgemm`;
//! - **the elementwise work over B x G**: the two input transforms, `batchnorm0` (column statistics)
//!   and its dropout, the decoder's softmax, the likelihood (the negative binomial approximation of
//!   the NB-Poisson convolution, for both values of the enumerated `y`, so 2 x B x G, with its
//!   `lgamma` terms) and the Poisson term of the empties' regularisation, and their gradients
//!   (`digamma`); in threads over blocks of rows or of columns;
//! - **ClippedAdam's update** of the ~(4H + 2) G parameters (gradient norm clipped at 10, the
//!   moments, the step).
//!
//! The small layers (H -> H, H -> 64, the 64-wide latents), the guide's draws and pyro's bookkeeping
//! are left out, so the probe's time is a lower bound for the port's.

use std::os::raw::{c_char, c_int};
use std::time::Instant;

#[link(name = "blas")]
extern "C" {
    fn sgemm_(transa: *const c_char, transb: *const c_char, m: *const c_int, n: *const c_int, k: *const c_int, alpha: *const f32, a: *const f32, lda: *const c_int, b: *const f32, ldb: *const c_int, beta: *const f32, c: *mut f32, ldc: *const c_int, la: usize, lb: usize);
    fn openblas_set_num_threads(n: c_int);
    fn openblas_get_num_threads() -> c_int;
}

/// OpenBLAS's thread count for the products.
pub fn set_blas_threads(n: usize) {
    unsafe { openblas_set_num_threads(n as c_int) }
}

pub fn blas_threads() -> usize {
    unsafe { openblas_get_num_threads() }.max(1) as usize
}

/// Row-major `C (m x n) = alpha op(A) op(B) + beta C`, `op(A)` m x k, `op(B)` k x n, through the
/// column-major `sgemm` (the transposed product, operands swapped).
#[allow(clippy::too_many_arguments)]
pub fn gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f32, a: &[f32], b: &[f32], beta: f32, c: &mut [f32]) {
    assert!(a.len() >= m * k && b.len() >= k * n && c.len() >= m * n);
    let (fa, fb) = (if ta { b'T' } else { b'N' } as c_char, if tb { b'T' } else { b'N' } as c_char);
    let lda = if ta { m } else { k } as c_int;
    let ldb = if tb { k } else { n } as c_int;
    let (mi, ni, ki, ldc) = (n as c_int, m as c_int, k as c_int, n as c_int);
    unsafe { sgemm_(&fb, &fa, &mi, &ni, &ki, &alpha, b.as_ptr(), &ldb, a.as_ptr(), &lda, &beta, c.as_mut_ptr(), &ldc, 1, 1) }
}

/// Row-major `C = alpha op(A) op(B) + beta C` with leading dimensions, through `sgemm`.
///
/// # Safety
/// The pointers must cover the blocks the leading dimensions describe.
#[allow(clippy::too_many_arguments)]
pub unsafe fn gemm_ld(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f32, a: *const f32, lda: usize, b: *const f32, ldb: usize, beta: f32, c: *mut f32, ldc: usize) {
    let (fa, fb) = (if ta { b'T' } else { b'N' } as c_char, if tb { b'T' } else { b'N' } as c_char);
    let (mi, ni, ki) = (n as c_int, m as c_int, k as c_int);
    let (lda, ldb, ldc) = (lda as c_int, ldb as c_int, ldc as c_int);
    sgemm_(&fb, &fa, &mi, &ni, &ki, &alpha, b, &ldb, a, &lda, &beta, c, &ldc, 1, 1)
}

struct Prof(std::time::Instant, &'static str);

impl Drop for Prof {
    fn drop(&mut self) {
        crate::par::prof::add(self.1, self.0);
    }
}

/// `gemm` in tiles of the output on the crate's threads ([`crate::par`]), each tile a single-threaded
/// `sgemm` over the whole inner dimension. The tiles are fixed by the shapes (64 x 64 for outputs of up
/// to 2^20 entries, 256 x 512 above), not by the number of threads, so the result is the same at any
/// thread count (OpenBLAS must run on one thread).
#[allow(clippy::too_many_arguments)]
pub fn par_gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f32, a: &[f32], b: &[f32], beta: f32, c: &mut [f32]) {
    assert!(a.len() >= m * k && b.len() >= k * n && c.len() >= m * n);
    let t0 = std::time::Instant::now();
    let _g = Prof(t0, match (ta, tb, m * n > 1 << 20, k > 4096) {
        (false, true, _, true) => "gemm fwd (K = G)",
        (false, true, true, false) => "gemm fwd (N = G)",
        (true, false, true, _) | (true, false, _, false) if m * n > 1 << 20 => "gemm dW (big)",
        (false, false, _, false) if m * n > 1 << 20 => "gemm dX (N = G)",
        (false, false, _, true) => "gemm dX (K = G)",
        _ => "gemm small",
    });
    let (bm, bn) = if m * n <= 1 << 20 { (64, 64) } else { (256, 512) };
    let (tm, tn) = (m.div_ceil(bm), n.div_ceil(bn));
    let lda = if ta { m } else { k };
    let ldb = if tb { k } else { n };
    let (pa, pb) = (a.as_ptr() as usize, b.as_ptr() as usize);
    let pc = crate::par::Shared::new(c);
    crate::par::for_each(tm * tn, |t| {
        let (i, j) = (t / tn, t % tn);
        let (m0, m1) = (i * bm, ((i + 1) * bm).min(m));
        let (n0, n1) = (j * bn, ((j + 1) * bn).min(n));
        let ao = if ta { m0 } else { m0 * k };
        let bo = if tb { n0 * k } else { n0 };
        unsafe { gemm_ld(ta, tb, m1 - m0, n1 - n0, k, alpha, (pa as *const f32).add(ao), lda, (pb as *const f32).add(bo), ldb, beta, pc.ptr().add(m0 * n + n0), n) }
    });
}

/// `ln Gamma(x)` for x > 0 (Lanczos, g = 7, 9 terms), in f32 as torch's float kernel works.
#[inline]
pub fn lgamma(x: f32) -> f32 {
    const C: [f64; 9] = [0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8, 771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905, -0.138_571_095_265_720_12, 9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7];
    let x = x as f64;
    if x < 0.5 {
        let s = std::f64::consts::PI / (std::f64::consts::PI * x).sin();
        return (s.ln() - lgamma((1.0 - x) as f32) as f64) as f32;
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, &c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    (0.918_938_533_204_672_8 + (x + 0.5) * t.ln() - t + a.ln()) as f32
}

/// `digamma(x)` for x > 0 (recurrence to x >= 6, then the asymptotic series).
#[inline]
pub fn digamma(mut x: f32) -> f32 {
    let mut r = 0.0f32;
    while x < 6.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    r + x.ln() - 0.5 / x - f * (1.0 / 12.0 - f * (1.0 / 120.0 - f * (1.0 / 252.0 - f * (1.0 / 240.0 - f / 132.0))))
}

#[inline]
fn softplus(x: f32) -> f32 {
    if x > 20.0 { x } else { x.exp().ln_1p() }
}

/// Runs `f(block, rows)` over `n` rows in `threads` contiguous blocks.
fn par_rows<T: Send>(data: &mut [T], row_len: usize, threads: usize, f: impl Fn(usize, &mut [T]) + Sync) {
    let rows = data.len() / row_len.max(1);
    let per = rows.div_ceil(threads.max(1)).max(1);
    std::thread::scope(|s| {
        for (k, chunk) in data.chunks_mut(per * row_len).enumerate() {
            let f = &f;
            s.spawn(move || f(k * per, chunk));
        }
    });
}

fn splitmix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Column means and inverse standard deviations (batchnorm's, eps 1e-5) of a row-major
/// `rows x cols` matrix, in threads over blocks of columns.
fn col_stats(x: &[f32], rows: usize, cols: usize, threads: usize) -> (Vec<f32>, Vec<f32>) {
    let mut mean = vec![0.0f32; cols];
    let mut inv = vec![0.0f32; cols];
    let per = cols.div_ceil(threads).max(1);
    std::thread::scope(|s| {
        for (k, (m, iv)) in mean.chunks_mut(per).zip(inv.chunks_mut(per)).enumerate() {
            s.spawn(move || {
                let j0 = k * per;
                for r in 0..rows {
                    for (jj, mv) in m.iter_mut().enumerate() {
                        *mv += x[r * cols + j0 + jj];
                    }
                }
                m.iter_mut().for_each(|v| *v /= rows as f32);
                for r in 0..rows {
                    for (jj, vv) in iv.iter_mut().enumerate() {
                        let d = x[r * cols + j0 + jj] - m[jj];
                        *vv += d * d;
                    }
                }
                iv.iter_mut().for_each(|v| *v = 1.0 / (*v / rows as f32 + 1e-5).sqrt());
            });
        }
    });
    (mean, inv)
}

/// The sum of squares, in threads over blocks (each block's partial sum, then the blocks in order).
fn par_sum_sq(v: &[f32], threads: usize) -> f32 {
    let per = v.len().div_ceil(threads).max(1);
    let parts: Vec<f32> = std::thread::scope(|s| {
        let hs: Vec<_> = v.chunks(per).map(|c| s.spawn(move || c.iter().map(|x| x * x).sum::<f32>())).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    parts.iter().sum()
}

/// The sizes of a step.
#[derive(Debug, Clone, Copy)]
pub struct Shape {
    /// Genes analysed.
    pub g: usize,
    /// Rows of a batch: cells and transition droplets, plus a quarter as many empties.
    pub b: usize,
    /// Hidden units (`--z-layers`, 512).
    pub h: usize,
    /// Batches in an epoch's training.
    pub batches: usize,
}

impl Shape {
    /// CellBender's batching (`run_inference`; `DataLoader` in `data/dataprep.py`): a batch size of
    /// `min(256, int(0.9 N / 2))` droplets for the N analysed (cells and transition droplets), of
    /// which `int(0.8 batch)` are taken in turn from the training droplets (about 90 % of the N)
    /// and `int(0.25 that)` drawn from the empties; the last batch is dropped when it has under 4
    /// droplets.
    pub fn of(g: usize, n_analysed: usize) -> Shape {
        let cells = Shape::cell_rows(n_analysed);
        let b = cells + (cells as f64 * (0.2 / 0.8)) as usize;
        let train = (0.9 * n_analysed as f64).round() as usize;
        let mut batches = train / cells;
        if train % cells >= 4 {
            batches += 1;
        }
        Shape { g, b, h: 512, batches }
    }

    /// The training droplets in a batch, `int(0.8 min(256, int(0.9 N / 2)))`.
    pub fn cell_rows(n_analysed: usize) -> usize {
        let batch = ((0.9 * n_analysed as f64 / 2.0) as usize).min(256);
        (batch as f64 * (1.0 - 0.2)) as usize
    }

    /// The products' floating-point operations in one step.
    pub fn gemm_flops(&self) -> f64 {
        11.0 * 2.0 * self.b as f64 * self.h as f64 * self.g as f64
    }

    /// Parameters updated by Adam (the four G x H matrices and the G-long vectors).
    pub fn params(&self) -> usize {
        4 * self.g * self.h + 6 * self.g
    }
}

/// Times, in seconds, of the parts of the steps run.
#[derive(Debug, Clone, Copy, Default)]
pub struct StepTimes {
    pub gemm: f64,
    pub elementwise: f64,
    pub adam: f64,
    pub steps: usize,
}

impl StepTimes {
    pub fn per_step(&self) -> f64 {
        (self.gemm + self.elementwise + self.adam) / self.steps.max(1) as f64
    }
}

/// The step's buffers.
pub struct Probe {
    pub shape: Shape,
    threads: usize,
    // weights (row-major): three G' x H input layers, the H x G decoder output layer
    w_z: Vec<f32>,
    w_p: Vec<f32>,
    w_e: Vec<f32>,
    w_d: Vec<f32>,
    vecs: Vec<f32>,
    grads: Vec<Vec<f32>>,
    m1: Vec<Vec<f32>>,
    m2: Vec<Vec<f32>>,
    // activations
    xn: Vec<f32>,
    xl: Vec<f32>,
    xin: Vec<f32>,
    h_z: Vec<f32>,
    h_p: Vec<f32>,
    h_e: Vec<f32>,
    h_d: Vec<f32>,
    logits: Vec<f32>,
    dlogits: Vec<f32>,
    dxin: Vec<f32>,
    dh: Vec<f32>,
    lgx1: Vec<f32>,
    mask: Vec<u8>,
    rng: u64,
}

impl Probe {
    pub fn new(shape: Shape, threads: usize) -> Probe {
        let Shape { g, b, h, .. } = shape;
        let gp = g + 4;
        let mut rng = 0x9e37_79b9_7f4a_7c15u64;
        let mut fill = |n: usize, scale: f32| -> Vec<f32> {
            (0..n)
                .map(|_| {
                    rng ^= rng << 13;
                    rng ^= rng >> 7;
                    rng ^= rng << 17;
                    ((rng >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * scale
                })
                .collect()
        };
        let s_in = 1.0 / (g as f32).sqrt();
        let s_out = 1.0 / (h as f32).sqrt();
        let w_z = fill(g * h, s_in);
        let w_p = fill(gp * h, s_in);
        let w_e = fill(gp * h, s_in);
        let w_d = fill(h * g, s_out);
        let vecs = fill(6 * g, 0.1);
        let sizes = [g * h, gp * h, gp * h, h * g, 6 * g];
        Probe {
            shape,
            threads,
            w_z,
            w_p,
            w_e,
            w_d,
            vecs,
            grads: sizes.iter().map(|&n| vec![0.0; n]).collect(),
            m1: sizes.iter().map(|&n| vec![0.0; n]).collect(),
            m2: sizes.iter().map(|&n| vec![0.0; n]).collect(),
            xn: vec![0.0; b * g],
            xl: vec![0.0; b * gp],
            xin: vec![0.0; b * gp],
            h_z: vec![0.0; b * h],
            h_p: vec![0.0; b * h],
            h_e: vec![0.0; b * h],
            h_d: vec![0.0; b * h],
            logits: vec![0.0; b * g],
            dlogits: vec![0.0; b * g],
            dxin: vec![0.0; b * gp],
            dh: vec![0.0; b * h],
            lgx1: vec![0.0; b * g],
            mask: vec![0; b * gp],
            rng: 1,
        }
    }

    /// One training step on the dense batch `x` (B x G, row-major counts).
    pub fn step(&mut self, x: &[f32], t: &mut StepTimes) {
        let Shape { g, b, h, .. } = self.shape;
        let gp = g + 4;
        let th = self.threads;
        assert_eq!(x.len(), b * g);

        // forward, elementwise: the two input transforms, batchnorm0's statistics, dropout
        let t0 = Instant::now();
        {
            let (xn, xl, lg) = (&mut self.xn, &mut self.xl, &mut self.lgx1);
            std::thread::scope(|s| {
                let per = b.div_ceil(th).max(1);
                for ((k, (xn, xl)), lg) in xn.chunks_mut(per * g).zip(xl.chunks_mut(per * gp)).enumerate().zip(lg.chunks_mut(per * g)) {
                    s.spawn(move || {
                        for r in 0..xn.len() / g {
                            let row = &x[(k * per + r) * g..(k * per + r + 1) * g];
                            let sum: f32 = row.iter().sum();
                            let lsum = (sum + 1e-5).ln();
                            xl[r * gp..r * gp + 4].copy_from_slice(&[sum.ln_1p(), 1.0, 0.0, 1.0]);
                            for j in 0..g {
                                xn[r * g + j] = row[j] / (sum + 1e-5);
                                xl[r * gp + 4 + j] = row[j].ln_1p() - lsum;
                                // lgamma(0 + 1) is 0: only the stored counts need it
                                lg[r * g + j] = if row[j] > 0.0 { lgamma(row[j] + 1.0) } else { 0.0 };
                            }
                        }
                    });
                }
            });
        }
        // batchnorm0 over columns (in threads over blocks of columns), then the normalised input and
        // the dropout mask, drawn from a counter-based stream keyed by (step, row, column) so the
        // threads cannot change it
        {
            let xl = &self.xl;
            let (mean, inv) = col_stats(xl, b, gp, th);
            let step = self.rng;
            self.rng += 1;
            let per = b.div_ceil(th).max(1);
            std::thread::scope(|s| {
                for (k, (out, mask)) in self.xin.chunks_mut(per * gp).zip(self.mask.chunks_mut(per * gp)).enumerate() {
                    let (mean, inv) = (&mean, &inv);
                    s.spawn(move || {
                        for r in 0..out.len() / gp {
                            let row = k * per + r;
                            for j in 0..gp {
                                let keep = (splitmix(step ^ ((row as u64) << 32) ^ j as u64) >> 63) as u8;
                                mask[r * gp + j] = keep;
                                let v = (xl[row * gp + j] - mean[j]) * inv[j];
                                out[r * gp + j] = if keep == 1 { 2.0 * v } else { 0.0 };
                            }
                        }
                    });
                }
            });
        }
        t.elementwise += t0.elapsed().as_secs_f64();

        // forward products: three input layers, then the decoder's output layer
        let t0 = Instant::now();
        gemm(false, false, b, h, g, 1.0, &self.xn, &self.w_z, 0.0, &mut self.h_z);
        gemm(false, false, b, h, gp, 1.0, &self.xin, &self.w_p, 0.0, &mut self.h_p);
        gemm(false, false, b, h, gp, 1.0, &self.xin, &self.w_e, 0.0, &mut self.h_e);
        for v in self.h_z.iter_mut().chain(self.h_p.iter_mut()).chain(self.h_e.iter_mut()) {
            *v = softplus(*v);
        }
        // the decoder's hidden layer stands in for z -> 512 (small): reuse h_z's values
        self.h_d.copy_from_slice(&self.h_z);
        gemm(false, false, b, g, h, 1.0, &self.h_d, &self.w_d, 0.0, &mut self.logits);
        t.gemm += t0.elapsed().as_secs_f64();

        // the softmax, the likelihood for y = 0 and y = 1, the empties' Poisson term, and their
        // gradient with respect to the logits
        let t0 = Instant::now();
        {
            let (lg, alpha) = (&self.lgx1, 0.05f32);
            let logits = &self.logits;
            par_rows(&mut self.dlogits, g, th, |r0, out| {
                for (r, drow) in out.chunks_mut(g).enumerate() {
                    let row = &logits[(r0 + r) * g..(r0 + r + 1) * g];
                    let xr = &x[(r0 + r) * g..(r0 + r + 1) * g];
                    let lgr = &lg[(r0 + r) * g..(r0 + r + 1) * g];
                    let mx = row.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
                    let mut z = 0.0f32;
                    for (d, &l) in drow.iter_mut().zip(row) {
                        *d = (l - mx).exp();
                        z += *d;
                    }
                    let (d_cell, d_empty, eps) = (2000.0f32, 50.0f32, 1.0f32);
                    let mut lp = 0.0f32;
                    let mut dot = 0.0f32;
                    for j in 0..g {
                        let chi = drow[j] / z;
                        let lam = d_empty * 1e-4 * eps + 1e-10;
                        let mut dchi = 0.0f32;
                        for y in 0..2 {
                            let mu = y as f32 * eps * d_cell * chi + 1e-10;
                            let mean = mu + lam;
                            let a = mean * mean * alpha / (mu * mu);
                            let r_ = 1.0 / a;
                            let xv = xr[j];
                            let lr = (r_ / (r_ + mean)).ln();
                            // the lgamma and digamma differences vanish exactly where the count is 0
                            // (most of the matrix): computed only for the stored counts
                            let (dl, dd) = if xv > 0.0 { (lgamma(xv + r_) - lgamma(r_) - lgr[j] + xv * (mean / (r_ + mean)).ln(), digamma(xv + r_) - digamma(r_)) } else { (0.0, 0.0) };
                            let l = dl + r_ * lr;
                            lp += l;
                            // d/dmean and d/dr of the NB log density, chained to chi through mu
                            let dmean = xv / mean - (xv + r_) / (r_ + mean);
                            let dr = dd + lr + (mean - xv) / (r_ + mean);
                            let dmu = dmean + dr * (-2.0 * r_ / mean + 2.0 * r_ / mu);
                            dchi += dmu * y as f32 * eps * d_cell;
                        }
                        lp += if xr[j] > 0.0 { xr[j] * lam.ln() - lgr[j] } else { 0.0 } - lam;
                        drow[j] = dchi;
                        dot += dchi * chi;
                    }
                    for j in 0..g {
                        let chi = (row[j] - mx).exp() / z;
                        drow[j] = chi * (drow[j] - dot);
                    }
                    std::hint::black_box(lp);
                }
            });
        }
        t.elementwise += t0.elapsed().as_secs_f64();

        // backward products
        let t0 = Instant::now();
        let gw = &mut self.grads;
        // decoder: dW_d = h_d' dlogits (H x G), dh = dlogits W_d' (B x H)
        gemm(true, false, h, g, b, 1.0, &self.h_d, &self.dlogits, 0.0, &mut gw[3]);
        gemm(false, true, b, h, g, 1.0, &self.dlogits, &self.w_d, 0.0, &mut self.dh);
        // input layers' weight gradients: x' dh (G' x H)
        gemm(true, false, g, h, b, 1.0, &self.xn, &self.dh, 0.0, &mut gw[0]);
        gemm(true, false, gp, h, b, 1.0, &self.xin, &self.dh, 0.0, &mut gw[1]);
        gemm(true, false, gp, h, b, 1.0, &self.xin, &self.dh, 0.0, &mut gw[2]);
        // the gradient into batchnorm0's output through layer1 and eps_network
        gemm(false, true, b, gp, h, 1.0, &self.dh, &self.w_p, 0.0, &mut self.dxin);
        gemm(false, true, b, gp, h, 1.0, &self.dh, &self.w_e, 1.0, &mut self.dxin);
        t.gemm += t0.elapsed().as_secs_f64();

        // batchnorm0's backward (column sums) into its G-long scale and shift gradients
        let t0 = Instant::now();
        {
            let (dxin, mask, xl) = (&self.dxin, &self.mask, &self.xl);
            let gv = &mut self.grads[4];
            let (scale, shift) = gv.split_at_mut(g);
            let per = g.div_ceil(th).max(1);
            std::thread::scope(|s| {
                for (k, (sc, sh)) in scale.chunks_mut(per).zip(shift[..g].chunks_mut(per)).enumerate() {
                    s.spawn(move || {
                        for r in 0..b {
                            for jj in 0..sc.len() {
                                let j = 4 + k * per + jj;
                                let d = dxin[r * gp + j] * mask[r * gp + j] as f32;
                                sc[jj] += d * xl[r * gp + j];
                                sh[jj] += d;
                            }
                        }
                    });
                }
            });
        }
        t.elementwise += t0.elapsed().as_secs_f64();

        // ClippedAdam: each parameter's gradient clipped to norm 10, then the update
        let t0 = Instant::now();
        let lr = 1e-4f32;
        let (b1, b2) = (0.9f32, 0.999f32);
        let params: [&mut Vec<f32>; 5] = [&mut self.w_z, &mut self.w_p, &mut self.w_e, &mut self.w_d, &mut self.vecs];
        for (k, p) in params.into_iter().enumerate() {
            let gk = &mut self.grads[k];
            let norm = par_sum_sq(gk, th).sqrt();
            let clip = if norm > 10.0 { 10.0 / norm } else { 1.0 };
            let (m1, m2) = (&mut self.m1[k], &mut self.m2[k]);
            let n = p.len();
            let per = n.div_ceil(th).max(1);
            std::thread::scope(|s| {
                for (((pc, gc), m1c), m2c) in p.chunks_mut(per).zip(gk.chunks_mut(per)).zip(m1.chunks_mut(per)).zip(m2.chunks_mut(per)) {
                    s.spawn(move || {
                        for i in 0..pc.len() {
                            let gr = gc[i] * clip;
                            m1c[i] = b1 * m1c[i] + (1.0 - b1) * gr;
                            m2c[i] = b2 * m2c[i] + (1.0 - b2) * gr * gr;
                            pc[i] -= lr * m1c[i] / (m2c[i].sqrt() + 1e-8);
                            gc[i] = 0.0;
                        }
                    });
                }
            });
        }
        t.adam += t0.elapsed().as_secs_f64();
        t.steps += 1;
    }
}

/// Whether `sgemm` gives the same bits with `threads` threads as with one, on the decoder's
/// product at this shape (OpenBLAS splits the output, not the inner dimension, so it should).
pub fn sgemm_threads_identical(shape: Shape, threads: usize) -> bool {
    let Shape { g, b, h, .. } = shape;
    let a: Vec<f32> = (0..b * h).map(|i| ((i * 2_654_435_761) % 1000) as f32 / 1000.0 - 0.5).collect();
    let w: Vec<f32> = (0..h * g).map(|i| ((i * 40_503) % 997) as f32 / 997.0 - 0.5).collect();
    let mut c1 = vec![0.0f32; b * g];
    let mut cn = vec![0.0f32; b * g];
    let before = blas_threads();
    set_blas_threads(1);
    gemm(false, false, b, g, h, 1.0, &a, &w, 0.0, &mut c1);
    set_blas_threads(threads);
    gemm(false, false, b, g, h, 1.0, &a, &w, 0.0, &mut cn);
    let mut d1 = vec![0.0f32; h * g];
    let mut dn = vec![0.0f32; h * g];
    set_blas_threads(1);
    gemm(true, false, h, g, b, 1.0, &a, &c1, 0.0, &mut d1);
    set_blas_threads(threads);
    gemm(true, false, h, g, b, 1.0, &a, &c1, 0.0, &mut dn);
    set_blas_threads(before);
    c1.iter().zip(&cn).all(|(x, y)| x.to_bits() == y.to_bits()) && d1.iter().zip(&dn).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gemm_is_row_major() {
        // A (2 x 3), B (3 x 2): C = A B, and the transposed forms
        let a = [1.0f32, 2.0, 3.0, 4.0, 5.0, 6.0];
        let b = [7.0f32, 8.0, 9.0, 10.0, 11.0, 12.0];
        let mut c = [0.0f32; 4];
        gemm(false, false, 2, 2, 3, 1.0, &a, &b, 0.0, &mut c);
        assert_eq!(c, [58.0, 64.0, 139.0, 154.0]);
        // A' (3 x 2) times A (2 x 3) gives 3 x 3
        let mut d = [0.0f32; 9];
        gemm(true, false, 3, 3, 2, 1.0, &a, &a, 0.0, &mut d);
        assert_eq!(d, [17.0, 22.0, 27.0, 22.0, 29.0, 36.0, 27.0, 36.0, 45.0]);
        // A (2 x 3) times B' with B stored 2 x 3: A A' = 2 x 2
        let mut e = [1.0f32; 4];
        gemm(false, true, 2, 2, 3, 1.0, &a, &a, 1.0, &mut e);
        assert_eq!(e, [15.0, 33.0, 33.0, 78.0]);
    }

    #[test]
    fn special_functions() {
        for (x, lg) in [(1.0f32, 0.0f64), (2.0, 0.0), (0.5, 0.572_364_942_924_700_1), (10.0, 12.801_827_480_081_469), (1e-3, 6.907_178_885_383_854), (123.4, 469.336_097_442_190_6)] {
            assert!((lgamma(x) as f64 - lg).abs() <= 1e-5 * lg.abs().max(1.0), "lgamma({x})");
        }
        for (x, dg) in [(1.0f32, -0.577_215_664_901_532_9f64), (0.5, -1.963_510_026_021_423_5), (10.0, 2.251_752_589_066_721), (1e-2, -100.560_885_457_869_83)] {
            assert!((digamma(x) as f64 - dg).abs() <= 1e-5 * dg.abs().max(1.0), "digamma({x})");
        }
    }

    #[test]
    fn batching_follows_cellbender() {
        // sc109: 15,662 droplets analysed -> 204 training droplets and 51 empties a batch, about
        // 14,096 in training: 70 batches (M48's instrumented run took 69 a epoch, its random 90 %
        // having drawn fewer)
        let s = Shape::of(24_181, 15_662);
        assert_eq!((s.b, s.batches), (255, 70));
        // a small sample: batch int(0.9 N / 2) = 172, so 137 + 34
        let s = Shape::of(529, 383);
        assert_eq!((s.b, s.batches), (171, 3));
        assert_eq!(s.params(), 4 * 529 * 512 + 6 * 529);
    }

    #[test]
    fn a_step_runs() {
        let shape = Shape { g: 50, b: 12, h: 16, batches: 1 };
        let x: Vec<f32> = (0..shape.b * shape.g).map(|i| (i % 7 == 0) as u8 as f32 * (i % 5) as f32).collect();
        let mut p = Probe::new(shape, 3);
        let mut t = StepTimes::default();
        p.step(&x, &mut t);
        p.step(&x, &mut t);
        assert_eq!(t.steps, 2);
        assert!(p.w_d.iter().all(|v| v.is_finite()) && p.w_p.iter().all(|v| v.is_finite()));
    }
}
