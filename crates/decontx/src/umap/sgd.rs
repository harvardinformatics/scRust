//! U6: uwot 0.2.5's `optimize_layout_r` as `umap()` calls it for decontX (`method = "umap"`, `batch = FALSE`,
//! `n_threads = 0`, `rng_type = "pcg"`, `move_other = TRUE`, `initial_alpha = 1`, `negative_sample_rate = 5`,
//! `gamma = 1`, `approx_pow = FALSE`), statement by statement (`src/r_uwot.cpp`, `src/rng.h` and
//! `inst/include/uwot/{epoch,sampler,update,gradient,optimize}.h`):
//!
//! - the coordinates, the epochs per sample, `a`, `b`, `gamma` and the rates are `float`; where the C++ mixes a
//!   `double` constant in (`1.0`, `0.001`, `2.0`), the expression is evaluated in `double` and stored as
//!   `float`, as there; `std::pow(float, float)` is glibc's `powf`;
//! - serial (`n_threads = 0`): one `EdgeWorker` call per epoch over every edge in the graph's order, with one
//!   `pcg32` seeded from `pcg_factory`'s `seed1` (one `R::runif` when the worker is made, one more at each
//!   epoch's start) and the number of edges (`create(end)`), drawing the negative samples with
//!   `bounded_rand`;
//! - the tail embedding is the head embedding (`Coords` with no tail), so an attractive step moves both ends.

use rcompat::pcg::Pcg32;
use rcompat::rng::RRng;

/// `default_increment<uint64_t>` (`pcg32.seed(s)` keeps the default stream) as the stream `Pcg32::new` takes.
const DEFAULT_STREAM: u64 = 1442695040888963407 >> 1;

mod sys {
    extern "C" {
        pub fn powf(x: f32, y: f32) -> f32;
    }
}

#[inline]
fn powf(x: f32, y: f32) -> f32 {
    // SAFETY: a pure C math function of two floats.
    unsafe { sys::powf(x, y) }
}

/// `random32()`: `(uint32_t)(R::runif(0, 1) * (double)UINT32_MAX)`.
fn random32(rng: &mut RRng) -> u32 {
    (rng.runif(0.0, 1.0) * u32::MAX as f64) as u32
}

/// `pcg32::operator()(upper_bound)`: `bounded_rand`.
fn bounded(g: &mut Pcg32, ub: u32) -> u32 {
    let threshold = 0u32.wrapping_sub(ub) % ub;
    loop {
        let r = g.next_u32();
        if r >= threshold {
            return r % ub;
        }
    }
}

/// `std::clamp(v, -4, 4)`.
#[inline]
fn clamp4(v: f32) -> f32 {
    if v < -4.0 {
        -4.0
    } else if 4.0 < v {
        4.0
    } else {
        v
    }
}

/// The layout's inputs: the graph's edges (`positive_head = V@i`, `positive_tail` = each entry's column), the
/// epochs per sample, `a` and `b`.
pub struct Graph<'a> {
    pub head: &'a [u32],
    pub tail: &'a [u32],
    pub epochs_per_sample: &'a [f64],
}

/// `optimize_layout_r(head_embedding, ...)`: `embedding` is `2 x n` column-major (`t(init)`), as R passes it;
/// returns the optimized embedding, `2 x n`, as `double` from `float`. Draws `1 + n_epochs` uniforms from `rng`.
pub fn optimize_layout(embedding: &[f64], n: usize, g: &Graph, n_epochs: u32, a: f64, b: f64, rng: &mut RRng) -> Vec<f64> {
    let ndim = embedding.len() / n;
    let mut emb: Vec<f32> = embedding.iter().map(|&v| v as f32).collect();
    let (a, b, gamma) = (a as f32, b as f32, 1.0f32);
    let a_b_m2 = (-2.0 * a as f64 * b as f64) as f32;
    let gamma_b_2 = (2.0 * gamma as f64 * b as f64) as f32;
    let initial_alpha = 1.0f32;
    let mut alpha = initial_alpha;
    // the sampler
    let eps: Vec<f32> = g.epochs_per_sample.iter().map(|&v| v as f32).collect();
    let nsr = (1.0 / 5.0f32 as f64) as f32;
    let mut next_sample = eps.clone();
    let epn: Vec<f32> = eps.iter().map(|&e| e * nsr).collect();
    let mut next_neg = epn.clone();
    let n_items = g.head.len();
    let dist_eps = f32::EPSILON;
    // pcg_factory(n_threads): seed1 = random32()
    let mut seed1 = random32(rng);
    let mut disp = vec![0.0f32; ndim];
    for epoch in 0..n_epochs as usize {
        // epoch_begin: rng_factory.reseed()
        seed1 = random32(rng);
        // worker(0, n_items, 0): prng = rng_factory.create(end)
        let seed = ((seed1 as u64) << 32) | (n_items as u32 as u64);
        let mut prng = Pcg32::new(seed, DEFAULT_STREAM);
        let ef = epoch as f32;
        for edge in 0..n_items {
            if !(next_sample[edge] <= ef) {
                continue;
            }
            let dj = ndim * g.head[edge] as usize;
            let dk = ndim * g.tail[edge] as usize;
            // update_attract
            let mut d2 = 0.0f32;
            for d in 0..ndim {
                let diff = emb[dj + d] - emb[dk + d];
                disp[d] = diff;
                d2 += diff * diff;
            }
            let d2 = if dist_eps < d2 { d2 } else { dist_eps };
            let pd2b = powf(d2, b);
            let coeff = ((a_b_m2 * pd2b) as f64 / (d2 as f64 * ((a * pd2b) as f64 + 1.0))) as f32;
            for d in 0..ndim {
                let gd = clamp4(coeff * disp[d]);
                let update_d = alpha * gd;
                emb[dj + d] += update_d;
                emb[d + dk] += -update_d;
            }
            // negative samples
            let n_neg = ((ef - next_neg[edge]) / epn[edge]) as usize;
            for _ in 0..n_neg {
                let dkn = bounded(&mut prng, n as u32) as usize * ndim;
                if dj == dkn {
                    continue;
                }
                let mut d2 = 0.0f32;
                for d in 0..ndim {
                    let diff = emb[dj + d] - emb[dkn + d];
                    disp[d] = diff;
                    d2 += diff * diff;
                }
                let d2 = if dist_eps < d2 { d2 } else { dist_eps };
                let coeff = (gamma_b_2 as f64 / ((0.001 + d2 as f64) * ((a * powf(d2, b)) as f64 + 1.0))) as f32;
                for d in 0..ndim {
                    let gd = clamp4(coeff * disp[d]);
                    emb[dj + d] += alpha * gd;
                }
            }
            // next_sample
            next_sample[edge] += eps[edge];
            next_neg[edge] += n_neg as f32 * epn[edge];
        }
        // epoch_end: alpha = linear_decay(initial_alpha, epoch, n_epochs)
        alpha = (initial_alpha as f64 * (1.0 - (epoch as f32 / n_epochs as f32) as f64)) as f32;
    }
    let _ = seed1;
    emb.iter().map(|&v| v as f64).collect()
}
