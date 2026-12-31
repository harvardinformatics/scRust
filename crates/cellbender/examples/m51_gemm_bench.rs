//! M51: throughput of the model's G-wide products (sc109's sizes) through `par_gemm`'s tiles, repeated, to
//! choose how the port runs them.
//!
//!     m51_gemm_bench [G] [threads] [rows] [repeats]

use std::time::Instant;

use cellbender::probe::{par_gemm, set_blas_threads};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let g: usize = args.first().map_or(24181, |v| v.parse().unwrap());
    let t: usize = args.get(1).map_or(32, |v| v.parse().unwrap());
    let b: usize = args.get(2).map_or(255, |v| v.parse().unwrap());
    let reps: usize = args.get(3).map_or(20, |v| v.parse().unwrap());
    let h = 512usize;
    let gx = g + 4;
    let mut seed = 1u64;
    let mut rnd = |n: usize| -> Vec<f32> {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 40) as f32 / 16_777_216.0) - 0.5
            })
            .collect()
    };
    let x = rnd(b * gx);
    let w = rnd(h * gx);
    let dy_h = rnd(b * h);
    let dy_g = rnd(b * g);
    let hh = rnd(b * h);
    let w_dec = rnd(g * h);
    cellbender::par::set_threads(t);
    set_blas_threads(1);
    cellbender::par::keep_memory();
    let shapes: Vec<(&str, bool, bool, usize, usize, usize, &[f32], &[f32], f32)> = vec![
        ("fwd X W^T (255 x 512, K = G + 4)", false, true, b, h, gx, &x, &w, 0.0),
        ("dW enc dY^T X (512 x (G + 4), K = 255), beta 1", true, false, h, gx, b, &dy_h, &x, 1.0),
        ("dW dec dY^T H (G x 512, K = 255), beta 1", true, false, g, h, b, &dy_g, &hh, 1.0),
        ("dX enc dY W (255 x (G + 4), K = 512)", false, false, b, gx, h, &dy_h, &w, 0.0),
        ("dX dec dY W (255 x 512, K = G)", false, false, b, h, g, &dy_g, &w_dec, 0.0),
    ];
    for (name, ta, tb, m, n, k, a, bb, beta0) in shapes {
        let flops = 2.0 * (m * n * k) as f64;
        for (fresh, beta) in [(true, beta0), (false, beta0), (false, 0.0)] {
            let mut times = Vec::new();
            let mut keep = vec![0.0f32; m * n];
            for _ in 0..reps {
                let mut c = if fresh { vec![0.0f32; m * n] } else { Vec::new() };
                let cc = if fresh { &mut c } else { &mut keep };
                let t0 = Instant::now();
                par_gemm(ta, tb, m, n, k, 1.0, a, bb, beta, cc);
                times.push(t0.elapsed().as_secs_f64());
            }
            times.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let med = times[times.len() / 2];
            println!("{name} [{} output, beta {beta}]: median {:.2} ms ({:.0} GFLOP/s), min {:.2} ms", if fresh { "fresh" } else { "reused" }, med * 1e3, flops / med / 1e9, times[0] * 1e3);
        }
    }
}
