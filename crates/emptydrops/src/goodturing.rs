//! edgeR 4.8.2's simple Good–Turing estimator (Gale and Sampson, 1995): `goodTuring` (R/goodTuring.R)
//! with the C `good_turing` it calls (src/good_turing.c), and `goodTuringProportions` (R1, docs/PLAN.md E1
//! step 2).
//!
//! The C code is ported statement by statement, with its integer arithmetic (`int` products and the
//! conversions to `double` where C makes them) and glibc's `log` and `exp`. edgeR is compiled with
//! `-march=nocona -O2` (the env's Makeconf), so no multiply-add is fused: every operation rounds on its own,
//! as here.

use rcompat::libm::{exp, log};

/// `goodTuring(x, conf = 1.96)`'s result.
#[derive(Debug, Clone, PartialEq)]
pub struct GoodTuring {
    /// `count`: the distinct positive counts, increasing (`r`).
    pub count: Vec<i32>,
    /// `n`: how many genes have each count.
    pub n: Vec<i32>,
    /// `n0`: how many genes have a zero count.
    pub n0: i32,
    /// `P0`: the proportion of unseen genes, `n[1] / N` if the smallest count is 1, else 0.
    pub p0: f64,
    /// `proportion`: the smoothed proportion of a gene with each count.
    pub proportion: Vec<f64>,
}

/// `goodTuring(x)`: the frequencies of frequencies, then the C estimator. `x` is `as.integer`'d by R; here
/// it is already integral (the ambient profile's row sums).
///
/// R takes one of two routes (`tabulate` when `max(x) < length(x)`, else `sort(unique(x))` and `match`);
/// both give the distinct positive counts in increasing order with their frequencies, and `n0`.
pub fn good_turing(x: &[i32], conf: f64) -> GoodTuring {
    let mut sorted: Vec<i32> = x.to_vec();
    sorted.sort_unstable();
    let (mut count, mut n, mut n0) = (Vec::new(), Vec::new(), 0i32);
    for v in sorted {
        if v == 0 {
            n0 += 1;
        } else if count.last() == Some(&v) {
            *n.last_mut().unwrap() += 1;
        } else {
            count.push(v);
            n.push(1);
        }
    }
    let (p0, proportion) = good_turing_c(&count, &n, conf);
    GoodTuring { count, n, n0, p0, proportion }
}

/// `good_turing(Obs, Freq, nrows, conf, pzero, out)`.
fn good_turing_c(obs: &[i32], freq: &[i32], conf: f64) -> (f64, Vec<f64>) {
    let nrows = obs.len();
    let mut big_n: f64 = 0.0;
    let (mut xys, mut mean_x, mut mean_y, mut xsquares) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let log_obs: Vec<f64> = obs.iter().map(|&o| log(o as f64)).collect();
    let last = nrows.wrapping_sub(1);

    for i in 0..nrows {
        // bigN += Obs[i] * Freq[i]: an int product, then converted
        big_n += obs[i].wrapping_mul(freq[i]) as f64;
        let x = if i == 0 { 0 } else { obs[i - 1] };
        let log_o = log_obs[i];
        let xx = if i == last { 2 * (obs[i] - x) } else { obs[i + 1] - x };
        let log_z = log((2 * freq[i]) as f64) - log(xx as f64);
        mean_x += log_o;
        mean_y += log_z;
        xys += log_o * log_z;
        xsquares += log_o * log_o;
    }

    let nr = nrows as i32 as f64;
    mean_x /= nr;
    mean_y /= nr;
    xys -= mean_x * mean_y * nr;
    xsquares -= mean_x * mean_x * nr;

    let slope = xys / xsquares;

    let pzero = if nrows == 0 || obs[0] != 1 { 0.0 } else { freq[0] as f64 / big_n };

    let mut out = vec![0.0f64; nrows];
    let mut big_nprime: f64 = 0.0;
    let mut indiff_vals_seen = false;
    for i in 0..nrows {
        let next_obs = obs[i] + 1;
        let y = next_obs as f64 * exp(slope * (log(next_obs as f64) - log_obs[i]));
        if i == last || obs[i + 1] != next_obs {
            indiff_vals_seen = true;
        }
        if !indiff_vals_seen {
            let x = next_obs as f64 * freq[i + 1] as f64 / freq[i] as f64;
            if (x - y).abs() <= conf * x * (1.0 / freq[i + 1] as f64 + 1.0 / freq[i] as f64).sqrt() {
                indiff_vals_seen = true;
            } else {
                out[i] = x;
            }
        }
        if indiff_vals_seen {
            out[i] = y;
        }
        big_nprime += out[i] * freq[i] as f64;
    }

    let factor = (1.0 - pzero) / big_nprime;
    for v in out.iter_mut() {
        *v *= factor;
    }
    (pzero, out)
}

/// `goodTuringProportions(counts)` for one library: zero counts get `P0 / n0`, the others the proportion of
/// their count.
pub fn good_turing_proportions(counts: &[i32], gt: &GoodTuring) -> Vec<f64> {
    let p0 = gt.p0 / gt.n0 as f64;
    counts
        .iter()
        .map(|&c| {
            if c == 0 {
                p0
            } else {
                // match(z, g$count): every positive count is in `count`
                let k = gt.count.binary_search(&c).expect("a positive count missing from goodTuring's counts");
                gt.proportion[k]
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frequencies_of_frequencies() {
        let g = good_turing(&[0, 1, 1, 2, 0, 5, 1, 2, 0], 1.96);
        assert_eq!(g.count, vec![1, 2, 5]);
        assert_eq!(g.n, vec![3, 2, 1]);
        assert_eq!(g.n0, 3);
        // P0 = n[1] / N, N = 1*3 + 2*2 + 5*1
        assert_eq!(g.p0, 3.0 / 12.0);
        let p = good_turing_proportions(&[0, 1, 2, 5], &g);
        assert_eq!(p[0], g.p0 / 3.0);
        assert_eq!(&p[1..], &g.proportion[..]);
        // no singletons: P0 is 0
        assert_eq!(good_turing(&[0, 2, 2, 3], 1.96).p0, 0.0);
    }
}
