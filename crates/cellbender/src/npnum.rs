//! The numpy 1.21.6 and scipy 1.7.3 numerics CellBender's priors use, in their exact order of operations
//! (docs/PLAN.md H2): pairwise summation and the reductions built on it (`sum`, `mean`, `median`, `std`),
//! `cumsum`, `linspace`, `logspace`, `arange` with a float step, `histogram` with a number of bins, and
//! scipy's one-dimensional `gaussian_kde` with Scott's bandwidth.
//!
//! Sources: numpy v1.21.6 `numpy/core/src/umath/loops_utils.h.src` (`pairwise_sum`),
//! `numpy/core/src/umath/ufunc_object.c` (a reduction starts from the identity), `numpy/core/_methods.py`
//! (`_mean`, `_var`), `numpy/lib/function_base.py` (`median`, `average`, `cov`),
//! `numpy/core/function_base.py` (`linspace`, `logspace`), `numpy/core/src/multiarray/arraytypes.c.src`
//! (`DOUBLE_fill`, which `arange` uses), `numpy/lib/histograms.py`; scipy v1.7.3 `scipy/stats/kde.py` and
//! `scipy/stats/_stats.pyx` (`gaussian_kernel_estimate`). numpy and scipy: BSD-3-Clause.
//!
//! `log` and `exp` are numpy's own AVX512F kernels ([`crate::npmath`]). `log10`, `pow` and the KDE's `exp`
//! are the C library's in CellBender's image (glibc 2.27, correctly rounded); here they are the host's libm
//! (glibc 2.28, within 0.52 ulp). M49 found no output that depends on the difference (39 samples).

use crate::npmath::{np_exp, np_log};

/// numpy's buffer size: a reduction runs its inner loop on chunks of this many elements.
pub const BUFSIZE: usize = 8192;
const PW_BLOCKSIZE: usize = 128;

/// `pairwise_sum_DOUBLE`.
pub fn pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for &v in a {
            res += v;
        }
        res
    } else if n <= PW_BLOCKSIZE {
        let mut r = [0f64; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
    }
}

/// `np.add.reduce` of a contiguous float64 array: the identity, plus the pairwise sum of each chunk of
/// [`BUFSIZE`] elements in turn (the reduction's inner loop runs on buffer-sized chunks even without a cast;
/// M49 found this on sscovelli's `d_std`, whose 20,000-odd values sum differently in one call).
pub fn sum_f64(a: &[f64]) -> f64 {
    let mut out = 0.0;
    for c in a.chunks(BUFSIZE) {
        out += pairwise_sum(c);
    }
    out
}

/// `np.add.reduce(a, dtype=float64)` of an int64 array: cast in buffers of [`BUFSIZE`], each added in turn.
pub fn sum_i64_as_f64(a: &[i64]) -> f64 {
    let mut out = 0.0;
    let mut buf = Vec::with_capacity(BUFSIZE.min(a.len()));
    for chunk in a.chunks(BUFSIZE) {
        buf.clear();
        buf.extend(chunk.iter().map(|&v| v as f64));
        out += pairwise_sum(&buf);
    }
    out
}

/// `np.mean` of a float64 array.
pub fn mean_f64(a: &[f64]) -> f64 {
    sum_f64(a) / a.len() as f64
}

/// `np.mean` of an int64 array (summed as float64).
pub fn mean_i64(a: &[i64]) -> f64 {
    sum_i64_as_f64(a) / a.len() as f64
}

/// `np.median` of an int64 array: the middle order statistic, or the float64 mean of the two middle ones.
pub fn median_i64(a: &[i64]) -> f64 {
    let mut s = a.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        mean_i64(&s[n / 2..n / 2 + 1])
    } else {
        mean_i64(&s[n / 2 - 1..n / 2 + 1])
    }
}

/// `np.std` (ddof 0) of a float64 array: `sqrt(sum((x - mean)^2) / n)`.
pub fn std_f64(a: &[f64]) -> f64 {
    let n = a.len() as f64;
    let m = sum_f64(a) / n;
    let sq: Vec<f64> = a.iter().map(|&x| {
        let d = x - m;
        d * d
    }).collect();
    (sum_f64(&sq) / n).sqrt()
}

/// `np.cumsum` of float32 values (sequential, in float32).
pub fn cumsum_f32(a: &[f32]) -> Vec<f32> {
    let mut acc = 0f32;
    a.iter().map(|&v| {
        acc += v;
        acc
    }).collect()
}

/// `np.cumsum` of float64 values.
pub fn cumsum_f64(a: &[f64]) -> Vec<f64> {
    let mut acc = 0f64;
    a.iter().map(|&v| {
        acc += v;
        acc
    }).collect()
}

/// `np.linspace(start, stop, num)` (endpoint, float64): `i * step + start`, the last set to `stop`.
pub fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    let div = num.saturating_sub(1);
    let delta = stop - start;
    let mut y: Vec<f64> = (0..num).map(|i| i as f64).collect();
    if div > 0 {
        let step = delta / div as f64;
        if step == 0.0 {
            for v in y.iter_mut() {
                *v = *v / div as f64 * delta;
            }
        } else {
            for v in y.iter_mut() {
                *v *= step;
            }
        }
    } else {
        for v in y.iter_mut() {
            *v *= delta;
        }
    }
    for v in y.iter_mut() {
        *v += start;
    }
    if num > 1 {
        y[num - 1] = stop;
    }
    y
}

/// `np.logspace(start, stop, num)` (base 10): `power(10, linspace(...))`.
pub fn logspace10(start: f64, stop: f64, num: usize) -> Vec<f64> {
    linspace(start, stop, num).into_iter().map(|y| 10f64.powf(y)).collect()
}

/// `np.arange(start, stop, step)` for float64: `ceil((stop - start) / step)` values; the first is `start`, the
/// second `start + step`, and `DOUBLE_fill` makes the rest `start + i * ((start + step) - start)`.
pub fn arange_f64(start: f64, stop: f64, step: f64) -> Vec<f64> {
    let len = ((stop - start) / step).ceil();
    if !(len > 0.0) {
        return Vec::new();
    }
    let len = len as usize;
    let mut out = Vec::with_capacity(len);
    out.push(start);
    if len > 1 {
        let second = start + step;
        out.push(second);
        let delta = second - start;
        for i in 2..len {
            out.push(start + i as f64 * delta);
        }
    }
    out
}

/// `np.histogram(a, bins)` with an integer number of bins and no range: the counts and the edges.
pub fn histogram(a: &[f64], bins: usize) -> (Vec<i64>, Vec<f64>) {
    let (mut first, mut last) = (f64::INFINITY, f64::NEG_INFINITY);
    for &v in a {
        if v < first {
            first = v;
        }
        if v > last {
            last = v;
        }
    }
    if a.is_empty() {
        first = 0.0;
        last = 1.0;
    }
    if first == last {
        first -= 0.5;
        last += 0.5;
    }
    let edges = linspace(first, last, bins + 1);
    let norm = bins as f64 / (last - first);
    let mut n = vec![0i64; bins];
    for &x in a {
        if !(x >= first && x <= last) {
            continue;
        }
        let f = (x - first) * norm;
        let mut idx = f as i64;
        if idx == bins as i64 {
            idx -= 1;
        }
        if x < edges[idx as usize] {
            idx -= 1;
        }
        if x >= edges[idx as usize + 1] && idx != bins as i64 - 1 {
            idx += 1;
        }
        n[idx as usize] += 1;
    }
    (n, edges)
}

/// `np.log` of int64 values (cast to float64), numpy's AVX512F kernel.
pub fn log_i64(a: &[i64]) -> Vec<f64> {
    a.iter().map(|&v| np_log(v as f64)).collect()
}

/// scipy's `gaussian_kde(dataset).evaluate(x)` in one dimension, default (Scott's) bandwidth.
///
/// `cov` uses `np.dot` of two rows, which numpy hands to BLAS's `ddot`; here it is a sequential sum, which
/// may differ from the kernel's order in the last bits of the bandwidth.
pub fn gaussian_kde_1d(dataset: &[f64], x: &[f64]) -> Vec<f64> {
    let n = dataset.len();
    let w = vec![1.0 / n as f64; n];
    // neff = 1 / sum(w**2)
    let w2: Vec<f64> = w.iter().map(|&v| v * v).collect();
    let neff = 1.0 / sum_f64(&w2);
    // scotts_factor: power(neff, -1/(d + 4))
    let factor = neff.powf(-1.0 / 5.0);
    // np.cov(dataset, rowvar=1, bias=False, aweights=w): average(X, weights=w, returned=True)
    let scl = sum_f64(&w);
    let xw: Vec<f64> = dataset.iter().zip(&w).map(|(&a, &b)| a * b).collect();
    let avg = sum_f64(&xw) / scl;
    let w_sum = scl;
    let ww: Vec<f64> = w.iter().map(|&v| v * v).collect();
    let fact = w_sum - 1.0 * sum_f64(&ww) / w_sum;
    let xc: Vec<f64> = dataset.iter().map(|&v| v - avg).collect();
    let mut dot = 0.0;
    for i in 0..n {
        dot += xc[i] * (xc[i] * w[i]);
    }
    let c = dot * (1.0 / fact);
    let data_inv_cov = 1.0 / c;
    let f2 = factor * factor;
    let inv_cov = data_inv_cov / f2;
    // gaussian_kernel_estimate: whitening = cholesky(precision)
    let whitening = inv_cov.sqrt();
    let points: Vec<f64> = dataset.iter().map(|&v| v * whitening).collect();
    let xi: Vec<f64> = x.iter().map(|&v| v * whitening).collect();
    let norm = (2.0 * std::f64::consts::PI).powf(-0.5) * whitening;
    let mut est = vec![0.0; x.len()];
    for i in 0..n {
        for j in 0..x.len() {
            let r = points[i] - xi[j];
            let arg = 0.0 + r * r;
            let a = (-arg / 2.0).exp() * norm;
            est[j] += w[i] * a;
        }
    }
    est
}

/// `np.exp` of a float64, numpy's AVX512F kernel.
pub fn exp(x: f64) -> f64 {
    np_exp(x)
}

/// `np.log` of a float64, numpy's AVX512F kernel.
pub fn log(x: f64) -> f64 {
    np_log(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairwise_matches_numpy_order() {
        // n = 9: eight accumulators, then one more.
        let a: Vec<f64> = (1..=9).map(|v| v as f64 * 0.1).collect();
        let r = ((0.1 + 0.2) + (0.30000000000000004 + 0.4)) + ((0.5 + 0.6000000000000001) + (0.7000000000000001 + 0.8));
        assert_eq!(pairwise_sum(&a), r + 0.9);
    }

    #[test]
    fn arange_and_linspace() {
        let x = arange_f64(1.99, 5.01, 0.1);
        assert_eq!(x.len(), 31);
        assert_eq!(x[1], 1.99 + 0.1);
        let l = linspace(0.0, 1.0, 5);
        assert_eq!(l, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    }

    #[test]
    fn histogram_edges() {
        let (n, e) = histogram(&[0.0, 1.0, 2.0, 3.0], 3);
        assert_eq!(n, vec![1, 1, 2]);
        assert_eq!(e, vec![0.0, 1.0, 2.0, 3.0]);
    }
}
