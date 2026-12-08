//! OpenMP's static schedule as libgomp splits a loop (`common::ParallelFor` with `Sched::Static()`:
//! `schedule(static)` without a chunk): thread `t` of `n_threads` takes the contiguous range of
//! `q = n / T` iterations, plus one for the first `n % T` threads. xgboost's reductions sum per thread
//! over these ranges, then across threads in thread order, so their results depend on the thread count.

use std::ops::Range;

/// The iterations of each thread, in thread order.
pub fn static_ranges(n: usize, n_threads: usize) -> Vec<Range<usize>> {
    let t = n_threads.max(1);
    let (q, r) = (n / t, n % t);
    (0..t)
        .map(|i| {
            let (len, start) = if i < r { (q + 1, i * (q + 1)) } else { (q, i * q + r) };
            start..start + len
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn covers_in_order() {
        for n in [0, 1, 7, 64, 1763] {
            for t in [1, 2, 3, 8, 112] {
                let r = static_ranges(n, t);
                assert_eq!(r.len(), t);
                let mut next = 0;
                for x in r {
                    assert_eq!(x.start, next);
                    next = x.end;
                }
                assert_eq!(next, n);
            }
        }
    }
}
