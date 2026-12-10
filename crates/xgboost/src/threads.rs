//! Two kinds of threads, kept apart:
//! - **xgboost's** (`Params::threads`, `--xgb-threads`): OpenMP's static schedule as libgomp splits a loop
//!   (`common::ParallelFor` with `Sched::Static()`: `schedule(static)` without a chunk): thread `t` of
//!   `n_threads` takes the contiguous range of `q = n / T` iterations, plus one for the first `n % T`
//!   threads. xgboost's reductions sum per thread over these ranges, then across threads in thread order,
//!   so their results depend on the thread count, which [`static_ranges`] reproduces on any number of
//!   threads of the port's own.
//! - **The port's own** (`jobs`, `--threads`): work whose result does not depend on how it is split (each
//!   row, each feature's scan, each cross-validation fold), run on up to `jobs` threads by [`for_each_mut`]
//!   and [`for_chunks_mut`]. No sum, and no order of a sum, changes with `jobs`.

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

/// Calls `f(i, &mut items[i], share)` for every item, on up to `jobs` threads: the items are split into
/// contiguous groups, one thread each, and `share` is the item's part of `jobs` (at least 1), for work of
/// its own. Sequential when `jobs <= 1` or there is one item.
pub fn for_each_mut<T: Send>(items: &mut [T], jobs: usize, f: impl Fn(usize, &mut T, usize) + Sync) {
    let n = items.len();
    let jobs = jobs.max(1);
    if jobs == 1 || n <= 1 {
        for (i, it) in items.iter_mut().enumerate() {
            f(i, it, jobs);
        }
        return;
    }
    let groups = static_ranges(n, jobs.min(n));
    // each item's share of the threads: all of them split over the items when there are more threads
    let share = |i: usize| if jobs > n { jobs / n + usize::from(i < jobs % n) } else { 1 };
    let f = &f;
    std::thread::scope(|s| {
        let mut rest = items;
        let mut handles = Vec::new();
        for g in groups {
            let (mine, tail) = rest.split_at_mut(g.len());
            rest = tail;
            handles.push(s.spawn(move || {
                for (k, it) in mine.iter_mut().enumerate() {
                    let i = g.start + k;
                    f(i, it, share(i));
                }
            }));
        }
        for h in handles {
            if let Err(e) = h.join() {
                std::panic::resume_unwind(e);
            }
        }
    });
}

/// Calls `f(start, chunk)` on contiguous chunks of `data` of at least `min_len` items, on up to `jobs`
/// threads; sequential (one chunk) when `jobs <= 1` or `data` is short.
pub fn for_chunks_mut<T: Send>(data: &mut [T], jobs: usize, min_len: usize, f: impl Fn(usize, &mut [T]) + Sync) {
    let n = data.len();
    let chunks = jobs.max(1).min(n / min_len.max(1)).max(1);
    if chunks == 1 {
        f(0, data);
        return;
    }
    let f = &f;
    std::thread::scope(|s| {
        let mut rest = data;
        for r in static_ranges(n, chunks) {
            let (mine, tail) = rest.split_at_mut(r.len());
            rest = tail;
            s.spawn(move || f(r.start, mine));
        }
    });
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

    #[test]
    fn each_item_once_with_its_share() {
        for n in [0, 1, 2, 5, 9] {
            for jobs in [1, 2, 3, 5, 8, 32] {
                let mut v: Vec<(usize, usize, usize)> = vec![(usize::MAX, 0, 0); n];
                for_each_mut(&mut v, jobs, |i, x, share| {
                    x.0 = i;
                    x.1 += 1;
                    x.2 = share;
                });
                for (i, x) in v.iter().enumerate() {
                    assert_eq!((x.0, x.1), (i, 1));
                    assert!(x.2 >= 1);
                }
                if n > 0 && jobs > 1 {
                    assert_eq!(v.iter().map(|x| x.2).sum::<usize>(), jobs.max(n));
                }
                let mut w = vec![0usize; n * 100];
                for_chunks_mut(&mut w, jobs, 7, |start, c| {
                    for (k, x) in c.iter_mut().enumerate() {
                        *x += start + k + 1;
                    }
                });
                assert!(w.iter().enumerate().all(|(i, &x)| x == i + 1));
            }
        }
    }
}
