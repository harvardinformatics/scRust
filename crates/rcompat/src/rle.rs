//! `rle()` as R 4.5.3 computes it (src/library/base/R/rle.R), for emptyDrops' runs of equal totals
//! (docs/PLAN.md E1 steps 5 and 6; milestone M28, stage R0):
//!
//! ```r
//! y <- x[-1L] != x[-n]
//! i <- c(which(y | is.na(y)), n)
//! list(lengths = diff(c(0L, i)), values = x[i])
//! ```
//!
//! A run ends wherever two neighbours differ or either is NA, so two NAs side by side are two runs. Each
//! run's value is its *last* element (`x[i]`), which matters only for doubles: `-0` and `0` are one run.

use crate::order::NA_INTEGER;

/// `rle(x)` for integers (`NA_integer_` never equals anything): (lengths, values).
pub fn rle_int(x: &[i32]) -> (Vec<i32>, Vec<i32>) {
    rle_by(x, |a, b| a != NA_INTEGER && b != NA_INTEGER && a == b)
}

/// `rle(x)` for doubles (NA and NaN never equal anything; `-0 == 0`): (lengths, values).
pub fn rle_f64(x: &[f64]) -> (Vec<i32>, Vec<f64>) {
    rle_by(x, |a, b| a == b)
}

fn rle_by<T: Copy>(x: &[T], same: impl Fn(T, T) -> bool) -> (Vec<i32>, Vec<T>) {
    let n = x.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut ends: Vec<usize> = (0..n - 1).filter(|&k| !same(x[k + 1], x[k])).collect();
    ends.push(n - 1);
    let mut lengths = Vec::with_capacity(ends.len());
    let mut prev: i64 = -1;
    for &e in &ends {
        lengths.push((e as i64 - prev) as i32);
        prev = e as i64;
    }
    let values = ends.iter().map(|&e| x[e]).collect();
    (lengths, values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs() {
        assert_eq!(rle_int(&[]), (vec![], vec![]));
        assert_eq!(rle_int(&[1, 1, 2, NA_INTEGER, NA_INTEGER, 2]), (vec![2, 1, 1, 1, 1], vec![1, 2, NA_INTEGER, NA_INTEGER, 2]));
        let (l, v) = rle_f64(&[-0.0, 0.0, 1.0]);
        assert_eq!(l, vec![2, 1]);
        assert_eq!(v[0].to_bits(), 0.0f64.to_bits());
    }
}
