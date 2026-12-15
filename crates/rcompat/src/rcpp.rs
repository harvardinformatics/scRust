//! Rcpp 1.1.1's sugar on `NumericVector` and `NumericMatrix` (`inst/include/Rcpp/sugar/functions/`),
//! milestone M34, as decontX 1.8.0's and MCMCprecision 0.4.2's C++ use them. Unlike base R's `sum`,
//! `colSums` and `rowSums` (long double, [`crate::summary`]), the sugar accumulates in `double`, from
//! `+0`, in index order; its `max` returns the first NaN it meets.

/// A NaN quietened, its payload kept.
#[inline]
fn quiet(x: f64) -> f64 {
    f64::from_bits(x.to_bits() | (1 << 51))
}

/// `a + b` keeping `a`'s payload when both are NaN (a single NaN operand is returned quietened): `Sum`'s
/// `result += object[i]` as gcc compiled it (x86's `addsd` returns its first operand's NaN). Rust does not
/// fix the operand order of `+`, which is commutative except in the NaN it returns, so the rule is explicit.
#[inline]
fn add_keep_first(a: f64, b: f64) -> f64 {
    if a.is_nan() { quiet(a) } else if b.is_nan() { quiet(b) } else { a + b }
}

/// `a + b` keeping `b`'s payload when both are NaN: `detail::incr`'s `*lhs += rhs` in `rowSums` and
/// `colSums`, where gcc puts `rhs` first (M34: R's `rowSums` vector, NaN then NA in a row, gives NA).
#[inline]
fn add_keep_second(a: f64, b: f64) -> f64 {
    if b.is_nan() { quiet(b) } else if a.is_nan() { quiet(a) } else { a + b }
}

/// `sum(NumericVector)` (`Sum<REALSXP, NA, T>`): a `double` running sum from 0, in order.
pub fn sum(x: &[f64]) -> f64 {
    let mut s = 0.0;
    for &v in x {
        s = add_keep_first(s, v);
    }
    s
}

/// `max(NumericVector)` (`Max<REALSXP, true, T>`): `-Inf` when empty; the first NaN if there is one
/// (as it is met in order); else the largest, the first of equal values.
pub fn max(x: &[f64]) -> f64 {
    let Some(&first) = x.first() else { return f64::NEG_INFINITY };
    if first.is_nan() {
        return first;
    }
    let mut m = first;
    for &v in &x[1..] {
        if v.is_nan() {
            return v;
        }
        if v > m {
            m = v;
        }
    }
    m
}

/// `colSums(NumericMatrix)` (`ColSumsImpl`, `na.rm = false`) of a column-major matrix: each column's
/// `double` sum from 0 in row order.
pub fn col_sums(x: &[f64], nrow: usize, ncol: usize) -> Vec<f64> {
    assert_eq!(x.len(), nrow * ncol, "colSums: x is not nrow x ncol");
    (0..ncol).map(|j| x[j * nrow..(j + 1) * nrow].iter().fold(0.0, |s, &v| add_keep_second(s, v))).collect()
}

/// `rowSums(NumericMatrix)` (`RowSumsImpl`, `na.rm = false`) of a column-major matrix: a `double` per
/// row from 0, the columns added in order.
pub fn row_sums(x: &[f64], nrow: usize, ncol: usize) -> Vec<f64> {
    assert_eq!(x.len(), nrow * ncol, "rowSums: x is not nrow x ncol");
    let mut acc = vec![0.0; nrow];
    for j in 0..ncol {
        for (a, &v) in acc.iter_mut().zip(&x[j * nrow..(j + 1) * nrow]) {
            *a = add_keep_second(*a, v);
        }
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sugar_semantics() {
        assert_eq!(sum(&[]).to_bits(), 0.0f64.to_bits());
        assert_eq!(sum(&[-0.0]).to_bits(), 0.0f64.to_bits());
        assert_eq!(max(&[]), f64::NEG_INFINITY);
        assert_eq!(max(&[1.0, 3.0, 2.0]), 3.0);
        assert!(max(&[1.0, f64::NAN, 5.0]).is_nan());
        assert_eq!(col_sums(&[1.0, 2.0, 3.0, 4.0], 2, 2), vec![3.0, 7.0]);
        assert_eq!(row_sums(&[1.0, 2.0, 3.0, 4.0], 2, 2), vec![4.0, 6.0]);
    }
}
