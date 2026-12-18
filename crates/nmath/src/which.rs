//! `which.max()` and `which.min()` of a double vector (R 4.5.3, `do_first_min` in `src/main/summary.c`),
//! milestone M42: SoupX's `autoEstCont` takes `which.max` of the posterior over the grid. NaN and NA
//! are skipped; the first of equal extremes wins.

/// `which.max(x)` as a 0-based index; `None` when every value is NaN (R's `integer(0)`).
pub fn which_max(x: &[f64]) -> Option<usize> {
    let mut s = f64::NEG_INFINITY;
    let mut indx: Option<usize> = None;
    for (i, &r) in x.iter().enumerate() {
        if !r.is_nan() && (r > s || indx.is_none()) {
            s = r;
            indx = Some(i);
        }
    }
    indx
}

/// `which.min(x)` as a 0-based index; `None` when every value is NaN.
pub fn which_min(x: &[f64]) -> Option<usize> {
    let mut s = f64::INFINITY;
    let mut indx: Option<usize> = None;
    for (i, &r) in x.iter().enumerate() {
        if !r.is_nan() && (r < s || indx.is_none()) {
            s = r;
            indx = Some(i);
        }
    }
    indx
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_extreme_and_nan() {
        assert_eq!(which_max(&[1.0, 3.0, f64::NAN, 3.0]), Some(1));
        assert_eq!(which_max(&[f64::NAN, f64::NEG_INFINITY]), Some(1));
        assert_eq!(which_max(&[f64::NAN]), None);
        assert_eq!(which_min(&[2.0, -1.0, -1.0]), Some(1));
    }
}
