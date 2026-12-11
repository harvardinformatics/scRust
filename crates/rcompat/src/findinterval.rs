//! `findInterval()` as R 4.5.3 computes it (src/library/base/R/findInt.R, `do_findinterval` in
//! src/main/util.c, `findInterval2` in src/appl/interv.c), for `barcodeRanks`' knee (docs/PLAN.md E1 step 6;
//! milestone M28, stage R0). `.interpolate_on_curve` calls it with `left.open = TRUE, checkSorted = FALSE,
//! checkNA = FALSE`, and the elbow's window with the defaults.
//!
//! `findInterval2` is translated statement by statement, 1-based as in C, with `ilo` carried from one `x` to
//! the next as `do_findinterval` carries it (starting at 1; an NA `x` sets it to `NA_integer_`).
//!
//! `checkNA` has no effect in R 4.5.3: `do_findinterval` tests `if (chkNA)` on the argument's SEXP, a
//! pointer that is never NULL, not on its logical value. So an NA or NaN `x` always gives `NA_integer_`, even
//! with `checkNA = FALSE` (as `.interpolate_on_curve` passes it); M28's vectors show this, and the port
//! does the same.

use crate::order::NA_INTEGER;

/// The flags of `findInterval()`.
#[derive(Clone, Copy, Debug, Default)]
pub struct FindIntervalOptions {
    pub rightmost_closed: bool,
    pub all_inside: bool,
    pub left_open: bool,
    /// `checkSorted`: fail unless `vec` is sorted non-decreasingly with no NA.
    pub check_sorted: bool,
    /// `checkNA`: ignored, as in R 4.5.3 (an NA or NaN `x` always gives `NA_integer_`; module docs).
    pub check_na: bool,
}

impl FindIntervalOptions {
    /// R's defaults: `rightmost.closed = FALSE, all.inside = FALSE, left.open = FALSE, checkSorted = TRUE,
    /// checkNA = TRUE`.
    pub fn r_default() -> FindIntervalOptions {
        FindIntervalOptions { check_sorted: true, check_na: true, ..Default::default() }
    }
}

/// `findInterval()`'s error: "'vec' must be sorted non-decreasingly and not contain NAs".
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NotSorted;

/// `findInterval(x, vec, ...)`: for each `x`, the 1-based interval of `vec` (0 below the first point), as R
/// returns it.
pub fn find_interval(x: &[f64], vec: &[f64], opt: FindIntervalOptions) -> Result<Vec<i32>, NotSorted> {
    if opt.check_sorted && is_unsorted_or_na(vec) {
        return Err(NotSorted);
    }
    let n = vec.len() as i32;
    let mut ii: i32 = 1;
    let mut mfl = 0;
    let mut ans = Vec::with_capacity(x.len());
    for &xi in x {
        // R tests the SEXP of checkNA, not its value: always true
        let chk_na = true;
        if chk_na && xi.is_nan() {
            ii = NA_INTEGER;
        } else {
            ii = find_interval2(vec, n, xi, opt.rightmost_closed, opt.all_inside, opt.left_open, ii, &mut mfl);
        }
        ans.push(ii);
    }
    Ok(ans)
}

/// `!identical(FALSE, is.unsorted(vec))` for doubles: NA anywhere makes `is.unsorted` NA.
fn is_unsorted_or_na(vec: &[f64]) -> bool {
    if vec.iter().any(|v| v.is_nan()) {
        return true;
    }
    vec.windows(2).any(|w| w[0] > w[1])
}

/// `findInterval2(xt, n, x, rightmost_closed, all_inside, left_open, ilo, &mflag)`.
#[allow(clippy::too_many_arguments)]
pub fn find_interval2(xt0: &[f64], n: i32, x: f64, rightmost_closed: bool, all_inside: bool, left_open: bool,
                      mut ilo: i32, mflag: &mut i32) -> i32 {
    // 1-indexing: xt(i) is xt[i - 1]
    let xt = |i: i32| xt0[(i - 1) as usize];
    let x_grtr = |v: f64| x > v || (!left_open && x >= v);
    let x_smlr = |v: f64| x < v || (left_open && x <= v);
    macro_rules! left_boundary {
        () => {{
            *mflag = -1;
            return if all_inside || (rightmost_closed && x == xt(1)) { 1 } else { 0 };
        }};
    }
    macro_rules! right_boundary {
        () => {{
            *mflag = 1;
            return if all_inside || (rightmost_closed && x == xt(n)) { n - 1 } else { n };
        }};
    }

    if n == 0 {
        *mflag = 0;
        return 0;
    }
    if ilo <= 0 {
        if x_smlr(xt(1)) {
            left_boundary!();
        }
        ilo = 1;
    }
    let mut ihi = ilo + 1;
    if ihi >= n {
        if x_grtr(xt(n)) {
            right_boundary!();
        }
        if n <= 1 {
            left_boundary!();
        }
        ilo = n - 1;
        ihi = n;
    }

    // which narrowing loop to run: L50 (closed on the left) or L51 (left open)
    let goto_l51: bool;
    'search: {
        if x_smlr(xt(ihi)) {
            if x_grtr(xt(ilo)) {
                *mflag = 0;
                return ilo;
            }
            // now x < xt[ilo]: decrease ilo to capture x
            let mut istep = 1;
            if !left_open {
                loop {
                    ihi = ilo;
                    ilo = ihi - istep;
                    if ilo <= 1 {
                        break;
                    }
                    if x >= xt(ilo) {
                        goto_l51 = false;
                        break 'search;
                    }
                    istep *= 2;
                }
            } else {
                loop {
                    ihi = ilo;
                    ilo = ihi - istep;
                    if ilo <= 1 {
                        break;
                    }
                    if x > xt(ilo) {
                        goto_l51 = true;
                        break 'search;
                    }
                    istep *= 2;
                }
            }
            ilo = 1;
            if x_smlr(xt(1)) {
                left_boundary!();
            }
        } else {
            // now x >= xt[ihi]: increase ihi to capture x
            let mut istep = 1;
            if !left_open {
                loop {
                    ilo = ihi;
                    ihi = ilo + istep;
                    if ihi >= n {
                        break;
                    }
                    if x < xt(ihi) {
                        goto_l51 = false;
                        break 'search;
                    }
                    istep *= 2;
                }
            } else {
                loop {
                    ilo = ihi;
                    ihi = ilo + istep;
                    if ihi >= n {
                        break;
                    }
                    if x <= xt(ihi) {
                        goto_l51 = true;
                        break 'search;
                    }
                    istep *= 2;
                }
            }
            if x_grtr(xt(n)) {
                right_boundary!();
            }
            ihi = n;
        }
        // falling through: "if (left_open) goto L51;" else L50
        goto_l51 = left_open;
    }

    if !goto_l51 {
        // L50: xt[ilo] <= x < xt[ihi]
        loop {
            let middle = (ilo + ihi) / 2;
            if middle == ilo {
                *mflag = 0;
                return ilo;
            }
            if x >= xt(middle) {
                ilo = middle;
            } else {
                ihi = middle;
            }
        }
    } else {
        // L51: xt[ilo] < x <= xt[ihi]
        loop {
            let middle = (ilo + ihi) / 2;
            if middle == ilo {
                *mflag = 0;
                return ilo;
            }
            if x > xt(middle) {
                ilo = middle;
            } else {
                ihi = middle;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basics() {
        let v = [1.0, 2.0, 2.0, 3.0];
        let x = [0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0];
        let d = find_interval(&x, &v, FindIntervalOptions::r_default()).unwrap();
        assert_eq!(d, vec![0, 1, 1, 3, 3, 4, 4]);
        let lo = FindIntervalOptions { left_open: true, ..FindIntervalOptions::r_default() };
        assert_eq!(find_interval(&x, &v, lo).unwrap(), vec![0, 0, 1, 1, 3, 3, 4]);
        assert_eq!(find_interval(&x, &[2.0, 1.0], FindIntervalOptions::r_default()), Err(NotSorted));
    }
}
