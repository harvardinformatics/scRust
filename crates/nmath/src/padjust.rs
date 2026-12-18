//! `p.adjust(p, method = "BH")` as R 4.5.3 computes it (src/library/stats/R/p.adjust.R; `cummin` from
//! src/main/cum.c), for emptyDrops' FDR (docs/PLAN.md E1 step 7; milestone M28, stage R0):
//!
//! ```r
//! nm <- names(p); p <- as.numeric(p); p0 <- setNames(p, nm)
//! if (all(nna <- !is.na(p))) nna <- TRUE else p <- p[nna]
//! lp <- length(p)
//! stopifnot(n >= lp)          # n = length(p) is a promise: forced here, after the NAs are dropped
//! if (n <= 1) return(p0)
//! i <- lp:1L; o <- order(p, decreasing = TRUE); ro <- order(o)
//! p0[nna] <- pmin(1, cummin(n / i * p[o]))[ro]
//! ```
//!
//! `n / i` is a double division of two integers, then multiplied by `p[o]`. `order` is R's stable radix
//! order ([`crate::order::order`]). NA and NaN entries (any NaN payload) are left as they are.

use crate::order::order;

/// `p.adjust(p, "BH")` with the default `n` (the number of non-NA values).
pub fn p_adjust_bh(p: &[f64]) -> Vec<f64> {
    let mut p0 = p.to_vec();
    let idx: Vec<usize> = (0..p.len()).filter(|&k| !p[k].is_nan()).collect();
    let pv: Vec<f64> = idx.iter().map(|&k| p[k]).collect();
    let lp = pv.len();
    let n = lp; // the promise, forced after p <- p[nna]
    if n <= 1 {
        return p0;
    }
    let o = order(&pv, true);
    // cummin(n / i * p[o]) with i = lp:1
    let mut cm = Vec::with_capacity(lp);
    let mut min = f64::INFINITY;
    for (j, &oj) in o.iter().enumerate() {
        let i = (lp - j) as f64;
        let v = (n as f64) / i * pv[oj];
        // pv has no NaN and n / i is finite and positive, so cummin's NaN branch is never taken
        min = if min < v { min } else { v };
        cm.push(min);
    }
    // pmin(1, .)[ro]: element j of the result goes back to position o[j]
    for (j, &oj) in o.iter().enumerate() {
        let v = cm[j];
        let q = pmin1(v);
        p0[idx[oj]] = q;
    }
    p0
}

/// `pmin(1, v)` for one non-NA double: R keeps the first argument unless the second is smaller.
#[inline]
fn pmin1(v: f64) -> f64 {
    if v < 1.0 {
        v
    } else {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_cases() {
        assert_eq!(p_adjust_bh(&[]), Vec::<f64>::new());
        assert_eq!(p_adjust_bh(&[0.3]), vec![0.3]);
        let r = p_adjust_bh(&[0.01, f64::NAN, 0.04, 0.03]);
        assert_eq!(r[0], 0.03);
        assert!(r[1].is_nan());
        assert_eq!(r[2], 0.04);
        assert_eq!(r[3], 0.04);
    }
}
