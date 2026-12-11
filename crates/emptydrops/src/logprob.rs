//! R2 (docs/PLAN.md E1 step 4): the log-probabilities of the tested droplets under the ambient profile, with
//! `alpha = Inf` (the multinomial).
//!
//! `.compute_multinom_prob_data` takes `nzwhich(block, arr.ind = TRUE)` and `nzvals(block)` of each
//! `colBlockApply` block: the stored non-zero entries in column-major order, rows increasing within a column
//! (M27's probe: one block, column-major). Each entry gives `x * log(prop[i]) - lfactorial(x)`, and
//! `tapply(..., sum)` adds a column's entries in that order with R's long-double `sum`. `lfactorial(x)` is
//! `lgamma(x + 1)`, R's own `lgammafn`.

use rcompat::gamma::lgammafn;
use rcompat::libm::log;
use rcompat::summary::sum;
use scio::sparse::CscMatrix;

/// `obs.P` for the columns with `keep`, in column order: `m` is the (rounded) input over every row, `kept`
/// the rows `.compute_ambient_stats` kept (the discarded rows are all zero and so hold no non-zero entry),
/// `prop` the ambient proportions over the kept rows.
pub fn obs_p(m: &CscMatrix, kept: &[usize], keep: &[bool], prop: &[f64]) -> Vec<f64> {
    // the kept row's index in `prop`, for each row of the input
    let mut index = vec![usize::MAX; m.nrow];
    for (k, &r) in kept.iter().enumerate() {
        index[r] = k;
    }
    let log_prop: Vec<f64> = prop.iter().map(|&p| r_log(p)).collect();
    let mut terms = Vec::new();
    let mut out = Vec::new();
    for j in 0..m.ncol {
        if !keep[j] {
            continue;
        }
        terms.clear();
        let (rows, vals) = m.col(j);
        for (&r, &x) in rows.iter().zip(vals) {
            if x == 0.0 {
                continue; // nzwhich and nzvals skip stored zeros
            }
            let k = index[r as usize];
            debug_assert!(k != usize::MAX, "a non-zero entry in a discarded row");
            terms.push(x * log_prop[k] - lgammafn(x + 1.0));
        }
        out.push(sum(&terms, false));
    }
    out
}

/// `.compute_multinom_prob_rest(totals)`: `lfactorial(totals)`.
pub fn rest_p(totals: &[i32]) -> Vec<f64> {
    totals.iter().map(|&t| lgammafn(t as f64 + 1.0)).collect()
}

/// `LogProb`: `obs.P + rest.P`.
pub fn log_prob(obs_p: &[f64], rest_p: &[f64]) -> Vec<f64> {
    obs_p.iter().zip(rest_p).map(|(a, b)| a + b).collect()
}

/// R's `log(x)` for doubles (`R_log`): glibc's `log` for positive `x`, `-Inf` at 0, NaN below.
fn r_log(x: f64) -> f64 {
    if x > 0.0 {
        log(x)
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else {
        f64::NAN
    }
}
