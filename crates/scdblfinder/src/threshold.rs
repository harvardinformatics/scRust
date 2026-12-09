//! Q7 and Q8's thresholds (docs/PLAN.md D1 steps 7-8): scDblFinder 1.24.10's `doubletThresholding`
//! with `method = "optim"` (the "auto" choice when `type` and `score` exist), `.optimThreshold`,
//! `.estimateHeterotypicDbRate`, `.gdbr` and the cost's terms `.prop.dev`, `.FNR` and `.FPR`
//! (`R/doubletThresholding.R`, `R/misc.R`), on scDblFinder's single-sample, cluster-free path.
//!
//! R's arithmetic is kept as written:
//! - `.gdbr`: `dbr <- dbr.per1k * sl / 1000`, then `sum(dbr * sl) / sum(sl)` (not always `dbr`'s bits);
//! - `.estimateHeterotypicDbRate(d, dbr)` calls `.gdbr(d, dbr)` with the default `dbr.per1k` (0.008),
//!   whatever the caller's;
//! - `doubletThresholding` without `dbr.sd`: `mean(0.4 * .gdbr(d, dbr))`, again at 0.008;
//! - one cluster, so `.optimThreshold`'s expected false negatives are 0;
//! - `fdr.include <- which(d$include.in.training)` is never `NULL`, so the false-positive term is
//!   always added (an empty set gives `.FPR` 0);
//! - `returnType = "call"`: `as.factor(d$score > th)`, then `levels(ret) <- c("singlet", "doublet")`,
//!   which renames the factor's sorted levels: with both `FALSE` and `TRUE`, `TRUE` is "doublet"; with
//!   one level only (every score on the same side), every cell is "singlet".

use rcompat::optimize::{optimize_minimum, OPTIMIZE_TOL};

/// The rows `doubletThresholding` reads: `type == "real"` (here also `src == "real"`: no known
/// doublets), the score, and `include.in.training`.
#[derive(Debug, Clone, Copy)]
pub struct Rows<'a> {
    pub is_real: &'a [bool],
    pub score: &'a [f64],
    pub include: &'a [bool],
}

impl Rows<'_> {
    fn n_real(&self) -> usize {
        self.is_real.iter().filter(|&&r| r).count()
    }
}

/// `.gdbr(d, dbr, dbr.per1k)` for one sample: `dbr` when given, else
/// `sum(dbr.per1k * sl / 1000 * sl) / sum(sl)` with `sl` the number of real cells.
pub fn gdbr(n_real: usize, dbr: Option<f64>, dbr_per1k: f64) -> f64 {
    match dbr {
        Some(d) => d,
        None => {
            let sl = n_real as f64;
            let dbr = dbr_per1k * sl / 1000.0;
            (dbr * sl) / sl
        }
    }
}

/// `.estimateHeterotypicDbRate(d, dbr)` without clusters: `dbr * (1 - prop.homo)`, `dbr` from
/// `.gdbr(d, dbr)` (default `dbr.per1k`), `prop.homo` the share of artificial doublets scoring below
/// the artificial doublets' share of all rows.
pub fn heterotypic_rate(d: &Rows, dbr: Option<f64>) -> f64 {
    let dbr = gdbr(d.n_real(), dbr, 0.008);
    let n = d.is_real.len();
    let n_art = n - d.n_real();
    let th = n_art as f64 / n as f64;
    let below = d.is_real.iter().zip(d.score).filter(|(&r, &s)| !r && s < th).count();
    let prop_homo = below as f64 / n_art as f64;
    dbr * (1.0 - prop_homo)
}

/// `.prop.dev(type, score, expected, threshold)`: `x = 1 + sum(score >= threshold & type)`,
/// `expected + 1`; 0 inside a range, else the smallest relative deviation.
fn prop_dev(d: &Rows, expected: &[f64], th: f64) -> f64 {
    let x = 1.0 + d.is_real.iter().zip(d.score).filter(|(&r, &s)| r && s >= th).count() as f64;
    let e: Vec<f64> = expected.iter().map(|v| v + 1.0).collect();
    if e.len() > 1 {
        let (lo, hi) = (e.iter().cloned().fold(f64::INFINITY, f64::min), e.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
        if x > lo && x < hi {
            return 0.0;
        }
    }
    e.iter().map(|&v| (x - v).abs() / v).fold(f64::INFINITY, f64::min)
}

/// `.FNR(type, score, threshold, expectedFN = 0)`: `max(c(0, sum(!type & score < threshold) - 0)) /
/// sum(!type)`.
fn fnr(d: &Rows, th: f64) -> f64 {
    let below = d.is_real.iter().zip(d.score).filter(|(&r, &s)| !r && s < th).count() as f64 - 0.0;
    let n_dbl = d.is_real.iter().filter(|&&r| !r).count() as f64;
    0f64.max(below) / n_dbl
}

/// `.FPR(type[fdr.include], score[fdr.include], threshold)`: 0 for no rows, else
/// `sum(type & score >= threshold) / sum(type)`.
fn fpr(d: &Rows, th: f64) -> f64 {
    let (mut n, mut real, mut above) = (0usize, 0usize, 0usize);
    for i in 0..d.is_real.len() {
        if d.include[i] {
            n += 1;
            if d.is_real[i] {
                real += 1;
                if d.score[i] >= th {
                    above += 1;
                }
            }
        }
    }
    if n == 0 {
        return 0.0;
    }
    above as f64 / real as f64
}

/// `.optimThreshold(d, dbr, dbr.sd, stringency)`: `optimize()` over (0, 1) of the cost.
pub fn optim_threshold(d: &Rows, dbr: f64, dbr_sd: Option<f64>, stringency: f64) -> Result<f64, String> {
    if !(stringency > 0.0) || !(stringency < 1.0) {
        return Err("`stringency` should be >0 and <1.".into());
    }
    let range: Vec<f64> = match dbr_sd {
        Some(sd) => vec![0f64.max(dbr - sd), 1f64.min(dbr + sd)],
        None => vec![dbr],
    };
    let n_real = d.n_real() as f64;
    let expected: Vec<f64> = range.iter().map(|v| v * n_real).collect();
    let mut totfn = |x: f64| -> f64 {
        let pd = prop_dev(d, &expected, x);
        let edev = pd * pd;
        let y = edev + 2.0 * (1.0 - stringency) * fnr(d, x);
        y + fpr(d, x) * 2.0 * stringency
    };
    Ok(optimize_minimum(&mut totfn, 0.0, 1.0, OPTIMIZE_TOL))
}

/// `doubletThresholding(d, dbr, dbr.sd, stringency, method = "optim", returnType = "threshold")` for
/// one sample without clusters.
pub fn threshold(d: &Rows, dbr: Option<f64>, dbr_sd: Option<f64>, stringency: f64) -> Result<f64, String> {
    // if(is.null(dbr.sd)) dbr.sd <- mean(0.4*.gdbr(d,dbr))
    let dbr_sd = dbr_sd.unwrap_or_else(|| 0.4 * gdbr(d.n_real(), dbr, 0.008));
    let het = heterotypic_rate(d, dbr);
    // .optimThreshold(d, dbr = .gdbr(d, dbr), ...): dbr is given, so .gdbr returns it
    optim_threshold(d, gdbr(d.n_real(), Some(het), 0.008), Some(dbr_sd), stringency)
}

/// `doubletThresholding(..., returnType = "call")`: the threshold and each row's call (`true`:
/// "doublet"), with R's renaming of the factor's levels.
pub fn call(d: &Rows, dbr: Option<f64>, dbr_sd: Option<f64>, stringency: f64) -> Result<(f64, Vec<bool>), String> {
    let th = threshold(d, dbr, dbr_sd, stringency)?;
    let above: Vec<bool> = d.score.iter().map(|&s| s > th).collect();
    let both = above.iter().any(|&a| a) && above.iter().any(|&a| !a);
    // one level only: it becomes "singlet", whichever it was
    let calls = if both { above } else { vec![false; d.score.len()] };
    Ok((th, calls))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gdbr_as_r_computes_it() {
        assert_eq!(gdbr(300, None, 0.008), (0.008 * 300.0 / 1000.0 * 300.0) / 300.0);
        assert_eq!(gdbr(10, Some(0.1), 0.008), 0.1);
    }

    #[test]
    fn one_level_calls_singlet() {
        let is_real = [true, true, false, false];
        let include = [true; 4];
        // optimize() never evaluates the interval's ends, so every score of 1 is above the threshold
        let score = [1.0; 4];
        let d = Rows { is_real: &is_real, score: &score, include: &include };
        let (th, c) = call(&d, None, None, 0.7).unwrap();
        assert!(th < 1.0);
        assert!(c.iter().all(|&x| !x));
    }
}
