//! R1 (docs/PLAN.md E1 steps 1-3): the totals, the putative empty droplets, the genes kept, the ambient
//! profile and its Good–Turing proportions, as `testEmptyDrops` computes them with every default
//! (DropletUtils 1.30.0, R/emptyDrops.R, R/ambientProfileEmpty.R and R/utils.R).

use crate::goodturing::{good_turing, good_turing_proportions, GoodTuring};
use crate::EmptyDropsError;
use rcompat::arith::round;
use scio::sparse::CscMatrix;
use std::borrow::Cow;

/// `.rounded_to_integer(m, round = TRUE)`: `round(m)`, each stored value rounded half to even. The raw
/// counts are integers already, so the matrix is borrowed unchanged unless a value is not.
pub fn rounded(m: &CscMatrix) -> Cow<'_, CscMatrix> {
    if m.x.iter().all(|&v| round(v) == v || v.is_nan()) {
        Cow::Borrowed(m)
    } else {
        let mut r = m.clone();
        for v in r.x.iter_mut() {
            *v = round(*v);
        }
        Cow::Owned(r)
    }
}

/// `.intColSums(m)`: `as.integer(round(colSums(m)))`. The values are integers, so the column sums are exact
/// in any order of addition below 2^53.
pub fn totals(m: &CscMatrix) -> Result<Vec<i32>, EmptyDropsError> {
    (0..m.ncol)
        .map(|j| {
            let s: f64 = m.col(j).1.iter().sum();
            let r = round(s);
            // as.integer: NA beyond the int range
            if !(r > i32::MIN as f64 && r <= i32::MAX as f64) {
                Err(EmptyDropsError::TotalOutOfRange { barcode: j })
            } else {
                Ok(r as i32)
            }
        })
        .collect()
}

/// `.get_putative_empty(totals, lower, NULL, NULL)`: `totals <= lower`.
pub fn putative_empty(totals: &[i32], lower: f64) -> Vec<bool> {
    totals.iter().map(|&t| t as f64 <= lower).collect()
}

/// R1's results.
#[derive(Debug, Clone, PartialEq)]
pub struct Ambient {
    /// `discard`: the genes with `rowSums(m) == 0`, one flag per row of the input.
    pub discard: Vec<bool>,
    /// The rows kept (0-based), in order: the genes the profile, the proportions and everything after use.
    pub kept: Vec<usize>,
    /// `ambient.prof`: `rowSums` of the putative empty droplets over the kept genes.
    pub profile: Vec<f64>,
    /// `edgeR::goodTuring(ambient.prof)`.
    pub good_turing: GoodTuring,
    /// `goodTuringProportions(ambient.prof)`, before `.safe_good_turing`.
    pub good_turing_proportions: Vec<f64>,
    /// `ambient.prop`: `.safe_good_turing`'s proportions, the metadata's `ambient`.
    pub proportions: Vec<f64>,
}

/// `.compute_ambient_stats(m, totals, assumed.empty)` with `.safe_good_turing`.
pub fn ambient_stats(m: &CscMatrix, assumed_empty: &[bool]) -> Result<Ambient, EmptyDropsError> {
    // rowSums(m) == 0, and rowSums(ambient.m): integer values, exact in any order of addition
    let mut row_sum = vec![0.0f64; m.nrow];
    let mut prof_all = vec![0.0f64; m.nrow];
    for j in 0..m.ncol {
        let (rows, vals) = m.col(j);
        for (&r, &v) in rows.iter().zip(vals) {
            row_sum[r as usize] += v;
            if assumed_empty[j] {
                prof_all[r as usize] += v;
            }
        }
    }
    let discard: Vec<bool> = row_sum.iter().map(|&s| s == 0.0).collect();
    let kept: Vec<usize> = (0..m.nrow).filter(|&r| !discard[r]).collect();
    let profile: Vec<f64> = kept.iter().map(|&r| prof_all[r]).collect();

    // sum(ambient.prof) == 0
    if rcompat::summary::sum(&profile, false) == 0.0 {
        return Err(EmptyDropsError::NoAmbientCounts);
    }
    let counts: Vec<i32> = profile.iter().map(|&v| v as i32).collect();
    let gt = good_turing(&counts, 1.96);
    let gtp = good_turing_proportions(&counts, &gt);
    let proportions = safe_good_turing(&profile, &gtp);
    Ok(Ambient { discard, kept, profile, good_turing: gt, good_turing_proportions: gtp, proportions })
}

/// `.safe_good_turing(ambient.prof)` given `goodTuringProportions(ambient.prof)`: if a proportion is not
/// positive, those genes share `1/sum(ambient.prof)` equally and the others are scaled by
/// `1 - 1/sum(ambient.prof)`.
pub fn safe_good_turing(profile: &[f64], gt_proportions: &[f64]) -> Vec<f64> {
    let mut prob = gt_proportions.to_vec();
    let still_zero: Vec<bool> = prob.iter().map(|&p| p <= 0.0).collect();
    let n_zero = still_zero.iter().filter(|&&z| z).count();
    if n_zero > 0 {
        let pseudo = 1.0 / rcompat::summary::sum(profile, false);
        let share = pseudo / n_zero as i32 as f64;
        let scale = 1.0 - pseudo;
        for (p, &z) in prob.iter_mut().zip(&still_zero) {
            *p = if z { share } else { *p * scale };
        }
    }
    prob
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn safe_good_turing_shares_the_pseudo_count() {
        let prof = [0.0, 2.0, 2.0];
        let p = safe_good_turing(&prof, &[0.0, 0.5, 0.5]);
        assert_eq!(p, vec![0.25 / 1.0, 0.5 * 0.75, 0.5 * 0.75]);
        assert_eq!(safe_good_turing(&prof, &[0.1, 0.45, 0.45]), vec![0.1, 0.45, 0.45]);
    }

    #[test]
    fn totals_and_empties() {
        let m = CscMatrix { nrow: 2, ncol: 3, p: vec![0, 1, 3, 3], i: vec![0, 0, 1], x: vec![150.0, 40.0, 60.0] };
        let t = totals(&m).unwrap();
        assert_eq!(t, vec![150, 100, 0]);
        assert_eq!(putative_empty(&t, 100.0), vec![false, true, true]);
        let a = ambient_stats(&m, &putative_empty(&t, 100.0)).unwrap();
        assert_eq!(a.discard, vec![false, false]);
        assert_eq!(a.profile, vec![40.0, 60.0]);
    }
}
