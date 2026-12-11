//! R5 (docs/PLAN.md E1 steps 7-8): `retain`, the p-values `.empty_drops` gives `p.adjust`, the FDR, and the
//! workflow's cells.

use rcompat::padjust::p_adjust_bh;

/// `tmp[stats$Total >= retain] <- 0`: the tested droplets' `PValue` (NA for the untested), with 0 for every
/// barcode at or above `retain`. `retain` is `None` when `barcodeRanks` found no knee (R's `numeric(0)`):
/// the comparison is then empty and nothing is set.
pub fn pvalues_for_bh(pvalue: &[f64], totals: &[i32], retain: Option<f64>) -> Vec<f64> {
    pvalue
        .iter()
        .zip(totals)
        .map(|(&p, &t)| match retain {
            Some(r) if t as f64 >= r => 0.0,
            _ => p,
        })
        .collect()
}

/// `FDR`: `p.adjust(tmp, method = "BH")`, NA where `tmp` is NA.
pub fn fdr(p_for_bh: &[f64]) -> Vec<f64> {
    p_adjust_bh(p_for_bh)
}

/// The workflow's call: `!is.na(FDR) & FDR < cut`.
pub fn cells(fdr: &[f64], cut: f64) -> Vec<bool> {
    fdr.iter().map(|&f| !f.is_nan() && f < cut).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rcompat::summary::NA_REAL;

    #[test]
    fn retain_and_cut() {
        let p = pvalues_for_bh(&[NA_REAL, 0.5, 0.2, 0.0001], &[5, 300, 900, 2000], Some(900.0));
        assert!(p[0].is_nan());
        assert_eq!(&p[1..], &[0.5, 0.0, 0.0]);
        let q = fdr(&p);
        assert!(q[0].is_nan());
        assert_eq!(cells(&q, 0.001), vec![false, false, true, true]);
        assert_eq!(pvalues_for_bh(&[0.5], &[2000], None), vec![0.5]);
    }
}
