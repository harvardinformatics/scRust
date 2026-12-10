//! Q7 and Q8 (docs/PLAN.md D1 steps 7-8; milestone M23): `.scDblscore(d, scoreType = "xgb", iter)`
//! of scDblFinder 1.24.10 (`R/scDblFinder.R`) on the single-sample, cluster-free path: the training
//! features, the starting score, the rounds and their exclusions, the training calls
//! ([`crate::xgbtrain`]), and the final threshold and calls ([`crate::threshold`]).
//!
//! Each round (`while(iter > 0)`):
//! - `w1`: the real cells `doubletThresholding(stringency = 0.7, returnType = "call")` calls
//!   doublets; more than a third of the real cells is replaced by `head(order(d$type != "real",
//!   -d$score), floor(0.2 * n_real))`;
//! - `w2`: the artificial doublets scoring below `unident.th` (with `removeUnidentifiable`); more
//!   than a quarter of them is replaced by `head(order(d$type == "real", d$score), floor(0.1 *
//!   n_artificial))`;
//! - `w <- unique(c(w1, w2, which(!d$include.in.training)))`, and the message
//!   `iter=<k>, <length(w)> cells excluded from training.`;
//! - `d$score <- tryCatch(predict(.xgbtrain(preds[-w, ], d$type[-w], ...), as.matrix(preds)),
//!   error = function(e) d$score)`: a call that fails keeps the score. With `w` empty,
//!   `preds[-integer(0), ]` selects no row, so the call fails and the score stays (D1 step 7).
//!
//! After the last round `d$include.in.training[w] <- FALSE`, `w` being the last round's (or, with no
//! round, `which(d$type == "real")`, as R's `w` is set before the loop). Then the threshold
//! (`doubletThresholding` with its defaults, stringency 0.5) and `class = score >= threshold`.
//!
//! R's `order()` here is the radix sort (stable; `-0` and `0` equal), so ties keep their row order.

use crate::knn::Knn;
use crate::threshold::{self, Rows};
use crate::xgbtrain::{xgbtrain, XgbParams};
use rcompat::RRng;
use std::cmp::Ordering;

/// The training features `.defTrainFeatures(d)` keeps, in `d`'s column order, then the PCs.
pub fn feature_names(knn: &Knn, n_pcs: usize) -> Vec<String> {
    let mut v = vec!["weighted".to_string(), "distanceToNearestReal".to_string()];
    v.extend(knn.ratios.iter().map(|(k, _)| format!("ratio.k{k}")));
    v.extend(["lsizes", "nfeatures", "nAbove2", "cxds_score"].iter().map(|s| s.to_string()));
    v.extend((1..=n_pcs).map(|c| format!("PC{c}")));
    v
}

/// `preds`: `as(as.matrix(d[, prds]), "CsparseMatrix")` bound with the PCs' sparse matrix, as
/// `as.matrix(preds)` gives it back: `n x m`, column-major, every zero (`-0` included) as `+0`.
pub fn training_matrix(knn: &Knn, lsizes: &[f64], nfeatures: &[f64], n_above2: &[f64], cxds: &[f64], pca: &[f64], n_pcs: usize) -> Vec<f64> {
    let n = knn.n;
    let mut cols: Vec<&[f64]> = vec![&knn.weighted, &knn.distance_to_nearest_real];
    cols.extend(knn.ratios.iter().map(|(_, r)| r.as_slice()));
    cols.extend([lsizes, nfeatures, n_above2, cxds]);
    for c in 0..n_pcs {
        cols.push(&pca[c * n..(c + 1) * n]);
    }
    let mut out = Vec::with_capacity(n * cols.len());
    for c in cols {
        assert_eq!(c.len(), n, "training_matrix: column length");
        out.extend(c.iter().map(|&v| if v == 0.0 { 0.0 } else { v }));
    }
    out
}

/// `.scDblscore`'s settings on scDblFinder's path.
#[derive(Debug, Clone)]
pub struct ScoreParams {
    /// `dbr` (`NULL`: from `dbr.per1k`)
    pub dbr: Option<f64>,
    /// `dbr.sd` (`NULL`: `0.3 * gdbr + 0.025`)
    pub dbr_sd: Option<f64>,
    pub dbr_per1k: f64,
    /// `iter`
    pub iter: usize,
    /// `unident.th`
    pub unident_th: f64,
    /// `removeUnidentifiable` (`filterUnidentifiable`)
    pub remove_unidentifiable: bool,
    /// `.xgbtrain`'s settings (`nrounds`, `max_depth`; the thread count whose sums are reproduced)
    pub xgb: XgbParams,
}

/// One round.
#[derive(Debug, Clone)]
pub struct Round {
    /// the threshold of the round's `doubletThresholding(stringency = 0.7)`
    pub threshold: f64,
    /// that call's result for every row (`true`: "doublet")
    pub call: Vec<bool>,
    /// whether `w1` and `w2` were capped
    pub w1_capped: bool,
    pub w2_capped: bool,
    /// `w`, 0-based rows, in R's order (`unique(c(w1, w2, ...))`)
    pub excluded: Vec<usize>,
    /// the rows of `preds[-w, ]`
    pub training_rows: usize,
    /// the training call's result: `None` when it failed (the score was kept), with R's error
    pub trained: Option<Trained>,
    pub error: Option<String>,
    /// the score after the round
    pub score: Vec<f64>,
}

/// What a training call that succeeded reports.
#[derive(Debug, Clone, PartialEq)]
pub struct Trained {
    /// `xgb.cv`'s rounds run
    pub cv_rounds: usize,
    /// `best` (1-based)
    pub best: usize,
    /// the final fit's rounds
    pub nrounds: usize,
}

/// `.scDblscore`'s result.
#[derive(Debug, Clone)]
pub struct Scored {
    pub gdbr: f64,
    pub dbr_sd: f64,
    /// the training features' names and `preds` (`n x m`)
    pub feature_names: Vec<String>,
    pub preds: Vec<f64>,
    /// the starting score: `(cxds_score + ratio / max(ratio)) / 2`, `ratio` the last `ratio.k` column
    pub initial_score: Vec<f64>,
    pub rounds: Vec<Round>,
    pub include_in_training: Vec<bool>,
    pub score: Vec<f64>,
    pub threshold: f64,
    /// `class`: `true` for "doublet"
    pub doublet: Vec<bool>,
}

fn stable_order(n: usize, key: impl Fn(usize, usize) -> Ordering) -> Vec<usize> {
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&a, &b| key(a, b));
    o
}

/// `.scDblscore` from the table's columns. `is_real`: `type == "real"` per row (the real cells,
/// then the artificial doublets); `preds` as [`training_matrix`] builds it (`m` columns); `ratio`
/// the last `ratio.k` column; `cxds` the cxds scores. Draws the folds from `rng`. `jobs` threads share
/// the training without changing any result.
#[allow(clippy::too_many_arguments)]
pub fn score(is_real: &[bool], preds: Vec<f64>, feature_names: Vec<String>, ratio: &[f64], cxds: &[f64], params: &ScoreParams, rng: &mut RRng, jobs: usize) -> Result<Scored, String> {
    let n = is_real.len();
    let m = feature_names.len();
    assert_eq!(preds.len(), n * m);
    let n_real = is_real.iter().filter(|&&r| r).count();
    let n_art = n - n_real;
    let gdbr = threshold::gdbr(n_real, params.dbr, params.dbr_per1k);
    let dbr_sd = params.dbr_sd.unwrap_or(0.3 * gdbr + 0.025);
    // max() of the ratio (no NA here)
    let rmax = ratio.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let initial: Vec<f64> = cxds.iter().zip(ratio).map(|(&c, &r)| (c + r / rmax) / 2.0).collect();
    let mut score = initial.clone();
    let mut include = vec![true; n];
    // w <- which(d$type == "real"), before the loop
    let mut w: Vec<usize> = (0..n).filter(|&i| is_real[i]).collect();
    let labels_all: Vec<f64> = is_real.iter().map(|&r| if r { 0.0 } else { 1.0 }).collect();
    let mut rounds = Vec::with_capacity(params.iter);
    for _ in 0..params.iter {
        let rows = Rows { is_real, score: &score, include: &include };
        let (th, call) = threshold::call(&rows, params.dbr, Some(dbr_sd), 0.7)?;
        let mut w1: Vec<usize> = (0..n).filter(|&i| is_real[i] && call[i]).collect();
        let w1_capped = w1.len() as f64 > n_real as f64 / 3.0;
        if w1_capped {
            let o = stable_order(n, |a, b| (!is_real[a]).cmp(&!is_real[b]).then_with(|| (-score[a]).partial_cmp(&-score[b]).unwrap_or(Ordering::Equal)));
            w1 = o.into_iter().take((0.2 * n_real as f64).floor() as usize).collect();
        }
        let mut w2: Vec<usize> = (0..n).filter(|&i| !is_real[i] && score[i] < params.unident_th && params.remove_unidentifiable).collect();
        let w2_capped = params.remove_unidentifiable && w2.len() as f64 > n_art as f64 / 4.0;
        if w2_capped {
            let o = stable_order(n, |a, b| is_real[a].cmp(&is_real[b]).then_with(|| score[a].partial_cmp(&score[b]).unwrap_or(Ordering::Equal)));
            w2 = o.into_iter().take((0.1 * n_art as f64).floor() as usize).collect();
        }
        let mut seen = vec![false; n];
        w = Vec::new();
        for i in w1.into_iter().chain(w2).chain((0..n).filter(|&i| !include[i])) {
            if !seen[i] {
                seen[i] = true;
                w.push(i);
            }
        }
        // preds[-w, ]: with w empty, R's negative index selects no row at all
        let train_rows: Vec<usize> = if w.is_empty() { Vec::new() } else { (0..n).filter(|&i| !seen[i]).collect() };
        let labels: Vec<f64> = train_rows.iter().map(|&i| labels_all[i]).collect();
        let (trained, error) = match xgbtrain(&preds, n, m, &train_rows, &labels, rng, &params.xgb, None, false, jobs) {
            Ok(r) => {
                score = r.predictions;
                (Some(Trained { cv_rounds: r.eval.len(), best: r.best, nrounds: r.nrounds }), None)
            }
            Err(e) => (None, Some(e)),
        };
        rounds.push(Round { threshold: th, call, w1_capped, w2_capped, excluded: w.clone(), training_rows: train_rows.len(), trained, error, score: score.clone() });
    }
    for &i in &w {
        include[i] = false;
    }
    let rows = Rows { is_real, score: &score, include: &include };
    let th = threshold::threshold(&rows, params.dbr, Some(dbr_sd), 0.5)?;
    let doublet: Vec<bool> = score.iter().map(|&s| s >= th).collect();
    Ok(Scored { gdbr, dbr_sd, feature_names, preds, initial_score: initial, rounds, include_in_training: include, score, threshold: th, doublet })
}
