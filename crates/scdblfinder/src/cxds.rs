//! Q3 (docs/PLAN.md D1 steps 3-4): the matrix `e` (the real cells, then the artificial doublets, on
//! the selected rows), its sizes, and `cxds2(e, whichDbls = the artificial columns)` (scDblFinder
//! 1.24.10, `R/misc.R`), with Matrix 1.7-6's semantics for the logical sparse matrices it builds.

use crate::features::col_sums;
use rcompat::binom::pbinom;
use rcompat::order::order;
use rcompat::quantile::quantile7;
use rcompat::summary::mean;
use scio::sparse::CscMatrix;

/// `cxds2`'s `ntop`.
pub const NTOP: usize = 500;

/// `e <- cbind(counts(sce), ad)`: the real cells' counts on the selected rows, then the doublets'.
pub fn bind_e(real: &CscMatrix, doublets: &CscMatrix) -> CscMatrix {
    real.cbind(doublets)
}

/// `lsizes <- Matrix::colSums(e)`, `nfeatures <- Matrix::colSums(e > 0L)`, `nAbove2 <-
/// Matrix::colSums(e > 2L)` (the last two counted, so exact).
#[derive(Debug, Clone, PartialEq)]
pub struct Sizes {
    pub lsizes: Vec<f64>,
    pub nfeatures: Vec<f64>,
    pub n_above2: Vec<f64>,
}

pub fn sizes(e: &CscMatrix) -> Sizes {
    let lsizes = col_sums(e);
    let count = |t: f64| -> Vec<f64> {
        (0..e.ncol).map(|j| e.col(j).1.iter().filter(|&&v| v > t).count() as f64).collect()
    };
    Sizes { lsizes, nfeatures: count(0.0), n_above2: count(2.0) }
}

/// What `cxds2` computes, for the stage checks (Q3's dumps).
#[derive(Debug, Clone)]
pub struct Cxds {
    /// `length(x@x) / length(x)`: the share of stored entries
    pub p_nonzero: f64,
    /// `binThresh`
    pub bin_thresh: f64,
    /// the rows of `e` kept by the density filter (all rows unless more than half is stored)
    pub density_rows: Vec<usize>,
    /// `hvg`: the 500 rows with the largest `ps * (1 - ps)`, 0-based among `density_rows` (all of
    /// them, in order, when there are at most 500)
    pub hvg: Vec<usize>,
    /// `ps` of the rows used, in their order
    pub ps: Vec<f64>,
    /// `obs` (rows x rows, column-major)
    pub obs: Vec<f64>,
    /// `S` after flooring the infinite values (rows x rows, column-major)
    pub s: Vec<f64>,
    /// `all(S == 0)`: cxds2 then returns integer zeros
    pub all_zero: bool,
    /// the score of every column of `e`
    pub score: Vec<f64>,
}

/// A logical dgCMatrix with `e`'s structure on the given rows (in that order): `x >= binThresh`, kept
/// as the stored entries' row (new index) and value per column.
struct Logical {
    nrow: usize,
    ncol: usize,
    p: Vec<usize>,
    i: Vec<u32>,
    v: Vec<bool>,
}

/// `x[rows, ]` of a dgCMatrix (rows in the given order; each column's entries re-sorted by new row),
/// then `>= thresh`.
fn logical_rows(e: &CscMatrix, rows: &[usize], thresh: f64) -> Logical {
    let mut map = vec![u32::MAX; e.nrow];
    for (k, &r) in rows.iter().enumerate() {
        map[r] = k as u32;
    }
    let mut p = Vec::with_capacity(e.ncol + 1);
    let (mut ii, mut vv) = (Vec::new(), Vec::new());
    p.push(0);
    let mut buf: Vec<(u32, bool)> = Vec::new();
    for j in 0..e.ncol {
        buf.clear();
        let (ci, cx) = e.col(j);
        for (t, &r) in ci.iter().enumerate() {
            let k = map[r as usize];
            if k != u32::MAX {
                buf.push((k, cx[t] >= thresh));
            }
        }
        buf.sort_by_key(|&(k, _)| k);
        for &(k, b) in &buf {
            ii.push(k);
            vv.push(b);
        }
        p.push(ii.len());
    }
    Logical { nrow: rows.len(), ncol: e.ncol, p, i: ii, v: vv }
}

/// `x[rows, ]` of a dgCMatrix's values (for the quantile of `x@x` in the density branch).
fn rows_values(e: &CscMatrix, rows: &[usize]) -> Vec<f64> {
    let mut keep = vec![false; e.nrow];
    for &r in rows {
        keep[r] = true;
    }
    e.i.iter().zip(&e.x).filter(|(&r, _)| keep[r as usize]).map(|(_, &v)| v).collect()
}

/// `cxds2(e, whichDbls)`, `which_dbls` 0-based columns of `e` left out of the co-expression counts.
pub fn cxds2(e: &CscMatrix, which_dbls: &[usize]) -> Cxds {
    let len = e.nrow as f64 * e.ncol as f64;
    let p_nonzero = e.nnz() as f64 / len;
    let (density_rows, bin_thresh) = if p_nonzero > 0.5 {
        // pNonZero <- rowSums(x > 0) / ncol(x); x <- x[head(order(pNonZero), ntop), ]
        let mut cnt = vec![0.0f64; e.nrow];
        for (k, &r) in e.i.iter().enumerate() {
            if e.x[k] > 0.0 {
                cnt[r as usize] += 1.0;
            }
        }
        let pnz: Vec<f64> = cnt.iter().map(|&c| c / e.ncol as f64).collect();
        let mut rows = order(&pnz, false);
        rows.truncate(NTOP);
        let vals = rows_values(e, &rows);
        let q = quantile7(&vals, &[mean(&pnz, false) * 0.5])[0];
        (rows, 1.0f64.max(q))
    } else {
        ((0..e.nrow).collect(), 1.0)
    };
    // Bp <- x <- x >= binThresh; ps <- rowMeans(x)
    let x0 = logical_rows(e, &density_rows, bin_thresh);
    let mut cnt = vec![0.0f64; x0.nrow];
    for (k, &r) in x0.i.iter().enumerate() {
        if x0.v[k] {
            cnt[r as usize] += 1.0;
        }
    }
    let ps_all: Vec<f64> = cnt.iter().map(|&c| c / x0.ncol as f64).collect();
    let (hvg, x, ps): (Vec<usize>, Logical, Vec<f64>) = if x0.nrow > NTOP {
        let var: Vec<f64> = ps_all.iter().map(|&p| p * (1.0 - p)).collect();
        let mut h = order(&var, true);
        h.truncate(NTOP);
        let rows: Vec<usize> = h.iter().map(|&k| density_rows[k]).collect();
        let x = logical_rows(e, &rows, bin_thresh);
        let ps = h.iter().map(|&k| ps_all[k]).collect();
        (h, x, ps)
    } else {
        ((0..x0.nrow).collect(), x0, ps_all)
    };
    let nr = x.nrow;
    // Bp <- Bp[, -whichDbls]; obs <- Bp %*% (1 - t(Bp)); obs <- obs + t(obs): counts, exact
    let mut is_dbl = vec![false; x.ncol];
    for &c in which_dbls {
        is_dbl[c] = true;
    }
    let n_real = x.ncol - which_dbls.iter().filter(|&&c| c < x.ncol).count();
    let mut n_a = vec![0u64; nr];
    let mut co = vec![0u64; nr * nr];
    let mut col_true: Vec<usize> = Vec::new();
    for j in 0..x.ncol {
        if is_dbl[j] {
            continue;
        }
        col_true.clear();
        for t in x.p[j]..x.p[j + 1] {
            if x.v[t] {
                col_true.push(x.i[t] as usize);
            }
        }
        for &a in &col_true {
            n_a[a] += 1;
            for &b in &col_true {
                co[a + b * nr] += 1;
            }
        }
    }
    let mut obs = vec![0.0f64; nr * nr];
    for b in 0..nr {
        for a in 0..nr {
            // (Bp %*% (1 - t(Bp)))[a, b] = n_a - co_ab; plus its transpose's [a, b] = n_b - co_ab
            let ab = n_a[a] - co[a + b * nr];
            let ba = n_a[b] - co[b + a * nr];
            obs[a + b * nr] = ab as f64 + ba as f64;
        }
    }
    // prb <- outer(ps, 1 - ps); prb <- prb + t(prb); S <- pbinom(obs - 1, size = ncol(Bp), prb, FALSE, TRUE)
    let one_minus: Vec<f64> = ps.iter().map(|&p| 1.0 - p).collect();
    let size = n_real as f64;
    let mut s = vec![0.0f64; nr * nr];
    for b in 0..nr {
        for a in 0..nr {
            let prb = ps[a] * one_minus[b] + ps[b] * one_minus[a];
            s[a + b * nr] = pbinom(obs[a + b * nr] - 1.0, size, prb, false, true);
        }
    }
    let all_zero = s.iter().all(|&v| v == 0.0);
    if all_zero {
        return Cxds { p_nonzero, bin_thresh, density_rows, hvg, ps, obs, s, all_zero, score: vec![0.0; x.ncol] };
    }
    if s.iter().any(|v| v.is_infinite()) {
        let smin = s.iter().filter(|v| !v.is_infinite()).cloned().fold(f64::INFINITY, f64::min);
        for v in s.iter_mut() {
            if *v < smin {
                *v = smin;
            }
        }
    }
    // s <- -Matrix::colSums(x * (S %*% x)); s <- s - min(s); s / max(s)
    let mut score = vec![0.0f64; x.ncol];
    let mut sx = vec![0.0f64; nr];
    for j in 0..x.ncol {
        // (S %*% x)[, j]: S's columns at the stored rows of x[, j], in stored order
        sx.iter_mut().for_each(|v| *v = 0.0);
        for t in x.p[j]..x.p[j + 1] {
            let k = x.i[t] as usize;
            let xv = if x.v[t] { 1.0 } else { 0.0 };
            let col = &s[k * nr..(k + 1) * nr];
            for i in 0..nr {
                sx[i] += col[i] * xv;
            }
        }
        // x * (S %*% x): the stored entries of x; colSums in stored order
        let mut cs = 0.0;
        for t in x.p[j]..x.p[j + 1] {
            let k = x.i[t] as usize;
            let xv = if x.v[t] { 1.0 } else { 0.0 };
            cs += xv * sx[k];
        }
        score[j] = -cs;
    }
    let smin = score.iter().cloned().fold(f64::INFINITY, f64::min);
    for v in score.iter_mut() {
        *v -= smin;
    }
    let smax = score.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    for v in score.iter_mut() {
        *v /= smax;
    }
    Cxds { p_nonzero, bin_thresh, density_rows, hvg, ps, obs, s, all_zero, score }
}
