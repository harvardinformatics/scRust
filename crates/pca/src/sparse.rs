//! irlba 2.4.1 on a sparse `dgCMatrix` with implicit centring, as BiocSingular 1.26.1's
//! `runIrlbaSVD` calls it with one worker (scater 1.38.1's `calculatePCA`, scDblFinder's
//! `.defaultProcessing`; docs/PLAN.md D1 step 5, D7 "Matrix's sparse products").
//!
//! - The centre: BiocSingular's `compute_center` (`src/compute_scale.cpp`) through tatami: the
//!   matrix is a compressed sparse column matrix, so `tatami_stats::sums::by_column` takes its
//!   direct path, `std::accumulate` over each column's stored values in storage order, in
//!   double, from 0; then `sum / NR` ([`compute_center`]).
//! - irlba's `mult()` sees a non-dense ("Matrix") operand, so `A %*% v` and `w %*% A` are
//!   Matrix 1.7-6's `%*%` methods for a `CsparseMatrix` and a vector: `R_sparse_matmult(A, v)`
//!   and `R_sparse_matmult(A, w, TRUE, TRUE, TRUE)`, both reaching
//!   `dgCMatrix_dgeMatrix_matmult`, which calls CHOLMOD's `cholmod_sdmult` (no BLAS), one
//!   right-hand column (`kcol % 4 == 1`), `alpha = 1`, `beta = 0`
//!   (`SuiteSparse/CHOLMOD/MatrixOps/t_cholmod_sdmult_worker.c`):
//!   - `A %*% v` (`transpose = 0`): `y = 0`; for each column `j` in order, `xj = 1 * v[j]`, then
//!     `y[Ai[p]] += Ax[p] * xj` over the column's stored entries in order;
//!   - `t(A) %*% w` (`transpose = 1`): for each column `j`, `yj = 0`, `yj += Ax[p] * w[Ai[p]]`
//!     over its stored entries in order, then `y[j] = 0 + 1 * yj`.
//!   Each is a plain double multiply and add (R's packages are built without FMA), so explicit
//!   zeros change nothing (a sum that starts at +0 never becomes -0).
//! - The centring right after each product (`R/irlba.R`): `W[, j] - drop(cross(center, VJ))`,
//!   where `cross()` of two plain vectors is `Conj(t(center)) %*% VJ`, R's `matprod` of a
//!   `1 x n` matrix and a vector (`dgemv("N")`, one row); and `F - sum(W[, j]) * center`, R's
//!   long-double `sum()` rounded to double, times each centre value, subtracted.
//!
//! Both products can be split across threads without changing a bit: every output element of
//! `t(A) %*% w` is its own chain, and `A %*% v` row `i` adds the column entries of row `i` in
//! increasing column order, which a row-major copy of `A` visits in the same order.

use crate::irlba::Operator;
use rcompat::blas;
use scio::sparse::CscMatrix;
use std::borrow::Cow;

/// BiocSingular's `compute_center(initializeCpp(A))` for a `dgCMatrix` `A`: each column's stored
/// values summed in order (double, from 0), divided by `nrow(A)`; `NA` for every column when
/// `A` has no rows.
pub fn compute_center(a: &CscMatrix) -> Vec<f64> {
    if a.nrow == 0 {
        return vec![rcompat::NA_REAL; a.ncol];
    }
    let nr = a.nrow as f64;
    (0..a.ncol)
        .map(|j| {
            let (_, x) = a.col(j);
            let mut s = 0.0f64;
            for &v in x {
                s += v;
            }
            s / nr
        })
        .collect()
}

/// Matrix's `t()` of a `dgCMatrix`: each stored entry kept (explicit zeros included), the
/// result's columns holding their rows in increasing order.
pub fn transpose(a: &CscMatrix) -> CscMatrix {
    let mut p = vec![0usize; a.nrow + 1];
    for &r in &a.i {
        p[r as usize + 1] += 1;
    }
    for k in 0..a.nrow {
        p[k + 1] += p[k];
    }
    let mut next = p.clone();
    let nnz = a.x.len();
    let mut i = vec![0u32; nnz];
    let mut x = vec![0.0; nnz];
    for j in 0..a.ncol {
        let (rows, vals) = a.col(j);
        for (&r, &v) in rows.iter().zip(vals) {
            let q = &mut next[r as usize];
            i[*q] = j as u32;
            x[*q] = v;
            *q += 1;
        }
    }
    CscMatrix { nrow: a.ncol, ncol: a.nrow, p, i, x }
}

/// irlba's `A` when it is a `dgCMatrix` (`m x n`) and `center` is given (or not): the products
/// are Matrix's (CHOLMOD's `cholmod_sdmult`), each followed by irlba's implicit centring.
pub struct SparseCentered<'a> {
    a: &'a CscMatrix,
    /// `A` row by row (`t(A)` in CSC form), for `A %*% v` split by rows
    rows: Option<CscMatrix>,
    center: Option<&'a [f64]>,
    threads: usize,
}

/// Below this many stored entries a product is not split (for speed only).
const MIN_SPLIT_NNZ: usize = 1 << 18;

impl<'a> SparseCentered<'a> {
    /// `A` (`m x n`, a valid `dgCMatrix`) with an optional `center` (`n` values); `threads` only
    /// changes the speed.
    pub fn new(a: &'a CscMatrix, center: Option<&'a [f64]>, threads: usize) -> SparseCentered<'a> {
        if let Some(c) = center {
            assert_eq!(c.len(), a.ncol, "SparseCentered: center must have ncol(A) values");
        }
        let threads = threads.max(1);
        let rows = (threads > 1 && a.x.len() >= MIN_SPLIT_NNZ).then(|| transpose(a));
        SparseCentered { a, rows, center, threads }
    }

    /// `cross(center, VJ)`: `t(center) %*% VJ`, R's `matprod` of a `1 x n` matrix and a vector.
    fn cross_center(center: &[f64], v: &[f64]) -> f64 {
        blas::matprod(center, 1, center.len(), v, v.len(), 1)[0]
    }
}

/// `t(A) %*% w` for the columns `j0..j0 + out.len()` of `a` (`cholmod_sdmult`, `transpose = 1`).
fn atw_cols(a: &CscMatrix, w: &[f64], j0: usize, out: &mut [f64]) {
    for (k, o) in out.iter_mut().enumerate() {
        let (rows, vals) = a.col(j0 + k);
        let mut yj = 0.0f64;
        for (&r, &v) in rows.iter().zip(vals) {
            yj += v * w[r as usize];
        }
        // y[j] (cleared to 0 by beta = 0) += alpha * yj
        let mut y = 0.0f64;
        y += 1.0 * yj;
        *o = y;
    }
}

/// Rows `i0..i0 + out.len()` of `A %*% v`, from `t(A)` in CSC form: row `i`'s entries in
/// increasing column order, the order in which `cholmod_sdmult` (`transpose = 0`) adds them.
fn av_rows(t: &CscMatrix, v: &[f64], i0: usize, out: &mut [f64]) {
    for (k, o) in out.iter_mut().enumerate() {
        let (cols, vals) = t.col(i0 + k);
        let mut y = 0.0f64;
        for (&c, &x) in cols.iter().zip(vals) {
            let xj = 1.0 * v[c as usize];
            y += x * xj;
        }
        *o = y;
    }
}

/// Runs `f(start, piece)` on up to `threads` contiguous pieces of `out`.
fn split(out: &mut [f64], threads: usize, f: impl Fn(usize, &mut [f64]) + Sync) {
    let len = out.len();
    let t = threads.min(len).max(1);
    if t == 1 {
        f(0, out);
        return;
    }
    let chunk = len.div_ceil(t);
    std::thread::scope(|s| {
        let f = &f;
        for (c, piece) in out.chunks_mut(chunk).enumerate() {
            s.spawn(move || f(c * chunk, piece));
        }
    });
}

impl Operator for SparseCentered<'_> {
    fn nrow(&self) -> usize {
        self.a.nrow
    }

    fn ncol(&self) -> usize {
        self.a.ncol
    }

    fn oknum(&self) -> bool {
        // oknum(A) for a Matrix: okatomic(as.numeric(A@x))
        let x = &self.a.x;
        x.len() == 1 || x.iter().all(|v| v.is_finite())
    }

    fn dense(&self) -> Cow<'_, [f64]> {
        // A <- as.matrix(A); A <- A - rep(1, NROW(A)) %*% t(center) (each product 1 * c, exact)
        let (m, n) = (self.a.nrow, self.a.ncol);
        let mut d = vec![0.0; m * n];
        for j in 0..n {
            let (rows, vals) = self.a.col(j);
            for (&r, &v) in rows.iter().zip(vals) {
                d[r as usize + j * m] = v;
            }
            if let Some(c) = self.center {
                for x in &mut d[j * m..(j + 1) * m] {
                    *x -= c[j];
                }
            }
        }
        Cow::Owned(d)
    }

    fn av(&self, v: &[f64], out: &mut [f64]) {
        let a = self.a;
        assert!(v.len() == a.ncol && out.len() == a.nrow, "SparseCentered::av: wrong lengths");
        match &self.rows {
            Some(t) => split(out, self.threads, |i0, o| av_rows(t, v, i0, o)),
            None => {
                // cholmod_sdmult, transpose = 0: y = 0, then y[Ai[p]] += Ax[p] * (1 * x[j])
                out.fill(0.0);
                for (j, &vj) in v.iter().enumerate() {
                    let xj = 1.0 * vj;
                    let (rows, vals) = a.col(j);
                    for (&r, &x) in rows.iter().zip(vals) {
                        out[r as usize] += x * xj;
                    }
                }
            }
        }
        if let Some(c) = self.center {
            // W[, j_w] <- W[, j_w] - drop(cross(center, VJ))
            let s = Self::cross_center(c, v);
            for o in out.iter_mut() {
                *o -= s;
            }
        }
    }

    fn atw(&self, w: &[f64], out: &mut [f64]) {
        let a = self.a;
        assert!(w.len() == a.nrow && out.len() == a.ncol, "SparseCentered::atw: wrong lengths");
        let threads = if a.x.len() >= MIN_SPLIT_NNZ { self.threads } else { 1 };
        split(out, threads, |j0, o| atw_cols(a, w, j0, o));
        if let Some(c) = self.center {
            // sub <- sum(W[, j_w]) * center; F <- F - sub
            let s = rcompat::sum(w, false);
            for (o, &cj) in out.iter_mut().zip(c) {
                *o -= s * cj;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> CscMatrix {
        // 4 x 3, an explicit zero in column 1
        CscMatrix { nrow: 4, ncol: 3, p: vec![0, 2, 4, 7], i: vec![0, 2, 1, 3, 0, 1, 3], x: vec![1.5, -2.0, 0.0, 3.25, 0.5, 7.0, -1.0] }
    }

    #[test]
    fn transpose_keeps_entries() {
        let a = example();
        let t = transpose(&a);
        t.validate().unwrap();
        assert_eq!((t.nrow, t.ncol), (3, 4));
        assert_eq!(t.p, vec![0, 2, 4, 5, 7]);
        assert_eq!(t.i, vec![0, 2, 1, 2, 0, 1, 2]);
        assert_eq!(t.x, vec![1.5, 0.5, 0.0, 7.0, -2.0, 3.25, -1.0]);
        assert_eq!(transpose(&t), a);
    }

    #[test]
    fn products_match_dense_and_split() {
        let a = example();
        let center = compute_center(&a);
        assert_eq!(center, vec![(1.5 + -2.0) / 4.0, (0.0 + 3.25) / 4.0, (0.5 + 7.0 + -1.0) / 4.0]);
        let one = SparseCentered::new(&a, Some(&center), 1);
        let d = one.dense();
        let v = [0.3, -1.2, 2.5];
        let w = [1.0, -0.5, 0.25, 2.0];
        let (mut av, mut atw) = (vec![0.0; 4], vec![0.0; 3]);
        one.av(&v, &mut av);
        one.atw(&w, &mut atw);
        for i in 0..4 {
            let e: f64 = (0..3).map(|j| d[i + j * 4] * v[j]).sum();
            assert!((av[i] - e).abs() < 1e-12);
        }
        for j in 0..3 {
            let e: f64 = (0..4).map(|i| d[i + j * 4] * w[i]).sum();
            assert!((atw[j] - e).abs() < 1e-12);
        }
        // the row-wise route gives the same bits
        let t = transpose(&a);
        let mut av2 = vec![f64::NAN; 4];
        split(&mut av2, 3, |i0, o| av_rows(&t, &v, i0, o));
        let mut av1 = vec![0.0; 4];
        SparseCentered::new(&a, None, 1).av(&v, &mut av1);
        assert_eq!(av1.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), av2.iter().map(|x| x.to_bits()).collect::<Vec<_>>());
    }
}
