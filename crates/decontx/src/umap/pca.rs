//! U1: uwot 0.2.5's `pca_init(X, ndim = 50, center = TRUE, pca_method = "auto")` on the cells x genes matrix
//! (docs/PLAN.md F1 step 4; milestone M37). "auto" picks irlba when `ndim < 0.5 * min(dim(X))`:
//! `irlba::prcomp_irlba(X, n = 50, retx = TRUE, center = TRUE)`, which calls `irlba(A = X, nv = 50, center =
//! colMeans(X))` (implicit centring: each product followed by the centre's correction) and returns
//! `sweep(u, 2, d, "*")`. Every product goes through OpenBLAS ([`pca::Products`]), so the scores are R's bit
//! for bit only under R's kernel. irlba's start vector is `rnorm(ncol)` from R's stream.

use pca::{irlba_op, IrlbaParams, Operator, Products};
use rcompat::rng::RRng;
use std::borrow::Cow;

/// A dense `m x n` matrix with irlba's implicit centring.
pub struct DenseCentered<'a> {
    prod: Products<'a>,
    center: &'a [f64],
}

impl<'a> DenseCentered<'a> {
    pub fn new(a: &'a [f64], m: usize, n: usize, center: &'a [f64], threads: usize) -> DenseCentered<'a> {
        assert_eq!(center.len(), n, "DenseCentered: center must have ncol(A) values");
        DenseCentered { prod: Products::new(a, m, n, threads), center }
    }
}

impl Operator for DenseCentered<'_> {
    fn nrow(&self) -> usize {
        self.prod.m
    }
    fn ncol(&self) -> usize {
        self.prod.n
    }
    fn oknum(&self) -> bool {
        let a = self.prod.a();
        a.len() == 1 || a.iter().all(|v| v.is_finite())
    }
    fn dense(&self) -> Cow<'_, [f64]> {
        let (m, n) = (self.prod.m, self.prod.n);
        let mut d = self.prod.a().to_vec();
        for j in 0..n {
            for x in &mut d[j * m..(j + 1) * m] {
                *x -= self.center[j];
            }
        }
        Cow::Owned(d)
    }
    fn av(&self, v: &[f64], out: &mut [f64]) {
        self.prod.av(v, out);
        // W[, j_w] <- W[, j_w] - drop(cross(center, VJ))
        let s = rcompat::blas::matprod(self.center, 1, self.center.len(), v, v.len(), 1)[0];
        for o in out.iter_mut() {
            *o -= s;
        }
    }
    fn atw(&self, w: &[f64], out: &mut [f64]) {
        self.prod.atw(w, out);
        // sub <- sum(W[, j_w]) * center; F <- F - sub
        let s = rcompat::sum(w, false);
        for (o, &c) in out.iter_mut().zip(self.center) {
            *o -= s * c;
        }
    }
}

/// `pca_init(X, ndim, center = TRUE)` for `X` (`m` cells x `n` genes, column-major), irlba's branch: the
/// scores, `m x ndim` column-major. Draws irlba's start (and any further vectors) from `rng`.
pub fn pca_init(x: &[f64], m: usize, n: usize, ndim: usize, rng: &mut RRng, threads: usize) -> Result<Vec<f64>, String> {
    if (ndim as f64) >= 0.5 * (m.min(n) as f64) {
        return Err(format!("PCA of {m} x {n} into {ndim} dimensions: uwot uses svd() here, which is not ported (at most 100 cells)"));
    }
    // args$center <- colMeans(x)
    let center = rcompat::summary::col_means(x, m, n);
    let op = DenseCentered::new(x, m, n, &center, threads);
    let s = irlba_op(&op, ndim, &IrlbaParams::default(), rng).map_err(|e| e.to_string())?;
    // sweep(s$u, 2, s$d, `*`)
    let mut scores = s.u;
    for (k, &d) in s.d.iter().enumerate() {
        for v in &mut scores[k * m..(k + 1) * m] {
            *v *= d;
        }
    }
    Ok(scores)
}
