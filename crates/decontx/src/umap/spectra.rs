//! U4's eigensolver: RSpectra 0.16-2's `eigs_sym(L, k, which = "SM", opts = list(tol = 1e-4))` on a
//! `dgCMatrix` (`lower = TRUE`): Spectra's `SymEigsSolver<double, SMALLEST_MAGN, MatProd_sym_dgCMatrix>`
//! (`SymEigsBase.h`, `LinAlg/Lanczos.h`, `LinAlg/Arnoldi.h`, `LinAlg/TridiagEigen.h`, the `TridiagQR` of
//! `LinAlg/UpperHessenbergQR.h`, `Util/SimpleRandom.h`, `Util/SelectionRule.h`) with `ncv = min(n, max(2k + 1,
//! 20))`, `maxitr = 1000` and Spectra's own start vector (`SimpleRandom(0)`), statement by statement.
//!
//! Every product is Eigen 3.4's (RcppEigen 0.3.4.0.2, compiled with SSE2 and no FMA), and its order of
//! summation is reproduced:
//! - `x.dot(y)` and `x.norm()` ([`dot`]): the linear vectorized reduction from index 0 (the expressions have no
//!   direct access, so no alignment peeling), two packet accumulators of two lanes over blocks of four, then the
//!   remainder;
//! - `A * v` for a column-major `A` ([`gemv_n`]): each row's sum over the columns in order, then `res + alpha *
//!   sum`;
//! - `A.transpose() * v` ([`gemv_t`]): each column's two-lane packet sum over pairs of rows, the lanes added, then
//!   the odd row;
//! - `V * R` with fewer than four columns: the block-panel kernel's one-column paths, each entry a sum over the
//!   depth in order ([`gemv_n`] column by column);
//! - the sparse self-adjoint product (`selfadjointView<Lower>() * x`,
//!   `sparse_selfadjoint_time_dense_product`), column by column;
//! - Givens rotations: element by element, as Eigen's scalar and vectorized paths agree bit for bit.

use scio::CscMatrix;

/// `x.dot(y)` (also `squaredNorm` with `y = x`): Eigen's `redux_impl<..., LinearVectorizedTraversal,
/// NoUnrolling>` with `alignedStart = 0` and packets of two.
pub fn dot(x: &[f64], y: &[f64]) -> f64 {
    let size = x.len();
    let aligned_size2 = (size / 4) * 4;
    let aligned_size = (size / 2) * 2;
    let p = |i: usize| (x[i] * y[i], x[i + 1] * y[i + 1]);
    if aligned_size == 0 {
        let mut res = x[0] * y[0];
        for i in 1..size {
            res += x[i] * y[i];
        }
        return res;
    }
    let mut p0 = p(0);
    if aligned_size > 2 {
        let mut p1 = p(2);
        let mut i = 4;
        while i < aligned_size2 {
            let a = p(i);
            let b = p(i + 2);
            p0 = (p0.0 + a.0, p0.1 + a.1);
            p1 = (p1.0 + b.0, p1.1 + b.1);
            i += 4;
        }
        p0 = (p0.0 + p1.0, p0.1 + p1.1);
        if aligned_size > aligned_size2 {
            let a = p(aligned_size2);
            p0 = (p0.0 + a.0, p0.1 + a.1);
        }
    }
    let mut res = p0.0 + p0.1;
    for i in aligned_size..size {
        res += x[i] * y[i];
    }
    res
}

/// `x.norm()`: `sqrt(squaredNorm())`.
pub fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}

/// `res = alpha * A %*% v + res` for `A` (`n x k`, column-major, leading dimension `ld`): Eigen's column-major
/// GEMV, each row's sum over the `k` columns in order (fewer than 128 columns: one block).
pub fn gemv_n(a: &[f64], ld: usize, n: usize, k: usize, v: &[f64], alpha: f64, res: &mut [f64]) {
    for i in 0..n {
        let mut c = 0.0;
        for j in 0..k {
            c += a[j * ld + i] * v[j];
        }
        res[i] = c * alpha + res[i];
    }
}

/// `res = A.transpose() %*% f` for `A` (`n x k`, column-major, leading dimension `ld`), `res` zeroed first, as
/// `res.noalias() = A.transpose() * f`: Eigen's row-major GEMV.
pub fn gemv_t(a: &[f64], ld: usize, n: usize, k: usize, f: &[f64], res: &mut [f64]) {
    for c in 0..k {
        let col = &a[c * ld..c * ld + n];
        let (mut l0, mut l1) = (0.0, 0.0);
        let mut j = 0;
        while j + 2 <= n {
            l0 += col[j] * f[j];
            l1 += col[j + 1] * f[j + 1];
            j += 2;
        }
        let mut cc = l0 + l1;
        while j < n {
            cc += col[j] * f[j];
            j += 1;
        }
        res[c] = 0.0 + 1.0 * cc;
    }
}

/// `y = L.selfadjointView<Lower>() * x` for a column-major sparse `L` (rows increasing in each column).
pub fn sym_lower_product(l: &CscMatrix, x: &[f64], y: &mut [f64]) {
    for v in y.iter_mut() {
        *v = 0.0;
    }
    for j in 0..l.ncol {
        let (rows, vals) = l.col(j);
        let mut t = 0;
        while t < rows.len() && (rows[t] as usize) < j {
            t += 1;
        }
        if t < rows.len() && rows[t] as usize == j {
            y[j] += 1.0 * vals[t] * x[j];
            t += 1;
        }
        let rhs_j = 1.0 * x[j];
        let mut res_j = 0.0;
        while t < rows.len() {
            let (i, lij) = (rows[t] as usize, vals[t]);
            res_j += lij * x[i];
            y[i] += lij * rhs_j;
            t += 1;
        }
        y[j] += 1.0 * res_j;
    }
}

/// Spectra's `SimpleRandom`: Park-Miller with Schrage's trick, values in `[-0.5, 0.5)`.
struct SimpleRandom {
    rand: i64,
}

impl SimpleRandom {
    const A: u64 = 16807;
    const MAX: u64 = 2147483647;

    fn new(seed: u64) -> SimpleRandom {
        SimpleRandom { rand: if seed != 0 { (seed & Self::MAX) as i64 } else { 1 } }
    }

    fn next_long_rand(seed: i64) -> i64 {
        let mut lo: u64 = Self::A.wrapping_mul((seed & 0xFFFF) as u64);
        let hi: u64 = Self::A.wrapping_mul((seed as u64) >> 16);
        lo = lo.wrapping_add((hi & 0x7FFF) << 16);
        if lo > Self::MAX {
            lo &= Self::MAX;
            lo += 1;
        }
        lo = lo.wrapping_add(hi >> 15);
        if lo > Self::MAX {
            lo &= Self::MAX;
            lo += 1;
        }
        lo as i64
    }

    fn random_vec(&mut self, len: usize) -> Vec<f64> {
        (0..len)
            .map(|_| {
                self.rand = Self::next_long_rand(self.rand);
                self.rand as f64 / Self::MAX as f64 - 0.5
            })
            .collect()
    }
}

/// Eigen's `numext::hypot` for reals (`positive_real_hypot(|x|, |y|)`).
fn hypot(x: f64, y: f64) -> f64 {
    let (x, y) = (x.abs(), y.abs());
    if x.is_infinite() || y.is_infinite() {
        return f64::INFINITY;
    }
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    let p = if x < y { y } else { x };
    if p == 0.0 {
        return 0.0;
    }
    let qp = (if x < y { x } else { y }) / p;
    p * (1.0 + qp * qp).sqrt()
}

/// `JacobiRotation::makeGivens(p, q)` for reals: `(c, s)`.
fn make_givens(p: f64, q: f64) -> (f64, f64) {
    if q == 0.0 {
        (if p < 0.0 { -1.0 } else { 1.0 }, 0.0)
    } else if p == 0.0 {
        (0.0, if q < 0.0 { 1.0 } else { -1.0 })
    } else if p.abs() > q.abs() {
        let t = q / p;
        let mut u = (1.0 + t * t).sqrt();
        if p < 0.0 {
            u = -u;
        }
        let c = 1.0 / u;
        (c, -t * c)
    } else {
        let t = p / q;
        let mut u = (1.0 + t * t).sqrt();
        if q < 0.0 {
            u = -u;
        }
        let s = -1.0 / u;
        (-t * s, s)
    }
}

/// Spectra's `TridiagEigen`: eigenvalues (unsorted, as the QR leaves them) and eigenvectors (`m x m`) of the
/// symmetric tridiagonal part of `h` (`m x m`, column-major).
fn tridiag_eigen(h: &[f64], m: usize) -> (Vec<f64>, Vec<f64>) {
    let mut evecs = vec![0.0; m * m];
    for i in 0..m {
        evecs[i * m + i] = 1.0;
    }
    let near0 = f64::MIN_POSITIVE * 10.0;
    let dmax = (0..m).map(|i| h[i * m + i].abs()).fold(f64::NEG_INFINITY, |a, b| if a < b { b } else { a });
    let smax = (0..m - 1).map(|i| h[i * m + i + 1].abs()).fold(f64::NEG_INFINITY, |a, b| if a < b { b } else { a });
    let scale = if dmax < smax { smax } else { dmax };
    if scale < near0 {
        return (vec![0.0; m], evecs);
    }
    let mut diag: Vec<f64> = (0..m).map(|i| h[i * m + i] / scale).collect();
    let mut sub: Vec<f64> = (0..m - 1).map(|i| h[i * m + i + 1] / scale).collect();
    let consider_zero = f64::MIN_POSITIVE;
    let precision = 2.0 * f64::EPSILON;
    let mut end = m as isize - 1;
    let mut start;
    let mut iter = 0usize;
    while end > 0 {
        let e = end as usize;
        let s0 = 0usize;
        let _ = s0;
        for i in 0..e {
            if sub[i].abs() <= consider_zero || sub[i].abs() <= (diag[i].abs() + diag[i + 1].abs()) * precision {
                sub[i] = 0.0;
            }
        }
        while end > 0 && sub[end as usize - 1] == 0.0 {
            end -= 1;
        }
        if end <= 0 {
            break;
        }
        iter += 1;
        if iter > 30 * m {
            panic!("TridiagEigen: eigen decomposition failed");
        }
        start = end - 1;
        while start > 0 && sub[start as usize - 1] != 0.0 {
            start -= 1;
        }
        qr_step(&mut diag, &mut sub, start as usize, end as usize, &mut evecs, m);
    }
    for d in diag.iter_mut() {
        *d *= scale;
    }
    (diag, evecs)
}

/// `TridiagEigen::tridiagonal_qr_step`.
fn qr_step(diag: &mut [f64], sub: &mut [f64], start: usize, end: usize, q: &mut [f64], n: usize) {
    let td = (diag[end - 1] - diag[end]) * 0.5;
    let e = sub[end - 1];
    let mut mu = diag[end];
    if td == 0.0 {
        mu -= e.abs();
    } else {
        let e2 = sub[end - 1] * sub[end - 1];
        let h = hypot(td, e);
        if e2 == 0.0 {
            mu -= (e / (td + if td > 0.0 { 1.0 } else { -1.0 })) * (e / h);
        } else {
            mu -= e2 / (td + if td > 0.0 { h } else { -h });
        }
    }
    let mut x = diag[start] - mu;
    let mut z = sub[start];
    for k in start..end {
        let (c, s) = make_givens(x, z);
        let sdk = s * diag[k] + c * sub[k];
        let dkp1 = s * sub[k] + c * diag[k + 1];
        diag[k] = c * (c * diag[k] - s * sub[k]) - s * (c * sub[k] - s * diag[k + 1]);
        diag[k + 1] = s * sdk + c * dkp1;
        sub[k] = c * sdk - s * dkp1;
        if k > start {
            sub[k - 1] = c * sub[k - 1] - s * z;
        }
        x = sub[k];
        if k < end - 1 {
            z = -s * sub[k + 1];
            sub[k + 1] = c * sub[k + 1];
        }
        // q.applyOnTheRight(k, k + 1, rot): rot.transpose() = (c, -s)
        let (cc, ss) = (c, -s);
        for i in 0..n {
            let xi = q[k * n + i];
            let yi = q[(k + 1) * n + i];
            q[k * n + i] = cc * xi + ss * yi;
            q[(k + 1) * n + i] = -ss * xi + cc * yi;
        }
    }
}

/// `UpperHessenbergQR::compute_rotation`.
fn compute_rotation(x: f64, y: f64) -> (f64, f64, f64) {
    let xsign = ((x > 0.0) as i32 - (x < 0.0) as i32) as f64;
    let ysign = ((y > 0.0) as i32 - (y < 0.0) as i32) as f64;
    let xabs = x * xsign;
    let yabs = y * ysign;
    if xabs > yabs {
        let ratio = yabs / xabs;
        let common = (1.0 + ratio * ratio).sqrt();
        let c = xsign / common;
        let r = xabs * common;
        let s = -y / r;
        (r, c, s)
    } else {
        if yabs == 0.0 {
            return (0.0, 1.0, 0.0);
        }
        let ratio = xabs / yabs;
        let common = (1.0 + ratio * ratio).sqrt();
        let s = -ysign / common;
        let r = yabs * common;
        let c = x / r;
        (r, c, s)
    }
}

/// Spectra's `TridiagQR` of `h - shift * I` (`m x m`).
struct TridiagQr {
    m: usize,
    shift: f64,
    diag: Vec<f64>,
    usub: Vec<f64>,
    cos: Vec<f64>,
    sin: Vec<f64>,
}

impl TridiagQr {
    fn compute(h: &[f64], m: usize, shift: f64) -> TridiagQr {
        let mut diag: Vec<f64> = (0..m).map(|i| h[i * m + i] - shift).collect();
        let mut lsub: Vec<f64> = (0..m - 1).map(|i| h[i * m + i + 1]).collect();
        let mut usub = lsub.clone();
        let mut usub2 = vec![0.0; m.saturating_sub(2)];
        let mut cos = vec![0.0; m - 1];
        let mut sin = vec![0.0; m - 1];
        let n1 = m - 1;
        for i in 0..n1 {
            let (r, c, s) = compute_rotation(diag[i], lsub[i]);
            cos[i] = c;
            sin[i] = s;
            diag[i] = r;
            lsub[i] = 0.0;
            let tmp = usub[i];
            usub[i] = c * tmp - s * diag[i + 1];
            diag[i + 1] = s * tmp + c * diag[i + 1];
            if i < n1 - 1 {
                usub2[i] = -s * usub[i + 1];
                usub[i + 1] *= c;
            }
        }
        TridiagQr { m, shift, diag, usub, cos, sin }
    }

    /// `matrix_QtHQ(dest)`.
    fn qt_h_q(&self) -> Vec<f64> {
        let m = self.m;
        let mut d = vec![0.0; m * m];
        for i in 0..m {
            d[i * m + i] = self.diag[i];
        }
        for i in 0..m - 1 {
            let (c, s) = (self.cos[i], self.sin[i]);
            let m11 = d[i * m + i];
            let m12 = self.usub[i];
            let m22 = self.diag[i + 1];
            d[i * m + i] = c * m11 - s * m12;
            d[i * m + i + 1] = -s * m22;
            d[(i + 1) * m + i + 1] = c * m22;
        }
        // dest.diagonal(1) = dest.diagonal(-1)
        for i in 0..m - 1 {
            d[(i + 1) * m + i] = d[i * m + i + 1];
        }
        for i in 0..m {
            d[i * m + i] += self.shift;
        }
        d
    }

    /// `apply_YQ(Y)` for `Y` (`nrow x m`, column-major).
    fn apply_yq(&self, y: &mut [f64], nrow: usize) {
        for i in 0..self.m - 1 {
            let (c, s) = (self.cos[i], self.sin[i]);
            for j in 0..nrow {
                let tmp = y[i * nrow + j];
                let yi1 = y[(i + 1) * nrow + j];
                y[i * nrow + j] = c * tmp - s * yi1;
                y[(i + 1) * nrow + j] = s * tmp + c * yi1;
            }
        }
    }
}

/// The selection rules' keys (`SortingTarget`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Rule {
    SmallestMagn,
    LargestAlge,
}

/// `SortEigenvalue<double, rule>(vals).index()`: the indices by increasing key. `std::sort` is not stable;
/// ties, which the Lanczos Ritz values do not have in practice, keep the input order here (`ties` counts them).
fn sort_index(vals: &[f64], rule: Rule, ties: &mut usize) -> Vec<usize> {
    let key = |v: f64| match rule {
        Rule::SmallestMagn => v.abs(),
        Rule::LargestAlge => -v,
    };
    let mut idx: Vec<usize> = (0..vals.len()).collect();
    idx.sort_by(|&a, &b| key(vals[a]).partial_cmp(&key(vals[b])).unwrap_or(std::cmp::Ordering::Equal));
    *ties += idx.windows(2).filter(|w| key(vals[w[0]]) == key(vals[w[1]])).count();
    idx
}

/// The Lanczos factorization (`Lanczos` over `Arnoldi`).
struct Lanczos<'a> {
    op: &'a CscMatrix,
    n: usize,
    m: usize,
    k: usize,
    v: Vec<f64>,
    h: Vec<f64>,
    f: Vec<f64>,
    beta: f64,
    nmatop: usize,
}

impl Lanczos<'_> {
    fn perform_op(&mut self, x: &[f64], y: &mut [f64]) {
        sym_lower_product(self.op, x, y);
        self.nmatop += 1;
    }

    fn init(&mut self, v0: &[f64]) -> Result<(), String> {
        let (n, m) = (self.n, self.m);
        self.v = vec![0.0; n * m];
        self.h = vec![0.0; m * m];
        self.f = vec![0.0; n];
        let v0norm = norm(v0);
        if v0norm < f64::MIN_POSITIVE * 10.0 {
            return Err("initial residual vector cannot be zero".into());
        }
        for i in 0..n {
            self.v[i] = v0[i] / v0norm;
        }
        let mut w = vec![0.0; n];
        let v: Vec<f64> = self.v[..n].to_vec();
        self.perform_op(&v, &mut w);
        self.h[0] = dot(&v, &w);
        for i in 0..n {
            self.f[i] = w[i] - v[i] * self.h[0];
        }
        let maxabs = self.f.iter().fold(f64::NEG_INFINITY, |a, &b| if a < b.abs() { b.abs() } else { a });
        if maxabs < f64::EPSILON {
            self.f.iter_mut().for_each(|x| *x = 0.0);
            self.beta = 0.0;
        } else {
            self.beta = norm(&self.f);
        }
        self.k = 1;
        Ok(())
    }

    /// `expand_basis(V[, 0..cols], seed, f, fnorm)`.
    fn expand_basis(&mut self, cols: usize, seed: u64) {
        let n = self.n;
        let thresh = f64::EPSILON * (n as f64).sqrt();
        let mut vf = vec![0.0; cols];
        for iter in 0..5u64 {
            let mut rng = SimpleRandom::new(seed + 123 * iter);
            self.f = rng.random_vec(n);
            gemv_t(&self.v, n, n, cols, &self.f, &mut vf);
            gemv_n(&self.v, n, n, cols, &vf, -1.0, &mut self.f);
            self.beta = norm(&self.f);
            if self.beta >= thresh {
                return;
            }
        }
    }

    fn factorize_from(&mut self, from_k: usize, to_m: usize) {
        if to_m <= from_k {
            return;
        }
        let (n, m) = (self.n, self.m);
        let beta_thresh = f64::EPSILON * (n as f64).sqrt();
        let mut vf = vec![0.0; to_m];
        let mut w = vec![0.0; n];
        // m_fac_H.rightCols(m - from_k).setZero(); m_fac_H.block(from_k, 0, m - from_k, from_k).setZero()
        for c in from_k..m {
            for r in 0..m {
                self.h[c * m + r] = 0.0;
            }
        }
        for c in 0..from_k {
            for r in from_k..m {
                self.h[c * m + r] = 0.0;
            }
        }
        for i in from_k..to_m {
            let mut restart = false;
            if self.beta < f64::MIN_POSITIVE * 10.0 {
                self.expand_basis(i, 2 * i as u64);
                restart = true;
            }
            for r in 0..n {
                self.v[i * n + r] = self.f[r] / self.beta;
            }
            self.h[(i - 1) * m + i] = if restart { 0.0 } else { self.beta };
            let v: Vec<f64> = self.v[i * n..(i + 1) * n].to_vec();
            self.perform_op(&v, &mut w);
            self.h[i * m + i - 1] = self.h[(i - 1) * m + i];
            self.h[i * m + i] = dot(&v, &w);
            if restart {
                for r in 0..n {
                    self.f[r] = w[r] - self.h[i * m + i] * v[r];
                }
            } else {
                let (h1, h2) = (self.h[(i - 1) * m + i], self.h[i * m + i]);
                for r in 0..n {
                    self.f[r] = w[r] - h1 * self.v[(i - 1) * n + r] - h2 * v[r];
                }
            }
            self.beta = norm(&self.f);
            let i1 = i + 1;
            gemv_t(&self.v, n, n, i1, &self.f, &mut vf[..i1]);
            let mut ortho_err = vf[..i1].iter().fold(f64::NEG_INFINITY, |a, &b| if a < b.abs() { b.abs() } else { a });
            let mut count = 0;
            while count < 5 && ortho_err > f64::EPSILON * self.beta {
                if self.beta < beta_thresh {
                    self.f.iter_mut().for_each(|x| *x = 0.0);
                    self.beta = 0.0;
                    break;
                }
                let vfh: Vec<f64> = vf[..i1].to_vec();
                gemv_n(&self.v, n, n, i1, &vfh, -1.0, &mut self.f);
                self.h[i * m + i - 1] += vf[i - 1];
                self.h[(i - 1) * m + i] = self.h[i * m + i - 1];
                self.h[i * m + i] += vf[i];
                self.beta = norm(&self.f);
                gemv_t(&self.v, n, n, i1, &self.f, &mut vf[..i1]);
                ortho_err = vf[..i1].iter().fold(f64::NEG_INFINITY, |a, &b| if a < b.abs() { b.abs() } else { a });
                count += 1;
            }
        }
        self.k = to_m;
    }

    /// `compress_V(Q)` (`Q`: `m x m`).
    fn compress_v(&mut self, q: &[f64]) {
        let (n, m, k) = (self.n, self.m, self.k);
        let mut vs = vec![0.0; n * (k + 1)];
        for i in 0..k {
            let nnz = m - k + i + 1;
            gemv_n(&self.v, n, n, nnz, &q[i * m..i * m + nnz], 1.0, &mut vs[i * n..(i + 1) * n]);
        }
        gemv_n(&self.v, n, n, m, &q[k * m..(k + 1) * m], 1.0, &mut vs[k * n..(k + 1) * n]);
        self.v[..n * (k + 1)].copy_from_slice(&vs);
        let a = q[(k - 1) * m + m - 1];
        let b = self.h[(k - 1) * m + k];
        let fk: Vec<f64> = (0..n).map(|r| self.f[r] * a + self.v[k * n + r] * b).collect();
        self.f = fk;
        self.beta = norm(&self.f);
    }
}

/// What `eigs_sym` returns: the converged eigenvalues and eigenvectors (`n x nconv`), sorted by decreasing
/// value (`LARGEST_ALGE`, `compute`'s default sort), and the counts.
pub struct Eigs {
    pub values: Vec<f64>,
    pub vectors: Vec<f64>,
    pub nconv: usize,
    pub niter: usize,
    pub nops: usize,
    pub ties: usize,
}

/// `eigs_sym(L, nev, which = "SM", opts = list(tol))` with `ncv`, `maxitr`, for `L` (`n x n`, the lower triangle
/// used).
pub fn eigs_sym_sm(l: &CscMatrix, nev: usize, ncv: usize, maxit: usize, tol: f64) -> Result<Eigs, String> {
    let n = l.nrow;
    let ncv = ncv.min(n);
    if nev < 1 || nev > n - 1 || ncv <= nev {
        return Err("eigs_sym: invalid nev or ncv".into());
    }
    let mut fac = Lanczos { op: l, n, m: ncv, k: 0, v: Vec::new(), h: Vec::new(), f: Vec::new(), beta: 0.0, nmatop: 0 };
    let v0 = SimpleRandom::new(0).random_vec(n);
    fac.init(&v0)?;
    let mut ritz_val = vec![0.0; ncv];
    let mut ritz_vec = vec![0.0; ncv * nev];
    let mut ritz_est = vec![0.0; ncv];
    let mut ritz_conv = vec![false; nev];
    let mut ties = 0usize;
    let eps23 = rcompat::libm::pow(f64::EPSILON, 2.0 / 3.0);
    let near0 = f64::MIN_POSITIVE * 10.0;

    let retrieve = |fac: &Lanczos, ritz_val: &mut [f64], ritz_est: &mut [f64], ritz_vec: &mut [f64], ties: &mut usize| {
        let (evals, evecs) = tridiag_eigen(&fac.h, ncv);
        let ind = sort_index(&evals, Rule::SmallestMagn, ties);
        for i in 0..ncv {
            ritz_val[i] = evals[ind[i]];
            ritz_est[i] = evecs[ind[i] * ncv + ncv - 1];
        }
        for i in 0..nev {
            ritz_vec[i * ncv..(i + 1) * ncv].copy_from_slice(&evecs[ind[i] * ncv..(ind[i] + 1) * ncv]);
        }
    };

    fac.factorize_from(1, ncv);
    retrieve(&fac, &mut ritz_val, &mut ritz_est, &mut ritz_vec, &mut ties);
    let mut i = 0;
    while i < maxit {
        // num_converged(tol)
        let mut nconv = 0;
        for j in 0..nev {
            let a = ritz_val[j].abs();
            let thresh = tol * if a < eps23 { eps23 } else { a };
            let resid = ritz_est[j].abs() * fac.beta;
            ritz_conv[j] = resid < thresh;
            nconv += ritz_conv[j] as usize;
        }
        if nconv >= nev {
            break;
        }
        // nev_adjusted(nconv)
        let mut nev_new = nev;
        for j in nev..ncv {
            if ritz_est[j].abs() < near0 {
                nev_new += 1;
            }
        }
        nev_new += nconv.min((ncv - nev_new) / 2);
        if nev_new == 1 && ncv >= 6 {
            nev_new = ncv / 2;
        } else if nev_new == 1 && ncv > 2 {
            nev_new = 2;
        }
        if nev_new > ncv - 1 {
            nev_new = ncv - 1;
        }
        // restart(nev_new)
        let k = nev_new;
        if k < ncv {
            let mut q = vec![0.0; ncv * ncv];
            for d in 0..ncv {
                q[d * ncv + d] = 1.0;
            }
            for r in k..ncv {
                let decomp = TridiagQr::compute(&fac.h, ncv, ritz_val[r]);
                decomp.apply_yq(&mut q, ncv);
                fac.h = decomp.qt_h_q();
                fac.k -= 1;
            }
            fac.compress_v(&q);
            fac.factorize_from(k, ncv);
            retrieve(&fac, &mut ritz_val, &mut ritz_est, &mut ritz_vec, &mut ties);
        }
        i += 1;
    }
    let niter = i + 1;
    // sort_ritzpair(LARGEST_ALGE)
    let ind = sort_index(&ritz_val[..nev], Rule::LargestAlge, &mut ties);
    let new_val: Vec<f64> = ind.iter().map(|&j| ritz_val[j]).collect();
    let mut new_vec = vec![0.0; ncv * nev];
    for (c, &j) in ind.iter().enumerate() {
        new_vec[c * ncv..(c + 1) * ncv].copy_from_slice(&ritz_vec[j * ncv..(j + 1) * ncv]);
    }
    let new_conv: Vec<bool> = ind.iter().map(|&j| ritz_conv[j]).collect();
    // eigenvalues(), eigenvectors(nev): V * ritz_vec_conv, each column a sum over the ncv columns in order
    let conv: Vec<usize> = (0..nev).filter(|&j| new_conv[j]).collect();
    let values: Vec<f64> = conv.iter().map(|&j| new_val[j]).collect();
    let mut vectors = vec![0.0; n * conv.len()];
    for (c, &j) in conv.iter().enumerate() {
        gemv_n(&fac.v, n, n, ncv, &new_vec[j * ncv..(j + 1) * ncv], 1.0, &mut vectors[c * n..(c + 1) * n]);
    }
    Ok(Eigs { nconv: values.len(), values, vectors, niter, nops: fac.nmatop, ties })
}
