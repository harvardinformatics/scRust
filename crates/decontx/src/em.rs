//! decontX 1.8.0's C++ (`src/DecontX.cpp`) and the R steps of `.decontXoneBatch` around it (docs/PLAN.md F1,
//! steps 5 to 7; milestone M35): `decontXInitialize`, the background profile, `decontXEM`, `decontXLogLik` and
//! `calculateNativeMatrix`, statement by statement.
//!
//! Matrices are column-major (`phi` and `eta` are genes x K, as `NumericMatrix`); the counts are
//! `scio::CscMatrix` in R's `dgCMatrix` layout, whose stored entries Eigen's `InnerIterator` visits in the same
//! order (column by column, rows increasing). Labels are 0-based here (`z[j] - 1` in the C++).
//!
//! **Order of the sums.** `new_phi(i, k)` accumulates over the cells of cluster `k` in column order, and
//! `native_total(j)` over cell `j`'s entries in stored order. Each cell belongs to one cluster, so the E-step is
//! split across threads by clusters: a thread owns its clusters' columns of `new_phi` and their cells'
//! `native_total`, and every sum keeps R's order. The log-likelihood is one running sum over every entry, kept
//! serial. No result depends on the number of threads.
//!
//! The C++ is compiled without FMA (M33 read the flags), and Rust contracts nothing, so each `a * b + c` here
//! rounds twice, as there. `log` and `exp` are glibc's ([`rcompat::libm`]).

use rcompat::dirichlet::{fit_dirichlet, DirichletError, FitDirichlet};
use rcompat::libm::{exp, log};
use rcompat::rcpp;
use rcompat::rng::RRng;
use scio::CscMatrix;

/// decontX's `pseudocount`: every call passes `1e-20`.
pub const PSEUDOCOUNT: f64 = 1e-20;

/// `fit_dirichlet`'s defaults, as `decontXEM` calls it (`f(Named("x", theta_raw))`): `maxit = 1e5`,
/// `abstol = .1`, no `const`.
pub const FIT_MAXIT: i32 = 100_000;
pub const FIT_ABSTOL: f64 = 0.1;

/// `phi` or `eta`: genes x K, column-major.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    pub nrow: usize,
    pub k: usize,
    pub x: Vec<f64>,
}

impl Profile {
    pub fn col(&self, k: usize) -> &[f64] {
        &self.x[k * self.nrow..(k + 1) * self.nrow]
    }

    /// `matrix(v, length(v), k)`: `v` repeated in `k` columns.
    pub fn repeated(v: &[f64], k: usize) -> Profile {
        let mut x = Vec::with_capacity(v.len() * k);
        for _ in 0..k {
            x.extend_from_slice(v);
        }
        Profile { nrow: v.len(), k, x }
    }
}

/// The cells of each cluster, in column order.
pub fn members(z: &[u32], k: usize) -> Vec<Vec<usize>> {
    let mut m = vec![Vec::new(); k];
    for (j, &c) in z.iter().enumerate() {
        m[c as usize].push(j);
    }
    m
}

/// `new_x(_, i) = new_x(_, i) / colsum[i]` for every column.
fn normalize_columns(x: &mut [f64], nrow: usize, colsum: &[f64]) {
    for (c, &s) in colsum.iter().enumerate() {
        for v in &mut x[c * nrow..(c + 1) * nrow] {
            *v /= s;
        }
    }
}

/// `new_eta(j, i) = phi_rowsum[j] - new_phi(j, i)`, with `rowSums` from Rcpp's sugar.
fn eta_from_phi(phi: &[f64], nrow: usize, k: usize) -> Vec<f64> {
    let rowsum = rcpp::row_sums(phi, nrow, k);
    let mut eta = vec![0.0; nrow * k];
    for c in 0..k {
        for r in 0..nrow {
            eta[c * nrow + r] = rowsum[r] - phi[c * nrow + r];
        }
    }
    eta
}

/// `decontXInitialize(counts, theta, z, pseudocount)`: `phi` and `eta`, each starting at the pseudocount;
/// `phi(i, k) += x * theta(j)` over the stored entries; `eta` from `phi`'s row sums; both normalised by their
/// column sums (both sums taken before either is normalised).
pub fn initialize(m: &CscMatrix, theta: &[f64], z: &[u32], k: usize) -> (Profile, Profile) {
    let g = m.nrow;
    let mut phi = vec![PSEUDOCOUNT; g * k];
    for j in 0..m.ncol {
        let (rows, xs) = m.col(j);
        let c = z[j] as usize;
        for (&i, &x) in rows.iter().zip(xs) {
            phi[c * g + i as usize] += x * theta[j];
        }
    }
    let mut eta = eta_from_phi(&phi, g, k);
    let phi_colsum = rcpp::col_sums(&phi, g, k);
    let eta_colsum = rcpp::col_sums(&eta, g, k);
    normalize_columns(&mut phi, g, &phi_colsum);
    normalize_columns(&mut eta, g, &eta_colsum);
    (Profile { nrow: g, k, x: phi }, Profile { nrow: g, k, x: eta })
}

/// The background profile (`.decontXoneBatch` with `countsBackground`): `eta_tilda = rowSums(background) +
/// 1e-20` with Matrix's `rowSums` of a `dgCMatrix` (a `double` per row from 0, the stored entries added in
/// order: `Csparse_rowsum` in Matrix 1.7-6's `sparse.c`), over the columns `cols` of `raw` (the background's
/// barcodes, in order), then `eta = eta_tilda / sum(eta_tilda)` with base R's long-double `sum`.
pub fn background_profile(raw: &CscMatrix, cols: &[usize]) -> (Vec<f64>, Vec<f64>) {
    let mut rowsum = vec![0.0; raw.nrow];
    for &j in cols {
        let (rows, xs) = raw.col(j);
        for (&i, &x) in rows.iter().zip(xs) {
            rowsum[i as usize] += x;
        }
    }
    let tilda: Vec<f64> = rowsum.iter().map(|&v| v + 1e-20).collect();
    let s = rcompat::summary::sum(&tilda, false);
    let eta = tilda.iter().map(|&v| v / s).collect();
    (tilda, eta)
}

/// Matrix's `colSums` of a `dgCMatrix` (`Csparse_colsum`): a `double` per column from 0, in stored order.
pub fn col_sums(m: &CscMatrix) -> Vec<f64> {
    (0..m.ncol).map(|j| m.col(j).1.iter().fold(0.0, |s, &v| s + v)).collect()
}

/// Splits the clusters among `threads` (each cluster whole), balancing their stored entries; each group in
/// increasing cluster order. Which thread does a cluster changes no result.
pub fn groups(m: &CscMatrix, members: &[Vec<usize>], threads: usize) -> Vec<Vec<usize>> {
    let t = threads.max(1).min(members.len().max(1));
    let mut load: Vec<(usize, usize)> = members.iter().enumerate().map(|(c, js)| (js.iter().map(|&j| m.p[j + 1] - m.p[j]).sum(), c)).collect();
    load.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut bins: Vec<(usize, Vec<usize>)> = vec![(0, Vec::new()); t];
    for (n, c) in load {
        let b = bins.iter_mut().min_by_key(|b| b.0).unwrap();
        b.0 += n;
        b.1.push(c);
    }
    bins.into_iter().map(|(_, mut cs)| {
        cs.sort_unstable();
        cs
    }).filter(|cs| !cs.is_empty()).collect()
}

/// The E-step of cluster `c` (the loop over the stored entries of its cells, in column order): its column of
/// `new_phi`, and each of its cells' `native_total`, in `out` (indexed like `cells`).
fn e_step_cluster(m: &CscMatrix, theta: &[f64], eta: &Profile, phi: &Profile, c: usize, cells: &[usize], col: &mut [f64], out: &mut Vec<f64>) {
    let (pc, ec) = (phi.col(c), eta.col(c));
    for &j in cells {
        let (rows, xs) = m.col(j);
        let th = theta[j];
        let mut nt = 0.0;
        for (&i, &x) in rows.iter().zip(xs) {
            let i = i as usize;
            let pnative = (pc[i] + PSEUDOCOUNT) * (th + PSEUDOCOUNT);
            let pcontamin = (ec[i] + PSEUDOCOUNT) * (1.0 - th + PSEUDOCOUNT);
            let normp = pnative / (pcontamin + pnative);
            let px = normp * x;
            col[i] += px;
            nt += px;
        }
        out.push(nt);
    }
}

/// `new_phi` (unnormalised) and `native_total`, split by clusters across threads ([`groups`]).
fn e_step(m: &CscMatrix, theta: &[f64], eta: &Profile, phi: &Profile, members: &[Vec<usize>], groups: &[Vec<usize>]) -> (Vec<f64>, Vec<f64>) {
    let (g, k) = (phi.nrow, phi.k);
    let mut new_phi = vec![0.0; g * k];
    let mut native_total = vec![0.0; m.ncol];
    let run = |cs: &[usize]| -> Vec<(usize, Vec<f64>, Vec<f64>)> {
        cs.iter()
            .map(|&c| {
                let mut col = vec![0.0; g];
                let mut nt = Vec::with_capacity(members[c].len());
                e_step_cluster(m, theta, eta, phi, c, &members[c], &mut col, &mut nt);
                (c, col, nt)
            })
            .collect()
    };
    let results: Vec<(usize, Vec<f64>, Vec<f64>)> = if groups.len() <= 1 {
        groups.iter().flat_map(|cs| run(cs)).collect()
    } else {
        std::thread::scope(|s| {
            let handles: Vec<_> = groups.iter().map(|cs| s.spawn(|| run(cs))).collect();
            handles.into_iter().flat_map(|h| h.join().expect("an E-step thread panicked")).collect()
        })
    };
    for (c, col, nt) in results {
        new_phi[c * g..(c + 1) * g].copy_from_slice(&col);
        for (&j, v) in members[c].iter().zip(nt) {
            native_total[j] = v;
        }
    }
    (new_phi, native_total)
}

/// What `decontXEM` returns, with the call of `fit_dirichlet` it made.
#[derive(Debug, Clone)]
pub struct Step {
    pub phi: Profile,
    pub eta: Profile,
    pub theta: Vec<f64>,
    pub delta: Vec<f64>,
    pub contamination: Vec<f64>,
    /// `native_total`, before `theta`'s update.
    pub native_total: Vec<f64>,
    /// `fit_dirichlet`'s result (`None` with `estimate_delta = FALSE`).
    pub fit: Option<FitDirichlet>,
}

/// One call of `decontXEM(counts, counts_colsums, theta, estimate_eta, eta, phi, z, estimate_delta, delta,
/// pseudocount)`. `members` and `groups` are [`members`]`(z)` and [`groups`]; `rng` is R's stream, which
/// `fit_dirichlet` draws from only when its first fixed point gives NA.
#[allow(clippy::too_many_arguments)]
pub fn em_step(
    m: &CscMatrix,
    colsums: &[f64],
    theta: &[f64],
    estimate_eta: bool,
    eta: &Profile,
    phi: &Profile,
    members: &[Vec<usize>],
    groups: &[Vec<usize>],
    estimate_delta: bool,
    delta: &[f64],
    rng: &mut RRng,
) -> Result<Step, DirichletError> {
    let (g, k) = (phi.nrow, phi.k);
    let (mut new_phi, native_total) = e_step(m, theta, eta, phi, members, groups);
    let mut new_eta = if estimate_eta { Some(eta_from_phi(&new_phi, g, k)) } else { None };
    let phi_colsum = rcpp::col_sums(&new_phi, g, k);
    normalize_columns(&mut new_phi, g, &phi_colsum);
    if let Some(e) = &mut new_eta {
        let eta_colsum = rcpp::col_sums(e, g, k);
        normalize_columns(e, g, &eta_colsum);
    }
    // theta's update
    let n = theta.len();
    let contamination: Vec<f64> = (0..n).map(|j| (colsums[j] - native_total[j]) / colsums[j]).collect();
    let mut theta_raw = Vec::with_capacity(2 * n);
    theta_raw.extend(contamination.iter().map(|&c| 1.0 - c));
    theta_raw.extend_from_slice(&contamination);
    let (new_delta, fit) = if estimate_delta {
        let f = fit_dirichlet(&theta_raw, n, 2, None, FIT_MAXIT, FIT_ABSTOL, rng)?;
        (f.alpha.clone(), Some(f))
    } else {
        (delta.to_vec(), None)
    };
    let denom_delta = rcpp::sum(&new_delta);
    let new_theta = (0..n).map(|j| (native_total[j] + new_delta[0]) / (colsums[j] + denom_delta)).collect();
    Ok(Step {
        phi: Profile { nrow: g, k, x: new_phi },
        eta: match new_eta {
            Some(x) => Profile { nrow: g, k, x },
            None => eta.clone(),
        },
        theta: new_theta,
        delta: new_delta,
        contamination,
        native_total,
        fit,
    })
}

/// `decontXLogLik(counts, theta, eta, phi, z, pseudocount)`: `sum(x * log(phi * theta + eta * (1 - theta) +
/// pseudocount))` over the stored entries, one running sum in column order.
pub fn loglik(m: &CscMatrix, theta: &[f64], eta: &Profile, phi: &Profile, z: &[u32]) -> f64 {
    let mut ll = 0.0;
    for j in 0..m.ncol {
        let (rows, xs) = m.col(j);
        let c = z[j] as usize;
        let (pc, ec) = (phi.col(c), eta.col(c));
        let th = theta[j];
        for (&i, &x) in rows.iter().zip(xs) {
            let i = i as usize;
            ll += x * log((pc[i] * th) + (ec[i] * (1.0 - th)) + PSEUDOCOUNT);
        }
    }
    ll
}

/// `calculateNativeMatrix(counts, theta, eta, phi, z, pseudocount)`: each stored entry times
/// `exp(pnative) / (exp(pcontamin) + exp(pnative))`, with `pnative = log(phi + 1e-20) + log(theta + 1e-20)` and
/// `pcontamin = log(eta + 1e-20) + log(1 - theta + 1e-20)`; the stored pattern is the input's. The values, in
/// stored order; the cells are split across threads (each entry is computed on its own).
pub fn native_values(m: &CscMatrix, theta: &[f64], eta: &Profile, phi: &Profile, z: &[u32], threads: usize) -> Vec<f64> {
    let mut out = vec![0.0; m.nnz()];
    let column = |j: usize, dst: &mut [f64]| {
        let (rows, xs) = m.col(j);
        let c = z[j] as usize;
        let (pc, ec) = (phi.col(c), eta.col(c));
        let th = theta[j];
        for ((&i, &x), d) in rows.iter().zip(xs).zip(dst.iter_mut()) {
            let i = i as usize;
            let pnative = log(pc[i] + PSEUDOCOUNT) + log(th + PSEUDOCOUNT);
            let pcontamin = log(ec[i] + PSEUDOCOUNT) + log(1.0 - th + PSEUDOCOUNT);
            let normp = exp(pnative) / (exp(pcontamin) + exp(pnative));
            *d = x * normp;
        }
    };
    let t = threads.max(1).min(m.ncol.max(1));
    if t == 1 {
        for j in 0..m.ncol {
            column(j, &mut out[m.p[j]..m.p[j + 1]]);
        }
        return out;
    }
    // contiguous ranges of columns, of about equal entries
    let per = m.nnz().div_ceil(t).max(1);
    let mut bounds = vec![0usize];
    for j in 0..m.ncol {
        if m.p[j + 1] - m.p[*bounds.last().unwrap()] >= per {
            bounds.push(j + 1);
        }
    }
    if *bounds.last().unwrap() != m.ncol {
        bounds.push(m.ncol);
    }
    std::thread::scope(|s| {
        let mut rest: &mut [f64] = &mut out;
        for w in bounds.windows(2) {
            let (a, b) = (w[0], w[1]);
            let (mine, tail) = rest.split_at_mut(m.p[b] - m.p[a]);
            rest = tail;
            let column = &column;
            s.spawn(move || {
                for j in a..b {
                    column(j, &mut mine[m.p[j] - m.p[a]..m.p[j + 1] - m.p[a]]);
                }
            });
        }
    });
    out
}
