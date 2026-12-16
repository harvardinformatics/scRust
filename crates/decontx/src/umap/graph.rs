//! U3 and the graph's later steps: uwot 0.2.5's `fuzzy_simplicial_set(nn)` (`smooth_knn_matrix`: the C++
//! `smooth_knn` of `inst/include/uwot/smooth_knn.h` with `n_iter = 64`, `tol = 1e-5`, `min_k_dist_scale = 1e-3`,
//! `local_connectivity = 1`, `target = log2(k)`; `nng_to_sparse(self_nbr = TRUE)`; `fuzzy_set_union`), then
//! `connected_components`, the pruning of edges below `max(V@x) / n_epochs` and `make_epochs_per_sample`
//! (docs/PLAN.md F1 step 4; milestone M37).
//!
//! The graph is a `dgCMatrix` (`n x n`, columns in order, rows increasing), as Matrix stores it: its order is
//! the SGD's edge order.

use rcompat::ldouble::F80;
use rcompat::libm::exp;
use scio::CscMatrix;

/// uwot's `mean_average(v, begin, end)`: an incremental mean in long double.
fn mean_average(v: &[f64]) -> f64 {
    let mut mean = F80::ZERO;
    for (i, &x) in v.iter().enumerate() {
        let d = F80::from_f64(x) - mean;
        mean = mean + d / F80::from_u64(i as u64 + 1);
    }
    mean.to_f64()
}

/// `find_rho` with `local_connectivity = 1`: the first non-zero distance (0 when there is none).
fn find_rho(d: &[f64]) -> f64 {
    match d.iter().position(|&x| x > 0.0) {
        // nnzero >= 1: index 1, interpolation 0: rho = nn_dist[nzero_begin]
        Some(k) => d[k],
        None => 0.0,
    }
}

/// `find_sigma`.
fn find_sigma(d: &[f64], target: f64, rho: f64, tol: f64, n_iter: usize) -> (f64, bool) {
    let mut sigma = 1.0;
    let mut sigma_best = sigma;
    let mut adiff_min = f64::MAX;
    let (mut lo, mut hi) = (0.0, f64::MAX);
    for _ in 0..n_iter {
        let mut val = 0.0;
        for &x in d {
            let rj = x - rho;
            val += if rj <= 0.0 { 1.0 } else { exp(-rj / sigma) };
        }
        let adiff = (val - target).abs();
        if adiff < tol {
            return (sigma, true);
        }
        if adiff < adiff_min {
            adiff_min = adiff;
            sigma_best = sigma;
        }
        if val > target {
            hi = sigma;
            sigma = 0.5 * (lo + hi);
        } else {
            lo = sigma;
            if hi == f64::MAX {
                sigma *= 2.0;
            } else {
                sigma = 0.5 * (lo + hi);
            }
        }
    }
    (sigma_best, false)
}

/// `std::max(a, b)`: `b` if `a < b`, else `a`.
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `smooth_knn_distances_parallel` on `n` points' `k` distances each (`dist`: `n x k` column-major, the first
/// column the point itself at 0): the membership strengths, point by point (`k` each), and the number of
/// binary searches that failed.
pub fn smooth_knn(dist: &[f64], n: usize, k: usize) -> (Vec<f64>, usize) {
    // nnt$dist: t(dist) as a vector, k distances per point
    let mut nd = vec![0.0; n * k];
    for i in 0..n {
        for j in 0..k {
            nd[i * k + j] = dist[j * n + i];
        }
    }
    let target = rcompat::libm::log2(k as f64) * 1.0;
    let mean_distances = mean_average(&nd);
    let mut w = vec![0.0; n * k];
    let mut fails = 0;
    for i in 0..n {
        let d = &nd[i * k..(i + 1) * k];
        let rho = find_rho(d);
        let (mut sigma, ok) = find_sigma(&d[1..], target, rho, 1e-5, 64);
        fails += !ok as usize;
        sigma = if rho > 0.0 { cmax(1e-3 * mean_average(d), sigma) } else { cmax(1e-3 * mean_distances, sigma) };
        for j in 0..k {
            let rj = d[j] - rho;
            w[i * k + j] = if rj <= 0.0 { 1.0 } else { exp(-rj / sigma) };
        }
    }
    (w, fails)
}

/// A `dgCMatrix` from triplets, as `Matrix::sparseMatrix(i, j, x)` makes it: columns in order, rows increasing,
/// duplicates summed in the order given.
fn from_triplets(n: usize, ncol: usize, trip: &[(usize, usize, f64)]) -> CscMatrix {
    let mut order: Vec<usize> = (0..trip.len()).collect();
    order.sort_by_key(|&t| (trip[t].1, trip[t].0));
    let mut p = vec![0usize; ncol + 1];
    let (mut i, mut x): (Vec<u32>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut last: Option<(usize, usize)> = None;
    for &t in &order {
        let (r, c, v) = trip[t];
        if last == Some((r, c)) {
            *x.last_mut().unwrap() += v;
            continue;
        }
        i.push(r as u32);
        x.push(v);
        p[c + 1] += 1;
        last = Some((r, c));
    }
    for c in 0..ncol {
        p[c + 1] += p[c];
    }
    CscMatrix { nrow: n, ncol, p, i, x }
}

/// `Matrix::drop0`.
pub fn drop0(m: &CscMatrix) -> CscMatrix {
    let mut p = vec![0usize];
    let (mut i, mut x) = (Vec::new(), Vec::new());
    for j in 0..m.ncol {
        let (rows, vals) = m.col(j);
        for (&r, &v) in rows.iter().zip(vals) {
            if v != 0.0 {
                i.push(r);
                x.push(v);
            }
        }
        p.push(i.len());
    }
    CscMatrix { nrow: m.nrow, ncol: m.ncol, p, i, x }
}

fn transpose(m: &CscMatrix) -> CscMatrix {
    let t = m.to_csr();
    CscMatrix { nrow: m.ncol, ncol: m.nrow, p: t.p, i: t.j, x: t.x }
}

/// `fuzzy_simplicial_set(nn)`: `idx` (1-based) and `dist`, each `n x k` column-major. Returns `V` and the
/// number of failed sigma searches.
pub fn fuzzy_simplicial_set(idx: &[i32], dist: &[f64], n: usize, k: usize) -> (CscMatrix, usize) {
    let (w, fails) = smooth_knn(dist, n, k);
    // nng_to_sparse(nnt$idx, v, self_nbr = TRUE, by_row = FALSE): row i, column idx[i, j]
    let mut trip = Vec::with_capacity(n * k);
    for i in 0..n {
        for j in 0..k {
            trip.push((i, idx[j * n + i] as usize - 1, w[i * k + j]));
        }
    }
    let p = from_triplets(n, n, &trip);
    // diag(res) <- 0; drop0
    let mut p2 = p.clone();
    for j in 0..n {
        for t in p2.p[j]..p2.p[j + 1] {
            if p2.i[t] as usize == j {
                p2.x[t] = 0.0;
            }
        }
    }
    let x = drop0(&p2);
    (fuzzy_set_union(&x), fails)
}

/// `fuzzy_set_union(X)` with `set_op_mix_ratio = 1`: `drop0(X + t(X) - X * t(X))`.
pub fn fuzzy_set_union(x: &CscMatrix) -> CscMatrix {
    let t = transpose(x);
    let n = x.ncol;
    let mut p = vec![0usize];
    let (mut ii, mut xx) = (Vec::new(), Vec::new());
    for j in 0..n {
        let (ra, va) = x.col(j);
        let (rb, vb) = t.col(j);
        let (mut a, mut b) = (0, 0);
        while a < ra.len() || b < rb.len() {
            let take_a = b >= rb.len() || (a < ra.len() && ra[a] < rb[b]);
            let take_b = a >= ra.len() || (b < rb.len() && rb[b] < ra[a]);
            let (r, v) = if take_a {
                a += 1;
                (ra[a - 1], va[a - 1])
            } else if take_b {
                b += 1;
                (rb[b - 1], vb[b - 1])
            } else {
                let (u, w) = (va[a], vb[b]);
                a += 1;
                b += 1;
                (ra[a - 1], (u + w) - u * w)
            };
            if v != 0.0 {
                ii.push(r);
                xx.push(v);
            }
        }
        p.push(ii.len());
    }
    CscMatrix { nrow: n, ncol: n, p, i: ii, x: xx }
}

/// `connected_components(V)$n_components`.
pub fn n_components(v: &CscMatrix) -> usize {
    let n = v.ncol;
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut a: usize) -> usize {
        while p[a] != a {
            p[a] = p[p[a]];
            a = p[a];
        }
        a
    }
    for j in 0..n {
        for &r in v.col(j).0 {
            let (a, b) = (find(&mut parent, j), find(&mut parent, r as usize));
            if a != b {
                parent[a] = b;
            }
        }
    }
    (0..n).filter(|&a| find(&mut parent, a) == a).count()
}

/// `V@x[V@x < max(V@x) / n_epochs] <- 0; V <- drop0(V)`.
pub fn prune(v: &CscMatrix, n_epochs: f64) -> CscMatrix {
    let max = v.x.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let thr = max / n_epochs;
    let mut w = v.clone();
    for x in w.x.iter_mut() {
        if *x < thr {
            *x = 0.0;
        }
    }
    drop0(&w)
}

/// `make_epochs_per_sample(weights, n_epochs)`.
pub fn epochs_per_sample(w: &[f64], n_epochs: f64) -> Vec<f64> {
    let max = w.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    w.iter()
        .map(|&x| {
            let s = n_epochs * (x / max);
            if s > 0.0 { n_epochs / s } else { -1.0 }
        })
        .collect()
}
