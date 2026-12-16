//! U4: uwot 0.2.5's initialisation (`init = "spectral"`, the default): `connected_components(V)`; on a connected
//! graph `spectral_init(V, ndim = 2)`: `form_normalized_laplacian(V)` (`L = -t(V / Dsq) / Dsq`, `diag(L) <- 1 +
//! diag(L)`, `Dsq = sqrt(colSums(V))`), RSpectra's `eigs_sym(L, k = 3, which = "SM", opts = list(tol = 1e-4))`
//! ([`crate::umap::spectra`]), `sort_eigenvectors` (the 2nd and 3rd smallest), then `scale_and_jitter` (scaled
//! to a largest coordinate of 10, plus `rnorm(2n, sd = 1e-4)` from R's stream); on a disconnected graph the
//! `"spca"` initialisation: the PCA scores' first two columns, centred and scaled to sd 1 (`scale_coords(X, 1)`),
//! with no draw.

use crate::umap::graph::n_components;
use crate::umap::spectra;
use rcompat::rng::RRng;
use scio::CscMatrix;

/// `form_normalized_laplacian(A)` for the symmetric fuzzy graph `A` (`n x n`, no diagonal).
pub fn normalized_laplacian(a: &CscMatrix) -> CscMatrix {
    let n = a.ncol;
    // Matrix::colSums: a double per column, stored order
    let dsq: Vec<f64> = (0..n).map(|j| a.col(j).1.iter().fold(0.0, |s, &v| s + v).sqrt()).collect();
    // L[c, r] = (-(A[r, c] / Dsq[r])) / Dsq[c]: column r of L holds row c of t(A / Dsq)
    let t = a.to_csr(); // row r of A: its columns c and values A[r, c]
    let mut p = vec![0usize];
    let (mut ii, mut xx) = (Vec::new(), Vec::new());
    for r in 0..n {
        // column r of L: entries (c, r) for each stored A[r, c], plus the diagonal
        let (cols, vals) = t.row(r);
        let mut diag_done = false;
        for (&c, &v) in cols.iter().zip(vals) {
            let c = c as usize;
            if !diag_done && c > r {
                ii.push(r as u32);
                xx.push(1.0 + 0.0);
                diag_done = true;
            }
            let l = (-(v / dsq[r])) / dsq[c];
            if c == r {
                ii.push(r as u32);
                xx.push(1.0 + l);
                diag_done = true;
            } else {
                ii.push(c as u32);
                xx.push(l);
            }
        }
        if !diag_done {
            ii.push(r as u32);
            xx.push(1.0 + 0.0);
        }
        p.push(ii.len());
    }
    CscMatrix { nrow: n, ncol: n, p, i: ii, x: xx }
}

/// The initial coordinates, `n x 2` column-major, and how they were made.
pub struct Init {
    pub coords: Vec<f64>,
    pub method: &'static str,
    pub eigs: Option<spectra::Eigs>,
}

/// R's `sd` of a column (two-pass `var` in long double).
fn sd(x: &[f64]) -> f64 {
    rcompat::summary::var(x, false).sqrt()
}

/// uwot's initialisation for `V` (the fuzzy graph before pruning) and the PCA scores `x` (`n x d`, column-major,
/// for the disconnected case). Draws `rnorm(2n)` from `rng` on the spectral path.
pub fn init(v: &CscMatrix, x: &[f64], rng: &mut RRng) -> Result<Init, String> {
    let n = v.ncol;
    if n_components(v) > 1 {
        // "spca": X[, 1:2], then scale(X, scale = apply(X, 2, sd) / 1)
        let mut coords = vec![0.0; n * 2];
        for c in 0..2 {
            let col = &x[c * n..(c + 1) * n];
            let mean = rcompat::summary::col_means(col, n, 1)[0];
            let centred: Vec<f64> = col.iter().map(|&v| v - mean).collect();
            let s = sd(col) / 1.0;
            for (k, &v) in centred.iter().enumerate() {
                coords[c * n + k] = v / s;
            }
        }
        return Ok(Init { coords, method: "spca (disconnected graph)", eigs: None });
    }
    if n < 3 {
        return Err("graph too small: uwot uses a random initialisation, which is not ported".into());
    }
    let l = normalized_laplacian(v);
    let k = 3;
    let ncv = n.min((2 * k + 1).max(20));
    let e = spectra::eigs_sym_sm(&l, k, ncv, 1000, 1e-4)?;
    if e.nconv < 2 {
        return Err(format!("RSpectra converged on {} of {k} eigenvectors: uwot's shifted retry is not ported", e.nconv));
    }
    // sort_eigenvectors(res, 2): rev(order(values, decreasing = TRUE)[1:2])
    let mut ord: Vec<usize> = (0..e.values.len()).collect();
    ord.sort_by(|&a, &b| e.values[b].partial_cmp(&e.values[a]).unwrap());
    let idx = [ord[1], ord[0]];
    let mut coords = vec![0.0; n * 2];
    for (c, &j) in idx.iter().enumerate() {
        coords[c * n..(c + 1) * n].copy_from_slice(&e.vectors[j * n..(j + 1) * n]);
    }
    // scale_and_jitter(coords, max_coord = 10, sd = 1e-4)
    let max = coords.iter().fold(f64::NEG_INFINITY, |a, &b| if a < b.abs() { b.abs() } else { a });
    let expansion = 10.0 / max;
    let jitter = rcompat::normal::rnorm(rng, 2 * n, 0.0, 0.0001);
    for (c, j) in coords.iter_mut().zip(jitter) {
        *c = *c * expansion + j;
    }
    Ok(Init { coords, method: "spectral", eigs: Some(e) })
}
