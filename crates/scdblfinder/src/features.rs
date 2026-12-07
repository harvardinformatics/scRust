//! Q1 (docs/PLAN.md D1 steps 0-1): the input checks of `.checkSCE`, the ks of `.defaultKnnKs`, and
//! `selFeatures` without clusters (scDblFinder 1.24.10, `R/misc.R`, `R/scDblFinder.R`).

use rcompat::order::order;
use scio::sparse::CscMatrix;

/// scDblFinder's default `nfeatures`.
pub const NFEATURES: usize = 1352;

/// Matrix's `colSums()` of a dgCMatrix (`Csparse_colsum`): each column's stored values added in
/// double, in stored order, from 0.
pub fn col_sums(m: &CscMatrix) -> Vec<f64> {
    (0..m.ncol)
        .map(|j| {
            let (_, x) = m.col(j);
            let mut s = 0.0;
            for &v in x {
                s += v;
            }
            s
        })
        .collect()
}

/// Matrix's `rowSums()` of a dgCMatrix (`Csparse_rowsum`): stored values added in double, in stored
/// (column-major) order, from 0.
pub fn row_sums(m: &CscMatrix) -> Vec<f64> {
    let mut s = vec![0.0; m.nrow];
    for (k, &i) in m.i.iter().enumerate() {
        s[i as usize] += m.x[k];
    }
    s
}

/// What `.checkSCE` reports: it stops on negative counts and warns when a cell has fewer than 200.
#[derive(Debug, Clone, PartialEq)]
pub struct InputCheck {
    /// `min(colSums(counts(sce))) < 200`: scDblFinder's warning about cells with very low counts
    pub low_count_cells: bool,
    /// `ncol(sce) < 100`: "scDblFinder might not work well with very low numbers of cells."
    pub few_cells: bool,
    /// `ncol(sce) > 25000`: the warning about very large numbers of cells
    pub many_cells: bool,
}

/// `.checkSCE` (the counts are already a dgCMatrix): an error on any negative value.
pub fn check_input(counts: &CscMatrix) -> Result<InputCheck, String> {
    if counts.x.iter().any(|&v| v < 0.0) {
        return Err("The data contains negative counts!".into());
    }
    let cs = col_sums(counts);
    let min = cs.iter().cloned().fold(f64::INFINITY, f64::min);
    Ok(InputCheck {
        low_count_cells: !cs.is_empty() && min < 200.0,
        few_cells: counts.ncol < 100,
        many_cells: counts.ncol > 25000,
    })
}

/// `.defaultKnnKs(NULL, n)`: `c(3, 10, 15, 20, 25, 50, kmax)` with `kmax = max(ceiling(sqrt(n/2)), 25)`,
/// keeping those `<= kmax`, duplicates removed (first occurrence kept).
pub fn default_knn_ks(n: usize) -> Vec<usize> {
    let kmax = ((n as f64 / 2.0).sqrt().ceil() as usize).max(25);
    let mut ks: Vec<usize> = Vec::new();
    for k in [3, 10, 15, 20, 25, 50, kmax] {
        if k <= kmax && !ks.contains(&k) {
            ks.push(k);
        }
    }
    ks
}

/// `selFeatures(sce, clusters = NULL, nfeatures)`: all rows in order when there are at most
/// `nfeatures`; otherwise the `nfeatures` rows with the largest `Matrix::rowMeans`, in the order of
/// R's `order(decreasing = TRUE)` (stable: ties keep their row order). 0-based row indices.
///
/// `rowMeans` divides each row sum by the number of columns, so its order is the row sums' order.
pub fn select_features(counts: &CscMatrix, nfeatures: usize) -> Vec<usize> {
    if counts.nrow <= nfeatures {
        return (0..counts.nrow).collect();
    }
    let n = counts.ncol as f64;
    let means: Vec<f64> = row_sums(counts).into_iter().map(|s| s / n).collect();
    let mut o = order(&means, true);
    o.truncate(nfeatures);
    o
}

/// `m[rows, ]` for rows in any order (R's subsetting of a dgCMatrix): row `rows[k]` becomes row `k`,
/// each column's kept entries re-sorted by their new row, explicit zeros kept.
pub fn subset_rows(m: &CscMatrix, rows: &[usize]) -> CscMatrix {
    let mut map = vec![u32::MAX; m.nrow];
    for (k, &r) in rows.iter().enumerate() {
        assert!(map[r] == u32::MAX, "subset_rows: duplicate row {r}");
        map[r] = k as u32;
    }
    let mut out = CscMatrix { nrow: rows.len(), ncol: m.ncol, p: Vec::with_capacity(m.ncol + 1), i: Vec::new(), x: Vec::new() };
    out.p.push(0);
    let mut buf: Vec<(u32, f64)> = Vec::new();
    for j in 0..m.ncol {
        buf.clear();
        let (r, v) = m.col(j);
        for (&ri, &vi) in r.iter().zip(v) {
            let k = map[ri as usize];
            if k != u32::MAX {
                buf.push((k, vi));
            }
        }
        buf.sort_by_key(|&(k, _)| k);
        for &(k, v) in &buf {
            out.i.push(k);
            out.x.push(v);
        }
        out.p.push(out.i.len());
    }
    out
}
