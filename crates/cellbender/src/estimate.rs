//! CellBender's estimator of the noise counts, given its posterior (docs/PLAN.md Part H, H1 steps 7
//! and 8; M50): the per-gene noise targets (`posterior.compute_mean_target_removal_as_function`,
//! the Mean estimator), the multiple-choice knapsack (`estimation.MultipleChoiceKnapsack`), the
//! subtraction and the restoration of the features not analysed (`Posterior.compute_denoised_counts`,
//! `dataset.restore_eliminated_features_in_cells`), as `run.compute_output_denoised_counts_reports_metrics`
//! runs them with the defaults: estimator `mckp`, one FPR, no posterior regularisation.
//!
//! What it keeps from the original, bug for bug:
//! - **Dense chunks.** CellBender densifies the posterior in chunks of rows (`chunked_iterator`:
//!   `max(1, ⌊2.5e8 / columns⌋)` rows, the unique `m` split by `np.array_split`). The columns of a
//!   chunk are the noise counts present in it, renumbered from 0 (`np.unique(..., return_inverse=True)`),
//!   and the Mean and MAP read those positions as the counts. They are the counts whenever a
//!   chunk has every count from 0 up, as it does in practice; the positions are what is ported.
//! - **The in-place zeroing.** Computing the targets sets the raw matrix's rows outside the cells
//!   to zero in place (`csr_set_rows_to_zero`), and every later use of the raw matrix (the metrics,
//!   `background_fraction`) sees the zeroed matrix: [`Estimate::raw_cells`].
//! - **float32 where pandas keeps it:** the posterior's log-probabilities, their differences
//!   (`Series.diff`) and the knapsack's costs; the Mean's per-gene sums (`csr.sum(axis=0)` of a
//!   float32 matrix accumulates in float32, cell by cell).
//!
//! Production computed the Mean estimator's `exp` and dot product on the GPU (`device='cuda'`); here
//! they are the C library's `exp` and a sequential sum. The targets are compared with the
//! instrumented runs' dumps (M50's report).

use std::collections::HashMap;

/// `consts.CELL_PROB_CUTOFF`.
pub const CELL_PROB_CUTOFF: f64 = 0.5;

/// CellBender's noise-count posterior: a COO matrix of log-probabilities, rows `m = n·G + g` over
/// all barcodes `n` and features `g` of the raw matrix, columns the noise counts; and the offsets
/// to add to the counts of some rows.
#[derive(Clone, Debug, PartialEq)]
pub struct Posterior {
    /// The rows' `m`, in the order stored.
    pub m: Vec<i64>,
    /// The noise counts (columns).
    pub c: Vec<i64>,
    pub log_prob: Vec<f32>,
    /// `[N·G, columns]`.
    pub shape: [i64; 2],
    /// Whether scipy indexed the COO with int64 (`max(shape)` beyond int32): the dtype of
    /// `m_index`, `noise_count`, `barcode_inds` and `feature_inds` in the posterior file.
    pub index_int64: bool,
    /// `noise_count_offsets`: (m, offset) in the dict's order.
    pub offsets: Vec<(i64, f64)>,
}

impl Posterior {
    /// The dtype scipy's `coo_matrix` picks for the indices (`get_index_dtype(maxval=max(shape))`).
    pub fn index_int64_for(shape: [i64; 2]) -> bool {
        shape[0].max(shape[1]) > i32::MAX as i64
    }

    fn offset_map(&self) -> HashMap<i64, f64> {
        self.offsets.iter().copied().collect()
    }
}

/// One entry's position in a dense chunk: (its row `m`, its column position, its value).
#[derive(Clone, Copy)]
struct RowResult {
    m: i64,
    value: f64,
}

/// `apply_function_dense_chunks` with a function of one row: `entries` are the indices of the
/// COO entries taking part, `ncols` the COO's `shape[1]`. `row_fun` gets the row's (column
/// position, log-probability) pairs in column order and returns its value. The rows come out in
/// increasing `m`, as `np.unique` orders them.
fn dense_chunks(p: &Posterior, entries: &[usize], ncols: i64, row_fun: &dyn Fn(&[(usize, f32)]) -> f64) -> Vec<RowResult> {
    if entries.is_empty() {
        return Vec::new();
    }
    // the entries sorted by (m, c): each row's entries together, in column order
    let mut order: Vec<usize> = entries.to_vec();
    order.sort_unstable_by_key(|&k| (p.m[k], p.c[k]));
    // row starts
    let mut starts: Vec<usize> = Vec::new();
    for (i, &k) in order.iter().enumerate() {
        if i == 0 || p.m[k] != p.m[order[i - 1]] {
            starts.push(i);
        }
    }
    let n_rows = starts.len();
    starts.push(order.len());
    // n_elements_in_batch = 1.0 * 1e9 / 4; batch_size = max(1, int(np.floor(n / shape[1])))
    let batch = ((250_000_000.0f64 / ncols as f64).floor() as i64).max(1) as usize;
    let n_chunks = (n_rows / batch).max(1);
    let mut out = Vec::with_capacity(n_rows);
    let mut row0 = 0usize;
    for ch in 0..n_chunks {
        // np.array_split: the first n_rows % n_chunks pieces have one more
        let size = n_rows / n_chunks + usize::from(ch < n_rows % n_chunks);
        let rows = row0..row0 + size;
        row0 += size;
        // the chunk's columns, renumbered from 0 in increasing order
        let mut cols: Vec<i64> = order[starts[rows.start]..starts[rows.end]].iter().map(|&k| p.c[k]).collect();
        cols.sort_unstable();
        cols.dedup();
        if cols.len() == 1 && rows.len() > 1 {
            // `.squeeze()` makes the dense chunk one-dimensional over rows: CellBender then
            // fails on assigning one result to many rows
            panic!("a dense chunk of {} rows with one noise count column: CellBender's apply_function_dense_chunks fails here", rows.len());
        }
        let pos: HashMap<i64, usize> = cols.iter().enumerate().map(|(j, &c)| (c, j)).collect();
        let mut row: Vec<(usize, f32)> = Vec::new();
        for r in rows {
            row.clear();
            for &k in &order[starts[r]..starts[r + 1]] {
                row.push((pos[&p.c[k]], p.log_prob[k]));
            }
            out.push(RowResult { m: p.m[order[starts[r]]], value: row_fun(&row) });
        }
    }
    out
}

/// `MAP.torch_argmax`: the first position of the row's maximum, missing columns being `-inf`
/// (`log_prob_sparse_to_dense`). The posterior holds finite log-probabilities only.
fn row_argmax(row: &[(usize, f32)]) -> f64 {
    let mut best = f32::NEG_INFINITY;
    let mut at = 0usize;
    for &(j, v) in row {
        assert!(v.is_finite(), "a log-probability of {v} in the posterior");
        if v > best {
            best = v;
            at = j;
        }
    }
    at as f64
}

/// The Mean estimator's row value: `exp(x) · arange(columns)`, a sequential sum (production: the GPU).
fn row_mean(row: &[(usize, f32)]) -> f64 {
    let mut s = 0.0f64;
    for &(j, v) in row {
        s += (v as f64).exp() * j as f64;
    }
    s
}

/// The raw counts, barcodes x features in CSR, as CellBender holds them (`data['matrix']`).
#[derive(Clone, Debug, PartialEq)]
pub struct Csr {
    pub nrow: usize,
    pub ncol: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
    pub data: Vec<i64>,
}

impl Csr {
    /// The sum of every entry.
    pub fn sum(&self) -> i64 {
        self.data.iter().sum()
    }

    /// Row `n`'s sum.
    pub fn row_sum(&self, n: usize) -> i64 {
        self.data[self.indptr[n]..self.indptr[n + 1]].iter().sum()
    }

    /// `csr_set_rows_to_zero` for every row not in `keep`, then `eliminate_zeros`.
    pub fn keep_rows(&self, keep: &[bool]) -> Csr {
        let mut indptr = vec![0usize; self.nrow + 1];
        let mut indices = Vec::new();
        let mut data = Vec::new();
        for n in 0..self.nrow {
            if keep[n] {
                for k in self.indptr[n]..self.indptr[n + 1] {
                    if self.data[k] != 0 {
                        indices.push(self.indices[k]);
                        data.push(self.data[k]);
                    }
                }
            }
            indptr[n + 1] = indices.len();
        }
        Csr { nrow: self.nrow, ncol: self.ncol, indptr, indices, data }
    }
}

/// What the estimator returns.
#[derive(Clone, Debug, PartialEq)]
pub struct Estimate {
    /// The cells: analysed barcodes with `p > 0.5`, as indices of the raw matrix, in the analysed order.
    pub cell_inds: Vec<usize>,
    /// The raw matrix with every row outside the cells set to zero (CellBender's `data['matrix']`
    /// after the targets are computed).
    pub raw_cells: Csr,
    /// The per-gene noise targets for the FPR (`noise_target_fun(fpr)`), over every raw feature.
    pub noise_targets: Vec<f64>,
    /// The denoised counts over every raw barcode and feature, the features not analysed restored
    /// from the raw counts, rows outside the cells empty, no stored zeros.
    pub denoised: Csr,
}

/// The per-gene targets: the Mean estimator's noise summed per gene, plus `fpr` times the
/// approximate signal's (`compute_mean_target_removal_as_function`, `per_gene=True`), times
/// `n_cells / n_cells`.
pub fn noise_targets(p: &Posterior, raw_cells: &Csr, n_cells: usize, fpr: f64) -> Vec<f64> {
    let g_total = raw_cells.ncol;
    let all: Vec<usize> = (0..p.m.len()).collect();
    let rows = dense_chunks(p, &all, p.shape[1], &row_mean);
    let offsets = p.offset_map();
    // the Mean's CSR: float32 values (value + offset), by (n, g); the m are unique
    let mut mean: Vec<(usize, usize, f32)> = rows
        .iter()
        .map(|r| {
            let v = r.value + offsets.get(&r.m).copied().unwrap_or(0.0);
            ((r.m / g_total as i64) as usize, (r.m % g_total as i64) as usize, v as f32)
        })
        .collect();
    mean.sort_unstable_by_key(|&(n, g, _)| (n, g));
    // per gene, in row order: the float32 sum of the noise, the float64 sum of (raw - noise)
    let mut noise_sum = vec![0f32; g_total];
    let mut signal_sum = vec![0f64; g_total];
    let mut k = 0usize;
    for n in 0..raw_cells.nrow {
        let (a, b) = (raw_cells.indptr[n], raw_cells.indptr[n + 1]);
        let mut i = a;
        // merge the raw row and the Mean's row, both in increasing g
        while i < b || (k < mean.len() && mean[k].0 == n) {
            let gr = if i < b { raw_cells.indices[i] as usize } else { usize::MAX };
            let gm = if k < mean.len() && mean[k].0 == n { mean[k].1 } else { usize::MAX };
            if gm < gr {
                let v = mean[k].2;
                noise_sum[gm] += v;
                let d = 0.0 - v as f64;
                if d != 0.0 {
                    signal_sum[gm] += d;
                }
                k += 1;
            } else if gr < gm {
                let d = raw_cells.data[i] as f64;
                if d != 0.0 {
                    signal_sum[gr] += d;
                }
                i += 1;
            } else {
                let v = mean[k].2;
                noise_sum[gm] += v;
                let d = raw_cells.data[i] as f64 - v as f64;
                if d != 0.0 {
                    signal_sum[gm] += d;
                }
                i += 1;
                k += 1;
            }
        }
        // the Mean's rows outside the cells (none expected): their noise still sums
        while k < mean.len() && mean[k].0 < n {
            k += 1;
        }
    }
    assert!(k == mean.len(), "the posterior has rows beyond the raw matrix");
    (0..g_total)
        .map(|g| {
            let t = noise_sum[g] as f64 + fpr * signal_sum[g];
            t / n_cells as f64 * n_cells as f64
        })
        .collect()
}

/// The knapsack's noise counts: (m, count) for every row of the posterior, the MAP plus the offsets
/// plus the steps (`MultipleChoiceKnapsack.estimate_noise`, one process).
pub fn mckp(p: &Posterior, targets: &[f64]) -> Vec<(i64, i64)> {
    mckp_chunks(p, targets, (targets.len() / 5000).max(1))
}

/// [`mckp`] over `n_chunks` chunks of genes (CellBender: `max(1, G // 5000)`; its tests set others).
pub fn mckp_chunks(p: &Posterior, targets: &[f64], n_chunks: usize) -> Vec<(i64, i64)> {
    let g_total = targets.len();
    let gt = g_total as i64;
    let offsets = p.offset_map();
    // the entries of each gene chunk (np.array_split of arange(G): contiguous ranges), in stored order
    let mut bounds = Vec::with_capacity(n_chunks + 1);
    bounds.push(0usize);
    for ch in 0..n_chunks {
        let size = g_total / n_chunks + usize::from(ch < g_total % n_chunks);
        bounds.push(bounds[ch] + size);
    }
    let chunk_of = |g: usize| -> usize { bounds.partition_point(|&b| b <= g) - 1 };
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_chunks];
    for k in 0..p.m.len() {
        members[chunk_of((p.m[k] % gt) as usize)].push(k);
    }
    let mut out: Vec<(i64, i64)> = Vec::new();
    for ent in &members {
        out.extend(mckp_chunk(p, ent, targets, &offsets));
    }
    out
}

fn mckp_chunk(p: &Posterior, ent: &[usize], targets: &[f64], offsets: &HashMap<i64, f64>) -> Vec<(i64, i64)> {
    if ent.is_empty() {
        return Vec::new();
    }
    let g_total = targets.len();
    let gt = g_total as i64;
    // the subset COO's shape is inferred: shape[1] = max column + 1
    let ncols = ent.iter().map(|&k| p.c[k]).max().unwrap() + 1;
    let map = dense_chunks(p, ent, ncols, &row_argmax);
    // the MAP (as the column position) by m, the rows in increasing m; the MAP noise (+ offset, as int32)
    let map_at = |m: i64| -> usize { map.binary_search_by_key(&m, |r| r.m).expect("an entry without a MAP") };
    let mut noise: Vec<(i64, i64)> = Vec::with_capacity(map.len());
    let mut map_per_gene = vec![0i64; g_total];
    for r in &map {
        let v = (r.value + offsets.get(&r.m).copied().unwrap_or(0.0)) as i32 as i64;
        noise.push((r.m, v));
        map_per_gene[(r.m % gt) as usize] += v;
    }
    // additional = (targets - map_per_gene).astype(int): truncation
    let additional: Vec<i64> = (0..g_total).map(|g| (targets[g] - map_per_gene[g] as f64) as i64).collect();
    let dir = |g: usize| -> i64 { additional[g].signum() };
    // the rows kept: a direction, and not a step the wrong way from the MAP; sorted by (m, c)
    let mut rows: Vec<usize> = ent
        .iter()
        .copied()
        .filter(|&k| {
            let g = (p.m[k] % gt) as usize;
            let d = dir(g);
            if d == 0 {
                return false;
            }
            let mp = map[map_at(p.m[k])].value;
            let c = p.c[k] as f64;
            !((d < 0 && c > mp) || (d > 0 && c < mp))
        })
        .collect();
    rows.sort_unstable_by_key(|&k| (p.m[k], p.c[k]));
    // the costs: |diff| in float32 within the positive rows (periods=1) and the negative rows
    // (periods=-1), NaN at the MAP
    let pos: Vec<usize> = rows.iter().copied().filter(|&k| dir((p.m[k] % gt) as usize) > 0).collect();
    let neg: Vec<usize> = rows.iter().copied().filter(|&k| dir((p.m[k] % gt) as usize) < 0).collect();
    // (g, delta, position in the concatenation, m) for the finite costs
    let mut cand: Vec<(usize, f32, usize, i64)> = Vec::new();
    for (i, &k) in pos.iter().enumerate() {
        if i == 0 || p.c[k] as f64 == map[map_at(p.m[k])].value {
            continue;
        }
        let d = (p.log_prob[k] - p.log_prob[pos[i - 1]]).abs();
        if d.is_finite() {
            cand.push(((p.m[k] % gt) as usize, d, i, p.m[k]));
        }
    }
    for (i, &k) in neg.iter().enumerate() {
        if i + 1 == neg.len() || p.c[k] as f64 == map[map_at(p.m[k])].value {
            continue;
        }
        let d = (p.log_prob[k] - p.log_prob[neg[i + 1]]).abs();
        if d.is_finite() {
            cand.push(((p.m[k] % gt) as usize, d, pos.len() + i, p.m[k]));
        }
    }
    // per gene, the |additional| smallest costs, ties in the frame's order (nsmallest, keep='first')
    cand.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.partial_cmp(&b.1).unwrap()).then(a.2.cmp(&b.2)));
    let mut i = 0usize;
    while i < cand.len() {
        let g = cand[i].0;
        let mut j = i;
        while j < cand.len() && cand[j].0 == g {
            j += 1;
        }
        let topk = additional[g].unsigned_abs() as usize;
        let d = dir(g);
        for c in &cand[i..i + topk.min(j - i)] {
            noise[map_at(c.3)].1 += d;
        }
        i = j;
    }
    noise
}

/// The whole estimate: the targets, the knapsack, the subtraction and the restoration.
/// `raw` is the raw matrix (barcodes x features), `analyzed_barcode_inds` and `analyzed_gene_inds`
/// the dataset's (M49), `p_cell` the posterior's cell probabilities per analysed barcode.
/// `targets`, for validation only, replaces the computed noise targets in the knapsack.
pub fn estimate(p: &Posterior, raw: &Csr, analyzed_barcode_inds: &[usize], analyzed_gene_inds: &[usize], p_cell: &[f64], fpr: f64, targets: Option<&[f64]>) -> Estimate {
    assert_eq!(p_cell.len(), analyzed_barcode_inds.len());
    let cell_inds: Vec<usize> = analyzed_barcode_inds.iter().zip(p_cell).filter(|(_, &q)| q > CELL_PROB_CUTOFF).map(|(&b, _)| b).collect();
    let mut is_cell = vec![false; raw.nrow];
    for &b in &cell_inds {
        is_cell[b] = true;
    }
    let raw_cells = raw.keep_rows(&is_cell);
    let noise_targets = noise_targets(p, &raw_cells, cell_inds.len(), fpr);
    let noise = mckp(p, targets.unwrap_or(&noise_targets));
    // denoised = cell counts - noise, then the features not analysed restored from the (zeroed)
    // raw matrix, then the rows with p <= 0.5 emptied; zeros dropped
    let g_total = raw.ncol as i64;
    let mut analysed = vec![false; raw.ncol];
    for &g in analyzed_gene_inds {
        analysed[g] = true;
    }
    let mut noise = noise;
    noise.sort_unstable();
    let mut indptr = vec![0usize; raw.nrow + 1];
    let mut indices = Vec::new();
    let mut data = Vec::new();
    let mut k = 0usize;
    for n in 0..raw.nrow {
        let (lo, hi) = (k, k + noise[k..].partition_point(|e| e.0 / g_total == n as i64));
        k = hi;
        if is_cell[n] {
            let mut i = raw_cells.indptr[n];
            let b = raw_cells.indptr[n + 1];
            let mut j = lo;
            // merge the raw row and the noise row, both in increasing g
            loop {
                let gr = if i < b { raw_cells.indices[i] as i64 } else { i64::MAX };
                let gn = if j < hi { noise[j].0 % g_total } else { i64::MAX };
                if gr == i64::MAX && gn == i64::MAX {
                    break;
                }
                let (g, v) = if gr < gn {
                    i += 1;
                    (gr, raw_cells.data[i - 1])
                } else if gn < gr {
                    j += 1;
                    // the restoration takes the raw counts (here none) for the features not analysed
                    (gn, if analysed[gn as usize] { -noise[j - 1].1 } else { 0 })
                } else {
                    i += 1;
                    j += 1;
                    (gr, if analysed[gr as usize] { raw_cells.data[i - 1] - noise[j - 1].1 } else { raw_cells.data[i - 1] })
                };
                assert!(v >= 0, "Negative count matrix entries in output");
                if v != 0 {
                    indices.push(g as u32);
                    data.push(v);
                }
            }
        } else {
            assert!(lo == hi, "noise for barcode {n}, which is not a cell");
        }
        indptr[n + 1] = indices.len();
    }
    let denoised = Csr { nrow: raw.nrow, ncol: raw.ncol, indptr, indices, data };
    Estimate { cell_inds, raw_cells, noise_targets, denoised }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// CellBender's `log_prob_coo_base` (tests/test_estimation.py) without its empty first row, as
    /// `mckp_log_prob_coo` makes it: eight rows of noise-count log-probabilities, the last with an
    /// offset of 1. `variant`: "exact", "filtered" (entries below -6 dropped), "unsorted".
    fn mckp_posterior(variant: &str) -> Posterior {
        let n = f64::NEG_INFINITY;
        let rest = |v: &[f64]| (1.0 - v.iter().map(|x| x.exp()).sum::<f64>()).ln();
        let rows: Vec<Vec<f64>> = vec![
            vec![0.0],
            vec![n, 0.0],
            vec![n, n, 0.0],
            vec![-6.0, -2.0, (1.0 - 2.0 * (-2.0f64).exp() - (-6.0f64).exp()).ln(), -2.0],
            vec![-2.5, -1.5, -0.5, -3.0, rest(&[-2.5, -1.5, -0.5, -3.0])],
            vec![-0.74, -1.0, -2.0, -4.0, rest(&[-0.74, -1.0, -2.0, -4.0])],
            vec![-1.0, -0.74, -2.0, -4.0, rest(&[-0.74, -1.0, -2.0, -4.0])],
            vec![-2.0, -1.0, -0.74, -4.0, rest(&[-0.74, -1.0, -2.0, -4.0])],
        ];
        let mut e: Vec<(i64, i64, f32)> = Vec::new();
        for (m, r) in rows.iter().enumerate() {
            for (c, &v) in r.iter().enumerate() {
                if v > f64::NEG_INFINITY && !(variant == "filtered" && v < -6.0) {
                    e.push((m as i64, c as i64, v as f32));
                }
            }
        }
        if variant == "unsorted" {
            e.reverse();
            e.swap(0, 7);
        }
        Posterior {
            m: e.iter().map(|x| x.0).collect(),
            c: e.iter().map(|x| x.1).collect(),
            log_prob: e.iter().map(|x| x.2).collect(),
            shape: [8, 10],
            index_int64: false,
            offsets: (0..8).map(|m| (m, if m == 7 { 1.0 } else { 0.0 })).collect(),
        }
    }

    #[test]
    fn mckp_as_cellbenders_tests() {
        // (n_cells, target, truth per gene, truth matrix): test_mckp's parameters
        let cases: Vec<(i64, Vec<f64>, Vec<i64>, Option<Vec<Vec<i64>>>)> = vec![
            (1, vec![0.0; 8], vec![0, 1, 2, 0, 0, 0, 0, 1], None),
            (1, vec![1.0; 8], vec![0, 1, 2, 1, 1, 1, 1, 1], None),
            (1, vec![2.0; 8], vec![0, 1, 2, 2, 2, 2, 2, 2], None),
            (4, vec![0.0; 2], vec![2, 2], None),
            (4, vec![4.0; 2], vec![4, 4], Some(vec![vec![0, 1], vec![2, 2], vec![2, 0], vec![0, 1]])),
            (4, vec![9.0; 2], vec![9, 9], Some(vec![vec![0, 1], vec![2, 3], vec![4, 2], vec![3, 3]])),
        ];
        for variant in ["exact", "filtered", "unsorted"] {
            for n_chunks in [1, 2] {
                for (n_cells, target, truth, truth_mat) in &cases {
                    let p = mckp_posterior(variant);
                    let g = (8 / n_cells) as usize;
                    let noise = mckp_chunks(&p, target, n_chunks);
                    let mut mat = vec![vec![0i64; g]; *n_cells as usize];
                    for (m, v) in noise {
                        mat[m as usize / g][m as usize % g] += v;
                    }
                    let per_gene: Vec<i64> = (0..g).map(|j| mat.iter().map(|r| r[j]).sum()).collect();
                    let what = format!("{variant}, {n_chunks} chunks, {n_cells} cells, target {target:?}");
                    assert_eq!(&per_gene, truth, "{what}");
                    if let Some(tm) = truth_mat {
                        assert_eq!(&mat, tm, "{what}");
                    }
                }
            }
        }
    }

    #[test]
    fn argmax_and_mean_of_a_row() {
        assert_eq!(row_argmax(&[(0, -1.0), (1, -0.5), (2, -0.5)]), 1.0);
        assert_eq!(row_argmax(&[(2, -3.0)]), 2.0);
        let m = row_mean(&[(0, (0.25f32).ln()), (1, (0.75f32).ln())]);
        assert!((m - 0.75).abs() < 1e-7);
    }
}
