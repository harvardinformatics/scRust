//! U0: the genes decontX's UMAP uses (docs/PLAN.md F1 step 4; milestone M37). `.decontxInitializeZ` calls
//! `scater::logNormCounts(sce)` and `scater::calculateUMAP(sce, ntop = 5000)`, whose `.get_mat_for_reddim` takes
//! `rowVars(DelayedArray(logcounts))`, orders it decreasing (ties in row order) and keeps the first `ntop` rows,
//! transposed to a dense cells x genes matrix in that order.
//!
//! `rowVars` of a `DelayedMatrix` is DelayedArray 0.36.1's `BLOCK_rowVars` (M33's probe P2): the matrix is cut
//! into blocks by `defaultAutoGrid` (block length 1e8 bytes / 8, the "hypercube" shape: the seed, a
//! `dgCMatrix`, has no chunks), each block read as a sparse `SVT_SparseMatrix`, and:
//! - when one block spans every column (`.compute_rowVars_for_full_width_blocks`), SparseArray 1.10.10's
//!   `rowVars` of each block: `sums / ncol` for the centre, then `c * c * ncol` plus, for each stored value in
//!   column order, `x * (x - 2 * c)`, all in `double`, divided by `ncol - 1`;
//! - otherwise (`.compute_rowVars_for_horizontal_strips`), for each strip of rows: the row sums of its blocks
//!   (SparseArray's `rowSums`, in `double`) added block by block to 0, the centre `sum / nval`; then each block
//!   made dense, `delta = block - centre`, and base R's long-double `rowSums(delta * delta)` added block by block
//!   to 0 in `double`; divided by `nval - 1`.

use rcompat::ldouble::F80;
use scio::CscMatrix;

/// `getAutoBlockLength("double")`: the automatic block size, 1e8 bytes, over 8 bytes.
pub const BLOCK_LENGTH: i64 = 12_500_000;

/// `get_RegularArrayGrid_dim(refdim, spacings)`: blocks along each dimension.
fn grid_dim(refdim: &[i64], spacings: &[i64]) -> Vec<i64> {
    refdim.iter().zip(spacings).map(|(&d, &s)| if s == 0 { 1 } else { d / s + (d % s != 0) as i64 }).collect()
}

/// DelayedArray's `makeCappedVolumeBox(maxvol, maxdim, "hypercube")`.
pub fn capped_hypercube(maxvol: i64, maxdim: &[i64]) -> Vec<i64> {
    if maxvol >= maxdim.iter().product::<i64>() {
        return maxdim.to_vec();
    }
    if maxvol == 0 {
        return vec![0; maxdim.len()];
    }
    if maxvol == 1 {
        return vec![1; maxdim.len()];
    }
    // .make_capped_volume_hypercube_box
    let mut ans: Vec<f64> = maxdim.iter().map(|&d| d as f64).collect();
    let mut l = ans.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mut is_max: Vec<bool>;
    loop {
        is_max = ans.iter().map(|&a| a == l).collect();
        let not_max: Vec<f64> = ans.iter().zip(&is_max).filter(|(_, &m)| !m).map(|(&a, _)| a).collect();
        let n_max = is_max.iter().filter(|&&m| m).count() as f64;
        let prod: f64 = not_max.iter().product();
        l = rcompat::libm::pow(maxvol as f64 / prod, 1.0 / n_max);
        if not_max.is_empty() {
            break;
        }
        let l2 = not_max.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        if l >= l2 {
            break;
        }
        l = l2;
        for (a, &m) in ans.iter_mut().zip(&is_max) {
            if m {
                *a = l;
            }
        }
    }
    let mut out: Vec<i64> = ans.iter().zip(&is_max).map(|(&a, &m)| if m { l as i64 } else { a as i64 }).collect();
    let plus: Vec<i64> = out.iter().map(|&a| a + 1).collect();
    let (g1, g0) = (grid_dim(maxdim, &plus), grid_dim(maxdim, &out));
    let q: Vec<f64> = g1.iter().zip(&g0).map(|(&a, &b)| a as f64 / b as f64).collect();
    // for (along in which(is_max)[order(q[is_max])])
    let mut along: Vec<usize> = (0..out.len()).filter(|&k| is_max[k]).collect();
    along.sort_by(|&a, &b| q[a].partial_cmp(&q[b]).unwrap());
    for k in along {
        out[k] += 1;
        let p: i64 = out.iter().product();
        if p == maxvol {
            break;
        }
        if p > maxvol {
            out[k] -= 1;
            break;
        }
    }
    out
}

/// `rowVars(DelayedArray(x))` for a `dgCMatrix` `x` (genes x cells), as DelayedArray computes it.
pub fn delayed_row_vars(x: &CscMatrix) -> Vec<f64> {
    let (g, c) = (x.nrow, x.ncol);
    if g == 0 || c == 0 {
        // an empty grid: one empty block; R gives NA for 0 columns, which never reaches here
        return vec![f64::NAN; g];
    }
    let bx = capped_hypercube(BLOCK_LENGTH, &[g as i64, c as i64]);
    let (bh, bw) = (bx[0] as usize, bx[1] as usize);
    let n_strips = g.div_ceil(bh);
    let n_cols = c.div_ceil(bw);
    let mut out = vec![0.0; g];
    if n_cols == 1 {
        // SparseArray's rowVars over the full width: row by row the same, block by block
        let ncol = c as f64;
        let mut sums = vec![0.0; g];
        for j in 0..c {
            let (rows, vals) = x.col(j);
            for (&i, &v) in rows.iter().zip(vals) {
                sums[i as usize] += v;
            }
        }
        let center: Vec<f64> = sums.iter().map(|&s| s / ncol).collect();
        for i in 0..g {
            out[i] = center[i] * center[i] * ncol;
        }
        for j in 0..c {
            let (rows, vals) = x.col(j);
            for (&i, &v) in rows.iter().zip(vals) {
                let i = i as usize;
                out[i] += v * (v - 2.0 * center[i]);
            }
        }
        for v in out.iter_mut() {
            *v /= ncol - 1.0;
        }
        return out;
    }
    // horizontal strips of rows, each walked block by block (columns)
    let t = transpose_rows(x);
    for s in 0..n_strips {
        let (r0, r1) = (s * bh, ((s + 1) * bh).min(g));
        let n = r1 - r0;
        let mut sum = vec![0.0; n];
        let mut nval = 0i64;
        for b in 0..n_cols {
            let (c0, c1) = (b * bw, ((b + 1) * bw).min(c));
            // SparseArray's rowSums of the block: a double per row from 0, the stored values in column order
            let mut bs = vec![0.0; n];
            for (k, r) in (r0..r1).enumerate() {
                let (cols, vals) = t.row(r);
                for (&j, &v) in cols.iter().zip(vals) {
                    let j = j as usize;
                    if j >= c0 && j < c1 {
                        bs[k] += v;
                    }
                }
            }
            for (a, b2) in sum.iter_mut().zip(&bs) {
                *a += b2;
            }
            nval += (c1 - c0) as i64;
        }
        let center: Vec<f64> = sum.iter().map(|&s2| s2 / nval as f64).collect();
        let any_nonzero = center.iter().any(|&v| v != 0.0);
        let mut sum2 = vec![0.0; n];
        for b in 0..n_cols {
            let (c0, c1) = (b * bw, ((b + 1) * bw).min(c));
            for (k, r) in (r0..r1).enumerate() {
                let (cols, vals) = t.row(r);
                let row_block: Vec<(usize, f64)> = cols.iter().zip(vals).map(|(&j, &v)| (j as usize, v)).filter(|(j, _)| *j >= c0 && *j < c1).collect();
                let bsum2 = if any_nonzero {
                    // base rowSums of the dense delta * delta, in long double over the block's columns in order
                    let ck = center[k];
                    let mut acc = F80::ZERO;
                    let mut it = row_block.iter().peekable();
                    for j in c0..c1 {
                        let xv = match it.peek() {
                            Some(&&(jj, v)) if jj == j => {
                                it.next();
                                v
                            }
                            _ => 0.0,
                        };
                        let d = xv - ck;
                        acc = acc.add_f64(d * d);
                    }
                    acc.to_f64()
                } else {
                    // delta is the sparse block itself: SparseArray's rowSums of its squares
                    let mut s2 = 0.0;
                    for &(_, v) in &row_block {
                        s2 += v * v;
                    }
                    s2
                };
                sum2[k] += bsum2;
            }
        }
        for k in 0..n {
            out[r0 + k] = sum2[k] / (nval - 1) as f64;
        }
    }
    out
}

/// `x` row by row: for each row, its stored entries' columns (increasing) and values.
fn transpose_rows(x: &CscMatrix) -> scio::sparse::CsrMatrix {
    x.to_csr()
}

/// `head(order(rv, decreasing = TRUE), ntop)`: the rows of largest variance, ties in row order (0-based).
pub fn top_rows(rv: &[f64], ntop: usize) -> Vec<usize> {
    let mut o: Vec<usize> = (0..rv.len()).collect();
    // R's order(decreasing = TRUE) puts NA last; the radix sort is stable
    o.sort_by(|&a, &b| {
        let (x, y) = (rv[a], rv[b]);
        match (x.is_nan(), y.is_nan()) {
            (true, true) => std::cmp::Ordering::Equal,
            (true, false) => std::cmp::Ordering::Greater,
            (false, true) => std::cmp::Ordering::Less,
            _ => y.partial_cmp(&x).unwrap(),
        }
    });
    o.truncate(ntop.min(rv.len()));
    o
}

/// `as.matrix(t(x[rows, ]))`: cells x rows.len(), column-major.
pub fn dense_cells_by_rows(x: &CscMatrix, rows: &[usize]) -> Vec<f64> {
    let n = x.ncol;
    let mut pos = vec![usize::MAX; x.nrow];
    for (k, &r) in rows.iter().enumerate() {
        pos[r] = k;
    }
    let mut d = vec![0.0; n * rows.len()];
    for j in 0..n {
        let (rr, vals) = x.col(j);
        for (&i, &v) in rr.iter().zip(vals) {
            let k = pos[i as usize];
            if k != usize::MAX {
                d[k * n + j] = v;
            }
        }
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypercube_boxes() {
        assert_eq!(capped_hypercube(BLOCK_LENGTH, &[2000, 300]), vec![2000, 300]);
        // a tall matrix: full-width blocks
        let b = capped_hypercube(BLOCK_LENGTH, &[36601, 3108]);
        assert_eq!(b[1], 3108);
        assert!(b[0] * b[1] <= BLOCK_LENGTH && (b[0] + 1) * b[1] > BLOCK_LENGTH);
        // both large: about sqrt(maxvol) each way
        let b = capped_hypercube(BLOCK_LENGTH, &[30000, 79409]);
        assert!(b[0] * b[1] <= BLOCK_LENGTH && b[0] >= 3535 && b[1] >= 3535);
    }
}
