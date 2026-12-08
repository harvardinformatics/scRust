//! Q5 (docs/PLAN.md D1 step 6; milestone M21): scDblFinder 1.24.10's `.evaluateKNN` (`R/scDblFinder.R`)
//! without origins: `BiocNeighbors::findKNN(pca, max(k), BNPARAM = AnnoyParam())` and the kNN features.
//!
//! - The neighbours: BiocNeighbors 2.4.0 builds knncolle_annoy's index (assorthead 1.4.0: Annoy 1.17.3,
//!   Euclidean, float items, `Kiss64Random` with its default seed, 50 trees, items added in row order)
//!   and searches each cell with `get_nns_by_item(i, k + 1, search_k)`, `search_k = (int)(50 * (k + 1)
//!   + 0.5)`; knncolle removes the cell itself where it appears, else the last neighbour. Annoy's
//!   `get_nns_by_item` is `_get_all_nns` on the item's stored vector, which is the `neighbors` crate's
//!   search by vector on the same floats (M9). The float distances become doubles.
//! - Zero distances are replaced by the smallest non-zero first distance.
//! - `weighted` copies R's recycling: `sqrt(kmax - seq_len(kmax)) * 1 / knn$distance` recycles the
//!   length-`kmax` vector down the n x kmax matrix column by column, so element (i, j) takes weight
//!   `(j * n + i) mod kmax`. The row sums are R's `rowSums`: long double, column by column, rounded once.

use neighbors::annoy::Metric;
use rcompat::ldouble::F80;

/// AnnoyParam's defaults: `ntrees = 50`, `search.mult = ntrees`.
pub const NTREES: i32 = 50;
pub const SEARCH_MULT: f64 = 50.0;

/// The neighbours and the features of every row (real cells, then artificial doublets).
#[derive(Debug, Clone)]
pub struct Knn {
    /// rows of the PCA
    pub n: usize,
    /// `max(k)`
    pub kmax: usize,
    /// neighbours, 0-based, `n x kmax` column-major (R's `knn$index` minus one)
    pub index: Vec<usize>,
    /// distances after the replacement of zeros, `n x kmax` column-major
    pub distance: Vec<f64>,
    /// `md`: the largest first distance
    pub md: f64,
    pub weighted: Vec<f64>,
    pub distance_to_nearest: Vec<f64>,
    pub distance_to_nearest_doublet: Vec<f64>,
    pub distance_to_nearest_real: Vec<f64>,
    /// the first neighbour's type (0 real, 1 doublet)
    pub nearest_class: Vec<i32>,
    /// `ratio.k<k>` for each k, in k's order
    pub ratios: Vec<(usize, Vec<f64>)>,
}

/// `findKNN(pca, kmax, BNPARAM = AnnoyParam())`: the neighbours (0-based) and float distances of every
/// row, `n x kmax` row-major, on `threads` threads (the result does not depend on it).
pub fn find_knn(pca: &[f64], n: usize, dims: usize, kmax: usize, threads: usize) -> Result<(Vec<usize>, Vec<f32>), String> {
    let all: Vec<usize> = (1..=dims).collect();
    let items = neighbors::items(pca, n, dims, &all);
    let index = neighbors::build_index(&items, n, dims, Metric::Euclidean, NTREES)?;
    let kp1 = kmax + 1;
    let search_k = (SEARCH_MULT * kp1 as f64 + 0.5) as i32;
    let (ids, dists, counts) = neighbors::search(&index, &items, kp1, search_k, threads);
    let mut idx = Vec::with_capacity(n * kmax);
    let mut dst = Vec::with_capacity(n * kmax);
    for i in 0..n {
        let got = counts[i];
        let ri = &ids[i * kp1..i * kp1 + got];
        let rd = &dists[i * kp1..i * kp1 + got];
        // knncolle's remove_self: the cell itself where it appears, else the last
        let at = ri.iter().position(|&v| v as usize == i).unwrap_or(got);
        let keep: Vec<usize> = (0..got).filter(|&x| if at < got { x != at } else { x + 1 < got }).collect();
        if keep.len() != kmax {
            return Err(format!("row {i}: {} neighbours found, {kmax} wanted", keep.len()));
        }
        for &x in &keep {
            idx.push(ri[x] as usize);
            dst.push(rd[x]);
        }
    }
    Ok((idx, dst))
}

/// `.evaluateKNN(pca, ctype, origins = NA, k)` on the PCA (`n x dims`, column-major); `is_doublet[i]`
/// is `ctype == "doublet"` (the artificial doublets).
pub fn evaluate_knn(pca: &[f64], n: usize, dims: usize, is_doublet: &[bool], ks: &[usize], threads: usize) -> Result<Knn, String> {
    assert_eq!(is_doublet.len(), n);
    let kmax = *ks.iter().max().ok_or("no k")?;
    let (idx_rm, dst_rm) = find_knn(pca, n, dims, kmax, threads)?;
    // column-major n x kmax, as R's matrices
    let mut index = vec![0usize; n * kmax];
    let mut distance = vec![0.0f64; n * kmax];
    for i in 0..n {
        for j in 0..kmax {
            index[i + j * n] = idx_rm[i * kmax + j];
            distance[i + j * n] = dst_rm[i * kmax + j] as f64;
        }
    }
    let ty: Vec<i32> = index.iter().map(|&c| is_doublet[c] as i32).collect();
    // if(any(w <- knn$distance == 0)) knn$distance[w] <- min(knn$distance[knn$distance[, 1] > 0, 1])
    if distance.iter().any(|&d| d == 0.0) {
        let m = distance[..n].iter().filter(|&&d| d > 0.0).cloned().fold(f64::INFINITY, f64::min);
        for d in distance.iter_mut() {
            if *d == 0.0 {
                *d = m;
            }
        }
    }
    let md = distance[..n].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let (mut d_dbl, mut d_real) = (vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        let first = |want: i32| (0..kmax).find(|&j| ty[i + j * n] == want).map(|j| distance[i + j * n]).unwrap_or(2.0 * md);
        d_dbl[i] = first(1);
        d_real[i] = first(0);
    }
    // dw <- sqrt(max(k) - seq_len(max(k))) * 1 / knn$distance; dw <- dw / rowSums(dw)
    let w: Vec<f64> = (1..=kmax).map(|r| ((kmax - r) as f64).sqrt()).collect();
    let mut dw = vec![0.0f64; n * kmax];
    for (e, v) in dw.iter_mut().enumerate() {
        *v = (w[e % kmax] * 1.0) / distance[e];
    }
    let row_sums = |m: &[f64]| -> Vec<f64> {
        let mut acc = vec![F80::ZERO; n];
        for j in 0..kmax {
            for i in 0..n {
                acc[i] = acc[i].add_f64(m[i + j * n]);
            }
        }
        acc.iter().map(|a| a.to_f64()).collect()
    };
    let rs = row_sums(&dw);
    for (e, v) in dw.iter_mut().enumerate() {
        *v /= rs[e % n];
    }
    let prod: Vec<f64> = ty.iter().zip(&dw).map(|(&t, &d)| t as f64 * d).collect();
    let weighted = row_sums(&prod);
    let mut ratios = Vec::with_capacity(ks.len());
    for &k in ks {
        let r: Vec<f64> = (0..n)
            .map(|i| {
                let mut s = F80::ZERO;
                for j in 0..k {
                    s = s.add_f64(ty[i + j * n] as f64);
                }
                s.to_f64() / k as f64
            })
            .collect();
        ratios.push((k, r));
    }
    Ok(Knn {
        n,
        kmax,
        distance_to_nearest: distance[..n].to_vec(),
        nearest_class: ty[..n].to_vec(),
        index,
        distance,
        md,
        weighted,
        distance_to_nearest_doublet: d_dbl,
        distance_to_nearest_real: d_real,
        ratios,
    })
}
