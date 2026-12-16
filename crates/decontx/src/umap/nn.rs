//! U2: uwot 0.2.5's `find_nn(X, k = 15, include_self = TRUE)` on the PCA scores (`n x 50`), with the method
//! `umap()` picks for euclidean data (`nn_method = NULL`): FNN's exact kd-tree below 4,096 cells ([`crate::umap::fnn`]),
//! Annoy at or above (`annoy_nn`: RcppAnnoy 0.0.23's `AnnoyEuclidean`, each row added as `float`,
//! `build(n_trees = 50)` with Annoy's fixed Kiss64 seed, then `annoy_search_parallel` with `n_threads = 1`: each row
//! searched by vector, `search_k = 2 * k * n_trees = 1500`, distances as `float`). The Annoy port is
//! [`neighbors`]'s, which reproduces RcppAnnoy's index and search as Seurat uses them (C3a).

/// uwot's threshold: `n_vertices < 4096` uses FNN.
pub const FNN_MAX: usize = 4096;
pub const N_TREES: i32 = 50;

/// The neighbours: `idx` (1-based) and `dist`, each `n x k` column-major, and which method found them.
pub struct Nn {
    pub idx: Vec<i32>,
    pub dist: Vec<f64>,
    pub method: &'static str,
}

/// `find_nn(X, k)` for `X` (`n x d`, column-major); `threads` only splits Annoy's searches.
pub fn find_nn(x: &[f64], n: usize, d: usize, k: usize, threads: usize) -> Result<Nn, String> {
    if n < FNN_MAX {
        let (idx, dist) = crate::umap::fnn::fnn_nn(x, n, d, k);
        return Ok(Nn { idx, dist, method: "fnn" });
    }
    let dims: Vec<usize> = (1..=d).collect();
    let items = neighbors::items(x, n, d, &dims);
    let index = neighbors::build_index(&items, n, d, neighbors::annoy::Metric::Euclidean, N_TREES)?;
    let search_k = 2 * k as i32 * N_TREES;
    let (ids, dists, counts) = neighbors::search(&index, &items, k, search_k, threads);
    if let Some(i) = counts.iter().position(|&c| c != k) {
        return Err(format!("search_k/n_trees settings were unable to find {k} neighbors for item {}", i + 1));
    }
    // row-major n x k to column-major
    let mut idx = vec![0i32; n * k];
    let mut dist = vec![0.0; n * k];
    for i in 0..n {
        for j in 0..k {
            idx[j * n + i] = ids[i * k + j] + 1;
            dist[j * n + i] = dists[i * k + j] as f64;
        }
    }
    Ok(Nn { idx, dist, method: "annoy" })
}
