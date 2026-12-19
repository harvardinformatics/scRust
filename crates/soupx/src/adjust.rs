//! `adjustCounts(sc, method = "subtraction", roundToInt)` (SoupX 1.6.2, `R/adjustCounts.R`), with `alloc` and
//! `expandClusters` (`R/utils.R`), translated statement by statement (docs/PLAN.md G1 step 5; milestone M44).
//!
//! Through the clusters (the workflow's call):
//! 1. each cluster's counts summed, its `nUMIs` (`sum`, long double) and `rho` (`sum(rho * nUMIs) /
//!    sum(nUMIs)`, long double);
//! 2. the subtraction at cluster level (`adjustCounts(clusters = FALSE)` on the sums): per cluster,
//!    `alloc(nUMIs * rho, counts, soupProfile$est)` over every gene, subtracted, only positive results kept;
//! 3. each cluster's soup, `sums - corrected`, expanded to its cells (`expandClusters`): a gene with no soup
//!    gets none, a gene whose counts are all soup keeps them all, the others `alloc` their soup over the
//!    cells' entries with weights `nUMIs * rho`;
//! 4. `toc - soup`, which keeps `toc`'s stored pattern (Matrix keeps a zero difference stored: M41's P4).
//!
//! Cell by cell (`clusters = FALSE`): the subtraction on every cell, only positive results kept.
//!
//! The rounding (`roundToInt = TRUE`): `floor(x) + rbinom(length(x), 1, x - floor(x))` over the stored
//! entries in column order, from the stream `set.seed` left (nothing draws between it and the rounding: M41).

use nmath::ldouble::F80;
use nmath::order::{order, order_int};
use nmath::rbinom::RBinom;
use nmath::rng::RRng;
use nmath::summary::cumsum;
use scio::sparse::CscMatrix;

/// R's `sum` of doubles: long double, in order.
fn ldsum(x: impl Iterator<Item = f64>) -> f64 {
    let mut s = F80::ZERO;
    for v in x {
        s = s.add_f64(v);
    }
    s.to_f64()
}

/// `alloc(tgt, bucketLims, ws)` (`R/utils.R`): `tgt` spread over the buckets in proportion to `ws`, each capped
/// at its limit, the excess redistributed (the buckets filled in the order of `bucketLims / ws`).
pub fn alloc(tgt: f64, bucket_lims: &[f64], ws: &[f64]) -> Vec<f64> {
    let n = bucket_lims.len();
    // ws = ws/sum(ws)
    let s = ldsum(ws.iter().copied());
    let ws: Vec<f64> = ws.iter().map(|&w| w / s).collect();
    // if (all(tgt*ws <= bucketLims)) return(tgt*ws)
    let tw: Vec<f64> = ws.iter().map(|&w| tgt * w).collect();
    if tw.iter().zip(bucket_lims).all(|(&a, &b)| a <= b) {
        return tw;
    }
    let ratio: Vec<f64> = bucket_lims.iter().zip(&ws).map(|(&y, &w)| y / w).collect();
    let o = order(&ratio, false);
    let w: Vec<f64> = o.iter().map(|&i| ws[i]).collect();
    let y: Vec<f64> = o.iter().map(|&i| bucket_lims[i]).collect();
    // cw = cumsum(c(0, w[-length(w)])), cy likewise (long double)
    let mut w0 = Vec::with_capacity(n);
    let mut y0 = Vec::with_capacity(n);
    if n > 0 {
        w0.push(0.0);
        y0.push(0.0);
        w0.extend_from_slice(&w[..n - 1]);
        y0.extend_from_slice(&y[..n - 1]);
    }
    let cw = cumsum(&w0);
    let cy = cumsum(&y0);
    // k = y/w*(1 - cw) + cy; k[w == 0] = Inf
    let k: Vec<f64> = (0..n).map(|i| if w[i] == 0.0 { f64::INFINITY } else { y[i] / w[i] * (1.0 - cw[i]) + cy[i] }).collect();
    let b: Vec<bool> = k.iter().map(|&ki| ki <= tgt).collect();
    let resid = tgt - ldsum((0..n).filter(|&i| b[i]).map(|i| y[i]));
    let denom = 1.0 - ldsum((0..n).filter(|&i| b[i]).map(|i| w[i]));
    let out: Vec<f64> = (0..n).map(|i| if b[i] { y[i] } else { resid * (w[i] / denom) }).collect();
    // out[order(o)]
    let oi: Vec<i32> = o.iter().map(|&i| i as i32).collect();
    order_int(&oi, false).into_iter().map(|i| out[i]).collect()
}

/// The subtraction on one column: `lims - alloc(tgt, lims, soup_frac)` over every gene (dense).
fn subtract_column(tgt: f64, lims: &[f64], soup_frac: &[f64]) -> Vec<f64> {
    let a = alloc(tgt, lims, soup_frac);
    lims.iter().zip(&a).map(|(&l, &v)| l - v).collect()
}

/// `adjustCounts(clusters = FALSE)`'s subtraction on a matrix: each column's `lims - alloc(expSoup, lims, est)`,
/// only the positive results kept (column-major, as R's `sparseMatrix` of `which(out@x > 0)`).
pub fn subtract_cells(toc: &CscMatrix, exp_soup: &[f64], soup_frac: &[f64]) -> CscMatrix {
    let g = toc.nrow;
    let mut p = vec![0usize];
    let mut ii = Vec::new();
    let mut xx = Vec::new();
    let mut lims = vec![0.0; g];
    for j in 0..toc.ncol {
        lims.iter_mut().for_each(|v| *v = 0.0);
        let (rows, xs) = toc.col(j);
        for (&i, &x) in rows.iter().zip(xs) {
            lims[i as usize] = x;
        }
        let d = subtract_column(exp_soup[j], &lims, soup_frac);
        for (i, &v) in d.iter().enumerate() {
            if v > 0.0 {
                ii.push(i as u32);
                xx.push(v);
            }
        }
        p.push(ii.len());
    }
    CscMatrix { nrow: g, ncol: toc.ncol, p, i: ii, x: xx }
}

/// What the correction computed, for the checks: the cluster level and each cell's soup.
#[derive(Debug, Clone)]
pub struct Adjusted {
    /// Through the clusters: each cluster's `nUMIs` and `rho` (`tmp$metaData`).
    pub cluster_umis: Vec<f64>,
    pub cluster_rho: Vec<f64>,
    /// The cluster level's corrected sums (genes × clusters, sparse: the positive results).
    pub cluster_corrected: Option<CscMatrix>,
    /// Each cell's soup (`toc`'s pattern), through the clusters.
    pub soup_cells: Option<CscMatrix>,
    /// `adjustCounts(roundToInt = FALSE)`.
    pub unrounded: CscMatrix,
}

/// `adjustCounts(sc, roundToInt = FALSE)` through the clusters: `toc` (genes × cells), `cell_cluster` each cell's
/// cluster (a position in `n_clusters`, the clusters in `split`'s order), `n_umis` and `rho` per cell,
/// `soup_frac` the soup profile's `est`.
pub fn adjust_by_clusters(toc: &CscMatrix, cell_cluster: &[usize], n_clusters: usize, n_umis: &[f64], rho: &[f64], soup_frac: &[f64]) -> Adjusted {
    let g = toc.nrow;
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_clusters];
    for (j, &k) in cell_cluster.iter().enumerate() {
        members[k].push(j);
    }
    // tmp$toc: the clusters' sums; tmp$metaData: nUMIs and rho
    let mut sums = vec![0.0; g * n_clusters];
    for j in 0..toc.ncol {
        let k = cell_cluster[j];
        let (rows, xs) = toc.col(j);
        for (&i, &x) in rows.iter().zip(xs) {
            sums[k * g + i as usize] += x;
        }
    }
    let cluster_umis: Vec<f64> = members.iter().map(|m| ldsum(m.iter().map(|&j| n_umis[j]))).collect();
    let cluster_rho: Vec<f64> = members.iter().map(|m| ldsum(m.iter().map(|&j| rho[j] * n_umis[j])) / ldsum(m.iter().map(|&j| n_umis[j]))).collect();
    // the cluster level: adjustCounts(tmp, clusters = FALSE): the positive results of sums - alloc
    let mut corrected = vec![0.0; g * n_clusters];
    let mut cp = vec![0usize];
    let mut ci = Vec::new();
    let mut cx = Vec::new();
    for k in 0..n_clusters {
        let d = subtract_column(cluster_umis[k] * cluster_rho[k], &sums[k * g..(k + 1) * g], soup_frac);
        for (i, &v) in d.iter().enumerate() {
            if v > 0.0 {
                corrected[k * g + i] = v;
                ci.push(i as u32);
                cx.push(v);
            }
        }
        cp.push(ci.len());
    }
    let cluster_corrected = CscMatrix { nrow: g, ncol: n_clusters, p: cp, i: ci, x: cx };
    // out = tmp$toc - out: each cluster's soup
    let soup: Vec<f64> = sums.iter().zip(&corrected).map(|(&s, &c)| s - c).collect();
    // expandClusters(out, sc$toc, clusters, nUMIs * rho)
    let ws: Vec<f64> = n_umis.iter().zip(rho).map(|(&n, &r)| n * r).collect();
    let mut soup_x = vec![0.0; toc.x.len()];
    for k in 0..n_clusters {
        let cells = &members[k];
        let total = ldsum(cells.iter().map(|&j| ws[j]));
        let ww: Vec<f64> = cells.iter().map(|&j| ws[j] / total).collect();
        let nsoup = &soup[k * g..(k + 1) * g];
        // the cluster's entries, column-major (as TsparseMatrix of toc[, wCells]); rowSums(lims)
        let mut row_sum = vec![0.0; g];
        let mut by_gene: Vec<Vec<(usize, usize)>> = vec![Vec::new(); g]; // (entry index in toc, cell position)
        for (c, &j) in cells.iter().enumerate() {
            let (rows, xs) = toc.col(j);
            let base = toc.p[j];
            for (e, (&i, &x)) in rows.iter().zip(xs).enumerate() {
                row_sum[i as usize] += x;
                by_gene[i as usize].push((base + e, c));
            }
        }
        for i in 0..g {
            let entries = &by_gene[i];
            if entries.is_empty() {
                continue;
            }
            if nsoup[i] == 0.0 {
                // case 1: no soup for the gene (expCnts@x set to 0)
                for &(e, _) in entries {
                    soup_x[e] = 0.0;
                }
            } else if nsoup[i] > 0.0 && nsoup[i] < row_sum[i] {
                // cases 3 and 4: alloc over the cells' entries, weighted
                let lims: Vec<f64> = entries.iter().map(|&(e, _)| toc.x[e]).collect();
                let w: Vec<f64> = entries.iter().map(|&(_, c)| ww[c]).collect();
                for (&(e, _), v) in entries.iter().zip(alloc(nsoup[i], &lims, &w)) {
                    soup_x[e] = v;
                }
            } else {
                // case 2: all the gene's counts are soup (the cells' counts, by construction)
                for &(e, _) in entries {
                    soup_x[e] = toc.x[e];
                }
            }
        }
    }
    let soup_cells = CscMatrix { nrow: g, ncol: toc.ncol, p: toc.p.clone(), i: toc.i.clone(), x: soup_x };
    // sc$toc - out: toc's pattern
    let unrounded = CscMatrix { nrow: g, ncol: toc.ncol, p: toc.p.clone(), i: toc.i.clone(), x: toc.x.iter().zip(&soup_cells.x).map(|(&t, &s)| t - s).collect() };
    Adjusted { cluster_umis, cluster_rho, cluster_corrected: Some(cluster_corrected), soup_cells: Some(soup_cells), unrounded }
}

/// `adjustCounts(sc, clusters = FALSE, roundToInt = FALSE)`: the subtraction cell by cell.
pub fn adjust_by_cells(toc: &CscMatrix, n_umis: &[f64], rho: &[f64], soup_frac: &[f64]) -> Adjusted {
    let exp: Vec<f64> = n_umis.iter().zip(rho).map(|(&n, &r)| n * r).collect();
    Adjusted { cluster_umis: Vec::new(), cluster_rho: Vec::new(), cluster_corrected: None, soup_cells: None, unrounded: subtract_cells(toc, &exp, soup_frac) }
}

/// The rounding: `floor(x) + rbinom(length(x), 1, x - floor(x))` over the stored entries in column order.
pub fn round_to_int(m: &CscMatrix, rng: &mut RRng) -> CscMatrix {
    let mut st = RBinom::new();
    let x: Vec<f64> = m
        .x
        .iter()
        .map(|&v| {
            let f = v.floor();
            f + st.draw(rng, 1.0, v - f)
        })
        .collect();
    CscMatrix { nrow: m.nrow, ncol: m.ncol, p: m.p.clone(), i: m.i.clone(), x }
}
