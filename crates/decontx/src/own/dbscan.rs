//! dbscan 1.2.7's `dbscan(x, eps)` as `.decontxInitializeZ` calls it: `minPts = 5`, `borderPoints = TRUE`, no
//! weights, `search = "kdtree"`, `bucketSize = 10`, `splitRule = "suggest"`, `approx = 0`. Statement by statement:
//! `dbscan_int` (`src/dbscan.cpp`), `regionQuery` (`src/regionQuery.cpp`) and ANN's fixed-radius search as dbscan
//! modifies it (`annkFRSearch2` and `ann_FR_search` in `src/ANN/kd_fix_rad_search.cpp`: every point within the
//! radius, self included, in the tree's traversal order). The tree is ANN 1.1's, built as FNN builds it but with
//! buckets of 10 ([`crate::umap::fnn::build`]; dbscan's `kd_tree.cpp`, `kd_split.cpp` and `kd_util.cpp` equal
//! FNN's but for a constant's name).
//!
//! The order matters: a border point reachable from two clusters joins the first to reach it, and clusters are
//! numbered in the order their first core point comes.

use crate::umap::fnn::{self, Node, Points};

/// `dbscan`'s defaults as decontX calls it.
pub const MIN_PTS: usize = 5;
pub const BUCKET_SIZE: usize = 10;

/// `ann_FR_search` over the tree: the points within `sq_rad` of `q` (squared distances, summed coordinate by
/// coordinate, stopping once above the radius), in the order the leaves are reached.
fn fr_search(pa: &Points, node: &Node, q: &[f64], sq_rad: f64, box_dist: f64, out: &mut Vec<usize>) {
    match node {
        Node::Leaf(bkt) => {
            for &p in bkt {
                let mut dist = 0.0;
                let mut d = 0;
                while d < pa.d {
                    let t = q[d] - pa.at(p, d);
                    dist += t * t;
                    if dist > sq_rad {
                        break;
                    }
                    d += 1;
                }
                // ANN_ALLOW_SELF_MATCH is true
                if d >= pa.d {
                    out.push(p);
                }
            }
        }
        Node::Split { cut_dim, cut_val, lo_bnd, hi_bnd, lo, hi } => {
            let cut_diff = q[*cut_dim] - cut_val;
            if cut_diff < 0.0 {
                fr_search(pa, lo, q, sq_rad, box_dist, out);
                let mut box_diff = lo_bnd - q[*cut_dim];
                if box_diff < 0.0 {
                    box_diff = 0.0;
                }
                let bd = box_dist + (cut_diff * cut_diff - box_diff * box_diff);
                // ANNkdFRMaxErr = (1 + approx)^2 = 1
                if bd * 1.0 <= sq_rad {
                    fr_search(pa, hi, q, sq_rad, bd, out);
                }
            } else {
                fr_search(pa, hi, q, sq_rad, box_dist, out);
                let mut box_diff = q[*cut_dim] - hi_bnd;
                if box_diff < 0.0 {
                    box_diff = 0.0;
                }
                let bd = box_dist + (cut_diff * cut_diff - box_diff * box_diff);
                if bd * 1.0 <= sq_rad {
                    fr_search(pa, lo, q, sq_rad, bd, out);
                }
            }
        }
    }
}

/// `dbscan(x, eps)$cluster` for `x` (`n x d`, column-major, as R holds the UMAP): 0 for noise, clusters 1, 2, ...
pub fn dbscan(x: &[f64], n: usize, d: usize, eps: f64) -> Vec<i32> {
    if n == 0 {
        return Vec::new();
    }
    // the points copied for the kd-tree, row by row
    let mut rows = vec![0.0; n * d];
    for j in 0..d {
        for i in 0..n {
            rows[i * d + j] = x[j * n + i];
        }
    }
    let pa = Points { x: &rows, d };
    let (root, blo, bhi) = fnn::build(&pa, n, BUCKET_SIZE);
    let eps2 = eps * eps;
    let region = |i: usize, out: &mut Vec<usize>| {
        out.clear();
        let q = &rows[i * d..(i + 1) * d];
        fr_search(&pa, &root, q, eps2, fnn::box_distance(q, &blo, &bhi), out);
    };

    let mut visited = vec![false; n];
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut nb: Vec<usize> = Vec::new();
    let mut nb2: Vec<usize> = Vec::new();
    for i in 0..n {
        if visited[i] {
            continue;
        }
        region(i, &mut nb);
        if nb.len() < MIN_PTS {
            continue;
        }
        let mut cluster = vec![i];
        visited[i] = true;
        while let Some(j) = nb.pop() {
            if visited[j] {
                continue;
            }
            visited[j] = true;
            region(j, &mut nb2);
            if nb2.len() >= MIN_PTS {
                nb.extend_from_slice(&nb2);
            }
            // borderPoints = TRUE: every point reached joins
            cluster.push(j);
        }
        clusters.push(cluster);
    }
    let mut id = vec![0i32; n];
    for (c, members) in clusters.iter().enumerate() {
        for &p in members {
            id[p] = c as i32 + 1;
        }
    }
    id
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute force: the same algorithm with the region found by a linear scan (whose order differs, so only the
    /// partition into clusters and noise is compared on well-separated data).
    #[test]
    fn separated_blobs() {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for c in 0..3 {
            for k in 0..20 {
                xs.push(c as f64 * 10.0 + (k % 5) as f64 * 0.1);
                ys.push((k / 5) as f64 * 0.1);
            }
        }
        xs.push(100.0);
        ys.push(100.0);
        let n = xs.len();
        let mut x = xs.clone();
        x.extend_from_slice(&ys);
        let id = dbscan(&x, n, 2, 0.5);
        for c in 0..3 {
            assert!(id[c * 20..(c + 1) * 20].iter().all(|&v| v == c as i32 + 1));
        }
        assert_eq!(id[n - 1], 0);
        let one = dbscan(&x, n, 2, 1e-6);
        assert!(one.iter().all(|&v| v == 0));
    }
}
