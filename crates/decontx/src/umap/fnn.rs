//! U2 below 4,096 cells: FNN 1.1.4.1's `get.knn(X, k, algorithm = "kd_tree")` (`get_KNN_kd` in `src/KNN_ANN.cpp`),
//! as uwot's `FNN_nn(X, k = 15, include_self = TRUE)` calls it, with ANN 1.1's kd-tree (`ANNkd_tree` built with
//! `ANN_KD_SUGGEST`, the sliding-midpoint rule, bucket size 1; `annkSearch` with `eps = 0`), statement by
//! statement (`kd_tree.cpp`, `kd_split.cpp`, `kd_util.cpp`, `kd_search.cpp`, `pr_queue_k.h`).
//!
//! `get_KNN_kd` asks for `k + 1` neighbours of each point and drops the first, taking it to be the point itself
//! (with duplicate points it may be another, and the point itself is then kept further down); distances are the
//! square roots of ANN's squared distances, summed coordinate by coordinate in `double`. uwot puts each point
//! first, at distance 0. The order among equal distances is ANN's traversal order, which this port keeps.

/// `FNN_err` in `kd_split.cpp`.
const FNN_ERR: f64 = 0.001;

pub(crate) enum Node {
    Leaf(Vec<usize>),
    Split { cut_dim: usize, cut_val: f64, lo_bnd: f64, hi_bnd: f64, lo: Box<Node>, hi: Box<Node> },
}

/// The points: `n` points of `d` coordinates, row by row (`t(data)`).
pub(crate) struct Points<'a> {
    pub(crate) x: &'a [f64],
    pub(crate) d: usize,
}

impl Points<'_> {
    #[inline]
    pub(crate) fn at(&self, i: usize, k: usize) -> f64 {
        self.x[i * self.d + k]
    }
}

fn spread(pa: &Points, pidx: &[usize], k: usize) -> f64 {
    let (mut min, mut max) = (pa.at(pidx[0], k), pa.at(pidx[0], k));
    for &p in &pidx[1..] {
        let c = pa.at(p, k);
        if c < min {
            min = c;
        } else if c > max {
            max = c;
        }
    }
    max - min
}

fn min_max(pa: &Points, pidx: &[usize], k: usize) -> (f64, f64) {
    let (mut min, mut max) = (pa.at(pidx[0], k), pa.at(pidx[0], k));
    for &p in &pidx[1..] {
        let c = pa.at(p, k);
        if c < min {
            min = c;
        } else if c > max {
            max = c;
        }
    }
    (min, max)
}

/// `annPlaneSplit`: permutes `pidx` about `cv` along `k`; returns `(br1, br2)`.
fn plane_split(pa: &Points, pidx: &mut [usize], k: usize, cv: f64) -> (usize, usize) {
    let n = pidx.len() as isize;
    let (mut l, mut r): (isize, isize) = (0, n - 1);
    loop {
        while l < n && pa.at(pidx[l as usize], k) < cv {
            l += 1;
        }
        while r >= 0 && pa.at(pidx[r as usize], k) >= cv {
            r -= 1;
        }
        if l > r {
            break;
        }
        pidx.swap(l as usize, r as usize);
        l += 1;
        r -= 1;
    }
    let br1 = l;
    r = n - 1;
    loop {
        while l < n && pa.at(pidx[l as usize], k) <= cv {
            l += 1;
        }
        while r >= br1 && pa.at(pidx[r as usize], k) > cv {
            r -= 1;
        }
        if l > r {
            break;
        }
        pidx.swap(l as usize, r as usize);
        l += 1;
        r -= 1;
    }
    (br1 as usize, l as usize)
}

/// `sl_midpt_split`: the cutting dimension and value, and the points on the low side.
fn sl_midpt_split(pa: &Points, pidx: &mut [usize], lo: &[f64], hi: &[f64]) -> (usize, f64, usize) {
    let (n, dim) = (pidx.len(), pa.d);
    let mut max_length = hi[0] - lo[0];
    for k in 1..dim {
        let length = hi[k] - lo[k];
        if length > max_length {
            max_length = length;
        }
    }
    let mut max_spread = -1.0;
    let mut cut_dim = 0;
    for k in 0..dim {
        if (hi[k] - lo[k]) >= (1.0 - FNN_ERR) * max_length {
            let spr = spread(pa, pidx, k);
            if spr > max_spread {
                max_spread = spr;
                cut_dim = k;
            }
        }
    }
    let ideal = (lo[cut_dim] + hi[cut_dim]) / 2.0;
    let (min, max) = min_max(pa, pidx, cut_dim);
    let cut_val = if ideal < min {
        min
    } else if ideal > max {
        max
    } else {
        ideal
    };
    let (br1, br2) = plane_split(pa, pidx, cut_dim, cut_val);
    let half = n / 2;
    let n_lo = if ideal < min {
        1
    } else if ideal > max {
        n - 1
    } else if br1 > half {
        br1
    } else if br2 < half {
        br2
    } else {
        half
    };
    (cut_dim, cut_val, n_lo)
}

/// `rkd_tree` with bucket size `bsp` (FNN: 1; dbscan: 10), the sliding-midpoint rule.
pub(crate) fn rkd_tree(pa: &Points, pidx: &mut [usize], lo: &mut [f64], hi: &mut [f64], bsp: usize) -> Node {
    let n = pidx.len();
    if n <= bsp {
        return Node::Leaf(pidx.to_vec());
    }
    let (cd, cv, n_lo) = sl_midpt_split(pa, pidx, lo, hi);
    let (lv, hv) = (lo[cd], hi[cd]);
    let (left, right) = pidx.split_at_mut(n_lo);
    hi[cd] = cv;
    let lo_child = rkd_tree(pa, left, lo, hi, bsp);
    hi[cd] = hv;
    lo[cd] = cv;
    let hi_child = rkd_tree(pa, right, lo, hi, bsp);
    lo[cd] = lv;
    Node::Split { cut_dim: cd, cut_val: cv, lo_bnd: lv, hi_bnd: hv, lo: Box::new(lo_child), hi: Box::new(hi_child) }
}

/// `ANNmin_k`: the k smallest keys, sorted, ties after earlier insertions.
struct MinK {
    k: usize,
    keys: Vec<f64>,
    info: Vec<usize>,
}

impl MinK {
    fn new(k: usize) -> MinK {
        MinK { k, keys: Vec::with_capacity(k + 1), info: Vec::with_capacity(k + 1) }
    }

    fn max_key(&self) -> f64 {
        if self.keys.len() == self.k {
            self.keys[self.k - 1]
        } else {
            f64::MAX
        }
    }

    fn insert(&mut self, kv: f64, inf: usize) {
        let mut i = self.keys.len();
        while i > 0 && self.keys[i - 1] > kv {
            i -= 1;
        }
        self.keys.insert(i, kv);
        self.info.insert(i, inf);
        if self.keys.len() > self.k {
            self.keys.truncate(self.k);
            self.info.truncate(self.k);
        }
    }
}

struct Search<'a> {
    pa: &'a Points<'a>,
    q: &'a [f64],
    mk: MinK,
}

impl Search<'_> {
    fn search(&mut self, node: &Node, box_dist: f64) {
        match node {
            Node::Leaf(bkt) => {
                let mut min_dist = self.mk.max_key();
                for &p in bkt {
                    let mut dist = 0.0;
                    let mut d = 0;
                    while d < self.pa.d {
                        let t = self.q[d] - self.pa.at(p, d);
                        dist += t * t;
                        if dist > min_dist {
                            break;
                        }
                        d += 1;
                    }
                    if d >= self.pa.d {
                        self.mk.insert(dist, p);
                        min_dist = self.mk.max_key();
                    }
                }
            }
            Node::Split { cut_dim, cut_val, lo_bnd, hi_bnd, lo, hi } => {
                let cut_diff = self.q[*cut_dim] - cut_val;
                if cut_diff < 0.0 {
                    self.search(lo, box_dist);
                    let mut box_diff = lo_bnd - self.q[*cut_dim];
                    if box_diff < 0.0 {
                        box_diff = 0.0;
                    }
                    let bd = box_dist + (cut_diff * cut_diff - box_diff * box_diff);
                    if bd * 1.0 < self.mk.max_key() {
                        self.search(hi, bd);
                    }
                } else {
                    self.search(hi, box_dist);
                    let mut box_diff = self.q[*cut_dim] - hi_bnd;
                    if box_diff < 0.0 {
                        box_diff = 0.0;
                    }
                    let bd = box_dist + (cut_diff * cut_diff - box_diff * box_diff);
                    if bd * 1.0 < self.mk.max_key() {
                        self.search(lo, bd);
                    }
                }
            }
        }
    }
}

/// `annBoxDistance`.
pub(crate) fn box_distance(q: &[f64], lo: &[f64], hi: &[f64]) -> f64 {
    let mut dist = 0.0;
    for d in 0..q.len() {
        if q[d] < lo[d] {
            let t = lo[d] - q[d];
            dist += t * t;
        } else if q[d] > hi[d] {
            let t = q[d] - hi[d];
            dist += t * t;
        }
    }
    dist
}

/// `ANNkd_tree(pa, n, d, bsp, ANN_KD_SUGGEST)`: `annEnclRect`, then `rkd_tree`. Returns the root and the
/// bounding box.
pub(crate) fn build(pa: &Points, n: usize, bsp: usize) -> (Node, Vec<f64>, Vec<f64>) {
    let d = pa.d;
    let mut pidx: Vec<usize> = (0..n).collect();
    let mut lo = vec![0.0; d];
    let mut hi = vec![0.0; d];
    for k2 in 0..d {
        let (mut l, mut h) = (pa.at(0, k2), pa.at(0, k2));
        for i in 0..n {
            let c = pa.at(i, k2);
            if c < l {
                l = c;
            } else if c > h {
                h = c;
            }
        }
        lo[k2] = l;
        hi[k2] = h;
    }
    let (blo, bhi) = (lo.clone(), hi.clone());
    let root = rkd_tree(pa, &mut pidx, &mut lo, &mut hi, bsp);
    (root, blo, bhi)
}

/// uwot's `FNN_nn(X, k, include_self = TRUE)` for `X` (`n x d`, column-major): `(idx, dist)`, each `n x k`
/// column-major, indices 1-based as R returns them.
pub fn fnn_nn(x: &[f64], n: usize, d: usize, k: usize) -> (Vec<i32>, Vec<f64>) {
    assert!(k >= 2 && k <= n, "fnn_nn: k must be in 2..=n");
    // t(data): row by row
    let mut rows = vec![0.0; n * d];
    for j in 0..d {
        for i in 0..n {
            rows[i * d + j] = x[j * n + i];
        }
    }
    let pa = Points { x: &rows, d };
    let (root, blo, bhi) = build(&pa, n, 1);
    let kk = k; // get.knn(X, k - 1) asks ANN for k neighbours and drops the first
    let mut idx = vec![0i32; n * k];
    let mut dist = vec![0.0; n * k];
    for i in 0..n {
        let q = &rows[i * d..(i + 1) * d];
        let mut s = Search { pa: &pa, q, mk: MinK::new(kk) };
        let b = box_distance(q, &blo, &bhi);
        s.search(&root, b);
        idx[i] = i as i32 + 1;
        dist[i] = 0.0;
        for j in 1..kk {
            idx[j * n + i] = s.mk.info[j] as i32 + 1;
            dist[j * n + i] = s.mk.keys[j].sqrt();
        }
    }
    (idx, dist)
}
