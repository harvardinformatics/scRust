//! Q2 (docs/PLAN.md D1 step 2, D2): the artificial doublets of scDblFinder 1.24.10's random path,
//! `getArtificialDoublets(x, n, clusters = NULL)` and `createDoublets(adjustSize = FALSE,
//! halfSize = 0.25, resamp = 0.25)` (`R/getArtificialDoublets.R`), with every draw R makes from its
//! stream, in R's order.
//!
//! Matrix's arithmetic on dgCMatrix drops the entries whose result is zero: the sum of two cells'
//! counts keeps only non-zero sums (so an explicit zero of the input, added to a missing entry,
//! disappears), and the resampled columns keep only non-zero Poisson values. Checked against the
//! digests R recorded (M18's instrumented runs: `prepois_x_sha256`, the doublets' slots).

use crate::features::col_sums;
use rcompat::poisson::RPois;
use rcompat::quantile::quantile7;
use rcompat::rng::RRng;
use rcompat::sample::sample_int;
use scio::sparse::CscMatrix;

/// The number of artificial doublets scDblFinder asks for without clusters:
/// `min(25000, max(1500, ceiling(0.8 n), 10 * length(unique(NULL))^2 = 0))`.
pub fn n_artificial(n_cells: usize) -> usize {
    let c = (n_cells as f64 * 0.8).ceil() as usize;
    25000.min(1500.max(c))
}

/// Everything `getArtificialDoublets` computes on its way, for the stage checks.
#[derive(Debug, Clone)]
pub struct ArtificialDoublets {
    /// `ls`: every real cell's library size on the given rows (`Matrix::colSums`)
    pub libsizes: Vec<f64>,
    /// `quantile(ls, 0.05)` and `quantile(ls, 0.95)` (type 7)
    pub quantiles: (f64, f64),
    /// `w`: the parent cells, 0-based positions among the real cells
    pub parents: Vec<usize>,
    /// whether every ordered pair was taken (`ncol(x)^2 <= n`: `expand.grid`)
    pub pairs_all: bool,
    /// the pairs, 0-based positions among the parents, after removing a cell paired with itself
    pub pairs: Vec<(usize, usize)>,
    /// the halved doublets (createDoublets' `wAd`), 0-based, in draw order; also the resampled ones
    pub halved: Vec<usize>,
    /// the doublets' counts before `rpois` (the sums, halved where drawn)
    pub prepois: CscMatrix,
    /// the artificial doublets' counts (`rDbl.1`, ...), rows as the input's
    pub counts: CscMatrix,
}

/// Error from the draws (R would stop with the same message).
#[derive(Debug, Clone, PartialEq)]
pub struct DoubletError(pub String);

impl std::fmt::Display for DoubletError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for DoubletError {}

fn sample(rng: &mut RRng, n: usize, size: usize, replace: bool) -> Result<Vec<usize>, DoubletError> {
    sample_int(rng, n, size, replace).map_err(|e| DoubletError(e.to_string()))
}

/// The sum of two columns with Matrix's semantics: the union of their stored rows, each sum in
/// double, zero results dropped.
fn add_cols(x: &CscMatrix, a: usize, b: usize, i_out: &mut Vec<u32>, x_out: &mut Vec<f64>) {
    let (ia, xa) = x.col(a);
    let (ib, xb) = x.col(b);
    let (mut p, mut q) = (0, 0);
    while p < ia.len() || q < ib.len() {
        let (r, v) = if q >= ib.len() || (p < ia.len() && ia[p] < ib[q]) {
            p += 1;
            (ia[p - 1], xa[p - 1])
        } else if p >= ia.len() || ib[q] < ia[p] {
            q += 1;
            (ib[q - 1], xb[q - 1])
        } else {
            p += 1;
            q += 1;
            (ia[p - 1], xa[p - 1] + xb[q - 1])
        };
        if v != 0.0 {
            i_out.push(r);
            x_out.push(v);
        }
    }
}

/// `createDoublets(x, dbl.idx, adjustSize = FALSE, halfSize = 0.25, resamp = 0.25)` on the parents'
/// counts `x` and the pairs (0-based columns of `x`). Returns (halved, prepois, counts).
fn create_doublets(
    x: &CscMatrix,
    pairs: &[(usize, usize)],
    rng: &mut RRng,
    pois: &mut RPois,
) -> Result<(Vec<usize>, CscMatrix, CscMatrix), DoubletError> {
    let n = pairs.len();
    // wAd <- sample.int(nrow(dbl.idx), size = round(adjustSize * nrow(dbl.idx))): size 0, no draws
    sample(rng, n, 0, false)?;
    // x1 <- x[, dbl.idx[wNad, 1]] + x[, dbl.idx[wNad, 2]], wNad = all pairs
    let mut m = CscMatrix { nrow: x.nrow, ncol: n, p: Vec::with_capacity(n + 1), i: Vec::new(), x: Vec::new() };
    m.p.push(0);
    for &(a, b) in pairs {
        add_cols(x, a, b, &mut m.i, &mut m.x);
        m.p.push(m.i.len());
    }
    // halfSize > 0: x[, wAd] <- x[, wAd] / 2
    let k = (0.25 * n as f64).ceil() as usize;
    let halved = sample(rng, n, k, false)?;
    for &c in &halved {
        for v in &mut m.x[m.p[c]..m.p[c + 1]] {
            *v /= 2.0;
        }
    }
    let prepois = m.clone();
    // resamp == halfSize, so the same wAd: x[, wAd] <- matrix(as.integer(rpois(nrow(x) * length(wAd),
    //   as.numeric(as.matrix(x[, wAd])))), nrow = nrow(x)), column-major in wAd's order
    let mut newcols: Vec<Option<(Vec<u32>, Vec<f64>)>> = vec![None; n];
    let mut dense = vec![0.0; m.nrow];
    for &c in &halved {
        dense.iter_mut().for_each(|v| *v = 0.0);
        for t in m.p[c]..m.p[c + 1] {
            dense[m.i[t] as usize] = m.x[t];
        }
        let (mut ci, mut cx) = (Vec::new(), Vec::new());
        for (r, &mu) in dense.iter().enumerate() {
            let v = pois.draw(rng, mu);
            if v.is_nan() {
                return Err(DoubletError(format!("rpois gave NA for mean {mu}")));
            }
            // as.integer(): whole numbers below 2^31 here
            if v != 0.0 {
                ci.push(r as u32);
                cx.push(v);
            }
        }
        newcols[c] = Some((ci, cx));
    }
    let mut out = CscMatrix { nrow: m.nrow, ncol: n, p: Vec::with_capacity(n + 1), i: Vec::new(), x: Vec::new() };
    out.p.push(0);
    for c in 0..n {
        match &newcols[c] {
            Some((ci, cx)) => {
                out.i.extend_from_slice(ci);
                out.x.extend_from_slice(cx);
            }
            None => {
                out.i.extend_from_slice(&m.i[m.p[c]..m.p[c + 1]]);
                out.x.extend_from_slice(&m.x[m.p[c]..m.p[c + 1]]);
            }
        }
        out.p.push(out.i.len());
    }
    Ok((halved, prepois, out))
}

/// `getArtificialDoublets(x, n = n_ad, clusters = NULL)` on the real cells' counts `x` (the selected
/// rows), drawing from `rng` and `pois` (R's one stream, and `rpois`'s state).
pub fn get_artificial_doublets(
    x: &CscMatrix,
    n_ad: usize,
    rng: &mut RRng,
    pois: &mut RPois,
) -> Result<ArtificialDoublets, DoubletError> {
    let ls = col_sums(x);
    let q05 = quantile7(&ls, &[0.05])[0];
    let q95 = quantile7(&ls, &[0.95])[0];
    let parents: Vec<usize> = (0..ls.len()).filter(|&j| ls[j] > 0.0 && ls[j] >= q05 && ls[j] <= q95).collect();
    let xp = x.select_cols(&parents);
    let m = parents.len();
    let (pairs_all, raw): (bool, Vec<(usize, usize)>) = if (m as f64) * (m as f64) <= n_ad as f64 {
        // expand.grid(seq_len(m), seq_len(m)): the first column varies fastest
        (true, (0..m).flat_map(|j| (0..m).map(move |i| (i, j))).collect())
    } else {
        let v = sample(rng, m, 2 * n_ad, 2 * n_ad >= m)?;
        (false, (0..n_ad).map(|k| (v[k], v[n_ad + k])).collect())
    };
    let pairs: Vec<(usize, usize)> = raw.into_iter().filter(|&(a, b)| a != b).collect();
    let (halved, prepois, counts) = create_doublets(&xp, &pairs, rng, pois)?;
    Ok(ArtificialDoublets { libsizes: ls, quantiles: (q05, q95), parents, pairs_all, pairs, halved, prepois, counts })
}
