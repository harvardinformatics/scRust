//! The soup profile (SoupX 1.6.2's `estimateSoup`, called by `SoupChannel`; docs/PLAN.md G1 step 1) and the
//! cells' totals.
//!
//! `estimateSoup(sc, soupRange = c(0, 100))` takes the raw matrix's droplets with `0 < total < 100`
//! (`nDropUMIs = colSums(tod)`, `which(nDropUMIs > 0 & nDropUMIs < 100)`), and for each gene
//! `counts = rowSums(tod[, w])` and `est = counts / sum(tod[, w])`. Matrix's `rowSums` adds each row's
//! stored values in double, column by column; `sum` adds in long double. The counts are integers, so
//! both sums are exact in either order, and `est` is one division.
//!
//! [`SoupBuilder`] takes the raw matrix's entries as a stream in stored (column) order and keeps a
//! droplet's entries only until its total is known: the raw matrix (up to 3.3 million droplets) is never
//! held whole, as R holds it.

use scio::counts::Counts;
use scio::sparse::CscMatrix;

/// The soup profile: per feature of the raw matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct SoupProfile {
    /// `est`: the feature's share of the soup droplets' counts.
    pub est: Vec<f64>,
    /// `counts`: the feature's counts in the soup droplets.
    pub counts: Vec<f64>,
    /// How many droplets the soup is made of.
    pub droplets: usize,
    /// Their total (`sum(tod[, w])`).
    pub total: f64,
    /// The raw matrix's droplets.
    pub raw_droplets: usize,
}

/// Builds the soup profile from the raw matrix's entries in stored order (column by column).
pub struct SoupBuilder {
    lo: f64,
    hi: f64,
    counts: Vec<f64>,
    col: Option<u32>,
    col_total: f64,
    col_entries: Vec<(u32, f64)>,
    droplets: usize,
    total: f64,
    raw_droplets: usize,
}

impl SoupBuilder {
    /// For a raw matrix of `nrow` features and `ncol` droplets; `soup_range` is SoupX's `soupRange`
    /// (the open interval of droplet totals, `c(0, 100)` by default).
    pub fn new(nrow: usize, ncol: usize, soup_range: (f64, f64)) -> SoupBuilder {
        SoupBuilder {
            lo: soup_range.0,
            hi: soup_range.1,
            counts: vec![0.0; nrow],
            col: None,
            col_total: 0.0,
            col_entries: Vec::new(),
            droplets: 0,
            total: 0.0,
            raw_droplets: ncol,
        }
    }

    fn flush(&mut self) {
        if self.col.is_some() {
            if self.col_total > self.lo && self.col_total < self.hi {
                for &(i, x) in &self.col_entries {
                    self.counts[i as usize] += x;
                    self.total += x;
                }
                self.droplets += 1;
            }
            self.col_entries.clear();
            self.col_total = 0.0;
        }
    }

    /// The next entry (0-based row and column), in column order. Droplets with no entry have total 0,
    /// outside the soup.
    #[inline]
    pub fn add(&mut self, row: u32, col: u32, x: f64) {
        if self.col != Some(col) {
            self.flush();
            self.col = Some(col);
        }
        self.col_total += x;
        self.col_entries.push((row, x));
    }

    pub fn finish(mut self) -> SoupProfile {
        self.flush();
        let est = self.counts.iter().map(|&c| c / self.total).collect();
        SoupProfile { est, counts: self.counts, droplets: self.droplets, total: self.total, raw_droplets: self.raw_droplets }
    }
}

impl SoupProfile {
    /// The soup profile of a raw matrix in memory.
    pub fn from_matrix(raw: &CscMatrix, soup_range: (f64, f64)) -> SoupProfile {
        let mut b = SoupBuilder::new(raw.nrow, raw.ncol, soup_range);
        for j in 0..raw.ncol {
            let (rows, xs) = raw.col(j);
            for (&i, &x) in rows.iter().zip(xs) {
                b.add(i, j as u32, x);
            }
        }
        b.finish()
    }

    /// The soup profile of a raw 10x directory read whole.
    pub fn from_counts(raw: &Counts, soup_range: (f64, f64)) -> SoupProfile {
        SoupProfile::from_matrix(&raw.matrix, soup_range)
    }
}

/// `nUMIs = colSums(toc)`: each cell's total (Matrix's `colSums`, a double per column in stored order).
pub fn cell_totals(toc: &CscMatrix) -> Vec<f64> {
    (0..toc.ncol)
        .map(|j| {
            let (_, xs) = toc.col(j);
            let mut s = 0.0;
            for &x in xs {
                s += x;
            }
            s
        })
        .collect()
}
