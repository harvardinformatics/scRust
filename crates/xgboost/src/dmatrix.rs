//! xgboost's `SimpleDMatrix` as scDblFinder makes it: `XGDMatrixCreateFromDense` on R's double matrix
//! (column-major, each value cast to float, NaN missing), its labels (`XGDMatrixSetInfoFromInterface`,
//! cast to float), its row slices (`XGDMatrixSliceDMatrixEx`: the rows in the order given), and the sorted
//! columns ColMaker reads (`SortedCSCPage`: `GetTranspose`, each column in row order, then
//! `SortRows` with libstdc++'s `std::sort` by value).

use crate::threads::for_each_mut;
use rcompat::cxx::sort_by;

/// `xgboost::Entry`: a column (in a row) or a row (in a column), and the value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Entry {
    pub index: u32,
    pub fvalue: f32,
}

/// The rows (CSR, missing values left out) and the labels.
#[derive(Debug, Clone)]
pub struct DMatrix {
    pub nrow: usize,
    pub ncol: usize,
    pub offset: Vec<usize>,
    pub data: Vec<Entry>,
    pub labels: Vec<f32>,
}

/// `SortedCSCPage`: each column's entries (`index` the row), sorted by value.
#[derive(Debug, Clone)]
pub struct SortedColumns {
    pub offset: Vec<usize>,
    pub data: Vec<Entry>,
}

impl SortedColumns {
    pub fn col(&self, j: usize) -> &[Entry] {
        &self.data[self.offset[j]..self.offset[j + 1]]
    }
}

impl DMatrix {
    /// `xgb.DMatrix(data = x, label = labels)` of an `nrow x ncol` column-major double matrix.
    pub fn from_dense(x: &[f64], nrow: usize, ncol: usize, labels: &[f64]) -> Result<DMatrix, String> {
        assert_eq!(x.len(), nrow * ncol);
        if !labels.is_empty() && labels.len() != nrow {
            return Err(format!("{} labels for {nrow} rows", labels.len()));
        }
        let mut offset = Vec::with_capacity(nrow + 1);
        let mut data = Vec::new();
        offset.push(0);
        for i in 0..nrow {
            for j in 0..ncol {
                let v = x[i + j * nrow] as f32;
                if v.is_nan() {
                    continue;
                }
                if v.is_infinite() {
                    return Err("Input data contains `inf` or a value too large".into());
                }
                data.push(Entry { index: j as u32, fvalue: v });
            }
            offset.push(data.len());
        }
        Ok(DMatrix { nrow, ncol, offset, data, labels: labels.iter().map(|&v| v as f32).collect() })
    }

    pub fn row(&self, i: usize) -> &[Entry] {
        &self.data[self.offset[i]..self.offset[i + 1]]
    }

    /// `XGDMatrixSliceDMatrixEx(rows)`: the rows (0-based) in the order given, with their labels.
    pub fn slice(&self, rows: &[usize]) -> DMatrix {
        let mut offset = Vec::with_capacity(rows.len() + 1);
        let mut data = Vec::new();
        offset.push(0);
        for &r in rows {
            data.extend_from_slice(self.row(r));
            offset.push(data.len());
        }
        let labels = if self.labels.is_empty() { Vec::new() } else { rows.iter().map(|&r| self.labels[r]).collect() };
        DMatrix { nrow: rows.len(), ncol: self.ncol, offset, data, labels }
    }

    /// The sorted columns: the transpose (each column's entries in row order), each column sorted by
    /// value with `std::sort` and `Entry::CmpValue`; the columns sorted on up to `jobs` threads, each on one.
    pub fn sorted_columns(&self, jobs: usize) -> SortedColumns {
        let mut count = vec![0usize; self.ncol];
        for e in &self.data {
            count[e.index as usize] += 1;
        }
        let mut offset = Vec::with_capacity(self.ncol + 1);
        offset.push(0);
        for c in &count {
            offset.push(offset.last().unwrap() + c);
        }
        let mut fill = offset.clone();
        let mut data = vec![Entry { index: 0, fvalue: 0.0 }; self.data.len()];
        for i in 0..self.nrow {
            for e in self.row(i) {
                let j = e.index as usize;
                data[fill[j]] = Entry { index: i as u32, fvalue: e.fvalue };
                fill[j] += 1;
            }
        }
        let mut columns: Vec<&mut [Entry]> = Vec::with_capacity(self.ncol);
        let mut rest = &mut data[..];
        for j in 0..self.ncol {
            let (c, tail) = rest.split_at_mut(offset[j + 1] - offset[j]);
            columns.push(c);
            rest = tail;
        }
        let jobs = if self.data.len() < 1 << 15 { 1 } else { jobs };
        for_each_mut(&mut columns, jobs, |_, c, _| sort_by(c, |a, b| a.fvalue < b.fvalue));
        SortedColumns { offset, data }
    }

    /// ColMaker's `LazyGetColumnDensity`: `1 - (float) nmiss / num_row` per column.
    pub fn column_densities(&self, cols: &SortedColumns) -> Vec<f32> {
        (0..self.ncol)
            .map(|j| {
                let nmiss = self.nrow - cols.col(j).len();
                1.0f32 - (nmiss as f32) / (self.nrow as f32)
            })
            .collect()
    }
}
