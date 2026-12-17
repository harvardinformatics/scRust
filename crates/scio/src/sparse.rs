//! A compressed sparse column matrix in R's `dgCMatrix` layout, and the 10x `matrix.mtx` reader.
//!
//! Entries are kept exactly as stored, **explicit zeros included**: the SoupX inputs store zeros,
//! and sctransform's `min_variance = (median(umi@x)/5)^2` counts every stored entry, so dropping
//! them would change results. Within each column, rows are increasing, as in a valid `dgCMatrix`.

use crate::tenx::find;
use std::io;
use std::path::Path;

/// `nrow x ncol`, column `j`'s entries at `p[j]..p[j + 1]` of `i` (0-based rows) and `x`.
#[derive(Debug, Clone, PartialEq)]
pub struct CscMatrix {
    pub nrow: usize,
    pub ncol: usize,
    pub p: Vec<usize>,
    pub i: Vec<u32>,
    pub x: Vec<f64>,
}

impl CscMatrix {
    /// An empty (all-zero) matrix.
    pub fn zeros(nrow: usize, ncol: usize) -> CscMatrix {
        CscMatrix { nrow, ncol, p: vec![0; ncol + 1], i: Vec::new(), x: Vec::new() }
    }

    pub fn nnz(&self) -> usize {
        self.x.len()
    }

    /// Rows and values of column `j`.
    pub fn col(&self, j: usize) -> (&[u32], &[f64]) {
        let (a, b) = (self.p[j], self.p[j + 1]);
        (&self.i[a..b], &self.x[a..b])
    }

    /// Checks the invariants of a `dgCMatrix`: `p` non-decreasing from 0 to nnz, rows in range and
    /// strictly increasing within each column.
    pub fn validate(&self) -> Result<(), String> {
        if self.p.len() != self.ncol + 1 || self.p[0] != 0 || self.p[self.ncol] != self.x.len() || self.i.len() != self.x.len() {
            return Err("inconsistent column pointers".into());
        }
        for j in 0..self.ncol {
            if self.p[j] > self.p[j + 1] {
                return Err(format!("column pointers decrease at column {j}"));
            }
            let (rows, _) = self.col(j);
            for w in rows.windows(2) {
                if w[0] >= w[1] {
                    return Err(format!("rows not increasing in column {j}"));
                }
            }
            if let Some(&r) = rows.last() {
                if r as usize >= self.nrow {
                    return Err(format!("row index out of range in column {j}"));
                }
            }
        }
        Ok(())
    }

    /// The columns `cols` in that order (R's `m[, cols]`): each column's entries are copied as
    /// stored, explicit zeros included.
    pub fn select_cols(&self, cols: &[usize]) -> CscMatrix {
        let nnz: usize = cols.iter().map(|&j| self.p[j + 1] - self.p[j]).sum();
        let mut out = CscMatrix { nrow: self.nrow, ncol: cols.len(), p: Vec::with_capacity(cols.len() + 1), i: Vec::with_capacity(nnz), x: Vec::with_capacity(nnz) };
        out.p.push(0);
        for &j in cols {
            let (r, v) = self.col(j);
            out.i.extend_from_slice(r);
            out.x.extend_from_slice(v);
            out.p.push(out.i.len());
        }
        out
    }

    /// The rows `rows` (increasing) in that order, as R's `m[rows, ]`: within each column the kept
    /// entries stay in order, explicit zeros included; row `rows[k]` becomes row `k`.
    pub fn select_rows(&self, rows: &[usize]) -> CscMatrix {
        let mut map = vec![u32::MAX; self.nrow];
        for (k, &r) in rows.iter().enumerate() {
            assert!(map[r] == u32::MAX, "select_rows: duplicate row {r}");
            if k > 0 {
                assert!(rows[k - 1] < r, "select_rows: rows must be increasing");
            }
            map[r] = k as u32;
        }
        let mut out = CscMatrix { nrow: rows.len(), ncol: self.ncol, p: Vec::with_capacity(self.ncol + 1), i: Vec::new(), x: Vec::new() };
        out.p.push(0);
        for j in 0..self.ncol {
            let (r, v) = self.col(j);
            for (&ri, &vi) in r.iter().zip(v) {
                let m = map[ri as usize];
                if m != u32::MAX {
                    out.i.push(m);
                    out.x.push(vi);
                }
            }
            out.p.push(out.i.len());
        }
        out
    }

    /// Columns of `self` followed by the columns of `other` (Matrix's `cbind`, which keeps every
    /// stored entry).
    pub fn cbind(&self, other: &CscMatrix) -> CscMatrix {
        assert_eq!(self.nrow, other.nrow, "cbind: row counts differ");
        let mut out = self.clone();
        let base = out.i.len();
        out.i.extend_from_slice(&other.i);
        out.x.extend_from_slice(&other.x);
        out.p.extend(other.p[1..].iter().map(|&q| q + base));
        out.ncol += other.ncol;
        out
    }

    /// The transpose's layout: for each row, its (column, value) entries in increasing column
    /// order, which is the order in which a column-major pass over the stored entries visits them.
    pub fn to_csr(&self) -> CsrMatrix {
        let mut counts = vec![0usize; self.nrow + 1];
        for &r in &self.i {
            counts[r as usize + 1] += 1;
        }
        for k in 0..self.nrow {
            counts[k + 1] += counts[k];
        }
        let mut next = counts.clone();
        let mut j_idx = vec![0u32; self.nnz()];
        let mut x = vec![0.0; self.nnz()];
        for j in 0..self.ncol {
            let (rows, vals) = self.col(j);
            for (&r, &v) in rows.iter().zip(vals) {
                let pos = next[r as usize];
                j_idx[pos] = j as u32;
                x[pos] = v;
                next[r as usize] += 1;
            }
        }
        CsrMatrix { nrow: self.nrow, ncol: self.ncol, p: counts, j: j_idx, x }
    }
}

/// Row-major companion of [`CscMatrix`]: row `r`'s entries at `p[r]..p[r + 1]`, in increasing
/// column order.
#[derive(Debug, Clone, PartialEq)]
pub struct CsrMatrix {
    pub nrow: usize,
    pub ncol: usize,
    pub p: Vec<usize>,
    pub j: Vec<u32>,
    pub x: Vec<f64>,
}

impl CsrMatrix {
    pub fn row(&self, r: usize) -> (&[u32], &[f64]) {
        let (a, b) = (self.p[r], self.p[r + 1]);
        (&self.j[a..b], &self.x[a..b])
    }
}

fn invalid(m: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m)
}

/// Parses an unsigned decimal integer token.
fn parse_usize(tok: &[u8]) -> Option<usize> {
    if tok.is_empty() || tok.len() > 19 {
        return None;
    }
    let mut v: usize = 0;
    for &c in tok {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + (c - b'0') as usize;
    }
    Some(v)
}

/// A value token: integers directly (exact), anything else through Rust's correctly rounded
/// parser. (The workflow's counts are integers, which R's `scan()` also reads exactly.)
fn parse_value(tok: &[u8]) -> Option<f64> {
    if let Some(v) = parse_usize(tok) {
        if v < (1usize << 53) {
            return Some(v as f64);
        }
    }
    std::str::from_utf8(tok).ok()?.parse::<f64>().ok()
}

/// The size line of a Matrix Market file, and whether its entries came in column-major order
/// with increasing rows within each column (then [`read_mtx`] keeps them in file order).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MtxShape {
    pub nrow: usize,
    pub ncol: usize,
    pub nnz: usize,
}

/// Reads the entries of `matrix.mtx(.gz)` in a 10x directory as a stream, without holding its
/// text: `shape` gets the size line, then `entry(row, col, value)` each entry in file order
/// (0-based), with the checks of [`read_mtx`]. Returns the shape and whether the entries were
/// in column-major order with increasing rows. A gzipped file is decoded piece by piece
/// ([`crate::gz::gunzip_stream`]); only its compressed bytes are held whole.
pub fn read_mtx_stream(dir: &Path, shape: &mut dyn FnMut(&MtxShape) -> io::Result<()>, entry: &mut dyn FnMut(u32, u32, f64)) -> io::Result<(MtxShape, bool)> {
    let path = find(dir, "matrix.mtx")?;
    let name = path.display().to_string();
    let bytes = std::fs::read(&path).map_err(|e| io::Error::new(e.kind(), format!("{name}: {e}")))?;
    let mut p = MtxParser { name: &name, state: State::Banner, carry: Vec::new(), shape: None, read: 0, sorted: true, prev: (0, 0), on_shape: shape, on_entry: entry, error: None };
    if crate::gz::is_gzip(&bytes) {
        crate::gz::gunzip_stream(&bytes, &mut |text| p.feed(text)).map_err(|e| invalid(format!("{name}: {e}")))?;
    } else {
        p.feed(&bytes);
    }
    drop(bytes);
    p.finish()
}

enum State {
    Banner,
    Size,
    Entries,
}

/// Matrix Market text, line by line as it arrives (a line may span pieces).
struct MtxParser<'a> {
    name: &'a str,
    state: State,
    carry: Vec<u8>,
    shape: Option<MtxShape>,
    read: usize,
    sorted: bool,
    prev: (usize, usize),
    on_shape: &'a mut dyn FnMut(&MtxShape) -> io::Result<()>,
    on_entry: &'a mut dyn FnMut(u32, u32, f64),
    error: Option<io::Error>,
}

impl MtxParser<'_> {
    /// Takes the next piece of text; false once an error stops the reading.
    fn feed(&mut self, text: &[u8]) -> bool {
        let mut rest = text;
        if !self.carry.is_empty() {
            match rest.iter().position(|&b| b == b'\n') {
                None => {
                    self.carry.extend_from_slice(rest);
                    return true;
                }
                Some(k) => {
                    let mut line = std::mem::take(&mut self.carry);
                    line.extend_from_slice(&rest[..k]);
                    rest = &rest[k + 1..];
                    if !self.line(&line) {
                        return false;
                    }
                }
            }
        }
        while let Some(k) = rest.iter().position(|&b| b == b'\n') {
            if !self.line(&rest[..k]) {
                return false;
            }
            rest = &rest[k + 1..];
        }
        self.carry.extend_from_slice(rest);
        true
    }

    fn fail(&mut self, m: String) -> bool {
        self.error = Some(invalid(format!("{}: {m}", self.name)));
        false
    }

    fn line(&mut self, line: &[u8]) -> bool {
        match self.state {
            State::Banner => {
                let banner = String::from_utf8_lossy(line);
                let words: Vec<String> = banner.split_whitespace().map(|w| w.to_ascii_lowercase()).collect();
                if words.len() < 5 || words[0] != "%%matrixmarket" || words[1] != "matrix" || words[2] != "coordinate"
                    || !(words[3] == "integer" || words[3] == "real") || words[4] != "general"
                {
                    return self.fail(format!("unsupported header {banner:?}"));
                }
                self.state = State::Size;
                true
            }
            State::Size => {
                if line.first() == Some(&b'%') {
                    return true;
                }
                let dims: Vec<usize> = line.split(|c| c.is_ascii_whitespace()).filter(|t| !t.is_empty()).filter_map(parse_usize).collect();
                if dims.len() != 3 {
                    return self.fail("bad size line".into());
                }
                let shape = MtxShape { nrow: dims[0], ncol: dims[1], nnz: dims[2] };
                if shape.nrow > u32::MAX as usize {
                    return self.fail("too many rows".into());
                }
                if let Err(e) = (self.on_shape)(&shape) {
                    self.error = Some(e);
                    return false;
                }
                self.shape = Some(shape);
                self.state = State::Entries;
                true
            }
            State::Entries => {
                let shape = self.shape.unwrap();
                let mut toks = line.split(|c| c.is_ascii_whitespace()).filter(|t| !t.is_empty());
                let Some(t0) = toks.next() else { return true };
                let (Some(t1), Some(t2)) = (toks.next(), toks.next()) else {
                    return self.fail("short entry line".into());
                };
                let Some(r) = parse_usize(t0) else { return self.fail("bad row index".into()) };
                let Some(c) = parse_usize(t1) else { return self.fail("bad column index".into()) };
                let Some(v) = parse_value(t2) else { return self.fail("bad value".into()) };
                if r == 0 || r > shape.nrow || c == 0 || c > shape.ncol {
                    return self.fail(format!("entry ({r}, {c}) out of range"));
                }
                if self.read > 0 && (c < self.prev.1 || (c == self.prev.1 && r <= self.prev.0)) {
                    self.sorted = false;
                }
                self.prev = (r, c);
                self.read += 1;
                (self.on_entry)((r - 1) as u32, (c - 1) as u32, v);
                true
            }
        }
    }

    fn finish(mut self) -> io::Result<(MtxShape, bool)> {
        if let Some(e) = self.error.take() {
            return Err(e);
        }
        // the last line, if the text does not end with a newline
        let last = std::mem::take(&mut self.carry);
        if !self.line(&last) {
            return Err(self.error.take().unwrap());
        }
        match (&self.state, self.shape) {
            (State::Banner, _) => Err(invalid(format!("{}: unsupported header \"\"", self.name))),
            (State::Size, _) | (_, None) => Err(invalid(format!("{}: no size line", self.name))),
            (State::Entries, Some(shape)) => {
                if self.read != shape.nnz {
                    return Err(invalid(format!("{}: expected {} entries, read {}", self.name, shape.nnz, self.read)));
                }
                Ok((shape, self.sorted))
            }
        }
    }
}

/// Reads `matrix.mtx(.gz)` from a 10x directory: a `coordinate` `integer` or `real` `general`
/// Matrix Market file. Entries are kept as stored, explicit zeros included; they are sorted into
/// column-major order with increasing rows if the file has them in another order. Duplicate
/// entries are an error. The text is read as a stream ([`read_mtx_stream`]).
pub fn read_mtx(dir: &Path) -> io::Result<CscMatrix> {
    let name = find(dir, "matrix.mtx")?.display().to_string();
    let mut rows: Vec<u32> = Vec::new();
    let mut cols: Vec<u32> = Vec::new();
    let mut vals: Vec<f64> = Vec::new();
    let (shape, sorted) = {
        let nnz = std::cell::Cell::new(0usize);
        let mut on_shape = |s: &MtxShape| {
            nnz.set(s.nnz);
            Ok(())
        };
        let mut on_entry = |r: u32, c: u32, v: f64| {
            if rows.capacity() == 0 {
                // the size line's count, which the entries are checked against at the end
                rows.reserve_exact(nnz.get());
                cols.reserve_exact(nnz.get());
                vals.reserve_exact(nnz.get());
            }
            rows.push(r);
            cols.push(c);
            vals.push(v);
        };
        read_mtx_stream(dir, &mut on_shape, &mut on_entry)?
    };
    let MtxShape { nrow, ncol, nnz } = shape;
    if !sorted {
        let mut idx: Vec<usize> = (0..nnz).collect();
        idx.sort_by_key(|&k| (cols[k], rows[k]));
        for w in idx.windows(2) {
            if (cols[w[0]], rows[w[0]]) == (cols[w[1]], rows[w[1]]) {
                return Err(invalid(format!("{name}: duplicate entry ({}, {})", rows[w[0]] + 1, cols[w[0]] + 1)));
            }
        }
        rows = idx.iter().map(|&k| rows[k]).collect();
        cols = idx.iter().map(|&k| cols[k]).collect();
        vals = idx.iter().map(|&k| vals[k]).collect();
    }
    let mut p = vec![0usize; ncol + 1];
    for &c in &cols {
        p[c as usize + 1] += 1;
    }
    for j in 0..ncol {
        p[j + 1] += p[j];
    }
    Ok(CscMatrix { nrow, ncol, p, i: rows, x: vals })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m() -> CscMatrix {
        // [[1, 0, 2], [0, 0(stored), 3]]
        CscMatrix { nrow: 2, ncol: 3, p: vec![0, 1, 2, 4], i: vec![0, 1, 0, 1], x: vec![1.0, 0.0, 2.0, 3.0] }
    }

    #[test]
    fn selection_keeps_stored_zeros() {
        let a = m();
        a.validate().unwrap();
        let s = a.select_cols(&[1, 1, 0]);
        assert_eq!((s.p.clone(), s.i.clone(), s.x.clone()), (vec![0, 1, 2, 3], vec![1, 1, 0], vec![0.0, 0.0, 1.0]));
        let r = a.select_rows(&[1]);
        assert_eq!((r.p, r.i, r.x), (vec![0, 0, 1, 2], vec![0, 0], vec![0.0, 3.0]));
        let c = a.cbind(&s);
        assert_eq!(c.ncol, 6);
        c.validate().unwrap();
        let t = a.to_csr();
        assert_eq!(t.row(1), (&[1u32, 2][..], &[0.0, 3.0][..]));
    }

    #[test]
    fn reads_a_tier_t_matrix() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/doubletfinder/soupx_tenx_test/input");
        let a = read_mtx(&dir).unwrap();
        a.validate().unwrap();
        assert_eq!((a.nrow, a.ncol, a.nnz()), (2000, 300, 64934));
        // soupx_tenx_test stores 2,686 explicit zeros (docs/validation/doubletfinder_m2.md)
        assert_eq!(a.x.iter().filter(|&&v| v == 0.0).count(), 2686);
    }

    /// The parser reads the same entries whichever way the text is cut into pieces, with the
    /// file's checks: lines spanning pieces, comment lines, a last line without a newline.
    #[test]
    fn parses_text_cut_anywhere() {
        let text = b"%%MatrixMarket matrix coordinate real general\n%comment\n%another\n3 2 4\n1 1 1.5\n3 1 0\n2 2 7\n3 2 -2.25e-3";
        let parse = |cuts: &[usize]| -> io::Result<(Vec<(u32, u32, f64)>, MtxShape, bool)> {
            let mut entries = Vec::new();
            let (mut on_shape, mut on_entry) = (|_: &MtxShape| Ok(()), |r: u32, c: u32, v: f64| entries.push((r, c, v)));
            let mut p = MtxParser { name: "t", state: State::Banner, carry: Vec::new(), shape: None, read: 0, sorted: true, prev: (0, 0), on_shape: &mut on_shape, on_entry: &mut on_entry, error: None };
            let mut at = 0;
            for &c in cuts.iter().chain([text.len()].iter()) {
                p.feed(&text[at..c]);
                at = c;
            }
            let (shape, sorted) = p.finish()?;
            Ok((entries, shape, sorted))
        };
        let whole = parse(&[]).unwrap();
        assert_eq!(whole.0, vec![(0, 0, 1.5), (2, 0, 0.0), (1, 1, 7.0), (2, 1, -2.25e-3)]);
        assert_eq!((whole.1, whole.2), (MtxShape { nrow: 3, ncol: 2, nnz: 4 }, true));
        for step in 1..12 {
            let cuts: Vec<usize> = (step..text.len()).step_by(step).collect();
            assert_eq!(parse(&cuts).unwrap(), whole, "pieces of {step}");
        }
        for k in 0..text.len() {
            assert_eq!(parse(&[k]).unwrap(), whole, "cut at {k}");
        }
    }

}
