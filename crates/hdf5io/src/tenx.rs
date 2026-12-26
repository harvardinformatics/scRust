//! Cell Ranger's feature-barcode matrix in HDF5 (`raw_feature_bc_matrix.h5`, the "CellRanger v3"
//! layout CellBender reads), as a [`scio::Counts`]:
//!
//! ```text
//! /matrix/barcodes                 strings, one per column
//! /matrix/data, indices, indptr    the CSC matrix (genes x barcodes; 0-based rows)
//! /matrix/shape                    [n_features, n_barcodes]
//! /matrix/features/id, name, feature_type   strings, one per row
//! ```
//!
//! The counts are kept exactly as stored, explicit zeros included, as `scio`'s Matrix Market reader
//! keeps them; the feature lines are `id\tname\tfeature_type`, as Cell Ranger writes
//! `features.tsv.gz`. The older layout (one group per genome, with `genes` and `gene_names`) is not
//! read: none of the workflow's inputs uses it.

use crate::{err, Container, File, Result};
use scio::{CscMatrix, Counts};
use std::path::Path;

/// Reads `path`'s `/matrix` group.
pub fn read_counts(path: impl AsRef<Path>) -> Result<Counts> {
    let f = File::open(path.as_ref())?;
    if !f.exists("matrix")? {
        let members = f.members()?;
        return err(format!("{}: no /matrix group (members {members:?}); only the Cell Ranger v3 layout is read", path.as_ref().display()));
    }
    let m = f.group("matrix")?;
    let shape: Vec<i64> = m.dataset("shape")?.read()?;
    if shape.len() != 2 || shape.iter().any(|&d| d < 0) {
        return err(format!("{}: /matrix/shape is {shape:?}", path.as_ref().display()));
    }
    let (nrow, ncol) = (shape[0] as usize, shape[1] as usize);
    let barcodes = m.dataset("barcodes")?.read_strings()?;
    let x: Vec<f64> = m.dataset("data")?.read()?;
    let i: Vec<i64> = m.dataset("indices")?.read()?;
    let p: Vec<i64> = m.dataset("indptr")?.read()?;
    let feats = m.group("features")?;
    let id = feats.dataset("id")?.read_strings()?;
    let name = feats.dataset("name")?.read_strings()?;
    let kind = feats.dataset("feature_type")?.read_strings()?;
    if name.len() != id.len() || kind.len() != id.len() {
        return err(format!("{}: {} feature ids, {} names, {} types", path.as_ref().display(), id.len(), name.len(), kind.len()));
    }
    let i: Vec<u32> = i.into_iter().map(|r| if r < 0 || r as usize >= nrow { u32::MAX } else { r as u32 }).collect();
    let p: Vec<usize> = p.into_iter().map(|q| q.max(0) as usize).collect();
    let matrix = CscMatrix { nrow, ncol, p, i, x };
    if let Err(e) = matrix.validate() {
        return err(format!("{}: {e}", path.as_ref().display()));
    }
    let feature_lines = id.iter().zip(&name).zip(&kind).map(|((a, b), c)| format!("{a}\t{b}\t{c}")).collect();
    Counts::new(matrix, barcodes, feature_lines).or_else(|e| err(format!("{}: {e}", path.as_ref().display())))
}
