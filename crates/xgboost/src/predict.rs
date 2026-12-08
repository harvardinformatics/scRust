//! The CPU predictor (`src/predictor/cpu_predictor.cc`) for one output group: each row's margin starts
//! at the base margin and each tree's leaf value is added in float, tree by tree in order.

use crate::dmatrix::{DMatrix, Entry};
use crate::tree::RegTree;

/// The dense feature vector of a row (`RegTree::FVec`): NaN where missing.
pub fn fvec(row: &[Entry], ncol: usize, out: &mut Vec<f32>) {
    out.clear();
    out.resize(ncol, f32::NAN);
    for e in row {
        out[e.index as usize] = e.fvalue;
    }
}

/// Add the leaf values of `trees` to each row's margin.
pub fn add_trees(d: &DMatrix, trees: &[RegTree], margins: &mut [f32]) {
    let mut f = Vec::new();
    for (i, m) in margins.iter_mut().enumerate() {
        fvec(d.row(i), d.ncol, &mut f);
        for t in trees {
            *m += t.node(t.leaf_of(&f)).leaf_value();
        }
    }
}

/// The margins of a dense double matrix (`XGBoosterPredictFromDense`, missing NaN): `nrow x ncol`,
/// column-major, each value cast to float.
pub fn margins_dense(x: &[f64], nrow: usize, ncol: usize, base_margin: f32, trees: &[RegTree]) -> Vec<f32> {
    let mut f = vec![0.0f32; ncol];
    let mut out = vec![base_margin; nrow];
    for (i, m) in out.iter_mut().enumerate() {
        for (j, v) in f.iter_mut().enumerate() {
            *v = x[i + j * nrow] as f32;
        }
        for t in trees {
            *m += t.node(t.leaf_of(&f)).leaf_value();
        }
    }
    out
}
