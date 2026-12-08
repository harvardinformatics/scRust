//! The `logloss` metric (`EvalEWiseBase<EvalRowLogLoss>`, `src/metric/elementwise_metric.cu`): each
//! row's loss in float, summed in double over blocks of 2,048 rows (`ParallelFor1d<2048>`), each block's
//! sum added to its thread's (OpenMP's static split of the blocks), then the threads' sums from 0;
//! divided by the sum of the weights (1 per row).

use crate::threads::static_ranges;
use rcompat::libm::logf;

/// `LogLoss(y, py)`.
fn log_loss(y: f32, py: f32) -> f32 {
    let xlogy = |x: f32, y: f32| -> f32 {
        let eps = 1e-16f64 as f32;
        if x - 0.0f32 == 0.0f32 {
            0.0
        } else {
            x * logf(y.max(eps))
        }
    };
    let pneg = 1.0f32 - py;
    xlogy(-y, py) + xlogy(-(1.0f32 - y), pneg)
}

const BLOCK: usize = 2048;

/// `logloss` of the transformed predictions.
pub fn logloss(preds: &[f32], labels: &[f32], threads: usize) -> f64 {
    assert_eq!(preds.len(), labels.len());
    let n = labels.len();
    let n_blocks = n.div_ceil(BLOCK);
    let ranges = static_ranges(n_blocks, threads);
    let (mut score_tloc, mut weight_tloc) = (vec![0.0f64; ranges.len()], vec![0.0f64; ranges.len()]);
    for (t, blocks) in ranges.into_iter().enumerate() {
        for b in blocks {
            let (mut sum_score, mut sum_weight) = (0.0f64, 0.0f64);
            for i in b * BLOCK..((b + 1) * BLOCK).min(n) {
                let wt = 1.0f32;
                let mut residue = log_loss(labels[i], preds[i]);
                residue *= wt;
                sum_score += residue as f64;
                sum_weight += wt as f64;
            }
            score_tloc[t] += sum_score;
            weight_tloc[t] += sum_weight;
        }
    }
    let esum = score_tloc.iter().fold(0.0f64, |a, &b| a + b);
    let wsum = weight_tloc.iter().fold(0.0f64, |a, &b| a + b);
    if wsum == 0.0 {
        esum
    } else {
        esum / wsum
    }
}
