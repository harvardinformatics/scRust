//! `binary:logistic` (`RegLossObj<LogisticClassification>`, `src/objective/regression_obj.cu`,
//! `regression_loss.h`; `common::Sigmoid` and `common::Logit`, `src/common/math.h`) and its base score:
//! the labels' mean (`FitInterceptGlmLike`, `common::SampleMean`, `src/common/stats.cc`: per thread over
//! OpenMP's static split, then across threads), rounded to float, as a margin through `ProbToMargin`.

use crate::colmaker::GradPair;
use crate::threads::static_ranges;
use crate::RT_EPS;
use rcompat::libm::{expf, logf};

/// `common::Sigmoid(float)`.
pub fn sigmoid(x: f32) -> f32 {
    let k_eps = 1e-16f64 as f32;
    let x = (-x).min(88.7f32);
    let denom = expf(x) + 1.0f32 + k_eps;
    1.0f32 / denom
}

/// `LogisticRegression::ProbToMargin`: the base score bounded to `[kRtEps, 1 - kRtEps]`, then
/// `common::Logit`.
pub fn prob_to_margin(base_score: f32) -> f32 {
    let b = base_score.max(RT_EPS).min(1.0f32 - RT_EPS);
    -logf(1.0f32 / b - 1.0f32)
}

/// `common::SampleMean` of the labels (no weights): `label / n` summed in double per thread, then the
/// threads' sums from 0, rounded to float.
pub fn base_score(labels: &[f32], threads: usize) -> f32 {
    let n = labels.len() as f64;
    let mut tloc = Vec::new();
    for range in static_ranges(labels.len(), threads) {
        let mut m = 0.0f64;
        for i in range {
            m += labels[i] as f64 / n;
        }
        tloc.push(m);
    }
    let mut mean = 0.0f64;
    for m in tloc {
        mean += m;
    }
    mean as f32
}

/// `RegLossObj::GetGradient` without weights (`scale_pos_weight = 1`): from the margins, the gradient
/// `p - y` and the hessian `max(p (1 - p), 1e-16)`, in float.
pub fn gradient(margins: &[f32], labels: &[f32]) -> Vec<GradPair> {
    assert_eq!(margins.len(), labels.len());
    let eps = 1e-16f64 as f32;
    margins
        .iter()
        .zip(labels)
        .map(|(&m, &y)| {
            let p = sigmoid(m);
            let mut w = 1.0f32;
            if y == 1.0 {
                w *= 1.0f32; // scale_pos_weight
            }
            ((p - y) * w, (p * (1.0f32 - p)).max(eps) * w)
        })
        .collect()
}
