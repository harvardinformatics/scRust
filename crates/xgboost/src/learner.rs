//! The learner (`src/learner.cc`) and `gbtree` with the updaters `grow_colmaker,prune`, as the R package's
//! glue drives them: `XGBoosterUpdateOneIter` and `XGBoosterEvalOneIter`.
//!
//! xgboost's global engine (`common::GlobalRandom()`, a thread-local `std::mt19937`) is passed in: every
//! booster seeds it with `seed` when first configured (its first `UpdateOneIter`), and the boosters of
//! one thread (`xgb.cv`'s five, then `xgboost()`'s) share it in the order they draw.

use crate::colmaker::{self, GradPair};
use crate::dmatrix::{DMatrix, SortedColumns};
use crate::metric::logloss;
use crate::objective::{base_score, gradient, prob_to_margin, sigmoid};
use crate::param::Params;
use crate::predict::{add_trees, margins_dense};
use crate::prune::prune;
use crate::tree::RegTree;
use rcompat::cxx::{fixed17, Mt19937};

/// A booster's prediction cache for one DMatrix: the margins with the first `ntrees` trees.
#[derive(Debug, Clone, Default)]
pub struct Cache {
    pub margins: Vec<f32>,
    pub ntrees: usize,
}

/// What one `UpdateOneIter` computed (the harness's gradient observer records the same).
#[derive(Debug, Clone)]
pub struct IterRecord {
    pub margins: Vec<f32>,
    pub gpair: Vec<GradPair>,
}

/// A `binary:logistic` gbtree booster.
#[derive(Debug, Clone)]
pub struct Booster {
    pub params: Params,
    configured: bool,
    /// `base_score` (a probability), once estimated
    pub base_score: Option<f32>,
    /// the base margin, `ProbToMargin(base_score)`
    pub base_margin: f32,
    pub trees: Vec<RegTree>,
    /// ColMaker's column densities, from the first training DMatrix (`LazyGetColumnDensity`)
    densities: Option<Vec<f32>>,
    /// the training DMatrix's sorted columns, made once (`SortedCSCPage`)
    sorted: Option<SortedColumns>,
}

impl Booster {
    pub fn new(params: Params) -> Booster {
        Booster { params, configured: false, base_score: None, base_margin: 0.0, trees: Vec::new(), densities: None, sorted: None }
    }

    fn refresh(&self, d: &DMatrix, cache: &mut Cache) {
        if cache.margins.len() != d.nrow {
            cache.margins = vec![self.base_margin; d.nrow];
            cache.ntrees = 0;
        }
        if cache.ntrees < self.trees.len() {
            add_trees(d, &self.trees[cache.ntrees..], &mut cache.margins);
            cache.ntrees = self.trees.len();
        }
    }

    /// `XGBoosterUpdateOneIter(iter, dtrain)`: configure (seeding the engine) the first time, estimate the
    /// base score, compute the gradients from the cached margins, grow one tree and prune it.
    pub fn update_one_iter(&mut self, dtrain: &DMatrix, cache: &mut Cache, rng: &mut Mt19937) -> Result<IterRecord, String> {
        if !self.configured {
            *rng = Mt19937::new(self.params.seed);
            self.configured = true;
        }
        if dtrain.nrow == 0 {
            return Err("Check failed: info.num_row_ > 0".into());
        }
        if self.base_score.is_none() {
            let b = base_score(&dtrain.labels, self.params.threads);
            if !(0.0..=1.0).contains(&b) {
                return Err("base_score must be in (0,1) for the logistic loss.".into());
            }
            self.base_score = Some(b);
            self.base_margin = prob_to_margin(b);
        }
        self.refresh(dtrain, cache);
        for &y in &dtrain.labels {
            if !(0.0..=1.0).contains(&y) {
                return Err("label must be in [0,1] for logistic regression".into());
            }
        }
        let gpair = gradient(&cache.margins, &dtrain.labels);
        if self.sorted.is_none() {
            let s = dtrain.sorted_columns();
            self.densities = Some(dtrain.column_densities(&s));
            self.sorted = Some(s);
        }
        let mut tree = RegTree::new();
        colmaker::grow(&self.params, dtrain, self.sorted.as_ref().unwrap(), self.densities.as_ref().unwrap(), &gpair, rng, &mut tree);
        prune(&self.params, &mut tree);
        let rec = IterRecord { margins: cache.margins.clone(), gpair };
        self.trees.push(tree);
        Ok(rec)
    }

    /// `XGBoosterEvalOneIter(iter, sets, names)`: `[iter]` then `\t<name>-logloss:<value>` per set, each value
    /// in `fixed` with 17 decimals.
    pub fn eval_one_iter(&self, iter: usize, sets: &mut [(&str, &DMatrix, &mut Cache)]) -> String {
        let mut s = format!("[{iter}]");
        for (name, d, cache) in sets.iter_mut() {
            self.refresh(d, cache);
            let out: Vec<f32> = cache.margins.iter().map(|&m| sigmoid(m)).collect();
            let v = logloss(&out, &d.labels, self.params.threads);
            s.push_str(&format!("\t{name}-logloss:{}", fixed17(v)));
        }
        s
    }

    /// `predict(fit, x)` on a dense double matrix (`nrow x ncol`, column-major, NaN missing): the
    /// probabilities, float widened to double.
    pub fn predict_dense(&self, x: &[f64], nrow: usize, ncol: usize) -> Vec<f64> {
        margins_dense(x, nrow, ncol, self.base_margin, &self.trees).into_iter().map(|m| sigmoid(m) as f64).collect()
    }
}
