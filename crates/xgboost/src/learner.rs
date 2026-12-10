//! The learner (`src/learner.cc`) and `gbtree` with the updaters `grow_colmaker,prune`, as the R package's
//! glue drives them: `XGBoosterUpdateOneIter` and `XGBoosterEvalOneIter`.
//!
//! xgboost's global engine (`common::GlobalRandom()`, a thread-local `std::mt19937`) is passed in: every
//! booster seeds it with `seed` when first configured (its first `UpdateOneIter`), and the boosters of
//! one thread (`xgb.cv`'s five, then `xgboost()`'s) share it in the order they draw.
//!
//! An update is split in two so that boosters sharing the engine can grow their trees at once:
//! [`Booster::begin_iter`] makes every draw a tree takes (they come before it grows, and their number
//! depends only on the rows), [`Booster::finish_iter`] grows and prunes it, drawing nothing. `jobs` is the
//! port's own threads, which change no result.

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

/// What [`Booster::begin_iter`] hands to [`Booster::finish_iter`]: the margins, the gradient pairs and the
/// subsample's positions of one iteration.
#[derive(Debug, Clone)]
pub struct Begun {
    margins: Vec<f32>,
    gpair: Vec<GradPair>,
    position: Vec<i32>,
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

    fn refresh(&self, d: &DMatrix, cache: &mut Cache, jobs: usize) {
        if cache.margins.len() != d.nrow {
            cache.margins = vec![self.base_margin; d.nrow];
            cache.ntrees = 0;
        }
        if cache.ntrees < self.trees.len() {
            add_trees(d, &self.trees[cache.ntrees..], &mut cache.margins, jobs);
            cache.ntrees = self.trees.len();
        }
    }

    /// `XGBoosterUpdateOneIter(iter, dtrain)`: configure (seeding the engine) the first time, estimate the
    /// base score, compute the gradients from the cached margins, grow one tree and prune it.
    pub fn update_one_iter(&mut self, dtrain: &DMatrix, cache: &mut Cache, rng: &mut Mt19937, jobs: usize) -> Result<IterRecord, String> {
        let b = self.begin_iter(dtrain, cache, rng, jobs)?;
        Ok(self.finish_iter(dtrain, b, jobs))
    }

    /// The first part of `UpdateOneIter`, every draw included: configure (seeding the engine) the first
    /// time, estimate the base score, compute the gradients from the cached margins, draw the subsample.
    /// The draws are made on this thread; `jobs` threads update the margins and compute the gradients.
    pub fn begin_iter(&mut self, dtrain: &DMatrix, cache: &mut Cache, rng: &mut Mt19937, jobs: usize) -> Result<Begun, String> {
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
        self.refresh(dtrain, cache, jobs);
        for &y in &dtrain.labels {
            if !(0.0..=1.0).contains(&y) {
                return Err("label must be in [0,1] for logistic regression".into());
            }
        }
        let gpair = gradient(&cache.margins, &dtrain.labels, jobs);
        let position = colmaker::sample(&self.params, &gpair, rng);
        Ok(Begun { margins: cache.margins.clone(), gpair, position })
    }

    /// The rest of `UpdateOneIter`, on up to `jobs` threads: grow one tree from what
    /// [`Booster::begin_iter`] computed on the same `dtrain`, and prune it.
    pub fn finish_iter(&mut self, dtrain: &DMatrix, b: Begun, jobs: usize) -> IterRecord {
        if self.sorted.is_none() {
            let s = dtrain.sorted_columns(jobs);
            self.densities = Some(dtrain.column_densities(&s));
            self.sorted = Some(s);
        }
        let mut tree = RegTree::new();
        let Begun { margins, gpair, position } = b;
        colmaker::grow_sampled(&self.params, dtrain, self.sorted.as_ref().unwrap(), self.densities.as_ref().unwrap(), &gpair, position, &mut tree, jobs);
        prune(&self.params, &mut tree);
        self.trees.push(tree);
        IterRecord { margins, gpair }
    }

    /// `XGBoosterEvalOneIter(iter, sets, names)`: `[iter]` then `\t<name>-logloss:<value>` per set, each value
    /// in `fixed` with 17 decimals.
    pub fn eval_one_iter(&self, iter: usize, sets: &mut [(&str, &DMatrix, &mut Cache)], jobs: usize) -> String {
        let mut s = format!("[{iter}]");
        for (name, d, cache) in sets.iter_mut() {
            self.refresh(d, cache, jobs);
            let out: Vec<f32> = cache.margins.iter().map(|&m| sigmoid(m)).collect();
            let v = logloss(&out, &d.labels, self.params.threads);
            s.push_str(&format!("\t{name}-logloss:{}", fixed17(v)));
        }
        s
    }

    /// `predict(fit, x)` on a dense double matrix (`nrow x ncol`, column-major, NaN missing): the
    /// probabilities, float widened to double; the rows on up to `jobs` threads.
    pub fn predict_dense(&self, x: &[f64], nrow: usize, ncol: usize, jobs: usize) -> Vec<f64> {
        margins_dense(x, nrow, ncol, self.base_margin, &self.trees, jobs).into_iter().map(|m| sigmoid(m) as f64).collect()
    }
}
