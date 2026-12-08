//! The parameters scDblFinder sets (`.xgbtrain`; the instrumented runs' `q6_train<k>_boosters.tsv`) and
//! xgboost's defaults for the rest (`TrainParam`, `src/tree/param.h`; checked against the boosters'
//! saved configurations).

/// The parameters of one booster, as xgboost holds them (floats where xgboost's are floats).
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    /// `learning_rate` (`eta`): R passes 0.3, parsed as a float (0.300000012)
    pub learning_rate: f32,
    pub max_depth: i32,
    pub subsample: f32,
    pub min_child_weight: f32,
    pub reg_lambda: f32,
    pub reg_alpha: f32,
    pub max_delta_step: f32,
    /// `gamma`
    pub min_split_loss: f32,
    /// `seed`: the global engine is seeded with it when a booster is first configured
    pub seed: u32,
    /// the thread count whose reductions are reproduced (R's effective `nthread`)
    pub threads: usize,
}

impl Params {
    /// scDblFinder's: `max_depth = 4, learning_rate = 0.3, subsample = 0.75, tree_method = "exact"`
    /// (`binary:logistic`, `logloss`), the rest xgboost's defaults; `seed = 0`.
    pub fn scdblfinder(threads: usize) -> Params {
        Params {
            learning_rate: 0.3,
            max_depth: 4,
            subsample: 0.75,
            min_child_weight: 1.0,
            reg_lambda: 1.0,
            reg_alpha: 0.0,
            max_delta_step: 0.0,
            min_split_loss: 0.0,
            seed: 0,
            threads,
        }
    }
}
