//! The path of xgboost 3.2.0.1 (the R package's bundled C++ library) that scDblFinder 1.24.10 reaches
//! (docs/PLAN.md D1 step 7, D3; milestone M22): a dense `DMatrix` with NaN as missing and its row slices;
//! `binary:logistic` with the base score estimated from the labels; the exact tree method
//! (`grow_colmaker`) and `prune`; the CPU predictor; the `logloss` metric and `EvalOneIter`'s strings; the
//! row subsampling on xgboost's thread-local `std::mt19937`. Ported statement by statement, with every
//! float and double operation in xgboost's order, so the trees, margins, gradients and evaluations are
//! xgboost's bit for bit; reductions over rows reproduce a given OpenMP thread count (`Params::threads`,
//! R's effective `nthread`) whatever the port's own threads (`jobs`). Those split only work whose result
//! does not depend on the split: the split search by feature, the rows of a prediction, the sorting of the
//! columns, and (in the caller) boosters that share the engine, once their draws are made (`threads`).
//!
//! Adapted from xgboost 3.2.0.1 (Apache-2.0; see NOTICE): `src/tree/updater_colmaker.cc`,
//! `src/tree/updater_prune.cc`, `src/tree/param.h`, `src/tree/split_evaluator.h`,
//! `include/xgboost/tree_model.h`, `src/tree/tree_model.cc`, `src/objective/regression_obj.cu`,
//! `src/objective/regression_loss.h`, `src/common/stats.cc`, `src/common/math.h`,
//! `src/metric/elementwise_metric.cu`, `src/predictor/cpu_predictor.cc`, `src/learner.cc`,
//! `src/data/simple_dmatrix.cc`, `src/data/data.cc`, `src/common/random.h`.

pub mod colmaker;
pub mod dmatrix;
pub mod learner;
pub mod metric;
pub mod objective;
pub mod param;
pub mod predict;
pub mod prune;
pub mod threads;
pub mod tree;

pub use dmatrix::DMatrix;
pub use learner::{Begun, Booster, Cache};
pub use param::Params;
pub use tree::RegTree;

/// `kRtEps` (`include/xgboost/base.h`).
pub const RT_EPS: f32 = 1e-6;
