# The xgboost harness (milestone M18)

The oracle of scDblFinder's port for xgboost (docs/PLAN.md D3): xgboost 3.2.0.1 built from the R
package's own sources, with the production R env's compiler and flags, driven through its C API by
[`harness.cc`](harness.cc), which replays one of scDblFinder's training calls (`xgb.cv`, then
`xgboost()` and `predict()`) on R's own feature matrix, with the same C calls in the same order as
the R package's glue makes, and dumps every tree, the gradients and the predictions.

- [`build.sh`](build.sh) `<build dir>`: copies the package source, runs its `./configure`, makes
  its objects with `R CMD make` and the R env's `Makeconf` (the C++17 variables R CMD INSTALL
  passes), leaves out the R glue, replaces `xgboost_custom.cc` with
  [`harness_custom.cc`](harness_custom.cc) (the same definitions without R), inserts one read-only
  observer call into `Learner::UpdateOneIter` (the gradients and margins), and links `xgb_harness`.
  Every compile line is in `<build dir>/build.log`. Run it through
  [`../slurm/m18_xgb_harness.sbatch`](../slurm/m18_xgb_harness.sbatch) `build`.
- `xgb_harness --preds --columns --excluded --labels --folds --fold-sizes --boosters --niter
  --nrounds --out`: the inputs are the instrumented run's `stages/q6_*` files
  (`../R/instrumented_scdblfinder.R`); `harness.cc`'s header lists its outputs.

The installed R package was built by conda-forge with gcc 14.3.0; the R env's compiler, which
builds the harness, is gcc 16.2.0. The harness reproduces R's models and predictions exactly on
every training call checked (docs/validation/scdblfinder.md), so the difference does not reach
them.
