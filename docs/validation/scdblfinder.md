# scDblFinder (Step 3)

Validation of the scDblFinder port (docs/PLAN.md Part D), milestone by milestone. Recipes: [`validation/R/README.md`](../../validation/R/README.md) and [`validation/slurm/README.md`](../../validation/slurm/README.md); every file is listed in [`validation/manifest.toml`](../../validation/manifest.toml) (`milestone = "M18"`); the measurements are in [`validation/tolerances.toml`](../../validation/tolerances.toml) (`[scdblfinder.*]`).

## M18: reference data

M18 builds the R reference data that the port (M19–M26) is checked against (PLAN D4, D6). It ports nothing to Rust. The reference is **the RNA route**, the fixed workflow's call (the user's decision of 2026-12-01); the SCT route, the call from before the fix, is an interim check only. M18 was done in two parts: the RNA route's runs, the harness and the floor first (2026-12-04), then, after the workflow's production rerun ended (2026-12-05), the parts that read its outputs ([below](#the-saved-outputs-after-the-rerun)). One table per run and per comparison: [`scdblfinder_m18.tsv`](scdblfinder_m18.tsv); one row per check against the saved outputs: [`scdblfinder_m18_saved.tsv`](scdblfinder_m18_saved.tsv).

### Outcome

| D6 criterion (RNA route) | Result |
|---|---|
| Sources | **BiocParallel 1.44.0** added to `third_party/fetch_sources.sh` and `SHA256SUMS`; the installed package is that version. |
| Direct and instrumented runs on T and P, both profiles | **Yes**: the five tier-T and five tier-P objects, direct and instrumented, portable (Haswell) and production (SapphireRapids), at one CPU, plus direct runs at 8 CPUs, and on tier T the call on the workflow's own objects: 65 runs, all complete. |
| The RNA input is what the workflow hands scDblFinder | **Yes**, on all five tier-T objects, bitwise, and end to end ([below](#the-input)). |
| The harness reproduces R's trees and predictions on every training call | **Yes, 60 of 60** training calls (10 objects × 2 profiles × 3 rounds): every CV booster's and the final model's trees (dump and JSON, byte for byte), every fold's evaluation of every round, the configurations, and every prediction bitwise ([below](#the-xgboost-harness)). |
| The floor and the thread dependence | **Measured** ([below](#the-r-vs-r-floor)). Across kernels the calls and the thresholds are identical on all ten objects; at 1 and 8 CPUs every output is identical on all ten. |
| R's memory and time | **Measured** for every run ([below](#memory-and-time)). |
| The full panel's table | **Yes**: [`validation/scdblfinder_panel.tsv`](../../validation/scdblfinder_panel.tsv), the rerun's 150 jobs ([below](#the-full-panels-table)). |
| `export_scdblfinder.R` for T, P and the 150 | **Yes**: the rerun's 150 saved outputs, and tier T's test references after and before the fix ([below](#the-exports)). |
| The rerun's RNA counts equal the exports the runs read | **Yes, 160 of 160** inputs (the 150, and tier T's five twice), bitwise. |
| Every RNA-route direct run reproduces its saved singlets and logged numbers | **Yes, 35 of 35** runs (T and P, both profiles, 1 and 8 CPUs): the singlets and doublets, barcodes in order; on tier P also scDblFinder's messages in the job's log, line for line (tier T's test references have no log). |
| Every SCT-route direct run reproduces its saved singlets and logged numbers (D6) | **Yes, 10 of 10**, on **tier T only** and on the singlets only (the user's decision of 2026-12-06): tier P's outputs from before the fix were overwritten by the rerun, and the test references were saved without logs ([below](#the-sct-route-tier-t)). |
| Fixtures in the manifest | **Yes**: every run's files, the harness's replays and build, the comparisons, the exports. |

The instrumented runs change nothing: their outputs equal the direct runs' byte for byte in all 20 pairs (every object, both profiles), the final `.Random.seed` included. No Rust changed in either part, so `cargo test` was not rerun.

### What was run

**The call.** scDblFinder 1.24.10 with xgboost 3.2.0.1, in the production R env (R 4.5.3; BiocParallel 1.44.0, BiocSingular 1.26.1, BiocNeighbors 2.4.0, scater 1.38.1, scuttle 1.20.0, irlba 2.4.1, Matrix 1.7-6; OpenBLAS 0.3.34, one thread), exactly as the fixed `workflow/scripts/scdblfinder.R` calls it (read at the pipeline's current checkout, read-only): `library("Seurat")`, `library("scDblFinder")`, the option, `as.SingleCellExperiment(seurat, assay = "RNA")`, the workflow's passive watch on `.xgbtrain`, `set.seed(12345)` and `scDblFinder(sce, BPPARAM = SerialParam())`; then the same call after the same `set.seed(12345)` with `returnType = "table"`, for the whole table. One place: [`validation/R/lib/scdblfinder.R`](../../validation/R/lib/scdblfinder.R). The table call gives the same calls, scores and threshold as the workflow's call on every run (`summary.json`).

**Outputs** (plain files, doubles as `%.17g`): `cells.tsv` (each cell's `scDblFinder.class`, `.score`, `.weighted`, `.cxds_score`), `table.tsv` (every row, the artificial doublets included), `selected_features.tsv`, the messages and warnings, `summary.json` (a deterministic `result` with the threshold, the counts and each round's exclusions and training rows, and the run's timings, memory and fingerprint). The instrumented runs add `stages/` ([`lib/scdblfinder_hooks.R`](../../validation/R/lib/scdblfinder_hooks.R) lists every file): Q1 the ks and the selected rows; Q2 the parents, the pairs, the halved set, the Poisson values (their digests at level light); Q3 cxds's rows, `obs`, `S` and scores; Q4 the PCA input, irlba's centre and its `d`, `u`, `v`, and the 20 PCs; Q5 every neighbour and distance and the kNN table; Q6 every row's training features, and per training call the excluded rows, labels, folds, the boosters' parameters as set, every fold's evaluation, the CV boosters' and the final model's dumps, JSON and configurations; Q7 each thresholding's scores and result; Q8 the final table; and `.Random.seed` at every checkpoint of D2.

**Objects.** Tier P is PLAN D4's table. The inputs are scRust's own exports of the RNA counts, made by M2 and M7 (`data/doubletfinder/<object>/input/`); nothing was read from the pipeline's `results/`.

| object | tier | cells | features | selected | artificial | excluded per round | training rows | threshold | doublets |
|---|---|---|---|---|---|---|---|---|---|
| soupx_tenx_test | T | 300 | 2,000 | 1,352 | 1,496 | 11, 16, 22 | 1785, 1780, 1774 | 0.88739689722337023 | 19 |
| soupx_emptydrops_test | T | 267 | 2,000 | 1,352 | 1,497 | 8, 13, 17 | 1756, 1751, 1747 | 0.76399114297375137 | 18 |
| decontx_raw_tenx_test | T | 300 | 2,000 | 1,352 | 1,496 | 8, 16, 20 | 1788, 1780, 1776 | 0.9236951476261136 | 18 |
| decontx_raw_emptydrops_test | T | 267 | 2,000 | 1,352 | 1,497 | 7, 8, 11 | 1757, 1756, 1753 | 0.92665069494412267 | 10 |
| cellbender_fromraw_test | T | 278 | 2,000 | 1,352 | 1,497 | 12, 17, 16 | 1763, 1758, 1759 | 0.81762834683943131 | 19 |
| soupx_tenx_SRR18256555 | P | 3,108 | 32,285 | 1,352 | 2,485 | 330, 332, 331 | 5263, 5261, 5262 | 0.507809316195592 | 160 |
| soupx_tenx_10xmousebrain | P | 11,831 | 32,285 | 1,352 | 9,465 | 1680, 1642, 1642 | 19616, 19654, 19654 | 0.42718170323549648 | 1,079 |
| soupx_emptydrops_4500871lane | P | 26,598 | 32,285 | 1,352 | 21,279 | 3793, 4495, 4022 | 44084, 43382, 43855 | 0.17884301789236745 | 2,897 |
| soupx_emptydrops_sscovelli | P | 79,409 | 28,754 | 1,352 | 25,000 | 23334, 23733, 21550 | 81075, 80676, 82859 | 0.00010696331036034356 | 20,469 |
| cellbender_fromraw_ghirsutum2 | P | 59,323 | 99,452 | 1,352 | 25,000 | 14134, 14300, 14353 | 70189, 70023, 69970 | 0.00017307027171223962 | 15,421 |

Identical in both profiles and at 8 CPUs, except as the floor notes (scores in the last bits on two objects; no call or threshold changes). Every training call trained: the RNA route has no empty-training round on tier T (the SCT route does, D1 step 7). The size-dependent paths of D4 are all reached: 4500871lane's `e` has 47,877 columns (normalised); sscovelli's 104,409 and ghirsutum2's 84,323 (raw counts, the 25,000 cap, pairs drawn without replacement).

**The two largest objects.** On sscovelli and ghirsutum2 (and on eight more objects of the full panel, [below](#the-exports)) the fixed call removes about a quarter of the cells (20,469 of 79,409; 15,421 of 59,323): the threshold is about 1e-4 and the log says `Threshold found:0`. This is R's own result, logged with scDblFinder's warning about very large numbers of cells: its expected doublet rate grows with the cell count (0.008 per 1,000 cells, so 0.64 and 0.47 here), and the threshold's optimisation then accepts almost every score. The port reproduces it as it is. Whether the workflow should pass `samples`, `dbr` or a cap for such objects is a question for the workflow, not for scRust.

**Profiles (A5b).** *Portable*: `OPENBLAS_CORETYPE=Haswell`. *Production*: `OPENBLAS_CORETYPE=auto` before `env.sh`, which unsets it, so OpenBLAS detects the CPU; every production run reported `SapphireRapids`. All runs on `sapphire` nodes (Xeon Platinum 8480CL or 8480+). Each job checked the kernel with `scrust fingerprint` before running.

### The input

The reference input is built from the export directory: `mtx_read_10x()` gives back the RNA counts layer's dgCMatrix exactly (M2's export verified the round trip bitwise), wrapped as `SingleCellExperiment(list(counts = m))`. On this path scDblFinder reads only `counts(sce)`, its dimnames and the number of columns. Two checks on the five tier-T objects, in both profiles, through sbatch ([`scdblfinder_input_check.R`](../../validation/R/scdblfinder_input_check.R); mode `inputcheck` of [`m18_scdblfinder.sbatch`](../../validation/slurm/m18_scdblfinder.sbatch)), reading the workflow's test objects from `tests/reference_outputs/testdata/results/` in the pipeline repository (tracked by git, unchanged since 2026-11-06, outside what the production rerun writes):

1. **Bitwise.** `counts(as.SingleCellExperiment(seurat, assay = "RNA"))` against the export's matrix: same class (dgCMatrix), same cells and features in the same order, identical `i`, `p` and `x` (the stored entries, explicit zeros included: 2,686 on soupx_tenx_test, 809 on soupx_emptydrops_test), `identical()`; again after scDblFinder's own input step, `.checkSCE()`, on both. The workflow's SCE has the RNA counts as its main experiment and no alternative experiments.
2. **End to end.** The reference script run on the `.rds` itself, through the workflow's conversion (`rds_direct-*`), against the run on the export: every output byte-identical, the final `.Random.seed` included, 10 of 10.

The tier-P inputs are the same exports of the same layer (M2, M7), so 1 and 2 carry over. The rerun rewrote every input object on 2026-12-03; their RNA counts equal these exports bitwise, all 150 ([below](#the-exports)).

### The xgboost harness

[`validation/xgb_harness/`](../../validation/xgb_harness/README.md): xgboost 3.2.0.1 built from the R package's own sources by its own `./configure` and the R env's `Makeconf`, through `R CMD make` with the C++17 variables R CMD INSTALL passes (every compile line in `data/scdblfinder/xgb_harness/build/build.log`). The R glue is left out, `xgboost_custom.cc` is replaced by the same definitions without R, and one read-only observer call in `Learner::UpdateOneIter` dumps the gradients and margins. A C++ driver makes the same C calls as the R package's glue, in the same order, for R's call: `xgb.cv`'s dense DMatrix (column-major, missing NaN, the column names as feature names), its slices, the five boosters with R's parameters as R set them (the instrumented run records them), round by round `UpdateOneIter` and `EvalOneIter` per fold; `xgboost()`'s DMatrix, booster, parameters and the feature names copied to it; `predict()` on every row. [`compare_xgb_harness.R`](../../validation/R/compare_xgb_harness.R) compares each replay with R's dumps.

**Result: 60 of 60 training calls reproduced exactly** (`<run>/harness/compare.tsv`): every CV booster's trees (xgb.dump with stats, and the JSON model) byte for byte; every fold's train and test logloss of every round, as R parses the C++ strings; the configurations (as R records them, through `jsonlite`); the final model, byte for byte; and the predictions on every row bitwise against the score R handed to the next thresholding. The harness also writes every gradient and margin of every round (`gradients.bin`), for M22. The installed R package was built by conda-forge with gcc 14.3.0 and the harness with the R env's gcc 16.2.0; nothing of that reaches the models.

### The R-vs-R floor

Settled as measurements in `[scdblfinder.floor.kernel]` and `[scdblfinder.floor.threads]`. Per-object, per-file tables: `data/scdblfinder/compare/m18/<object>/` ([`m18_compare.sh`](../../validation/slurm/m18_compare.sh), [`m18_compare_runs.py`](../../validation/python/m18_compare_runs.py), [`m18_tree_floor.py`](../../validation/python/m18_tree_floor.py)).

**Kernels** (Haswell against SapphireRapids, same CPU type, one CPU, all ten objects):
- **Identical:** Q1 (the ks, the selected features), Q2 (the parents, the pairs, the halved set, every Poisson value), Q3 (cxds: the rows, `obs`, `S`, the scores), every `.Random.seed` checkpoint (so irlba's draw count), every training call's exclusions, labels, folds and number of rounds, the kNN neighbour lists, and **every threshold and call**.
- **Q4** (irlba, through BLAS): `d` within 1.8e-10 (max_rel 1.3e-14), the PCs within 4.1e-10 after aligning signs; 2 to 8 of the 20 PCs change sign per object.
- **Q5:** identical on nine objects. On ghirsutum2, 68 Annoy distances (floats) move by one float step (at most 9.6e-7), so `weighted` of 19 real cells (22 rows) moves by at most 7.7e-10.
- **Q6:** the trees are the same model up to the PCs' signs on nine objects: a split on a flipped PC has the negated threshold and its children swapped, and every node's gain, cover and leaf value is identical. On soupx_emptydrops_4500871lane the trees keep their structure, but 1 to 3 split thresholds per booster move (a split point between two PC values that moved in the last bits), so 289 of 2,870 trees differ in gains, covers or leaf values. Rounds 2 and 3's CV evaluations then differ (up to 4.9e-5 relative in the evaluation log) without changing the rounds chosen.
- **Q8:** 4500871lane's final scores move for 3,593 rows (3,183 real cells) by at most 1.2e-7; its threshold and calls do not change.

So, as in Steps 1 and 2, only the PCA depends on BLAS, and its last bits reach later stages only on the two objects named. End-to-end exactness needs the reference's kernel (Q8's criterion, D5).

**Threads** (D2): R's direct runs at 1 and 8 CPUs, production profile, all ten objects (tier T also portable): every output identical, byte for byte. The harness replaying the 1-CPU runs' training calls at 8 threads (`<run>/harness-c8/`): every tree and prediction identical to R's on all 60 calls. Only the CV evaluations, xgboost's per-thread sums of the logloss, differ in the last bits, as R parses them on 4500871lane alone (45 to 75 of 1,400 to 1,830 values per call, at most 8.1e-16 relative). So ColMaker's trees did not depend on the thread count on these objects, and R's 8-CPU runs chose the same rounds.

**CPU types:** not measured in M18. Every run, like all 150 production jobs, ran on Sapphire Rapids.

### Memory and time

The workflow's call alone (`summary.json`: wall time around `scDblFinder()`, and the process's peak RSS when it returned), production profile; the job's maximum RSS and wall time from `/usr/bin/time -v` (it includes R's start, loading Seurat and scDblFinder, reading the export, and the table call).

| object | call, 1 CPU (s) | call, 8 CPUs (s) | table call, 1 CPU (s) | RSS before the call (GiB) | peak RSS after the call (GiB) | job's max RSS (GiB) | job's wall (s) |
|---|---|---|---|---|---|---|---|
| soupx_tenx_test | 4.2 | 3.2 | 3.7 | 1.03 | 1.14 | 1.18 | 25 |
| soupx_emptydrops_test | 4.1 | 3.0 | 3.7 | 1.02 | 1.14 | 1.19 | 25 |
| decontx_raw_tenx_test | 4.5 | 3.0 | 3.7 | 1.03 | 1.13 | 1.18 | 29 |
| decontx_raw_emptydrops_test | 5.6 | 39.7 | 4.5 | 1.03 | 1.13 | 1.18 | 41 |
| cellbender_fromraw_test | 5.7 | 3.3 | 4.5 | 1.03 | 1.13 | 1.19 | 41 |
| soupx_tenx_SRR18256555 | 14.7 | 7.6 | 13.0 | 1.18 | 1.35 | 1.42 | 49 |
| soupx_tenx_10xmousebrain | 70.0 | 39.2 | 68.3 | 2.76 | 3.26 | 3.65 | 176 |
| soupx_emptydrops_4500871lane | 284.7 | 102.5 | 275.7 | 2.82 | 4.08 | 4.54 | 609 |
| soupx_emptydrops_sscovelli | 282.9 | 189.0 | 285.6 | 4.22 | 5.82 | 6.02 | 627 |
| cellbender_fromraw_ghirsutum2 | 230.3 | 156.8 | 229.4 | 4.59 | 5.29 | 5.35 | 515 |

scDblFinder itself needs at most about 1.6 GiB above what R holds before the call (the session with Seurat and scDblFinder loaded and the input counts), and at most 6.0 GiB in all, on the largest objects. The workflow's jobs peaked at 86 GiB (PLAN, Context), so nearly all of that peak is the Seurat processing around the tool: reading the object, the re-clustering of the singlets. The 8-CPU call is faster because xgboost uses the CPUs (R passes `detectCores()` to the final fit and nothing to `xgb.cv`). decontx_raw_emptydrops_test's 8-CPU call (39.7 s) is an outlier of that one job; its outputs are identical. The production jobs ran with one CPU (D2).

### The saved outputs (after the rerun)

The workflow's production rerun after its fix (main at `eafeafe`, PRs 15 and 17) ran from 2026-12-03 10:37 to 2026-12-05 10:51: runner 65866825, then, after four jobs ran out of memory, its gated relaunch, runner 66288738, whose `[verify]` step found all 1,681 required outputs. This part read its saved scDblFinder outputs, their inputs and their job logs (read-only, through sbatch), and the tier-T test references.

#### The full panel's table

[`validation/scdblfinder_panel.tsv`](../../validation/scdblfinder_panel.tsv) ([`scdblfinder_panel.sh`](../../validation/slurm/scdblfinder_panel.sh), from the two runs' Snakemake logs, sacct and scontrol): the 150 objects, the same as `doubletfinder_panel.tsv`'s and in the same order, with their pipeline paths, the job that wrote each saved output, its node, CPU type, wall time, peak RSS (step `.0`) and memory request. Every job ran on Sapphire Rapids, with one CPU. Two objects ran twice: soupx_emptydrops_sscovelli and cellbender_fromraw_ghirsutum2 ran out of memory at 48 GB in the first run (`failed_jobs`; the scDblFinder call had finished, the re-clustering of the singlets had not) and completed in the relaunch at 187.5 GB (peaks 47.2 and 73.7 GiB). One more came close: decontx_raw_emptydrops_sscovelli peaked at 45.4 GiB of its 48 GB.

#### The exports

[`export_scdblfinder.R`](../../validation/R/export_scdblfinder.R), through [`m18_export.sbatch`](../../validation/slurm/m18_export.sbatch), for each saved output (`data/scdblfinder/<object>/export/<kind>/`): the kept cells and their class, the doublets (the input's other cells, in input order), the singlets' RNA counts as 10x count data, and from the job's log scDblFinder's messages and the numbers in them; and the input `.rds`'s RNA counts against the export the reference runs read. Kinds: `rerun` (the 150), `testref` (tier T's test references, remade after the fix on 2026-12-03, before the rerun) and `prefix_sct` (tier T's test references saved before the fix, [below](#the-sct-route-tier-t)).

- **The inputs:** the RNA counts of all 150 rerun inputs, and of tier T's five, equal M2's and M7's exports bitwise (`identical()`, cells and features in order, explicit zeros included). So the reference runs' inputs are the rerun's.
- **The singlets:** in all 160 saved outputs every kept cell is an input cell, in input order, of class `singlet`, and the RNA counts equal the input's restricted to the kept cells, slot for slot (explicit zeros included).
- **The logs:** in all 150, the doublets the log reports equal the input's cells minus the saved ones, and the workflow's check reports that the classifier trained in all three training calls.
- **Removal rates:** from 2.1% to 27.5% of the cells (median 10.2%). Ten objects lose more than 20%, all with 28,000 to 79,000 cells (the sscovelli, amellifera, eberryi and ghirsutum2 objects, and decontx_raw_emptydrops_chickenamygdala); five of them log `Threshold found:0` (both sscovelli objects, cellbender_fromraw_ghirsutum2, decontx_raw_emptydrops_amellifera and decontx_raw_emptydrops_chickenamygdala). This is R's own behaviour on large captures, [above](#what-was-run).
- **Cost:** the exports peaked at 7.4 GiB and 6.8 minutes (soupx_emptydrops_amellifera).

#### The RNA route against the saved outputs

[`m18_saved_check.py`](../../validation/python/m18_saved_check.py): each direct run's singlets and doublets (barcodes, in order) against the saved output's, and on tier P scDblFinder's messages (`messages.tsv`) against those in the job's log, line for line: the artificial doublets, each round's exclusions, the threshold as logged (three decimals) and the doublets called. **35 of 35 equal**: tier T's five objects at 1 and 8 CPUs in both profiles, against the test references; tier P's five at 1 CPU in both profiles and at 8 CPUs in the production profile, against the rerun's outputs and logs. So the reference runs are the workflow's calls (A4's cross-check), in both profiles.

#### The SCT route (tier T)

The call from before the fix, `as.SingleCellExperiment(seurat)` (the SCT assay, SCTransform's corrected counts), then `set.seed(12345)` and `scDblFinder(sce, BPPARAM = SerialParam())`: `reference_scdblfinder.R --route sct` on the five tier-T test objects (mode `sct_direct` of `m18_scdblfinder.sbatch`), both profiles. The references are the test references the workflow saved before its fix, at commit `ea053fa` of the pipeline repository ("Accept empty-set scDblFinder rounds and refresh the test references"), taken from its git history ([`m18_prefix_sct.sh`](../../validation/slurm/m18_prefix_sct.sh): each blob's id checked, `data/scdblfinder/prefix_sct/blobs.tsv`). The test inputs at that commit are byte for byte the ones read here (their blob ids). **10 of 10 runs reproduce the saved singlets and doublets** (8, 3, 4, 5 and 0 doublets). Tier P's outputs from before the fix were overwritten by the rerun, and the test references come without logs, so the SCT route's check covers tier T's singlets only (the user's decision of 2026-12-06). As D4 planned, the RNA route's checks against the rerun replace it on tier P and the full panel.

### Notes for later milestones

- **NaN in `weighted` (M21, M22):** on cellbender_fromraw_test, 71 rows of the table (rows 25, 50, 75, ..., real cells and artificial doublets alike) have `weighted = NaN` in R, in every run. `.evaluateKNN` computes `dw <- sqrt(max(k) - seq_len(max(k))) * 1/knn$distance`, which recycles the length-`kmax` vector down the n × `kmax` distance matrix column by column (R's recycling, not one weight per neighbour rank). Here n = 1,775 = 71 × 25 = 71 × `kmax`, so the zero weight (`sqrt(0)`) falls on the same rows in every column, their row sums are 0 and `dw / rowSums(dw)` is 0/0. On every other object the weights are recycled too, so the port must copy this recycling, and xgboost's default directions for the NaN values.
- **Messages:** one of scDblFinder's warnings ends in `TRUE` (`warning(..., immediate=TRUE)`, where `immediate` is not `warning()`'s argument, so it is pasted into the message); `messages.tsv` keeps R's text as it is.
- **Fixtures for `cargo test`:** none committed yet; the tier-T stage dumps (about 18 MB per run at level full, most of it the models and the PCA input) are the candidates, cut down, when M19-M23 need them.

## M19: rcompat's additions (Q0)

M19 adds to `rcompat` the primitives the port needs beyond Steps 1 and 2 (PLAN D3, D5), each a statement-by-statement port of the code R's run executes, and checks them bit for bit against vectors from that code. No BLAS is involved, so the criterion is exact on any machine (`[scdblfinder.Q0]`). Tests: [`crates/rcompat/tests/q0_vectors.rs`](../../crates/rcompat/tests/q0_vectors.rs) and [`q0_pbinom.rs`](../../crates/rcompat/tests/q0_pbinom.rs); fixtures in `tests/fixtures/rcompat/` (4.1 MB), from [`validation/R/q0_vectors.R`](../../validation/R/q0_vectors.R) and [`validation/cxx/q0_std_vectors.sh`](../../validation/cxx/q0_std_vectors.sh).

### Outcome

| Primitive | Port | Vectors | Result |
|---|---|---|---|
| `rpois` | `poisson.rs`: R 4.5.3's `rpois.c` (Ahrens and Dieter 1982), with the `static` state R keeps between calls as a value (`RPois`) | 252 cases, 67,800 draws in file order with one state, as R's process made them: single means from 0 to 1e8 (both sides of 10, halves, values just under and over 10), and three sequences of 6,000 means like `createDoublets`'s (mostly 0, halves of small and large integers, runs of equal means); after each case the next three uniforms | **exact**, values and stream positions |
| `rexp` (`exp_rand`) | `exponential.rs`: `sexp.c` | 8,000 draws over 4 seeds, with the next uniforms | **exact** |
| `pbinom` | `binom.rs` and `toms708.rs`: `pbinom.c`, `pbeta.c` and TOMS 708's `bratio` with every routine on its path | 11,172 grid cases (sizes 0 to 1e6, probabilities 0 to 1, q around the mean and at the edges, both `lower.tail` and both `log.p`); 16,785 of cxds2's own calls (`lower.tail = FALSE, log.p = TRUE`), sampled from M18's ten instrumented runs ([`q0_cxds_args.py`](../../validation/python/q0_cxds_args.py)), 3,345 of them -0 | **exact**, signed zeros included |
| `std::mt19937` | `cxx.rs` | 12,000 outputs over 6 seeds (the default one included), and after `discard(1000000)` | **exact** |
| `std::generate_canonical<double, 53>` | `cxx.rs`: the definition before P0952 | 25,000 values over 5 seeds | **exact** |
| `std::bernoulli_distribution` | `cxx.rs` | 360,000 draws: p = 0.75 (xgboost's `subsample`), 0.5, 0, 1 and near 0 and 1, 3 seeds | **exact** |
| `fixed` output, precision 17 | `cxx.rs`: glibc's `%.*f` (exact decimal expansion, ties to even) | 6,115 doubles (log-loss-like values, any finite doubles, subnormals, exact ties at the 17th decimal, ±0, ±inf, NaN), and 189 at precisions 0 to 20 | **exact**, byte for byte |
| R's `as.numeric()` of those strings | `strtod.rs` (M3) | the 6,115 strings | **exact** |

`cargo test --workspace` passes in debug and release with no warnings.

### Notes

- **`rpois`'s state.** R's `rpois` keeps the last mean, its table of cumulative probabilities and the normal approximation's constants between calls, so a draw depends on the calls before it. The port keeps that state in one `RPois` value for a whole computation, from a fresh process's. M20 has to start it as the workflow's R process does at `createDoublets`, so whether anything in that process calls `rpois` before scDblFinder (Seurat, SCTransform, scuttle) is to be checked there.
- **`generate_canonical` and the compilers.** The installed xgboost (`libxgboost.so` and the R package's `xgboost.so`) was compiled by conda-forge's GCC 14.3, whose libstdc++ has `generate_canonical`'s definition before P0952. GCC 16, the R env's compiler, which built M18's harness, defines it anew by default (the old one is kept under `_GLIBCXX_USE_OLD_GENERATE_CANONICAL`). The port follows the old definition, and the vectors come from a build with that macro. For `mt19937` and `double` the two definitions gave the same 25,000 values, so M18's harness is not affected.
- **TOMS 708's coverage.** The vectors reach `bpser`, `bfrac`, `basym`, `bup` (the L140 path) and `bgrat`; cxds2's own calls go almost all through `bfrac` (16,150 of 16,785) and `basym` (561). `fpser` and `apser` (and through them `psi`) are ported but not reached: `pbinom` calls `bratio` with both shape parameters at least 1, so they cannot be.
- **Fixtures and recipes:** in `validation/manifest.toml` (`milestone = "M19"`). The C++ vectors are built with the R env's g++ 16.2.0 and libstdc++ on a login node, in seconds; the R vectors read no `.rds`.

## M20: the front half (Q1-Q4)

M20 ports scDblFinder's path from the counts to the PCA (PLAN D1 steps 0-5) into a new library crate, [`crates/scdblfinder`](../../crates/scdblfinder/src/lib.rs), and generalises `pca`'s irlba to the sparse, implicitly centred matrix scDblFinder hands it. Everything is checked against R's instrumented runs: chained from the input counts ([`q123_tier_t.rs`](../../crates/scdblfinder/tests/q123_tier_t.rs)), and Q4 also teacher-forced on R's own `e` ([`q4_tier_t.rs`](../../crates/scdblfinder/tests/q4_tier_t.rs)). Tier P runs on a compute node ([`m20_tier_p.sbatch`](../../validation/slurm/m20_tier_p.sbatch), once per kernel).

### Outcome

| Stage | Port | Result |
|---|---|---|
| Q1 | `.checkSCE`, `.defaultKnnKs`, `selFeatures` (`features.rs`) | **exact** on all 30 runs: the ks and the selected rows |
| Q2 | `getArtificialDoublets`, `createDoublets` (`doublets.rs`) | **exact** on all 30: library sizes, parents, pairs, the halved set, the values before `rpois` and every Poisson value (R's digests), `.Random.seed` after |
| Q3 | `e`, its sizes, `cxds2` (`cxds.rs`) | **exact** on all 30: `e` (digests), `lsizes`, `nfeatures`, `nAbove2`, `binThresh`, the rows used, `ps`, `obs`, `S`, the scores |
| Q4 | `.defaultProcessing`: scuttle's normalisation, BiocSingular's centre, irlba with implicit centring on the sparse matrix, the PCs (`processing.rs`, `pca/src/sparse.rs`) | **exact under each run's own kernel**, all 30 (15 under Haswell, 15 under SapphireRapids): `doNorm`, `e` as given to the PCA (digest), the centre, `d`, `u`, `v`, the iterations and products, the PCs, `.Random.seed` after; also teacher-forced on tier T, and at 3 threads |

The 30 runs:
- tier T's five objects, both routes, both profiles (20). The SCT route's runs are new: the user chose on 2026-12-07 to make its instrumented runs on tier T (`sct_instrumented-*`, [`instrumented_scdblfinder.R`](../../validation/R/instrumented_scdblfinder.R) `--route sct`). Their outputs equal the SCT direct runs' byte for byte in all 10 pairs, so the hooks are passive there too.
- tier P's five objects, RNA route, both profiles (10).

`cargo test --workspace` passes in debug and release with no warnings.

### What the stages reach

| Object (RNA route) | `e` | stored | `binThresh` | cxds2's branch | `doNorm` | irlba iterations / products |
|---|---|---|---|---|---|---|
| soupx_tenx_test | 1,352 x 1,796 | 21% | 1 | hvg | yes | 25 / 206 |
| soupx_tenx_SRR18256555 | 1,352 x 5,593 | 34% | 1 | hvg | yes | 14 / 140 |
| soupx_tenx_10xmousebrain | 1,352 x 21,296 | 79% | 2 | **density** (the 500 sparsest rows, a raised threshold) | yes | 10 / 116 |
| soupx_emptydrops_4500871lane | 1,352 x 47,877 | 38% | 1 | hvg | yes | 24 / 200 |
| soupx_emptydrops_sscovelli | 1,352 x 104,409 | 24% | 1 | hvg | **no** (raw counts) | 5 / 86 |
| cellbender_fromraw_ghirsutum2 | 1,352 x 84,323 | 35% | 1 | hvg | **no** | 7 / 98 |

On the SCT route the input has 782-821 rows (SCTransform's model genes), so `selFeatures` is not called and every row is used. sscovelli and ghirsutum2 draw their pairs without replacement, the path only they reach.

### What the port had to copy

- **Matrix's arithmetic drops zero results.** The sum of two cells' counts keeps only non-zero sums, so an explicit zero of a SoupX input, added to a missing entry, disappears (soupx_tenx_test: 483,602 entries stored, not the 498,912 of the union of the two patterns). The resampled columns keep only non-zero Poisson values. Explicit zeros of the input stay in `e` and count in cxds2's density test.
- **Subsetting re-sorts.** `sce[sel_features, ]` puts the rows in the selected order and re-sorts each column's entries by their new row.
- **Margin sums** (Matrix's `Csparse_colsum` and `Csparse_rowsum`): double, in stored order. `rowMeans` divides afterwards, so the selection's order is the row sums'.
- **Normalisation** (scuttle 1.20.0): size factors `colSums / mean`, centred again by their mean (R's `mean`), then `log1p(x / sf) / log(2)` on the stored values.
- **The centre** (BiocSingular's `compute_center` through tatami): each feature's stored values summed in order over the cells, divided by the number of cells.
- **The sparse products** (Matrix's `R_sparse_matmult`, CHOLMOD's `cholmod_sdmult`, no BLAS): `A %*% v` scatters column by column; `w %*% A` takes one dot product per column. irlba's centring follows each (`- t(center) %*% v`, an OpenBLAS `dgemv`; `- sum(w) * center`, R's long-double `sum`). Its other products stay the OpenBLAS calls of the dense port.
- **`rpois` from a fresh state** reproduces every run, so nothing in the reference processes calls `rpois` before scDblFinder (M19's open point).

### Notes

- **The SCT route's input.** The port's SCT route starts from the counts R hands scDblFinder (`stages/q0_input`). Those are SCTransform's corrected counts, which Step 2 already reproduces from the RNA counts (K10, M13; all 840 saved objects, M17). The chained check, from the RNA counts through the cluster crate's `correct()`, belongs to M23's command.
- **Fixtures.** The tests read `data/scdblfinder/` and skip without it, as Step 2's tier-T tests read `data/clustering/`. No new fixtures are committed: tier T's stage dumps (about 6 MB per object at level full) would add to a fixture directory that is already over the budget AGENTS.md sets (about 29 MB).
- **Records:** `[scdblfinder.Q1]` to `[scdblfinder.Q4]` in `validation/tolerances.toml`; the manifest's M20 section (the SCT-route runs and their comparisons, the tier-P test logs; [`m20_manifest.py`](../../validation/python/m20_manifest.py)); NOTICE.

## M21: the kNN features (Q5)

M21 ports `.evaluateKNN` into [`crates/scdblfinder/src/knn.rs`](../../crates/scdblfinder/src/knn.rs): BiocNeighbors' `findKNN` with `AnnoyParam()` on the PCs, and the features scDblFinder computes from the neighbours. The Annoy index and its search are the `neighbors` crate's port (M9), unchanged: Annoy's `get_nns_by_item` is its search by vector on the item's own stored floats.

### Outcome

| Check | Runs | Result |
|---|---|---|
| Q5 teacher-forced from R's own PCs (`q4_pca`): every neighbour, every distance (after the replacement of zeros), and `.evaluateKNN`'s table (`weighted`, `distanceToNearest`, `distanceToNearestDoublet`, `distanceToNearestReal`, `nearestClass`, every `ratio.k`) | all 30: tier T both routes, tier P RNA route, both profiles | **exact**, NaN where R gives NaN |
| Q5 chained on the port's own PCs (Q1-Q4 from the counts), at 3 threads | the 15 runs of each kernel, under that kernel (Haswell and SapphireRapids) | **exact** |

Q5 uses no BLAS, so each run is checked from its own PCs whatever the kernel in use: the runs of both profiles, whose PCs differ in their last bits (and on ghirsutum2 in 68 Annoy distances, M18's floor), are each reproduced. `cargo test --workspace` passes in debug and release with no warnings; tier P through [`m20_tier_p.sbatch`](../../validation/slurm/m20_tier_p.sbatch), once per kernel (logs in `data/scdblfinder/logs/m21/`).

### What the port copies

- **The search** (BiocNeighbors 2.4.0, knncolle_annoy in assorthead 1.4.0): Annoy 1.17.3, Euclidean, the PCs as floats, items added in row order, 50 trees, `Kiss64Random` with its default seed; each cell searched with `get_nns_by_item(i, kmax + 1, search_k)`, `search_k = (int)(50 * (kmax + 1) + 0.5)`; knncolle then removes the cell itself where it appears, else the last neighbour. The float distances become doubles.
- **Zero distances** (identical PCs) are replaced by the smallest non-zero first distance: 30 on soupx_tenx_test, 46 on ghirsutum2, none on sscovelli.
- **`weighted`:** `sqrt(kmax - seq_len(kmax)) * 1 / knn$distance` recycles the length-`kmax` vector down the n x `kmax` matrix column by column, so element (i, j) takes weight `(j n + i) mod kmax`, not its rank's. `rowSums` adds in long double, column by column, and rounds once (R's `do_colsum`). On cellbender_fromraw_test, n = 1,775 = 71 x 25, so the zero weight falls on the same 71 rows in every column: their row sums are 0 and `weighted` is 0/0, NaN, as in R.
- **Distances to the nearest doublet and real cell:** the first neighbour of that type, else 2 x the largest first distance (`md`).

### Notes

- No new R runs, fixtures or data files: the tests read M18's and M20's dumps.
- **Records:** `[scdblfinder.Q5]` in `validation/tolerances.toml`; NOTICE.


## M22: xgboost's training calls (Q6)

M22 ports the path of xgboost 3.2.0.1 that scDblFinder reaches into a crate of its own, [`crates/xgboost`](../../crates/xgboost/src/lib.rs), and `.xgbtrain` with the R side of xgboost's cross-validation into [`crates/scdblfinder/src/xgbtrain.rs`](../../crates/scdblfinder/src/xgbtrain.rs). Each is a statement-by-statement port, with every float and double operation in xgboost's order and type. M18's harness supplies the oracle for every call: each round's gradients and margins, every tree, and the evaluation strings.

### Outcome

| Check | Calls | Result |
|---|---|---|
| The folds from R's stream (`generate.cv.folds`, stratified), and `.Random.seed` after them | every trained call of T and P | **exact** |
| From R's folds, teacher-forced on R's feature matrix, exclusions and labels: every round's margins and gradient pairs; the evaluation strings, and R's parsed values; the evaluation log (means and sds); the rounds run, `best`, `nrounds`; every tree of every CV booster and of the final model (children, parents, split features, thresholds, default directions, weights, loss changes, hessians, as float bits) and the base score; the predictions, against the score R handed to the next thresholding | tier T both routes, tier P RNA route, both profiles: 90 calls | **exact** |
| A call with no training rows (SCT route, cellbender_fromraw_test, rounds 2 and 3) | 4 | stops before any draw, as R's call does |
| The same at 8 threads, against M18's 8-CPU replays | RNA route, T and P, both profiles: 60 calls | **exact** |
| `std::sort` and its heapsort, against the R env's libstdc++ | 288 cases | **exact** |

Q6 uses no BLAS, so the runs of both profiles are all checked whatever the kernel in use. `cargo test --workspace` passes in debug and release with no warnings: 338 tests, Q6 on tier T at 1 and 8 threads included. Tier P ran through [`m20_tier_p.sbatch`](../../validation/slurm/m20_tier_p.sbatch) once per kernel: 40 minutes and 4.2 GB at most, with Q6 taking 30 minutes of it. The logs are in `data/scdblfinder/logs/m22/`. The tests ran on the working tree before M22's commit, so the logs record the base commit, `950b507`.

**The decision point (D6) was not reached:** every part is exact, so neither FFI nor a tolerance is needed.

### What the port had to copy

- **The sorted columns.** xgboost sorts each feature column by value with libstdc++'s `std::sort`, which isn't stable, and the order it leaves tied rows in decides the order of ColMaker's sums. Ties are common (`ratio.k*`, `nAbove2`, `lsizes`, `nfeatures`). `rcompat::cxx::sort_by` ports the introsort (median of three, unguarded partition, heapsort past depth `2 floor(log2 n)`, final insertion sort with threshold 16). [`q6_std_sort.cc`](../../validation/cxx/q6_std_sort.cc) checks it against the R env's g++ (`tests/fixtures/rcompat/cxx_sort.tsv`, 18 kB).
- **The engine.** Each booster seeds xgboost's thread-local `std::mt19937` with 0 at its first update; the five CV boosters then share it fold by fold, and the final fit re-seeds it. Each tree draws one Bernoulli per training row (`generate_canonical`, two outputs per draw), then one output for its column sampler's seed (`MakeColumnSampler`, unused with colsample 1).
- **The floats.** The gradients come from `Sigmoid` in float with glibc's `expf`. The hessians are floored at `1e-16f`. The base score is the labels' mean, summed per thread in double, rounded to float, and turned into a margin with `logf`. Node statistics are double sums of float pairs. The gains round `G^2` and `H + lambda` to float before a float division. The leaf weights are computed in double, then rounded to float and multiplied by `eta` (0.300000012) in float. The margins add each tree's leaf in float. The logloss sums per row in float and in double over blocks of 2,048 rows. `rcompat::libm` gains `expf` and `logf`, which call glibc as R's xgboost does.
- **The split search.** The search runs backward on every column. It also runs forward, with the default direction learned, on columns with missing values: the NaN `weighted` rows of cellbender_fromraw_test. The threshold is the midpoint of the two values, or the last value plus `|v| + 1e-6` past the end. Rows move to the children by the sorted columns, then by default direction. New leaves are marked as still expandable. At the last depth, the leaf weights come from the children's own row sums.
- **The thread count.** The node statistics, the base score and the logloss are summed per thread over OpenMP's static split, then across threads. `Params::threads` reproduces that on one thread of the port's own. The split search doesn't depend on it: `SplitEntry::Update` prefers the larger gain, then the lower feature. That is why M18's 8-CPU runs had the same trees and only their evaluations' last bits differed; the port reproduces those too.
- **The R side.** `xgb.createFolds` returns positions in the shuffled labels, and xgboost uses them as rows without mapping them back; the port copies this. The evaluations are R's `as.numeric` of the C++ `fixed` strings, combined with `sd` and `rowMeans` (long double, divided before rounding). Early stopping is strict, after 2 rounds without a lower test mean. nrounds is `min(which(mean <= mean[best] + 0.25 sd[best]))`.

### Notes

- No new R runs or data files: the tests read M18's instrumented runs and harness replays. One small fixture was added (`cxx_sort.tsv`).
- `Booster` keeps a prediction cache per DMatrix, as xgboost does. The final predictions come from the dense matrix, as `XGBoosterPredictFromDense` computes them.
- **Records:** `[scdblfinder.Q6]` in `validation/tolerances.toml`; NOTICE (xgboost, Apache-2.0; libstdc++'s `std::sort`; R's `rowMeans`); the manifest's M22 section (`validation/python/m22_manifest.py`).

## M23: the command and the library entry point

M23 adds the last two stages, the rounds (Q7) and the threshold and calls (Q8), and joins every stage into one library function, [`scdblfinder::run::run`](../../crates/scdblfinder/src/run.rs). It goes from the counts in memory to every output in memory, with no file I/O: the table, the per-cell columns, the selected features, the messages, each round's exclusions and training calls, the threshold, the final `.Random.seed`, and the singlets as `scio::Counts`. The command [`scrust scdblfinder`](../../crates/scrust/src/cmd_scdblfinder.rs) reads the counts, calls it, and writes its result:
- `cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv`, in the layout of R's reference script, so runs compare byte for byte;
- `summary.json`, with its manifest;
- `singlets/`.

[`scrust validate scdblfinder`](../../crates/scrust/src/validate_scdblfinder.rs) compares a run with an R direct run, gated on the OpenBLAS kernel, and with the saved outputs. There are two routes:
- **RNA route:** the counts as given; the fixed workflow's call.
- **SCT route** (`--input-assay sct`): SCTransform's corrected counts, made in the same process from the RNA counts, with the workflow's SCTransform parameters (`correct()`, as `scrust cluster` makes them). This is the call from before the workflow's fix. The corrected counts are never written as count data, and `singlets/` holds the RNA counts on both routes.

### Outcome

| Check | Runs | Result |
|---|---|---|
| Q7 and Q8 teacher-forced: from R's feature matrix and `.Random.seed` at the first training call, the starting score; each round's call for every row, its excluded rows in R's order, its training rows, whether it trained and its rounds, and the score after it; the final threshold; the table's `include.in.training`, `score` and `class`; `.Random.seed` after the last call | tier T: both routes, both profiles (20); tier P: RNA route, both profiles (10) | **exact** |
| End to end, from the counts, under the reference's kernel: `cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv` byte for byte; `summary.json`'s result field by field (the sizes, the artificial doublets, each round's exclusions and training rows, the threshold, the calls, the class levels, the table's columns, the digest of the final `.Random.seed`) | tier T: the RNA route against the 1- and 8-CPU direct runs, the SCT route against its direct runs, both profiles (30); tier P: the RNA route against the 1-CPU direct runs of both profiles and the production profile's 8-CPU runs (15) | **identical** |
| The saved outputs: the doublet set, the singlets in order, `singlets/` against the saved object's RNA counts (every stored entry and explicit zero, the feature lines); on tier P also scDblFinder's messages in the job's log, line for line | tier T: the RNA route against the test references remade after the fix, the SCT route against those saved before it, both profiles (20); tier P: the rerun's outputs, both profiles (10) | **identical** |
| `--threads` 1 against 8: every table and `singlets/` file | tier T both routes, tier P, both profiles (30 pairs) | **byte-identical** |
| In memory: the library's result, written by the library's writers, against the command's files | both routes (`crates/scrust/tests/m23.rs`) | **byte-identical** |
| From the committed fixtures (R's portable direct runs and the test references of the five tier-T objects), in `cargo test` and CI | 5 | **identical** |

The runs went through [`m23_tiers.sbatch`](../../validation/slurm/m23_tiers.sbatch), once per profile. Both jobs pass; the logs are in `data/scdblfinder/logs/m23/`, and each run's `summary.json` is in the manifest. `cargo test --workspace` passes in debug and release with no warnings: 344 tests, plus 3 ignored that run on compute nodes. The loaders' tests pass with the new roles (`m14_tests.sbatch`).

Time and peak memory on tier P, the RNA route, the portable profile, on Sapphire Rapids:

| Object | Cells | R, 1 CPU | scrust, 1 thread | scrust, 8 threads | Doublets | Threshold |
|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 3,108 | 47 s, 1.43 GiB | 11 s, 0.16 GiB | 10 s, 0.19 GiB | 160 | 0.508 |
| soupx_tenx_10xmousebrain | 11,831 | 177 s, 3.68 GiB | 73 s, 1.41 GiB | 54 s, 1.67 GiB | 1,079 | 0.427 |
| soupx_emptydrops_4500871lane | 26,598 | 590 s, 4.54 GiB | 264 s, 1.55 GiB | 229 s, 1.84 GiB | 2,897 | 0.179 |
| soupx_emptydrops_sscovelli | 79,409 | 647 s, 6.01 GiB | 208 s, 2.25 GiB | 122 s, 2.44 GiB | 20,469 | 0 |
| cellbender_fromraw_ghirsutum2 | 59,323 | 541 s, 5.35 GiB | 213 s, 2.44 GiB | 146 s, 2.89 GiB | 15,421 | 0 |

R's times are M18's direct runs (`/usr/bin/time`, the whole script). The benchmark proper, with the workflow's jobs, comes with M26 (`docs/benchmarks.md`).

### What the port had to copy

- **An empty exclusion set trains on no rows.** `preds[-integer(0), ]` selects no row, so the training call fails, and `tryCatch` keeps the previous score. This happens on the SCT route of cellbender_fromraw_test, in rounds 2 and 3.
- **The renaming of the call's levels.** `doubletThresholding(returnType = "call")` makes `as.factor(score > th)`, then sets `levels(ret) <- c("singlet", "doublet")`. When every row falls on one side, that single level becomes "singlet".
- **The doublet rates.** `.gdbr` computes `sum(dbr * sl) / sum(sl)` rather than `dbr`. `.estimateHeterotypicDbRate` always uses the default rate per 1,000 cells, 0.008. The false-positive term of `.optimThreshold`'s cost is always added, since `which(include.in.training)` is never `NULL`.
- **The capped exclusions.** When too many cells are excluded, R ranks them with `order()` (the stable radix sort, on two keys) and keeps the first rows.
- **The class levels.** `relevel(as.factor(class), "singlet")` keeps only the levels present, so a run with no doublet has the single level "singlet". The same call stops when no cell is a singlet; the port stops too.
- **The messages.** These are R's texts with R's number formatting (`round(th, 3)`, `round(100 * dbr, 1)`, 15 significant digits). This includes the large-input warning, into which `warning(..., immediate=TRUE)` pastes "TRUE".
- **The training matrix.** `as(as.matrix(d[, prds]), "CsparseMatrix")`, given back by `as.matrix`, turns every zero into `+0`.

### Notes

- No new R runs. M23 reads M18's direct runs, instrumented runs and exports.
- New committed fixtures: [`tests/fixtures/scdblfinder/`](../../tests/fixtures/scdblfinder), 0.95 MB in all: R's portable direct runs and the saved test references of the five tier-T objects, whose inputs were already committed. With them, CI checks the whole tool under Haswell.
- The neighbour lists (`n x kmax`) are dropped once the kNN features are computed, since no output holds them.
- The memory peak is set by the copies of `e` (the selected rows, the doublets, `e`, its normalised values, its transpose); it is lower than R's on every object. Reducing it further belongs with the benchmark (M26).
- `--recluster` came with M24 (below); M23's command refused it. `--params` takes scDblFinder's other arguments by R's names, with R's defaults.
- **Records:**
  - `[scdblfinder.Q7]`, `[scdblfinder.Q8]`, `[scdblfinder.saved.m23]`, `[scdblfinder.M23_in_memory]` and `[scdblfinder.M23_threads]` in `validation/tolerances.toml`;
  - NOTICE (scDblFinder's `.scDblscore`, `doubletThresholding` and the entry point's order);
  - the manifest's M23 section (`validation/python/m23_manifest.py`);
  - four new roles, `doublet_calls` for scDblFinder's `cells.tsv`, `doublet_table`, `doublet_selected_features` and `messages`, in `docs/output_manifest.md` and the loaders' lists. These are new values, not a schema change.

## M24: re-clustering the singlets (`--recluster`)

The workflow's `scdblfinder.R` re-clusters the singlets before saving them, with the same calls as `doubletfinder.R`: `subset()`, then `SCTransform(seed.use)`, `require_min_cells_for_pca(context = "scdblfinder")`, `RunPCA`, `RunUMAP` (left out, C1), `FindNeighbors(dims = 1:30)`, `FindClusters` and `add_silhouette_to_metadata`. `scrust scdblfinder --recluster` does the same in process. The singlets go from the call's result to the clustering chain in memory. The rest of the result is freed first. `singlets_clusters/` gets what `scrust cluster --counts <out>/singlets` writes, as a nested output.

M15's code for `scrust doubletfinder --recluster` moved into a module both commands share, [`crates/scrust/src/recluster.rs`](../../crates/scrust/src/recluster.rs). Only the PCA guard's context differs. The options are M15's: `--recluster-preset`, `--recluster-params`, `--recluster-export` and `--recluster-metadata`. `scrust doubletfinder`'s outputs are unchanged, as M15's and M15b's tests check.

### Outcome

The checks are K12's ([clustering.md](clustering.md), M15), run through [`m24_recluster.sbatch`](../../validation/slurm/m24_recluster.sbatch) on tier T (both routes) and tier P (RNA route), in both profiles: 30 runs.

| Check | Runs | Result |
|---|---|---|
| (a) The in-process route against the two-command route (`scrust scdblfinder`, then `scrust cluster --counts <out>/singlets --preset workflow`), with and without the export: every file, and the summaries apart from their timings and command line; every manifest checks | 30 | **identical** |
| (c) Without `--recluster`, the command's files against M23's run of the same object, route and profile, and the summary's result | 30 | **identical** |
| (a) and (c) together | 2,430 files | **identical** |
| (b) Against the saved objects' re-clustering: the labels and levels, silhouette widths, purities, the RNA and SCT columns (1,286,742 values per profile); on tier P also the numbers FindClusters logged in the rerun's jobs. The RNA route is compared with the test references remade after the fix and the rerun's outputs; the SCT route with the test references saved before the fix | 15 per profile | **identical in the production profile**. In the portable profile, within the kernel floor: labels, levels and the RNA and SCT columns identical; silhouette widths differ in their last bits (at most 6.95e-14; floor 3.3e-13); 2 purities differ on decontx_raw_emptydrops_test (RNA route; at most 0.0094; floor 19 cells and 0.019), the median pair the certificate flags |
| In memory, in `cargo test` and CI: the in-process route against the two commands, both routes, with and without the export; the PCA guard's message with scdblfinder's context; the options refused without `--recluster` | tier T (`crates/scrust/tests/m24.rs`) | **identical** |

`cargo test --workspace` passes in debug and release with no warnings: 347 tests, plus 3 ignored that run on compute nodes.

Tier P, the production profile, 8 threads, on Sapphire Rapids. The two-command route is shown for comparison:

| Object | Singlets | Clusters | `--recluster` | `scrust scdblfinder` | `scrust cluster --counts singlets/` |
|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 2,948 | 15 | 12 s, 0.22 GiB | 10 s, 0.19 GiB | 3 s, 0.17 GiB |
| soupx_tenx_10xmousebrain | 10,752 | 23 | 63 s, 1.67 GiB | 54 s, 1.67 GiB | 14 s, 1.24 GiB |
| soupx_emptydrops_4500871lane | 23,701 | 32 | 246 s, 1.83 GiB | 228 s, 1.83 GiB | 23 s, 1.21 GiB |
| soupx_emptydrops_sscovelli | 58,940 | 26 | 168 s, 2.45 GiB | 122 s, 2.44 GiB | 50 s, 2.14 GiB |
| cellbender_fromraw_ghirsutum2 | 43,902 | 11 | 185 s, 2.90 GiB | 145 s, 2.89 GiB | 46 s, 1.84 GiB |

The peak is the larger of the two steps', not their sum. On the four larger objects it is scDblFinder's, within 0.01 GiB. On SRR18256555 and tier T, it is up to 0.04 GiB above the larger step's.

### Notes

- **No new R reference runs.** [`m24_export.sbatch`](../../validation/slurm/m24_export.sbatch) exported the re-clustering of 10 saved objects (`export_clustering.R` at level `labels`, reading the `.rds` files): the five tier-T test references remade after the fix, and the rerun's five tier-P outputs. Each export checks the saved object's RNA counts against M18's export of its singlets, slot for slot. The test references saved before the fix needed no export: M8's exports of them hold exactly the singlets the SCT route reproduces. M17's panel rows for the scDblFinder outputs date from before the rerun, so the rerun's logged numbers were read again from its job logs ([`m24_panel.py`](../../validation/python/m24_panel.py), into `validation/scdblfinder_recluster_panel.tsv`).
- **The full panel's re-clustering check** (the rerun's 150 outputs) belongs to M25. It needs the other 145 exports.
- **Records:**
  - `[scdblfinder.M24_recluster]` and `[scdblfinder.M24_in_memory]` in `validation/tolerances.toml`;
  - the manifest's M24 section (`validation/python/m24_manifest.py`);
  - the summary, `data/scdblfinder/m24/summary.tsv` (`validation/python/m24_summary.py`).
- **The output manifest:** no new role. `singlets_clusters/summary.json` is `nested_output`, as in `scrust doubletfinder`.

## M25: the full panel

M25 runs `scrust scdblfinder --recluster` on each of the 150 outputs of the workflow's rerun after its fix (RNA route), from each input's export (M2, M7). It uses the production profile on the CPU type every rerun job ran on (Sapphire Rapids, OpenBLAS's own kernel): [`m25_panel.sbatch`](../../validation/slurm/m25_panel.sbatch), one array task per object, 8 threads. Each object runs in process (`inprocess/`) and as the two commands (`two/`: `scrust scdblfinder`, then `scrust cluster --counts run/singlets`). R is not re-run.

### Outcome

| Check | Objects | Result |
|---|---|---|
| The saved outputs (`scrust validate scdblfinder --saved`, M18's exports): the doublet set, the singlets in order, `singlets/` against the saved object's RNA counts (every stored entry, explicit zeros included, and the feature lines), scDblFinder's messages in the job's log, line for line | 150 | **identical** (3,098,491,943 values) |
| The saved re-clustering ([`m24_export.sbatch`](../../validation/slurm/m24_export.sbatch)'s 150 exports): labels and levels, silhouette widths, purities, the RNA columns, and the numbers FindClusters logged in the job | 150 | **identical** (15,337,090 values) |
| (a) The in-process route against the two commands: scDblFinder's files and `singlets_clusters/`, byte for byte, the summaries' timings and command line aside | 150 | **identical** (3,750 files) |
| Every manifest: the in-process run's, with its nested output, and the second command's output | 150 | **pass** |

The per-object table is [`scdblfinder_m25.tsv`](scdblfinder_m25.tsv) ([`m25_summary.py`](../../validation/python/m25_summary.py)). In all, the 150 outputs have 2,571,090 cells, of which 380,270 are called doublets. Six objects' re-clusterings group singletons, as their jobs logged. `cargo test --workspace` passes in debug and release with no warnings (347 tests, plus 3 ignored that run on compute nodes).

Time and peak memory against the workflow's jobs (the whole `scdblfinder.R` job, from `sacct`: R's start-up, `readRDS`, scDblFinder, the re-clustering with `RunUMAP`, and `saveRDS`; scrust's run reads the 10x counts and writes its files):

| Arm | Objects | Workflow / scrust, time (median, range) | scrust / workflow, peak (median, max) | scrust, total | Workflow, total |
|---|---|---|---|---|---|
| cellbender_fromraw | 30 | 4.2× (2.4–9.9×) | 0.09 (0.23) | 0.74 h | 2.64 h |
| decontx_raw_emptydrops | 30 | 4.4× (2.0–15.1×) | 0.09 (0.20) | 0.93 h | 3.10 h |
| decontx_raw_tenx | 30 | 3.8× (1.7–10.9×) | 0.09 (0.30) | 0.76 h | 2.41 h |
| soupx_emptydrops | 30 | 3.8× (2.0–17.7×) | 0.10 (0.20) | 0.93 h | 3.15 h |
| soupx_tenx | 30 | 4.0× (2.1–13.9×) | 0.11 (0.22) | 0.73 h | 2.52 h |
| all | 150 | 4.1× (1.7–17.7×) | 0.10 (0.30) | 4.08 h | 13.82 h |

The five largest objects:

| Object | Cells | scrust | Workflow job |
|---|---|---|---|
| soupx_emptydrops_sscovelli | 79,409 | 196 s, 2.44 GiB | 906 s, 47.18 GiB |
| decontx_raw_emptydrops_sscovelli | 78,687 | 189 s, 2.32 GiB | 838 s, 45.36 GiB |
| soupx_emptydrops_amellifera | 72,702 | 158 s, 4.83 GiB | 816 s, 24.67 GiB |
| decontx_raw_emptydrops_amellifera | 72,676 | 191 s, 4.44 GiB | 847 s, 22.36 GiB |
| cellbender_fromraw_eberryi | 60,329 | 269 s, 2.26 GiB | 746 s, 29.68 GiB |

scrust ran at 8 threads; the workflow's jobs ran scDblFinder serially (`SerialParam`, xgboost's one thread). R's direct runs of the call alone are M18's and M23's. The benchmark proper, with both at matched settings, is M26's (`docs/benchmarks.md`).

### Notes

- **No new R reference runs.** The 145 exports of the saved re-clusterings that M24 had not made were made by `m24_export.sbatch`'s new array mode, which skips existing exports. FindClusters' logged numbers for all 150 objects were read from the rerun's job logs (`m24_panel.py`, now over every row of the panel table; the five tier-P rows are unchanged).
- **The manifests check, made twice.** The first array (job 610830) also validated `two/run` as one output. Its manifest is `scrust scdblfinder`'s, made before `scrust cluster` wrote `singlets_clusters/` there, so that check failed on every object by construction, while every other check held. The wrapper now validates the second command's output, `two/run/singlets_clusters`, on its own. [`m25_manifests.sbatch`](../../validation/slurm/m25_manifests.sbatch) made that check again on the 150 finished runs (job 616113): all pass.
- (a) ran without the export, as M15's panel did. M24 checked it with the export on tiers T and P.
- **Records:**
  - `[scdblfinder.M25_panel]` in `validation/tolerances.toml`;
  - the manifest's M25 section (`validation/python/m25_manifest.py`);
  - [`scdblfinder_m25.tsv`](scdblfinder_m25.tsv).

## M26: the benchmark and the guide

M26 is A7's steps 6 and 7 for scDblFinder: its rows in the benchmark, its page in the user guide, and what the loaders read. With it, Step 3 is complete.

### The benchmark

[docs/benchmarks.md](../benchmarks.md#scdblfinder-m26) has the tables, made by the harness in [`validation/benchmark/`](../../validation/benchmark/README.md) with its method unchanged:
- five tier-P objects, three repeats each, inputs evicted from the page cache, the production profile, 8480CL nodes;
- R runs `scdblfinder.R` as the workflow's rerun after its fix ran it (pipeline `eafeafe`; marker-annotated copies in `validation/benchmark/workflow_scdblfinder/`, checked byte for byte against the sources), on 1 CPU;
- Rust runs `scrust-a92100a` at 1 and 32 threads: `scrust scdblfinder`, `scrust cluster --export` on its `singlets/`, and the whole rule in one process (`--recluster --recluster-export`).

| Check | Runs | Result |
|---|---|---|
| R: the clusters against the rerun's job log; scDblFinder's messages in that log, in order (so the doublets called); the `.rds` size against the rerun's | 15 | **same**; `.rds` within 3 bytes |
| Rust: exit code; `cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv` against R's production direct runs (M18); the one-process route's `singlets_clusters/` against the two commands' files | 90 runs, 60 comparisons | **identical** |

At one thread, scDblFinder alone takes 1.3–4.9× less CPU time than R and 3.6–9.7× less memory. The whole rule in one process takes 1.7–4.2× less CPU time and 7.4–31× less memory (R peaks at 2.9–75 GiB, Rust at 0.17–2.9 GiB), and finishes 2.4–9.0× sooner at 32 threads.

**Where scrust's time goes.** The CPU gain is smaller than DoubletFinder's because of xgboost's training, which takes 39–79% of `scrust scdblfinder`'s CPU time at one thread (210 of 265 s on soupx_emptydrops_4500871lane). The training runs on one thread at any `--threads`: xgboost sums its node statistics per thread, and `--xgb-threads` (1, as production ran) fixes those sums so that the trees are R's. The rest of the run uses the threads (on soupx_emptydrops_sscovelli the kNN features take 85.6 s at one thread and 10.1 s at 32), so at 32 threads `scrust scdblfinder` alone finishes only 1.5–6.5× sooner than R. A training that splits its work across threads without changing any sum would lift this. It is not part of Step 3.

### The guide

- **New page:** [`docs/guide/scdblfinder.md`](../guide/scdblfinder.md): the inputs and every option, every output file with its role, format and columns, `summary.json`, the SCT route, the re-clustering, and how to read each file with standard readers and with the loaders.
- **Updated pages:** [`chaining.md`](../guide/chaining.md) (which outputs feed which tools, the whole rule in one process with its schematic, the route for `scdblfinder.R`), the guide's index and its two schematics, and [`validate.md`](../guide/validate.md) (`scrust validate scdblfinder`).
- **The checks,** as M14b set them up:
  - [`m14b_runs.sbatch`](../../validation/slurm/m14b_runs.sbatch) ran every command line the guide shows, 49 in all, in both profiles (label `m26-a92100a`), with the in-process re-clustering against the two commands: 31 of 31 files identical in both;
  - [`m14b_examples.sbatch`](../../validation/slurm/m14b_examples.sbatch) ran its R, Python and shell examples as written;
  - [`render_mermaid.sh`](../../validation/docs/render_mermaid.sh) rendered its diagrams;
  - [`check_docs.py`](../../validation/python/check_docs.py) passes all 1,244 checks, none failing ([`scdblfinder_m26_guide.tsv`](scdblfinder_m26_guide.tsv)).
- **The checker's additions:**
  - the page and its runs (`sdf`, `sdf_sct`, `sdf_recl`) in `PAGES`;
  - the new nested output and the second command's output on `cluster.md`;
  - `[scdblfinder]`'s keys for the page's TOML block, read from `params_from_toml`.

### The loaders

M23 reused the role `doublet_calls` for `scrust scdblfinder`'s `cells.tsv` without teaching the loaders its columns, so `load_seurat`, `load_sce`, `add_scrust` and `load_anndata` would have refused a scDblFinder output.
- **The fix:** both loaders now tell the two tools' calls apart by their header. They read scDblFinder's with the names scDblFinder gives its `colData` columns: `scDblFinder.class`, a factor (categorical) with the summary's `class_levels`, and the three scores exactly as written.
- **Tests:** new ones in both packages, on a `scrust scdblfinder --recluster --recluster-export` output of the committed fixtures, check the columns, the levels, the scores against `cells.tsv`, `add_scrust`'s doublets over all the input's cells, the SCE, and the re-clustering loaded on its own. They pass (R 93, Python 15; `m14_tests.sbatch`).
- **No schema change:** the roles are unchanged.

### Notes

- **No new R reference runs.** The benchmark's R runs are timings of the workflow's script, checked against the rerun's saved outputs, as the earlier benchmark's were.
- **`checks.tsv`** keeps the earlier runs' rows as they were made. The rerun has since rewritten the saved objects their `.rds` sizes were compared with, so `checks.py`, run again, compares those runs with the new sizes. The earlier tools' rows of `benchmark_table.tsv`, `benchmark_kinds.tsv` and `benchmark_runs.tsv` are byte-identical after the analysis's changes.
- `submit_r.sh` and `submit_rust.sh` now pause 1 s between submissions.
- **Records:**
  - the manifest's M26 section (`validation/python/m26_manifest.py`);
  - [`scdblfinder_m26_guide.tsv`](scdblfinder_m26_guide.tsv);
  - `docs/benchmarks.md` and the harness's README.


## After Step 3: xgboost's training on `--threads`

M26 found that xgboost's training takes 39–79% of `scrust scdblfinder`'s CPU time and ran on one thread at any `--threads`. The training now runs on `--threads` (the port's own threads), with every output byte for byte as before. `--xgb-threads` (xgboost's per-thread sums, 1 as production ran) is unchanged, and so is every sum and its order.

### Where the training's time went

Timers around each part of [`crates/xgboost`](../../crates/xgboost/src/lib.rs) (a temporary build, not committed), on one `scrust scdblfinder` run per object, production profile:

| Part | soupx_emptydrops_4500871lane (3 calls, 44,000 rows) | soupx_emptydrops_sscovelli (3 calls, 81,000 rows) |
|---|---|---|
| ColMaker's split search (`UpdateSolution`) | 187.4 s | 69.2 s |
| updating the prediction caches | 5.1 s | 2.5 s |
| moving rows to the children (`ResetPosition`) | 4.5 s | 0.8 s |
| the node statistics (`InitNewNode`) | 1.8 s | 0.7 s |
| the subsample's draws | 1.4 s | 0.8 s |
| sorting the columns | 1.4 s | 2.6 s |
| gradients, `logloss`, final predictions, pruning | 1.7 s | 0.8 s |

The split search is 92% and 90% of the training. It does not depend on xgboost's thread count (M22).

### What runs on the threads

Only work whose result does not depend on how it is split:
- **The five CV folds at once.** The folds' boosters share xgboost's engine, in fold order. A tree's draws (a Bernoulli per training row, then the column sampler's seed) all come before it grows, and their number depends only on its rows. So each round, [`Booster::begin_iter`](../../crates/xgboost/src/learner.rs) makes the five folds' draws fold by fold on one thread, in xgboost's order, with each booster's re-seeding at its first update. Then the five trees grow, are pruned and are evaluated at once, each fold touching only its own booster, data and caches. The evaluation strings are combined in fold order, as before.
- **The split search by feature.** Each feature's sorted column is scanned on one thread, in xgboost's order, from a fresh entry per node; the features' best splits are combined in feature order by `SplitEntry::Update`. This equals xgboost's scan of all features in turn with one entry per node. Within a feature every candidate has the same index, so the entry keeps the first candidate of the largest gain. It replaces the earlier features' best (of a lower index) only when strictly larger, as one running entry does; an entry left at its default (no gain above 0) replaces nothing. The threads take features in turn; the result depends on none of this.
- **By row or column:** the prediction caches, the gradients, the final predictions, the sorting of each column.
- **Unchanged, on one thread:** the node statistics, the base score and `logloss`, which follow `--xgb-threads`'s static split; the draws; the rows' moves to the children.

Each fold gets its share of `--threads` for its split search; the final fit gets all of them.

### Outcome

| Check | Runs | Result |
|---|---|---|
| Q6 teacher-forced, every training call against R's (folds, every round's margins and gradient pairs, the evaluation strings and log, nrounds, every tree, the predictions; at 8 threads against M18's replays) | tier T both routes, both profiles: 60 calls on 1 and 8 jobs, and 30 at 8 threads on 3 jobs; tier P RNA route, both profiles: 30 calls at 1 thread on 1 and 8 jobs, and at 8 threads on 8 jobs | **exact** |
| Q7 and Q8 teacher-forced | tier T 20 runs, tier P 10 runs, each on 1 and 8 jobs | **exact** |
| End to end (`m23_tiers.sbatch`, as M23 ran it): every file against R's direct runs under the reference's kernel; the saved outputs; `--threads` 8 against 1 | tier T both routes, tier P, both profiles: 45 comparisons, 30 saved-output checks, 30 pairs | **identical** |
| The benchmark's runs: `--threads` 1 and 32, against R's production direct runs and against M26's binary's files at the same thread count | five tier-P objects, three repeats: 60 runs, 450 file comparisons | **identical** |
| The guide's runs and examples (`m14b_runs.sbatch`, `m14b_examples.sbatch`, label `xgbpar-436f7fd`), `check_docs.py` | both profiles | 31 of 31 in-process files identical in each; **1,244 checks, none failing** |

Timing (docs/benchmarks.md, "scDblFinder: xgboost's training on `--threads`"): at 32 threads the training takes 3.1–13× less wall time than with M26's binary on the same node, and `scrust scdblfinder` alone finishes 2.0–6.7× sooner, 5.4–13× sooner than R. At one thread nothing changes, and the peak is the same.

`cargo test --workspace` passes in debug and release with no warnings (`RUSTFLAGS=-D warnings`). The Q6 test now runs tier T on 1 and 8 jobs, and the 8-thread replays on 3 jobs (fewer than the folds); the Q7/Q8 test runs on 1 and 8 jobs. The tier jobs ran [`m23_tiers.sbatch`](../../validation/slurm/m23_tiers.sbatch) with `M23_OUT=data/scdblfinder/xgb_parallel/m23`, so M23's runs are left as they were, and [`m20_tier_p.sbatch`](../../validation/slurm/m20_tier_p.sbatch) with 8 CPUs; the logs are in `data/scdblfinder/logs/xgb_parallel/`. The full panel (M25) was not run again.

### Notes

- **No new R runs, no tolerance changed.** Every check is the one M22, M23 and M26 made, at more thread counts.
- **The API:** `Booster::update_one_iter`, `eval_one_iter`, `predict_dense`, `DMatrix::sorted_columns`, `colmaker::grow` and `objective::gradient` take the number of threads (`jobs`); `colmaker::sample` and `grow_sampled` split a tree's draws from its growth. `scdblfinder::xgbtrain::xgbtrain` and `scdblfinder::score::score` take `jobs`; `scdblfinder::run::run` passes its `threads`.
- **Below 32,768 column entries** (tier T's smallest calls) the split search and the column sorts stay on one thread, and below 4,096 rows per thread so do the row loops: starting threads would cost more than the work.
- **Records:** `[scdblfinder.xgb_threads]` in `validation/tolerances.toml`; the manifest's xgb_parallel section (`validation/python/xgb_parallel_manifest.py`); `docs/benchmarks.md` and the harness's README.
