# decontX (Step 5)

Validation of the decontX port (docs/PLAN.md Part F), milestone by milestone. Recipes: [`validation/R/README.md`](../../validation/R/README.md) and [`validation/slurm/README.md`](../../validation/slurm/README.md); every file is listed in [`validation/manifest.toml`](../../validation/manifest.toml) (`milestone = "M33"`, `"M34"`, `"M35"`, `"M36"`, `"M37"`, `"M38"`, `"M39"`); the measurements are in [`validation/tolerances.toml`](../../validation/tolerances.toml) (`[decontx.*]`).

## M33: reference data

M33 builds the R reference data the port (M34–M39) is checked against (PLAN F4, F6). It ports nothing to Rust, so `cargo test` was not rerun. The new R runs were approved by the user on 2026-12-13. One row per run: [`decontx_m33.tsv`](decontx_m33.tsv).

### Outcome

| F6 criterion | Result |
|---|---|
| Sources | Fetched while planning: decontX 1.8.0, MCMCprecision 0.4.2, withr 3.0.3, uwot 0.2.5, dbscan 1.2.7, RSpectra 0.16-2, FNN 1.1.4.1. |
| P1: the installed functions are the tarballs' | **Yes, 715 of 718** R functions of decontX, MCMCprecision, withr, scater, scuttle, uwot, irlba, RcppAnnoy, FNN, RSpectra and dbscan (formals and body). The three others are withr's, and the tarball explains them: `get_par`'s formals are replaced after its definition (`formals(get_par) <- formals(graphics::par)`), and `defer` is defined in both `standalone-defer.R` and `defer.R`, whose later definition (by the Collate order) then has its `priority` default evaluated. None is on decontX's path but `with_seed`'s `defer`. |
| `rowVars` scater dispatches | **DelayedArray's** method for `DelayedMatrix` (`rowVars(DelayedArray(logcounts))`). Its values equal none of matrixStats' dense `rowVars`, sparseMatrixStats', DelayedMatrixStats' or a two-pass formula bit for bit (up to 4.9e-15 apart on the probe's matrix): M37 ports DelayedArray's block method. Every instrumented run's top genes are `head(order(rowVars, decreasing = TRUE), 5000)`. |
| Compile flags | `-O2 -march=nocona -mtune=haswell -ftree-vectorize` (the R env's `CXXFLAGS` and `CXX17FLAGS`). The shared libraries of decontX, uwot (with Annoy), RSpectra (with Eigen), FNN, dbscan, irlba, MCMCprecision and scuttle hold **no AVX, AVX-512 or FMA instructions** (objdump): SSE2/SSE3 only, so summation orders are the compiled scalar or SSE ones. |
| `decontXcounts` keeps the input's stored pattern | **Yes, on all 36 runs**: the same `i` and `p` as the input, no explicit zero. |
| `round`'s ties | Ties to even (P4). No entry of `decontXcounts` is an exact half on any run, so the rule never applies to the reference data. |
| The base objects' barcodes are the filtered matrices' | **Yes, on all 62 objects** (the 60 and tier T's two): the same barcodes in the same order, so `common` is the filtered matrix's columns and `z` is the base object's `Idents` (its `seurat_clusters`) in that order. The base objects have 10 to 44 clusters, so the fallback to decontX's own clustering is never reached. |
| Nothing draws before `rbeta`; the stream after the call | **Yes**: `theta` equals `set.seed(12345); rbeta(nC, 10, 10)` and the stream `decontXInitialize` sees equals the one that leaves (12 instrumented runs, with and without `z`); the call leaves `.Random.seed` as `set.seed(12345)` left it on all 36 runs. |
| The panel table | [`validation/decontx_panel.tsv`](../../validation/decontx_panel.tsv): the rerun's 60 jobs (2026-12-03), all completed on the first attempt, with dimensions, cells, dropped cells, the base objects' clusters, nodes, CPU type, time and peak RSS. Each saved object holds the filtered matrix's cells less the dropped cells the log reports (60 of 60). |
| `export_decontx.R` for T, P and the 60 | **Yes**: tier T's two test references and the 60 saved objects (tier P among them), each with its base object's labels, production profile. |
| Direct runs on T and P in both profiles; with `z = NULL` on T and two P samples; instrumented runs in one | **Yes**: 8 runs × 2 profiles direct (with the chain), 4 × 2 with `z = NULL`, 12 instrumented (portable), 8 UMAP-cost runs (production): 44 runs, all complete. |
| Every direct run reproduces its saved counts | **Yes, 16 of 16**: `decontaminated/` equals the saved RNA counts (every stored entry, the barcodes; 193,665,444 entries per profile). The row names equal the saved ones after `CreateSeuratObject`'s replacement of `_` by `-` (four tier-P runs have features with `_`, such as `Trnaa-ggc_1`). |
| … and its clustering | **Yes, 8 of 8 in the production profile** (every metadata column, the level files, `cluster_ids`). In the portable profile the clusters are identical and the silhouette widths (8) and purities (3) differ in the last bits, as in Steps 2–4 (Part C's floor). |
| decontX's EM files are the same under both kernels | **Yes, 12 of 12** (8 with `z`, 4 with `z = NULL`): `contamination.tsv`, `phi.tsv.gz`, `eta.tsv.gz`, `loglik.txt`, `decontaminated_unrounded/`, `decontaminated/`. |
| The UMAP's difference between kernels | **Recorded**: identical on 9 of 12 runs; on `tenx_amellifera`, `tenx_ghirsutum2` and `emptydrops_sscovelli` the two kernels give different layouts ([below](#decontxs-umap-across-kernels)). |
| R's memory and time | **Measured** ([below](#memory-and-time)). |
| Fixtures in the manifest | **Yes**: every run, export, probe, comparison and log. |

The instrumented runs change nothing: their decontX files and UMAP equal the direct runs' in all 12 pairs. Each also checks its own dumps against the call's result: the last iteration's `theta`, contamination, `delta` and `phi` are the returned ones; the log-likelihoods returned are the `decontXLogLik` calls after the first (the first, `llRound`, is computed and discarded); the iterations equal the returned count; the last divergence is below 0.001; the UMAP is the SGD's output, transposed and centred. All hold on all 12.

### What was run

**The call** ([`lib/decontx.R`](../../validation/R/lib/decontx.R)) is the workflow's `decontx.R` at the pipeline's checkout (`eafeafe`; the call unchanged since `9b45ee7`), read-only: `Read10X` of the filtered and raw matrices, the base object's `Idents` intersected with the filtered barcodes, the background as the raw matrix's rows in the filtered order, `z_use`, `set.seed(12345)`, `decontX(x, z, background, seed = 12345, verbose = FALSE)` with every other default, `drop0(round())` and the cells left with no counts; then `CreateSeuratObject`, `percent.mt` by the pattern (no sample has an `mt_genes` list), and the chain (C1). With `--z own` it passes `z = NULL`.

It ran in the production R env (R 4.5.3, decontX 1.8.0, MCMCprecision 0.4.2, withr 3.0.3, scater 1.38.1, uwot 0.2.5, irlba 2.4.1, RcppAnnoy 0.0.23, FNN 1.1.4.1, RSpectra 0.16-2, dbscan 1.2.7) on `sapphire` nodes, one CPU, in both profiles (A5b). Each job checked the kernel before running.

**The instrumented runs** put recording wrappers around `.checkBackground`, `.decontxInitializeZ`, `.processCellLabels`, `decontXInitialize`, `decontXLogLik`, `decontXEM`, `calculateNativeMatrix` (decontX), `fit_dirichlet` and `dirichlet_fp` (MCMCprecision), `.get_mat_for_reddim` (scater), `pca_init`, `find_nn`, `fuzzy_simplicial_set`, `spectral_init`, `find_ab_params`, `make_epochs_per_sample` and `optimize_layout_r` (uwot) and `dbscan`. The call itself runs unchanged. In `stages/`:
- X1: the background profile, the renumbered labels, `rbeta`'s start, the stream before and after it, `decontXInitialize`'s `phi` and `eta`;
- X2: every iteration's `theta`, contamination, `delta` and divergence; `phi` in full after iterations 1–3 and the last, and its sha256 after every iteration; each `fit_dirichlet` call's steps (the shift, the means of `log x`, the moments, the start, `dirichlet_fp`'s result); every log-likelihood;
- X3: `calculateNativeMatrix`'s pattern and digest;
- X4: the variances and the top genes, the stream before the PCA, the scores, the neighbours, the fuzzy graph, the stream before the initialisation, the spectral coordinates, the SGD's start, `a` and `b`, the epochs per sample, the stream before the SGD, the SGD's output;
- with `z = NULL`, DBSCAN's labels at each `eps`.

uwot took the exact neighbours (FNN) on the four runs below 4,096 cells and Annoy on the others; 500 epochs up to 10,000 cells and 200 above; the PCG generator; a serial SGD.

**The runs:**

| run | tier | cells | features | K | iterations | `delta` | margin | dropped |
|---|---|---|---|---|---|---|---|---|
| tenx_test | 300 | 3 | 66 | 0 | 0.3 | 0.2 | 0.02 |  |
| emptydrops_test | 267 | 4 | 104 | 0 | 0.3 | 0.2 | 0.02 |  |
| tenx_SRR18256555 | 3,108 | 15 | 172 | 1 | 6.8 | 12.6 | 0.28 | 3.2 |
| tenx_amellifera | 29,235 | 37 | 120 | 2 | 113.9 | 249.9 | 5.17 | 16.9 |
| tenx_opatagonica | 15,636 | 34 | 99 | 306 | 22.6 | 42.5 | 0.69 | 15.9 |
| tenx_ghirsutum2 | 6,777 | 22 | 187 | 5 | 57.2 | 98.1 | 2.86 | 15.3 |
| emptydrops_10xmousebrain | 12,289 | 23 | 116 | 4 | 71.9 | 138.5 | 2.14 | 13.4 |
| emptydrops_sscovelli | 79,409 | 37 | 118 | 722 | 109.5 | 219.9 | 2.92 | 62.5 |

The margin is 0.001 minus the last iteration's largest change in `theta`: how far inside the convergence test the run stopped. It is 1.3e-6 on `tenx_SRR18256555`, so a port whose EM is not exact could take a different number of iterations there. With `z = NULL`, decontX's own clustering gave K = 2 (tier T), 10 (`tenx_SRR18256555`) and 7 (`emptydrops_10xmousebrain`), from DBSCAN: at the first `eps` (1) on three runs, at the third (0.5625, after two tries that gave one label) on `emptydrops_test`; `kmeans` was never reached; those runs drop 249 and 335 cells after rounding on the two P samples.

Every number is identical in both profiles and in the instrumented runs. The dropped cells equal those the workflow's logs report. The call prints nothing; on `tenx_amellifera` and `emptydrops_sscovelli` Matrix warns of its sparse-to-dense coercion (the UMAP's dense cells × 5,000 matrix, 1.1 and 3.0 GiB).

### decontX's UMAP across kernels

R's own UMAP (the one decontX computes and the workflow discards) is identical under the two kernels on tier T, `tenx_SRR18256555`, `tenx_opatagonica`, `emptydrops_10xmousebrain` and the four `z = NULL` runs. On the other three runs the layouts differ:

| run | values differing | largest difference | largest coordinate |
|---|---|---|---|
| tenx_amellifera | 58,470 of 58,470 | 17.2 | 15.2 |
| tenx_ghirsutum2 | 13,554 of 13,554 | 6.6 | 9.6 |
| emptydrops_sscovelli | 158,818 of 158,818 | 15.3 | 14.5 |

The differences are as large as the coordinates, so these are different layouts, not rounding noise: a difference in the PCA's last bits (irlba through BLAS, the only kernel-dependent step) changes neighbours or the initialisation, and 200 epochs of SGD carry it through. The plan's floor (F4) assumed a measurable R-vs-R distance to grade the port within; on these runs there is none. Under the reference kernel X4 stays exact. How to grade the UMAP across kernels is for M37 to settle with the user (a criterion on the layout's structure, or the reference kernel only).

### Memory and time

The UMAP's cost (`umap_cost_decontx.R`, production profile): `.decontxInitializeZ` as `decontX` calls it with `z`, then the whole call, each with its own peak (the kernel's high-water mark reset before each).

| run | decontX (s) | UMAP (s) | UMAP's share | decontX peak (GiB) | UMAP peak (GiB) |
|---|---|---|---|---|---|
| tenx_SRR18256555 | 26.3 | 16.6 | 63% | 1.7 | 1.5 |
| tenx_amellifera | 201.6 | 81.2 | 40% | 10.5 | 9.3 |
| tenx_opatagonica | 98.5 | 58.6 | 59% | 3.1 | 2.8 |
| tenx_ghirsutum2 | 171.7 | 49.6 | 29% | 5.3 | 4.3 |
| emptydrops_10xmousebrain | 116.2 | 43.9 | 38% | 5.1 | 4.7 |
| emptydrops_sscovelli | 624.5 | 473.5 | 76% | 11.1 | 10.2 |

On tier T both take about 4 s and the first measured step also pays for loading packages, so the share is not meaningful there. The UMAP is 29–76% of decontX's time on tier P and most of its peak: the port's default (F-3: no UMAP unless asked for) leaves out that work, and the benchmark (M39) will say so.

The whole script (the direct runs, production profile, one CPU, `/usr/bin/time -v`; the workflow's job from sacct):

| run | R's peak RSS (KiB) | workflow job | job's peak RSS (KiB) |
|---|---|---|---|
| tenx_SRR18256555 | 3,309,424 | 00:02:15 | 3,052,624 |
| tenx_amellifera | 17,737,584 | 00:12:01 | 16,881,900 |
| tenx_opatagonica | 16,686,772 | 00:08:46 | 13,527,412 |
| tenx_ghirsutum2 | 16,064,772 | 00:06:13 | 12,249,784 |
| emptydrops_10xmousebrain | 14,036,700 | 00:07:21 | 11,974,476 |
| emptydrops_sscovelli | 65,536,412 | 00:25:07 | 62,654,724 |

The phases (read, decontX, writing, the object, each step of the chain) are in each run's `summary.json` and in [`decontx_m33.tsv`](decontx_m33.tsv).

### Findings for Part F

- **The UMAP is not graded across kernels within a floor** (above): F4's floor, F5's X4 and F7's risk now say so; M37 settles the criterion.
- **`rowVars` is DelayedArray's**, and **no SIMD beyond SSE**: F1 and F7 updated.
- **The saved objects' feature names** follow `CreateSeuratObject`'s replacement of `_` by `-`; `decontaminated/` keeps the input's feature lines, as the port will, and the checks against the saved objects apply Seurat's rule (F5).
- **The UMAP's cost** (29–76% of decontX's time on tier P) is recorded under F-3.

## M34: `rcompat`'s primitives (X0)

M34 adds to `rcompat` what decontX's EM needs beyond what earlier steps ported (PLAN F3, F5):

- `beta`: R's `rbeta`, Cheng's algorithms BB and BC, with the state `rbeta.c` keeps between calls;
- `dirichlet`: MCMCprecision 0.4.2's `fit_dirichlet` (R), `dirichlet_fp` and `inv_digamma` (C++), including its `runif` restart;
- `rcpp`: Rcpp's sugar `sum`, `max`, `colSums` and `rowSums` of doubles (a `double` sum from 0; `max` returns the first NaN);
- base R's long-double `rowSums`, `colSums` and `colMeans` in `summary`.

### Outcome

X0 is exact on both checks:

- **Against R's vectors** ([`x0_vectors.R`](../../validation/R/x0_vectors.R); `crates/rcompat/tests/x0_vectors.rs`; five fixtures, about 0.9 MB):
  - 20 `rbeta` cases, with `.Random.seed` after each: BB and BC, shapes from 1e-300 to 1e6, `w` at `DBL_MAX`, the degenerate shapes and recycled shapes;
  - `inv_digamma` on 24 cases; `dirichlet_fp` on 9, including the maximum-iterations warning;
  - `fit_dirichlet` on 13 matrices of 1 to 3,000 rows and 1 to 4 columns: zeros shifted, the constant given, and three restarts, whose draws leave R's stream where R leaves it;
  - the sums on 9 vectors.
- **On R's own runs** (`crates/rcompat/tests/x0_decontx.rs`, M33's twelve instrumented runs):
  - `rbeta(nC, 10, 10)`, from the stream `with_seed(12345)` sets, gives R's `theta` and leaves R's stream after it, on every run (267 to 79,409 cells);
  - `fit_dirichlet(cbind(1 - contamination, contamination))` gives every recorded step (the constant, `logx.mean`, `x.mean`, `x.squares`, the start, `alpha`, `sum`) and the iteration's `delta` on all 1,268 EM iterations (1,656 fixed-point steps), with no restart.

None of it uses BLAS, so it is exact on any machine.

`cargo test --workspace` passes in debug and in release (393 tests, 5 ignored, no warnings; `validation/slurm/m34_cargo_tests.sbatch`, job 2286826, in `data/decontx/m34/cargo_tests/`).

### Findings

- **Rcpp's version.** The production env has Rcpp 1.1.2; decontX and MCMCprecision were compiled against 1.1.1 (their conda recipes). The sugar headers of the two versions differ only by 1.1.2's overflow checks on integer types (`tools/safe_math.h`, whose `safe_add` on doubles is `a + b`), so the vectors compiled against 1.1.2 stand for what decontX's binary does with doubles.
- **NaN payloads in the sugar's sums.** The first workspace run failed in the debug build only: Rcpp's `sum` of `c(NaN, 1, NA, 2)` gave `NA`, where R gives `NaN`. Rust does not fix the operand order of `+`, and on x86 a sum of two NaNs keeps the first operand's payload. The compiled C++ is not consistent either: `Sum` keeps the running sum's NaN, while `detail::incr` in `rowSums` keeps the added value's (`NaN` then `NA` in a row gives `NA`). `rcompat::rcpp` now applies each rule explicitly, so both builds give R's bits. Only `sum` and `rowSums` have a vector with two NaNs; `colSums` uses `rowSums`' `incr`. decontX's sums never meet a NaN.
- **The `rbeta` state.** The constants `rbeta.c` keeps between calls depend only on the shapes, so the draws do not depend on the earlier calls; the port keeps the state anyway, as R's process does.
- **`fit_dirichlet` on decontX's input** takes few fixed-point steps (`abstol = 0.1`): 1,656 over the 1,268 calls. No contamination is exactly 0 or 1 on M33's runs, so the constant for zeros is never used (1,268 calls, none with a constant).

## M35: the EM, the command and the library entry point

M35 ports decontX's decontamination as the workflow calls it, with the clusters given (PLAN F1 steps 1–8, F3):

- **The crate `decontx`:**
  - `em`: the background profile; decontX's C++ (`decontXInitialize`, `decontXEM`, `decontXLogLik`, `calculateNativeMatrix`), statement by statement;
  - `run`: the library entry point `decontx::run::run` (A3): the label renumbering, `rbeta`'s start, the EM's loop, the counts and the workflow's `drop0(round())`;
  - `output`: the files.
- **The command `scrust decontx`:** it takes `--counts`, `--clusters` and `--raw`, and decontX's parameters. Without `--raw`, decontX estimates `eta` from the other clusters.
- **`scrust validate decontx`:** against an R direct run (`--reference`) and the saved counts (`--saved`).

The rest of F3's command comes later:
- clustering on the fly and `--cluster` in M36;
- `--umap` in M37;
- `--own-clusters` in M38.

The command refuses these options for now, and refuses fewer than two clusters.

### Outcome

X1–X3 are exact, and every file is identical to R's:

- **Stage by stage** (`crates/decontx/tests/x123_decontx.rs`; [`m35_x123.sbatch`](../../validation/slurm/m35_x123.sbatch), job 2629835). There are twenty instrumented runs:
  - M33's twelve: the eight with the base labels, and the four `z = NULL` runs with R's own labels, whose EM is the same code;
  - M35's eight without a background (below), where `eta` is estimated each iteration and checked too.
  - **X1:** `eta_tilda`, the renumbered labels, `theta` after `rbeta` and R's stream after it, `decontXInitialize`'s `phi` and `eta`, and the first log-likelihood.
  - **X2, teacher-forced:** iterations 1–3 from R's inputs.
  - **X2, end to end:** every one of the 2,171 iterations (`theta`, the contamination, `delta`, the divergence, the SHA-256 of `phi`, and of `eta` when estimated), the last `phi` and `eta`, the iteration counts (32 to 187) and every log-likelihood. R's stream is untouched by the EM, since no `fit_dirichlet` restarted.
  - **X3:** `decontXcounts`, through the SHA-256 of its values. Every output file equals the instrumented run's and the direct runs': 52 comparisons, 267 to 79,409 cells.
- **The command on tiers T and P** ([`m35_tiers.sbatch`](../../validation/slurm/m35_tiers.sbatch), job 2629852, Sapphire Rapids; `tiers.tsv` in `data/decontx/m35/tiers/2603220/`):
  - `scrust validate decontx` passes against the direct runs of both profiles on all 8 runs: every file, and `summary.json`'s result field by field;
  - `decontaminated/` equals the saved objects' RNA counts (194,060,237 values);
  - `--threads 8` and `--threads 1` give the same bytes;
  - every manifest checks;
  - without `--raw`, it passes against the eight direct runs with `background = NULL` (`tiers_nobg.tsv`), with the same bytes at 1 and 8 threads.
- **In `cargo test`** (`crates/scrust/tests/m35.rs`, tier T from committed fixtures, about 0.7 MB):
  - the files against R's;
  - `decontaminated/` against the saved counts;
  - the library's result, written, equal byte for byte to the command's files;
  - `--threads`;
  - the path without a background, against R's (`reference_nobg/`);
  - the refusals.

| run | cells | K | iterations | dropped | time, 8 threads (s) | time, 1 thread (s) | peak RSS (GiB) | R's script: peak RSS (GiB) |
|---|---|---|---|---|---|---|---|---|
| tenx_test | 300 | 3 | 66 | 0 | 0.3 | 0.2 | 0.02 |  |
| emptydrops_test | 267 | 4 | 104 | 0 | 0.3 | 0.2 | 0.02 |  |
| tenx_SRR18256555 | 3,108 | 15 | 172 | 1 | 6.8 | 12.6 | 0.28 | 3.2 |
| emptydrops_10xmousebrain | 12,289 | 23 | 116 | 4 | 71.9 | 138.5 | 2.14 | 13.4 |
| emptydrops_sscovelli | 79,409 | 37 | 118 | 722 | 109.5 | 219.9 | 2.92 | 62.5 |
| tenx_amellifera | 29,235 | 37 | 120 | 2 | 113.9 | 249.9 | 5.17 | 16.9 |
| tenx_ghirsutum2 | 6,777 | 22 | 187 | 5 | 57.2 | 98.1 | 2.86 | 15.3 |
| tenx_opatagonica | 15,636 | 34 | 99 | 306 | 22.6 | 42.5 | 0.69 | 15.9 |

R's peaks are those of M33's direct runs of the whole script: they include the UMAP (F-3) and the chain after decontX, so this is not yet the benchmark (M39). About half the port's time goes to writing the files, mostly the unrounded counts as `%.17g` text. Reading the raw matrix whole sets most of the peak. Both are for M39's benchmark to measure, and possibly to cut.

`cargo test --workspace` passes in debug and in release (398 tests, 5 ignored, no warnings; `validation/slurm/m35_cargo_tests.sbatch`, job 2629879, in `data/decontx/m35/cargo_tests/`). The X1–X3 job on all twenty instrumented runs took 40.8 min, with a peak of 14.7 GiB, mostly the test's own copies of the raw matrices.

### Findings

- **`theta`'s update divides by `colsums + sum(delta)`,** with Rcpp's `double` `sum` from 0, not by `colsums + delta[1] + delta[2]` as F1 said. The two are equal for two terms (`0 + a` is exact), but the port follows the code. F1 is corrected.
- **Matrix's sparse margins add in `double`.** `rowSums` and `colSums` of a `dgCMatrix` (`Csparse_rowsum`, `Csparse_colsum`) add the stored values in stored order in `double`, not long double; F1 is corrected. On integer counts below 2^53 any order gives the same result.
- **Threads, split by clusters.** Each cell belongs to one cluster, so a thread owning whole clusters owns their columns of `new_phi` and their cells' `native_total`, and every sum keeps R's order. This is simpler than F2's split by gene rows, which would have split `native_total`. The log-likelihood stays serial. F2 and F7 are updated.
- **The unrounded counts' manifest roles.** Decision F-2 gave `decontaminated_unrounded/` a role of its own. The schema's naming rule 1 now admits its three roles (`decontaminated_unrounded`, `_cells`, `_features`, on the raw count scale) for 10x file names, as it admits the raw roles: a loader looking for `raw_counts` never takes them. This change is within schema version 1 (roles may be added); the user kept it on 2026-12-15 ("Keep (a)"), rather than giving the unrounded files names that are not 10x names. The roles of `contamination.tsv`, `phi.tsv.gz`, `eta.tsv.gz` and `loglik.txt` are new too ([`docs/output_manifest.md`](../output_manifest.md)), and the loaders' role lists include them.
- **`contamination.tsv` has five columns,** as F3 lists them. R's reference script adds a sixth, `base_cluster` (the label it was given), so the checks compare the first five.
- **Without a background** (no `--raw`; decontX's `estimate_eta = TRUE`). M33's runs all pass the background, as the workflow does, so M35 made new R reference runs with `background = NULL` (approved by the user on 2026-12-15).
  - **Scripts:** `reference_decontx.R` and `instrumented_decontx.R` take `--background none`, and `m33_decontx.sbatch` has the modes `direct-nobg` and `instrumented-nobg`.
  - **Runs:** tiers T and P, z given, portable profile, one CPU: 16 runs in `data/decontx/<run>/runs/{direct,instrumented}-nobg-portable-c1/`. The instrumented script now also records `eta` at iterations 1–3 and the last, and its SHA-256 at every iteration.
  - **Result:** the port is exact against them on the first run (above), and `cargo test` checks tier T against `reference_nobg/`.

## M36: the clustering chain

M36 adds the clustering chain (PLAN C3h) to `scrust decontx`, in its two places (F3, decision F-1):

- **`--cluster`** (with `--cluster-export`, `--cluster-preset`, `--cluster-params`, `--cluster-metadata`, `--mt-genes`).
  - After the call, the decontaminated, rounded cells go from memory to the chain, as `decontx.R` clusters them before saving: `percent.mt` (C3j), and `require_min_cells_for_pca(context = "decontx")`.
  - `decontaminated_clusters/` gets what `scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt [--export]` writes, through `crate::recluster`, as `scrust emptydrops --cluster` does.
- **Clustering on the fly** (source (b), the default when `--clusters` is not given).
  - The cells are first clustered as the workflow's `tenx2seuratrds.R` and `emptydrops.R` clustered the base objects (the workflow's preset with `percent.mt`), and decontX takes the labels from memory.
  - `clusters/` holds the labels and the metadata, as `scrust doubletfinder`'s does. The scores are not computed unless a parameter file sets `stats`.

Both are nested outputs. The chain's options apply to both. `--sample`, which F3's command lists, is left out: in `scrust emptydrops` it fills the export's `Sample` column, and the saved decontX objects have no such column.

### Outcome

All checks hold on tier T and the six tier-P runs, in both profiles (`validation/slurm/m36_cluster.sbatch`, arrays 2708475 production and 2708477 portable; `data/decontx/m36/<profile>/<run>/`):

- **(a) In process against two commands:** `decontaminated_clusters/` and every other file equal the two-command route's, byte for byte apart from the timings and the command line, with and without the export. Every manifest checks.
- **(f) Clustering on the fly:** decontX's files equal those of the run given the base labels. Each file of `clusters/` equals the same file of `scrust cluster --counts <counts> --preset workflow --percent-mt --stats none`.
- **(r) Against M33's direct R runs of the same profile (`cluster/`):** the labels and levels, silhouette widths, purities, and the RNA (`percent.mt` included) and SCT columns are identical, in both profiles.
- **(b) Against the saved objects:**
  - **production profile:** identical on all 8, the numbers the workflow's jobs logged included (tier P);
  - **portable profile:** the clusters are identical, while silhouette widths and neighbourhood purities differ in the last bits (Part C's floor, as for R's own portable runs in M33);
  - **clustering on the fly against the base objects:** its labels equal the base objects' (`export/base/labels.tsv`) on all 8 runs, in both profiles.
- **`cargo test`** (`crates/scrust/tests/m36.rs`, tier T from the committed fixtures):
  - (a), with and without the export;
  - `decontaminated_clusters/`'s clusters against the saved objects';
  - clustering on the fly against the base labels, with decontX's files equal to the given-labels run's;
  - the refusals.

  `cargo test --workspace` passes in debug and in release (402 tests, 5 ignored, no warnings; `m36_cargo_tests.sbatch`, job 2708480).

**Memory.** Peak RSS (GiB, production profile) of each in-process run, against the larger of its steps' peaks run as separate commands. For clustering on the fly, the steps are `scrust cluster --stats none` on the counts and `scrust decontx --clusters`:

| run | `--cluster` | larger step | `--cluster --cluster-export` | larger step | on the fly | larger step |
|---|---|---|---|---|---|---|
| tenx_test | 0.03 | 0.05 | 0.03 | 0.05 | 0.03 | 0.05 |
| emptydrops_test | 0.02 | 0.05 | 0.02 | 0.05 | 0.03 | 0.05 |
| tenx_SRR18256555 | 0.28 | 0.28 | 0.28 | 0.29 | 0.31 | 0.28 |
| emptydrops_10xmousebrain | 2.14 | 2.14 | 2.14 | 2.14 | 2.18 | 2.14 |
| emptydrops_sscovelli | 3.17 | 3.10 | 3.30 | 3.28 | 3.16 | 3.16 |
| tenx_amellifera | 5.17 | 5.17 | 5.17 | 5.17 | 5.20 | 5.17 |
| tenx_ghirsutum2 | 2.86 | 2.86 | 2.86 | 2.86 | 2.88 | 2.86 |
| tenx_opatagonica | 0.69 | 0.69 | 0.70 | 0.69 | 0.69 | 0.69 |

The in-process peak is the larger step's, not the sum. It is at most 0.07 GiB above the larger step's (2.3%, sscovelli with `--cluster`). On `tenx_SRR18256555`, clustering on the fly is 0.04 GiB above, as in M24's and M31's runs.

### Findings

- **Clustering on the fly gives the chain the counts to own.** The first runs passed every value check, but the chain borrowed the counts that decontX would read next. On sscovelli the peak was then 4.09 GiB, during SCTransform, against 3.32 GiB for the clustering alone: the borrowed counts stayed while the chain built its own. The chain now owns them, frees them stage by stage as `scrust cluster` does, and the counts are read again for decontX (about 6 s on sscovelli). The figures above are from the rerun. The first runs' value checks are the same.
- **`clusters/` is labels only,** as in `scrust doubletfinder` (C3h): it is compared file by file with the corresponding files of a full `scrust cluster` run.

## M37: decontX's UMAP (X4)

M37 ports decontX's UMAP (PLAN F1 step 4, F3; decision F-3: computed only with `--umap`). It is `.decontxInitializeZ`'s `logNormCounts` and `scater::calculateUMAP(ntop = 5000)`, which calls uwot 0.2.5's `umap` inside `with_seed(12345)`. Each stage is a port, statement by statement, in `crates/decontx/src/umap/`:

| stage | what | port |
|---|---|---|
| U0 | the top genes | DelayedArray 0.36.1's block `rowVars` of the logcounts: `defaultAutoGrid`'s hypercube blocks, SparseArray 1.10.10's `rowVars` over full-width blocks, or the horizontal-strip path with base R's long-double `rowSums` of the dense deltas; then `order(decreasing = TRUE)` |
| U1 | the PCA | uwot's `pca_init`: irlba's `prcomp_irlba` with implicit centring (the `pca` crate's irlba with a dense centred operator), through OpenBLAS |
| U2 | 15 neighbours | FNN's kd-tree below 4,096 cells (ANN 1.1's sliding-midpoint tree and exact search, ported, so ties come in ANN's order); Annoy at or above (the `neighbors` crate's RcppAnnoy port, as uwot builds and searches it) |
| U3 | the fuzzy graph | uwot's `smooth_knn` (long-double means), `nng_to_sparse`, `fuzzy_set_union`; the pruning and the epochs per sample |
| U4 | the initialisation | `form_normalized_laplacian`, RSpectra 0.16-2's `eigs_sym(k = 3, which = "SM", tol = 1e-4)` (Spectra's restarted Lanczos, with the summation order of the Eigen 3.4 kernels it reaches), `sort_eigenvectors`, `scale_and_jitter` with `rnorm`; on a disconnected graph the `"spca"` start |
| U5 | `a` and `b` | `find_ab_params` is `nls` on fixed data: two constants, checked against every run's dump |
| U6 | the layout | `optimize_layout_r`: the float SGD (`powf`, float and double mixed as the C++ promotes them), the sampler, PCG32 seeded from R's stream; then centred |

### Outcome

X4 is exact in both profiles, the UMAP's BLAS-dependent PCA included:

- **Stage by stage** (`crates/decontx/tests/umap_stages.rs`; [`m37_stages.sbatch`](../../validation/slurm/m37_stages.sbatch), job 2723145, under the dumps' Haswell kernel). Each stage, teacher-forced on R's own input, matches M33's instrumented dumps bit for bit on all 8 runs with `z` given (tiers T and P):
  - `rowVars` (both of DelayedArray's paths) and the top genes;
  - the 50 PCA scores;
  - the neighbours (FNN on 3 runs, Annoy on 5);
  - the fuzzy graph, every entry in order, and the epochs per sample;
  - the initial coordinates, with R's stream after them;
  - the SGD's coordinates after 200 or 500 epochs.

  End to end, each stage fed from our own previous one, `umap.tsv` equals R's on all 8.
- **The command** ([`m37_tiers.sbatch`](../../validation/slurm/m37_tiers.sbatch), arrays 2723120 production and 2723131 portable): `scrust decontx --clusters --raw --umap` passes `scrust validate decontx` against M33's direct run of the same profile on all 8 runs in both profiles. Every file is identical, `umap.tsv` included.
  - On `tenx_amellifera`, `tenx_ghirsutum2` and `emptydrops_sscovelli` R's own layouts differ between the two kernels (M33). The port reproduces each kernel's layout.
- **In `cargo test`** (`crates/scrust/tests/m37.rs`, tier T, kernel-gated):
  - `umap.tsv` against R's (`reference/umap.tsv`);
  - the same at 1 and 5 threads;
  - decontX's other files unchanged by `--umap`;
  - the manifest's `decontx_umap` entry.

| run | cells | neighbours | epochs | time, production (s) | peak RSS (GiB) | R's UMAP alone (s, M33) |
|---|---|---|---|---|---|---|
| tenx_test | 300 | fnn | 500 | 0.7 | 0.02 |  |
| emptydrops_test | 267 | fnn | 500 | 0.7 | 0.02 |  |
| tenx_SRR18256555 | 3,108 | fnn | 500 | 11.4 | 0.31 | 16.6 |
| emptydrops_10xmousebrain | 12,289 | annoy | 200 | 79.6 | 2.15 | 43.9 |
| emptydrops_sscovelli | 79,409 | annoy | 200 | 237.2 | 5.38 | 473.5 |
| tenx_amellifera | 29,235 | annoy | 200 | 167.7 | 5.17 | 81.2 |
| tenx_ghirsutum2 | 6,777 | annoy | 500 | 82.1 | 2.86 | 49.6 |
| tenx_opatagonica | 15,636 | annoy | 200 | 49.7 | 1.11 | 58.6 |

The times are the whole command (reading, the UMAP, the EM, the files) at 8 threads. R's column is the UMAP step alone, one thread (M33's `umap_cost_decontx.R`). With the UMAP, the peak on sscovelli is 5.4 GiB, against 2.9 GiB without (M35); R's direct run peaked at 62.5 GiB.

### Findings

- **X4 across kernels.** The PCA goes through OpenBLAS, and R's layouts differ between kernels on 3 of 8 runs (M33), by as much as the coordinates. The port equals R's layout under each kernel. What remains open is only a run on one kernel compared with R on another; that is not graded, since R itself differs there. F5 left this criterion to M37 for the user to settle. The user accepted it on 2026-12-15 ("Accept"); it is recorded in `tolerances.toml` (`[decontx.X4]`).
- **Eigen's kernels.** Spectra's arithmetic is Eigen's, compiled with SSE2 and no FMA. Only a few of Eigen's summation orders are reached, and each is reproduced:
  - the linear vectorized reduction, with two two-lane accumulators and no alignment peeling for these expressions;
  - the column-major GEMV, a sequential sum per row;
  - the row-major GEMV, two lanes then the odd element;
  - the block-panel kernel's one-column paths, sequential;
  - the sparse self-adjoint product.

  The vectorized and scalar Givens rotations agree bit for bit.
- **`a` and `b`** come from `nls` on data that depend only on `spread` and `min_dist`, which decontX fixes. They are constants (`1.8956058658800192`, `0.80063784415825956`), checked against each run.
- **Licences.** ANN (LGPL-2.1) and Spectra and Eigen (MPL-2.0) are new to the project. Both licences allow distribution under the GPL-3; their texts are in `third_party/licenses/` and the ports are listed in NOTICE. DelayedArray, SparseArray and S4Arrays are Artistic-2.0, which permits it too.
- **Paths not taken by any run:**
  - uwot's `svd` PCA (100 cells or fewer);
  - RSpectra's shifted retry and the random initialisation it falls back to;
  - a graph of fewer than 3 cells.

  The command stops with a message on these instead of guessing. The disconnected-graph `"spca"` start is ported, but no run reaches it.


## M38: decontX's own clustering (X5)

M38 ports decontX's own clustering (PLAN F1 step 4, F3 source (c)): `.decontxInitializeZ` with `z = NULL`, as `scrust decontx --own-clusters` and as the workflow's fallback when the labels have fewer than two clusters (`decontx.R` then passes `z = NULL`). On decontX's UMAP (M37), `dbscan::dbscan(umap, eps)` (`minPts = 5`, border points, ANN's kd-tree with buckets of 10) is called with `eps` cut by a quarter while one label results (at most nine calls; the noise label 0 counts as a cluster). The port is in `crates/decontx/src/own/`: dbscan 1.2.7's `dbscan_int` and ANN's fixed-radius search as dbscan modifies it (every point within the radius, in the tree's traversal order, which decides where a border point goes and how clusters are numbered), on M37's ANN tree.

### Outcome

X5 is exact in both profiles:

- **DBSCAN on R's UMAP** (`crates/decontx/tests/own_stages.rs`; no BLAS, so under any kernel): each call's `eps` and labels equal M33's dumps (`z_dbscan.tsv`) on all 4 runs with `z = NULL`: one call at `eps` 1 on `tenx_test` (2 clusters), `tenx_SRR18256555` (10) and `emptydrops_10xmousebrain` (7); three on `emptydrops_test` (one label at 1 and 0.75, 2 clusters at 0.5625). No run has noise points.
- **The command** ([`m38_tiers.sbatch`](../../validation/slurm/m38_tiers.sbatch), arrays 2865927 portable and 2865935 production): `scrust decontx --own-clusters --raw` passes `scrust validate decontx` against M33's run of `decontX(z = NULL)` of the same profile on all 4 runs in both profiles. Every file is identical: the UMAP, the clusters in `contamination.tsv`, `phi`, `eta`, the log-likelihoods, both count directories.
- **In `cargo test`** (`crates/scrust/tests/m38.rs`, tier T, kernel-gated): the files against R's (`reference_own/`); the same at 1 and 5 threads; a labels file with one cluster falls back to decontX's own clustering, with the same files and the source recorded; `--dbscan-eps 1e-6` stops (below); `--clusters` with `--own-clusters` is refused.

| run | cells | DBSCAN calls | K | iterations | dropped | time, production (s) | peak RSS (GiB) | R's decontX call, z = NULL (s, M33) | R's peak (GiB) |
|---|---|---|---|---|---|---|---|---|---|
| tenx_test | 300 | 1 | 2 | 32 | 0 | 0.6 | 0.02 | 21.4 | 1.03 |
| emptydrops_test | 267 | 3 | 2 | 73 | 0 | 0.6 | 0.02 | 21.2 | 1.03 |
| tenx_SRR18256555 | 3,108 | 1 | 10 | 87 | 249 | 12.0 | 0.32 | 69.6 | 1.96 |
| emptydrops_10xmousebrain | 12,289 | 1 | 7 | 94 | 335 | 71.8 | 2.15 | 545.1 | 9.38 |

The port's times are the whole command at 8 threads; R's are the whole R script (reading, decontX, writing) at one thread.

`cargo test --workspace` passes in debug and in release (412 tests, 5 ignored, no warnings; [`m38_cargo_tests.sbatch`](../../validation/slurm/m38_cargo_tests.sbatch), job 2865943).

### Findings

- **decontX's `kmeans` fallback stops in R.** When every DBSCAN call gives one label, decontX calls `stats::kmeans(t(SingleCellExperiment::logcounts(sce)), 2)`. The logcounts are a `dgCMatrix`, and decontX imports only Matrix's class (`importClassesFrom(Matrix, dgCMatrix)`), not its `t` method, so base R's `t.default` stops: "argument is not a matrix". M38's R runs with `dbscanEps = 1e-6` (every cell is noise, so all nine calls give one label) stopped there on `tenx_test` and `emptydrops_10xmousebrain` in both profiles (`m33_decontx.sbatch <profile> own-kmeans`, jobs 2859469, 2859471, 2859485, 2859488; logs in `data/decontx/logs/m38/`). decontX 1.8.0 therefore never returns from this path on sparse counts, which is what the workflow passes. **The port stops there too, decided by the user on 2026-12-16** ("Stop as R does"), with a message that suggests a larger `--dbscan-eps` or given clusters; it has no `kmeans`. The alternative, not chosen, ran `kmeans` as decontX intends, against R runs with a patched decontX.
- **Paths not taken by any run:** noise points (label 0 as a cluster of its own) and border points reached from two clusters. The port follows dbscan's order for both, but no run has them.

## M39: the full panel, the benchmark and the guide

M39 runs `scrust decontx --cluster --cluster-export` on all 60 decontX outputs of the workflow's rerun of 2026-12-03, adds decontX's rows to the benchmark, and adds its page to the user guide (PLAN F4, F6; A7's steps 5–7). The user's go-ahead was given on 2026-12-16. With it, Step 5 is complete.

### The full panel

[`m39_panel.sbatch`](../../validation/slurm/m39_panel.sbatch) ran one array task per run (jobs 2898262, 2900214 and 2904087). It read the filtered and raw matrices in place, with the base objects' labels (M33's `export/base/labels.tsv`). It ran in the production profile, on the CPU type every rerun job ran on (Sapphire Rapids, OpenBLAS's own kernel), with 8 threads and binary `scrust-88316f3` (main at M38's merge). Each run ran in three ways:
- in process (`inprocess/`: `--clusters <base labels> --raw <raw> --cluster --cluster-export`);
- as the two commands (`two/`: `scrust decontx`, then `scrust cluster --counts run/decontaminated --preset workflow --percent-mt --export`);
- clustering on the fly (`fly/`: `scrust decontx` without `--clusters`, the command's default).

R is not re-run.

| Check | Runs | Result |
|---|---|---|
| `decontaminated/` against the saved object's RNA counts (M33's `export/input/`; `scrust validate decontx --saved`): barcodes, row names, every entry | 60 | **identical** (1,498,944,917 values) |
| (a) The in-process route against the two commands: every file byte for byte, the summaries' timings, command line and cluster section aside | 60 | **identical** (2,520 files) |
| (b) The clustering against the saved objects (M33's exports, K12's checks): labels and levels, silhouette widths, purities, the RNA and SCT columns, and the numbers FindClusters logged in the job | 60 | **identical** (9,264,888 values) |
| On the fly: `clusters/` against the base object's labels | 60 | **identical** |
| On the fly: decontX's 10 files against the in-process run's, byte for byte | 60 | **identical** |
| Every manifest: the in-process run's, the second command's output, and the run on the fly | 60 | **pass** |

The per-run table is [`decontx_m39.tsv`](decontx_m39.tsv) ([`m39_summary.py`](../../validation/python/m39_summary.py)). In all, the 60 runs hold 1,031,448 cells, of which the rounding dropped 2,076; K is 10–44, and the EM took 63–232 iterations.

Time and peak memory against the workflow's jobs. The jobs ran the whole `decontx.R`: the three reads, `decontX` with its UMAP, the chain with `RunUMAP`, and `saveRDS` and the metadata, from `sacct`. scrust ran the whole rule in one process, reading the two matrices and writing its files:

| Tier | Runs | Workflow / scrust, time (median, range) | scrust / workflow, peak (median, max) | scrust, total | Workflow, total |
|---|---|---|---|---|---|
| P | 6 | 7.2× (5.0–14.7×) | 0.14 (0.32) | 0.14 h | 1.03 h |
| F | 54 | 7.3× (4.1–17.3×) | 0.15 (0.47) | 0.93 h | 6.21 h |
| all | 60 | 7.3× (4.1–17.3×) | 0.15 (0.47) | 1.07 h | 7.24 h |

The five runs whose jobs peaked highest:

| Run | Cells | scrust | Workflow job |
|---|---|---|---|
| emptydrops_sscovelli | 79,409 | 178 s, 3.30 GiB | 1,507 s, 59.75 GiB |
| emptydrops_chickenamygdala | 47,621 | 87 s, 1.79 GiB | 806 s, 35.89 GiB |
| emptydrops_amellifera | 72,702 | 260 s, 5.70 GiB | 1,471 s, 35.00 GiB |
| emptydrops_eberryi | 51,873 | 123 s, 2.16 GiB | 1,179 s, 32.54 GiB |
| emptydrops_raegyptiacus | 36,863 | 225 s, 4.31 GiB | 916 s, 30.57 GiB |

scrust ran at 8 threads; the workflow's jobs ran on one CPU. The benchmark below compares them at matched settings.

### The benchmark

[docs/benchmarks.md](../benchmarks.md#decontx-m39) has the tables, made by the harness in [`validation/benchmark/`](../../validation/benchmark/README.md) with its method unchanged:
- six runs (SRR18256555, ghirsutum2, opatagonica and amellifera from `tenx`; 10xmousebrain and sscovelli from `emptydrops`), three repeats each, inputs evicted from the page cache, the production profile, 8480CL nodes;
- R runs `decontx.R` as the workflow runs it (pipeline `eafeafe`; marker-annotated copies in `validation/benchmark/workflow_decontx/`, checked byte for byte against the sources), on 1 CPU with `DECONTX_THREADS=1`;
- Rust runs `scrust-88316f3` at 1 and 32 threads: `scrust decontx` given the labels (`d`), the same with `--umap` (`u`), `scrust cluster --percent-mt --export` on its `decontaminated/` (`c`), and the whole rule in one process (`p`, `--cluster --cluster-export`).

| Check | Runs | Result |
|---|---|---|
| R: the clusters and the cells dropped by the rounding against the workflow's | 18 | **same** |
| Rust: exit code; decontX's files against R's production direct runs (`scrust validate decontx`); the one-process route's decontX files against `d`'s and its `decontaminated_clusters/` against `c`'s | 162 runs, 756 checks | **identical** |

At one thread, decontX alone takes 1.2–4.8× less CPU time than R and 2.6–6.3× less memory (1.0–2.7× less CPU time with `--umap`, since R's decontX always computes its UMAP). The whole rule in one process takes 1.4–3.7× less CPU time and 3.4–24× less memory (R peaks at 2.9–62 GiB, Rust at 0.28–5.2 GiB), and finishes 4.2–9.5× sooner at 32 threads.

**Where Rust's time goes:** writing takes 48–71% of `scrust decontx`'s wall time at one thread (7–160 s), almost all of it the unrounded counts (`decontaminated_unrounded/`) as gzipped `%.17g` text. On amellifera, the peak (5.2 GiB) is reached while reading the raw matrix whole for the background. These are the two follow-ups the port left open; M39 measures them and changes nothing. At 32 threads `scrust decontx` uses 3.1–6.5× its one-thread CPU time and finishes only 1.4–2.8× sooner, as emptyDrops' growth did; it is a thing to look into.

### The guide

- **New page:** [`docs/guide/decontx.md`](../guide/decontx.md): the inputs and every option, every output file with its role, format and columns, `summary.json`, where the clusters come from (on the fly, given, decontX's own), `--umap`, `--cluster`, and how to read each file with standard readers and with the loaders.
- **Updated pages:**
  - [`chaining.md`](../guide/chaining.md): which outputs feed which tools (`decontaminated/`); the whole rule in one process, with its schematic; decontX reading emptyDrops' `cells/`, as an example that runs; the route for `decontx.R`;
  - the guide's index and its two schematics, and [`validate.md`](../guide/validate.md) (`scrust validate decontx`).
- **The checks,** as M14b set them up, with binary `scrust-88316f3` (label `m39-88316f3`):
  - [`m14b_runs.sbatch`](../../validation/slurm/m14b_runs.sbatch) ran every command line the guide shows in both profiles (jobs 2902242 and 2902245). The new runs use the committed tier-T fixture's filtered matrix (`filtered/`). `dx_cl/decontaminated_clusters/` equals the two commands' `dx_decon_cl/` (31 of 31 files identical), and decontX's 10 files given the on-the-fly clusters as a file equal the run on the fly (10 of 10), in both profiles;
  - [`m14b_examples.sbatch`](../../validation/slurm/m14b_examples.sbatch) ran its R, Python and shell examples as written: 46 of 46 in both profiles (jobs 2903078 and 2903086);
  - [`render_mermaid.sh`](../../validation/docs/render_mermaid.sh) rendered its six diagrams;
  - [`check_docs.py`](../../validation/python/check_docs.py) passes all 1,830 checks, none failing ([`decontx_m39_guide.tsv`](decontx_m39_guide.tsv)).
- **The checker's additions:** the page and its runs (`dx`, `dx_given`, `dx_nobg`, `dx_umap`, `dx_own`, `dx_cl`, `dx_ed`) in `PAGES`, and the new nested outputs and `dx_decon_cl` on `cluster.md`.

### Notes

- **No new R reference runs.** The benchmark's R runs are timings of the workflow's script, checked against the workflow's clusters and dropped cells. The panel compares with M33's exports of the saved objects.
- **No Rust code changed.** The panel, the benchmark and the guide ran main's binary at M38's merge (`88316f3`).
- **Relative paths.** The `emptydrops` arm's filtered matrices are given relative to the pipeline repository in `validation/decontx_panel.tsv`. The first submissions of that arm (panel tasks 31–60 and six Rust benchmark jobs) stopped at once, finding no input; the sbatch files now resolve the path, and the jobs were run again. The benchmark jobs' first logs are kept in `data/benchmarks/logs/failed_m39/`; the panel's were removed.
- **Follow-ups (not in M39):** the writing of the unrounded counts, which takes most of `scrust decontx`'s time; reading the raw matrix whole for the background, which sets its peak; the CPU growth at 32 threads.
- **Records:**
  - `[decontx.M39_panel]` in `validation/tolerances.toml`;
  - the manifest's M39 section (`validation/python/m39_manifest.py`);
  - [`decontx_m39.tsv`](decontx_m39.tsv) and [`decontx_m39_guide.tsv`](decontx_m39_guide.tsv);
  - `docs/benchmarks.md` and the harness's README.
