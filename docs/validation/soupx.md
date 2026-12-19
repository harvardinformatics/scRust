# SoupX (Step 6)

Validation of the SoupX port (docs/PLAN.md Part G), milestone by milestone. Every file is listed in [`validation/manifest.toml`](../../validation/manifest.toml) (`milestone = "M41"`). The measurements are in [`validation/tolerances.toml`](../../validation/tolerances.toml) (`[soupx.*]`). SoupX 1.6.2 is GPL-2-only, so the port is a separate binary, `scrust-soupx` (G-1).

## M41: reference data

M41 builds the R reference data the port (M42–M46) is checked against (PLAN G4, G6):
- **Scripts:** [`m41_soupx.sbatch`](../../validation/slurm/m41_soupx.sbatch), with [`reference_soupx.R`](../../validation/R/reference_soupx.R), [`instrumented_soupx.R`](../../validation/R/instrumented_soupx.R), [`probe_soupx.R`](../../validation/R/probe_soupx.R) and [`export_soupx.R`](../../validation/R/export_soupx.R) (all built on [`lib/soupx.R`](../../validation/R/lib/soupx.R)). The checks: [`m41_compare.py`](../../validation/python/m41_compare.py).
- **SoupX's code is called, never copied.** The instrumented runs read its functions' frames with `trace()`.
- **Nothing is ported yet,** so `cargo test` was not rerun.
- **The new R runs** were approved by the user on 2026-12-17.

### Outcome

| G6 criterion | Result |
|---|---|
| Sources | SoupX 1.6.2, fetched while planning (`third_party/fetch_sources.sh`; pure R, `License: GPL-2`). |
| The panel table | [`validation/soupx_panel.tsv`](../../validation/soupx_panel.tsv) ([`soupx_panel.sh`](../../validation/slurm/soupx_panel.sh)), the rerun's 60 jobs (2026-12-03), all on Sapphire Rapids and all complete on the first attempt. It holds: the dimensions; the marker counts, estimates, `rho` and warnings from the logs; the base objects' clusters; the nodes, time and peak RSS. **No run took the script's `forceAccept` fallback.** `rho` runs from 0.01 (21 runs, the range's lower edge) to 0.50 (`ghirsutum1`, both arms). `tenx_amellifera` used 2 markers and 1 estimate. |
| The tiers | [`validation/soupx_datasets.tsv`](../../validation/soupx_datasets.tsv): tier T (the two test runs) and the eight tier-P runs of G4. |
| P1: the installed functions are the tarball's | **Yes, 20 of 20** SoupX functions (formals and body), in both profiles. |
| P2: `rbinom(n, 1, p)` draws nothing for p = 0 or 1 | **Yes**: nmath's early returns. Only the fractional entries draw from R's stream, in column order. |
| P3: collation | The jobs run under `LC_COLLATE` en_US.UTF-8, the session's. C and en_US.UTF-8 order the probe's gene-like names differently (case, `-`, `.`, `_`). The effect on the outputs is [below](#collation). |
| P4: Matrix's `dgCMatrix − dgCMatrix` | **Keeps a zero difference stored** (also with a `TsparseMatrix` operand). So `adjustCounts`' results keep `toc`'s pattern. |
| Nothing draws before the rounding | **Yes, on all 38 runs** (direct, force, cells and instrumented). Read10X, readRDS, `SoupChannel`, the setters, `autoEstCont` and the unrounded `adjustCounts` leave the stream as `set.seed(12345)` left it. |
| The stored pattern of the results | **Through the clusters (the workflow's route): `toc`'s, on all 34 runs** (direct, force, instrumented), for both the unrounded and the rounded counts, explicit zeros included. **All 60 saved objects hold explicit zeros** (from 809 on `emptydrops_test` to 20.6 million on `tenx_amellifera`). **Cell by cell (`clusters = FALSE`):** only the positive entries are kept (`sparseMatrix` of `x > 0`), so an entry the subtraction takes to exactly 0 is dropped (31 on `tenx_test`, none on `emptydrops_test`). |
| `soup_channel$tod <- raw` | **Changes nothing.** `estimateSoup` has already dropped `tod` (`NULL` on every run), and nothing reads it after. |
| `export_soupx.R` for T, P and the 60 | **Yes.** Each saved object's counts and clustering were exported. Each base object is the file M33 exported the labels of (SHA-256, 60 of 60), so SoupX's runs use M33's labels. Every saved object holds the filtered matrix's cells and features as integers (60 of 60). |
| Direct runs on T and P in both profiles | **Yes**: 10 runs × 2 profiles, with the chain. |
| The `forceAccept` and `clusters = FALSE` runs on T | **Yes**, in both profiles. With `contaminationRange = c(0.6, 0.8)` the first attempt stops ("Extremely high contamination estimated (0.6)") and the fallback sets `rho` 0.6. With `adjustCounts(clusters = FALSE)` the subtraction runs cell by cell. |
| Instrumented runs in one profile | **Yes**: 10 runs (portable). Their outputs equal the direct runs' (10 of 10). Each stage is dumped: `quickMarkers`' tables, `autoEstCont`'s matrices and posterior, `estimateNonExpressingCells` before and after BH, the cluster-level subtraction and `expandClusters`' soup counts, and every `alloc` call (1,993 to 899,480 calls per run, the same in the rounded pass). |
| Every direct run reproduces its saved counts | **Yes, 20 of 20**: `corrected/` equals the saved RNA counts (every stored entry, explicit zeros included, the barcodes; 255,067,903 entries per profile). The row names match after `CreateSeuratObject`'s replacement of `_` by `-`. |
| … and its clustering | **Yes, 10 of 10 in the production profile** (every metadata column, the level files, `cluster_ids`). In the portable profile the clusters are identical, while the silhouette widths (10) and purities (3) differ in the last bits, as in Steps 2–5 (Part C's floor). |
| SoupX's files the same under both kernels | **Yes, 14 of 14** (10 direct, 2 force, 2 cells): SoupX uses no BLAS. |
| R's memory and time | **Measured** ([below](#memory-and-time)). |
| Fixtures in the manifest | **Yes**: every run, export, probe, comparison and log. |

### The tier-P runs

| Run | Cells | Markers (tf-idf; used) | Estimates used | `rho` | Warnings | Stored zeros after rounding |
|---|---|---|---|---|---|---|
| tenx_SRR18256555 | 3,108 | 2,797; 100 | 997 | 0.031 | – | 74,901 |
| emptydrops_10xmousebrain | 12,289 | 2,247; 100 | 519 | 0.011 | – | 408,167 |
| emptydrops_sscovelli | 79,409 | 12,117; 100 | 2,085 | 0.050 | – | 3,602,702 |
| tenx_amellifera | 29,235 | 1,131; 2 | 1 | 0.279 | fewer than 10 markers; fewer than 10 estimates | 20,581,071 |
| tenx_ghirsutum2 | 6,777 | 17,296; 100 | 1,216 | 0.250 | – | 4,766,048 |
| tenx_ghirsutum1 | 6,821 | 12,788; 100 | 1,078 | 0.498 | above 0.3 | 7,193,627 |
| emptydrops_sc109 | 1,122 | 1,563; 29 | 85 | 0.012 | – | 119,527 |
| emptydrops_chickenamygdala | 47,621 | 1,205; 100 | 900 | 0.341 | above 0.3 | 7,647,404 |

Tier T: `rho` 0.053 (`tenx_test`) and 0.016 (`emptydrops_test`), both with SoupX's two low-marker warnings.

### Collation

`factor(rownames(toc))` sorts the genes by the locale's collation, and so does `order(gene, −tfidf)`. Each instrumented run reran SoupX under `LC_COLLATE` C and en_US.UTF-8:
- **Gene order:** the factor's gene order differs between the two on 8 of the 10 runs.
- **What stays the same:** the markers used, `rho`, and both count matrices are the same under both on all 10.
- **What changes:** only `markers.tsv`'s row order (`fit$markersUsed`, where ties in tf-idf fall in the genes' order), and only on `emptydrops_sscovelli`.
- **For the port:** its `markers.tsv` must follow en_US.UTF-8, the production locale. It must never fall back to C. (M42 found that R compares en_US.UTF-8 strings through ICU 78.3's root collator, not glibc's `strcoll` as written here first: [below](#m42-the-licence-routes-groundwork-and-s0).)

### Memory and time

The production direct runs, one CPU. R's time per phase:
- **reading:** the two matrices and the base object;
- **SoupX:** `autoEstCont`, plus `adjustCounts` twice, unrounded and rounded, as the reference writes both;
- **writing:** the plain files, the `%.17g` unrounded counts among them;
- **the chain:** with RunUMAP.

| Run | Read s | SoupX s (`autoEstCont`; rounded `adjustCounts`) | Write s | Chain s | Peak to SoupX's end, GiB | Peak, GiB |
|---|---|---|---|---|---|---|
| tenx_SRR18256555 | 12.5 | 14.5 (3.8; 5.0) | 24.6 | 46.7 | 1.64 | 2.99 |
| emptydrops_10xmousebrain | 70.8 | 143.1 (12.8; 64.6) | 392.5 | 358.8 | 8.91 | 14.74 |
| emptydrops_sscovelli | 108.6 | 265.4 (22.1; 107.3) | 564.6 | 773.3 | 12.35 | 62.68 |
| tenx_amellifera | 140.1 | 301.6 (15.7; 144.7) | 631.6 | 465.0 | 15.54 | 19.46 |
| tenx_ghirsutum2 | 76.9 | 143.3 (23.0; 61.6) | 180.3 | 154.3 | 6.30 | 14.93 |
| tenx_ghirsutum1 | 64.5 | 121.7 (18.8; 51.2) | 135.4 | 125.0 | 5.17 | 14.09 |
| emptydrops_sc109 | 44.8 | 30.3 (4.4; 14.0) | 75.3 | 67.9 | 3.33 | 3.93 |
| emptydrops_chickenamygdala | 54.0 | 85.6 (10.0; 38.4) | 168.4 | 442.4 | 5.59 | 35.70 |

- **`adjustCounts` dominates SoupX's own time:** `alloc` runs once per gene and cluster in `expandClusters`, 168,045 to 899,480 calls on tier P.
- **R's peak:** up to SoupX's end it comes from the raw matrix held whole and `adjustCounts`' copies (15.5 GiB on `tenx_amellifera`, the largest raw matrix). The whole run's peak comes from the chain (62.7 GiB on `sscovelli`).
- **The workflow's jobs** peaked at 1.5–62.1 GiB (`soupx_panel.tsv`).

## M42: the licence route's groundwork and S0

M42 prepares the GPL-2-only `scrust-soupx` (G-1) and ports SoupX's primitives (S0; PLAN G5, G6). The user consented, as copyright holder, to the new licences on 2026-12-17, and approved the plan the same day. No new R reference runs: the vectors read no `.rds`.

### The crate split

| Crate | Licence | What it holds |
|---|---|---|
| `nmath` (new) | GPL-2.0-or-later | the 13 `rcompat` modules ported from R's own code (GPL-2 \| GPL-3) or glibc's, or written here: `rng`, `normal`, `libm`, `summary`, `arith`, `ldouble`, `order`, `padjust`, `quantile`, `gamma`, `nbinom`, `toms708`, `binom`; and S0's additions |
| `rcollate` (new) | GPL-2.0-or-later | R's `Scollate` over ICU 78.3 |
| `scio` | GPL-2.0-or-later (was GPL-3.0-only) | scRust's own I/O, R's `make.unique`, Seurat's feature naming (MIT) |
| `rcompat` | GPL-3.0-only AND AGPL-3.0-only (unchanged) | the rest (dqrng, MCMCprecision, libstdc++'s random numbers, OpenBLAS and the other ports); it re-exports `nmath`, so every `rcompat::` path still works and no other crate changed |

`crates/rcollate/tests/licences.rs` reads every workspace crate's licence and follows the normal dependencies of the crates `scrust-soupx` builds on. These are `nmath`, `rcollate` and `scio` now, and `soupx` and `scrust-soupx` once they exist. The test fails if any of them reaches a licence other than GPL-2.0-or-later, GPL-2.0-only or MIT. The workspace has no crate from outside the repository. The GPL-2's text is in `third_party/licenses/GPL-2.0.txt`.

### S0

| Check | Cases | Result |
|---|---|---|
| R 4.5.3's vectors ([`s0_vectors.R`](../../validation/R/s0_vectors.R), [`m42_vectors.sbatch`](../../validation/slurm/m42_vectors.sbatch); `crates/nmath/tests/s0_vectors.rs`): `dgamma`, `pgamma`, `ppois`, `qgamma`, `pnorm`, `dbinom`, `dhyper` and `phyper`, `which.max`, `rbinom` with `.Random.seed` after each case | 46,025 | **exact** |
| M41's ten instrumented runs, every stage recomputed from its inputs (`crates/nmath/tests/s0_soupx.rs`): `estimateNonExpressingCells`' `ppois` and BH; `autoEstCont`'s `pp`, `qq`, the `qgamma` intervals, the grid, the posterior and its `which.max`; `quickMarkers`' `phyper` q-values | 39,351,052 values | **exact** |
| Collation: R's `levels(factor())` of every feature name `Read10X` gives, on the 62 runs (`crates/rcollate/tests/s0_collation.rs`) | 2,297,584 names | **identical** |

What M42 ported, each statement by statement (NOTICE has the list):
- `pnorm`;
- the gamma and Poisson family: `ebd0` with its table, generated from the C source's `float` literals, `dpois_raw`, `dgamma`, `pgamma` with every helper, `ppois`, `qchisq_appr` and `qgamma` with R's Newton steps;
- `pow1p`, `dbinom_raw`, `dhyper`, and `phyper` with `pdhyper`'s long-double sum (through the x87 emulation);
- `rbinom` (inversion and BTPE, nmath's static state);
- `which.max`.

### Collation, corrected

Part G assumed that R sorts strings with glibc's `strcoll`. R built with ICU, as the workflow's R is (`capabilities("ICU")`), compares through an ICU collator instead, unless `LC_ALL` or `LC_COLLATE` is C. On its first comparison R sets ICU's default locale from `LC_COLLATE`. Under en_US.UTF-8 that collator uses ICU 78.3's root rules (`icuGetCollate("actual")` is `"root"`).

So M41's probe compared C with ICU root, not with glibc's en_US. Its finding stands: C changes only `markers.tsv`'s order, on one of ten runs.

The user chose on 2026-12-17 to link the same library ("Link ICU 78.3"):
- `envs/rust-dev.yml` and its pin file add the R env's exact ICU build (`icu=78.3=py310h44b86e0_2`);
- `rcollate` calls `uloc_setDefault` and `ucol_open(NULL)` as R does, then compares the strings' UTF-8 with `ucol_strcollUTF8`;
- ties fall back to position, as R's `order()` breaks them.

The `scrust` binary does not link ICU; only `scrust-soupx` will.

### Tests

`cargo test --workspace` in debug and release, with the S0 tests on R's own data required (`SCRUST_S0_RUNS=all`; [`m42_cargo_tests.sbatch`](../../validation/slurm/m42_cargo_tests.sbatch)): **430 passed, 0 failed, 5 ignored, 0 warnings** in each profile (job 3325950; 414 before M42). The committed fixtures grow by 0.57 MB (`tests/fixtures/nmath/`, gzipped), to about 20.0 MB.

## M43: the soup profile and the contamination estimate (S1–S2)

M43 starts the port: the crate `soupx` (GPL-2.0-only, G-1, linking only `nmath`, `rcollate` and `scio`; `crates/rcollate/tests/licences.rs` checks it). It holds SoupX's estimation, as the workflow calls it:
- [`profile.rs`](../../crates/soupx/src/profile.rs): the soup profile (`estimateSoup`, droplets with 0 < total < 100), streamed from the raw matrix. Each droplet's entries are kept only until its total is known, so the raw matrix is never held whole.
- [`markers.rs`](../../crates/soupx/src/markers.rs): `quickMarkers`, with the genes and clusters in R's collation through `rcollate`, then `autoEstCont`'s marker filter (`order` by gene, then `−tfidf`, then position, as R's `listgreater` orders).
- [`estimate.rs`](../../crates/soupx/src/estimate.rs) runs `autoEstCont`:
  - the cluster sums and the soup cut (`quantile`);
  - `estimateNonExpressingCells`;
  - the estimates (`ppois`, BH, `qgamma`'s intervals);
  - the posterior over the grid, `which.max` and the half-maximum range;
  - `setContaminationFraction` (the stops, warnings and messages, `forceAccept`);
  - the workflow's fallback: `autoEstCont` again with `forceAccept = TRUE` after any error, with `soupx.R`'s message.

Messages and warnings are kept in the order R emits them, and a `stop` returns R's text as an error. The correction (`adjustCounts`), the command and the outputs' files are M44's.

| Check (`crates/soupx/tests/s12_runs.rs`) | Runs | Result |
|---|---|---|
| Against M41's instrumented runs: the streamed soup profile; `quickMarkers`' factor levels and tables (`nObs`, tf, ntf, idf, score, q-values, the second best and its name) and its table; `soupMin` and the targets; `estimateNonExpressingCells`' `cnts`, `exp`, p-values before and after BH, the clusters' minima and the cells' flags; `ute`, `expCnts`, `obsCnts`, `pp`, `qq`, `rhos`, `rhoIdx`; the posterior, prior and window; every output (`soup_profile.tsv`, `markers.tsv`, `estimates.tsv`, `posterior.tsv`, `metadata.tsv`), `rhoFWHM`, and the messages and warnings in order | 10 (T and P) | **exact** (139,111,362 checks) |
| Tier T's `forceAccept` runs: the first attempt's stop ("Extremely high contamination estimated (0.6)…"), the fallback's messages, `rho` 0.6 | 2 | **exact** (16,674 checks) |
| In CI, from the committed fixtures (`tests/fixtures/soupx/`: the filtered counts, the base labels, R's soup profile, and R's outputs of the direct and the force runs) | 2 × 2 | **exact** (33,348 checks) |

Every `rho` matches the workflow's log: from 0.011 (`emptydrops_10xmousebrain`) to 0.498 (`tenx_ghirsutum1`), and 0.279 from `tenx_amellifera`'s single estimate. The committed fixtures grow by 0.61 MB, with the references gzipped by M40's rule.

`cargo test --workspace` in debug and release, with the tests on R's own data required (`SCRUST_S0_RUNS=all SCRUST_S12_RUNS=all`; [`m43_cargo_tests.sbatch`](../../validation/slurm/m43_cargo_tests.sbatch), job 3492073): **433 passed, 0 failed, 5 ignored, 0 warnings** in each profile.

## M44: the correction and the command (S3)

M44 adds the rest of SoupX's call and the program:
- **`adjust.rs`:** `adjustCounts`:
  - through the clusters: the cluster sums with their `nUMIs` and `rho` (long-double `sum`s), the subtraction at cluster level with `alloc`, and each cluster's soup spread over its cells' entries by `expandClusters`;
  - cell by cell, as with `clusters = FALSE`;
  - the rounding: `floor` plus `rbinom` from the stream `set.seed` left, over the stored entries in column order.
- **`run.rs`:** the library entry point (A3), from the counts, the soup profile and the clusters in memory to every output in memory.
- **`output.rs`:** the tables as the reference script writes them, and the two 10x directories (decision G-2: `corrected_unrounded/` and `corrected/`).
- **The command:** `scrust-soupx`, a separate GPL-2.0-only crate. It is a thin read–call–write layer with its own small helpers, never `scrust`'s GPL-3 code. It reads the raw matrix as a stream and needs a cluster for every cell.
- **`scrust-soupx validate`:** checks an output directory against an R run (the tables byte for byte, both 10x directories entry for entry) and against a saved object's counts.
- **The output manifest:** `docs/output_manifest.md` adds the roles of the unrounded corrected counts and of SoupX's tables.

| Check | Runs | Result |
|---|---|---|
| M41's direct runs, the file route (`crates/soupx/tests/s3_runs.rs`): every table byte for byte, `corrected_unrounded/` and `corrected/` entry for entry, `.Random.seed` after the rounding | 10 × 2 profiles | **exact** (510,135,886 checks per profile) |
| M41's instrumented runs: each cluster's `nUMIs` and `rho`, the cluster level's corrected sums, each cell's soup, and the above | 10 | **exact** (768,971,127 checks) |
| Tier T's `forceAccept` and cell-level runs, both profiles | 4 × 2 | **exact** (1,023,260 checks) |
| The command on T and P ([`m44_tiers.sbatch`](../../validation/slurm/m44_tiers.sbatch), `scrust-soupx-3274b28`): `validate` against the direct runs, and `corrected/` against the saved objects' RNA counts | 10 | **identical** |
| The same runs at 8 and at 1 thread | 10 | **identical** files |
| In CI (tier T, committed fixtures): the tables byte for byte and the counts' and the stream's SHA-256 as R recorded them (`s3_tier_t.rs`); the command's files equal to the in-process route's, at 1 and 3 threads; `validate`; the refusals (`crates/scrust-soupx/tests/cli.rs`) | 2 | **exact** |

The command on tier P, against R's direct run. R's time is from reading through SoupX, before its writing and chain (M41).

| Run | Cells | `rho` | scrust-soupx: 8 threads, 1 thread | Peak (port) | R: read + SoupX; peak to SoupX's end |
|---|---|---|---|---|---|
| tenx_SRR18256555 | 3,108 | 0.031 | 3.3 s, 8.0 s | 0.30 GiB | 27 s; 1.64 GiB |
| emptydrops_10xmousebrain | 12,289 | 0.011 | 28 s, 99 s | 2.15 GiB | 214 s; 8.91 GiB |
| emptydrops_sscovelli | 79,409 | 0.050 | 52 s, 166 s | 3.53 GiB | 374 s; 12.35 GiB |
| tenx_amellifera | 29,235 | 0.279 | 63 s, 191 s | 3.73 GiB | 442 s; 15.54 GiB |
| tenx_ghirsutum2 | 6,777 | 0.250 | 25 s, 58 s | 1.39 GiB | 220 s; 6.30 GiB |
| tenx_ghirsutum1 | 6,821 | 0.498 | 19 s, 42 s | 1.10 GiB | 186 s; 5.17 GiB |
| emptydrops_sc109 | 1,122 | 0.012 | 10 s, 24 s | 0.57 GiB | 75 s; 3.33 GiB |
| emptydrops_chickenamygdala | 47,621 | 0.341 | 17 s, 52 s | 1.30 GiB | 140 s; 5.59 GiB |

**How these were measured:**
- The port's times include writing both 10x directories.
- R's SoupX time includes two `adjustCounts` calls, the reference's unrounded one and the workflow's rounded one.
- A proper benchmark with the harness's method is M46's.

**Explicit zeros:** the corrected counts keep the input's stored pattern, explicit zeros included (from 809 on `emptydrops_test` to 20.6 million on `tenx_amellifera`), as the saved objects do.

`cargo test --workspace` in debug and release, with the tests on R's own data required (`SCRUST_S0_RUNS=all SCRUST_S12_RUNS=all`; [`m44_cargo_tests.sbatch`](../../validation/slurm/m44_cargo_tests.sbatch), job 3523189): **439 passed, 0 failed, 5 ignored, 0 warnings** in each profile (433 before M44).

**What comes next:** clustering the corrected counts (`--cluster`) and clustering on the fly are M45's.

## M45: the clustering chain

M45 adds the clustering chain (PLAN C3h) to `scrust-soupx`, in its two places (G3):

- **Clustering on the fly** (without `--clusters`). The cells are first clustered as the workflow's `tenx2seuratrds.R` and `emptydrops.R` clustered the base objects whose `Idents` `soupx.R` takes: `scrust cluster --counts <counts> --preset workflow --percent-mt --stats none`, into `clusters/`. SoupX then reads the labels from `clusters/seurat_clusters.tsv`. The scores are computed only if a `--cluster-params` file sets `stats`.
- **`--cluster`** (with `--cluster-export`, `--cluster-preset`, `--cluster-params`, `--cluster-metadata`, `--mt-genes`). The corrected cells are clustered as `soupx.R` clusters them before saving: `scrust cluster --counts <out>/corrected --preset workflow --percent-mt [--export]`, into `corrected_clusters/`.

**Separate programs (licence route (a)).** SoupX's port is GPL-2-only and the clustering crates are GPL-3, so `scrust-soupx` cannot link them. It runs `scrust cluster` as a separate program and the two share only files (an aggregate). A3's in-memory hand-off bends here, as G3 planned. `scrust` is found next to `scrust-soupx`, else on `PATH`, or given by `--scrust`. The summary records its path, version and SHA-256 and the exact arguments of each call. Both directories are nested outputs: `scrust cluster`'s own files, `summary.json` and manifest, listed by the parent's manifest with the role `nested_output`. Clustering on the fly runs before `scrust-soupx` reads anything, and `--cluster` after it has written `corrected/` and freed its data, so the programs' peaks do not add up.

### Outcome

All checks hold on tiers T and P (10 runs) in both profiles ([`m45_cluster.sbatch`](../../validation/slurm/m45_cluster.sbatch), `scrust-soupx-18403aa` with `scrust-18403aa`; arrays 3602327 production and 3602349 portable; `data/soupx/m45/<profile>/<run>/`):

| Check | Production | Portable |
|---|---|---|
| (a) `--cluster` against the two-command route (`scrust-soupx --clusters`, then `scrust cluster`), with and without the export; every manifest, the nested ones included | 10 of 10 identical | 10 of 10 identical |
| (f) clustering on the fly: SoupX's files against the run given the base labels; `clusters/` against `scrust cluster --stats none`'s output | 10 of 10 identical | 10 of 10 identical |
| (r) `corrected_clusters/` against M41's direct R run of the same profile: labels and levels, silhouette widths, purities, the RNA (`percent.mt` included) and SCT columns | 10 of 10 identical | 10 of 10 identical |
| (b) `corrected_clusters/` against the saved object (and, on P, the numbers the workflow's job logged) | 10 of 10 identical | clusters identical; silhouette widths differ in the last bits on all 10, purities on 1–2 cells of 3 runs |
| clustering on the fly against the base objects' labels | 10 of 10 identical | 10 of 10 identical |

The portable profile's differences from the saved objects are Part C's floor: the saved objects were made under the production kernel, and the port equals R's own portable runs (r).

**Memory and time** (production profile, 8 threads; GiB, wall time). "Both" is `scrust-soupx` with clustering on the fly and `--cluster`, the three programs in turn. Its peak is the largest program's:

| Run | Both: peak, time | `scrust-soupx` alone | on the fly (`scrust cluster`) | `--cluster` (`scrust cluster`) |
|---|---|---|---|---|
| tenx_test | 0.05, 0.8 s | 0.03, 0.2 s | 0.04, 0.3 s | 0.05, 0.3 s |
| emptydrops_test | 0.05, 0.7 s | 0.03, 0.2 s | 0.05, 0.2 s | 0.05, 0.2 s |
| tenx_SRR18256555 | 0.30, 9 s | 0.30, 3 s | 0.18, 3 s | 0.18, 3 s |
| emptydrops_10xmousebrain | 2.15, 63 s | 2.15, 28 s | 1.44, 15 s | 1.45, 17 s |
| emptydrops_sscovelli | 3.52, 195 s | 3.53, 44 s | 3.16, 68 s | 3.16, 80 s |
| tenx_amellifera | 3.73, 122 s | 3.72, 62 s | 2.67, 27 s | 2.67, 29 s |
| tenx_ghirsutum2 | 1.39, 57 s | 1.39, 52 s | 0.72, 41 s | 0.72, 44 s |
| tenx_ghirsutum1 | 1.10, 45 s | 1.10, 19 s | 0.56, 10 s | 0.56, 11 s |
| emptydrops_sc109 | 0.57, 18 s | 0.57, 11 s | 0.31, 4 s | 0.31, 4 s |
| emptydrops_chickenamygdala | 1.71, 107 s | 1.30, 16 s | 1.70, 40 s | 1.70, 46 s |

**`cargo test`** ([`crates/scrust-soupx/tests/cluster.rs`](../../crates/scrust-soupx/tests/cluster.rs), tier T from the committed fixtures, with the `scrust` that `cargo test --workspace` builds next to `scrust-soupx`):
- (a) and (f), with and without the export;
- the manifests;
- the base labels, under the fixtures' kernel;
- the refusals.

`cargo test --workspace` in debug and release, with the tests on R's own data required ([`m45_cargo_tests.sbatch`](../../validation/slurm/m45_cargo_tests.sbatch), job 3602354): **441 passed, 0 failed, 5 ignored, 0 warnings** in each profile (439 before M45).

**What comes next:** the full panel of 60, the benchmark and the guide are M46's.
