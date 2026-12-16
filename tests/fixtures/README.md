# tests/fixtures

Small fixtures committed to the repository, which `cargo test` checks on every change (docs/PLAN.md A1, A4 and A5b): tier-T data exported from the workflow's test data, and R-generated vectors for `rcompat` (stage S0).

- **Size:** about 20 MB in total at most. Larger fixtures go to `data/` (gitignored) and are listed in `validation/manifest.toml`.
- **Layout:** one directory per crate or tool, for example `rcompat/` (R vectors, M1), `doubletfinder/<object>/` (inputs and stage references for the five test objects, M2) `clustering/` (Step 2's K0 vectors and tier-T references, M8; [its README](clustering/README.md)) and `neighbors/` (the neighbour stage's constructed edge cases, M9; [its README](neighbors/README.md)).
- **Provenance:** every file is listed in `validation/manifest.toml` with its sha256, size, the script that made it, and the env and profile it was made in. Regenerate fixtures from those recipes; never edit them by hand.
- **Profile:** fixtures that depend on BLAS are made in the portable profile (`OPENBLAS_CORETYPE=Haswell`, one thread), so tests can check them exactly on any x86-64 CPU with AVX2 (A5b).
- **From a crate's tests:** `concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/fixtures")`.

## rcompat/

R 4.5.3's results for the `rcompat` crate (stage S0), made by [`validation/R/rcompat_vectors.R`](../../validation/R/rcompat_vectors.R) and checked by `crates/rcompat/tests/r_vectors.rs`. One tab-separated file per family (M1: `unif`, `random_seed`, `random_seed_after`, `sample`, `rnorm`, `qnorm`, `round`, `pow`, `seq_by`, `seq_len`, `order`, `summary`, `format`; M3: `strtod` (`as.numeric()` of strings, R's own parser, including strings it does not round correctly), `fft`, `dnorm`, `approx`); lines starting with `#` name the columns. Doubles are written as their IEEE-754 bit patterns (16 hex digits), so the comparison is bitwise; lists are comma-separated, `-` for an empty one.

emptyDrops' primitives (milestone M28, stage R0) add the `r0_*.tsv` files: from [`validation/R/r0_vectors.R`](../../validation/R/r0_vectors.R) (`r0_seed_vectors`, `r0_p_adjust`, `r0_find_interval`, `r0_rle`, `r0_order2`) and from [`validation/cxx/r0_boost_vectors.sh`](../../validation/cxx/r0_boost_vectors.sh), built from the installed dqrng and BH headers (`r0_convert_seed`, `r0_pcg32`, `r0_uniform_int`, `r0_uniform_01`, `r0_alias`, with each engine's call count), checked by `crates/rcompat/tests/r0_vectors.rs`.

decontX's primitives (milestone M34, stage X0) add the `x0_*.tsv` files, from [`validation/R/x0_vectors.R`](../../validation/R/x0_vectors.R) (run by `validation/slurm/m34_vectors.sbatch`): `x0_rbeta` (with `.Random.seed` after each case), `x0_inv_digamma`, `x0_dirichlet_fp`, `x0_fit_dirichlet` (MCMCprecision 0.4.2, with `fit_dirichlet`'s steps and its restart) and `x0_sums` (Rcpp's sugar and base R's sums), about 0.9 MB in all, checked by `crates/rcompat/tests/x0_vectors.rs`.

## doubletfinder/

The five tier-T objects (the workflow's test data, plan B4), one directory each: `soupx_tenx_test`, `soupx_emptydrops_test`, `decontx_raw_tenx_test`, `decontx_raw_emptydrops_test`, `cellbender_fromraw_test`. Each is a copy of files under `data/doubletfinder/<object>/` (milestone M2; recipes and checks in [`docs/validation/doubletfinder_m2.md`](../../docs/validation/doubletfinder_m2.md)), made in the portable profile:

- `input/`: what DoubletFinder reads, exported by [`export_doubletfinder.R`](../../validation/R/export_doubletfinder.R): `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz` (10x Matrix Market, entries exactly as stored in the object's RNA `counts` layer, **explicit zeros included**: the SoupX objects have them, and sctransform's `min_variance` is `median(umi@x)`, so a reader must keep them), `seurat_clusters.tsv` and `seurat_clusters_levels.txt` (the factor's level order), `export.json`.
- `saved/`: the saved workflow output's compared fields: `cells.tsv` (kept barcodes and their pANN), `doublets.txt` (the doublet set), `saved.json` (column names, pK, nExp).
- `reference/`: the direct run's `cells.tsv` (barcode, pANN, classification for every cell), `sweep_stats.tsv`, `bcmvn.tsv` and `summary.json` (compare its `result` section; the `run` section holds timings, node and job).
- `stages/`: the instrumented run's stage arrays S1–S7 (`.npy`), `index.tsv` (which rows of which file belong to which context and stage), `rng.npy`/`rng.tsv` (`.Random.seed` checkpoints) and `stages.json`. Conventions: [`validation/R/lib/doubletfinder_hooks.R`](../../validation/R/lib/doubletfinder_hooks.R). Not copied, to stay within the size budget (they remain in `data/` and in `index.tsv`): the per-context matrices `S2d_y.<ctx>.npy`, `S2d_scale_data.<ctx>.npy` and `S4_positions.<ctx>.npy`, and `S6_bkde.npy`.

The whole tool is checked on them end to end (milestone M6, `crates/doubletfinder/tests/m6_tier_t.rs` and `crates/scrust/tests/cli.rs`): `scrust doubletfinder` from `input/` must reproduce `reference/` byte for byte (the digest of the final `.Random.seed` included), every array, RNG checkpoint and scalar in `stages/`, and `saved/`. Its `singlets/` (milestone M6b) must be `input/`'s counts restricted to `saved/cells.tsv`'s kept cells, every stored entry as it is, with the input's feature lines. No fixture was added for this. The saved objects' own counts are compared on `data/`, where `export_doubletfinder_singlets.R` exported them.

Doubles in the TSV and JSON files have 17 significant digits, so Rust's `str::parse::<f64>` gives back the exact value; `crates/doubletfinder/tests/m2_fixtures.rs` checks this against the `.npy` copies.

## scdblfinder/

The five tier-T objects' references for `scrust scdblfinder` (milestone M23; [`docs/validation/scdblfinder.md`](../../docs/validation/scdblfinder.md#m23-the-command-and-the-library-entry-point)), whose inputs are the `doubletfinder/<object>/input/` fixtures above (the RNA counts the reference runs read). One directory each:

- `reference/`: R's direct run of the fixed workflow's call (`validation/R/reference_scdblfinder.R`, the RNA route, the portable profile, one CPU; copies of `data/scdblfinder/<object>/runs/direct-portable-c1/`): `cells.tsv`, `table.tsv.gz` (gzipped, `gzip -n -9`, to stay within the size budget), `selected_features.tsv`, `messages.tsv`, and `summary.json` (its `result` section; its fingerprint names the kernel, Haswell).
- `saved/`: the test reference the workflow saved after its fix, as exported (`export_scdblfinder.R`; copies of `data/scdblfinder/<object>/export/testref/saved/`): `cells.tsv` (the singlets and their class) and `doublets.txt`.

`crates/scrust/tests/m23.rs` runs the command on each input and checks the files byte for byte, the threshold and the final `.Random.seed`'s digest, the doublets, the singlets in order, and `singlets/` as the input's counts of the singlets. The PCA's products are OpenBLAS calls, so the test stops unless the kernel in use is Haswell (CI's and env.sh's default).

## emptydrops/

Tier T of `scrust emptydrops` (milestone M30; [`docs/validation/emptydrops.md`](../../docs/validation/emptydrops.md#m30-the-monte-carlo-the-command-and-the-library-entry-point)), in `test/`:

- `input/`: the workflow's test raw matrix (`testdata/raw_feature_bc_matrix/` in the pipeline's checkout, copied unchanged: 2,000 features, 20,000 barcodes, 71,578 entries).
- `reference/`: R's direct run of the workflow's call on it (`validation/R/reference_emptydrops.R`, the portable profile; copies of `data/emptydrops/test/runs/direct-portable-c1/`): `emptydrops.tsv.gz`, `ambient.tsv`, `cells_fdr0.001.txt`, `cells_fdr0.01.txt` and `summary.json` (its `result` section). R's `cells/` is not copied: it is `input/`'s counts of `cells_fdr0.001.txt`'s barcodes, which the test rebuilds.

`crates/scrust/tests/m30.rs` runs the command on `input/` and checks the files byte for byte, the cells at both cuts, `cells/`, the summary's numbers and the digests of `.Random.seed`, the in-memory route and `--threads`. emptyDrops uses no BLAS, so these hold under any kernel.

## decontx/

Tier T of `scrust decontx` (milestone M35; [`docs/validation/decontx.md`](../../docs/validation/decontx.md#m35-the-em-the-command-and-the-library-entry-point)), one directory per run of the workflow's test data, `tenx_test/` and `emptydrops_test/`:

- `labels.tsv`: the base object's clusters (barcode, cluster), copied from M33's export (`data/decontx/<run>/export/base/labels.tsv`);
- `reference/`: R's direct run of the workflow's call (`validation/R/reference_decontx.R`, the portable profile; copies of `data/decontx/<run>/runs/direct-portable-c1/`): `contamination.tsv`, `phi.tsv.gz`, `eta.tsv.gz`, `loglik.txt` and `summary.json` (its `result` section holds the SHA-256 of `decontXcounts`' values, which stands for R's `decontaminated_unrounded/`);
- `reference_own/` (M38): R's run of `decontX(z = NULL)`, decontX's own clustering (`reference_decontx.R --z own`, the portable profile; copies of `data/decontx/<run>/runs/own-portable-c1/`: `contamination.tsv`, `phi.tsv.gz`, `eta.tsv.gz`, `loglik.txt`, `umap.tsv`, `summary.json`), and `z_dbscan.tsv`, DBSCAN's labels at each `eps` (from `instrumented-own-portable-c1/stages/`): the references of `crates/scrust/tests/m38.rs` (`--own-clusters`, kernel-gated: DBSCAN runs on the UMAP) and `crates/decontx/tests/own_stages.rs` (DBSCAN on R's UMAP, any kernel);
- `reference/umap.tsv` (M37): R's decontX UMAP in the same run (the portable profile), the reference of `crates/scrust/tests/m37.rs` (`--umap`; the PCA goes through OpenBLAS, so the test stops unless the kernel is Haswell);
- `reference_nobg/`: the same files from R's run with `background = NULL`, decontX's default, which the workflow never uses (`reference_decontx.R --background none`; copies of `data/decontx/<run>/runs/direct-nobg-portable-c1/`, M35), the reference of `scrust decontx` without `--raw`;
- `tenx_test/filtered/`: the workflow's test filtered matrix (`testdata/filtered_feature_bc_matrix/` in the pipeline's checkout, copied unchanged: 2,000 features, 300 cells).

The other inputs are already committed: the background is `emptydrops/test/input/` (the test raw matrix), `emptydrops_test`'s cells are its columns in `emptydrops/test/reference/cells_fdr0.001.txt` (the workflow's `test_emptydrops_filtered_matrix/`, which the test rebuilds), and the saved objects' RNA counts, which `decontaminated/` must equal, are `doubletfinder/decontx_raw_*_test/input/`. About 0.7 MB in all. `crates/scrust/tests/m35.rs` runs the command and checks the files against R's, the summary's numbers and digests, `decontaminated/` against the saved counts, the in-memory route and `--threads`. decontX's decontamination uses no BLAS, so these hold under any kernel.

## clustering/

Step 2's committed reference data (milestone M8; [`docs/validation/clustering_m8.md`](../../docs/validation/clustering_m8.md)): the K0 vectors of the clustering chain's generators (`k0/`: Seurat's `JavaRandom`, RcppAnnoy's `Kiss64Random`, R's draw in GroupSingletons), and, for seven tier-T objects (the two base objects and the five DoubletFinder inputs, whose counts are the `doubletfinder/` fixtures above), the expected labels and scores of the portable profile and of the saved object and the instrumented optimizer's per-start results; for the two base objects also their counts and the stage references from R's own embeddings (the Annoy index, the neighbours, both graphs, silhouette's and purity's intermediates). Some files are gzipped (`gzip -n -9`) to stay near the size budget. Details in [clustering/README.md](clustering/README.md); the other 20 tier-T objects and the tier-P objects are in `data/clustering/`, listed in `validation/manifest.toml`.

## neighbors/

The neighbour stage's constructed edge cases (milestone M9; [`docs/validation/clustering_m9.md`](../../docs/validation/clustering_m9.md)): 25 inputs that reach Annoy's and FindNeighbors' rare branches, and the size and SHA-256 of every file R wrote for them with each of the three metrics; R's files themselves are in `data/neighbors/edge/`. Details in [neighbors/README.md](neighbors/README.md). The real objects' neighbour references are M8's `clustering/` fixtures.
