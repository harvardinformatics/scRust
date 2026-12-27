# scRust

Rust reimplementations of single-cell RNA-seq tools, aimed at using less memory and running faster.

Each reimplementation is validated against the original tool's outputs, exactly or near-exactly, before it is offered as a replacement in the scRNA-seq preprocessing workflow.

**Planned tools, in order:**
1. DoubletFinder
2. a Seurat-compatible clustering chain
3. scDblFinder
4. emptyDrops
5. decontX
6. SoupX
7. CellBender

**Status:** Step 1, DoubletFinder, is complete through milestone M7. `scrust doubletfinder` runs DoubletFinder 2.0.6 as the workflow calls it, from a 10x counts directory and the cluster labels, every stage in Rust. It writes all of DoubletFinder's outputs. In addition, it writes the singlets' counts as a new 10x directory. It reproduces R bit for bit, under R's OpenBLAS kernel ([docs/validation/doubletfinder.md](docs/validation/doubletfinder.md)):

- **Instrumented R runs (24):** every stage, every random-number checkpoint and every scalar identical.
- **Direct R runs (23):** every output file identical.
- **Saved workflow outputs:** identical for all ten objects (the five test objects and five production objects). That covers the doublet set, the kept cells' pANN, pK and nExp, and, from M6b, the singlets' counts: every stored entry of the saved object's RNA counts.
- **The full panel (M7):** identical for all 150 production objects of the workflow, the same checks against each saved output, on the CPU type of each workflow job ([docs/validation/doubletfinder_m7.md](docs/validation/doubletfinder_m7.md)). That is 1,350 of 1,350 checks and 3.3 billion values, none differing, with a peak of at most 6.6 GiB on 8 threads, where the workflow's jobs peaked at up to 137 GiB.

On the largest object, soupx_emptydrops_sscovelli (79,409 cells), it takes 7 minutes 12 s on one thread and 54 s on 32, in 4.4–4.5 GiB. Writing `singlets/` is 34 s and 10 s of that. R's direct run takes 36 minutes and 127 GiB.

The steps:

- **M0:** the Cargo workspace, environments and validation skeleton.
- **M1b:** the upstream sources ([`third_party/`](third_party/README.md)).
- **M1:** `rcompat`, R's random numbers and arithmetic semantics, bit for bit.
- **M2:** the R reference data: exports, direct and instrumented reference runs, the R-vs-R floor ([doubletfinder_m2.md](docs/validation/doubletfinder_m2.md)).
- **M3:** the DoubletFinder core after PCA, without the N x N distance matrix ([doubletfinder_m3.md](docs/validation/doubletfinder_m3.md)).
- **M4:** SCTransform v2 ([doubletfinder_m4.md](docs/validation/doubletfinder_m4.md)).
- **M5:** RunPCA with irlba ([doubletfinder_m5.md](docs/validation/doubletfinder_m5.md)).
- **M6:** the whole tool ([doubletfinder.md](docs/validation/doubletfinder.md)).
- **M6b:** the singlets' counts as a new 10x directory, `singlets/` ([doubletfinder.md](docs/validation/doubletfinder.md#m6b-the-singlets-counts)).
- **M7:** the full panel, all 150 production objects against their saved workflow outputs ([doubletfinder_m7.md](docs/validation/doubletfinder_m7.md)).

**Step 2, the clustering chain** ([docs/PLAN.md](docs/PLAN.md) A7b and Part C), is under way: M8 (the R reference data), M9 (Annoy and the SNN graph), M10 (FindClusters), M11 (the chain end to end), M12 (neighbourhood purity), M13 (SCTransform's corrected counts and the export), M14 (the loaders), M15 (clustering on the fly), M15b (SCTransform's `vars.to.regress` and the workflow's `percent.mt`) and M14b (the user guide) are done. `scrust cluster --counts <10x dir> --preset workflow` runs the workflow's chain, SCTransform, RunPCA, FindNeighbors, FindClusters, the silhouette widths and the neighbourhood purities, and reproduces R bit for bit under R's OpenBLAS kernel on all 27 test and 7 production objects ([docs/validation/clustering.md](docs/validation/clustering.md)). Purity's search is exhaustive; where R's KMKNN search could treat a pair differently (on an object with an odd number of cells, the median cell and its 50th neighbour, which lie on the radius), the pair is reported. `scrust cluster --export` adds the export: the input counts, SCTransform's corrected counts and their log1p, and the per-cell metadata, as plain files that no 10x reader takes for raw counts, each listed with its role and scale in `summary.json`'s manifest ([docs/output_manifest.md](docs/output_manifest.md)). The loaders in `loaders/` build Seurat and SingleCellExperiment objects (R) and AnnData objects (Python) from any scrust output, each matrix in a slot meant for its scale, and reproduce the workflow's saved objects (M14). The chain is one library entry point (M15), which `scrust doubletfinder` also calls: given no cluster labels, it clusters its input in the same process, reproducing the labels the workflow gave all 150 production DoubletFinder inputs and M7's outputs byte for byte, and with `--recluster` it re-clusters the singlets as the workflow's DoubletFinder step does, from memory, reproducing the saved objects' labels, silhouette widths and purities on all 150 ([docs/validation/clustering.md](docs/validation/clustering.md#m15-outcome)). M15b adds SCTransform's `vars.to.regress`, regressing `percent.mt`, the counts' columns or a column of a per-cell table out of `scale.data`, and `percent.mt` by the workflow's pattern or by a list of mitochondrial gene ids; none by default, so every output is as before. With the regression, scrust reproduces R's runs bit for bit under R's kernel on all 134 cases checked, in both profiles ([docs/validation/clustering.md](docs/validation/clustering.md#m15b-outcome)). Substituting `scrust` into the preprocessing workflow is a separate, later change.

**Step 3, scDblFinder** ([docs/PLAN.md](docs/PLAN.md) Part D), is complete: scDblFinder 1.24.10 with the path of xgboost 3.2.0.1 it reaches, as the workflow's `scdblfinder.R` calls it since its fix to pass the raw RNA counts; the workflow's rerun after the fix gives the full panel's references. M18 (the R reference data) is done: direct and instrumented R runs on the test and production objects in both profiles, an xgboost harness, built from the R package's sources, that reproduces R's trees and predictions on every training call, and, after the workflow's rerun, the export of its 150 outputs, which the reference runs reproduce ([docs/validation/scdblfinder.md](docs/validation/scdblfinder.md)). M19 adds to `rcompat` R's `rpois` and `pbinom` (TOMS 708) and libstdc++'s random numbers and number formatting as xgboost uses them, exact against their vectors. M20 ports the front half (the features, the artificial doublets, cxds and the PCA) into `crates/scdblfinder`, exact against R's runs on the test and production objects; M21 adds the kNN features, likewise exact; M22 ports xgboost's training path (`crates/xgboost`) and scDblFinder's cross-validation around it, exact on every training call: every tree, gradient, evaluation and prediction. M23 adds the rounds, the thresholds and the calls, and the command: `scrust scdblfinder --counts <10x dir> --out <dir>` runs the whole call from the counts, through one library entry point, and reproduces R's direct runs byte for byte under R's OpenBLAS kernel on the test and production objects, and the workflow's saved singlets and their counts; `--input-assay sct` runs the call from before the workflow's fix, on SCTransform's corrected counts made in the same process. M24 adds the workflow's re-clustering of the singlets: `--recluster` hands them from memory to the clustering chain, as `scdblfinder.R` does before saving them, into `singlets_clusters/`, which is what `scrust cluster --counts <out>/singlets` writes, byte for byte, and gives the saved objects' labels, levels, silhouette widths and purities (`--recluster-export`, `--recluster-preset`, `--recluster-params` and `--recluster-metadata` as in `scrust doubletfinder`). M25 runs it on all 150 outputs of the workflow's rerun: the doublets, the singlets and their counts, the logged messages and the re-clustering are identical to what the workflow saved, on every object, at a tenth of the jobs' median peak memory. M26 adds its rows to [docs/benchmarks.md](docs/benchmarks.md) (the whole rule in one process: 1.7–4.2× less CPU time than R at one thread, 7.4–31× less memory; xgboost's training, which reproduces production's single-thread sums, sets most of its time) and its page to the user guide ([docs/guide/scdblfinder.md](docs/guide/scdblfinder.md)); the loaders read its calls by scDblFinder's column names.

**Step 4, emptyDrops** ([docs/PLAN.md](docs/PLAN.md) Part E), is complete: DropletUtils 1.30.0's `emptyDrops` as the workflow's `emptydrops.R` calls it, with the called cells' counts as a new 10x directory and their clustering through the chain. Its Monte Carlo p-values (PCG32 seeded from R's stream, Boost's alias sampler) and every other stage use no BLAS, so the port is to be exact on any machine. M27, the reference data, and M28, `rcompat`'s primitives for it (dqrng's seeds, PCG32, Boost's samplers, `p.adjust`, `findInterval`, `rle`), are met, and so are M29, the deterministic stages (the ambient profile and Good–Turing, the log-probabilities, the knee, the FDR and the calls), M30, the Monte Carlo, `scrust emptydrops` (the table, the ambient profile, the called cells' counts in `cells/`) and `scrust validate emptydrops`, exact on tiers T and P, every file identical to R's, and M31, the called cells' clustering in process (`--cluster`, `--cluster-export` with scuttle's logcounts and the saved object's columns, which the loaders now load), identical to the saved objects in the production profile ([docs/validation/emptydrops.md](docs/validation/emptydrops.md)). M32 runs it on all 30 outputs of the workflow's rerun: the called cells, their counts, the clustering and the saved object's logcounts and columns are identical to what the workflow saved, on every sample, at a median eighth of the jobs' peak memory; it adds its rows to [docs/benchmarks.md](docs/benchmarks.md) (the whole rule in one process: 1.8–3.6× less CPU time than R at one thread, 3.8–18× less memory) and its page to the user guide ([docs/guide/emptydrops.md](docs/guide/emptydrops.md)).

**Step 5, decontX** ([docs/PLAN.md](docs/PLAN.md) Part F), is complete: decontX 1.8.0 as the workflow's `decontx.R` calls it (the base object's clusters as `z`, the raw matrix as background), with decontX's own outputs (the contamination, `theta`, `phi`, `eta`, `delta`, the unrounded counts), the workflow's rounded counts as a new 10x directory, and their clustering through the chain. Its EM uses no BLAS, so the decontamination is to be exact on any machine; decontX's UMAP and own clustering, which the workflow never uses, are milestones M37 and M38. Milestones M33–M39 (the four decisions in F3 made by the user on 2026-12-13). M33 is met ([docs/validation/decontx.md](docs/validation/decontx.md)): the R reference data on tiers T and P and the exports of the 60 saved objects; the direct runs reproduce the saved counts and clustering, decontX's EM files are identical under both kernels, and decontX's UMAP takes 29–76% of its time. M34 is met too: `rcompat`'s primitives for it (`rbeta`, MCMCprecision's `fit_dirichlet`, Rcpp's sugar sums) are exact against R's vectors and on all 1,268 `fit_dirichlet` calls of M33's instrumented runs. M35 is met: `scrust decontx` (with the clusters given) reproduces decontX's decontamination bit for bit, every EM iteration of M33's twelve instrumented runs and every output file, and its `decontaminated/` equals the saved objects' counts on tiers T and P. M36 is met: `--cluster` clusters the decontaminated cells in process as the saved objects were clustered, and without `--clusters` the cells are clustered on the fly into the base objects' labels. M37 is met: `--umap` reproduces decontX's UMAP bit for bit in both BLAS profiles. M38 is met: `--own-clusters` (and the fallback when the labels have one cluster) reproduces decontX's own clustering, DBSCAN on its UMAP, and the decontamination on it in both profiles; where decontX 1.8.0 falls back to `kmeans`, which stops in R on sparse counts, the command stops too. M39 runs it on all 60 outputs of the workflow's rerun: the decontaminated counts and their clustering are identical to what the workflow saved, on every run, at a median seventh of the jobs' peak memory; it adds its rows to [docs/benchmarks.md](docs/benchmarks.md) (the whole rule in one process: 1.4–3.7× less CPU time than R at one thread, 3.4–24× less memory) and its page to the user guide ([docs/guide/decontx.md](docs/guide/decontx.md)).

**Between Steps 5 and 6, M40** ([docs/PLAN.md](docs/PLAN.md) A8, [docs/validation/m40.md](docs/validation/m40.md)) changed how scrust writes and reads files, not what it writes: one pool of workers for each `.mtx.gz` (at 32 threads the kernel time of decontX's and emptyDrops' runs falls from up to 1,765 s to at most 8 s), decontX's background summed while the raw matrix streams by (its peak 1.4–3.6× lower), and the larger committed fixtures stored gzipped (32.9 → 19.4 MB). Every output is byte for byte what it was.

**Step 6, SoupX** ([docs/PLAN.md](docs/PLAN.md) Part G), is complete: SoupX 1.6.2 as the workflow's `soupx.R` calls it (`autoEstCont` on the base object's clusters, `adjustCounts` with its random rounding). SoupX is GPL-2-only, so the port is a separate GPL-2-only binary, `scrust-soupx`, while SoupX's author is asked for permission to use it under GPL-3 (G-1, the user's decision of 2026-12-17). M41, the reference data, is met ([docs/validation/soupx.md](docs/validation/soupx.md)): direct R runs on the test and eight production samples reproduce the saved corrected counts in both BLAS profiles and the saved clustering in the production one, SoupX's files are identical under both kernels, instrumented runs dump every stage, and the 60 saved objects are exported. M42 split R's own primitives into GPL-2.0-or-later crates and ported SoupX's (exact against R), M43 the soup profile and the contamination estimate, M44 the correction and the program `scrust-soupx`, whose files equal R's direct runs and the saved corrected counts on the test and production samples, and M45 its clustering (on the fly and `--cluster`), which runs `scrust cluster` as a separate program and gives the saved objects' clustering and the base objects' labels. M46 ran the rule in one command on all 60 outputs of the workflow's rerun: the corrected counts, the clustering and the logged estimates identical to the saved objects and the jobs' logs, in 0.71 h at 8 threads against the jobs' 5.85 h, at a median 13% of their peak memory. Against `soupx.R`, SoupX alone takes 1.6–3.9× less CPU time at one thread and 3.7–8.3× less memory; the whole rule 1.7–3.1× less CPU time and 5.2–20× less memory, and finishes 8.4–11× sooner at 32 threads ([docs/benchmarks.md](docs/benchmarks.md)). The guide has its page ([docs/guide/soupx.md](docs/guide/soupx.md)).

**Step 7, CellBender** ([docs/PLAN.md](docs/PLAN.md) Part H), is planned (M47): CellBender 0.3.2's `remove-background`, a variational autoencoder trained on a GPU, as the workflow's rule `cellbender` runs it. A port on CPUs cannot reproduce it bit for bit; Part H proposes exact checks for its deterministic stages, a floor of CellBender's own variation for the rest, and a go/no-go on speed after M48 (the user's decisions of 2026-12-20): CellBender's own CPU path is 17–34× slower per epoch than its GPU path. M48, the reference data, is met ([docs/validation/cellbender.md](docs/validation/cellbender.md)):
- the production command repeats itself byte for byte, so the instrumented runs' dumps are CellBender's own;
- the floor of CellBender's other seeds is measured;
- `.h5` files are read and written through libhdf5;
- the speed probe P4 puts a Rust epoch on 32 cores at 3.1–4.3× the A100's, and a whole run at about 2× the GPU job.

On the user's decision the port goes ahead, with its speed re-checked in M51. M49 ports the reading, the priors, the trimming, numpy's and torch's CPU streams and the initial weights. They are exact against CellBender on the 9 instrumented samples and the 30 panel samples: 3,435 checks, 0 differing. M50 ports the estimator and the outputs from CellBender's posterior: the noise targets, MCKP, the `.h5` files in PyTables' layout, the metrics, the cell barcodes and count data out. Every file equals CellBender's on the 9 samples and the 30 panel samples: 3,965 checks, 0 differing.

- **User guide**: what each tool reads and writes, every file and column, how to read them in R and Python, and how the tools chain, with schematics: [docs/guide/](docs/guide/README.md)
- Plan and validation framework: [docs/PLAN.md](docs/PLAN.md)
- Working in this repository (AI agents and contributors): [AGENTS.md](AGENTS.md)
- R vs Rust benchmarks (CPU time, peak memory, file I/O), updated with each port: [docs/benchmarks.md](docs/benchmarks.md)
- License: GPL-3.0 ([LICENSE](LICENSE)), except `crates/rcompat/src/dqrng.rs`, ported from dqrng under the AGPL-3.0 ([third_party/licenses/AGPL-3.0.txt](third_party/licenses/AGPL-3.0.txt)). The scrust binary, as a combination, is also subject to the AGPL-3.0's section 13 (source for users over a network). `crates/nmath`, `crates/rcollate` and `crates/scio` are GPL-2.0-or-later ([third_party/licenses/GPL-2.0.txt](third_party/licenses/GPL-2.0.txt)), so that SoupX's port, a separate GPL-2-only program, can link them. Acknowledgements and upstream licenses: [NOTICE](NOTICE)

## Running DoubletFinder

The user guide's page, with every output file and column and how to read each: [docs/guide/doubletfinder.md](docs/guide/doubletfinder.md).

```bash
source env.sh                     # portable profile: OPENBLAS_CORETYPE=Haswell
cargo build --release -p scrust
target/release/scrust doubletfinder --counts <10x dir> --clusters <seurat_clusters.tsv> --out <dir> --threads 8
```

- **Inputs.** `--counts` is a 10x Matrix Market directory (Cell Ranger v3 layout, gzipped or not), such as the one the workflow's emptyDrops step writes. `--clusters` is a TSV with a header and each cell's barcode and cluster label, in the matrix's column order. The factor's level order is read from `--cluster-levels`, or `seurat_clusters_levels.txt` next to the clusters file.
- **No labels?** Leave out `--clusters`, and the input is clustered first, in the same process, by the chain `scrust cluster` runs (`--cluster-preset workflow` by default, `--cluster-params <file.toml>`, `--cluster-stats silhouette,purity` for the scores). The labels go to `clusters/`, in `--clusters`' layout.
- **The workflow's whole step:** `--recluster` then clusters the singlets, from memory, as the workflow's `doubletfinder.R` does before saving them, into `singlets_clusters/`: what `scrust cluster --counts <out>/singlets` writes, byte for byte (`--recluster-export` adds the export, `--recluster-preset` and `--recluster-params` set the parameters).
- **Outputs.**
  - `cells.tsv`: the barcode, pANN and classification of every cell.
  - `sweep_stats.tsv` and `bcmvn.tsv`.
  - `summary.json`: pK, nExp, the column names R writes, timings and peak memory.
  - In addition, `singlets/`: the counts without the doublets, as a new 10x directory (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) that the next tool can read. Each singlet's column is written exactly as stored, and the feature lines are the input's.

  - With clustering on the fly, `clusters/`; with `--recluster`, `singlets_clusters/`. Each is a scrust output of its own (a nested output), with its own `summary.json` holding the clustering's numbers and its own manifest; the run's manifest lists that `summary.json` ([docs/output_manifest.md](docs/output_manifest.md)), and `scrust validate manifest` checks both. The loaders read the run's own files as before, and each nested output on its own (`load_seurat("<out>/singlets_clusters")`, `add_scrust(obj, "<out>/clusters")`).

  `scrust doubletfinder --help` lists the options: seed, PCs, pN, nExp rate, a fixed pK, threads, stage dumps, and the clustering's.
- **Every output of the original, plus count data out.** Each port keeps all of the original tool's outputs and adds none at their expense. Every tool here that processes counts also writes its result as a new 10x directory, so the tools chain on plain files ([docs/PLAN.md](docs/PLAN.md) A3).
- **Thread count.** The results do not depend on it.
- **The OpenBLAS kernel matters.** To reproduce the workflow's saved outputs, which were made on Sapphire Rapids nodes with the kernel OpenBLAS detects, run there with `OPENBLAS_CORETYPE=auto source env.sh` (which leaves the variable unset).

## Running the clustering chain

The user guide's pages: [cluster](docs/guide/cluster.md), [sctransform](docs/guide/sctransform.md), [pca](docs/guide/pca.md), [neighbors](docs/guide/neighbors.md); how the tools chain: [docs/guide/chaining.md](docs/guide/chaining.md).

```bash
source env.sh
target/release/scrust cluster --counts <10x dir> --preset workflow --out <dir> --threads 8
```

- **What it runs:** the workflow's `SCTransform(seed.use = 12345)`, its PCA guard, `RunPCA(seed.use = 12345)`, `FindNeighbors(dims = 1:30)`, `FindClusters(random.seed = 12345)` and bluster's `approxSilhouette` and `neighborPurity`, as Seurat 5.5.1 and bluster 1.20.0 do. Without `--preset workflow`, Seurat's defaults.
- **Outputs:** `seurat_clusters.tsv` (the layout `scrust doubletfinder --clusters` reads) with its levels, `clusters.tsv`, `metadata.tsv` (the counts' columns, the labels, `silhouette_width`, `silhouette_other`, `neighborhood_purity`, `purity_maximum`), `pca/`, `neighbors/` (the kNN lists and both graphs) and `summary.json` (with purity's radius and certificate).
- **Parameters:** every Seurat argument of the chain has a flag, and a TOML file (`--params`) can hold them; `scrust cluster --help` lists them.
- **Regressing out covariates** (M15b; none by default, as the workflow runs now): `--vars-to-regress percent.mt[,nCount_RNA,...]` is SCTransform's `vars.to.regress`, the regression of `scale.data` on per-cell covariates before it is centred, through R's own QR (`lm()` and `qr.resid()`); the covariates are `percent.mt`, `nCount_RNA`, `nFeature_RNA` or a numeric column of `--metadata`. `percent.mt` is Seurat's `PercentageFeatureSet()` of the mitochondrial features: by default the workflow's pattern `"(?i)^mt-"` on Seurat's feature names, which finds them only where the annotation names them `mt-`; `--mt-genes <file>` lists their ids instead (one per line, matched against `features.tsv`'s column 1). `--percent-mt` adds the column to `metadata.tsv` without regressing it. The same options go in `scrust sctransform` and, through their parameter files' `[sctransform]` section, in `scrust doubletfinder`'s clusterings.
- **Staged:** `scrust sctransform`, `scrust pca`, `scrust neighbors`, then `scrust cluster --sct`, `--pca` or `--snn` give the same files, so a sweep over k or the resolution reuses one SCTransform and PCA.
- **The export** (`--export`, from `--counts`): `counts/` (the input, copied byte for byte: the only raw counts), `sct/` with Seurat's SCT layers (`corrected_counts.mtx.gz`, `log1p_corrected_counts.mtx.gz`, `scale_data.npy`, the model), `nCount_SCT` and `nFeature_SCT` in `metadata.tsv`, and a `README.txt` saying how to load each file. None of the normalised files has a name a 10x reader looks for, and each says in its header that it is not raw counts. `scrust sctransform --corrected-counts` writes the SCT part alone; `scrust validate manifest --dir <dir>` checks any output against its manifest.

## Loading scrust's outputs in R and Python

Where each file goes in each object, and where R and Python steps join a scrust route: [docs/guide/chaining.md](docs/guide/chaining.md#where-r-and-python-steps-join).

The loaders read an output through its manifest and put each matrix only into a slot meant for its scale: the raw counts into the raw-count slots, SCTransform's corrected counts, their log1p and the residuals only into slots for normalised data.

- **R** ([loaders/R/scrustio](loaders/R/scrustio/README.md)): `scrustio::load_seurat("<dir>")` gives a Seurat object (the raw counts in the RNA assay, an SCT assay with its SCTModel, the metadata, the PCA, the graphs and the identities, as the workflow's objects hold them), `scrustio::load_sce("<dir>")` a SingleCellExperiment, `scrustio::add_scrust(object, "<dir>")` adds an output's per-cell columns (DoubletFinder's calls, cluster labels) to an object you have. Install with `R CMD INSTALL --library=<library> loaders/R/scrustio`; write `.rds` in one line with `Rscript -e 'scrustio::save_rds("<dir>", "object.rds")'`.
- **Python** ([loaders/python/scrustio](loaders/python/scrustio/README.md)): `scrustio.load_anndata("<dir>")` gives an AnnData (`layers["counts"]`, `X` the log1p corrected counts, `obsm["X_pca"]`, `obsp["sct_snn"]`, ...). Install with `pip install loaders/python/scrustio`; write `.h5ad` in one line with `python -m scrustio h5ad <dir> object.h5ad`.

## Development

Everything stays inside the repository: the conda env in `.envs/rust-dev/` and cargo's caches in `.cargo-home/`, both gitignored. Nothing is installed in the home directory, and there is no rustup.

On Cannon, conda comes from `module load python`. Keep conda's package cache off the home directory: check `conda config --show pkgs_dirs`, and if needed set `CONDA_PKGS_DIRS` to lab storage before creating the env.

```bash
module load python
conda env create -p .envs/rust-dev -f envs/rust-dev.yml
source env.sh
cargo build
cargo test
```

To rebuild the env exactly as solved, use `conda create -p .envs/rust-dev --file envs/rust-dev.linux-64.pin.txt` instead of the `conda env create` line.

- [`envs/rust-dev.yml`](envs/rust-dev.yml): Rust 1.99, the conda GCC as linker, and the exact OpenBLAS and LAPACK builds of the R reference env.
- [`env.sh`](env.sh): activates the env, keeps cargo's caches in the repository, pins OpenBLAS to one thread and to the `Haswell` kernel (override with `OPENBLAS_CORETYPE=<core>`, or `auto` to let OpenBLAS detect the CPU), and keeps user-level R, Perl and Python libraries out.
- [`envs/r-reference/`](envs/r-reference/README.md): the R environment the original tools run in.
- [`.github/workflows/tests.yml`](.github/workflows/tests.yml): CI, `cargo test --workspace` in debug and release on every push, on the committed fixtures (the checks against R's runs in `data/` run on the cluster).
- [`validation/`](validation/): scripts that make reference data, sbatch wrappers, the dataset manifest and the match criteria. Anything that reads `.rds` files runs through sbatch, never on a login node.

| Crate | Contents |
|---|---|
| `rcompat` | R-compatible random numbers and R arithmetic semantics (sampling, `rnorm`, long-double `sum`/`mean`/`var`, `round`, `seq`, `order`, number formatting, R's decimal parser, `fft`, `dnorm`, `approx`), and R's numerical routines that the ports reach (`nlminb`, `optimize`, `uniroot`, `density`, `bw.SJ`, `ksmooth`, quantiles, gamma functions, `dnbinom`, matrixStats), plus a std-only OpenBLAS binding (BLAS, R's `%*%`, LAPACK `dgesdd` as R's `svd()` calls it) |
| `scio` | plain-file I/O: `.npy`, `%.17g` text, TSV, `summary.json`, gzip, 10x Matrix Market directories and plain Matrix Market files, sparse matrices; the output manifest; the types tools hand each other in memory (`Counts`: a count matrix with its barcodes and features; `Factor`: labels with their levels) |
| `sctransform` | SCTransform v2 (sctransform 0.4.3 with glmGamPoi 1.22.0's fitting), as Seurat 5.5.1 runs it |
| `pca` | Seurat's `RunPCA` with irlba 2.4.1 (PrepDR's filter with Seurat's `RowVar`, the Lanczos bidiagonalisation with its restarts and rare branches), its two large products split across threads only where OpenBLAS's kernels keep R's bits |
| `knn` | exact nearest neighbours, memory-bounded |
| `kde` | `KernSmooth::bkde`, `approxfun` and moments |
| `neighbors` | Seurat's `FindNeighbors`: Annoy 1.17.3 as RcppAnnoy 0.0.23 builds and searches it (`Kiss64Random`, the Euclidean, Angular and Manhattan forests, the index file, libstdc++'s heap order), the `SCT_nn` graph and `ComputeSNN`; byte-identical to R's index and graphs |
| `doubletfinder` | DoubletFinder 2.0.6: the whole tool from the counts (the doublets drawn from R's random-number stream, SCTransform, PCA), the sweep, `summarizeSweep`, `find.pK`, nExp and the calls; stage dumps in the instrumented R runs' layout and the comparison with R runs and saved workflow outputs |
| `cluster` | Seurat's `FindClusters` (the modularity optimizer with its Java-style generator, GroupSingletons, the columns and levels), bluster's `approxSilhouette` and `neighborPurity`, and the workflow's whole chain as one library entry point (`cluster_counts`: counts in memory to a complete result; M15), with its parameters, its writer and its comparison with R runs |
| `scrust` | the command-line binary, `scrust <tool> ...`: `doubletfinder` (the whole tool; clustering on the fly and `--recluster`; `--from-stages` runs it on an instrumented R run's embeddings), `sctransform`, `pca`, `neighbors`, `cluster`, `knn`, `validate doubletfinder`, `validate sctransform`, `validate pca`, `validate neighbors` and `validate cluster` (Rust against R), `validate manifest`, and `fingerprint` (CPU, OpenBLAS kernel and threads, glibc) |
