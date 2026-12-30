# scRust plan: Rust reimplementations of scRNA-seq tools, starting with DoubletFinder

## Context

scRust (`harvardinformatics/scRust`, checked out at `/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRust`) is a standalone home for Rust reimplementations of single-cell RNA-seq tools. The aim is for each to use less memory, run faster, or ideally both.

**In scope now:** emptyDrops (DropletUtils), SoupX, CellBender, decontX, DoubletFinder and scDblFinder. Downsampling and FindMarkers are out of scope for the time being.

**Acceptance:** a Rust implementation is accepted when it reproduces the original tool's outputs on the reference data, exactly or near-exactly. Only then may it replace the original in the Snakemake preprocessing workflow. That substitution is a separate, later change in the pipeline repo, not part of scRust.

**Why these tools:** memory. In the production run, the workflow jobs around these tools peaked at:
- DoubletFinder 125–137 GiB (it builds a full cell-by-cell distance matrix);
- scDblFinder 86 GiB;
- SoupX 61 GiB, decontX 60 GiB, emptyDrops 57 GiB.

Those peaks include the Seurat processing done in the same jobs, so each tool's own share is measured directly, as part of the reference runs (A4).

**First tool: DoubletFinder.** It has the largest memory problem, and it brings in shared pieces that later tools reuse: R's random-number stream, SCTransform, PCA and nearest neighbours.

**Next: a clustering crate** (A7b) that reproduces Seurat's clustering without Seurat, with the workflow's silhouette and purity scores. All of its parameters can be tuned, for future cluster-parameter optimisation. It also exports SCTransform's normalised data with the counts and per-cell metadata, in a form that can't be mistaken for raw counts, and comes with loaders for Seurat, SingleCellExperiment and AnnData.

**Decisions so far:**
- one repository, organised as a Cargo workspace;
- GPL-3 license, replacing the MIT license the repo was created with, so the GPL-3 R packages can be ported faithfully;
- no Seurat objects: tools read sparse matrices and small tables, and write sparse matrices and tables. R and Python loaders build Seurat, SingleCellExperiment and AnnData objects from those files (C3g);
- validation uses the workflow's test data plus selected production samples;
- Step 2: Annoy is ported to Rust; the full panel is all 840 clustered production objects; normalised data is exported as plain files, with loaders that are part of Step 2. h5ad and `.rds` files come from the loaders (C3f, C3g).

---

## Part A: General framework

### A1. Repository layout

```
scRust/
  Cargo.toml                 workspace
  crates/
    rcompat/                 R-compatible random numbers and R arithmetic semantics (A5)
    scio/                    sparse matrix I/O (10x Matrix Market and HDF5); TSV/JSON/.npy/TOML; stage dumps; kernel-gated grading; the output manifest;
                             the types tools hand each other in memory (Counts, Factor; A3)
    sctransform/             SCTransform v2 port (with glmGamPoi's fitting), and its corrected counts
    pca/                     port of irlba as Seurat calls it
    knn/                     exact nearest neighbours, memory-bounded, parallel over cells (DoubletFinder; purity)
    kde/                     KernSmooth::bkde, approxfun, moments
    doubletfinder/           first tool (library)
    neighbors/               Annoy (RcppAnnoy's Annoy 1.17.3, ported) and Seurat's shared-nearest-neighbour graph
    cluster/                 Seurat's Louvain optimizer (Leiden later); silhouette and purity; the clustering chain (A7b)
    (later) emptydrops/, decontx/, scdblfinder/, cellbender/, soupx/ (separate binary, A6)
    scrust/                  single command-line binary: `scrust <tool> ...`
  loaders/                   R/ and python/: packages that load scrust's outputs into Seurat, SingleCellExperiment, AnnData (C3g)
  validation/
    R/, python/              export scripts and direct reference runs of the original tools
    slurm/                   sbatch wrappers (node guard, hermetic env flags, kernel pinning)
    benchmark/               the R-vs-Rust benchmark's harness (docs/benchmarks.md; moved here in M15)
    docs/                    the user guide's runs, its Mermaid render and its examples' runner (M14b; python/check_docs.py checks the guide)
    manifest.toml            reference datasets: paths, sha256, sizes, provenance, roles
    tolerances.toml          match criterion for each tool, stage and output
  tests/fixtures/            small committed fixtures (test data, RNG vectors); ≤ ~20 MB, the larger ones gzipped (M40)
  data/                      large fixtures, gitignored, listed in manifest.toml
  envs/                      rust-dev.yml; r-reference/ (pinned copy of the workflow's R env spec); loaders-py.yml; docs.yml and docs/ (Node and mermaid-cli, M14b)
  third_party/               fetch_sources.sh; src/ (gitignored): exact upstream sources used as porting references
  docs/                      PLAN.md (this document), validation reports; guide/: the user guide, each command's files and columns and how to read them, how the tools chain, with schematics (M14b)
```

- **Tools:** each tool is a library crate plus a subcommand of one binary, so the repo ships as one conda package.
- **Shared stages are library crates linked into every tool that needs them, never copied.**
  - SCTransform, for example, is `crates/sctransform` with a typed API such as `sctransform::vst(&counts, &SctParams, &mut RRng) -> SctFit`.
  - DoubletFinder calls it 7 times per object (6 sweep values plus the final run) on matrices that exist only inside the tool, so it can't be a separate step that passes files between processes.
  - One implementation, validated once, is inherited by every tool. `SctParams` mirrors R's arguments for callers that use different settings.
  - Each shared stage is also a standalone subcommand (`scrust sctransform`, `scrust pca`) for validation and direct use.
- **One R-compatible random-number generator is passed explicitly** (`&mut RRng`) through every call, like R's single global stream. A function that calls `set.seed` in R reseeds it the same way in Rust.

### A2. Environments and HPC rules

- **Rust toolchain:** comes from `envs/rust-dev.yml`, created as a project-local env. `env.sh` sets `CARGO_HOME` inside the repo (`.cargo-home/`, gitignored), so nothing is written to the home directory or `~/.local`. The env pins:
  - conda-forge `rust` 1.99.x;
  - the exact BLAS builds of the R env, so FFI calls hit the same kernels: `libopenblas 0.3.34 pthreads_hf13c14d_2`, `libblas`/`liblapack 3.11.0-12 *_openblas`.
- **R reference env:** the production env (`/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_`): R 4.5.3, Seurat 5.5.1, sctransform 0.4.3, glmGamPoi 1.22.0, irlba 2.4.1, fields 17.3, DoubletFinder 2.0.6 (commit `1b244d8`), DropletUtils 1.30.0, SoupX 1.6.2, decontX 1.8.0, scDblFinder 1.24.10, xgboost 3.2.0. Copy its spec into `envs/r-reference/` so it can be rebuilt. The CellBender env is added when that tool starts.
- **Loader test envs (C3g):** the R loader is tested in the R reference env, installed into a library inside the repo (`.rlib/`, gitignored), never into the env itself. The Python loader is tested in `envs/loaders-py.yml`, a project-local env (`.envs/loaders-py`), with its solve recorded in `envs/loaders-py.linux-64.pin.txt` as `rust-dev`'s is. M13 created it, with scanpy, for the export's guard test (C3f); M14 extended it with pytest for the Python loader's tests, re-solved it and recorded the new pin (the loader itself is not installed into it: its tests and validation scripts put it on the path).
- **Running R:** always with `env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB` and `PYTHONNOUSERSITE=1`. Anything that reads `.rds` runs through sbatch or srun, never on a login node. sbatch wrappers source the node guard and `--exclude` the two nodes known to lose a Lustre OST.
- **Pipeline repo:** read-only from scRust. Never write there and never run Snakemake there.

### A3. Data formats: no Seurat objects

Each tool's real inputs and outputs are sparse matrices and small per-cell tables:

| Tool | Inputs | Outputs |
|---|---|---|
| emptyDrops | raw matrix; for `--cluster`, the clustering's parameters (and `--mt-genes`, C3j) | per-barcode statistics (`Total`, `LogProb`, `PValue`, `Limited`, `FDR`), the ambient profile, `lower`, `retain` (the knee), the called barcodes, **the called cells' matrix** (`cells/`); with `--cluster`, their clustering, as `scrust cluster` writes it (`cells_clusters/`, C3h; E3) |
| SoupX | raw and filtered matrices, cluster labels | contamination estimate, **corrected matrix** |
| CellBender | raw matrix | cell probabilities, ambient profile, **denoised matrix** |
| decontX | filtered matrix, raw matrix (background), cluster labels (a file, or computed in process: C3h, or decontX's own) | contamination, `theta` and labels per cell, `phi`, `eta`, `delta`, the log-likelihoods and iterations, decontX's unrounded counts (`decontaminated_unrounded/`), its UMAP (with `--umap`), **the decontaminated matrix** (`decontaminated/`, the workflow's rounded counts); with `--cluster`, their clustering (`decontaminated_clusters/`, C3h; F3) |
| DoubletFinder | counts matrix, cluster labels (for the homotypic adjustment), or none: it then clusters its input in process (C3h) | pANN, classification, pK, nExp, sweep table, **the singlets' matrix**; the labels it computed when given none (`clusters/`); with `--recluster`, the singlets' re-clustering, as `scrust cluster` writes it (`singlets_clusters/`); each a nested output (C3f, C3h) |
| Clustering (Seurat chain) | counts matrix, parameters; for SCTransform's `vars.to.regress` (M15b), a list of mitochondrial feature ids and a per-cell table, when the covariates need them (C3j) | cluster labels, silhouette width and neighbourhood purity per cell; `percent.mt` when asked for (C3j); optionally the intermediates (SCTransform, PCA, neighbour graph) for reuse, and an export of SCTransform's normalised data with the counts and metadata (C3f) |
| scDblFinder | counts matrix: the RNA counts (the reference, as the fixed workflow calls it); for the interim check against the outputs saved before the fix, SCTransform's corrected counts computed from them in process (D3) | class, score and the other columns per cell, the whole table with the artificial doublets, the selected features, the threshold, **the singlets' matrix**; with `--recluster`, the singlets' re-clustering (`singlets_clusters/`, C3h) |

- **Every output of the original, and more.** A port keeps all of the original tool's outputs, such as DoubletFinder's per-barcode pANN and classification table and its sweep tables. The 10x count data below is written in addition to them, never instead. Ports expand the original tools' functionality and remove none of it.
- **Count data out (the matrices in bold):** every tool that processes the counts writes its result as new 10x-style count data, whether it keeps cells (the filters: emptyDrops, DoubletFinder, scDblFinder) or changes values (the ambient correctors: SoupX, CellBender, decontX). Their results stay on the raw count scale. The tools then chain on plain files, each reading the last one's directory, with no Seurat object between them. The directory is gzipped 10x Matrix Market (Cell Ranger v3 layout, which Seurat's `Read10X`, `DropletUtils` and scanpy read). It holds the entries exactly as stored, explicit zeros included, with values as `%.17g` writes them, so a correctly rounded reader recovers every double. The input's feature lines are carried over unchanged. DoubletFinder writes `singlets/` from M6b on (B3).
- **Normalised data is the exception.** Data on another scale is never written as 10x count data. That covers SCTransform's corrected counts, their log1p and the residuals.
  - The corrected counts are integers (sctransform's `correct()` rounds them). A tool given them as a 10x directory would take them for raw counts without complaint.
  - Normalised matrices go into the export of C3f instead, next to the original counts and a per-cell metadata table. They are Matrix Market or `.npy` files under names that no 10x reader accepts, each marked with what it holds and how it was made.
  - The loaders (C3g) put them only into slots meant for normalised data.
- **Formats:** count matrices in 10x Matrix Market (and 10x HDF5 later); normalised matrices in Matrix Market or `.npy` under other names; tables as TSV; run metadata (parameters, seed, versions, timings) in `summary.json`. From M13 on, `summary.json` also lists every output file with its role and scale (C3f), in the schema of [`docs/output_manifest.md`](output_manifest.md).
- **In-memory hand-offs** (a standing rule from 2026-11-18). Every tool is built so that a later driver (A7) can run tools one after another in one process, handing each result to the next in memory, with or without writing each step's files:
  - **A library function, no I/O inside:** each tool's crate exposes its whole computation as one function from typed inputs in memory to typed outputs in memory. It opens no files; paths, formats and the manifest belong to the command.
  - **Shared types for what passes between tools:** the count matrix (`scio::CscMatrix`, R's `dgCMatrix` layout) with its barcodes and features, cluster labels with their levels, and per-cell tables. Every tool takes and returns these, so one tool's output is the next one's input, with no conversion and no re-parsing. A type that a new hand-off needs is added to `scio`, not to the tool.
  - **The output value is complete:** it holds everything the command's files hold, the new count data (the matrices in bold above) included. The files are one way of writing it out.
  - **The command is a thin layer:** read the inputs, call the function, write the outputs. Writing is separate from computing, so a driver can skip it, defer it or do it in the background.
  - **Memory:** a function borrows its inputs or takes them by value, so that a chain can free each stage once the next one has what it needs. A chain's peak memory is then its largest step's, not the sum of its steps', but only if the memory a step frees goes back to the system. With glibc it may not: freeing large buffers raises malloc's mmap threshold, and the next step's medium-sized blocks then stay resident on its heaps (M15: up to 16% above DoubletFinder's own peak after clustering on the fly). So a hand-off after a step that freed large buffers calls `scio::memory::settle()`, which fixes the threshold at 128 KiB and returns the free pages (Linux with glibc; a no-op elsewhere), and a command's own path never does.
  - **Validated:** a port's tests show that writing the function's in-memory output gives files byte-identical to the command's. Where one tool feeds another, they show that the in-process route gives the same files as the commands run one after the other, as M15 checks for DoubletFinder and the clustering of its singlets.
  - DoubletFinder and the clustering chain already compute from in-memory matrices inside their commands. M15 made the chain one library entry point, `cluster::chain::cluster_counts` (C3h): `scio::Counts` in, a complete `Clustered` out, written by the same code as every route; `scrust cluster --counts` is now read–call–write, and cargo test shows that writing the in-memory result gives its files. It also ran the first hand-offs between tools in memory: the labels of clustering on the fly to DoubletFinder (`scio::Factor`), and DoubletFinder's singlets to the re-clustering (`scio::Counts`), whose files equal the two commands', byte for byte. DoubletFinder's own library still returns the calls, and the command reads the counts again to make the singlets (M6b: the final run's peak stays down); it is aligned with the rule when the driver needs it. Ports from scDblFinder on are built this way from the start; the earlier tools are aligned with the rule when the driver needs them.
- **Where Seurat appears:**
  - In the workflow, Seurat objects are only containers, plus R's processing after each tool (SCTransform, clustering), which is not part of these tools.
  - Some tool inputs (cluster labels) were made by Seurat upstream; they become plain input files.
  - DoubletFinder internally runs Seurat's SCTransform and PCA. The Rust version reimplements those calculations, but no Seurat object is involved.
  - `.rds` files are read only by the one-time export scripts (A4), and by the comparisons of the loaders' objects with the saved ones (C4).
  - For users, the R loader (C3g) builds Seurat objects from scrust's files. scrust itself never writes one.

### A4. Reference data and validation

**Reference outputs** are what the original tool produces on a given input, captured completely in plain files. They are made by running the tool directly, through a thin script with the workflow's parameters and seeds, in the pinned production env.

**Sources:**

| Tier | What | Committed? | Use |
|---|---|---|---|
| T | The workflow's test data: one small mouse sample (raw 2,000 genes × 20,000 barcodes; 300 cells) plus the test reference outputs in `tests/reference_outputs/` | yes, after export | fast `cargo test`, CI |
| P | A handful of production samples per tool, chosen to cover the size range and size-dependent code paths | no: `data/` plus manifest | scale paths, memory and time benchmarks |
| Full panel | All production samples, compared against the outputs the production run already saved | no | final gate before workflow substitution |

- **Test data is necessary but not sufficient.**
  - It is too small for code paths that switch on only at scale: DoubletFinder's 10,000-cell sweep subsample, SCTransform's 5,000-cell and 2,000-gene sampling (the test data has only 2,000 genes, so gene sampling never runs), and scDblFinder's behaviour on real data sizes (its empty-training case appeared only on the tiny test object).
  - It cannot show memory or time gains.
- **Not every sample needs a new R run.** Production already ran every tool on every sample. Those saved outputs serve as the full-panel references after a one-time export, so the full panel costs only the Rust runs.
- **Direct reference runs are still needed for P and T**, for two reasons:
  - The workflow's saved outputs are incomplete. DoubletFinder and scDblFinder `.rds` files keep only singlets, so the scores of removed cells are gone. Tools' internal statistics are not saved either.
  - Workflow jobs mix the tool with Seurat processing, so their memory and time are not a baseline for the tool itself.
- **Cross-check:** each direct reference run must reproduce the corresponding production (or test-reference) output. That proves the thin script calls the tool exactly as the workflow did.
- **Export:** `validation/R/export_*.R` (run via sbatch) converts workflow artifacts to plain formats:
  - counts as Matrix Market, tables as TSV;
  - dense arrays as `.npy`, written by a ~20-line base-R helper;
  - RNG state checkpoints (`.Random.seed`) as `.npy`.
- **Instrumented runs** dump a tool's internal stages (for DoubletFinder: doublet indices, SCTransform, PCA, neighbours), so differences can be traced to the stage that caused them.
- **Match criteria** (`tolerances.toml`), set per tool, stage and output:
  - `exact`: bitwise or integer equality;
  - `numeric`: relative/absolute tolerance;
  - `agreement`: fraction identical, correlation.

  The R-vs-R floor sets realistic tolerances: the same tool re-run on another CPU type. Earlier work found R bit-identical for the same CPU type and thread count, and about 1e-11 apart in PCA across CPU types.
- **CPU type:** OpenBLAS chooses its kernels by CPU, so each production job's node CPU type is recorded (sacct `NodeList` → node features). Production-profile runs use `--constraint` for the same CPU type. All 150 production DoubletFinder jobs ran on Sapphire Rapids nodes (38 nodes, AVX-512), so validation jobs use `--constraint=sapphirerapids`. M7 records each saved output's job, node and CPU type in `validation/doubletfinder_panel.tsv`.
- **Harness:**
  - Tier-T checks run in `cargo test`.
  - Tier-P and full-panel checks run through `scrust validate <tool> --reference <dir> --candidate <dir>` (sbatch), which writes a markdown and JSON report to `docs/validation/`.
- **Benchmarks:** wall time and peak RSS (from `/usr/bin/time -v` and sacct) for Rust against the direct reference run of the original tool on the same input.

### A5. R-semantics fidelity rules (the `rcompat` crate)

Exact matching depends on copying R's behaviour in these places. Each is unit-tested against R-generated vectors:

- **Random numbers:**
  - Mersenne-Twister, including `set.seed`'s initial scrambling and `unif_rand`'s fixup;
  - `R_unif_index` rejection sampling (sample.kind "Rejection");
  - `sample()` with and without replacement, and weighted sampling without replacement;
  - `rnorm` by inversion (`qnorm5`).
- **Draw counts:** the number of draws each R function consumes (for example irlba's start vector), because later samples continue the same stream.
- **`round()` rounds half to even** (`f64::round_ties_even`). Production logs confirm it: n = 1,122 at pN = 0.2 gave 280 artificial doublets, not 281.
- **`seq(from, to, by)` arithmetic:** `from + i*by`, then `pmin(x, to)`.
- **`order()`:** radix, stable; ties go to the lower index, also with `decreasing = TRUE`.
- **`sum()` and `mean()`:** accumulate in 80-bit long double. Emulate this exactly (for example with the `rustc_apfloat` x87 type). `var` and `sd` are two-pass.
- **Number to string:** R formats with 15 significant digits and chooses between fixed and scientific notation (`5e-04` vs `0.001`). This matters wherever values pass through strings, such as DoubletFinder's pK.
- **Summation order:** follow R's loop order for distances and other reductions; parallelise only across independent units (cells).
- **Powers:** `x^2` is `x*x`. Every other power goes through glibc `pow`, which the Rust binary links at runtime.
- **FFT:** R's `fft` (Singleton's mixed-radix algorithm) is ported as-is wherever an R function uses it, e.g. `bkde` and `density`.
- **BLAS and LAPACK:** R's matrix products go through OpenBLAS 0.3.34, built with `DYNAMIC_ARCH`, so the kernel (and its rounding) is chosen per CPU at runtime. Ports of BLAS-dependent code call that same conda OpenBLAS through FFI (`dgemm_`, `dgemv_`, `dgesdd_`), with the same routines and arguments R uses. So do R's own Fortran routines that call BLAS: LINPACK's QR (`dqrdc2`, `dqrsl`), which `lm()` and `qr.resid()` use, calls `dnrm2_`, `dscal_`, `ddot_` and `daxpy_` from the same library (`libR.so` takes them from `libblas.so.3`), and `rcompat::linpack` calls them too (M15b). OpenBLAS's level-1 kernels load unaligned and peel nothing for alignment, so their results depend on a vector's length and values, not on its address.
- **No FMA:** R and its packages are compiled with `-march=nocona -O2` and use no FMA. Rust never fuses operations implicitly, so plain `f64` code matches.

### A5b. Reproducibility across machines and clusters

**What varies by machine:**
- **OpenBLAS kernel.** OpenBLAS picks its kernel per CPU at runtime, so BLAS-based results change in the last bits from one CPU to another. Measured on a Sapphire Rapids login node: auto-detection chose `SapphireRapids`; forcing `Haswell` changed a matrix-vector product, and forcing `Sandybridge` changed a matrix-matrix product.
- **Thread count.**
- **Host libm.** glibc picks the same FMA variants on any modern x86-64, so this is a minor factor.

**What doesn't vary:** Rust's own arithmetic. There is no implicit FMA and no fast-math, and the parallel work is designed to be deterministic, so it gives identical results on any machine.

**Mechanisms:**
1. **Pin the BLAS kernel and threads.** `env.sh` and every sbatch wrapper set `OPENBLAS_CORETYPE` and `OPENBLAS_NUM_THREADS=1`, for both reference generation and Rust runs. Both envs use the identical OpenBLAS build, so the same machine code runs and results are the same on any CPU that supports that kernel's instruction set. M2 checks this across CPU types.
2. **Two reference profiles.**
   - `portable`, for development and CI: references generated with `OPENBLAS_CORETYPE=Haswell` (AVX2 + FMA, present on essentially all Intel and AMD x86-64 since 2013). They can be regenerated on any cluster, and Rust runs with the same pin.
   - `production`: the kernel production actually used (auto-detected `SapphireRapids`), for comparisons with the saved production outputs, run on Cannon Sapphire Rapids nodes. Forcing that kernel by name on other AVX-512 machines remains to be verified: in the test, `OPENBLAS_CORETYPE=SapphireRapids` reported `Cooperlake`.
3. **Environment fingerprint.** Every reference and every Rust run records:
   - CPU model and OpenBLAS core name (via `openblas_get_corename`);
   - thread count and glibc version;
   - library and package versions.

   The harness runs exact checks only when the BLAS-relevant fields match. Otherwise it switches to tolerance mode (the R-vs-R floor) and says so in the report. A different machine therefore produces neither false failures nor false "exact" claims. Since M11 both validators do this (`scio::grade`): exact when the two runs' recorded OpenBLAS kernels match; otherwise, and whenever a run records none, BLAS-free checks stay exact and BLAS-dependent ones are graded against `[<tool>.floor.kernel]` (`validation/tolerances.toml`). The one exception (M15b): when both runs record the same non-empty `vars.to.regress`, `scrust validate cluster` grades against `[clustering.floor.kernel_regressed]`, R's own differences across kernels measured with the regression, which makes most of `scale.data` kernel-dependent (C3j, C5's K14); every other comparison keeps `[clustering.floor.kernel]`. The tests that compare a BLAS-dependent result with a portable fixture first compare the kernel in use (`openblas_get_corename`) with the fixture's, and stop with both kernels named when they differ (`rcompat::blas::require_fixture_kernel`).
4. **Teacher forcing keeps most tests machine-independent.** Each stage can take the reference's own intermediate as input. Stages without BLAS are then exact on any machine: RNG, sampling, filters, the glmGamPoi Newton fits and `nlminb`, regularisation, distances, ranks, pANN, BC and pK. For DoubletFinder, only S2b (glmGamPoi's Cox–Reid term, a `dgemv`, and `nlminb`, whose PORT routines call `ddot` and `dnrm2`), S2d and S3 depend on BLAS (M11 corrected this: the `nlminb` calls).
5. **Fixtures are recipes.** The manifest stores a sha256 for each portable fixture. Developers on another cluster regenerate the fixtures from the pinned env instead of copying gigabytes; matching checksums prove the environment is identical before any Rust test runs.
6. **Non-x86 machines (ARM, macOS):** stages that use BLAS or libm run in tolerance mode; BLAS-free stages stay exact.
7. **CI:** a GitHub Actions x86-64 runner uses the portable profile with the small committed fixtures. Production-profile tests are `#[ignore]`d and run through sbatch on Cannon.

### A6. Licensing and attribution

- Replace the MIT `LICENSE` with GPL-3.0 (SPDX `GPL-3.0-only`, matching the GPL-3 packages being ported).
- Add a `NOTICE` that credits the original authors and licenses:
  - DoubletFinder (CC0);
  - sctransform, glmGamPoi, irlba, DropletUtils, scDblFinder (GPL-3);
  - decontX/celda and Seurat (MIT);
  - xgboost (Apache-2.0);
  - CellBender (BSD-3-Clause);
  - R (GPL ≥ 2).
- SoupX is GPL-2-only, which is incompatible with GPL-3. It gets its own GPL-2-only binary, `scrust-soupx`, in this repo, while its author is asked for permission to use it under GPL-3 (G-1, decided by the user on 2026-12-17).

### A7. Tools and order

| Order | Tool | Original | Notes |
|---|---|---|---|
| 1 | DoubletFinder | R, DoubletFinder 2.0.6 | Part B. Brings `rcompat`, `sctransform`, `pca`, `knn`, `kde` |
| 2 | Clustering | R, Seurat 5.5.1 (SCTransform → PCA → FindNeighbors → FindClusters); bluster 1.20.0 (silhouette, purity) | A7b. Reuses `sctransform`, `pca` and `knn`; adds `neighbors` and `cluster`. Gives SoupX, decontX and DoubletFinder a Seurat-free source of clusters, supports cluster-parameter optimisation, and exports normalised data with loaders for Seurat, SingleCellExperiment and AnnData |
| 3 | scDblFinder | R, scDblFinder 1.24.10 with xgboost 3.2.0.1 | Part D. Reuses `pca` (irlba), `neighbors` (Annoy) and the chain (C3h). Adds the path of xgboost it reaches (exact trees, logistic loss, cross-validation), which is ported (the user's decision of 2026-12-01, D3), with FFI to the same C++ as the oracle and the fallback. xgboost 3.2 draws from its own `std::mt19937` (seed 0); R's RNG only shuffles its cross-validation folds (D2) |
| 4 | emptyDrops | R, DropletUtils 1.30.0 | Part E. Ambient profile (edgeR's Good–Turing), multinomial log-probabilities, Monte Carlo p-values (PCG32 seeded from R's stream by dqrng, Boost 1.90's alias sampler; E2), the knee (`barcodeRanks`), BH; no BLAS. Reuses `scio` and the chain (C3h) for the called cells' clustering |
| 5 | decontX | R, decontX 1.8.0 | Part F. Variational EM with the raw matrix as background (`rbeta`'s start, MCMCprecision's `fit_dirichlet`; no BLAS). The workflow passes the base object's clusters as `z`, which avoids decontX's DBSCAN but not its UMAP (scater, uwot; computed on every call, used only for its own clustering), and falls back to that clustering when the base object has fewer than two clusters. The port takes clusters from a file, from clustering on the fly (C3h), or from decontX's own clustering (A7b) |
| 6 | SoupX | R, SoupX 1.6.2 | Separate GPL-2 binary. `autoEstCont`, `adjustCounts` with random rounding (`rbinom`) |
| 7 | CellBender | Python/PyTorch | Different in kind: a neural network trained stochastically on GPU, which doesn't reproduce itself exactly across runs. The criterion has to be agreement within its own run-to-run variation. Whether Rust can beat GPU PyTorch on speed needs checking before committing to it |

Tools that take cluster labels (SoupX, decontX, DoubletFinder) accept them as an input file from any source. The clustering crate is one such source, not a hidden dependency. Given no labels, a tool can also cluster its own input in-process, through the same library and parameters as `scrust cluster` (C3h). DoubletFinder gets this in Step 2, the other tools in their own steps.

- Each tool follows the same cycle:
  1. Read the exact code path in the pinned env.
  2. Write the export, direct reference and instrumented scripts.
  3. Port it, as a library under A3's in-memory hand-off rule: one function from typed inputs to typed outputs, with the command a thin layer around it.
  4. Validate stage by stage.
  5. Validate on T, P and the full panel.
  6. Benchmark the port against the workflow's R step by the method of `docs/benchmarks.md` (CPU time, peak memory, the share of each due to reading and writing files, and the input's size), with the harness in `validation/benchmark/` (since M15), and add its rows and update the findings there. This is a standing rule from the first benchmark (2026-11-18) on.
  7. Update the user documentation (M14b): the tool's page of formats and how to read them in [`docs/guide/`](guide/README.md), the chaining page (`docs/guide/chaining.md`) and the schematics, then check them against fresh runs: `validation/slurm/m14b_runs.sbatch` (every command line the guide shows, both profiles), `validation/slurm/m14b_examples.sbatch` (its R, Python and shell examples), `validation/docs/render_mermaid.sh` (its diagrams) and `validation/python/check_docs.py check` (every file, column, role, format, option, command and example the guide names; a new command's page joins its `PAGES` table and its runs `validation/docs/runs.sh`). From M14b on this is a standing rule: every milestone or port that adds or changes a tool, a file or a loader updates those pages and the schematics in the same branch, and re-runs the check.
- The details of each later tool (parameters as the workflow uses them, RNG use, exactness hazards) are researched when that tool starts, as was done for DoubletFinder.
- **A driver after the ports** (the user's decision, 2026-11-18). A driver, `scrust --all`, will run a whole arm of the workflow in one process. It will either keep each step's outputs for inspection, or hand results on in memory and write only the final outputs.
  - It starts once a whole arm runs in Rust, from cell calling through ambient correction and doublets to clustering, so that its design follows the tools' real inputs.
  - Until then, ports come first. The first benchmark (`docs/benchmarks.md`) found each port's own gains (2.1–7.1× less CPU time and 8–40× less memory than R) far larger than what in-memory hand-offs would save (Rust's own file I/O, 5–18% of its CPU time without the export).
  - A3's in-memory rule keeps every port ready for the driver.

### A7b. Clustering crate (after DoubletFinder)

**Independent of DoubletFinder.** DoubletFinder runs only SCTransform and PCA; it never builds a neighbour graph or clusters. The clustering crate calls the same general-purpose `sctransform` and `pca` crates with its own settings. Neither inherits the other's.

**What it reproduces:** the workflow's base clustering (`tenx2seuratrds.R` and the other conversion scripts):
- `SCTransform(seed.use = 12345)`;
- `RunPCA(seed.use = 12345)`, 50 PCs;
- `FindNeighbors(dims = 1:30)`: k = 20, Annoy with 50 trees and Euclidean distance, shared-nearest-neighbour pruning 1/15;
- `FindClusters(random.seed = 12345)`: original Louvain, resolution 0.8, 10 starts, 10 iterations;
- the workflow's own `add_silhouette_to_metadata`: bluster's `approxSilhouette` and `neighborPurity` on PCA dims 1:30;
- the SCT assay that SCTransform leaves: the corrected counts, their log1p and the residuals.

UMAP, which the workflow runs between PCA and the neighbour search, is not needed: it affects nothing downstream (C1).

**New components:**
- `neighbors`: Annoy as RcppAnnoy 0.0.23 builds it (Annoy 1.17.3), ported to Rust (C3a), with Seurat's insertion order and float conversion; Seurat's shared-nearest-neighbour (Jaccard) graph and pruning;
- `cluster`: a port of Seurat's C++ modularity optimizer (Louvain algorithms 1–3) with its Java-style RNG, and Seurat's ordering of cluster IDs; bluster's silhouette and purity. Leiden can follow;
- `sctransform` gains `correct()`, and `knn` gains the exact search that purity makes (C3e);
- an export of the normalised data with the counts and metadata, built so it can't be mistaken for raw counts (C3f), and loaders that read it into Seurat, SingleCellExperiment and AnnData (C3g);
- clustering on the fly: a tool that needs clusters and is given none computes them in-process (C3h).

**decontX's clusters, a requirement of the future decontX port.** decontX's own clustering (UMAP, then DBSCAN) can under-cluster severely, so the port must be able to take predetermined clusters from the clustering crate. It offers three sources:
- (a) `--clusters <file>`, with labels from `scrust cluster` or any other source;
- (b) clustering on the fly, through C3h's library entry point;
- (c) decontX's own clustering, kept because a port never removes an original feature (A3). It comes with the workflow's fallback to it when fewer than two clusters are given, since decontX needs at least two populations when `z` is supplied.

Which source is the default is left to decontX's planning. Today, `decontx.R` already passes the base Seurat object's clusters as `z`, aligned to the filtered matrix's barcodes, and falls back to `z = NULL` when the base object has a single cluster. After Step 2, the labels from `scrust cluster` can already be given to the original R decontX as `z`, read through the R loader or straight from `seurat_clusters.tsv`.

**Built for parameter optimisation:**
- **Every Seurat argument is a parameter, with Seurat's default:**
  - SCTransform: seed, fitting cells, number of variable features, clipping;
  - PCA: number of PCs, seed, weighting by variance;
  - neighbours: dims, k, Annoy trees and metric, pruning;
  - clustering: algorithm, resolution, starts, iterations, seed, singleton grouping.

  They are set by CLI flags or a TOML parameter file, so sweeps need no code changes.
- **Staged subcommands** read and write their intermediates: `scrust sctransform` → `scrust pca` → `scrust neighbors` → `scrust cluster`. A sweep over k or resolution therefore reuses one SCTransform and PCA.
- **Several resolutions per run,** as `FindClusters` allows.

**Validation:**
- **Workflow settings:** compared against `seurat_clusters` in every object the workflow clustered, the base objects included, after export (C4).
- **Beyond the defaults:** a parameter grid (for example k ∈ {10, 20, 30, 50}, resolution ∈ {0.2, 0.4, 0.8, 1.2, 2.0}, dims ∈ {1:10, 1:30}) on the test data and two production samples, against Seurat run directly with the same settings. Rust can then stand in for Seurat across the range you'd optimise over.
- **Criterion:** identical labels (exact target), with a floor of ARI ≥ 0.99 where every difference is traced to a near-tie.
- **Normalised data and loaders:** the corrected counts, their log1p, the residuals, the PCA and the graphs, read through each loader, against the saved objects (C4). On T and P, FindMarkers on the loaded Seurat object must reproduce the workflow's marker tables exactly.
- **On the fly:** `scrust doubletfinder` given no labels reproduces M7's 150 saved outputs.
- **Plan and milestones:** Part C (milestones M8–M17).

### A8. I/O and housekeeping between steps (M40)

The benchmarks of Steps 4 and 5 and the repository's records left six loose ends before Step 6, dealt with in one milestone (the user's go-ahead, 2026-12-16: "let's deal with items 1-6 before proceeding with SoupX", then "Start M40"). Its rule: how scrust writes and reads files may change, what it writes may not. Every output stays byte for byte what it was, and no tolerance changes.

| Item | Done when |
|---|---|
| 1. decontX's write time (48–71% of `scrust decontx` at one thread, almost all of it the unrounded counts as gzipped `%.17g`) | formatting without allocating, the encoder's tables reused; the same bytes |
| 2. Reading the raw matrix whole for decontX's background, which set its peak | the background's sums taken while the matrix streams by, in Matrix's order; the same files |
| 3–4. CPU and kernel time growing at 32 threads (decontX 3.1–6.5×, emptyDrops' rule 1.5–3.6× the one-thread CPU time) | one pool of workers for each `.mtx.gz`; re-measured with the benchmark's method |
| 5. The committed fixtures over A1's 20 MB (32.9 MB) | the larger text and `.npy` fixtures stored gzipped (the user's choice, "Gzip text and .npy"), the readers taking `<file>.gz`; `validation/fixtures_gzip.sh`; the manifest's `sha256_uncompressed` |
| 6. M24's stale manifest entry for `scdblfinder_recluster_panel.tsv` | the entry points at M24's version, saved from git; `check_manifest.py` passes |

**Status (2026-12-17): M40 met** ([docs/validation/m40.md](validation/m40.md); [docs/benchmarks.md](benchmarks.md#m40-the-writers-pool-and-streamed-reading)): the new encoder's bytes equal the old one's; decontX on tier P (in process and on the fly) equals M39's panel runs and emptyDrops on tier P equals M32's, file for file (the one difference, `cells_clusters/README.txt`, comes from commit 0684722 after M32); `cargo test --workspace` passes in debug and release with no warnings (414 tests); every fixture the tests opened before is opened after, 199 of them as `.gz` (32.9 → 19.4 MB). The benchmark's decontX and emptyDrops Rust runs, re-run with `scrust-2b7ba1a`: at 32 threads 0.3–8 s of kernel time against 10–1,765 s, `scrust decontx` at 1.01–1.02× its one-thread CPU time (3.1–6.6× before) and 2.5–4.2× sooner than at one thread; decontX's peak 1.4–3.6× lower (5.17 → 2.30 GiB on amellifera). At one thread writing still takes most of `scrust decontx`'s time, bound by an encoder whose bytes may not change; a faster compressor would change every `.gz` output's hash, which is the user's decision. The earlier runs' records moved to `data/m40/before/` and the manifest follows them. No new R runs.

---

## Part B: Step 1, DoubletFinder

### B1. Reference behaviour

The reference is DoubletFinder 2.0.6 (commit `1b244d8`) as `workflow/scripts/doubletfinder.R` calls it, with seed 12345 (from `SCRNASEQ_PREPROCESS_SEED`). The workflow's choices of pK and nExp are part of that behaviour, and they are parameters of the Rust tool.

1. `set.seed(12345)`, then `paramSweep(seu, PCs = 1:10, sct = TRUE)`:
   - **pK grid:** `c(5e-04, 0.001, 0.005, seq(0.01, 0.3, by = 0.01))`, keeping only values with `round(pK*min.cells) >= 1`, where `min.cells = round(n/0.95 - n)`.
   - **pN grid:** `seq(0.05, 0.3, by = 0.05)`.
   - **Subsample:** if n > 10,000 cells, `sample(1:n, 10000)` without replacement.
   - **For each pN, in order:**
     - `n_doublets = round(n.real/(1-pN) - n.real)`;
     - two `sample(real.cells, n_doublets, replace = TRUE)` draws;
     - doublets = (counts₁ + counts₂)/2, appended after the real cells;
     - SCTransform with defaults, then `RunPCA(npcs = 10)`;
     - `fields::rdist(pca[, 1:10])[, 1:n.real]`;
     - for each real cell, `order()` its distances and keep the top `round(nCells*max(pK)) + 5` rows;
     - for each pK, with `pk.temp = round(nCells*pK)`: pANN = (number of indices > n.real among order positions 2…pk.temp+1) / pk.temp.
2. `summarizeSweep(GT = FALSE)`: pN and pK are parsed back from the list names (strings). For each (pN, pK):
   - `approxfun(bkde(pANN, kernel = "normal"))`, evaluated on `seq(min, max, length.out = n.real)`;
   - bimodality coefficient from DoubletFinder's own `skewness` and `kurtosis`.
3. `find.pK`: for each pK, BCmetric = mean(BC over pN) / var(BC). The chosen pK is `as.numeric(as.character(pK[which.max(BCmetric)]))`, so the value passes through R's string formatting.
4. `nExp = round(round(0.15*n) * (1 - sum((table(seurat_clusters)/n)^2)))`.
5. `set.seed(12345)`, then `doubletFinder(pN = 0.25, pK, nExp, sct = TRUE)`:
   - same doublet construction, SCTransform and PCA, on all n cells;
   - full `rdist`, which is O(N²) memory;
   - k = `round(nCells*pK)`, and pANN uses order positions 2…k+1. Position 1 is skipped whatever cell it is; it is not necessarily the cell itself;
   - the top nExp cells by `order(pANN, decreasing = TRUE)` are labelled "Doublet".
   - Columns written: `pANN_0.25_<pK>_<nExp>` and `DF.classifications_0.25_<pK>_<nExp>`.

What the wrapper does afterwards (keeping singlets, then Seurat re-processing) is not part of DoubletFinder, so it is neither reimplemented nor compared. DoubletFinder changes no counts, so matching the doublet set is the same as matching the filtered matrix.

### B2. Map of random-number use

| Point | Draws | Notes |
|---|---|---|
| paramSweep start (seed 12345) | n > 10k: 10,000 without replacement | `sample(1:n, 10000)` |
| per pN: doublet pairs | 2 × n_doublets with replacement | continues from the previous pN's PCA |
| inside SCTransform | resets to seed 1448145 (three times along the call chain) | N > 5,000: 5,000 cells without replacement; more than 2,000 eligible genes: weighted draw of 2,000 genes; then 1 draw per 500-gene bin |
| inside RunPCA | resets to seed 42, then irlba's start vector | `rnorm(nfeat)`, i.e. 2·nfeat uniforms; more `rnorm` only in irlba's near-invariant-subspace branch (rare, but ported) |
| doubletFinder (seed 12345) | 2 × n_doublets with replacement | then SCTransform and PCA as above |

Consequence: the doublets for pN 2–6 do not come from seed 12345. They come from `set.seed(42)` plus whatever the previous pN's irlba consumed. The port has to reproduce that count, and the RNG checkpoints check it.

The underlying primitives were all checked bit-exactly against R by emulation:
- `R_unif_index` rejection sampling, including the quirk that 16-bit draws cost two uniforms;
- swap-remove sampling without replacement;
- weighted sampling without replacement via `revsort`;
- `rnorm` by inversion, two uniforms per normal.

### B3. Rust design

**Command:**
```
scrust doubletfinder --counts <10x mtx dir> --clusters <tsv> --out <dir>
                     [--seed 12345] [--pcs 10] [--pn 0.25] [--nexp-rate 0.15] [--pk auto|<value>] [--threads N]
```

**Outputs:**
- `cells.tsv`: barcode, pANN, classification, for every input cell;
- `sweep_stats.tsv`: pN, pK, BCreal;
- `bcmvn.tsv`;
- `summary.json`: pK, pK label exactly as R formats it, nExp_poi, homotypic proportion, nExp, n_doublets, k, the column names R would write, versions, seed, timings, peak RSS;
- `singlets/` (M6b; A3): the counts without the doublets as a new 10x directory (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`). It is the workflow step's result at the level of the counts: `doubletfinder.R` keeps the singlets with `subset()` and passes the object on. Each singlet's column is written exactly as stored, in input order, with the input's feature lines. The counts are read again from the input directory once the calls are made, so the final run's memory peak does not grow. From M15 on, the singlets are kept in memory as they are written, and `--recluster` clusters them from there (C3h).

**Components:**
- **`rcompat`:** all of A5.
- **`sctransform`:** see B3a.
- **`pca`:** irlba port, see B3b.
- **`knn` (memory design):** never build the N×N matrix.
  - For each real cell, compute distances to all N cells into an O(N) buffer per thread, with the same arithmetic as `fields::rdist`.
  - Then stable-select the first `ind` (sweep) or k+1 (final) by (distance, index), which is exactly R's stable `order`.
  - The sweep stores only the cumulative doublet-neighbour count at each pK.
  - Work is parallel over cells, and each result is independent of scheduling, so output is deterministic.
  - Memory is O(N·10 + threads·N + n·#pK), versus about 84 GB for N = 102k in R. Time is about 1e11 multiply-adds on the largest object: seconds to minutes with threads.
- **`kde`:** port of `KernSmooth::bkde` (binning and convolution), `approxfun` (linear, rule 1), and DoubletFinder's skewness, kurtosis and bimodality coefficient, using R's `sum`/`mean` semantics.
- **`doubletfinder`:** the sweep, summary, pK choice (first maximum, NaN ignored), homotypic adjustment, classification (stable descending order), and R-identical column names.

**B3a. SCTransform v2 (defaults as DoubletFinder calls it).** This is the hardest part of the port.

- **Call chain:** `SCTransform.Seurat` → `.StdAssay` → `.Assay` → `.default`. Each calls `set.seed(1448145)`; the last one governs `vst`. Then `sctransform::vst(vst.flavor = "v2")`.
- **Settings:**
  - method `glmGamPoi_offset`, `exclude_poisson = TRUE`, `min_variance = (median(umi@x)/5)^2`;
  - fitting uses min(5,000, N) cells and 2,000 genes; `min_cells = 5`; `bin_size = 500`;
  - theta regularisation `od_factor`, `bw_adjust = 3`;
  - residuals clipped at ±sqrt(N) for the variance, ±sqrt(N/30) for `scale.data`;
  - 3,000 variable features; sequential `future` plan.
- **Steps:**
  1. `log_umi = log10(colSums)` over all genes. Keep genes with `rowSums(umi >= 0.01) >= 5`. Geometric means come from sctransform's C++.
  2. **Fitting cells:** if N > 5,000, `sample(colnames, 5000)`, a partial Fisher–Yates. The draw order becomes the column order.
  3. **Fitting genes:** Poisson exclusion (var − mean > 0, over all cells). If more than 2,000 remain, weighted sampling without replacement, with probability 1/density at the gene's log geometric mean (`density(bw = "nrd")`, then `approx`). It sorts with R's `revsort`, a heapsort that is not stable, so tie order matters. The draw order defines the 500-gene bins.
  4. **Per-gene fits, bin by bin.** Each bin also advances the main RNG by one draw (from `future.seed`). The fit is glmGamPoi `glm_gp(~1, offset = log(10^log_umi))`:
     - starting moments, then Newton `fitBeta_one_group`;
     - overdispersion MLE via `nlminb` (R's PORT library) with a Cox–Reid adjustment. **Its count lookup table truncates the doublets' half-integer counts (1.5 → 1).** It is a libstdc++ `unordered_map`, so its iteration order also sets the summation order;
     - running-median dispersion trend (`loc_median_fit`, which couples genes within a bin);
     - a second Newton fit.
     - theta = 1/overdispersion, then the rules for infinite theta and the 1e-7 floor.
  5. **Regularisation** (`reg_model_pars`):
     - flag Poisson genes;
     - remove outliers (bins sized by `bw.SJ`, MAD scores);
     - `ksmooth` (Normal kernel, bandwidth 3·`bw.SJ`) of the intercept, the log_umi coefficient and log10(1 + gmean/θ) against log10 gmean;
     - back-transform; Poisson genes are overwritten.
  6. **Residuals** for all genes, in bins of 500:
     - μ = exp(B·[1, log_umi]) via OpenBLAS `dgemm`;
     - var = μ + μ²/θ, floored at `min_variance`;
     - Pearson residual, clipped at ±sqrt(N);
     - two-pass residual variance; the top 3,000 by a stable descending sort.
  7. **`scale.data`** = those residuals clipped at ±sqrt(N/30) and row-centred. `VariableFeatures` are ordered by decreasing residual variance.
- **What exactness requires:**
  - faithful ports of glmGamPoi's C++: the Newton steps, the score and Hessian, the Cox–Reid term, and the lookup table;
  - R's `nlminb` (PORT `drmnhb`/`drmngb`), `density` (Singleton FFT, `bw.nrd`), `bw.SJ` with `uniroot`/`zeroin`, `ksmooth`, matrixStats `weightedMedian`, and long-double `mean`/`var`;
  - OpenBLAS through FFI wherever R uses it: the residual products and the Cox–Reid term.
  - None of these C/C++ sources are installed (see M1b).
- **Validation by teacher forcing:** each sub-stage (S2a–S2d) can take R's own intermediate as input. A difference therefore shows up in the sub-stage that caused it, not three stages later.

**B3b. RunPCA → irlba (npcs = 10).**
- **Call path:** `RunPCA.Seurat` → `RunPCA.Assay` → `PrepDR` → `RunPCA.default`.
- **Input matrix:** the SCT `scale.data` rows for `VariableFeatures` (the top 3,000 by residual variance, stable descending sort), dropping zero-variance rows. Columns are real cells, then `X1…Xn`. Values are clipped at ±sqrt(ncells/30) and centred, not scaled.
- **irlba call:** `set.seed(42)`, then `irlba(t(x), nv = 10)` with defaults:
  - `work = 26`, `maxit = 1000`, `tol = svtol = 1e-7`, `reorth = TRUE`;
  - irlba 2.4.1 is pure R, and every product is OpenBLAS `dgemm` through `direct_dgemm_c`;
  - its `orthog` step also uses R's `%*%`, and the small `svd(B)` is LAPACK `dgesdd`.
- **Outputs:** embeddings are `u %*% diag(d)`; `sdev = d/sqrt(ncells-1)`; there is no sign normalisation (signs don't affect distances).
- **What to port:**
  - irlba's loop as written: Lanczos steps, `convtests`, restarts;
  - the "clustered spectrum" quirk, where `rel_change_k` is always 0;
  - every product through the same OpenBLAS routine with the same arguments.
- **Expected agreement:**
  - bit-identical to R on the same CPU type with single-threaded OpenBLAS (production jobs ran with 1 CPU, and Snakemake sets the `OMP_*`/`OPENBLAS_*` thread counts to 1);
  - otherwise about 1e-13 relative.

**`fields::rdist`** is Fortran. For each element: `s = (x1[i,1]-x2[j,1])^2`, then for c = 2…10, `s = (x1[i,c]-x2[j,c])^2 + s`, then `sqrt(s)`. It uses SSE2 without FMA, so a scalar Rust loop is exact. The diagonal is exactly 0 and the matrix is symmetric.

**`order`** is a stable radix sort. Ties go to the lower original index, and that holds with `decreasing = TRUE` too: use a stable sort with a descending comparator, not a reversed ascending sort. +0 and −0 compare equal.

**`bkde`** (KernSmooth 2.23.27):
- **Bandwidth and grid:** `h = (1/(4π))^(1/10) · (243/(35n))^(1/5) · sd(x)`; grid of 401 points over `[min − 4h, max + 4h]` built with `seq(length.out = 401)`.
- **Algorithm:** Fortran linear binning; a Normal kernel truncated at 4; convolution through R's `fft` at the next power of two, P = 512 or 1024.
- **Edge case:** if every pANN is identical, h = 0 and `bkde` errors. Copy that as an error.
- **`approxfun`:** linear, `rule = 1`, `ties = mean`. The evaluation formula is tested bit-exact.

### B4. Validation data for DoubletFinder

**Tier T, the workflow's test data.**
- **Inputs:** the five test objects that DoubletFinder reads, `tests/reference_outputs/testdata/results/<arm>/seurat_<arm>_test.rds`. Their counts and `seurat_clusters` are exported once to Matrix Market and TSV.
- **References:** direct R DoubletFinder runs on those inputs, giving complete outputs plus intermediates. They are cross-checked against the stored test references: kept barcodes, singlet pANN and column names.
- **Limits:** the objects are small (267–300 cells, 2,000 genes), so none of the cell or gene subsampling paths run. They use a 27-value pK grid (0.04–0.30).

| Object | Cells | Doublets made | Singlets kept |
|---|---|---|---|
| soupx_tenx_test | 300 | 100 | 276 |
| decontx_raw_tenx_test | 300 | 100 | 273 |
| soupx_emptydrops_test | 267 | 89 | 237 |
| decontx_raw_emptydrops_test | 267 | 89 | 237 |
| cellbender_fromraw_test | 278 | 93 | 247 |

**Tier P, selected production objects.**
- **Inputs:** counts and clusters exported from the production input objects under `results/`.
- **References:** direct R DoubletFinder runs on Sapphire Rapids, giving complete outputs and intermediates (residual matrices only for small and medium). They are cross-checked against `results/doubletfinder/seurat_doubletfinder_<object>.rds`.

| Role | Object | Cells | Workflow job peak / time | Why |
|---|---|---|---|---|
| small | soupx_tenx_SRR18256555 | 3,108 | 5.2 GiB / 4.6 min | no cell subsampling; SCTransform's 2,000-gene subsample active |
| medium | soupx_tenx_10xmousebrain | 11,831 | 19.7 GiB / 14 min | 10k sweep subsample and 5k SCTransform cell subsample both active |
| medium 2 | soupx_emptydrops_4500871lane | 26,598 | 38.6 GiB / 16 min | high homotypic proportion (0.158) |
| large | soupx_emptydrops_sscovelli | 79,409 | 125.4 GiB / 41 min | memory benchmark; pK = 0.19, read off the find.pK plot that R saved (`Rplots.pdf`) |
| memory outlier | cellbender_fromraw_ghirsutum2 | 59,323 | 137.1 GiB / 44 min | 57,899 genes |

**Full panel:** all 150 production DoubletFinder runs (30 samples × 5 arms; 1,120–79,409 cells), compared against their saved outputs:
- the doublet set (input barcodes minus output barcodes);
- singlet pANN;
- pK and nExp, from the column names;
- the singlets' counts (from M6b on): `singlets/` against the saved object's RNA counts, the barcodes, the feature lines and every stored entry and value.

This needs only a one-time export of the inputs and those fields (`export_doubletfinder.R`), and of the saved objects' RNA counts (`export_doubletfinder_singlets.R`); R is not re-run. `validation/doubletfinder_panel.tsv` lists the 150 objects with their pipeline paths and the workflow job that wrote each saved output: its node and CPU type (from sacct and the node's SLURM features), time and peak RSS. Each Rust run uses that CPU type, with the kernel OpenBLAS detects there (M7).

### B5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| S0 RNG and R semantics | vectors and checkpoints against R | exact |
| S1 sampling | subsample and doublet index pairs, RNG state after each step | exact |
| S2a SCT setup | log_umi, filtered genes, gmeans, fitting cells and genes, bins, RNG state | exact |
| S2b SCT fits | per-gene Beta and theta, given R's fitting cells and genes | target exact; fallback relative ≤ 1e-6 if `nlminb` can't be made bit-exact (decision point, see M4b) |
| S2c SCT regularisation | regularised parameters, given R's fit outputs | exact |
| S2d SCT residuals | residual variance, the 3,000 variable features (ordered), `scale.data`, given R's parameters | exact when the BLAS kernel matches (OpenBLAS through FFI, A5b); otherwise numeric tolerance |
| S3 PCA | standard deviations; embeddings (up to sign per component); RNG state afterwards | identical when the BLAS kernel matches the fixture (A5b); otherwise relative ≤ 1e-10; RNG state always exact |
| S4 neighbours | first `ind` order positions per real cell | identical for ≥ 99.99% of cells; each difference explained by a near-tie |
| S5 pANN (sweep and final) | per cell | identical for ≥ 99.9%; otherwise \|Δ\| ≤ 2/k |
| S6 sweep | BCreal; chosen pK | relative ≤ 1e-6; pK identical |
| S7 calls | nExp; Doublet/Singlet set | nExp identical; target identical set, floor ≥ 99.9% agreement with every difference at the pANN cutoff |
| Against saved workflow outputs (T, P, full panel) | doublet set, singlet pANN, pK and nExp as R writes them | set as in S7; pANN as in S5; pK and nExp identical |
| Singlets' counts (M6b: T and P; M7: full panel) | `singlets/` against the saved object's RNA counts: barcodes, feature lines, every stored entry and value | identical |
| Performance | peak RSS and wall time against the direct R DoubletFinder run on the same input | lower memory and time; sscovelli ≤ 10 GiB |

**How the comparisons work:** everything is compared as plain files. The harness compares:
- Rust's `cells.tsv`, sweep tables and `summary.json` against the direct reference run (every cell, every intermediate);
- the same outputs against the fields exported from the saved workflow outputs.

`.rds` files are read only by the export scripts.

### B6. Milestones

| ID | Content | Done when |
|---|---|---|
| M0 | GPL-3 `LICENSE` and `NOTICE`, README, `.gitignore`, workspace skeleton, `envs/rust-dev.yml`, `env.sh`, `docs/PLAN.md`, validation skeleton | `cargo build` and `cargo test` pass in the conda env; nothing written under `~` |
| M1 | `rcompat` (A5) and R-generated test vectors | all S0 tests are bit-exact |
| M1b | `third_party/fetch_sources.sh`: download the exact source tarballs into a gitignored `third_party/src/`, with checksums. Covers R 4.5.3, sctransform 0.4.3, glmGamPoi 1.22.0, matrixStats 1.5.0, Seurat 5.5.1 and SeuratObject 5.4.0, irlba 2.4.1, KernSmooth 2.23.27, fields 17.3, DoubletFinder `1b244d8`. These are the porting references | sources present; the internals described here from knowledge (`revsort`, `rbits`, `ProbSampleNoReplace`, `fft`, `qnorm5`, radix sort) are checked against R 4.5.3's code |
| M2 | export scripts; direct and instrumented reference runs for T and P in both profiles (A5b); environment fingerprinting | each reference run reproduces its saved workflow output; portable fixtures have identical checksums on at least 2 CPU types on Cannon; production core name recorded; R-vs-R floor and the tool's own memory and time measured |
| M3 | DoubletFinder core on R's own inputs: R's doublet indices and PCA embeddings feed Rust kNN, pANN, sweep, BC, pK, nExp and calls | S4–S7 exact on all T and P objects; kNN memory and time measured on sscovelli |
| M4a | SCT setup: filters, gmeans, fitting cells and genes (`density`, `revsort` weighted sampling), bins | S2a exact on T, small, medium and large |
| M4b | SCT fits: glmGamPoi Newton, `nlminb` (PORT), Cox–Reid, lookup table, `loc_median_fit` | S2b. **Decision point:** if bit-exact `nlminb` proves impractical, report the measured downstream effect (S5–S7) and agree the fallback with you |
| M4c | SCT regularisation: `bw.SJ`, outlier bins, `ksmooth` | S2c exact (teacher-forced) |
| M4d | SCT residuals, variable features, `scale.data` | S2d exact when the BLAS kernel matches (teacher-forced) |
| M5 | `pca` (irlba) port | S3 met; RNG checkpoint after PCA matches |
| M6 | full `scrust doubletfinder` | S0–S7 and the saved-output checks met on T and the P objects; benchmarks in `docs/validation/doubletfinder.md` |
| M6b | count data out (A3): `singlets/`, a new 10x directory, through a standard-library gzip writer; a one-time export of the saved objects' RNA counts | the singlets' counts identical to the saved objects' on T and P in both profiles; independent of the thread count; the memory peak unchanged |
| M7 | full panel: all 150 production objects (sbatch arrays): a one-time export of each object's inputs, compared fields and RNA counts; the Rust run on the CPU type of the object's workflow job | doublet sets, singlet pANN, pK and nExp meet the criteria, and the singlets' counts are identical to the saved objects' (M6b), for all 150, with a summary table |

M3 comes first on purpose: it solves the memory problem and checks all the bookkeeping before the hard numerical ports.

### B7. Risks and mitigations

- **SCTransform/glmGamPoi numerics are the main risk.**
  - `nlminb` is a large Fortran optimiser.
  - `bw.SJ` uses a root-finding tolerance of about 1%, so tiny input differences can move its result.
  - glmGamPoi truncates half-integer counts and iterates over an `unordered_map`, which both have to be copied.
  - The dispersion trend couples genes within a bin.
  - Mitigation: teacher-forced sub-stages S2a–S2d, sources from M1b, an explicit decision point at M4b, and tolerances based on the R-vs-R floor.
- **PCA floating point:** R itself differs by node, because OpenBLAS picks its kernel at runtime.
  - Mitigation: call the same OpenBLAS through FFI, and pin the kernel (A5b).
  - Fallback: about 1e-13 differences, whose effects S4 and S5 confine to near-ties.
- **RNG draw counts inside SCTransform and irlba:** check with `.Random.seed` checkpoints after every call.
- **Ties at the nExp cutoff:** pANN values are multiples of 1/k, so ties at the cutoff are common. Copy R's tie order exactly and test it on purpose.
- **Values that pass through strings** (the pK label): the formatting function is tested over the whole pK grid.

---

## Part C: Step 2, the clustering crate

Step 2 reproduces the workflow's base clustering (A7b) without Seurat: from a counts matrix to the cluster labels and the workflow's two per-cell scores, silhouette width and neighbourhood purity. It serves two goals:
- **a fast, standalone SCTransform and clustering**, whose outputs can be passed to tools that expect normalised data and cluster labels;
- **annotating clustered cells** with silhouette and purity, to explore the output of any stage of a workflow.

For both, it exports SCTransform's normalised data with the original counts and the per-cell metadata, in a form that can't be mistaken for raw counts (C3f), and provides loaders for Seurat, SingleCellExperiment and AnnData (C3g). A tool that needs clusters can also compute them in-process (C3h).

It reuses `sctransform`, `pca` and `knn` and adds two crates: `neighbors` (Annoy and the shared-nearest-neighbour graph) and `cluster` (Seurat's modularity optimizer, silhouette and purity). C1 and C2 record the code path as researched in the pinned env, the first step of A7's cycle. Milestones M8–M17 (C6) carry out the rest.

### C1. Reference behaviour

The reference is Seurat 5.5.1 as the workflow's scripts call it, with seed 12345 (`set_workflow_seed()`, from `SCRNASEQ_PREPROCESS_SEED`). Around it: SeuratObject 5.4.0, sctransform 0.4.3, glmGamPoi 1.22.0, irlba 2.4.1, RcppAnnoy 0.0.23 (which bundles Annoy 1.17.3) and RcppEigen 0.3.4.0.2 (which bundles Eigen 3.4.0). conda-forge built Seurat and RcppAnnoy with GCC 14.3 and `-O2 -march=nocona -mtune=haswell`. Neither shared library contains FMA or AVX instructions (checked with `objdump`).

**Where the chain runs.** Nine scripts end with the same calls; eight of them ran in production (`posthocfilter_mad.R` is not configured). All 840 Seurat objects saved by the production run went through the chain: rerun #2, the Snakemake runs of 8 and 9 November, in the pinned env. Each object has its job's log under `results/logs/`.

| Script (rule) | The chain's input | Saved objects | Their clusters are read by |
|---|---|---|---|
| `tenx2seuratrds.R` (`tenx2seuratrds`) | Cell Ranger's filtered matrix (`Read10X`, `CreateSeuratObject`) | 30, `seurat_filtered/` | SoupX and decontX (tenx arms) |
| `emptydrops.R` | emptyDrops' called cells (`as.Seurat` of a SingleCellExperiment, which makes a v3 `Assay`) | 30, `emptydrops/` | SoupX and decontX (emptydrops arms) |
| `tenx2seuratrds.R` (`cellbendercells2seurat`) | CellBender's cell calls on the raw counts | 30, `cellbendercells/` | markers and downsampling only |
| `soupx.R`, `decontx.R`, `cellbender2seurat.R` | the corrected counts | 60, 60, 30 | DoubletFinder (the homotypic adjustment) |
| `doubletfinder.R`, `scdblfinder.R` | the singlets (`subset()`) | 150, 150 | markers and downsampling only |
| `posthocfilter_threshold.R` | the cells that pass the thresholds (`subset()`, `DietSeurat()`) | 300 | markers and downsampling only |

- The 60 objects of the first two rows are the base objects that A7b names.
- Every object's clusters also drive its marker genes and the cluster downsampling (FindMarkers and downsampling are out of scope).
- In every object, the chain's input is the RNA `counts` layer as saved. Each script builds or subsets the object first and changes no counts after the chain.

**The calls,** the same in all nine scripts. The post-hoc scripts run the guard before SCTransform; it only stops a run, so the order changes nothing:

```r
obj <- SCTransform(obj, seed.use = 12345, verbose = FALSE)
require_min_cells_for_pca(obj)          # the workflow's guard: stops when there are 50 cells or fewer
obj <- RunPCA(obj, seed.use = 12345, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, seed.use = 12345)
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, random.seed = 12345)
obj <- add_silhouette_to_metadata(obj)  # the workflow's own, through bluster
```

1. **SCTransform** follows B3a's code path, with `seed.use = 12345` in every `set.seed()` call.
   - The counts are integers, so glmGamPoi's truncation of half-integers never applies.
   - Objects built with `CreateSeuratObject` hold a v5 `Assay5`. They reach `SCTransform.Assay` through `SCTransform.StdAssay`, which wraps each counts layer in a v3 `Assay`.
   - The emptyDrops objects hold a v3 `Assay`, so they dispatch to `SCTransform.Assay` directly.
   - **The SCT assay** (`SCTransform.default`, then `SCTransform.Assay`):
     - `counts` holds the corrected counts, `data` their `log1p`, and `scale.data` the variable features' residuals, which RunPCA reads;
     - the model goes into the assay's `SCTModel`: feature and cell attributes, the regularised parameters, `median_umi`, the clip ranges and vst's arguments;
     - adding the assay to the object computes `nCount_SCT` (`Matrix::colSums`) and `nFeature_SCT` (the entries > 0).
   - **The corrected counts** come from sctransform 0.4.3's `correct()`, which `vst()` calls on its own residuals (`return_corrected_umi = TRUE`, from `do.correct.umi = TRUE`, the default; C3f). It covers every gene in the model (those detected in at least 5 cells) and every cell. It rounds its results, so they are integers. Both assay paths call it the same way, on all of the cells.
   - **Seurat passes `meta.data` to `vst()` as `cell_attr`.** vst would use a column named `umi`, `gene`, `log_umi`, `log_gene`, `umi_per_gene` or `log_umi_per_gene` instead of computing it; no saved object has one (M8's exports check), so the chain depends on the counts alone.
2. **RunPCA** follows B3b's path with `npcs = 50` (Seurat's default), and `set.seed(12345)` before irlba's start vector.
   - irlba runs with `nv = 50` and `work = 66`; for small objects `work` is capped at min(m, n) − 2.
   - The variable features are SCTransform's 3,000, or every kept gene where fewer remain (tier T).
3. **RunUMAP** calls `set.seed(12345)`, then uwot. It adds the `umap` reduction and nothing else, and it advances R's random stream.
   - **It affects nothing downstream.** FindNeighbors reads only the PCA embeddings. Annoy and the modularity optimizer have their own generators. GroupSingletons, the only later use of R's stream, calls `set.seed(1)` first (C2).
   - M8 confirms this with a run without RunUMAP.
4. **FindNeighbors** is called with `dims = 1:30` and its defaults: `k.param = 20`, `prune.SNN = 1/15`, `nn.method = "annoy"`, `n.trees = 50`, `annoy.metric = "euclidean"`, `l2.norm = FALSE`.
   - **The input** is the first 30 columns of the PCA embeddings (`u %*% diag(d)`): cells × 30, doubles. With fewer than k cells, k becomes the number of cells − 1. For a single cell that is 0: the search returns no neighbours and building `SCT_nn` then fails (`'i' and 'j' must not contain NA`; M9).
   - **`AnnoyBuildIndex`:** `new(AnnoyEuclidean, 30)`; then `addItem(i − 1, row i)` for every cell in order, each double rounded to float; then `build(50)`.
   - **`AnnoySearch`:** for each cell, `getNNsByVectorList(row, 20, search_k = −1, TRUE)`. With `search_k = −1`, Annoy collects candidates until it holds at least 20 × 50 = 1,000. The query is rounded to float again. The `future_lapply` around the loop has `future.seed = FALSE`, so it draws no random numbers.
   - **The `SCT_nn` graph** is `sparseMatrix(i, j = neighbours, x = 1)`.
   - **`ComputeSNN`** (C++): with A the 0/1 kNN matrix, S = A·Aᵀ counts the neighbours s that two cells share. Each stored entry becomes s/(k + (k − s)), and is removed when it is `<` 1/15 (for k = 20, when s ≤ 2). The diagonal stays, with value 1.
   - **The `SCT_snn` graph** is that matrix. Eigen computes the product into row-major storage and converts it, so its row indices are sorted within each column.
5. **FindClusters** is called with `graph.name = "SCT_snn"`, `resolution = 0.8`, `algorithm = 1` (original Louvain), `n.start = 10`, `n.iter = 10`, `modularity.fxn = 1`, `group.singletons = TRUE` and `verbose = TRUE`.
   - **`RunModularityClusteringCpp`** is Seurat's C++ translation of Waltman and van Eck's ModularityOptimizer 1.3.0 (C3c):
     - the network is the strictly lower triangle of the SNN graph, so the diagonal is dropped. Neighbour lists are in ascending order, and each node's weight is the sum of its edge weights;
     - the resolution is rescaled to `0.8 / (2 × total edge weight)`;
     - one Java-style generator, seeded once with 12345, serves all 10 starts. Each start begins from singletons and runs up to 10 Louvain iterations, stopping after an iteration that changes nothing;
     - the start with the highest modularity wins. The comparison is a strict `>`, so the first of equal starts wins;
     - the clusters are renumbered by decreasing size with `stable_sort`, so clusters of equal size keep their order.
   - **`GroupSingletons`:** each cluster of one cell joins the cluster with the highest mean SNN weight to that cell (C3d).
   - **Assembly:**
     - the labels go into the column `SCT_snn_res.0.8`, named by `paste0("res.", r)`. Seurat 5.5.1 sorts its levels numerically;
     - `seurat_clusters` and the identities take the last resolution's labels, with levels sorted numerically. When a level is `"singleton"` (`group.singletons = FALSE`), R's `as.numeric()` warns and Seurat sorts the levels as text instead, so `"10"` comes before `"2"` (M10).
   - **The job's log** records the number of nodes and edges, the maximum modularity of the 10 starts (`%.4f`) and the number of communities, printed by the optimizer. GroupSingletons adds the number of singletons. 36 of the 840 production logs report singletons, up to 40 (cellbender_fromraw_ghirsutum2).
6. **The workflow's additions,** which are not Seurat:
   - **`add_silhouette_to_metadata`** (`silhouette_utils.R`) takes PCA dims 1:30 and `seurat_clusters`:
     - `bluster::approxSilhouette` gives the `silhouette_width` column (C3d);
     - `bluster::neighborPurity(k = 50, weighted = TRUE, BNPARAM = NULL, BPPARAM = NULL)` gives `neighborhood_purity` (C3e). `BNPARAM = NULL` means BiocNeighbors 2.4.0's default, `KmknnParam()`: an exact Euclidean search by knncolle's KMKNN, on one thread;
     - `neighborPurity` first takes each cell's distance to its 50th nearest other cell (`findDistance`). The median of those distances becomes one radius for all cells, and `findNeighbors` collects every other cell within it;
     - each cell's purity is the weighted share of its own cluster among itself and those neighbours. Each cell weighs 1/(its cluster's size);
   - **`write_cluster_metadata`:** writes the identities' levels into `<object>_cluster_ids.txt` and their count into `<object>_nclusters.txt`, temporary files that drive the marker checkpoint.

**`percent.mt` and `vars.to.regress`** (researched for M15b; C3j). Every script computes `obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "(?i)^mt-")` right before SCTransform, and until the pipeline's commit 8d34de1 (2026-10-30) passed `vars.to.regress = "percent.mt"` to SCTransform; the production run of 8 and 9 November ran without it, and keeps `percent.mt` as metadata. The pattern finds mitochondrial genes only where the annotation names them `mt-` (5 of the 30 production samples, all mouse, and the zebrafish's two mt rRNAs; 6 samples name them `ND1`, `COX1`, ..., the zebrafish among them). `PercentageFeatureSet()` uses the default assay: in the scripts that build their object (`tenx2seuratrds.R`, `emptydrops.R`, `soupx.R`, `decontx.R`, `cellbender2seurat.R`) that is RNA, so `percent.mt` is the RNA counts' share; `doubletfinder.R` and `scdblfinder.R` subset an input object whose default assay is SCT, so theirs is the SCT assay's corrected counts over `nCount_SCT` of the input's SCTransform (M15b found it on the 150 saved DoubletFinder objects); `posthocfilter_threshold.R` computes none and carries its input's. Their call comes before their own SCTransform, but their input is already transformed: the building scripts' SCTransform left SCT the default assay of the object they saved. **The user decided (2026-11-19)** that the workflow computes `percent.mt` on the RNA assay everywhere, with or without the regression, as scRust does; the objects saved before that keep the SCT assay's column.

**What the step leaves:**
- in the metadata: `nCount_SCT`, `nFeature_SCT`, `SCT_snn_res.0.8`, `seurat_clusters`, `silhouette_width` and `neighborhood_purity`;
- the SCT assay (the corrected counts, their log1p, the residuals and the model), the `pca` and `umap` reductions, and the `SCT_nn` and `SCT_snn` graphs.

The labels with their level order are the result that later steps read.

**The marker step reads the SCT assay.** SCTransform makes SCT the default assay, and no script resets it before saving: the post-hoc scripts set RNA only before rebuilding everything. `find_markers.R` sets `Idents` to `seurat_clusters` and calls `FindMarkers(ident.1 = <cluster>)` with Seurat's defaults, which dispatch to `FindMarkers.SCTAssay`:
- the Wilcoxon test on SCT `data` (through presto, which the pinned env has);
- `avg_log2FC` from log2((rowSums(expm1(data)) + 1)/n) per group, so from the corrected counts;
- `pct.1` and `pct.2`: the fractions of cells with `data` > 0;
- rows sorted by p-value, then by |pct.1 − pct.2|, with exact ties kept in feature order; `p_val_adj` is Bonferroni over all SCT features;
- `recorrect_umi` acts only when the assay holds more than one SCT model, and each object holds one.

The script keeps the rows with `p_val_adj` ≤ 0.05 and writes one file per cluster, an empty one for clusters under 3 cells. `combine_markers.R` joins them into `<prefix>_markergenes.csv`, which the production run kept for all 840 objects. FindMarkers stays out of scope as a port, but it serves as the Seurat loader's acceptance test (C3g).

### C2. Map of random-number use

There are four generators. R's is reseeded before each stage that draws from it, so no stage's draws depend on an earlier stage's:

| Point | Generator | Seeding | Draws |
|---|---|---|---|
| SCTransform | R's Mersenne-Twister | `set.seed(12345)` in each method along the call chain | as in B2 and M4: above 5,000 cells, 5,000 cells without replacement; above 2,000 fitting genes, the density-weighted draw of 2,000; two per 500-gene fitting bin |
| RunPCA | R's | `set.seed(12345)` | irlba's start vector, `rnorm(nfeatures)`; more only in irlba's rare branches (M5) |
| RunUMAP | R's (uwot seeds its own PCG streams from it) | `set.seed(12345)` | not ported; nothing later reads R's stream before `set.seed(1)` |
| Annoy build | `Kiss64Random`, one per index | the default seed, 1234567890987654321, because Seurat never calls `setSeed`. RcppAnnoy builds single-threaded, so one stream runs through all 50 trees | per split attempt: two `index()` draws for the starting pair, then 200 for the two-means iterations, then one `flip()` for each point whose margin is exactly 0; up to three attempts per node; in the fallback, one `flip()` per point per round |
| Annoy search, SNN, `correct()`, silhouette, purity's sums | none | | |
| Modularity optimizer | `JavaRandom`, java.util.Random's 48-bit LCG | created once per resolution, with `random.seed` (12345) | each local-moving pass draws a permutation of its network's nodes: n calls to `nextInt(n)`. This happens at every level of every iteration of every start, in one continuing stream |
| GroupSingletons | R's | `set.seed(1)` before each candidate cluster's connectivity | one `sample(<tied clusters>, 1)` per singleton; none with `group.singletons = FALSE` |
| Purity's search index (KMKNN) | `std::mt19937_64`, in knncolle's k-means++ | the library's fixed seed, 6523 | k-means++'s draws for the index's ⌈√n⌉ centres. They decide only where the search looks, not what it finds, except possibly at the pairs C3e's certificate flags (M12: the median pair of an odd-sized object, reported) |

Consequences:
- **R's stream needs no tracking past PCA.** RunUMAP's draws reach nothing that is compared, and GroupSingletons reseeds before its draw. R's `.Random.seed` is compared after SCTransform and after RunPCA, as in M6, and after GroupSingletons for objects with singletons.
- **Annoy's draws depend on the data.** Margins of exactly 0 and failed splits consume extra draws, so one miscounted draw changes every later tree. The saved index (C4) checks the whole stream.
- **`nextInt` rejects as Java does.** Its loop `while (bits - val + (n - 1) < 0)` relies on 32-bit signed wrap-around, which is undefined behaviour in C++. The compiled `Seurat.so` keeps the check (an `add` and a `js` on 32-bit registers), so the port implements Java's semantics.
  - When n is a power of two, `nextInt` takes Java's multiply-and-shift branch instead. Reduced networks can be that small.
- **Each resolution starts the optimizer afresh** from `random.seed`. Resolutions are therefore independent and can run in parallel. Within a resolution, the 10 starts are sequential.
- **KMKNN's generator needs no port.** C3e's certificate does find pairs at a rounding boundary: on an object with an odd number of cells, the median cell and its 50th neighbour lie on the radius by construction (M12). At M12's decision point the user chose to keep the exhaustive result and report those pairs; M17's saved purities check them (C3e).

### C3. Rust design

**Commands.** The four staged subcommands that A7b asks for, each also a library call:

```
scrust sctransform --counts <10x dir> --out <dir> [--seed 1448145] [--corrected-counts]
                   [--vars-to-regress <names>] [--percent-mt] [--mt-genes <file>] [--metadata <tsv>]  (exists, M4; M15b)
scrust pca         --sct <dir> --out <dir> [--npcs 50] [--seed 42]                         (exists, M5)
scrust neighbors   --pca <dir> --out <dir> [--dims 1:10] [--k 20] [--trees 50]
                   [--metric euclidean|cosine|manhattan] [--prune 1/15] [--search-k -1]
                   [--annoy yes|no] [--threads N]                                          (exists, M9)
scrust cluster     --snn <dir> [--pca <dir>] --out <dir> [--resolution 0.8[,1.2,...]] [--algorithm 1|2|3]
                   [--starts 10] [--iterations 10] [--seed 0] [--modularity 1|2] [--no-group-singletons]
                   [--graph-name SCT_snn] [--keep-stages] [--threads N]
                   [--stats silhouette,purity|none] [--purity-k 50] [--purity-weighted true|false]
                                                                       (--snn: M10; --pca and silhouette: M11; purity: M12)
```

The whole chain also runs in one process, for the workflow:

```
scrust cluster --counts <10x dir> --out <dir> [--preset workflow] [--params <file.toml>]
               [--export] [--keep-stages] [--dump-stages none|light|standard|full] [--purity-lists auto|yes|no]
               [--metadata <tsv>] [--vars-to-regress <names>] [--percent-mt] [--mt-genes <file>] [--threads N]
```

`scrust cluster` can start from any stage's output (`--sct`, `--pca`, `--snn`), so a sweep over k or the resolution reuses one SCTransform and PCA. The scores need the PCA, so starting from `--snn` they need `--pca` too. Each route writes the same files (M11): `scrust sctransform` writes the counts' per-cell columns (`cell_metadata.tsv`: `nCount_RNA`, `nFeature_RNA`), and `scrust pca` and `scrust neighbors` carry them forward. Every SCTransform, RunPCA and FindNeighbors parameter has a flag of its own (`--sct-seed`, `--ncells`, `--variable-features`, `--clip-range`, `--npcs`, `--pca-seed`, `--weight-by-var`, `--pca-guard`, `--dims`, `--k`, `--trees`, `--metric`, `--prune`, `--search-k`); `--seed` stays FindClusters' `random.seed`. `--dump-stages` writes the stage dumps of M8's instrumented runs, which `scrust validate cluster` compares.

**Parameters.**
- **Every Seurat argument listed in A7b** is a parameter, with Seurat's default. It is set by a flag or in a TOML file, read by a small parser in `scio` (standard library only).
- **`--preset workflow`** sets the workflow's calls: seed 12345 in SCTransform, RunPCA and FindClusters, `dims = 1:30`, and the workflow's PCA guard (`require_min_cells_for_pca`: 50 cells or fewer stop the run, with the workflow's message). Without the preset the guard is off, as it is not Seurat's.
- **Other code paths are refused.** Options that would take Seurat down another code path, such as `l2.norm`, `nn.method = "rann"` or `"hnsw"` and Leiden, are rejected with an error, as `SctParams::check` does. `vars.to.regress` was refused until M15b ported it (C3j).
- **Fractions are divided.** A value written as `1/15` is parsed and divided, so it is R's double.
- **The scores** (`--stats`, both by default, as in the workflow) use the neighbour search's PCA dims, so 1:30 under the preset. Purity takes bluster's defaults, k = 50 and weights.

**Outputs** (plain files, A3):
- `seurat_clusters.tsv` (barcode and label, in the counts' column order) and `seurat_clusters_levels.txt`: the layout `scrust doubletfinder --clusters` reads, so the tools chain without R;
- `clusters.tsv`: one column per resolution, named as Seurat names it (`SCT_snn_res.0.8`), with each column's levels;
- `cluster_ids.txt` and `nclusters.txt`, as `write_cluster_metadata` writes them;
- `optimizer_ids.tsv`: each resolution's optimizer result before GroupSingletons, numbered by size (K7 checks it); with `--keep-stages`, also `stages/<column>_partitions.npy`, every random start's own partition (M10);
- `metadata.tsv`: one row per cell, in the counts' column order, with the columns the workflow's objects hold:
  - `nCount_RNA`, `nFeature_RNA`, each `res.` column, `seurat_clusters`, `silhouette_width` and `neighborhood_purity`;
  - `nCount_SCT` and `nFeature_SCT` with `--export`, since they come from the corrected counts;
  - bluster's other outputs, which the workflow drops: `silhouette_other` (the closest other cluster) and `purity_maximum` (the cluster with the largest share);
  - `percent.mt`, after `nFeature_RNA`, when asked for (C3j);
  - the columns of `--metadata`, carried over by barcode;
- `summary.json`, in three sections:
  - `result`: the network's nodes and edges, every start's modularity, the best start and its modularity as a double, the communities, the singletons and the levels;
  - `run`: parameters, the versions reproduced, timings, peak RSS and the environment fingerprint;
  - `files`: the manifest of C3f;
- stage outputs, in subdirectories:
  - `pca/` and `neighbors/`, always: they are small, and the loaders need them for the reductions and the graphs. `neighbors/` holds `knn_index.tsv` and `knn_distance.tsv` (each cell's barcode, then its k neighbours, 1-based as in R, and their float distances, with a header line), and `nn.mtx.gz` and `snn.mtx.gz` (Matrix Market, entries in stored order, values as `%.17g` writes them);
  - `sct/`, in `scrust sctransform`'s layout, with `--keep-stages` or `--export`. Its residuals are large: 1.9 GB on the 79,409-cell objects;
  - on request, `annoy.ann`: the index in Annoy's own file format;
- with `--export`, the rest of the export (C3f): the input counts, the corrected counts and their log1p, and a README.

The clustering changes no counts, so it writes no new count data (A3). The export copies the input counts unchanged.

**Components:**
- **`neighbors`** (new): Annoy as RcppAnnoy builds and searches it (C3a), the kNN graph and `ComputeSNN` (C3b). It is ported to Rust rather than called through FFI, as decided (C3a).
- **`cluster`** (new):
  - the modularity optimizer (C3c), FindClusters' result (C3d), `approxSilhouette`, and `neighborPurity`'s weights and sums (C3e);
  - the whole chain as one library entry point, for `scrust cluster` and for clustering on the fly: in DoubletFinder now, in the decontX and SoupX ports later (C3h);
  - Leiden (`algorithm = 4`, which goes through leidenbase) can follow later; it is not in Step 2.
- **`sctransform`:** used as it is, with the workflow's parameters. New: `correct()` (C3f).
- **`pca`:** used as it is.
- **`knn`:** new: the search `neighborPurity` makes, with knncolle's arithmetic (C3e).
- **`rcompat`:** `set.seed` and `sample` for GroupSingletons; long-double `mean` and `sum`, whose accumulator R's `colMeans`, `colSums` and `rowSums` also use (small additions); R's `median`; R's number formatting for the `res.` names; and `order`. `set.seed`, `sample`, the long-double `mean` and the number formatting exist since M1, and GroupSingletons and the `res.` names use them as they are (M10).
- **`scio`:** 10x reading, TSV, `.npy` and JSON. New: the TOML reader, the stage-dump layout (moved from `doubletfinder`, so the chain and DoubletFinder share it) and kernel-gated grading (M11); Matrix Market writers for real and integer matrices, with comment lines (values computed as they are written, so the corrected counts' `log1p` needs no second matrix); the manifest (`scio::manifest`, schema `scrust-files` 1: `docs/output_manifest.md`), with its naming rules; copying the input's 10x files with their checksums (M13).
- **`scrust`:** the commands above, `scrust validate cluster`, and the new options of `scrust doubletfinder` (C3h).
- **`loaders/`** (new, outside the Cargo workspace): the R and Python packages (C3g).

**What the existing crates cover with the workflow's settings:**

| Stage | The workflow's setting | Validated in Step 1 | Left to do |
|---|---|---|---|
| SCTransform | `seed.use = 12345`; integer counts; v5 and v3 assays | `seed.use = 1448145`; counts with half-integer doublets; v5 assays (168 calls, M4) | the seed is already a parameter (`SctParams::seed_use`, `--seed`); validate seed 12345 and the v3 path of the emptyDrops objects |
| RunPCA | `npcs = 50`, `seed.use = 12345` | `npcs = 10`, seed 42 (168 calls, M5); `scrust pca` with 50 components on one tier-T object (M5) | both are already parameters (`PcaParams`, `--npcs`, `--seed`); validate 50 PCs at production scale (`work = 66`, more restarts) |
| Neighbours | Annoy, k = 20, 30 dims | DoubletFinder's exact distances (`knn`, `fields::rdist`), a different algorithm | everything: `neighbors` |
| Clustering | Louvain | none | everything: `cluster` |
| Silhouette and purity | `approxSilhouette`; `neighborPurity` through KMKNN | `knn`'s exact distances, the same sums as knncolle's (`fields::rdist`'s order), with DoubletFinder's selection | both scores: `cluster`; knncolle's squared comparisons, the 50th distance and the range query: `knn` (C3d, C3e) |
| Corrected counts | `correct()`, as `do.correct.umi = TRUE` runs it inside `vst()` | none: DoubletFinder reads only the residuals | the port (C3f): vst's residuals before clipping, and the products at the median depth |
| R semantics | `set.seed(1)` and `sample`, long-double `mean`, `round`, number formatting | all exact (M1) | `median`, `colSums`, `rowSums` (small additions) |

The `knn` crate doesn't replace Annoy: Annoy's search is approximate, and Seurat's result depends on its exact approximations. `knn` serves purity, whose search is exact.

**C3a. Annoy (FindNeighbors).** This is a port of Annoy 1.17.3's `AnnoyIndex<int32_t, float, Euclidean, Kiss64Random, AnnoyIndexSingleThreadedBuildPolicy>`, the type RcppAnnoy 0.0.23 instantiates (as `RcppAnnoy.so`'s symbols show).
- **Why a port, not FFI:**
  - the arithmetic is plain IEEE single precision with no BLAS. There is no vector code (Annoy's AVX paths are compiled out under `-march=nocona`), no FMA, and every reduction is a sequential loop. Scalar Rust reproduces it exactly, on any machine;
  - RcppAnnoy can save R's index to a file, so the port's forest is compared byte for byte (C4);
  - FFI would need a C++ compiler in `envs/rust-dev.yml`, a build step and vendored C++ sources. The workspace is now the standard library plus OpenBLAS's C interface;
  - FFI stays the fallback, should the port fail to be byte-identical.
- **Items:** each embedding row is rounded to `f32`, to nearest even, as C++'s conversion and Rcpp's `as<std::vector<float>>` do. Items are added in cell order.
- **Nodes** have `16 + 4f` bytes for Euclidean and Manhattan: `n_descendants`, the offset `a`, two children and the f-vector. Angular nodes have `12 + 4f` bytes: no offset, and the squared norm Angular stores shares its four bytes with the first child (a union), so an item holds its norm there (M9). A leaf holds up to K = f + 2 item ids with every metric, 32 for 30 dims. Bytes Annoy never writes are zero (`_reallocate_nodes` clears what it adds), so the offset of an item or a leaf is 0.
- **Node ids:**
  - the items take 0…n−1;
  - then, tree by tree, each node takes the next id when it is created. A leaf is created when it is reached, and a split node after both its children. The smaller child is built first. A subset of one item is that item, not a new node;
  - the last 50 ids are copies of the roots.
- **The split** (`two_means`, Euclidean):
  - it picks two distinct random items, then 200 random items. Each is assigned to the nearer centroid, distances weighted by the centroid's count (`ic * dist`), and that centroid becomes `(p*ic + x/1)/(ic + 1)` in float. On a tie, neither moves;
  - the normal is p − q, normalised. The offset accumulates `a += -v*(p + q)/2` in float;
  - each point goes left or right by the sign of `a + v·x`, with a `flip()` at exactly 0;
  - there are up to three attempts while `_split_imbalance`, the larger side's share computed in double and rounded to float, is at least 0.95 as a double. The rounding lets an exact 95% split pass (19 of 20 gives 0.94999999; M9);
  - if the last attempt is above 0.99, the sides are drawn at random until it is not; an exact 99% split counts as above (99 of 100 gives 0.99000001). The node keeps its last `a`, with a zero normal.
- **The search:**
  - a max-priority queue holds pairs of (float priority, node id), with the roots at +∞. Children enter at `min(d, ±margin)`;
  - leaves add all their items, until at least 1,000 candidates have been collected. The candidates are sorted by id and deduplicated, and their distances computed in float;
  - `partial_sort` by (distance, id) keeps the 20 smallest. Distances come back as `sqrt(max(d, 0))`, computed in float.
- **Metrics:** Euclidean for the workflow. Angular (`annoy.metric = "cosine"`) and Manhattan serve the parameter grid.
  - Manhattan builds as Euclidean does (the same normal and offset), with its own distance in the two-means steps and the search.
  - Angular normalises both starting centroids and divides each point by its norm in the two-means updates, skipping zero vectors (their draw is still made). Its margin has no offset. Its distance, `2.0 − 2.0 * pq / sqrt(pp * qq)`, takes the float `sqrt` and computes the quotient and the difference in double, rounded to float on return (`sqrtss`, then `divsd`, `subsd` and `cvtsd2ss` in `RcppAnnoy.so`; M9).
  - Seurat means to convert Angular distances to cosine distances, but `res$dist <- 0.5 * (res$dist * res$dist)` adds a new list element, and the distances it returns are the Angular ones. The port returns those too.
  - The distances feed no graph, so this changes no label.
- **File format:** `annoy.ann` is the node array, as Annoy's `save()` writes it.
- **Threads:** the build is sequential, because one generator runs through all the trees. Queries run in parallel over cells, each result placed by its index.

**C3b. The SNN graph.**
- For each cell and each of its neighbours, the number of neighbours they share is an exact integer.
- The Jaccard value s/(k + (k − s)) is computed in that order, in double, and removed when it is `< prune`.
- The graph is stored as sorted compressed columns, diagonal included.
- The `SCT_nn` graph is the 0/1 kNN matrix.

**C3c. The modularity optimizer** is ported statement by statement from Seurat 5.5.1's `ModularityOptimizer.cpp` and `RModularityOptimizer.cpp`:
- **The network** is built from the SNN graph's strictly lower triangle (`matrixToNetwork`). Modularity function 1 weights each node by its total edge weight; function 2 weights each node by 1 and leaves the resolution unscaled.
- **Local moving:**
  - the nodes are visited in a random permutation, cycling until every node is stable;
  - each node joins the neighbouring cluster with the largest gain, `w(j→l) − k_j·K_l·γ`, evaluated left to right. Equal gains go to the lowest cluster index;
  - a node whose best gain is 0 moves to the last unused cluster;
  - at the end of the pass, the empty clusters are dropped and the others renumbered in increasing order of their ids.
- **The algorithms:**
  - Louvain (algorithm 1): local moving, then the same on the reduced network while it shrinks (`createReducedNetwork`), with the result merged back;
  - multilevel refinement (2);
  - smart local moving (3), through `createSubnetworks`. As written, its loop always runs all its iterations.
- **The rest:** `calcQualityFunction` with the same summation order; the best start, by strict `>`; and `orderClustersByNNodes`.

**C3d. FindClusters' result.**
- **GroupSingletons:**
  - singletons are handled in order of their first appearance among the cells (`intersect(unique(ids), ...)`), and the candidate clusters likewise (`setdiff`);
  - a candidate's connectivity is the long-double `mean()` of the singleton's SNN row over the candidate's current cells, so singletons merged earlier count;
  - the highest connectivity wins. Ties go to `sample(names, 1)` after `set.seed(1)`;
  - a cell with no SNN edges ties at 0 with every cluster, so that draw places it. Every singleton of the tier-P objects (81 in four objects) is such a cell (M10);
  - with `group.singletons = FALSE`, the singletons are labelled `"singleton"` instead; GroupSingletons then returns before drawing and before its message (M10);
  - if every cluster is a singleton, R stops: `sample()` of no candidate fails ("invalid first argument"), and the port stops with R's message. With modularity function 2 at resolution 0.8, 4 of the 27 test objects end so (M10);
  - Seurat's parallel path (`nbrOfWorkers() > 1`, a `future` plan with several workers) calls GroupSingletons without `group.singletons`, so it groups singletons even when asked not to. The workflow and the references run the sequential path, which the port reproduces.
- **Labels and levels:**
  - the labels are the optimizer's ids, as character once a singleton has been merged;
  - in each `res.` column, numeric labels are sorted numerically and come first, then any others alphabetically (Seurat 5.5.1);
  - `seurat_clusters` takes the last resolution's labels, with levels sorted numerically; when a level is `"singleton"`, as text (`"0"`, `"1"`, `"10"`, `"11"`, …, `"2"`, …, `"singleton"`), because Seurat keeps the text when `as.numeric()` warns (M10);
  - two resolutions with the same name (R's `res.<r>`, at 15 significant digits) write the same column, the later overwriting the earlier; the port refuses them instead (M10).
- **Column names:** the graph name, then `res.`, then the resolution as R formats numbers (15 significant digits).
- **Numbering:** clusters are numbered by size before the singletons are merged. The final labels are therefore not always in decreasing size, and the port keeps that.
- **`approxSilhouette`:**
  - centroids and within-cluster variances come from R's `colMeans` and `sum` in long double;
  - each cell's root-mean-square distance to every cluster takes `colSums` over the transposed embeddings;
  - the nearest other cluster is chosen by strict `<`, in level order;
  - the width is (other − own)/max(other, own);
  - its `other` column, the nearest other cluster, is written as `silhouette_other`.

**C3e. Neighbourhood purity,** as the workflow calls `bluster::neighborPurity` (1.20.0) on BiocNeighbors 2.4.0.
- **The search is exact, so only its arithmetic matters, not its algorithm.**
  - knncolle computes each Euclidean distance squared, in double, as `out += delta * delta` over the dims in order, and compares the squares.
  - Any exact search that computes and compares distances in that order finds the same neighbours. `knn`'s distance kernel already sums in that order (`fields::rdist`'s); only its selection changes.
- **Steps:**
  1. each cell's distance to its 50th nearest other cell (`findDistance`): the 50th smallest squared distance to the other cells, then its square root. The cell itself, at distance 0, is excluded. BiocNeighbors caps k at n − 1, with a warning (M12);
  2. the radius: R's `median` of those n distances. With an even n, it is the long-double mean of the middle two;
  3. each cell's neighbours (`findNeighbors`): every other cell whose squared distance is `<=` the radius times itself, in double (knncolle's `denormalize`). Squaring a square root doesn't always give back the starting value, so the comparison is computed exactly as written;
  4. the weights: 1/(cluster size) per cell (`1/table(clusters)`);
  5. per cell, one sum per cluster (`sum_neighbor_weights`): the cell's own weight, then each neighbour's weight added to its cluster's sum. Within a cluster every added weight is the same, so the order of the neighbours doesn't change the sums;
  6. the total: R's `rowSums` over the clusters in level order, in long double. The purity is the own cluster's sum divided by the total. A cell always counts itself, so the total is never 0.
- **Memory and time:** there is no n × n matrix. The distances are computed for tiles of 8 cells against blocks of 256 cells and consumed at once (M12): step 1 keeps each cell's 51 smallest squared distances (the cell itself among them), and step 3 counts the cells within the radius by cluster. That makes two passes over all pairs: about 4·10¹¹ multiply-adds on the 79,409-cell objects, spread over threads by tile, each result placed by its cell.
- **Where KMKNN could differ.** KMKNN skips groups of cells by the triangle inequality, with bounds computed in floating point.
  - KMKNN computes and compares every pair it visits exactly as the exhaustive search does, so it can only drop cells. In exact arithmetic its bounds never drop a cell that belongs in the result. With rounding, they can drop one only if the pair's distance lies within a margin of the radius (step 3), or if another cell's squared distance lies just above the cell's 50th (step 1).
  - The margin is not a few units in the last place: it grows with the data's extent, B (any cell's distance to any k-means centre, bounded by the cells' bounding box), times about 2(dims + 3)·2⁻⁵³. On the reference objects it is 220 to 12,760 ulps of the radius squared (M12). Its derivation from knncolle's code as BiocNeighbors 2.4.0 builds it is in `crates/knn/src/purity.rs` and the M12 report.
  - The Rust search reports every pair that close, as a certificate, each labelled by kind. If none is reported, the result is identical to KMKNN's, whatever KMKNN's k-means did.
  - **The median pair.** When the radius is a cell's own 50th distance (always, with an odd number of cells), that cell and its 50th neighbour lie on the radius by construction, and the certificate flags them, both ways, whenever they are within it (kind `median_pair`; anything else is `other`). On the 34 reference objects nothing else is flagged, and R's KMKNN kept every flagged pair (M12).
  - **M12's decision point, settled:** the user chose to keep the exhaustive result, report every flagged pair (`summary.json`, the stage dumps, the report) and grade the certificate "flagged, reported" rather than failing; M17's saved purities check the flagged pairs. A KMKNN port can follow (C6): ⌈√n⌉ centres, k-means++ seeded with 6523 through `std::mt19937_64`, Hartigan–Wong refinement, and the bounds as written; the upper bound is compiled out (`KNNCOLLE_KMKNN_USE_UPPER` is undefined).
- **`neighborPurity`'s other output,** `maximum`, is the cluster with the largest share, ties to the first (`max.col`). It is written as `purity_maximum`.

**C3f. Corrected counts and the export.**

*The corrected counts* port sctransform 0.4.3's `correct()`, which `vst()` itself calls when Seurat passes `return_corrected_umi = TRUE` (`do.correct.umi`, the default), with no `scale_factor`. (`correct_counts()`, which recomputes the residuals, serves only `SCTransform.default`'s `conserve.memory` path; M8 corrected this.)
- **The residuals are vst's own:** the Pearson residuals of every model gene and cell, (y − μ)/√max(μ + μ²/θ, `min_variance`), as vst computes them in bins of 500 genes (B3a step 6). `correct()` reads them before vst clips them at ±√N, so they are floored at `min_variance` but not clipped. That matters: in `soupx_tenx_test`, 87 of the residuals `correct()` reads lie beyond the clip range (M8's instrumented runs count them).
- **The regressors:** each cell's `[1, log_umi]` with `log_umi` replaced by its median over all cells (R's `median`, through `apply`).
- **For each bin of 500 model genes,** in the counts' gene order: μ at the median depth is exp of the regularised parameters times those regressors (`tcrossprod`, the OpenBLAS `dgemm` call R makes, with the same shapes); its variance is μ + μ²/θ (μ where θ = ∞), not floored; the corrected value is μ + residual·√variance.
- **Rounding:** `round(x, 0)` (half to even), negatives set to 0, zeros dropped (`make.sparse`). The results are integer counts, stored sparse.
- **The rest of the assay:** `data` is their `log1p` (glibc's), and `nCount_SCT` and `nFeature_SCT` are their column sums and nonzero counts.
- They are computed only when asked for (`scrust cluster --export`, `scrust sctransform --corrected-counts`), because clustering doesn't need them.
- **In S2d's pass (M13).** They are made in the same pass as vst's residuals, from each residual before vst clips it: per bin, R's `dgemm` at the median depth runs first, in the product buffer that the bin's own product then fills, and is kept as its runs of equal values per gene (in exact arithmetic every cell has the same regressors; the kernel's blocks of columns can differ in their last bits, and the runs keep R's bits where they change). Each gene's corrected counts are kept sparse, as integers, and transposed into compressed columns at the end: no dense genes × cells matrix, and no product buffer beyond S2d's two.

*The export* keeps the original counts, the normalised data and the per-cell metadata together, as plain files. `scrust cluster --export` writes all of it; `scrust sctransform --corrected-counts` writes the SCT part alone:

```
<out>/
  README.txt                       what each file holds and how to load it (C3g)
  summary.json                     the manifest: every file's role, scale, shape, and row and column identifiers;
                                   provenance (scrust version, command line, the input's path and sha256,
                                   the R functions reproduced, parameters, seeds)
  metadata.tsv                     one row per cell (C3's outputs)
  counts/                          the input counts (its matrix, barcodes and features files, as the
                                   readers found them), copied byte for byte: the export's only 10x directory
  sct/                             the SCT assay, never in 10x layout:
    corrected_counts.mtx.gz        Seurat's SCT `counts` (integer Matrix Market)
    log1p_corrected_counts.mtx.gz  Seurat's SCT `data`
    scale_data.npy                 Seurat's SCT `scale.data`: the variable features' residuals
    sct_features.tsv.gz            the model genes (both matrices' rows), in the counts' order
    sct_cells.tsv.gz               the cells (their columns)
    cell_attr.tsv, gene_attr.tsv, model_pars.tsv, model_pars_fit.tsv, variable_features.tsv
                                   the model, in `scrust sctransform`'s layout
  pca/, neighbors/                 as in C3's outputs
  seurat_clusters.tsv, clusters.tsv, ...   as without --export
```

*How it guards against being taken for counts:*
- **No 10x names for normalised data.** No directory holding normalised data has a `matrix.mtx`, `barcodes.tsv`, `features.tsv` or `genes.tsv` file, and no normalised file's name ends in `matrix.mtx(.gz)`. Seurat's `Read10X` and scanpy's `read_10x_mtx` (even with its `prefix=` argument) therefore fail on `sct/` and on the export's top level. Tests check both.
- **Each normalised file says what it holds.** Comment lines right after the Matrix Market banner state what the matrix is, that it is not raw counts, how it was made (the scrust version and command) and the input's sha256 (each input file's, as `sha256sum` prints them). The command leaves out the options that change no value of the file (`--out`, `--threads`, `--keep-stages`, `--dump-stages`, ...), so the files do not depend on them; the manifest keeps the command line as given. Matrix Market readers skip comments, and Cell Ranger's own matrices carry one, so the files stay readable.
- **The manifest gives every file a role and a scale** (`raw_counts`, `corrected_counts`, `log1p_corrected_counts`, `residuals`, …; the schema, with every role and scale: [`docs/output_manifest.md`](output_manifest.md)). The loaders put a matrix only into a slot meant for its scale, and refuse a file whose role doesn't fit.
- **The only 10x directory is `counts/`,** which holds the raw counts, as A3 requires.

*One manifest for every command.* From M13 on, every scrust command's `summary.json` gains a `files` section in this schema, `scrust doubletfinder`'s included (`cells.tsv`, the sweep tables, `singlets/`). One loader per language therefore reads any scrust output. The schema is versioned (`scrust-files`, version 1) and documented in [`docs/output_manifest.md`](output_manifest.md), which the loaders are written against; each command checks its manifest against its directory before writing it, and `scrust validate manifest --dir <dir>` checks any output.

*Nested outputs (M15; the user's decision of 2026-11-18, schema version 1 kept).* A subdirectory that is itself a scrust output (`scrust doubletfinder`'s `clusters/` and `singlets_clusters/`, C3h) is a complete one: its own `summary.json` and manifest, as the command it reproduces writes them. The parent's manifest lists that `summary.json` alone, with the role `nested_output` (format `json`, scale `none`), its size and its SHA-256; every other file of the nested directory is in the nested manifest, not the parent's. The checks (`Manifest::check`, so `scrust validate manifest` too) recurse into it, and refuse any listed path that is absolute or has a `..`, so a nested output cannot escape its parent. Readers ignore the roles they do not use, this one included: the loaders find a parent's own files by role, one file per role, as before, and a nested output loads on its own (`load_seurat("<out>/singlets_clusters")`, `add_scrust(obj, "<out>/clusters")`), so its files never shadow the parent's (two `raw_counts` with `--recluster-export`, or the singlets' metadata on the DoubletFinder object). The clustering's numbers are in the nested `summary.json`; the parent's `result` gives each nested clustering's directory, cells, clusters and levels.

*Which routes export (M13).* Only a run from the counts (`scrust cluster --counts ... --export`): the export copies the input counts, and the corrected counts need vst's residuals of every model gene before clipping, which only SCTransform's own pass has (`scrust sctransform` keeps the variable features' clipped residuals). The staged starts (`--sct`, `--pca`, `--snn`) refuse `--export` with that reason; `scrust sctransform --corrected-counts` writes the SCT part alone.

*Why plain files rather than h5ad written by Rust:*
- **Plain files keep A3's formats and the workspace's dependencies** (the standard library and OpenBLAS). Writing h5ad needs an HDF5 writer: libhdf5 linked through FFI, or our own writer for a complex format. Either way, anndata's on-disk spec has to be tracked as it changes.
- **A Seurat object can't come from Rust anyway.** Rebuilding a real SCT assay needs R and Seurat's classes, so an R loader is needed whatever the container.
- **h5ad and `.rds` files come from the loaders when wanted** (`write_h5ad`, `saveRDS`), each also as a one-line command.
- Reading 10x HDF5 (A3, later) is a separate, smaller matter.

**C3g. Loaders.** Small packages in the repo, `loaders/R/scrustio` and `loaders/python/scrustio`, read any scrust output through its manifest (schema `scrust-files` 1, [`docs/output_manifest.md`](output_manifest.md)):

| Object | Raw counts | SCT corrected counts and their log1p | Residuals (variable features only) | Metadata, PCA, graphs |
|---|---|---|---|---|
| Seurat (R) | `RNA` assay, `counts` layer | an `SCTAssay` named `SCT`: `counts` and `data`, with the `SCTModel` rebuilt from the model files as SCTransform makes it | the SCT assay's `scale.data` | `meta.data`, with factors in their levels' order; the `pca` reduction; the `SCT_nn` and `SCT_snn` graphs; identities from `seurat_clusters`; default assay `SCT` |
| SingleCellExperiment (R) | the `counts` assay | `altExp(sce, "SCT")`, with assays `corrected_counts` and `logcounts` (the model genes only); the `SCTModel`'s feature attributes as its `rowData`, its cell attributes as its `colData`, its other slots and the variable features in its `metadata()` (M14) | `altExp(sce, "SCT_scale_data")`, assay `scaledata`, rows in `VariableFeatures()` order | `colData`; `reducedDim(sce, "PCA")`, with the loadings as its `rotation` (and the standard deviations and total variance as attributes); the `colPairs` `SCT_nn` and `SCT_snn` |
| AnnData (Python) | `layers["counts"]` | `X` = their log1p (Seurat's `data`), with scanpy's `uns["log1p"]`; `layers["sct_corrected_counts"]`. Genes outside the model are 0 there, flagged by `var["sct_modelled"]`; the model in `uns["sct_model"]` (M14). `X` stays empty for outputs without SCTransform's data (`scrust doubletfinder`'s) | `obsm["sct_scale_data"]`, a data frame with the genes as columns, in `VariableFeatures()` order; `var["sct_variable"]` | `obs`, with categoricals in their levels' order; `obsm["X_pca"]`, `varm["PCs"]` (0 outside the PCA's genes), `uns["pca"]` (Seurat's standard deviations, the variances, the total variance, the PCA's genes); `obsp["sct_nn"]` and `obsp["sct_snn"]`, with `uns["sct_snn"]` (its `connectivities_key`) for scanpy's `neighbors_key` |

- **The rule:** normalised data goes only into slots meant for normalised data. The corrected counts never go into a raw-count slot (Seurat's `RNA` `counts` layer, the SingleCellExperiment's `counts` assay, AnnData's `layers["counts"]`), and the raw counts always come from `counts/` (or `singlets/`). In Seurat the corrected counts go into the SCT assay's `counts` layer, where SCTransform keeps them and FindMarkers reads them (the table above, and the acceptance test below). Each slot takes exactly one role and one scale of the manifest (`docs/output_manifest.md`, "For loaders"), and every loader refuses a file offered to another (M14).
- **The Seurat loader's acceptance test:** FindMarkers on a loaded object must reproduce the workflow's marker tables exactly (C1, K13). That holds only if the loader:
  - puts the corrected counts in SCT `counts` and their log1p in `data`;
  - keeps the model genes in the counts' order, since exact ties in FindMarkers' sorted output keep the feature order;
  - builds exactly one `SCTModel`;
  - gives `seurat_clusters` its saved level order (the clusters FindMarkers is run for). The combined table lists the clusters in the order the workflow combined their files, not in level order (C4, "Markers").
- **The residuals** cover only the variable features, so they go where a different set of genes is allowed: Seurat's `scale.data`, an alternative experiment, an `obsm` table. Seurat keeps `scale.data`'s rows in the SCT assay's gene order, not in `VariableFeatures()` order (M8, every object and both assay paths); RunPCA reorders them, so the PCA's loadings follow `VariableFeatures()`. The Seurat loader keeps both orders.
- **Other commands' outputs:** `scrust doubletfinder`'s calls become metadata columns, named as DoubletFinder names them (`pANN_<pN>_<pK>_<nExp>`, `DF.classifications_<pN>_<pK>_<nExp>`), and `singlets/` loads as raw counts; `scrust sctransform --corrected-counts` loads as the SCT assay alone (it holds no raw counts). `add_scrust()` (R) adds an output's per-cell columns (DoubletFinder's calls, the cluster labels with their levels, the scores) to an object the user already has, by barcode (M14).
- **How the Seurat object is built (M14).** With the calls the workflow's chain makes it with, so that every incidental slot is Seurat's: `CreateSeuratObject()` on the raw counts; the SCT assay as SCTransform.Assay assembles it (`CreateAssayObject()` on the corrected counts, the variable features, `SetAssayData()` for `data` and `scale.data`, which puts `scale.data`'s rows into the assay's gene order), as an `SCTAssay` with one `SCTModel` named `model1` and `assay.orig` RNA, added with `[[<-` (which computes `nCount_SCT` and `nFeature_SCT`); the reduction with `CreateDimReducObject()` as RunPCA.default makes it; the graphs with `as.Graph()`; the identities from `seurat_clusters`. Feature names follow Seurat's rules (`Read10X()`'s `make.unique()`, `_` and `|` replaced by `-`), mapped onto every list of features of the output.
- **The SCTModel's `cells_step1` (M14).** The model's cell attributes mark the cells vst() fitted on in its first step: all of them up to `ncells` (5,000), else `sample(colnames(umi), ncells)`, the first draw after SCTransform's `set.seed()`. The export does not list them; it records the seed and `ncells`. Decided (the user, 2026-11-18, on the coordinating session's recommendation, with its conditions): the R loader draws them again, with no export or schema change, on these conditions:
  - Everything comes from the export: the seed and `ncells` from the manifest's parameters and seeds, the cells in `counts/` order (vst's `colnames(umi)`), and `n_cells = min(ncells, cells)`, drawn only when it is below the number of cells.
  - The draw does not depend on the caller's session: R's default generator kinds are set for it, and the caller's kinds and `.Random.seed` are restored afterwards (removed again if there was none).
  - K11 compares `cells_step1` on its own with every saved object (every cell on tier T, the draw on the six tier-P objects above 5,000 cells), and M17's comparison includes it.
  - A self-check is added only if it is cheap and needs no new file. There is one: vst's next draw, from the same stream, picks the step-1 genes the export lists in sampling order (`sct_model_pars`). The loader makes that draw too, from the raw counts with sctransform's own functions, and refuses the output if the list differs.
  - The check must never make the loader unusable. It runs, and can refuse, only under what it mirrors and was validated with: R 4.5.3, sctransform 0.4.3, on Linux. The weighted draw depends on sctransform's internals, R's `density()` (changed in R 4.4.0) and the C library's `log()` and `exp()`. Elsewhere the cells are drawn without it, with one warning.
  - The R package's README and the report say so.

  The SingleCellExperiment carries the same `cells_step1` (the model's cell attributes in `altExp(sce, "SCT")`'s `colData`). The Python loader does not reproduce R's generator and leaves `cells_step1` out above 5,000 cells.
- **Seurat's data layer is read, not recomputed (M14).** Its values are the C library's `log1p` (R's); numpy's `np.log1p` differs from it in the last bit for some values (13,457 of 65,546 on a tier-T export, numpy 2.5.5). The loaders read `sct_data` and check it against the C library's `log1p` of `sct_counts`.
- **What the loaders do not rebuild** (the export does not hold it): the `umap` reduction (not part of the chain; it changes nothing downstream, M8), the `commands`, other workflow steps' metadata columns (`percent.mt` unless the output computed it, C3j, which the loaders then load as a double column; DoubletFinder's and scDblFinder's columns on their clustered outputs; the emptyDrops objects' `nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode` and `sizeFactor` are loaded since M31, with scuttle's `logcounts` as the RNA `data` layer, when the output holds them: `scrust emptydrops --cluster-export`, option A of E3), and the RNA assay's v3 `Assay` class on the emptyDrops path (the loader makes the `Assay5` `CreateSeuratObject()` makes, with the same counts). The export adds bluster's `silhouette_other` and `purity_maximum`, which the workflow drops.
- **Packaging:** an R package (Matrix, SeuratObject and jsonlite, plus Seurat or SingleCellExperiment for those objects) and a Python package (numpy, scipy, pandas, anndata). Each has a one-line command that writes `.rds` or `.h5ad`. Both are tested in hermetic envs (A2).
- **Versions:** the Seurat loader builds Seurat 5.5.1's and SeuratObject 5.4.0's classes, and checks the installed versions. With other versions it carries on and warns that they are untested.

**C3h. Clustering on the fly.** The crates are libraries: `doubletfinder` already calls `sctransform` and `pca` in-process. The chain becomes a library entry point in `cluster` too (M15).
- **The entry point,** `cluster::chain::cluster_counts(counts, &ChainParams, threads, Options, observer) -> Clustered`, under A3's in-memory rule:
  - **In:** the counts in memory, `scio::Counts` (the matrix in `dgCMatrix` layout with its barcodes and its features file's lines), borrowed or taken (`Cow`). Taken, the matrix is freed as soon as SCTransform's setup has kept the rows it needs; borrowed, the caller keeps it for its own work.
  - **Out:** a complete typed result, `Clustered`: the cells and features; `nCount_RNA` and `nFeature_RNA`; FindClusters' result with `seurat_clusters` (`scio::Factor`, the labels with their levels); silhouette and purity when asked; every stage's summary for `summary.json` (SCTransform's, RunPCA's and FindNeighbors', R's digests of `.Random.seed` and `scale.data`); and, as `Options` asks, what the files need: RunPCA's and FindNeighbors' results (`keep_reductions`), and SCTransform's model, `scale.data` and corrected counts (`keep_sct`, with `correct` for the export).
  - **No file I/O.** An observer sees each stage by reference as it is made (the stage dumps, the timings) and keeps nothing. Each stage is freed once the next has what it needs, unless the result keeps it: the kept genes' counts and the full residual matrix always go; `scale.data` goes after RunPCA unless the model is kept; FindNeighbors' index and lists go once the SNN graph is made, unless kept. The corrected counts are computed only when asked.
  - **Writing:** `cluster::chain_output::Writer::write_clustered` writes the result through the same code as the staged starts, so every route writes the same bytes. `scrust cluster --counts` is a thin read–call–write layer over it (`run_counts`); the staged starts (`--sct`, `--pca`, `--snn`) keep their observer-only form (`from_scale_data`, `from_embeddings`, `from_snn`), which writes each stage as it is made.
- **An entry point, not tool code:** `scrust doubletfinder` calls it in Step 2 (the hook and the re-clustering below), and the decontX and SoupX ports will call it in their own steps. `scrust doubletfinder`'s options are a thin layer over it.
- **The hook:** `scrust doubletfinder` given no `--clusters` clusters its own input. It takes the same parameters and presets as `scrust cluster`, through `--cluster-preset` or `--cluster-params <file.toml>`, and the scores through `--cluster-stats` (none by default; the file's `[stats]` when it has one). The preset defaults to `workflow` (or the file's), as the tool's other defaults are the workflow's. `--cluster-levels` and `--from-stages` need `--clusters`.
- **`vars.to.regress` and `percent.mt`** (M15b, C3j): both parameter files (`--cluster-params`, `--recluster-params`) take the `[sctransform]` keys, and `--cluster-metadata` and `--recluster-metadata` give each clustering a `--metadata` table; `clusters/` and `singlets_clusters/` then hold what `scrust cluster --counts` writes with the same options.
- **`--clusters` stays,** for three reasons: the original tools take labels; users may have curated annotations; and in the workflow, SoupX and decontX share one base object's labels. With `--clusters`, every output stays as before, byte for byte.
- **Memory:** only the labels (and the scores, when asked) are kept. The counts, read once, are borrowed by the chain and then taken by DoubletFinder. The chain runs before DoubletFinder's own work, and DoubletFinder's SCTransform on more cells (the doublets added) still sets the peak (M15 measured it). One thing had to be added (M15): glibc raises its mmap threshold each time a large block is freed, so after the chain's buffers were freed, DoubletFinder's medium-sized blocks came from the heap and stayed resident, raising its peak by up to 16% above M7's runs on small objects (on one, the process held 210 MB when DoubletFinder began, where the run given the labels held 56 MB). At the hand-off, after the chain, `scrust doubletfinder` therefore fixes the threshold at its default, 128 KiB, and returns the free pages (`scio::memory::settle`: glibc's `mallopt` and `malloc_trim`; A3's in-memory rule); runs given `--clusters` are untouched, memory included.
- **Outputs:** `clusters/`, a nested `scrust cluster` output (C3f) with the labels it computed in `--clusters`' layout (`seurat_clusters.tsv`, `seurat_clusters_levels.txt`), FindClusters' other label files, `metadata.tsv` (with silhouette and purity if asked) and its own `summary.json` with the clustering's numbers, each as `scrust cluster --counts <input>` writes it; no `pca/`, `neighbors/` or `sct/`. The DoubletFinder run's `summary.json` says where it is (`result.clustering`: the directory, cells, clusters and levels).
- **The check (K12):** the workflow clustered DoubletFinder's 150 inputs with this same chain. So `scrust doubletfinder` clustering on the fly must reproduce their labels and levels, and M7's 150 saved outputs exactly, with no new R runs.
- **Re-clustering the singlets** (`scrust doubletfinder --recluster`; the user's request of 2026-11-18). The workflow's `doubletfinder.R` re-clusters the singlets before saving them: `subset()`, then `SCTransform(seed.use)`, `require_min_cells_for_pca(context = "doubletfinder")`, `RunPCA`, `RunUMAP` (left out, C1), `FindNeighbors(dims = 1:30)`, `FindClusters`, `add_silhouette_to_metadata`. With `--recluster`, after the calls:
  - the counts are read again (they were freed for the final run, as since M6b), the singlets kept in memory (`scio::Counts::keep_cells`, in place) and written as `singlets/`, each file digested as it is written; then the singlets go to the entry point from memory, taken. `singlets/` is not read back;
  - it takes the same parameters and presets as `scrust cluster` (`--recluster-preset`, default `workflow`; `--recluster-params`), and `--recluster-export` writes the export (`--export`'s meaning: `counts/` is a copy of `singlets/`); off by default;
  - `singlets_clusters/` holds what `scrust cluster --counts <out>/singlets` writes (with `--export` too), byte for byte, through the same code, as a nested output; its `summary.json` differs from that command's only in the timings and the provenance's command line, the one given (its `command`, which the normalised matrices' comment lines give, is `scrust cluster --counts <out>/singlets --preset ...`, the command whose values it reproduces). The PCA guard's message names `doubletfinder`'s context, as R's does;
  - the peak is the larger of DoubletFinder's and the chain's, not their sum: DoubletFinder's stages are freed before the re-clustering starts. M15 measured it: on none of the 150 inputs did the re-clustering raise the run's peak, which DoubletFinder's own phases set, so no allocator setting is needed there.
- **Later tools:** the SoupX and decontX ports call the same entry point in their own steps. For decontX it is a requirement (A7b): its port takes `--clusters`, clustering on the fly, or decontX's own clustering (UMAP, then DBSCAN) with the workflow's fallback when there are fewer than two clusters. Porting decontX's own clustering, and choosing the default, belong to decontX's planning, not to Step 2.

**C3i. What exactness requires.** Each of these hazards is tested on purpose:
- **Float conversion:** R rounds the embeddings to float twice, at `addItem` and at the query. The port rounds once and reuses the result, which is the same value. Float distances convert back to double exactly.
- **Float arithmetic in Annoy:** the operation order of `two_means`, `create_split`, `normalize`, the margins and the distances, including the conversions from integer to float, and `sqrt` in float.
- **Tie orders:**
  - the queue pops equal priorities by the larger node id; +0 and −0 compare equal. The port copies libstdc++'s heap moves (`push_heap`, `pop_heap`, `partial_sort`), so even the NaN distances of overflowing inputs come out in R's order (M9's edge cases);
  - `partial_sort` keeps equal distances by the lower item id. Duplicated cells (identical embeddings) produce such ties, and a cell can then be missing from its own neighbour list, as in R;
  - the optimizer breaks equal gains by the lowest cluster index, and equal modularities by the first start;
  - `stable_sort` numbers equal-sized clusters in their previous order;
  - GroupSingletons breaks ties by R's random draw, not by order.
- **Summation orders in the optimizer:** the node weights; the cluster weights, updated by `+=` and `−=` in visit order; the reduced network's edge weights; the modularity. A difference in the last bit can flip a near-tie, so each sum is copied as written, never rewritten.
- **Cluster-ID ordering:** numbering by size before the singletons are merged; numeric level sorting; character labels after a merge.
- **PCA's last bits** depend on the OpenBLAS kernel (A5b). Rounding to float absorbs most differences, but not all. End-to-end runs therefore use the reference's profile, and the full panel uses each job's CPU type.
- **The emptyDrops objects' v3 assay** takes `SCTransform.Assay` directly. M8's instrumented runs check that it gives the same RNG checkpoints and outputs as the v5 path.
- **Purity:** the squared distances' summation order; the exact 50th distance, never an approximation; R's `median`; the radius squared in double and compared with `<=`; the long-double `rowSums`; and C3e's certificate, whose flagged pairs are reported (M12).
- **Corrected counts:**
  - the same `dgemm` calls as R, with the same bin shapes. The kernel's last bits can move a value across a .5 boundary, so exact checks use the reference's kernel;
  - vst's residuals as `correct()` reads them, floored at `min_variance` but not yet clipped; θ = ∞; `round` half to even; glibc's `exp` and `log1p`.

**C3j. `vars.to.regress` and `percent.mt` (M15b).** The user's request of 2026-11-19: "many researchers might want to regress percent.mt (or even some other features). And, the regular expression itself might not consistently recover mtDNA symbols if they are coded differently in an annotation. [...] Can we create an option for regressing on percent.mt, and an option to either use the current regex, or supply a list of mitochondrial gene ids? The behavior of not using vars.to.regress should be the default". Decided the same day: both the workflow (a separate session, branch `vars_to_regress_dev`) and scRust get the options, with the same names and rules; a list holds gene ids, matched against `features.tsv`'s column 1; the regression takes a list of variables.

*The code path, as researched in the pinned env* (`validation/R/regress_vectors.R`: every function named here, installed, is `identical()` to the source tarball's; the code path's facts below):
1. **`SCTransform.Seurat`** takes `latent.data <- object[[vars.to.regress]]` (the meta.data columns of those names) and passes meta.data as `cell.attr`; `.StdAssay` (v5) wraps each counts layer in a v3 `Assay`, the emptyDrops objects reach `.Assay` directly, and `SCTransform.default` stops unless every name is a meta.data column. `vars.to.regress` does not reach `vst()` (its model stays `y ~ log_umi`): the fits, the residual statistics, the variable features and `correct()`'s corrected counts are those without it.
2. **The second regression.** `SCTransform.default` takes the variable features' residuals (`vst.out$y[top.features, ]`), clips them to `clip.range`, then calls `ScaleData(scale.data, vars.to.regress, latent.data, model.use = "linear", use.umi = FALSE, do.scale = FALSE, do.center = TRUE, scale.max = Inf, block.size = 750)`. With the sequential `future` plan, `ScaleData.default` calls `RegressOutMatrix()` once on all rows (rows of `scale.data` named like a variable would be added as covariates): `qr <- lm(GENE ~ v1 + v2 + ..., data = cbind(latent.data, GENE = row 1), qr = TRUE)$qr` once, then `qr.resid(qr, y = row)` for every row. Then `FastRowScale` centres each row (`rowMeans2(na.rm = TRUE)`; the blocks of 750 rows change nothing) and `NA` becomes 0.
3. **The QR** is LINPACK's `dqrdc2` as R modifies it (`lm.fit` → `Cdqrls` → `dqrls`, `tol = 1e-07`): Householder reflections with a limited column pivoting that moves a column whose norm falls below `tol` times its original norm to the right-hand edge, and the rank. `qr.resid()` returns `y` at rank 0, else `dqrrsd` → `dqrsl(job = 10)`: `Q'y`, its first `rank` entries zeroed, multiplied by `Q`. An all-zero covariate (`percent.mt` where no feature matches) is moved to the edge and leaves rank 1: the regression on the intercept alone; a constant or collinear covariate goes the same way. `Cdqrls` stops on a non-finite value; `lm()`'s `na.omit` drops a cell with a missing value, and `qr.resid()` then stops on the row count.
4. **BLAS.** `dqrdc2` and `dqrsl` are Fortran in `libR.so`, without FMA, and call OpenBLAS's `dnrm2`, `dscal`, `ddot` and `daxpy`, whose kernels sum in different orders and fuse multiply-adds: every row's `qr.resid` is kernel-dependent, so R's own runs differ across kernels in the last bits of most of `scale.data` (M15b measured it).
5. **The v5 path** keeps the regressed values: `.StdAssay`'s `FetchResiduals()` finds every variable feature in `scale.data` and computes none again (it reorders the rows to the assay's gene order).
6. **`PercentageFeatureSet()`** (Seurat 5.5.1): the features (given, or `grep(pattern, rownames)`), intersected with the layer's row names (repeats and unknown names drop), `colSums()` of their rows (Matrix's `Csparse_colsum`: double, stored order), divided by meta.data's `nCount_<assay>`, times 100. R's `grep(perl = FALSE)` is TRE, where `(?i)` makes `"(?i)^mt-"` match `m`/`M`, `t`/`T`, `-` at a name's start; the names are Seurat's: `Read10X()`'s `make.unique()` of column 2, then `CreateSeuratObject()`'s `_` and `|` to `-`, so `mt_Co1` matches as `mt-Co1`.

*The port:*
- **`rcompat::linpack`:** `dqrdc2`, `dqrsl` (job 10, `QrResid`) and `lm_qr`, statement by statement, through OpenBLAS (`daxpy_` and `dscal_` join `ddot_` and `dnrm2_`); each Householder vector passed as a contiguous copy with `qraux(j)` in place of `x(j,j)`, as `dqrsl` swaps it in for the call. **`sctransform::regress`:** `Regression` (the QR, once) and `regress_rows` (threads share the rows); `residuals_with` and `finish_full` regress `scale.data`'s clipped rows before the centring, then set NaN to 0; `SctParams::vars_to_regress`. Without it the code path is the one before M15b, unchanged.
- **`scio::features`:** Seurat's row names (`make_unique`, R's `do_makeunique`), the pattern as TRE matches it, id lists, and `Counts::percent_feature_set`. **`cluster::covariates`:** `percent.mt`'s definition (`MtGenes`), its computation and record (`PercentMt`), the covariates' names and values; `chain::cluster_counts_with` takes them in memory (`CellCovariates`, A3), computes `percent.mt` before SCTransform and hands the QR to it.
- **The options (shared with the workflow):** `--vars-to-regress <name>[,<name>...]` (`[sctransform] vars_to_regress`), none by default: `percent.mt`, `nCount_RNA`, `nFeature_RNA`, or a numeric column of `--metadata`, read as R's `read.table()` reads numbers (`R_strtod`, `rcompat::as_numeric`); an unknown or repeated name, or a missing, non-numeric or non-finite value, is an error. `--mt-genes <file>` (`mt_genes`; relative to a parameter file's directory): one id per line, each line trimmed, blank lines and lines starting with `#` skipped, matched against column 1 (each feature once); ids not found are reported and skipped, none found is an error. Without it, the workflow's pattern on Seurat's row names. No feature matched and `percent.mt` regressed: an error naming `--mt-genes`; not regressed: zeros, with a warning. `percent.mt` is written (`cell_metadata.tsv` of `scrust sctransform`, `metadata.tsv` after `nFeature_RNA`) when asked for: by `--vars-to-regress percent.mt`, `--mt-genes` or `--percent-mt` (`percent_mt`). Without any, every output is byte for byte what it was.
- **Refused besides** (R would not regress the column as named): a name that is not syntactic in R (`make.names(x) != x`, reserved words included), `GENE` (the formula's response), a name that is also a feature's; the staged starts (`--sct`, `--pca`, `--snn`) given the options (the regression is SCTransform's; `percent.mt` reaches them in `cell_metadata.tsv`); `scrust sctransform --metadata` without a regressed column.
- **Records:** `run.parameters.sctransform` (`vars_to_regress`, `percent_mt`, `mt_genes`, only when set); `result.sctransform.regression` (the covariates, the QR's columns, rank, pivot and tolerance) and `result.sctransform.percent_mt` (the pattern, or the file and its SHA-256; the features matched, their number and the first 50; the ids not found, their number and the first 10; the cells at 0); `run.notes` (the warnings); the `--mt-genes` and regressed `--metadata` files digested in the provenance, and `--metadata` kept in the command when its columns are regressed.
- **`scrust doubletfinder`:** the parameter files of clustering on the fly and of the re-clustering take the `[sctransform]` keys, and `--cluster-metadata` and `--recluster-metadata` give `--metadata`. DoubletFinder's own SCTransform never regresses, as DoubletFinder's R code calls it.
- **Not as the workflow's saved objects:** `percent.mt` is always the RNA counts' share (the shared rule), where `doubletfinder.R` and `scdblfinder.R`, as they ran, computed the SCT assay's (C1). The user decided (2026-11-19) that the workflow computes it on the RNA assay everywhere, with or without the regression, so only the objects saved before that hold the SCT assay's.
- **Grading across kernels** (decided 2026-11-19): the regression makes R's own `scale.data` differ across kernels in most of its entries, beyond `[clustering.floor.kernel]`. A run that regressed is graded against `[clustering.floor.kernel_regressed]`, R against R across kernels with the regression, measured on M15b's cases (T, P and the two other objects) as M8 and M11 measured `[clustering.floor.kernel]`, and used only when both runs record the same non-empty `vars.to.regress`; `[clustering.floor.kernel]` and every unregressed grading stay as they were. Exactness against R's run of the same profile stays the main criterion (C5's K14).

### C4. Validation data

**Reference runs** (A4) use the workflow's calls and seed, in the pinned env:
- **`export_clustering.R`:**
  - from each saved object: the RNA counts layer as stored (the chain's input); `seurat_clusters` and `SCT_snn_res.0.8` with their levels; `nCount_SCT`, `nFeature_SCT`, and the silhouette and purity columns;
  - for T and P also: the SCT assay's three layers and its `SCTModel`'s slots; the PCA (embeddings, loadings, stdev); the variable features; and both graphs' slots as stored;
  - existing exports are reused. M2 and M7 already hold the counts and `seurat_clusters` of the 150 DoubletFinder inputs, and M6b and M7 the counts of the 150 DoubletFinder outputs.
- **`reference_clustering.R`:** the direct run, on an export, with the workflow's calls, UMAP included. It builds the object as the workflow's script did (a v3 `Assay` for the emptyDrops objects) and writes complete outputs as plain files. Each run must reproduce its object's saved labels and levels, silhouette widths, purities and SCT layers.
- **`instrumented_clustering.R`:** the same run, also dumping every stage:
  - SCTransform, as M2's S2a–S2d;
  - the PCA and the RNG checkpoints;
  - the float items (`getItemsVector`);
  - the index file, saved with `save()` from a second, identical build: Annoy's `save()` reloads the file and re-derives the roots;
  - every cell's neighbours and float distances;
  - both graphs;
  - purity's intermediates: each cell's 50th distance, the radius, and each cell's neighbour count; for T and the small P object, the neighbour lists too;
  - `correct()`'s median depth, and how many of the residuals it reads lie beyond vst's clip range.

  A variant without RunUMAP shows that UMAP changes nothing downstream.
- **An instrumented optimizer.** R returns only the final labels, but Seurat's `ModularityOptimizer.cpp` has a standalone mode with its own `main()`.
  - It is compiled in the R env, with the env's compiler and `Makeconf` flags, and patched only to print each start's modularity (`%.17g`) and partition.
  - It reads the SNN graph as an edge list written with `%.17g`, and must first reproduce R's labels.
  - It also supplies the `JavaRandom` test vectors. A small harness around RcppAnnoy's header supplies the `Kiss64Random` vectors.
- **The R-vs-R floor:** the same kernel on two CPU types, and the Haswell and SapphireRapids kernels on one CPU type, on T and P. It answers how often PCA's last bits change the float items, the neighbours and the labels. That decides what portable-profile results can claim for production objects.
- **CPU types:** `validation/clustering_panel.tsv` is written from the Snakemake logs, sacct and scontrol, as M7's table was. For every object it lists:
  - the input and saved paths;
  - the job that wrote the object: node, CPU type, time and peak RSS;
  - the optimizer's numbers from the job's log.

  Production-profile runs use each job's CPU type.

**Tier T, the workflow's test data:** the 27 test objects in `tests/reference_outputs/`, each with at most 300 cells and 2,000 genes, and each clustered by the chain:
- 2 base objects (tenx and emptydrops);
- the 5 DoubletFinder inputs, whose counts and labels are already M2 fixtures;
- 5 DoubletFinder outputs and 5 scDblFinder outputs;
- 10 post-hoc objects.

`cargo test` runs the 5 existing fixtures plus the 2 base objects. The other 20 live in `data/`, listed in the manifest, which keeps the committed fixtures near A1's 20 MB. Limits of tier T: SCTransform subsamples neither cells nor genes, every kept gene is a variable feature, and the trees are shallow.

**Tier P:**

| Role | Object | Cells | Why |
|---|---|---|---|
| small | soupx_tenx_SRR18256555 | 3,108 | Step 1's P object (export exists); SCTransform's gene subsample; grid sample 1 |
| medium | soupx_tenx_10xmousebrain | 11,831 | Step 1's; SCTransform's 5,000-cell subsample; grid sample 2 |
| base, tenx | filtered_seurat_tenx_10xmousebrain | 11,831 | a base object, from Cell Ranger's matrix |
| medium 2 | soupx_emptydrops_4500871lane | 26,598 | Step 1's; one singleton |
| large | soupx_emptydrops_sscovelli | 79,409 | Step 1's; 18 singletons; the memory and time benchmark |
| base, emptyDrops | filtered_seurat_emptydrops_sscovelli | 79,409 | the v3 assay path; 22 singletons |
| many singletons | cellbender_fromraw_ghirsutum2 | 59,323 | Step 1's; 40 singletons, the most in the panel; 99,452 features |

**Loader tests:** each loader's object is compared with the saved object: the counts, the SCT layers and model, the chain's metadata columns, the PCA and the graphs.
- The R loaders (Seurat, SingleCellExperiment) are compared with the `.rds` directly, in batch jobs (`validation/R/loader_compare.R`).
- The Python loader is compared with T's and P's exports (M8's `saved/` and `input/`; `validation/python/loader_compare.py`).
- The exports compared are M13's validation runs in both profiles. In the production profile the objects must be identical; in the portable profile they must hold exactly what the files hold (every value read checked against the files' text), and their differences from the saved objects are graded against the R-vs-R floor, as M11–M13 grade them (M14).
- With them: Seurat's `Read10X` and scanpy's `read_10x_mtx` on every export loaded; the one-line commands' `.rds` and `.h5ad` reloaded; every wrong combination of role, scale and slot, and tampered manifests, in the packages' own tests; and `scrust doubletfinder`'s outputs against the saved DoubletFinder objects (M14).
- **Markers (the Seurat loader):** `markers_from_loader.R` runs the steps of the workflow's `find_markers.R` and `combine_markers.R` on the loaded object, cluster by cluster, in the pinned env. The rule `combine_markers` receives the per-cluster files in the order Snakemake's `glob_wildcards()` lists the manifest directory (`os.walk`: the filesystem's directory order, such as 3, 1, 2, 0), not in level order, so the clusters are combined in the order of the saved table (M8; clusters with no rows can go anywhere).
  - The steps are copied into `validation/R/`, with their source cited; the pipeline repo's scripts are not run from there.
  - The combined table must equal the saved `<prefix>_markergenes.csv` byte for byte. The references are the production run's tables for P, and the test data's 27 in `tests/reference_outputs/` for T.
  - M8 first checks the references: FindMarkers on each saved `.rds` must reproduce its saved table. Where one doesn't, FindMarkers on the saved `.rds` becomes the reference.
  - It runs on T and P, as sbatch arrays. On the full panel, the loader's comparison of the SCT layers, the model and the identities already covers everything FindMarkers reads, so FindMarkers is not rerun on all 840.

**On the fly:** `scrust doubletfinder` given no `--clusters` runs on the 150 DoubletFinder inputs (M2's and M7's exports). R is not run.
- The outputs are compared with the saved outputs, as in M7, and file by file with M7's own Rust outputs (label `m7-b8c8a8c`).
- The labels it computed are compared with the inputs' saved `seurat_clusters`.

**Full panel:** all 840 objects the production run clustered (C1's table). Each is compared with its saved labels and levels, its silhouette widths and purities, and the optimizer's numbers in its log.
- Full exports are needed for 540 objects: the 90 base objects, the 150 scDblFinder outputs and the 300 post-hoc objects.
- The 300 DoubletFinder inputs and outputs already have their counts exported (M2, M6b and M7). A small export adds the outputs' labels, and the silhouette widths and purities of all 300.
- **The SCT layers, the PCA and the graphs** are compared through the R loader, in the same batch job. The Rust run writes its export (`--export`), the loader reads it, and the comparison reads the saved `.rds`. The export's large files are then deleted; the comparison tables are kept. The comparison is `validation/R/loader_compare.R --loaders seurat --files no --round-trip no` (M14): on the tier-P objects it takes at most about 4 minutes (the 99,452-feature object) and 26 GiB (the 79,409-cell objects), and seconds and under 1 GiB on tier T (M14's report gives each object's time and memory, for sizing M17's arrays).
- R is not re-run.

**The parameter grid** (A7b) compares the Rust labels with Seurat run directly with the same settings. `grid_clustering.R` runs one SCTransform and PCA per sample and setting, FindNeighbors per neighbour setting, and all resolutions in one FindClusters call. The samples are the base tenx test object and grid samples 1 and 2:
- k ∈ {10, 20, 30, 50} × resolution ∈ {0.2, 0.4, 0.8, 1.2, 2.0} × dims ∈ {1:10, 1:30}: 40 label sets per sample;
- one parameter at a time, around the workflow's settings:
  - neighbours: trees {10, 100}; metric cosine and manhattan; prune {0, 0.2};
  - clustering: algorithms 2 and 3; starts {1, 20}; iterations {1, 50}; FindClusters seeds {0, 1}; modularity function 2; `group.singletons = FALSE`. Modularity function 2 leaves the resolution unscaled: at 0.8 nearly every cell is a singleton, and on 4 of the 27 test objects every one, where R stops (M10);
  - SCTransform and PCA: npcs {30, 100}; 2,000 and 5,000 variable features; 2,000 fitting cells; Seurat's default seeds.

### C5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| K0 generators | `Kiss64Random` and `JavaRandom` vectors from the original code; `set.seed(1)` and `sample` | exact |
| K1 SCTransform | S2a–S2d at seed 12345, v5 and v3 assays | as B5's S2a–S2d: exact, with S2d under the reference's kernel |
| K2 RunPCA | 50 PCs: sdev, embeddings, loadings; `.Random.seed` afterwards | identical under the reference's kernel; RNG state always exact |
| K3 Annoy items | the first `dims` embedding columns as float, given R's embeddings | exact |
| K4 Annoy index | `annoy.ann` against R's saved index, given R's embeddings | byte-identical |
| K5 neighbours | every cell's k ids and float distances, given R's embeddings | identical |
| K6 graphs | `SCT_nn` and `SCT_snn`: dimensions, stored entries in order, values bitwise | identical |
| K7 clustering | given R's SNN graph: the labels, the levels and every `res.` column; the nodes, edges, communities and singletons; the maximum modularity (`%.4f`, as logged) and every start's modularity as a double (against the instrumented optimizer) | identical |
| K8 end to end | from the counts: K1–K7, the labels and the silhouette widths against the instrumented runs; the files against the direct runs | identical under the reference's kernel |
| K9 purity | given R's embeddings and labels: each cell's 50th distance, the radius, each cell's neighbour count (and list, where R kept them), the weights, sums, totals, purity and maximum; the certificate. From the counts: the same against the instrumented runs, the files against the direct runs | identical (from the counts, under the reference's kernel); flagged pairs reported, not failed, each labelled by kind (M12's decision: the median pair of an odd-sized object lies on the radius by construction) |
| K10 corrected counts | given R's model parameters (teacher-forced: `model_pars_fit`, the cell attributes, `correct()`'s genes and the counts): every corrected count, the log1p data, `nCount_SCT` and `nFeature_SCT`, and the K10 stage values (the genes, the median log_umi, the residuals beyond the clip range); the same from the counts, end to end, against the instrumented runs; the files against the direct runs on their data lines, and by R's digest where R kept none (the log1p data at levels standard and light); `nCount_SCT` and `nFeature_SCT` against the saved objects | identical under the reference's kernel (teacher-forced: the validator's own kernel against R's) |
| K11 export and loaders | each loader's object against the saved object: the counts, the SCT layers and model, the metadata, the PCA and the graphs; `Read10X` and `read_10x_mtx` on `sct/` and on the export's top level; a file offered to the wrong slot; the one-line commands' files reloaded | identical in the production profile; in the portable profile the objects hold exactly what the files hold, and their differences from the saved objects stay within `[clustering.floor.kernel]` (M14); both readers fail; the loader refuses; the reloaded objects identical. What an export does not hold is reported as not rebuilt (C3g) |
| K12 on the fly | `scrust doubletfinder` given no `--clusters`, on the 150 DoubletFinder inputs: the labels it computed against the inputs' `seurat_clusters`; the outputs against the saved outputs (M7's criteria) and against M7's Rust outputs; the numbers the inputs' workflow jobs logged; `clusters/` against `scrust cluster --counts <input>`'s output | identical; files byte-identical apart from timings and the clustering's own outputs (`clusters/`, `result.clustering`); `clusters/` byte-identical to `scrust cluster`'s files, its `summary.json` apart from the timings, the command line and the entries of `pca/` and `neighbors/`, which it does not write |
| K12 re-clustering | `scrust doubletfinder --recluster`: (a) against the two-command route (`scrust doubletfinder`, then `scrust cluster --counts <out>/singlets`), with and without the export, on T and P in both profiles and on the 150 without the export; (b) the singlets' labels and levels, silhouette widths and purities (and `nCount_SCT`, `nFeature_SCT` with the export) against the saved DoubletFinder objects, and their jobs' logged numbers, on the 150 and T; (c) without the new options, M7's files on the 150 | (a) byte-identical apart from the timings and the command line in `summary.json`; (b) identical in the production profile; (c) byte-identical |
| K13 markers (Seurat loader) | the workflow's marker steps on the loaded object, for every cluster: the combined table against the saved `<prefix>_markergenes.csv` (T and P) | byte-identical |
| K14 `vars.to.regress` and `percent.mt` (M15b) | the chain with SCTransform's `vars.to.regress` from the counts, on M15b's 134 cases (C3j: T, P and two objects whose annotation names the mitochondrial genes otherwise; `percent.mt` by the pattern or by a list of ids, with `nCount_RNA`, a `--metadata` column), against R's runs of the same cases in both profiles: (a) R's run of the same profile, every check of K8's direct comparison plus `percent.mt`, the regression's covariates, rank and pivot, and `scale.data` value by value; (b) R's run of the other profile, the same checks; (c) without the regression, `percent.mt` against the saved objects; (d) without the options, M15's T and P runs; (e) `scrust doubletfinder`'s clusterings with the options against the commands run one after the other | (a) identical: the main criterion, production against production and portable against portable; (b) the BLAS-free checks exact, the BLAS-dependent ones within `[clustering.floor.kernel_regressed]`, R's own differences across kernels with the regression (M15b), used only when both runs record the same non-empty `vars.to.regress`; (c) identical, where the workflow computed it from the RNA counts (the saved DoubletFinder objects' is the SCT assay's, C1, which R's recomputation reproduces); (d) and (e) byte-identical |
| Saved outputs (T, P, full panel) | `seurat_clusters` and its levels, `silhouette_width`, `neighborhood_purity` (from M12), `nCount_SCT` and `nFeature_SCT` (from M13), the logged numbers; `SCT_snn_res.0.8` for T and P | identical |
| Parameter grid | every grid cell's labels against Seurat run directly | target identical; floor ARI ≥ 0.99, with every difference traced to a near-tie (A7b) |
| Threads | the outputs at 1 and at many threads | byte-identical |
| Performance | peak RSS and wall time against R's direct run of the chain without UMAP (with UMAP, for context), with purity's and the export's shares reported | lower memory and time; at most 10 GiB on the 79,409-cell objects |

K3–K7 and K9 use no BLAS, so under teacher forcing they are exact on any machine (A5b). K10's μ is a BLAS product, so its exact check needs the reference's kernel even when teacher-forced. K14's regression goes through LINPACK's QR, whose BLAS calls make most of `scale.data` kernel-dependent, in R as in the port; that is why it has a floor of its own, and `[clustering.floor.kernel]` stays as M8 and M11 measured it.

### C6. Milestones

| ID | Content | Done when |
|---|---|---|
| M8 | Sources and reference data:<br>- `fetch_sources.sh` adds RcppAnnoy 0.0.23, RcppEigen 0.3.4.0.2, bluster 1.20.0, BiocNeighbors 2.4.0 and assorthead 1.4.0 (knncolle's headers);<br>- the panel table;<br>- exports for T and P, the SCT assay included;<br>- direct and instrumented runs in both profiles (A5b), with purity's and `correct()`'s intermediates, and the run without UMAP;<br>- the instrumented optimizer and the K0 vectors;<br>- the marker references checked on T and P (C4);<br>- the R-vs-R floor | every production-profile direct run reproduces its saved labels and levels, silhouette widths, purities and SCT layers, and the portable runs' differences from the saved objects are reported in the floor; the run without UMAP gives identical graphs and labels; the marker reference of every T and P object settled; the instrumented optimizer reproduces R's labels; the floor, and R's memory and time for the chain, measured; fixtures in the manifest |
| M9 | `neighbors`: `Kiss64Random`; the Annoy build (Euclidean, Angular, Manhattan) and its file format; the search; the nn and SNN graphs; `scrust neighbors` | K0 (Kiss64) and K3–K6 exact on T and P from R's own embeddings; time and memory measured on the largest object |
| M10 | `cluster`: `JavaRandom`; the network; algorithms 1–3 and modularity functions 1 and 2; the best start and the numbering; GroupSingletons; FindClusters' columns and levels; several resolutions; `scrust cluster --snn` | K0 (Java) and K7 exact on T and P from R's own SNN graphs, the objects with singletons included |
| M11 | The chain at the workflow's settings:<br>- SCTransform with seed 12345 (v5 and v3 assays) and 50 PCs;<br>- `approxSilhouette`;<br>- `scrust cluster --counts` and the staged starts, with the parameters, the preset and the TOML file;<br>- `scrust validate cluster`;<br>- kernel-gated grading (A5b mechanism 3) in `scrust validate cluster` and `scrust validate doubletfinder`: exact checks only when the reference's and the candidate's OpenBLAS kernels match. Otherwise the BLAS-dependent checks are graded against the R-vs-R floor (M8's, or M2's for DoubletFinder, which M11 measures per stage on all ten objects: M2 had the two large objects end to end only), the BLAS-free checks stay exact, and the report says so;<br>- a kernel check at the start of the tests that read portable fixtures;<br>- the benchmark | K1–K8 met on T and P in both profiles; the direct runs' files and the saved labels identical; independent of the thread count; a kernel mismatch puts both validators' reports in tolerance mode, shown on a deliberately mismatched pair of runs; the fixture tests stop with a message naming both kernels when run under another kernel; the benchmark in `docs/validation/clustering.md` |
| M12 | Neighbourhood purity: `knn`'s exact search with knncolle's arithmetic (the 50th distance, the radius, the range query) and the certificate; `neighborPurity`'s weights and sums; purity in `scrust cluster` | K9 on T and P, teacher-forced and end to end; the saved purities identical on T and P in the production profile (the portable runs' differences graded by the floor, as M8 measured); time measured on the largest objects. **Decision point:** if the certificate flags any pair, port KMKNN (C3e) or agree with you how to treat the flagged cells. **Outcome:** it flags the median pair of every odd-sized object and nothing else; the user chose to keep the exhaustive result and report the flagged pairs, graded "flagged, reported" (C3e, C5) |
| M13 | Corrected counts and the export:<br>- the port of `correct()`, the log1p, `nCount_SCT` and `nFeature_SCT`;<br>- `scrust sctransform --corrected-counts` and `scrust cluster --export`;<br>- the export's layout, comment lines and README;<br>- the manifest for every command, `scrust doubletfinder`'s included | K10 on T and P in both profiles; every file the manifest lists present and described; `Read10X` and `read_10x_mtx` fail on the export as designed; the export's memory and time measured |
| M14 | Loaders: the R package (Seurat, SingleCellExperiment) and the Python package (AnnData), with their commands, in `loaders/`; their tests in hermetic envs (A2) | K11 and K13 on T and P; the R loader ready for M17's comparisons |
| M14b | User documentation of the tools' formats and of chaining them (the user's request of 2026-11-18: "documentation about the formats for exports for each tool, and how data loaders facilitate the chaining together of tools into workflows", with "a graphical schematic"):<br>- a page per command (`doubletfinder`, `sctransform`, `pca`, `neighbors`, `cluster`): its inputs, its outputs and their formats, and how to read each, with standard readers and with the loaders, the options and files M15 and M15b added included (`clusters/`, `singlets_clusters/`, `--vars-to-regress`, `--mt-genes`, `--percent-mt`, `percent.mt`);<br>- a page on chaining: which outputs feed which tools (for example `scrust cluster`'s labels into `scrust doubletfinder --clusters`, or into R decontX's `z`), and where the loaders let R and Python steps join;<br>- a schematic, for example a Mermaid diagram in the markdown, which GitHub renders;<br>- the standing rule (A7's cycle, step 7): every later milestone or port that adds or changes a tool updates these pages and the schematic | every file, column and command the pages name checked against real outputs. **Done (2026-11-30):** the guide in `docs/guide/` (a page per command, `formats.md`, `chaining.md`, three Mermaid schematics rendered by mermaid-cli in `.envs/docs`); `validation/python/check_docs.py`: 1,039 checks against tier-T runs of every command line the guide shows, in both profiles, and its R, Python and shell examples run as written, none failing; design rule 1 stated generically (the user's change); `scrust validate cluster` matches R's rows by Seurat's names: the loadings' features, `scale.data` and K10's model genes (the carry-over from M15b) (docs/validation/clustering.md, M14b) |
| M15 | Clustering on the fly: the chain as a library entry point in `cluster` (`cluster_counts`, A3's in-memory rule's pilot), for later ports too (C3h); `scrust cluster --counts` as read–call–write; `scrust doubletfinder` given no `--clusters` (`--cluster-preset`, `--cluster-params`, `--cluster-stats`); the singlets' re-clustering in process (`--recluster`, `--recluster-preset`, `--recluster-params`, `--recluster-export`; the user's request, 2026-11-18); the benchmark harness moved into `validation/benchmark/` | K12 on all 150 DoubletFinder inputs, and the re-clustering's checks (C5); the in-memory rule's test in cargo test; the memory peak measured against M7's runs and against the two-command route; the benchmark's rows (`docs/benchmarks.md`) |
| M15b | SCTransform's `vars.to.regress` and the workflow's `percent.mt` (the user's request of 2026-11-19; C3j):<br>- the code path researched in the pinned env (C3j);<br>- LINPACK's QR as R modifies it (`dqrdc2`, `dqrsl`) in `rcompat::linpack`, through the same OpenBLAS; Seurat's `RegressOutMatrix` and the centring after it in `sctransform`;<br>- `PercentageFeatureSet()`, the workflow's pattern and Seurat's row names in `scio::features`; the covariates handed to the chain in memory (`cluster::covariates`, A3);<br>- the options shared with the workflow (`--vars-to-regress`, `--mt-genes`, `--percent-mt`; `--metadata` as a covariate) in `scrust sctransform`, `scrust cluster` and both of `scrust doubletfinder`'s clusterings, none by default;<br>- `percent.mt` in the outputs, the records in `summary.json`, the loaders;<br>- new R reference runs of the chain with `vars.to.regress` (approved for M15b) | K14 (C5); without the options, every output byte-identical to M15's; `scrust doubletfinder`'s clusterings with the options equal to the commands run one after the other; the loaders carry `percent.mt`; the benchmark's rows |
| M16 | The parameter grid (C4) | every grid cell identical, or A7b's floor met with every difference traced |
| M17 | Full panel: the exports (sbatch arrays); the Rust runs with `--export`, on each job's CPU type; the comparison with the saved labels, silhouette widths, purities and logged numbers (the purities cover the pairs M12's certificate flags, so any such pair R's KMKNN dropped would show there); the R loader's comparison of the SCT layers, the PCA and the graphs | all 840 objects identical; a summary table and TSV |

M9 and M10 come before M11 for the reason M3 came first in Step 1: the new code is checked on R's own inputs, on any machine, before it is chained after the stages that depend on BLAS.

**Order after M11:** M12, M13, M15 and M16 each need only M11. M14 needs M13, M14b needs M14, and M17 needs M11–M14. M15b needs M15 and M14 (its loaders carry `percent.mt`), and comes before M14b, which documents its options with the rest. Apart from M13 coming before M14, M14 before M14b and M15b before M14b, M12–M16 can be taken in any order.

**What belongs in Step 2, and what can follow:**
- **In Step 2:** M8–M17, M14b and M15b. Step 2 is complete when M11–M15 and M15b are met, with M16 and M17 as confirmation (Verification).
- **Can follow, outside Step 2:**
  - a port of KMKNN for purity. It would decide the pairs M12's certificate flags exactly (the median pair of odd-sized objects, which M12 reports and M17's saved purities check), and make the search faster on very large objects. Nothing in Step 2 depends on it (M12's decision);
  - in decontX's port, its three sources of clusters (A7b): `--clusters`, clustering on the fly through C3h's entry point, and decontX's own clustering with the workflow's fallback when there are fewer than two clusters. Which is the default is decided in decontX's planning;
  - in SoupX's port, the same entry point;
  - publishing the loaders (Bioconductor or CRAN, PyPI, conda-forge);
  - writing h5ad directly from Rust, if a need appears (C3f);
  - Leiden (`algorithm = 4`).

### C7. Risks and mitigations

- **Annoy is float code with random draws that depend on the data.** One wrong operation order or draw count changes every later tree.
  - Mitigation: the byte comparison of the whole index (K4) under teacher forcing, and unit tests on constructed edge cases (duplicated points, margins of exactly 0, failed splits, n ≤ K).
  - Fallback: FFI to Annoy's C++.
- **Near-ties in the optimizer.** Gains and modularities are compared exactly, so a last-bit difference in a sum flips a decision, and every decision after it.
  - Mitigation: a statement-by-statement port of Seurat's C++ (not of the Java original), the instrumented optimizer's per-start values, and K7 under teacher forcing.
- **PCA's bits across kernels:** labels may move between the portable and production profiles.
  - Mitigation: profiles and CPU types matched (A5b, M7); the floor measures how often (M8).
- **irlba with 50 PCs at scale:** a larger `work` and more restarts than in DoubletFinder's runs, and M5 checked 50 components on one tier-T object only.
  - Outcome (M11): K2 identical under the reference's kernel on every tier-T and tier-P object. Across kernels, irlba restarts once or twice more or fewer on 5 of the 34 objects (small post-hoc tier-T objects), with no extra draws; the floor records it.
  - Mitigation: K2 on every P object.
- **SCTransform at seed 12345:** new RNG states, and the v3 path for the emptyDrops objects.
  - Outcome (M11): K1 identical under the reference's kernel on all 34 objects, with every RNG checkpoint, through both assay paths (the emptyDrops objects' instrumented runs are v3, and their v5 runs compare the same).
  - Mitigation: K1, with the RNG checkpoints.
- **GroupSingletons** depends on order and draws at random among ties; 36 production objects have singletons.
  - Mitigation: three P objects with 18 to 40 singletons, and isolated cells constructed in tests.
- **The panel's scale:** 540 new exports (about 40 GB, judging by M7's), 840 Rust runs with `--export`, and 840 comparisons in R.
  - Mitigation: sbatch arrays, as in M7; label-only exports where the counts already exist; each export's large files deleted after its comparison.
- **Purity at a rounding boundary:** KMKNN's floating-point bounds could skip a cell that an exhaustive search keeps.
  - Mitigation: C3e's certificate on every object (T, P and the full panel), and M12's decision point.
  - Outcome (M12): the certificate flags the median pair of every odd-sized object, which lies on the radius by construction, and nothing else; R's KMKNN kept every flagged pair in all 68 reference runs. Decided: keep the exhaustive result and report the flagged pairs, labelled by kind; M17's saved purities check them.
  - Fallback: the KMKNN port (C6, "Can follow").
- **Corrected counts near .5:** μ's last bits depend on the OpenBLAS kernel, and rounding can then move a count by one.
  - Mitigation: exact checks under the reference's kernel (A5b) and K10 teacher-forced; the floor (M8) measures how often kernels disagree.
  - Outcome (M13): K10 identical under the reference's kernel in every comparison of the 34 objects, from the counts and teacher-forced; across kernels too (the mismatched pairs, as M8's floor found): no corrected value crossed a rounding boundary between the Haswell and SapphireRapids kernels.
- **The loaders follow Seurat's internals** (`SCTAssay`, `SCTModel`), which change between versions.
  - Mitigation: built and tested against Seurat 5.5.1 and SeuratObject 5.4.0 (the pinned env); version checks; comparisons with the saved objects (K11).
  - Outcome (M14): the Seurat object is built with Seurat's and SeuratObject's own constructors, in the order SCTransform, RunPCA, FindNeighbors and FindClusters call them, so its incidental slots are theirs; in the production profile K11 finds every component identical to the saved objects on all 34 objects, the SCT assay, its SCTModel and the PCA as whole objects included, and only what the export does not hold is not rebuilt (C3g).
- **The export's size:** the residuals are dense, 1.9 GB as `.npy` for 3,000 × 79,409 doubles.
  - Mitigation: written only with `--export` or `--keep-stages`.
  - Outcome (M13): an export of a 79,409-cell object takes 2.5 GB: `scale_data.npy` 1.9 GB, the two gzipped layers 88 to 105 MB each, `counts/` 207 to 210 MB. `scale_data.npy` is streamed from the rows in memory, so writing it adds no memory; the export raises the peak RSS by 0.2 GiB on those objects (3.35 GiB at one thread, 3.41 GiB at 32).
- **Not reproduced:** UMAP (A7b).

---

## Part D: Step 3, scDblFinder

Step 3 ports scDblFinder 1.24.10, with the parts of xgboost 3.2.0.1 it reaches, as the workflow's `scdblfinder.R` calls it. Part D was researched on 2026-12-01 (the user's words: "start the scDblFinder port"), as Part C was before Step 2: the code path below was read in the source tarballs (`third_party/fetch_sources.sh` now fetches scDblFinder 1.24.10, xgboost 3.2.0.1, scuttle 1.20.0, scater 1.38.1, scran 1.38.1 and BiocSingular 1.26.1), and two probes on the five tier-T inputs (`validation/R/probe_scdblfinder.R`, `validation/slurm/scdblfinder_probes.sbatch`; outputs in `data/scdblfinder/probes/`) checked what reading could not settle. In Part D, **P1** and **P2** name these probes, not tier-P objects: P1 compares the installed functions with the tarballs' and finds which assay `as.SingleCellExperiment` passes on; P2 traces a full run of each route, counting the random draws and recording xgboost's settings, at 1 and 8 CPUs. D1 and D2 record the code path, the first step of A7's cycle; milestones M18–M26 (D6) carry out the rest.

**What "the original" is** (the user's decisions of 2026-12-01). The workflow's call has been the same at every commit since the production run (`ea053fa`), and still is on `version_harmonize_dev` (`917f774`): `as.SingleCellExperiment(seurat)`, then `set.seed(12345)` and `scDblFinder(sce, BPPARAM = SerialParam())`. Every object the workflow saves has SCT as its default assay, so that call gives scDblFinder **SCTransform's corrected counts**, not the RNA counts (D1, step 0).

The user decided that scDblFinder must take the raw RNA counts, and that the workflow is to be fixed accordingly, with its other steps checked for the assay they pass to downstream tools. That work belongs to the workflow repository, not to scRust. Once fixed, `scdblfinder.R` passes the RNA assay (`as.SingleCellExperiment(seurat, assay = "RNA")`), and the rest of the call is unchanged: the seed, `SerialParam()`, the defaults and the check of the training rounds. Fixing the workflow means rerunning it in full. The algorithm is the same either way; only its input differs. So:
- **The fixed call is the original, and the RNA route is the only reference:** direct R runs of the fixed call on T and P (new R runs, approved for M18). After the workflow's rerun, its 150 scDblFinder outputs are the full panel (M25).
- **The SCT route is kept only as an interim check** (the user's decision, 2026-12-01). The 150 outputs saved before the fix were made from the corrected counts, and need no new R runs. They test the port on real data until the rerun replaces them. `scrust scdblfinder --input-assay sct` reproduces them (D3), and the guide says that this is the workflow's call from before the fix.
- **DoubletFinder needs no change.** DoubletFinder 2.0.6 (`1b244d8`) reads `LayerData(seu, assay = "RNA", layer = "counts")` (`paramSweep.R`, line 43, and `doubletFinder.R`, line 79) whatever the default assay. `doubletfinder.R` calls both with `sct = TRUE`, so DoubletFinder runs SCTransform itself on the raw counts, as Part B ports it.

### D1. Reference behaviour

The reference is scDblFinder 1.24.10 with xgboost 3.2.0.1 (the R package, which bundles xgboost's C++ library), BiocSingular 1.26.1, scater 1.38.1, scuttle 1.20.0, irlba 2.4.1, BiocNeighbors 2.4.0 (Annoy from assorthead 1.4.0) and BiocParallel 1.44.0, in the pinned env. Probe P1 found every function the six tarballs define `identical()` to the installed one (formals and body) on all five tier-T runs. The seed is 12345 (`set_workflow_seed()`). With no `clusters` and no `samples`, `scDblFinder()` takes its single-sample, cluster-free path; every other argument is its default:

`clusters = NULL, samples = NULL, artificialDoublets = NULL, dbr = NULL, dbr.sd = NULL, dbr.per1k = 0.008, nfeatures = 1352, dims = 20, k = NULL, removeUnidentifiable = TRUE, includePCs = 19, propRandom = 0, propMarkers = 0, aggregateFeatures = FALSE, score = "xgb", processing = "default", metric = "logloss", nrounds = 0.25, max_depth = 4, iter = 3, unident.th = NULL (0.2 without clusters), threshold = TRUE`.

0. **The input.** `as.SingleCellExperiment(seurat)` makes the default assay the main experiment (P1: on all five tier-T inputs `counts(sce)` is the SCT assay's `counts` layer, identical to it, and the RNA assay is an alternative experiment that scDblFinder never reads). Its rows are SCTransform's model genes (those detected in at least 5 cells: 782–821 of the 2,000 on tier T), its values `correct()`'s integers (C3f). P2's SCT-route runs reproduce the saved test references' singlets exactly on all five; the RNA route calls 10–19 doublets where the SCT route calls 0–8, so the two routes' results differ, as expected. The RNA route, the fixed workflow's call (`assay = "RNA"`), takes the RNA `counts` layer as stored. `.checkSCE` makes the counts a `dgCMatrix`, stops on negative values and warns when a cell has fewer than 200 counts.
1. **Features.** `k = c(3, 10, 15, 20, 25, 50, kmax)` with `kmax = max(ceiling(sqrt(n/2)), 25)`, keeping those ≤ `kmax` (n is the number of real cells). With more than 1,352 rows, `selFeatures` keeps the 1,352 with the largest `Matrix::rowMeans`, by R's `order(decreasing = TRUE)`, in that order; the rows are reordered to it.
2. **Artificial doublets** (`getArtificialDoublets`, random path, `propRandom = 0` given but `clusters = NULL` takes the random branch):
   - `n_ad = min(25000, max(1500, ceiling(0.8·n)))`;
   - the parent cells: library size > 0 and within `quantile(ls, c(0.05, 0.95))` (type 7);
   - pairs: all ordered pairs (`expand.grid`) when the parents number at most `sqrt(n_ad)`; otherwise `matrix(sample.int(m, 2·n_ad, replace = 2·n_ad >= m), ncol = 2)`, so without replacement (`sample2` or the swap-remove algorithm) only when there are more than 50,000 parents (n above about 55,600: sscovelli and ghirsutum2); pairs of a cell with itself are dropped;
   - `createDoublets(adjustSize = FALSE, halfSize = 0.25, resamp = 0.25)`: the sum of the two cells' counts; a draw of `ceiling(0.25·N)` doublets halved; because `resamp == halfSize`, the same doublets are then resampled, each value replaced by `rpois(1, value)` (column-major, R's Poisson algorithm, `as.integer`); the result as a sparse matrix, columns `rDbl.1…`. Their origins are all `NA`, so no origin-based feature, difficulty or statistic is computed later.
3. **The matrix `e`** = the real cells, then the artificial doublets, on the selected rows. `lsizes = colSums(e)`, `nfeatures = colSums(e > 0)`, `nAbove2 = colSums(e > 2)`.
4. **cxds** (`cxds2`, whichDbls = the artificial columns): if more than half of `e`'s entries are stored, the 500 rows with the fewest non-zeros and a raised binarisation threshold; otherwise threshold 1. The 500 rows with the largest `p(1−p)`; co-expression counts `Bp %*% (1 − t(Bp))` over the real cells; `pbinom(obs − 1, size, prb, lower.tail = FALSE, log.p = TRUE)` (R's `pbinom`, TOMS 708's `bratio`), infinite values floored; scores `−colSums(x * (S %*% x))`, shifted to 0 and scaled to 1. The density test counts stored entries, so explicit zeros in `e` matter.
5. **Reduction** (`.defaultProcessing`): when `ncol(e) ≤ 50,000`, scuttle's `normalizeCounts` (library-size factors centred to mean 1, `log1p(x/sf)/log(2)` on the stored values); above, the raw counts (on P: sscovelli and ghirsutum2, whose `e` has about 104,000 and 84,000 columns). Then `scater::calculatePCA(ncomponents = 20, ntop = all rows, BSPARAM = IrlbaParam())` on `t(e)`: BiocSingular's `runIrlbaSVD` with one worker centres by `compute_center` (its C++ column means) and calls `irlba(A = the sparse matrix, nv = 20, nu = 20, work = 27, center = those means)`. irlba 2.4.1 runs its R loop (B3b's), here with implicit centring and Matrix's sparse products; its start vector is `rnorm(ncol)`. The embeddings are `u · d`.
6. **kNN** (`.evaluateKNN`): `BiocNeighbors::findKNN(pca, max(k), BNPARAM = AnnoyParam())`: Annoy 1.17.3 (assorthead's copy differs from RcppAnnoy's only in Windows file handling and printf formats), 50 trees, float items, `Kiss64Random` with its fixed seed, `get_nns_by_item(i, k+1, search_k = 50·(k+1))` with the cell itself removed (knncolle_annoy), distances as float. Zero distances are replaced by the smallest non-zero first distance. Per cell: `weighted` (neighbours' types weighted by `sqrt(kmax − rank)/distance`, normalised), `distanceToNearest`, `distanceToNearestDoublet`, `distanceToNearestReal` (2× the largest first distance when there is none), `nearestClass`, and `ratio.k<k>` for each k.
7. **The classifier** (`.scDblscore`, `iter = 3`):
   - doublet rate `gdbr = 0.008·n/1000`, `dbr.sd = 0.3·gdbr + 0.025`;
   - training features: `weighted`, `distanceToNearestReal`, the `ratio.k` columns, `lsizes`, `nfeatures`, `nAbove2`, `cxds_score`, then PCs 1–19;
   - the starting score: `(cxds_score + ratio.k<kmax>/max(ratio.k<kmax>))/2`;
   - each round excludes from training the real cells that `doubletThresholding(stringency = 0.7, returnType = "call")` calls doublets (score `>` its threshold; at most a third, else the top `floor(0.2·n)` by score) and the artificial doublets scoring below 0.2 (at most a quarter, else the bottom `floor(0.1·n_ad)`);
   - **an empty exclusion set trains on no rows** (`preds[-integer(0), ]` selects none), xgboost stops, and `tryCatch` keeps the previous score. The workflow's script tolerates exactly this, and the port copies it. P2: on cellbender_fromraw_test (SCT route) rounds 2 and 3 train on no rows, and no doublets are called, as saved;
   - `.xgbtrain`: `xgb.cv(objective = "binary:logistic", eval_metric = "logloss", max_depth = 4, learning_rate = 0.3, subsample = 0.75, tree_method = "exact", nrounds = 200, nfold = 5, early_stopping_rounds = 2)` on a dense `xgb.DMatrix`; folds stratified by label (`generate.cv.folds`: `sample.int(n)`, then caret's `createFolds` draws); each evaluation is the C++ string `fixed` with 17 decimals, parsed back by R; the mean and sd over folds; `best = which.min(test mean)`; `nrounds = min(which(mean ≤ mean[best] + 0.25·sd[best]))`. Then `xgboost(x, y, nrounds, ..., seed = 0, nthreads = parallel::detectCores())` (`early_stopping_rounds` is accepted and not passed on in 3.2.0.1) and `predict()` on every row; the probabilities are the new score;
   - xgboost's own settings (P2): updaters `grow_colmaker,prune`; `base_score` estimated from the labels (the share of artificial doublets in the training set); subsampling by `std::bernoulli_distribution(0.75)` on xgboost's global `std::mt19937`, seeded from `seed` (0 in every booster, the CV folds' included); `nthread` 112 on a Sapphire Rapids node, capped at run time by the CPUs the job may use (D2);
   - after the last round, `include.in.training` is FALSE for that round's excluded cells.
8. **Threshold** (`doubletThresholding`, method `optim`, stringency 0.5): the heterotypic rate `gdbr·(1 − p)`, where p is the share of artificial doublets scoring below the artificial doublets' share of all rows; `optimize()` over (0, 1) of the squared deviation from the expected doublet count (the range `rate ± dbr.sd`), plus the false-negative rate of the artificial doublets and the false-positive rate of the real cells among `include.in.training`. Cells with score `≥` the threshold are `doublet`. Verbose messages give the artificial doublets' number, each round's exclusions, the threshold (3 decimals) and the doublets called; the production logs hold them.
9. **What the call returns** (`.scDblAddCD`): `scDblFinder.class` (a factor, `singlet` first), `scDblFinder.score`, `scDblFinder.weighted`, `scDblFinder.cxds_score` per cell; `rowData(sce)$scDblFinder.selected`; `metadata(sce)$scDblFinder.threshold`. `returnType = "table"` gives the whole table, artificial doublets included.

**What the workflow keeps.** `scdblfinder.R` copies `scDblFinder.class` alone into the Seurat object, keeps the singlets with `subset()`, adds `percent.mt` and re-clusters them with the chain (C1; `RunUMAP` included, which changes nothing downstream), then saves the object. The saved objects therefore hold only the singlets and their class; every score, the doublets and the threshold are gone, apart from the logged numbers. The re-clustering is the same as `doubletfinder.R`'s, with `context = "scdblfinder"` in the PCA guard.

### D2. Map of random-number use

| Point | R's stream | Notes |
|---|---|---|
| `set.seed(12345)` in the script | reset | |
| `bpstart(SerialParam())` | no draws (P2) | BiocParallel is otherwise not reached: one sample, one worker |
| `getArtificialDoublets` | `sample.int(m, 2·n_ad, replace)`; `sample.int(N, 0)` (no draws); `sample.int(N, ceiling(0.25·N))` without replacement; `rpois` for every value of the halved doublets | R's `rpois` draws a variable number of uniforms (and normals and exponentials) per value, none for a mean of 0. P2 counts them on T |
| `cxds2`, normalisation, kNN, thresholding (`optimize`) | none | Annoy draws from its own `Kiss64Random`, seeded by a constant |
| irlba (PCA) | `rnorm(n_features)`: 2 uniforms each; more only in its restart branch | as B2 |
| each `.xgbtrain` (three rounds) | `generate.cv.folds`: `sample.int(n_train)`, then per class `sample.int(5, r)` and `sample.int(len)` | none when training has no rows. `xgboost()` passes `seed = 0`, so `xgb.train` draws no seed |
| inside xgboost | none from R | each booster seeds xgboost's global `std::mt19937` with 0; `subsample` takes one Bernoulli per training row per tree (libstdc++'s `generate_canonical`: two 32-bit outputs per draw); the five CV boosters share that engine, in fold order |

**Counted by P2** (soupx_tenx_test, SCT route; uniforms between checkpoints): 5,647 for the pairs; 123,920 in `createDoublets` (the halved set and `rpois`); 1,630 in irlba, exactly `rnorm(815)` (no restart); 5,145, 5,208 and 5,095 in the three rounds' folds. The RNA route draws 2,704 in irlba (`rnorm(1352)`).

**Threads.** xgboost's thread count is `min(nthread, omp_get_num_procs(), omp_get_max_threads(), the thread limit, the cgroup CPU quota)`. R passes `detectCores()` (112) to the final fit and nothing to `xgb.cv` (so all it may use), but all 150 production jobs ran with one CPU (sacct's `AllocCPUS`; the rule asks for none), so every fit ran on one thread. ColMaker's node statistics are summed per thread over a static split of the rows, then across threads, so the trees can depend on the thread count. P2's runs at 1 and 8 CPUs gave byte-identical tables, calls and RNG checkpoints on all five tier-T objects in both routes (about 1,800 training rows); the floor (M18) measures it on P.

### D3. Rust design

**Crate:** `crates/scdblfinder` (library), with `xgb` as a module or a crate of its own (`crates/xgboost`), and the command `scrust scdblfinder`.

**Reused:**
- `rcompat`: the RNG, `sample.int` (both algorithms), `order`, `quantile` (type 7), `optimize`, `rnorm`, R's sums. **New:** `rpois` (R's algorithm, with `exp_rand`), `pbinom` (TOMS 708's `bratio`, log scale), libstdc++'s `std::mt19937` and `bernoulli_distribution`, C++ `fixed` formatting with 17 decimals (parsed back by `rcompat::as_numeric`);
- `pca`: irlba's R loop (B3b), extended to a sparse matrix with implicit centring (Matrix's `dgCMatrix` products and BiocSingular's column means);
- `neighbors`: the Annoy port (C3a), with `get_nns_by_item` and knncolle's removal of the cell itself;
- `scio`: `Counts` in, `Counts` (the singlets) out, the 10x writer, the manifest, kernel-gated grading;
- `cluster`: the chain's entry point (C3h), for the SCT route and for the re-clustering.

**xgboost: a port of the path it reaches, with FFI only as the oracle and the fallback** (the user's decision of 2026-12-01, replacing A7's earlier "its C++ library through FFI").
- **Why a port:**
  - exactness needs control of every operation that the result depends on: the per-thread sums above, the float gradients, the logistic transform in float, the order of the split enumeration and the subsample's draws. A port can reproduce R's run at R's effective thread count (1 in production) on any number of threads of its own;
  - the path is small: the dense DMatrix and its sorted columns, `binary:logistic` with the estimated base score, ColMaker's exact split search, `prune`, the CPU predictor, `logloss`, the `mt19937` sampling: about 2,000 lines of C++. The R side (folds, cross-validation, early stopping, the parsed evaluation strings, the choice of rounds) has to be ported in either design;
  - one binary and one conda package, without a C++17/OpenMP build of xgboost inside scrust's;
  - licensing is the same either way: Apache-2.0 code may be used in a GPL-3 work (A6); `NOTICE` carries xgboost's notice.
- **The oracle:** an instrumented harness built from the R package's own sources with the env's compiler and flags (as C4's instrumented optimizer), which dumps each tree (split, threshold, gains and leaf values as `%.17g`), the gradients and the predictions. It runs the reference's training calls on R's own feature matrices.
- **Fallback:** if M22 cannot make the port exact, FFI to that same build, decided with the user (as M4b's decision point).

**Command:**
```
scrust scdblfinder --counts <10x dir> --out <dir> [--input-assay rna|sct] [--sct-params <file.toml>]
                   [--seed 12345] [--xgb-threads 1] [--threads N]
                   [--recluster] [--recluster-preset workflow] [--recluster-params <file.toml>] [--recluster-export]
```
- `--input-assay rna` (the default, the RNA route) runs scDblFinder on the counts given. `--input-assay sct` runs the workflow's call as it was before its fix, for the interim check against the 150 outputs saved then: SCTransform's corrected counts are computed in process from those counts through C3h's entry point (`correct()`: K10, identical to the saved SCT layers on T and P; M17 compares all 840), then handed on in memory. The corrected counts are never written as 10x data (A3).
- `--xgb-threads` is the thread count whose sums the port reproduces (R's effective `nthread`: 1, as production ran); `--threads` parallelises the port's own work (kNN, distances, columns, and since 2026-12-10 xgboost's training: the five CV folds at once once each round's draws are made in fold order, the split search by feature, the rows) without changing any output.
- The scDblFinder arguments the workflow does not change (`nfeatures`, `dims`, `k`, `dbr`, `dbr.per1k`, `iter`, ...) are parameters with scDblFinder's defaults, set in a TOML file; `clusters` and `samples` (scDblFinder's other paths) are out of Step 3 (D6, "Can follow").

**Library entry point** (A3): `scdblfinder::run(counts: Cow<scio::Counts>, &Params, threads, observer) -> Called`. `Called` holds every output the files hold: each cell's class, score, `weighted`, `cxds_score` and the other table columns; the artificial doublets' rows; the selected features; the threshold; each round's exclusions and nrounds; the RNG digests; and the singlets as `scio::Counts` (kept in memory by `Counts::keep_cells`). No file I/O; the observer sees each stage (the instrumented dumps, timings). The command reads, calls, writes; `--recluster` hands the singlets to `cluster::chain::cluster_counts` from memory, as `scrust doubletfinder --recluster` does.

**Outputs** (every output of the original, and the counts):
- `cells.tsv`: per real cell, in input order, `scDblFinder.class`, `scDblFinder.score`, `scDblFinder.weighted`, `scDblFinder.cxds_score` (the columns the call adds), with doubles as `%.17g`;
- `table.tsv`: `returnType = "table"`'s whole table, the artificial doublets included;
- `selected_features.tsv`: `rowData`'s `scDblFinder.selected`;
- `summary.json`: the threshold, the number of artificial doublets, each round's exclusions, training rows and nrounds, the doublets called, the messages R prints, the parameters, the route, versions, seed, timings, peak RSS and the manifest (C3f; no schema change: new roles are new values);
- `singlets/` (A3): the singlets' counts as a new 10x directory, from the input counts (the RNA counts in both routes, since the workflow subsets the whole object), exactly as stored;
- with `--recluster`, `singlets_clusters/`: what `scrust cluster --counts <out>/singlets` writes, a nested output (C3f, C3h), as the workflow's step re-clusters the singlets before saving them. The workflow's `nclusters.txt` and `cluster_ids.txt` are its levels.

**`scrust validate scdblfinder`:** the stage dumps and outputs against R's (D5), kernel-gated (A5b).

### D4. Validation data

**Inputs.** The 150 scDblFinder inputs are the 150 DoubletFinder inputs (`results/{soupx,decontx_raw,cellbender_fromraw}/seurat_<arm>_<sample>.rds`), whose RNA counts M2 and M7 already exported; the five tier-T inputs are B4's. No new input export is needed.

**Reference scripts** (A4):
- `export_scdblfinder.R`: from each saved scDblFinder object, its cells (the singlets), their `scDblFinder.class` and their RNA counts (as `export_doubletfinder_singlets.R`); from each job's log, the logged numbers. `validation/scdblfinder_panel.tsv` lists the 150 objects, their jobs, nodes, CPU types, time and peak RSS, as M7's table does;
- `reference_scdblfinder.R`: the direct run, the workflow's call with `returnType = "table"` as well, for each route: the SCT route on the input object as saved, the RNA route with `assay = "RNA"`. Writes every output as plain files. Each SCT-route run must reproduce its saved singlets and the logged numbers (the cross-check of A4);
- `instrumented_scdblfinder.R`: the same run, dumping every stage: the selected features; the pairs, the halved set and the Poisson values; `cxds`'s rows, `obs` and `S`; the normalised matrix; the centre and the PCA; the neighbours and distances; each round's thresholds, exclusions, folds, CV evaluation log, nrounds, the model (`xgb.dump(with_stats = TRUE)` and its JSON), the predictions; `.Random.seed` at each checkpoint of D2;
- the xgboost harness (D3), on the instrumented runs' training calls.

**Tier T:** the five test inputs (267–300 cells; 2,000 genes, so `selFeatures` keeps 1,352 of them and the RNA route has more rows than the SCT route). `n_ad = 1,500`, so `e` has about 1,800 columns: normalisation on, sampling with replacement, `kmax = 25`. The saved test references (`tests/reference_outputs/.../scdblfinder/`) are the SCT route's, from before the fix, until the rerun remakes them. On tier T the empty-training round occurs (D1, step 7).

**Tier P** (B4's objects, each with both routes):

| Role | Object | Cells | Why |
|---|---|---|---|
| small | soupx_tenx_SRR18256555 | 3,108 | `n_ad = 2,487` |
| medium | soupx_tenx_10xmousebrain | 11,831 | |
| medium 2 | soupx_emptydrops_4500871lane | 26,598 | over 25,000 cells (scDblFinder's warning); `e` about 47,900 columns, just under the normalisation limit |
| large | soupx_emptydrops_sscovelli | 79,409 | `n_ad` capped at 25,000; pairs drawn without replacement; no normalisation; the memory benchmark |
| many features | cellbender_fromraw_ghirsutum2 | 59,323 | the most features (B4, C4); pairs without replacement; no normalisation |

**Full panel:** the 150 outputs of the workflow's rerun after its fix (RNA route). Until the rerun, the 150 saved before the fix (SCT route) serve as the interim check. In both cases the check covers the singlets' barcodes (so the doublet set), their RNA counts against `singlets/`, and the logged numbers. With `--recluster`, the saved objects' labels, levels, silhouette widths and purities, as K12's re-clustering check (C5) and M17 compare them. R is not re-run.

**What the saved objects lack:** the doublets' and the singlets' scores, the threshold and the table; T and P's direct runs supply them.

**The R-vs-R floor:** each route on T and P under the Haswell and SapphireRapids kernels (PCA and the normalisation's last bits reach Annoy's float items, the features and xgboost), and at 1 and several CPUs (D2's threads).

### D5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| Q0 primitives | `rpois`, `pbinom` (log), `mt19937` and `bernoulli_distribution`, the 17-decimal formatting, against R and libstdc++ vectors | exact |
| Q1 input and features | the corrected counts (SCT route, K10); `kmax` and the ks; the selected rows in order | exact |
| Q2 artificial doublets | the parents, the pairs, the halved set, every Poisson value; `.Random.seed` after | exact |
| Q3 cxds and sizes | `lsizes`, `nfeatures`, `nAbove2`, the rows used, `obs`, `S`, `cxds_score` | exact (teacher-forced on R's `e`) |
| Q4 reduction | size factors, the normalised values, the centre; the 20 PCs; `.Random.seed` after | the first three exact; PCs identical under the reference's kernel (A5b), otherwise within `[scdblfinder.floor.kernel]`; RNG state always exact |
| Q5 kNN features | every neighbour list and float distance, `weighted`, the distances, the ratios, given R's PCs | exact (no BLAS) |
| Q6 xgboost | per training call, given R's feature matrix, labels and exclusions: the folds, every tree (splits, thresholds, leaf values) of every CV fold and of the final model, the evaluation log, nrounds, the predictions | exact at R's thread count; the decision point of M22 |
| Q7 rounds | each round's thresholds, exclusions and scores; the empty-training round | exact |
| Q8 calls | the threshold; every class and score; the table | exact under the reference's kernel (end to end); teacher-forced exact on any machine |
| Saved outputs (T, P and the full panel: the rerun's, RNA route; until then, those saved before the fix, SCT route) | the singlets; the logged numbers (artificial doublets, exclusions per round, threshold to 3 decimals, doublets called) | identical |
| Singlets' counts | `singlets/` against the saved objects' RNA counts | identical |
| Re-clustering | `--recluster` against the saved objects (K12's checks) and against the two commands run one after the other | as K12 |
| In memory | the library's output written, against the command's files; `--recluster` against the two-command route | byte-identical |
| Threads | outputs at 1 and many `--threads` | byte-identical |
| Performance | peak RSS and time against the direct R run of the call (and the workflow's job) | lower memory and time |

Q2, Q3, Q5–Q7 are BLAS-free, so teacher-forced they are exact on any machine. Q4 is the only BLAS-dependent stage (irlba's `gemm`s); its last bits reach everything after it, so end-to-end exactness needs the reference's kernel, and the floor measures how often kernels change the calls.

### D6. Milestones

| ID | Content | Done when |
|---|---|---|
| M18 | Sources and reference data:<br>- `fetch_sources.sh` (the six packages fetched while planning; BiocParallel 1.44.0 to add);<br>- `validation/scdblfinder_panel.tsv` from the logs and sacct;<br>- `export_scdblfinder.R` for T, P and the 150;<br>- direct and instrumented runs of both routes on T and P, both profiles (new R runs, approved 2026-12-01);<br>- the xgboost harness;<br>- the floor (kernels and CPUs); R's memory and time | every SCT-route direct run reproduces its saved singlets and logged numbers; the harness reproduces R's trees and predictions on every training call; the floor and the thread dependence measured; fixtures in the manifest |
| M19 | `rcompat` additions (Q0) and the K0-style vectors | Q0 exact |
| M20 | The front half: features, artificial doublets, cxds, the sizes, normalisation and PCA (sparse, centred irlba) | Q1–Q4 on T and P, both routes |
| M21 | kNN features: Annoy by item, knncolle's self-removal, `.evaluateKNN` | Q5 exact on T and P from R's PCs |
| M22 | xgboost port: DMatrix, `binary:logistic` and its base score, ColMaker (exact) with `prune`, the predictor, `logloss`, `mt19937` subsampling, the reduction at a given thread count; `xgb.cv` and its folds, early stopping, the parsed log, nrounds | Q6 exact on every training call of T and P, teacher-forced. **Decision point:** if a part cannot be made exact, report its effect on Q8 and agree FFI or a tolerance with the user |
| M23 | `scrust scdblfinder`: the rounds, thresholding, outputs, `singlets/`, the library entry point (A3), both routes, `scrust validate scdblfinder` (kernel-gated) | Q7, Q8, the saved-output and singlets checks on T and P in both profiles; the in-memory test in cargo test; independent of `--threads` |
| M24 | `--recluster` (and `--recluster-export`) through C3h | the re-clustering's checks on T and P; the memory peak the larger of the two steps' |
| M25 | Full panel, after the workflow's fix and full rerun: the 150 RNA-route runs on each job's CPU type (sbatch arrays), with `--recluster`; the export of the rerun's outputs. Until the rerun, the interim check: the 150 SCT-route outputs saved before the fix, on the same terms | all 150 of the rerun: singlets, logged numbers and singlets' counts identical; the re-clustering as K12; a summary table and TSV |
| M26 | Benchmark (A7 step 6) and the guide (A7 step 7): `docs/benchmarks.md`'s rows; `docs/guide/scdblfinder.md`, the chaining page and the schematics; `check_docs.py` on fresh runs | the rows and findings in `docs/benchmarks.md`; every file, column, option and example the guide names checked |

**Status (2026-12-06): M18 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M18). First part (2026-12-04): BiocParallel 1.44.0 is fetched; the RNA route's direct and instrumented runs on T and P in both profiles (and at 8 CPUs) are made from scRust's own exports, whose equivalence with `as.SingleCellExperiment(seurat, assay = "RNA")` is shown on tier T; the xgboost harness reproduces R's trees and predictions on all 60 training calls; the floor across kernels and CPU counts and R's memory and time are measured. Second part, after the workflow's rerun (ended 2026-12-05): `validation/scdblfinder_panel.tsv` lists the rerun's 150 jobs; `export_scdblfinder.R` exported its 150 saved outputs and tier T's test references; the RNA counts of all 150 rerun inputs equal the exports the runs read, bitwise; every RNA-route direct run on T and P (35) reproduces its saved singlets, and on tier P the logged numbers line for line. The SCT route's interim check is made on tier T only (the user's decision of 2026-12-06): tier P's outputs from before the fix were overwritten by the rerun, so the call from before the fix was run on the five test objects, both profiles, and reproduces the singlets of the test references saved before the fix (pipeline commit `ea053fa`; saved without logs) in 10 of 10 runs. Criteria and measurements: `[scdblfinder.*]` in `validation/tolerances.toml`; the files are in the manifest.

**Status (2026-12-07): M19 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M19): `rcompat` has `rpois` (with R's state between calls), `exp_rand`, `pbinom` through `pbeta` and TOMS 708's `bratio`, libstdc++'s `mt19937`, `generate_canonical` (before P0952, as GCC 14.3 built the installed xgboost) and `bernoulli_distribution`, and C++'s fixed output with 17 decimals; all exact against R's and libstdc++'s vectors, `pbinom` also on 16,785 of cxds2's own calls (`[scdblfinder.Q0]`).

**Status (2026-12-07): M20 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M20): `crates/scdblfinder` ports Q1-Q4 (the features, the artificial doublets, cxds2, the normalisation and the sparse centred irlba PCA), exact on tier T (both routes; the SCT route's instrumented runs made for it on tier T, the user's option A of 2026-12-07) and tier P (RNA route), both profiles, Q4 under each run's own kernel (`[scdblfinder.Q1]`-`[scdblfinder.Q4]`).

**Status (2026-12-07): M21 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M21): `scdblfinder::knn` ports `.evaluateKNN` (Annoy by item with knncolle's self-removal, the kNN features with R's recycling of the weights and its long-double `rowSums`), exact from R's PCs on all 30 runs and chained under each kernel (`[scdblfinder.Q5]`).

**Status (2026-12-07): M22 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M22): `crates/xgboost` ports the path of xgboost 3.2.0.1 scDblFinder reaches (the DMatrix and its columns sorted by libstdc++'s `std::sort`, `binary:logistic` and its base score, ColMaker and `prune`, the predictor, `logloss`, the subsample on the global `mt19937`, the reductions at a given thread count) and `scdblfinder::xgbtrain` the R side (`xgb.cv`'s folds, the CV loop, early stopping, nrounds, the final fit); exact on every training call of T and P (90, teacher-forced), and at 8 threads against M18's replays (`[scdblfinder.Q6]`). The decision point was not reached: no part needed FFI or a tolerance.

**Status (2026-12-08): M23 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M23): `scdblfinder::run::run` is the library entry point (A3), from the counts in memory to every output in memory, both routes (the SCT route's corrected counts made in process); `scrust scdblfinder` reads, calls and writes, and `scrust validate scdblfinder` compares kernel-gated. Q7 and Q8 are exact teacher-forced on 30 runs; end to end, under the reference's kernel, every file is R's byte for byte on tiers T (both routes) and P (RNA route), both profiles, 1 and 8 CPUs (45 comparisons); the saved singlets, their counts and the logged messages are identical (30 runs); the files do not depend on `--threads`, and the in-memory route gives the command's files; tier T also from committed fixtures in CI (`[scdblfinder.Q7]`, `[scdblfinder.Q8]`, `[scdblfinder.saved.m23]`, `[scdblfinder.M23_*]`).

**Status (2026-12-09): M24 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M24): `scrust scdblfinder --recluster` re-clusters the singlets in process, from memory, as `scdblfinder.R` does before saving them, through the code `scrust doubletfinder --recluster` uses (now `crates/scrust/src/recluster.rs`), with the PCA guard's context `scdblfinder`. K12's checks on tier T (both routes) and P (RNA route), both profiles (30 runs): the in-process route equals the two-command route, with and without the export, and without `--recluster` the files equal M23's (2,430 files); against the saved objects' re-clustering (the test references and the rerun's outputs, exported once at level labels by `m24_export.sbatch`; the SCT route against M8's exports of the references from before the fix) identical in the production profile, within the kernel floor in the portable one; the peak is the larger step's (`[scdblfinder.M24_recluster]`, `[scdblfinder.M24_in_memory]`). No new R reference runs.

**Status (2026-12-09): M25 done** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M25): `scrust scdblfinder --recluster` on all 150 outputs of the workflow's rerun (RNA route), in the production profile on the CPU type every rerun job ran on (Sapphire Rapids): the doublet set, the singlets, their RNA counts and the logged messages identical to the saved outputs on all 150 (3.1 billion values); the re-clustering identical to the saved objects' (labels, levels, silhouette widths, purities, logged numbers; 15.3 million values, after the 145 further exports of `m24_export.sbatch`); the in-process route equal to the two commands (3,750 files); every manifest checks. scrust took 4.1 h in all against the workflow jobs' 13.8 h, at a median tenth of their peak memory ([`scdblfinder_m25.tsv`](validation/scdblfinder_m25.tsv); `[scdblfinder.M25_panel]`). No new R reference runs. Step 3 now needs M26.

**Status (2026-12-09): M26 done; Step 3 complete** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), M26; [docs/benchmarks.md](benchmarks.md)): the benchmark's scDblFinder rows (`scdblfinder.R` at `eafeafe` against `scrust-a92100a`, five tier-P objects, three repeats, 1 and 32 threads; every run checked): scDblFinder alone 1.3–4.9× less CPU time than R at one thread and 3.6–9.7× less memory; the whole rule in one process 1.7–4.2× less CPU time and 7.4–31× less memory, 2.4–9.0× sooner at 32 threads; xgboost's training, on one thread to reproduce production's sums, takes 39–79% of scrust's CPU time. The guide's page `docs/guide/scdblfinder.md`, the chaining page, the index and its schematics, and `validate.md`; `check_docs.py` passes all 1,244 checks on fresh runs in both profiles. The loaders read `scrust scdblfinder`'s calls by scDblFinder's column names (M23 had reused the role `doublet_calls` without teaching them its columns); their tests pass (R 93, Python 15).

**Status (2026-12-10): xgboost's training on `--threads`** ([docs/validation/scdblfinder.md](validation/scdblfinder.md), "xgboost's training on `--threads`"; [docs/benchmarks.md](benchmarks.md)): after Step 3, on branch `xgb_parallel_dev`. The split search was 90–92% of the training. The five CV folds now grow their trees at once once each round's draws are made in fold order, the split search runs by feature, and the row loops by row, on `--threads`; `--xgb-threads`'s sums and every output are unchanged: Q6, Q7 and Q8 teacher-forced exact on 1, 3 and 8 jobs, `m23_tiers.sbatch`'s checks identical in both profiles, the benchmark's runs at 1 and 32 threads identical to R's and to M26's binary's. At 32 threads the training takes 3.1–13× less wall time and `scrust scdblfinder` alone finishes 2.0–6.7× sooner than with M26's binary (5.4–13× sooner than R); at one thread nothing changes. No new R runs, no tolerance changed.

M19 and M21 need only M18; M20 needs M19; M22 needs M18 and M19; M23 needs M20–M22; M24 needs M23; M25 needs M24; M26 needs M23 (and M25 for the panel's numbers). As in Steps 1 and 2, the parts that use no BLAS (M21, M22) are checked first on R's own inputs, on any machine.

**What belongs in Step 3, and what can follow:**
- **In Step 3:** M18–M26. Step 3 is complete when M23, M24 and M26 are met, with M25 as the full-panel confirmation.
- **Can follow:** scDblFinder's other paths (`clusters` given or computed, with its cluster-based doublets, origins and statistics; `samples` and `multiSampleMode`; `knownDoublets`; `aggregateFeatures`); xgboost's other tree methods.

### D7. Risks and mitigations

- **xgboost's exactness.** Float gradients, the logistic transform in float, the split enumeration's order and ties, `prune`, the base score, the subsample's draws and the per-thread sums all have to be copied; one last-bit difference changes a split and every tree after it.
  - Mitigation: the harness's per-tree dumps under teacher forcing (Q6), statement-by-statement port of ColMaker and the predictor, M22's decision point, FFI as the fallback.
- **Threads:** ColMaker's sums depend on the thread count, and R's thread count depends on the job's CPUs.
  - Mitigation: the production jobs had one CPU; `--xgb-threads` reproduces a given count; P2 and the floor measure the dependence; the panel table records each job's CPUs. The port's own threads (`--threads`) split only work whose result does not depend on the split, so the training runs in parallel with R's one-thread sums (2026-12-10).
- **R's `rpois`** draws a variable number of uniforms; one wrong count shifts every later draw (irlba's start, the folds).
  - Mitigation: Q0 vectors over the means that occur (halves and integers up to the counts' maximum), and `.Random.seed` after Q2.
- **The PCA's last bits** (A5b) reach Annoy's float items, then the features and xgboost.
  - Mitigation: end-to-end exactness under the reference's kernel; the floor measures how often kernels change the calls.
- **Matrix's sparse products** (irlba's `A %*% v` on a `dgCMatrix`, cxds's products): their summation order, and whether any of them reaches BLAS, is checked in M20 against Matrix 1.7-6's source.
- **Only at scale:** pairs drawn without replacement (over 50,000 parents), the 25,000 cap, no normalisation over 50,000 columns, the dense matrices R builds (the Poisson block, `cxds`'s `1 − t(Bp)`, the features), and over 25,000 cells. Mitigation: the tier-P objects above cover each.
- **Explicit zeros** in `e` decide `cxds`'s density test; the stored entries of the input and of the doublets are copied exactly.
- **The SCT route's input** (the interim check only) is the corrected counts, which `cluster` already reproduces (K10 on T and P; M17 on all 840), so it adds no new numerics; until M17, M25 also checks them against the saved inputs' SCT layers.

## Part E: Step 4, emptyDrops

Step 4 ports DropletUtils 1.30.0's `emptyDrops`, as the workflow's `emptydrops.R` calls it, together with what that script does with the cells it calls. Part E was researched on 2026-12-10 (the user's words: "Yes, draft Part E"), as Parts C and D were before Steps 2 and 3. The code path below was read in the source tarballs; `third_party/fetch_sources.sh` now fetches DropletUtils 1.30.0, dqrng 0.3.2, edgeR 4.8.2, beachmat 2.26.0 and BH 1.90.0-1. DropletUtils' conda build (`r45ha27e39d_0`) was compiled against dqrng 0.3.2 and BH 1.90.0-1: its recipe's host requirements are the versions installed. No R was run while planning, and no probe was made. What reading could not settle is listed as M27's probes (E6). E1 and E2 record the code path, the first step of A7's cycle; milestones M27–M32 (E6) carry out the rest.

**What "the original" is.** The workflow's call has been the same since the FDR cut was tightened from 0.01 to 0.001 (pipeline `665b78d`, 2026-10-14). The 30 outputs of the workflow's rerun of 2026-12-03 were made at `9dbbf1e` or later, the commit that writes the gene IDs in column 1 of `features.tsv`. Those 30 outputs are the full panel. `cteleta` is excluded in the workflow's config, so the 31 samples in the samplesheet give 30 outputs. The test reference (`tests/reference_outputs/testdata/results/emptydrops/`): its `.rds` dates from 2026-11-06 (`320f428`), the same call; `9dbbf1e` itself refreshed its `_filtered_matrix/features.tsv.gz`, so its column 1 holds the gene IDs too (M27 found this; this paragraph said otherwise while planning).

### E1. Reference behaviour

The reference is DropletUtils 1.30.0 in the pinned env, with edgeR 4.8.2, dqrng 0.3.2, BH 1.90.0-1 (Boost 1.90), beachmat 2.26.0, scuttle 1.20.0, BiocParallel 1.44.0, Matrix 1.7-6 and R 4.5.3. The script reads the raw matrix and calls `emptyDrops` once, with every default, right after `set.seed(12345)`:

```r
droputil_rawdata <- read10xCounts(raw)                         # dgCMatrix, all barcodes
colnames(droputil_rawdata) <- droputil_rawdata$Barcode
rownames(droputil_rawdata) <- make.unique(rowData(droputil_rawdata)$Symbol)
set.seed(WORKFLOW_SEED)
dropletutils_out <- emptyDrops(counts(droputil_rawdata))
is.cell <- !is.na(dropletutils_out$FDR) & dropletutils_out$FDR < 0.001
```

`emptyDrops`' defaults are `lower = 100, retain = NULL, barcode.args = list(), round = TRUE, test.ambient = FALSE, BPPARAM = SerialParam()`. `testEmptyDrops` adds `niters = 10000, ignore = NULL, alpha = Inf, by.rank = NULL, known.empty = NULL`. The steps:

0. **The input.** `read10xCounts` (type `mtx`, `delayed = FALSE`, `mtx.class = "CsparseMatrix"`) reads `matrix.mtx.gz` with DropletUtils' own C++ reader (`read_mm`) into a `dgCMatrix` of doubles: all barcodes, all features, in file order. The row and column names change nothing in the call.
1. **Totals.** `round(m)` (the values are integers already) and `totals = as.integer(round(colSums(m)))`.
2. **The putative empty droplets and the ambient profile** (`.get_putative_empty`, `.compute_ambient_stats`):
   - `assumed.empty = totals <= 100`;
   - the genes with `rowSums(m) == 0` over all barcodes are dropped, here and for everything after;
   - `ambient.prof = rowSums` of the empty droplets;
   - `ambient.prop = goodTuringProportions(ambient.prof)` (edgeR's `goodTuring`, which calls the C `good_turing`: the simple Good–Turing estimator with `conf = 1.96`, its log-linear fit in double with glibc's `log` and `exp`; genes with a zero count get `P0/n0`);
   - `.safe_good_turing`: if a proportion is ≤ 0 (no singletons, so `P0 = 0`), those genes share `1/sum(ambient.prof)` equally and the rest are scaled by `1 − 1/sum(ambient.prof)`.
3. **The tested droplets:** `keep = !assumed.empty`, the barcodes with more than 100 counts (`test.ambient = FALSE`, `ignore = NULL`). `alpha = Inf`, so the plain multinomial is used: the Dirichlet-multinomial branch, `.estimate_alpha` and Boost's gamma draws are not reached.
4. **Log-probabilities:**
   - `colBlockApply(obs.m, .compute_multinom_prob_data)`: for each stored entry, `x·log(prop[i]) − lfactorial(x)`. `lfactorial` is R's `lgammafn(x + 1)`, not glibc's. The entries are summed per column by `tapply(…, sum)`, R's `sum` with its long-double accumulator, in `nzwhich`'s order;
   - `rest.P = lfactorial(obs.totals)`;
   - `LogProb = obs.P + rest.P`.
   - M27 checks the block layout of `colBlockApply` on a `dgCMatrix` and the order of `nzwhich`.
5. **The Monte Carlo p-values** (`.permute_counter`, C++ `montecarlo_pval`):
   - **Ordering:** `o = order(totals, probs)` over the tested droplets, where `probs` is `obs.P`, the data part of the log-probability alone (`.permute_counter(totals = obs.totals, probs = obs.P, ...)`; M28 found this, the text said `LogProb` while planning). Within a run of equal totals `rest.P` is the same, so the order is `LogProb`'s too, but the values compared below are `obs.P`'s. Then `rle` of the sorted totals.
   - **Seeds:** with one worker, `generateSeedVectors(10000, nwords = 2)` (dqrng) draws two 32-bit words per iteration from R's stream. Each word is `R_unif_index(2^32)` with `sample.kind = "Rejection"`: `rbits(32)` takes three uniforms, so the seeds take 60,000 uniforms in all. Iteration *i* gets seed vector *i* and stream *i* (1-based).
   - **Each iteration:**
     - a fresh `pcg32(convert_seed<uint64_t>(seed), stream)`, from dqrng's `pcg_random.hpp`;
     - a `boost::random::discrete_distribution<>` over the ambient proportions: Walker's alias table, built in double from the weights normalised by their mean;
     - each draw takes `uniform_int_distribution<int>(0, ngenes − 1)` and then a `uniform_01<double>`, both from Boost on the 32-bit engine;
     - the walk draws one molecule at a time up to each run's total, accumulating in double, in two steps, `curp += logprob[chosen]` and then `curp -= std::log(++count[chosen])`, where `logprob` is `std::log` of each ambient proportion, computed once before the iterations (glibc's `log`; M27 read this from `montecarlo_pval.cpp`: two roundings per molecule, not one);
     - at each run's total, `std::lower_bound` over that run's sorted `obs.P` values finds the first one ≥ `curp`, and that position's count is incremented (`curp` too leaves out the multinomial coefficient);
     - after all iterations, the counts are accumulated within each run.
   - **Result:** `n.above` in the original order, `PValue = (n.above + 1)/10001`, `Limited = n.above == 0`.
   - **No BLAS anywhere,** and each iteration depends only on its own seed and stream. The result is therefore the same for any split of the iterations across workers: R's `per.core` split keeps iteration *i* on seed *i* and stream *i*.
6. **The knee** (`barcodeRanks(m, lower = 100)`; `exclude.from = 50, window = 1, gradient.threshold = −1`):
   - totals ranked in decreasing order; the mid-rank of each run of equal totals;
   - the runs with total > 100 and mid-rank > 50, on `log10`;
   - a window of length 1 slid along the curve, with linear interpolation (`findInterval(left.open = TRUE, checkNA = FALSE)`; `checkNA` has no effect in R 4.5.3, whose C code tests the argument's SEXP pointer rather than its value, so an NA target would give NA either way: M28);
   - the knee is the window with the smallest gap whose midpoint lies above its chord, before the first elbow; it is `10^y` (`R_pow`). The inflection is computed too.
   - Version 1.30.0 uses this window algorithm, not the smoothing spline of older versions.
7. **Retain and FDR:**
   - `retain = knee`;
   - `PValue` is set to 0 where `Total >= retain`;
   - `FDR = p.adjust(p, "BH")` over all barcodes, with `NA` for the untested;
   - the call returns a `DataFrame`, one row per barcode named by barcode: `Total`, `LogProb`, `PValue`, `Limited`, `FDR`. Its metadata holds `lower`, `niters`, `ambient` (the proportions, named by gene), `alpha` and `retain`.
8. **The cells:** `FDR < 0.001` and not `NA`, in barcode order.

**What the workflow does with the cells,** and the outputs it saves:
- **The called cells' counts,** `<sample>_emptydrops_filtered_matrix/`:
  - `counts(droputil_filtered)` as a `dgCMatrix`, through `writeMM` (`%%MatrixMarket matrix coordinate real general`), then gzipped;
  - `barcodes.tsv` (the called barcodes);
  - `features.tsv`: ID, Symbol and `Gene Expression`. Every raw matrix in the panel and the test matrix have three-column features, all of type `Gene Expression`, so the input's feature lines carried over unchanged are the same lines.
- **The Seurat object,** `filtered_seurat_emptydrops_<sample>.rds`:
  - `logNormCounts` (scuttle: library-size factors centred to mean 1; `log2(x/sf + 1)` on the stored values) puts `logcounts` and the `sizeFactor` column in place;
  - `as.Seurat(counts = "counts", data = "logcounts")` makes a v3 `Assay` named `originalexp`, renamed `RNA`. The `data` layer is scuttle's `logcounts`, not Seurat's LogNormalize. The metadata columns are `nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode`, `sizeFactor` and `percent.mt` (C3j, from the RNA counts, with the sample's `--mt-genes` list when given);
  - then the chain (C1): SCTransform (v3 path, seed 12345, `vars.to.regress` as configured: none by default), the PCA guard (`context = "emptydrops"`), RunPCA, RunUMAP, FindNeighbors, FindClusters, the silhouette and purity.
- **The levels:** `nclusters.txt` and `cluster_ids.txt`, which Snakemake marks `temp`.
- **What is never saved:** the per-barcode statistics, the knee, the ambient profile and `alpha`. The log holds nothing of emptyDrops: no message is printed. Only direct R runs supply them.

Part C already reproduces the chain on these objects: K1 covers the v3 path (M11), and M17 compared all 30 objects of the production run of 8 and 9 November. The rerun of 2026-12-03 remade them from the same calls.

### E2. Map of random-number use

| Point | R's stream | Notes |
|---|---|---|
| `set.seed(12345)` before `emptyDrops` | reset | |
| `bpstart(SerialParam())` | no draws (as D2's P2 found) | one worker |
| totals, ambient profile, Good–Turing, log-probabilities, knee, BH | none | |
| `.setup_pcg_state` → `generateSeedVectors(10000, 2)` | 20,000 calls to `R_unif_index(2^32)`, 3 uniforms each: 60,000 uniforms | `Rcpp::RNGScope` around the call; the only draws from R's stream in `emptyDrops` |
| `montecarlo_pval` | none from R | per iteration, `pcg32(seed_i, stream i)`; the alias table's `uniform_int` and `uniform_01` (Boost's, with their rejection loops) |
| `logNormCounts`, `as.Seurat` | none | |
| SCTransform onwards | as C2 | `seed.use = 12345` resets the stream, so nothing before reaches it |

The stream after `emptyDrops` reaches nothing, because SCTransform resets it, but M27's instrumented run records `.Random.seed` after `generateSeedVectors` to pin the count.

**Threads.** R's call is serial. In the port, the iterations are independent and `n.above` is an integer sum, so `--threads` can split them with no change to any output.

### E3. Rust design

**Crate:** `crates/emptydrops` (library), and the command `scrust emptydrops`.

**Reused:**
- `scio`: the 10x reader (Cell Ranger v3 layout, gzipped), `Counts` in and `Counts` (the called cells, `Counts::keep_cells`) out, the 10x writer, the manifest;
- `rcompat`: the RNG and `R_unif_index`, `order` (R's radix order; one key until M28, which adds `order` by an integer and a double key for `order(totals, probs)`), `lgammafn`, R's long-double `sum` and `cumsum` (`cumsum` added by M29), `R_pow`, glibc's `log`, `log10` and `exp`;
- `cluster`: the chain's entry point (C3h), for the downstream clustering (`--cluster`), with `percent.mt` (C3j);
- `scdblfinder::processing`: scuttle's `librarySizeFactors` and `normalizeCounts` (M20), for `logNormCounts`, if the user chooses to reproduce the RNA `data` layer (below).

**New:**
- in `rcompat`: `p.adjust("BH")`, `findInterval` (`left.open`), `rle`; dqrng's `generateSeedVectors` and `convert_seed`; PCG32 (`pcg_engines::setseq_xsh_rr_64_32`, from dqrng 0.3.2's header); Boost 1.90's `uniform_int_distribution` (`generate_uniform_int`), `uniform_01<double>` and `discrete_distribution`'s alias table (construction and draw);
- in `emptydrops`:
  - edgeR's `good_turing` and `goodTuringProportions`;
  - `.safe_good_turing`;
  - the log-probabilities;
  - the Monte Carlo, with the alias table built once and reused, which gives the same draws as building it in every iteration;
  - `barcodeRanks`' knee and inflection;
  - the FDR and the calls.

**Command:**
```
scrust emptydrops --raw <10x raw dir> --out <dir> [--lower 100] [--niters 10000] [--fdr 0.001] [--seed 12345] [--threads N]
                  [--cluster] [--cluster-preset workflow] [--cluster-params <file.toml>] [--cluster-export]
                  [--sample <id>] [--mt-genes <file>]
```
- `--fdr` sets the FDR cut (`FDR < --fdr`, untested barcodes never called). The cut is the workflow's, not part of `emptyDrops`. Its default, 0.001, is the cut of the workflow's rerun of 2026-12-03 (since pipeline `665b78d`), as the user asked on 2026-12-10. The per-barcode table does not depend on it: only `cells/`, the clustering and the summary's counts do, and `summary.json` records it.
- The other `emptyDrops` arguments that the workflow leaves at their defaults (`retain`, `test.ambient`, `ignore`, `alpha`, `by.rank`, `known.empty`, `barcode.args`) are out of Step 4 (E6, "Can follow"). The parameters' file records them at their defaults.
- `--threads` splits the Monte Carlo's iterations (and the log-probabilities' columns) without changing any output.
- `--cluster` hands the called cells from memory to the chain, as `scrust doubletfinder --recluster` hands on the singlets, into `cells_clusters/`, which is what `scrust cluster --counts <out>/cells` writes. `--sample` and `--mt-genes` are as the workflow's script takes them.

**Library entry point** (A3): `emptydrops::run(raw: Cow<scio::Counts>, &Params, threads, observer) -> Called`.
- `Called` holds every output the files hold:
  - the per-barcode table;
  - the ambient proportions, with the dropped genes;
  - `lower`, `niters`, `alpha`, `retain`;
  - the knee and the inflection;
  - the RNG digests;
  - the called cells as `scio::Counts`.
- There is no file I/O; the observer sees each stage.

**Outputs** (every output of the original, and the counts):
- `emptydrops.tsv.gz`: `emptyDrops`' `DataFrame`, one row per barcode in input order: `barcode`, `Total`, `LogProb`, `PValue`, `Limited`, `FDR`. Doubles are written as `%.17g` and untested barcodes as `NA`. It is gzipped, since it can run to millions of rows;
- `ambient.tsv`: the metadata's `ambient` proportions, with each gene's ID and symbol;
- `summary.json`:
  - the metadata (`lower`, `niters`, `alpha`, `retain`);
  - the knee and the inflection;
  - the numbers of barcodes, tested droplets, `Limited` droplets, retained droplets and cells;
  - the FDR cut, the parameters, versions, seed, the digest of `.Random.seed` after the seeds, timings, peak RSS and the manifest. New roles are new values (C3f), so the schema is unchanged;
- `cells/` (A3): the called cells' counts as a new 10x directory, from the raw counts exactly as stored, with the input's feature lines. This is the workflow's `<sample>_emptydrops_filtered_matrix/`, and SoupX and decontX read it on the emptyDrops arms;
- with `--cluster`, `cells_clusters/`: what `scrust cluster --counts <out>/cells` writes, a nested output (C3f, C3h). The workflow's `nclusters.txt` and `cluster_ids.txt` are its levels.

**The saved object's own normalisation: option A, the user's decision of 2026-12-10.** The `.rds` holds two things the chain's export does not: scuttle's `logcounts` as the RNA `data` layer, and the metadata `sizeFactor`, `Sample`, `Barcode`, `nCount_originalexp` and `nFeature_originalexp`. Until now the loaders did not rebuild them (C3g). Nothing downstream in the workflow reads them: SoupX and decontX read the counts and the clusters. Two options were weighed, and the user chose A:
- **A (chosen):** with `--cluster-export`, write `logcounts` as normalised data (its own role, never 10x counts; A3, C3f) and the five columns in the metadata, and teach the loaders to put them in the RNA `data` layer and the metadata. This keeps "every output of the original" for the object as a whole. It is a new role and new loader behaviour, not a schema change.
- **B (not chosen):** leave them out, as C3g leaves out the other steps' metadata columns, and say so in the guide.

**`scrust validate emptydrops`:** compares the stage dumps and outputs against R's (E5). emptyDrops has no BLAS, so every stage is exact on any kernel; only `--cluster` is kernel-gated (A5b).

### E4. Validation data

**Inputs:** the raw matrices themselves (`<tenx_datadir>/raw_feature_bc_matrix/`), read in place; nothing is exported. `validation/emptydrops_panel.tsv` lists the 30 samples with their matrices' dimensions, stored entries and called cells, and the jobs' nodes, CPU types, time and peak RSS (from the logs' paths and sacct), as M7's and M18's tables do.

**Reference scripts** (A4):
- `export_emptydrops.R`, from each saved object:
  - its cells and their RNA counts;
  - the metadata columns (`sizeFactor` included) and the RNA `data` layer;
  - the clustering, at level labels, as `m24_export.sbatch` exports it.
  The 30 `_filtered_matrix/` directories need no R: they are plain 10x files.
- `reference_emptydrops.R`: the direct run of the script's calls on a raw matrix. It writes every output as plain files: the whole `DataFrame` with its metadata, `barcodeRanks`' knee and inflection, the cells and their counts, then the chain's files as `reference_clustering.R` writes them. Each run must reproduce the saved cells and counts (the cross-check of A4).
- `instrumented_emptydrops.R`, the same run, dumping every stage:
  - the totals, the dropped genes, the ambient profile and Good–Turing's internals (`r`, `n`, `n0`, `P0`, the slope, the proportions);
  - `obs.P` and `rest.P`;
  - the order `o`, the runs and the seeds;
  - `n.above`;
  - the knee's windows;
  - `.Random.seed` after `generateSeedVectors`.
- A C++ harness, built from DropletUtils' and dqrng's sources with BH 1.90's headers and the env's compiler and flags, as D3's xgboost harness was. It dumps, per iteration, the PCG32 outputs, the alias table, each draw, and `curp` at each run. It runs on R's own inputs (the ambient proportions, the runs and the sorted `obs.P`), for the Monte Carlo's teacher-forced check.

**Tier T:** the workflow's test raw matrix (`testdata/raw_feature_bc_matrix/`: 2,000 features, 20,000 barcodes, 71,578 entries). The test reference called 267 cells, the cells tiers T of Parts B–D start from.

**Tier P:**

| Role | Sample | Features | Barcodes | Entries | Cells (rerun) | Why |
|---|---|---|---|---|---|---|
| small | SRR18256555 | 32,285 | 318,803 | 7.4 M | 3,880 | B4's small sample |
| fewest cells | sc109 | 38,993 | 2,247,864 | 43.2 M | 1,122 | few cells in many barcodes; the knee and the low-count tail decide the call |
| medium | 10xmousebrain | 32,285 | 1,872,742 | 53.3 M | 12,289 | B4's medium sample |
| most cells | sscovelli | 28,754 | 2,222,933 | 70.0 M | 79,409 | B4's large object; the clustering's emptyDrops base object (C4) |
| most entries | amellifera | 12,398 | 3,345,311 | 142.1 M | 72,702 | the most barcodes and entries: the memory benchmark |
| most features | ghirsutum2 | 99,452 | 3,130,002 | 82.4 M | 6,895 | the most features: the alias table's size and the Good–Turing fit |

**Full panel:** the 30 outputs of the rerun:
- the called barcodes and their counts against `_filtered_matrix/`, and the `features.tsv` lines;
- with `--cluster`, the saved objects' labels, levels, silhouette widths and purities, as K12's checks (C5) and M24 compare them;
- the `sizeFactor` column and the RNA `data` layer (option A, E3).
R is not re-run for the panel.

**The floor.** emptyDrops itself has no BLAS. M27 checks this by running T and P under both profiles' kernels and comparing the files. Only the chain after it depends on the kernel, and Part C's floor covers that.

### E5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| R0 primitives | `generateSeedVectors` against R; PCG32, Boost's `uniform_int`, `uniform_01` and alias table against the harness; `p.adjust("BH")`, `findInterval`, `rle` against R | exact |
| R1 input and ambient | the totals, the dropped genes, the empty droplets, the ambient profile, Good–Turing's internals and proportions (`.safe_good_turing` included) | exact |
| R2 log-probabilities | `obs.P`, `rest.P`, `LogProb` for every tested droplet | exact |
| R3 Monte Carlo | the seeds and `.Random.seed` after them; per iteration (harness) the draws and `curp`; `n.above` for every tested droplet; `PValue`, `Limited` | exact (teacher-forced on R's inputs, and end to end) |
| R4 knee | the knee and the inflection; `retain` | exact |
| R5 calls | `FDR` for every barcode; the cells at the default `--fdr` and at another cut (0.01, the workflow's cut before `665b78d`) | exact |
| Outputs | `emptydrops.tsv.gz`, `ambient.tsv` and `summary.json` against the direct runs' files | identical on any kernel |
| Saved outputs (T, P and the panel) | the called barcodes, their counts and `features.tsv` against the saved `_filtered_matrix/` | identical |
| Clustering | `--cluster` against the saved objects (K12's checks) and against the two commands run one after the other | as K12 |
| Saved normalisation (option A, E3) | `sizeFactor` and the RNA `data` layer against the saved objects | exact |
| In memory | the library's output written, against the command's files; `--cluster` against the two-command route | byte-identical |
| Threads | outputs at 1 and many `--threads` | byte-identical |
| Performance | peak RSS and time against the direct R run of the call and the workflow's job | lower memory and time |

R0–R5 involve no BLAS, so they are exact on any machine, end to end. Only the clustering is kernel-gated, as in Parts C and D.

### E6. Milestones

| ID | Content | Done when |
|---|---|---|
| M27 | Sources (fetched while planning), the panel table, and reference data:<br>- **probes:** that the installed functions are the tarballs' (as D's P1); `colBlockApply`'s blocks and `nzwhich`'s order on a `dgCMatrix`; that `emptyDrops` prints nothing and draws exactly 60,000 uniforms;<br>- `export_emptydrops.R` for T, P and the 30;<br>- direct runs on T and P in both profiles, and instrumented runs in one (**new R runs: the user's approval**);<br>- the C++ harness;<br>- R's memory and time | every direct run reproduces its saved cells and counts; the harness reproduces R's `n.above` on T and P; emptyDrops' files are the same under both kernels; fixtures in the manifest |
| M28 | `rcompat` additions (R0) and their vectors | R0 exact |
| M29 | The deterministic stages: totals, the ambient profile and Good–Turing, the log-probabilities, the knee, BH and the calls (given R's p-values) | R1, R2, R4, R5 exact on T and P |
| M30 | The Monte Carlo (seeds, PCG32, the alias table, the walk), split across threads; `scrust emptydrops`, the outputs, `cells/`, the library entry point (A3), `scrust validate emptydrops` | R3 exact; every file identical to the direct runs' on T and P; the saved-output checks; the in-memory test in cargo test (tier T from committed fixtures); independent of `--threads` |
| M31 | `--cluster` (and `--cluster-export`) through C3h, with `percent.mt` and `--mt-genes`; option A (E3): `logcounts`, `sizeFactor` and the other columns in the export, and the loaders' support for them (their tests through `m14_tests.sbatch`) | the clustering's checks on T and P in both profiles; the peak the larger of the two steps' |
| M32 | Full panel and documentation: the 30 runs with `--cluster` (sbatch arrays, production profile, on the CPU type of each job); the benchmark (A7 step 6) and the guide (A7 step 7: `docs/guide/emptydrops.md`, the chaining page, where SoupX and decontX read `cells/`, and the schematics; `check_docs.py` on fresh runs) | all 30 identical (cells, counts, features; the clustering as K12); the rows and findings in `docs/benchmarks.md`; every file, column, option and example the guide names checked |

**Status (2026-12-10): M27 met** ([docs/validation/emptydrops.md](validation/emptydrops.md), M27): P1 holds (514 of 514 functions); one column-major block; no output and exactly 60,000 uniforms on every run; the 21 runs on T and P (direct in both profiles with the chain, instrumented in one) reproduce the saved cells and counts byte for byte; emptyDrops' files are identical under both kernels; the harness reproduces R's `n.above` on all 7; the 30 saved objects and tier T's are exported; the production runs reproduce the saved objects, chain included.

**Status (2026-12-10): M28 met** ([docs/validation/emptydrops.md](validation/emptydrops.md), M28): `rcompat` has dqrng's `generateSeedVectors` and `convert_seed`, `pcg32`, Boost 1.90's `uniform_int`, `uniform_01` and alias table, `p.adjust("BH")`, `findInterval`, `rle` and the two-key `order`, each exact against R's or the headers' own vectors, with every engine's call count; on M27's seven instrumented runs they reproduce R's seeds and stream, each alias table, the traced iterations' engine outputs and chosen genes, and the order and runs `montecarlo_pval` is given. The Monte Carlo compares `curp` with `obs.P`, not `LogProb` (E1 corrected).

**Status (2026-12-10): M29 met** ([docs/validation/emptydrops.md](validation/emptydrops.md), M29): `crates/emptydrops` has R1, R2, R4 and R5 (the totals, the ambient profile and edgeR's Good–Turing with `.safe_good_turing`, `obs.P`, `rest.P` and `LogProb`, `barcodeRanks`' knee and inflection, `retain`, the p-values given to BH, `FDR` and the cells), each exact on tier T and the six tier-P objects, chained from the raw matrix and teacher-forced on R's inputs; the cells at FDR < 0.001 and < 0.01 are R's. `rcompat` gained `cumsum` in long double (E3's list lacked it). No object reaches `.safe_good_turing`'s correction.

**Status (2026-12-11): M30 met** ([docs/validation/emptydrops.md](validation/emptydrops.md), M30): `crates/emptydrops` has the Monte Carlo (`.permute_counter`, `montecarlo_pval`: the seeds from R's stream, `pcg32` per iteration, Boost's alias table built once, the walk, `lower_bound` on the run's sorted `obs.P`), its iterations split across threads, and the library entry point `emptydrops::run::run` (A3) with the files; `scrust emptydrops` writes `emptydrops.tsv.gz`, `ambient.tsv`, `summary.json` and `cells/`, and `scrust validate emptydrops` compares a run with an R direct run and with the saved `_filtered_matrix/`. R3 is exact (teacher-forced on tier T; chained on T and P); every file is identical to both profiles' direct runs on T and P; `cells/` is identical to the saved outputs; the in-memory route gives the command's bytes (tier T from committed fixtures, in `cargo test`); the files do not depend on `--threads`. The manifest gains the roles `droplet_table` and `ambient_profile` (new values within version 1). At 8 threads the command took 0.25–57 s and peaked at 4.3 GiB on T and P.

**Status (2026-12-11): M31 met** ([docs/validation/emptydrops.md](validation/emptydrops.md), M31): `scrust emptydrops --cluster` clusters the called cells in process into `cells_clusters/` (what `scrust cluster --counts <out>/cells --preset workflow --percent-mt` writes; `--mt-genes`, `--cluster-preset`, `--cluster-params`, `--cluster-metadata`), through the re-clustering module shared with M15 and M24. Option A (the user's choice of 2026-12-11: a `scrust cluster` option): `--cluster-export` adds `scrust cluster --log-norm-counts` (scuttle's `logNormCounts()`: `sizeFactor` in `metadata.tsv`, `rna_logcounts.mtx.gz` in the export, role `rna_logcounts`, scale `log_normalized_counts`) and `cells_metadata.tsv` as `--metadata` (`nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode`); both loaders put the logcounts in the RNA `data` layer (`logcounts` assay, `layers["logcounts"]`) and type the columns. On T and P in both profiles the in-process route gives the two-command route's files, the clustering is R's direct run's of the same profile and, in production, the saved objects' (the logged numbers too), and option A's parts are R's and the saved objects' exactly; the loaders' logcounts and size factors equal scuttle's own. The peak is the larger of the two steps', not their sum (up to 0.15 GiB above it on the two largest objects, with the allocator settled at the hand-off).

**Status (2026-12-12): M32 met; Step 4 complete** ([docs/validation/emptydrops.md](validation/emptydrops.md), M32; [docs/benchmarks.md](benchmarks.md)): `scrust emptydrops --cluster --cluster-export` on all 30 outputs of the workflow's rerun, production profile on Sapphire Rapids: `cells/` identical to the saved `_emptydrops_filtered_matrix/` (856 million values), the in-process route equal to the two commands (1,170 files), the clustering identical to the saved objects with the logged numbers (5.6 million values), option A's parts exact (858 million values), every manifest checks; 0.41 h in all at 8 threads against the jobs' 3.26 h, at a median 12% of their peak memory ([`emptydrops_m32.tsv`](validation/emptydrops_m32.tsv); `[emptydrops.M32_panel]`). The benchmark (`emptydrops.R` at `eafeafe` against `scrust-7a78e77`, six tier-P samples, three repeats, 1 and 32 threads; every run checked): emptyDrops alone 1.6–6.6× less CPU time than R at one thread and 3.1–6.1× less memory; the whole rule in one process 1.8–3.6× less CPU time, 3.8–18× less memory, 6.4–14× sooner at 32 threads. The guide's page `docs/guide/emptydrops.md`, the chaining page (with SoupX and decontX reading `cells/`), `cluster.md`'s `--log-norm-counts`, the index and its schematics, and `validate.md`; `check_docs.py` passes all 1,445 checks on fresh runs in both profiles. No new R reference runs.

Dependencies:
- M28 and M29 need only M27;
- M30 needs M28 and M29;
- M31 needs M30;
- M32 needs M31.

As in Steps 1–3, the parts that use no BLAS are checked on R's own inputs first. In Step 4 that is all of emptyDrops.

**What belongs in Step 4, and what can follow:**
- **In Step 4:** M27–M32. Step 4 is complete when M30, M31 and M32 are met.
- **Can follow:**
  - the other `emptyDrops` arguments (`test.ambient`, `ignore`, `retain`, `by.rank`, `known.empty`, a finite `alpha` with its estimate and Boost's gamma draws);
  - `emptyDropsCellRanger`;
  - `ambientProfileBimodal`;
  - reading Cell Ranger's `.h5`.

### E7. Risks and mitigations

- **The Monte Carlo's draws.** Boost's `uniform_int` and `uniform_01` reject some engine outputs. One wrong count of engine calls shifts every later draw in that iteration.
  - Mitigation: the harness's per-iteration dumps (R3), R0's vectors over the gene counts that occur, and a statement-by-statement port of Boost 1.90's code.
- **The alias table's construction.** Boost builds it in double from the normalised weights, with the order of its small and large lists. A last-bit difference changes which gene a draw picks.
  - Mitigation: the harness dumps the table, and R0 checks it.
- **Ties at `lower_bound`.** `curp` is compared with `obs.P` values that were computed by another route: R's long-double sum against the C++ running sum in double. The comparison is reproduced, not recomputed.
  - Mitigation: R2 exact first. The harness records which position each iteration hits.
- **Cost.** Each iteration walks up to the largest tested total, one molecule at a time: 10,000 times the largest droplet's count, which can be hundreds of thousands. This is the step's main cost in R as in Rust.
  - Mitigation: the iterations are independent, so `--threads` divides them exactly.
- **Memory:** raw matrices of up to 142 million entries and 3.3 million barcodes. R builds several copies (`round`, the subsets, the blocks).
  - Mitigation: the port reads the matrix once and works on column views; amellifera is the memory benchmark.
- **`colBlockApply`'s blocks and `nzwhich`'s order** decide the order of each column's long-double sum.
  - Mitigation: M27's probe; R2 exact.
- **The test reference's `features.tsv`.** While planning it was thought to predate `9dbbf1e`; M27 found that `9dbbf1e` refreshed it, and tier T's direct runs reproduce all three files byte for byte. No mitigation is needed.
- **Option A's normalisation** uses scuttle's code, already ported for scDblFinder (M20); its factors and values are exact there.

---

## Part F: Step 5, decontX

Step 5 ports decontX 1.8.0's `decontX`, as the workflow's `decontx.R` calls it, and what that script does with the decontaminated counts. Part F was researched on 2026-12-13 (the user's words: "start Step 5"), as Parts C, D and E were before Steps 2, 3 and 4. The code path below was read in the source tarballs: `third_party/fetch_sources.sh` now fetches decontX 1.8.0, MCMCprecision 0.4.2, uwot 0.2.5, dbscan 1.2.7, RSpectra 0.16-2, FNN 1.1.4.1 and withr 3.0.3, the versions installed in the production env. decontX's conda build (`r45ha27e39d_0`) was compiled against Rcpp 1.1.1, RcppEigen 0.3.4.0.2 and BH 1.90.0-1 (its recipe's host requirements); its C++ includes only Rcpp's and Eigen's headers. No R was run while planning, and no probe was made. What reading could not settle is listed as M33's probes (F6). F1 and F2 record the code path, the first step of A7's cycle; milestones M33–M39 (F6) carry out the rest.

**What "the original" is.** `decontx.R` has made the same `decontX` call since the arm was added (pipeline `9b45ee7`); `8d34de1`, `345eecc`, `a91026a` and `9dbbf1e` changed only what follows it (`percent.mt`, `--mt-genes`, the env) and the emptyDrops arm's `features.tsv`. The 60 outputs of the workflow's rerun of 2026-12-03 (30 samples × the `tenx` and `emptydrops` arms, `results/decontx_raw/seurat_decontx_raw_<arm>_<sample>.rds`) are the full panel. The test references (`tests/reference_outputs/testdata/results/decontx_raw/`, two objects) date from 2026-11-06 (`320f428`), the same call.

### F1. Reference behaviour

The reference is decontX 1.8.0 in the pinned env, with MCMCprecision 0.4.2, withr 3.0.3, scater 1.38.1, scuttle 1.20.0, uwot 0.2.5, irlba 2.4.1, RcppAnnoy 0.0.23, FNN 1.1.4.1, RSpectra 0.16-2, dbscan 1.2.7, Matrix 1.7-6 and R 4.5.3. The script's call:

```r
filtered_matrix <- Seurat::Read10X(filtered)            # the called cells: Cell Ranger's filtered matrix (tenx) or emptyDrops' cells (emptydrops)
base_clusters <- as.factor(Idents(readRDS(seurat_base))) # the base object's clusters (C1: tenx2seuratrds.R or emptydrops.R)
common <- intersect(colnames(filtered_matrix), names(base_clusters))
decon_counts <- filtered_matrix[, common, drop = FALSE]
z <- droplevels(base_clusters[common])
background <- Seurat::Read10X(raw)[rownames(decon_counts), , drop = FALSE]
z_use <- if (nlevels(z) >= 2) as.integer(z) else NULL
set.seed(WORKFLOW_SEED)
decontx_result <- decontX(x = decon_counts, z = z_use, background = background, seed = WORKFLOW_SEED, verbose = FALSE)
corrected_counts <- Matrix::drop0(round(decontx_result$decontXcounts))
corrected_counts <- corrected_counts[, Matrix::colSums(corrected_counts) > 0, drop = FALSE]
```

The `"ANY"` method's defaults apply: `maxIter = 500`, `delta = c(10, 10)`, `estimateDelta = TRUE`, `convergence = 0.001`, `iterLogLik = 10`, `varGenes = 5000` (`NULL` becomes 5000 in `.processvarGenes`), `dbscanEps = 1`, `batch = NULL` (one batch, `"all_cells"`). `verbose = FALSE` prints nothing. decontX's C++ never calls RcppParallel, so the script's `setThreadOptions` changes nothing: the call is serial. The steps:

0. **The inputs.** `Read10X` reads both directories into `dgCMatrix`es of doubles, rows named by the features' column 2 through `make.unique`. Each base object was built from the same filtered matrix, so `common` is the filtered matrix's columns in order: M33 found the base objects' barcodes to be the filtered matrices', in order, on all 62 objects (the 60 and tier T's two). With `--mt-genes` the script requires the two matrices' feature lines to agree; `rownames(decon_counts)` then selects the raw matrix's rows in the same order. The port reads both directories with `scio` and requires identical feature lines.
1. **The background** (`.checkBackground`): the raw barcodes that are among the cells' are dropped, so the background is every other barcode of the raw matrix (Cell Ranger's raw matrix lists the barcodes with at least one count).
2. **The labels** (`.processCellLabels`): `z_use` is an integer vector, so `plyr::mapvalues(z, unique(z), seq_along(unique(z)))` renumbers the clusters 1..K by first appearance in the cells' order, then `as.factor`. Only the partition and the cells' order matter, not Seurat's level names. Fewer than two clusters stops with an error; the script avoids it by passing `z = NULL` (decontX's own clustering, step 4) when the base object has one cluster. No base object of the production run of 8 and 9 November has fewer than 10 (`clustering_panel.tsv`), and the rerun's have 10 to 44 (M33, `decontx_panel.tsv`), so the fallback is not reached on the panel.
3. **`.decontXoneBatch`** runs inside `withr::with_seed(12345, …)`, which saves `.Random.seed` and `RNGkind()`, sets the seed, and restores both on exit; the kinds stay the defaults (Mersenne-Twister, Inversion, Rejection). The script's own `set.seed` before the call therefore changes nothing.
4. **`.decontxInitializeZ` runs on every call, with or without `z`** (a finding of this planning: the workflow's comment says that passing `z` avoids decontX's own step, but it avoids only DBSCAN):
   - `scater::logNormCounts` (scuttle's library-size factors centred to mean 1, `log2(x/sf + 1)`; ported for scDblFinder, M20);
   - inside a second `with_seed(12345, …)`, `scater::calculateUMAP(ntop = 5000, n_threads = 1)`: the 5,000 genes of largest `rowVars` of the logcounts (`order(decreasing = TRUE)`, ties in row order; M33: scater calls `rowVars(DelayedArray(x))`, which dispatches to DelayedArray's block method for `DelayedMatrix`, whose values equal neither matrixStats', sparseMatrixStats' nor a two-pass formula bit for bit), in variance-rank order, transposed to a dense cells × genes matrix; then `uwot::umap(n_neighbors = 15, n_components = 2, pca = 50)`:
     - PCA: `irlba::prcomp_irlba(n = 50)`, implicitly centred, its start vector `rnorm(5000)` from R's stream, every product through BLAS (more than 100 cells; at most 100, `svd`, LAPACK);
     - neighbours: FNN's exact kd-tree (ANN) below 4,096 cells, Annoy at or above (Euclidean, `float`, 50 trees, `search_k = 1500`, Annoy's fixed Kiss64 seed, a single-threaded build);
     - the fuzzy simplicial set (`smooth_knn`: `log2(15)` target, 64 bisection steps, a long-double mean for the floor), the union `X + Xᵀ − X∘Xᵀ`, and edges below `max/n_epochs` pruned;
     - spectral initialisation: RSpectra's `eigs_sym` on the normalised Laplacian's lower triangle (Spectra's own deterministic start vector), the 2nd and 3rd eigenvectors scaled to a maximum of 10, plus `rnorm(2n, sd = 1e-4)`; on a disconnected graph, the first two PCs scaled instead (no draws); on failure, a shifted retry, then `runif(2n, −10, 10)`;
     - `a` and `b` from `nls` (`spread = 1`, `min_dist = 0.01`), as `float`;
     - SGD: 500 epochs up to 10,000 cells, 200 above, in `float`, serial, a PCG32 seeded from one `R::runif` and reseeded from one per epoch;
     - the coordinates centred, returned as `DecontX_UMAP_1`, `DecontX_UMAP_2`.
   - with `z = NULL` only: `dbscan::dbscan(umap, eps)` (`minPts = 5`, border points, ANN's kd-tree), with `eps` multiplied by 0.75 while one label results (at most nine tries; the noise label 0 counts as a cluster); if still one label, `stats::kmeans(t(logcounts), 2)` (Hartigan–Wong, `sample.int` from the outer stream, a dense matrix of every gene).
   - **The UMAP does not reach the decontamination.** With `z` given, its only use is the returned `estimates$all_cells$UMAP`; it draws inside its own `with_seed`, so the outer stream is unaffected.
5. **The start** (outer stream, right after `with_seed(12345)`): `theta = rbeta(nC, 10, 10)` (R's `rbeta`, Cheng's algorithm BB, two uniforms per trial with rejection). `decontXInitialize` (C++): `phi[i,k]` starts at `1e-20` and accumulates `x·theta[j]` over the stored entries in column order; `eta` is computed and then replaced by the background: `eta_tilda = rowSums(background) + 1e-20` (Matrix's margin sums of a `dgCMatrix`, a `double` per row in stored order: `Csparse_rowsum`, M35), `eta = eta_tilda/sum(eta_tilda)` (R's long-double `sum`), repeated in K identical columns.
6. **The EM** (`decontXEM`, C++, `estimate_eta = FALSE`, `estimate_delta = TRUE`), until `max(abs(theta.previous − theta)) < 0.001` or 500 iterations:
   - for each stored entry in column order: `pnative = (phi[i,k] + 1e-20)·(theta[j] + 1e-20)`, `pcontamin = (eta[i,k] + 1e-20)·(1 − theta[j] + 1e-20)`, `normp = pnative/(pcontamin + pnative)`; `new_phi[i,k] += normp·x`, `native_total[j] += normp·x`;
   - `phi`'s columns normalised by Rcpp sugar's `colSums`; `eta` returned unchanged;
   - `contamination = (colsums − native_total)/colsums`; the matrix `cbind(1 − contamination, contamination)` goes to MCMCprecision's `fit_dirichlet` (R): zeros shifted by `min(x[x > 0])·0.01`, rows renormalised (`rowSums`, long double), `colMeans(log(x))` (long double), a moment start, then `dirichlet_fp` (C++: Minka's fixed point with `R::digamma` and `R::psigamma(·, 1)`, which equal `rcompat`'s `digamma` and `trigamma` bit for bit; five Newton steps of the inverse digamma; `abstol = 0.1`); its random restart (`runif`) is reached only if the first fit gives NA;
   - `theta = (native_total + delta[1])/(colsums + sum(delta))`, with Rcpp sugar's `double` `sum` from 0 (M35);
   - `decontXLogLik` every 10th iteration and at convergence: `Σ x·log(phi·theta + eta·(1 − theta) + 1e-20)` in double, in column order.
   The returned `contamination` is the last E-step's, computed before the last `theta` update.
7. **The decontaminated counts** (`calculateNativeMatrix`, C++): each stored entry times `exp(log(phi + 1e-20) + log(theta + 1e-20)) / (exp(log(eta + 1e-20) + log(1 − theta + 1e-20)) + exp(…))`, with glibc's `log` and `exp`; the stored entries are kept: after `cbind` and the column reorder, `decontXcounts` has the input's pattern, with no explicit zero (M33, all 36 runs).
8. **The result:** `decontXcounts` (doubles, not integers), `contamination` (per cell), `z` (the renumbered labels), `estimates$all_cells` (`z`, `phi` G×K, `eta` G×K, `delta`, `theta`, `contamination`, `logLikelihood` (one value per 10 iterations and the last), `UMAP`, `iteration`) and `runParams`.

**What the workflow does after the call,** and the outputs it saves:
- `round()` (R's `nearbyint`, ties to even; M33's probe P4; no entry of `decontXcounts` is an exact half on any of M33's runs) and `drop0`; the cells whose counts all round to zero are dropped, with a message in the log (37 of the 60 runs: 1 to 722 cells; sscovelli loses 661 and 722);
- `CreateSeuratObject`, `percent.mt` on the RNA counts (C3j), then the chain (C1): SCTransform, the PCA guard (`context = "decontx"`), RunPCA, RunUMAP, FindNeighbors, FindClusters, the silhouette and purity; saved as `seurat_decontx_raw_<arm>_<sample>.rds`, with the `temp` level files.
- **What is never saved:** the unrounded counts, the contamination, the labels decontX used, `phi`, `eta`, `delta`, `theta`, the log-likelihoods, the iterations and decontX's UMAP. The log holds only the number of dropped cells. Only direct R runs supply the rest.

Part C reproduces the chain on these objects: M17 compared the 60 objects of the production run of 8 and 9 November (kind `decontx`); the rerun remade them from the same calls.

### F2. Map of random-number use

| Point | R's stream | Notes |
|---|---|---|
| `set.seed(12345)` in the script | reset | overridden: `with_seed` saves and restores around it |
| outer `with_seed(12345)` | reset | the kinds unchanged (defaults) |
| `logNormCounts` | none | |
| inner `with_seed(12345)`: `calculateUMAP` | `rnorm(5000)` (irlba's start, more if the Lanczos meets an invariant subspace); `rnorm(2n)` (the spectral init's jitter; `runif(2n)` on its last fallback; none on a disconnected graph); `1 + n_epochs` calls to `R::runif` (the SGD's PCG32 seeds) | restored on exit: no effect on the outer stream. Annoy (Kiss64, fixed seed) and Spectra (fixed start) draw nothing from R |
| `dbscan` (`z = NULL`) | none | |
| `kmeans` (`z = NULL`, one label after DBSCAN) | `sample.int(n, 2)` (twice if the two rows are equal) | outer stream, before `rbeta` |
| `rbeta(nC, 10, 10)` | Cheng's BB: two uniforms per trial, rejection | the first draws of the outer stream when `z` is given |
| the EM, `fit_dirichlet` | none, unless the first fit gives NA (`runif`) | M33 records `.Random.seed` after the call |
| SCTransform onwards | as C2 | `seed.use = 12345` resets the stream |

**Threads.** R's call is serial. In the port, the E-step's columns are independent and each column's contributions go to its own `native_total`, but `new_phi[i,k]` accumulates across the cells of a cluster in column order: a split across threads must keep that order (per-thread partial sums would change the bits). M35 splits it by clusters: each cell belongs to one cluster, so a thread owning whole clusters owns their columns of `new_phi` and their cells' `native_total`, and every sum keeps R's order; the log-likelihood (one running sum) stays serial and `calculateNativeMatrix` splits by cells. `--threads` never changes an output.

### F3. Rust design

**Crate:** `crates/decontx` (library), and the command `scrust decontx`.

**Reused:**
- `scio`: the 10x reader and writer, `Counts`, the manifest;
- `rcompat`: the RNG, `R_unif_index`, long-double `sum`, `rowSums` and `colMeans`, `digamma`, `trigamma`, glibc's `log` and `exp`;
- `scdblfinder::processing`: scuttle's `librarySizeFactors` and `normalizeCounts` (M20), for `logNormCounts`;
- `pca`: irlba (Part B), for decontX's UMAP, which reaches it through uwot's `prcomp_irlba` (implicit centring);
- `neighbors`: Annoy 1.17.3 (C3a), here in uwot's use (Euclidean, `float`, 50 trees, `search_k = 1500`);
- `cluster`: the chain's entry point (C3h), for the decontaminated cells' clustering (`--cluster`) and for clustering the input on the fly (source b below), with `percent.mt` (C3j).

**New:**
- in `rcompat`: `rbeta` (Cheng's BB and BC, with nmath's static state), MCMCprecision's `fit_dirichlet`, `dirichlet_fp` and `inv_digamma`; Rcpp sugar's `colSums` order;
- in `decontx`: the background profile, the label renumbering, `decontXInitialize`, `decontXEM`, `decontXLogLik`, `calculateNativeMatrix`, the convergence loop, the workflow's rounding and dropped cells;
- for decontX's UMAP and its own clustering (M37, M38): scater's top-gene selection (`rowVars`), FNN's exact kd-tree search (ANN), uwot's `smooth_knn`, fuzzy union and pruning, the spectral initialisation (Spectra's symmetric Lanczos, `eigs_sym`), `nls` for `a` and `b`, the `float` SGD with uwot's PCG32 seeding; dbscan 1.2.7 (ANN's fixed-radius search, the expansion order); `kmeans` (Hartigan–Wong, `kmns.f`), which M38 found unreachable: decontX's call stops in R first.

**Where the clusters come from** (A7b; decision F-1 below):
- (a) `--clusters <file>`: labels from `scrust cluster` (`seurat_clusters.tsv`), `scrust emptydrops --cluster` (`cells_clusters/`) or any other source, matched to the cells by barcode;
- (b) clustering on the fly: the input cells through C3h's entry point with the workflow's preset, which is what `tenx2seuratrds.R` and `emptydrops.R` computed for the base objects (K12: identical on all their production objects, M17 and M32);
- (c) decontX's own clustering (UMAP, then DBSCAN, then `kmeans`), with the workflow's fallback to it when (a) or (b) gives fewer than two clusters.

**Command:**
```
scrust decontx --counts <10x filtered dir> --raw <10x raw dir> --out <dir>
               [--clusters <file> | --own-clusters] [--umap]
               [--max-iter 500] [--delta 10,10] [--no-estimate-delta] [--convergence 0.001] [--iter-loglik 10]
               [--var-genes 5000] [--dbscan-eps 1] [--seed 12345] [--threads N]
               [--cluster] [--cluster-preset workflow] [--cluster-params <file.toml>] [--cluster-export]
               [--sample <id>] [--mt-genes <file>]
```
- `--raw` is optional: without it decontX estimates `eta` from the other clusters (`estimate_eta = TRUE`), decontX's own default; the workflow always passes it. The EM path without a background is ported and checked on tier T (M35), but the panel uses the workflow's.
- `--cluster` hands the decontaminated, rounded cells from memory to the chain, into `decontaminated_clusters/`, which is what `scrust cluster --counts <out>/decontaminated` writes: the saved object's clustering.
- Batches (`batch`, `bgBatch`) are out of Step 5 (F6, "Can follow"): the workflow runs one sample at a time.

**Library entry point** (A3): `decontx::run(counts: Cow<scio::Counts>, background: Option<&scio::Counts>, labels: Labels, &Params, threads, observer) -> Decontaminated`, where `Labels` is given, or computed on the fly by the caller through C3h, or decontX's own. `Decontaminated` holds every output the files hold; no file I/O; the observer sees each stage.

**Outputs** (every output of the original, and the counts; decision F-2 below):
- `contamination.tsv`: one row per input cell, in input order: `barcode`, `contamination`, `decontX_clusters` (the renumbered labels decontX used), `theta`, and `dropped` (whether the workflow's rounding left the cell with no counts);
- `phi.tsv.gz` and `eta.tsv.gz`: G × K, with each gene's ID and symbol (`eta`'s K columns are equal with a background, and are written as decontX returns them);
- `summary.json`: `delta`, `iteration`, the log-likelihoods, whether it converged, the background's barcodes and total, the cluster source, K, the number of dropped cells, the parameters, versions, seed, the digest of `.Random.seed` after `rbeta`, timings, peak RSS and the manifest;
- `decontaminated_unrounded/`: decontX's `decontXcounts` as decontX returns them, unrounded, every input cell, the input's feature lines (A3's 10x layout, with the MTX header's `real` field in place of `integer`; values `%.17g`), role `decontaminated_unrounded`. These counts are decontaminated too: `decontaminated/` is the same matrix rounded;
- `decontaminated/` (A3, the bold matrix): the workflow's `drop0(round(decontXcounts))` without the cells left with no counts; integers on the raw count scale. This is what the saved object's RNA counts hold, and what the doublet callers read on this arm;
- with `--umap` (or when decontX's own clustering runs): `umap.tsv`, `DecontX_UMAP_1` and `DecontX_UMAP_2` per cell;
- with clusters computed on the fly (b): `clusters/`, as `scrust doubletfinder` writes the labels it computed (C3h);
- with `--cluster`: `decontaminated_clusters/` (C3f, C3h). The workflow's level files are its levels.

**`scrust validate decontx`:** compares the stage dumps and outputs with R's (F5). Only the UMAP's PCA (irlba, BLAS) and the chain after decontX are kernel-gated (A5b).

**Decisions** (all four decided by the user on 2026-12-13):
- **F-1, the default source of clusters when `--clusters` is not given: (b), the user's decision of 2026-12-13** (the user's words: "Accept both"). (b) clustering on the fly: it is what the workflow does (the base object's clusters), it avoids decontX's under-clustering (A7b), and it matches `scrust doubletfinder`. (c) decontX's own stays available as `--own-clusters`, and is the fallback when a source gives fewer than two clusters. The alternative, not chosen, was (c) as the default, as `decontX(z = NULL)` behaves.
- **F-2, the unrounded counts: write both, the user's decision of 2026-12-13** (the user's words: "rename the two count directories"). Both `decontaminated_unrounded/` (decontX's own output, unrounded) and `decontaminated/` (the workflow's rounded counts) are written; the first was named `decontx_counts/` in the draft, renamed so that both names say the counts are decontaminated. The reasons: the first is decontX's output, which the port must keep (A3); the second is the workflow's and the one integer-count tools can read. Neither is normalised data (A3: both stay on the raw count scale), so both are 10x count data with their own roles. The unrounded counts also let the direct runs check the EM before rounding, which can hide a small difference. Some readers assume integer MTX; `scio`'s reader takes `real`, and the guide says what the directory holds. The alternative, not chosen, wrote only `decontaminated/` and the unrounded values in the export. **M35, the manifest (decided by the user on 2026-12-15, the user's words: "Keep (a)"):** naming rule 1 of `docs/output_manifest.md` admits the unrounded counts' three roles (`decontaminated_unrounded`, `_cells`, `_features`, scale `raw_counts`) for 10x file names, so `Read10X` reads the directory while the loaders, which look for `raw_counts`, never take it. The alternative, not chosen, kept the rule and gave the unrounded files names 10x readers do not look for.
- **F-3, decontX's UMAP when clusters are given.** decontX always computes it, but nothing uses it when `z` is given, and in R it is likely a large part of decontX's own time and memory (a dense cells × 5,000 matrix, irlba, the neighbours, 200–500 epochs). M33 measured it on tier P: 29–76% of decontX's time, and most of its peak memory (10.2 of 11.1 GiB on sscovelli). **Decided 2026-12-13** (the user's words: "Accept both"): the port computes it only with `--umap` (and always for `--own-clusters`), so the default run keeps every output that reaches the counts and the contamination, and the UMAP stays available. The alternative, not chosen, computed it on every run, as R does. The benchmark says that R's time includes this UMAP and the port's default run does not.
- **F-4, the scope of Step 5.** decontX's UMAP and own clustering (M37, M38) are the hardest part and the workflow never reaches them (its base objects have at least 10 clusters). **Decided 2026-12-13: they stay in Step 5** (the user's words: "proceed with (a) for F-4"). They come after the core (M33–M36) and may follow M39's panel and benchmark if they take long, but Step 5 is complete only when they are met: decontX's UMAP (`reducedDim` `decontX_UMAP`) and its own clusters are outputs of the original (A3). The alternative, not chosen, moved them to "Can follow", with `--umap` and `--own-clusters` absent and an input with fewer than two clusters refused.

### F4. Validation data

**Inputs:** the filtered matrices (Cell Ranger's `filtered_feature_bc_matrix/` on the tenx arm, the rerun's `<sample>_emptydrops_filtered_matrix/` on the emptyDrops arm), the raw matrices and the base objects' labels. The labels of the 60 base objects are those the clustering panel (M17) and M32 exported; M33 checks that the rerun's base objects are those. `validation/decontx_panel.tsv` lists the 60 runs with the matrices' dimensions, the cells, K, the dropped cells, the jobs' nodes, CPU types, time and peak RSS (sacct), as M7's, M18's and M27's tables do.

**Reference scripts** (A4):
- `export_decontx.R`, from each saved object: its cells, their RNA counts and the clustering (as `m24_export.sbatch` exports it), and the metadata. M7 exported the November objects' counts; the rerun's are exported anew.
- `reference_decontx.R`: the direct run of the script's calls. It writes every output of `decontX` as plain files (`decontXcounts` unrounded, `contamination`, `z`, `phi`, `eta`, `delta`, `theta`, the log-likelihoods, `iteration`, `UMAP`), the rounded counts and the dropped cells, then the chain's files as `reference_clustering.R` writes them. Each run must reproduce the saved counts and clustering (A4's cross-check).
- `instrumented_decontx.R`, the same run, dumping every stage: the background profile, the renumbered labels, `theta` after `rbeta` and `.Random.seed` after it, each iteration's `theta`, `phi`, `native_total`, the `fit_dirichlet` matrix and its internals (`const`, `logx.mean`, the start, each fixed-point step), `delta`, the convergence measure; and the UMAP's stages (the top genes and their variances, the PCA scores, the neighbours and distances, the fuzzy graph, the initial coordinates, `a` and `b`, the PCG seeds, the coordinates after the SGD); and, for `z = NULL` runs, DBSCAN's labels at each `eps`.
- Runs with `z = NULL` (decontX's own clustering) on T and two P samples, for M38: the workflow never makes them, so they are references of the original tool alone.

**Tier T:** the workflow's test data: the test filtered matrix (300 cells) and emptyDrops' 267 cells from the test raw matrix (2,000 features, 20,000 barcodes), with the test base objects' labels; the two test references.

**Tier P:**

| Role | Run | Why |
|---|---|---|
| small | `tenx_SRR18256555` | B4's small sample; fewer than 4,096 cells: the UMAP's FNN path |
| medium | `emptydrops_10xmousebrain` | B4's medium sample; 12,289 cells: Annoy, 200 epochs |
| most cells, most dropped | `emptydrops_sscovelli` | 79,409 cells; 722 cells dropped after rounding; the memory benchmark |
| most entries | `tenx_amellifera` | the largest raw matrix (3.3 M barcodes, 142 M entries): the background's cost |
| most features | `tenx_ghirsutum2` | 99,452 features: `phi`, `eta`, the background profile |
| many dropped, tenx | `tenx_opatagonica` | 306 cells dropped |

M33 confirmed the roles: the six cover the FNN path (`tenx_SRR18256555`, 3,108 cells, 500 epochs) and Annoy (the others; `tenx_ghirsutum2`, 6,777 cells, 500 epochs), 15 to 37 clusters, 99 to 187 iterations (the tightest convergence margin, 1.3e-6, on `tenx_SRR18256555`) and 1 to 722 dropped cells.

**Full panel:** the 60 outputs of the rerun: the rounded counts against the saved objects' RNA counts (barcodes, features, every entry); with `--cluster`, the saved objects' labels, levels, silhouette widths and purities, as K12's checks (C5). R is not re-run for the panel: the saved objects never held decontX's own outputs, which the direct runs on T and P check.

**The floor.** The EM and the counts use no BLAS: M33 checks this by running T and P under both profiles' kernels and comparing decontX's files. M33 found them identical under both kernels on all 12 runs. decontX's UMAP goes through irlba (BLAS), so R's own UMAP may differ between kernels: M33 found it identical on 9 of 12 runs and a different layout on `tenx_amellifera`, `tenx_ghirsutum2` and `emptydrops_sscovelli` (differences as large as the coordinates). There is no R-vs-R distance to grade the port within on those: M37 settles X4's criterion across kernels with the user. The chain after decontX is Part C's.

### F5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| X0 primitives | `rbeta` (BB and BC) and `fit_dirichlet` against R's vectors | exact |
| X1 inputs | the background profile `eta`, the renumbered labels, `theta` after `rbeta` and `.Random.seed` after it | exact |
| X2 EM | per iteration: `phi`, `native_total`, the contamination, `delta`, `theta`; the iterations; the log-likelihoods | exact (teacher-forced on R's iterates, and end to end) |
| X3 counts | `decontXcounts` (every stored entry), the rounded counts, the dropped cells | exact |
| Outputs | `contamination.tsv`, `phi.tsv.gz`, `eta.tsv.gz`, `summary.json`'s values, `decontaminated_unrounded/`, `decontaminated/` against the direct runs' files | identical on any kernel |
| Saved outputs (T, P and the panel) | `decontaminated/` against the saved objects' RNA counts (the row names after `CreateSeuratObject`'s replacement of `_` by `-`, M33) | identical |
| Clustering | `--cluster` against the saved objects (K12's checks) and against the two commands; source (b) against the base objects' labels | as K12 |
| X4 UMAP (M37) | each stage against the instrumented runs; the coordinates | exact under the reference kernel; across kernels, settled in M37 with the user (M33: R's own layouts differ between kernels on 3 of 8 runs) |
| X5 own clustering (M38) | DBSCAN's labels at each `eps`; the EM on them; where decontX reaches `kmeans`, R's stop | exact where X4 is exact (DBSCAN on R's UMAP: exact on any kernel) |
| In memory | the library's output written, against the command's files | byte-identical |
| Threads | outputs at 1 and many `--threads` | byte-identical |
| Performance | peak RSS and time against the direct R run and the workflow's job | lower memory and time |

### F6. Milestones

| ID | Content | Done when |
|---|---|---|
| M33 | Sources (fetched while planning), the panel table, and reference data:<br>- **probes:** that the installed functions are the tarballs' (as D's P1); which `rowVars` scater dispatches on a `dgCMatrix`; whether `decontXcounts` keeps the input's stored pattern; `round`'s ties; that the base objects' barcodes are the filtered matrices'; that nothing draws from the outer stream before `rbeta` (with `z`), and `.Random.seed` after the call;<br>- `export_decontx.R` for T, P and the 60;<br>- direct runs on T and P in both profiles (with `z`, and on T and two P samples with `z = NULL`), and instrumented runs in one (**new R runs: approved by the user on 2026-12-13**, the user's words: "Approve M33 runs");<br>- R's memory and time, per phase | every direct run reproduces its saved counts and clustering; decontX's EM files are the same under both kernels, and the UMAP's difference between kernels is recorded; fixtures in the manifest |
| M34 | `rcompat` additions (X0) and their vectors | X0 exact |
| M35 | The EM: the background, the labels, the start, `decontXEM`, `fit_dirichlet`, the log-likelihood, `calculateNativeMatrix`, the rounding; `scrust decontx` with `--clusters` (and without `--raw`), the outputs, the library entry point (A3), `scrust validate decontx` | X1–X3 exact on T and P; every file identical to the direct runs'; `decontaminated/` identical to the saved counts; the in-memory test in `cargo test` (tier T from committed fixtures); independent of `--threads` |
| M36 | `--cluster` (and `--cluster-export`) through C3h, with `percent.mt` and `--mt-genes`; clusters on the fly (source b) | the clustering's checks on T and P in both profiles; source (b)'s labels are the base objects'; the peak the largest of the steps' |
| M37 | decontX's UMAP (`--umap`): `logNormCounts`, the top genes, irlba, FNN and Annoy, `smooth_knn`, the spectral initialisation (Spectra), `a` and `b`, the SGD | X4 on T and P |
| M38 | decontX's own clustering (`--own-clusters`, and the fallback below two clusters): DBSCAN; `kmeans` stops in R, and the port stops there too | X5 on T and the `z = NULL` runs |
| M39 | Full panel and documentation: the 60 runs with `--cluster` (sbatch arrays, production profile, on the CPU type of each job); the benchmark (A7 step 6) and the guide (A7 step 7: `docs/guide/decontx.md`, the chaining page and the schematics; `check_docs.py` on fresh runs) | all 60 identical (counts; the clustering as K12); the rows and findings in `docs/benchmarks.md`; every file, column, option and example the guide names checked |

**Status (2026-12-13): M33 met** ([docs/validation/decontx.md](validation/decontx.md), M33): P1 holds (715 of 718 functions; withr's three differ only by its own post-definition edits); the base objects' barcodes are the filtered matrices' on all 62; nothing draws before `rbeta` and the call restores R's stream; `decontXcounts` keeps the input's pattern; the 44 runs on T and P (direct in both profiles with the chain, `z = NULL` on T and two P samples in both, instrumented in one, the UMAP's cost) reproduce the saved counts on 16 of 16 and the saved clustering on 8 of 8 in the production profile; decontX's EM files are identical under both kernels on all 12; R's own UMAP differs between kernels on 3 of 8 runs (X4's criterion is M37's, with the user); the UMAP is 29–76% of decontX's time on tier P; the 60 saved objects and tier T's two are exported with their base labels. New R runs approved by the user on 2026-12-13.

**Status (2026-12-13): M34 met** ([docs/validation/decontx.md](validation/decontx.md), M34): X0 is exact: `rcompat`'s `rbeta` (BB and BC, with nmath's state), MCMCprecision's `fit_dirichlet`, `dirichlet_fp` and `inv_digamma` (with the `runif` restart), Rcpp's sugar sums and base R's long-double `rowSums`, `colSums` and `colMeans` match R's vectors (`x0_vectors.R`) bit for bit, and on M33's twelve instrumented runs `rbeta` gives R's `theta` and stream, and `fit_dirichlet` every recorded step and `delta` on all 1,268 EM iterations. The env's Rcpp is 1.1.2, not the 1.1.1 decontX was compiled against; their sugar differs only for integers.

**Status (2026-12-15): M35 met** ([docs/validation/decontx.md](validation/decontx.md), M35): the crate `decontx` (the background, the labels, the start, `decontXInitialize`, `decontXEM` with `fit_dirichlet`, the log-likelihood, `calculateNativeMatrix`, the rounding), the library entry point, `scrust decontx` with `--clusters` (and without `--raw`) and `scrust validate decontx`. X1–X3 are exact on M33's twelve instrumented runs and M35's eight without a background (2,171 EM iterations, teacher-forced and end to end), and every file is identical to R's (52 comparisons); on tiers T and P the command passes against both profiles' direct runs, `decontaminated/` equals the saved counts (194 million values), the output does not depend on `--threads`, and `cargo test` checks tier T from committed fixtures, the in-memory route included. The E-step is split by clusters (F2). The unrounded counts' roles (F-2) are admitted by the manifest's naming rule. Without a background (no `--raw`), the port is exact against new R runs with `background = NULL` on tiers T and P (approved by the user on 2026-12-15): X1–X3 hold on all twenty instrumented runs (2,171 iterations).

**Status (2026-12-15): M36 met** ([docs/validation/decontx.md](validation/decontx.md), M36): `scrust decontx --cluster` (with `--cluster-export`, the chain's options and `--mt-genes`) and clustering on the fly (source (b), the default). On tiers T and P in both profiles:
- `--cluster` equals the two-command route byte for byte and M33's direct runs;
- it equals the saved objects in the production profile, and within Part C's floor in the portable one;
- clustering on the fly gives the base objects' labels on all 8 runs.

The peak is the larger step's (at most 0.07 GiB above). `--sample` is left out: the saved decontX objects have no `Sample` column.

**Status (2026-12-15): M37 met** ([docs/validation/decontx.md](validation/decontx.md), M37): `scrust decontx --umap`, decontX's UMAP stage by stage:
- DelayedArray's block `rowVars`;
- uwot's PCA through irlba;
- FNN's kd-tree (ANN) or Annoy;
- the fuzzy graph;
- RSpectra's Lanczos with Eigen's summation orders;
- the float SGD.

X4 is exact stage by stage and end to end on all 8 runs with `z` given. With `--umap` the command equals R's direct runs in both profiles, `umap.tsv` included, also where R's own layouts differ between the kernels. Across kernels the UMAP is not graded, since R's own layouts differ there (decided by the user on 2026-12-15, "Accept"; `[decontx.X4]`).


**Status (2026-12-16): M38 met** ([docs/validation/decontx.md](validation/decontx.md), M38): `scrust decontx --own-clusters`, and the fallback when the labels have one cluster: decontX's own clustering, DBSCAN (dbscan 1.2.7 with ANN's fixed-radius search) on its UMAP. X5 is exact: DBSCAN on R's UMAP on all 4 runs with `z = NULL`, and the command's files equal R's `decontX(z = NULL)` in both profiles. decontX's `kmeans` fallback stops in R on sparse counts (it calls base R's `t` on a `dgCMatrix`); the port stops there too (decided by the user on 2026-12-16, "Stop as R does"; `[decontx.X5]`).

**Status (2026-12-16): M39 met; Step 5 complete** ([docs/validation/decontx.md](validation/decontx.md), M39; [docs/benchmarks.md](benchmarks.md)): `scrust decontx --cluster --cluster-export` on all 60 decontX outputs of the workflow's rerun, production profile on Sapphire Rapids: `decontaminated/` identical to the saved objects' RNA counts (1.5 billion values), the in-process route equal to the two commands (2,520 files), the clustering identical to the saved objects with the logged numbers (9.3 million values), clustering on the fly equal to the base objects' labels with the same decontX files, every manifest checks; 1.07 h in all at 8 threads against the jobs' 7.24 h, at a median 15% of their peak memory ([`decontx_m39.tsv`](validation/decontx_m39.tsv); `[decontx.M39_panel]`). The benchmark (`decontx.R` at `eafeafe` against `scrust-88316f3`, six runs, three repeats, 1 and 32 threads; every run checked): decontX alone 1.2–4.8× less CPU time than R at one thread (1.0–2.7× with `--umap`) and 2.6–6.3× less memory; the whole rule in one process 1.4–3.7× less CPU time, 3.4–24× less memory, 4.2–9.5× sooner at 32 threads. Writing the unrounded counts takes 48–71% of `scrust decontx`'s time at one thread, and reading the raw matrix whole sets its peak: follow-ups. The guide's page `docs/guide/decontx.md`, the chaining page (the rule in one process, decontX reading emptyDrops' `cells/`), the index and its schematics, and `validate.md`; `check_docs.py` passes all 1,830 checks on fresh runs in both profiles. No new R reference runs, no Rust changes.

Dependencies:
- M34 needs only M33;
- M35 needs M34;
- M36 needs M35;
- M37 needs M35 (and M33's floor);
- M38 needs M37;
- M39 needs M36 (and M37–M38 for their rows in the guide; F-4 keeps them in Step 5, so the guide is finished once they are met).

As in Steps 1–4, the parts that use no BLAS are checked on R's own inputs first. In Step 5 that is the whole decontamination; only decontX's UMAP touches BLAS.

**What belongs in Step 5, and what can follow:**
- **In Step 5:** M33–M39 (F-4). Step 5 is complete when M35–M39 are met; M37–M38 may be met after M39.
- **Can follow:**
  - batches (`batch`, `bgBatch`);
  - the `SingleCellExperiment` method's own outputs (the same values in other slots: the loaders can build them);
  - decontPro (CITE-seq ADT), which the workflow does not use.

### F7. Risks and mitigations

- **The E-step's accumulation order.** `new_phi[i,k]` sums over the cells of a cluster in column order; any other order changes the bits, and the EM feeds them back for up to 500 iterations.
  - Mitigation: the split by clusters, which keeps every sum's order (M35); X2 teacher-forced per iteration and end to end.
- **`fit_dirichlet`'s long-double steps** (`rowSums`, `colMeans`) and Minka's fixed point, which stops at `abstol = 0.1`: an iteration more or fewer changes `delta`.
  - Mitigation: `rcompat`'s long-double sums; X0 against R's vectors over the matrices of M33's instrumented runs.
- **The convergence test** (`max |Δtheta| < 0.001`) decides the number of iterations: a last-bit difference near the threshold changes every output.
  - Mitigation: X2 exact per iteration first; M33 records each run's margin at the last iteration.
- **`rbeta`'s static state** in nmath (the cached `beta`, `gamma` for the last shape parameters): the values are the same either way, but the port keeps the code's structure.
- **Memory:** R reads the whole raw matrix (up to 3.3 M barcodes and 142 M entries) into a `dgCMatrix`, subsets it, and builds a dense cells × 5,000 matrix for the UMAP; the workflow's jobs peaked at up to 60 GiB.
  - Mitigation: the port needs only the background's row totals, which it accumulates while reading the raw matrix (since M40; M35–M39 read the raw matrix whole, which set the peak on amellifera), and builds no dense matrix unless the UMAP is asked for; sscovelli and amellifera are the memory benchmarks.
- **The UMAP** chains irlba (BLAS), `float` Annoy, Spectra's Lanczos and a `float` SGD over hundreds of epochs: a last-bit difference early can change neighbours, the initialisation and the coordinates, and DBSCAN's labels can jump.
  - Mitigation: exact under the reference kernel stage by stage, teacher-forced on R's dumps; across kernels, M33 found R's own layouts to differ on 3 of 8 runs, so the criterion is M37's to settle with the user; F-3 keeps it off the default path, and F-4 orders it after the core.
- **Eigen and Annoy's SIMD** (Spectra's dot products, Annoy's AVX distance when compiled with it) decide summation orders.
  - Mitigation: M33 read the compile flags (`-O2 -march=nocona -mtune=haswell -ftree-vectorize`): the shared libraries of decontX, uwot (with Annoy), RSpectra, FNN, dbscan and irlba hold no AVX, AVX-512 or FMA instruction, so their sums are scalar or SSE; Part C's Annoy port already reproduces RcppAnnoy 0.0.23's index and search as Seurat uses them.

---

## Part G: Step 6, SoupX

SoupX 1.6.2 as the workflow's `soupx.R` calls it, on the 60 outputs of the rules `soupx` (Cell Ranger's filtered matrix) and `soupx_emptydrops` (emptyDrops' called cells). Status: **planned (2026-12-17); G-1 to G-3 decided by the user on 2026-12-17, and M41's new R runs approved**. Sources: `third_party/fetch_sources.sh` fetches SoupX 1.6.2 (pure R, no compiled code; `License: GPL-2`). Every other package on the path is already fetched.

### G1. Reference behaviour

The script's call (the pipeline at `eafeafe`):

```r
filtered_matrix <- Seurat::Read10X(filtered)
raw_matrix <- Seurat::Read10X(raw)
seurat_base <- readRDS(seurat_base)
soup_channel <- SoupX::SoupChannel(tod = raw_matrix, toc = filtered_matrix, is10X = TRUE)
soup_channel$tod <- raw                                    # a path; estimateSoup has already dropped tod
soup_clusters <- as.factor(Idents(seurat_base))
soup_umap <- Seurat::Embeddings(seurat_base, "umap")
soup_channel <- SoupX::setClusters(soup_channel, clusters = soup_clusters)
soup_channel <- setDR(soup_channel, DR = soup_umap)
set.seed(WORKFLOW_SEED)                                    # 12345
soup_channel <- tryCatch(autoEstCont(soup_channel),
                         error = function(e) autoEstCont(soup_channel, forceAccept = TRUE))
corrected_counts <- adjustCounts(soup_channel, roundToInt = TRUE)
seurat_soupx <- CreateSeuratObject(counts = corrected_counts)
```

then `percent.mt`, the chain (C1, with RunUMAP) and `saveRDS`, as in the other building scripts. The steps:

0. **The inputs.** `Read10X` reads both directories (rows named by the features' column 2 through `make.unique`). `SoupChannel` requires the same rows in the same order. The base object (C1: `tenx2seuratrds.R` or `emptydrops.R`) gives only its `Idents` and its UMAP. These are the same 60 base objects decontX uses: M33 found their barcodes to be the filtered matrices', in order, and exported their labels (`data/decontx/<run>/export/base/`).
1. **The soup profile** (`estimateSoup`, `soupRange = c(0, 100)`): the raw barcodes with 0 < total < 100. For each gene, `counts` is `rowSums` over them, and `est` is `counts/sum(tod[, w])` (Matrix's `rowSums`, a double per row in stored order; `sum` in long double). Then `tod` is dropped. Every cell also gets `nUMIs = colSums(toc)`.
2. **The labels** (`setClusters`): `as.character` of the base `Idents`, matched by barcode.
3. **`setDR`** adds the base UMAP's two columns to `metaData`. Nothing reads them but `autoEstCont`'s plot.
4. **`autoEstCont`**, with its defaults (`tfidfMin = 1`, `soupQuantile = 0.9`, `maxMarkers = 100`, `contaminationRange = c(0.01, 0.8)`, `rhoMaxFDR = 0.2`, `priorRho = 0.05`, `priorRhoStdDev = 0.1`, `doPlot = TRUE`):
   - **cluster sums:** the cells' counts summed by cluster (`split` by label, `rowSums`), the clusters in `split`'s level order;
   - **`quickMarkers(toc, clusters, N = Inf)`:**
     - the entries above 0.9 counted per gene and cluster (`factor(rownames(toc))` and `table`, so the genes in the factor's sorted level order);
     - tf, idf (`log`), the tf-idf;
     - `phyper` p-values with BH by cluster;
     - the second-best cluster;
     - every gene of each cluster in decreasing tf-idf (`N = Inf` keeps all);
   - **the markers:**
     - sorted by gene, then decreasing tf-idf;
     - each gene's best kept;
     - sorted by decreasing tf-idf;
     - cut at `tfidf > 1`;
     - kept only if the gene's soup `est` is above the 0.9 `quantile` (type 7);
     - the first 100 taken;
     - none stops with an error, fewer than 10 warns;
   - **`estimateNonExpressingCells`:**
     - per marker and cell, `ppois(cnts − 1, est·nUMIs·0.8, lower.tail = FALSE)`, BH by gene across the cells;
     - each cluster's minimum against `FDR = 0.2`, so a marker is usable in a cluster where no cell clearly expresses it;
   - **the estimates:**
     - per marker and cluster, observed and expected counts;
     - `ppois` and BH (recorded only);
     - `rhoIdx` (`order(order())`, recorded only);
     - `qgamma` intervals (recorded only);
     - `useEst` is the non-expression flag; fewer than 10 warns;
   - **the posterior:**
     - a gamma prior from `priorRho` and its standard deviation (`k`, `theta`);
     - at each of `seq(0, 1, .001)`, the `mean` (long double, two passes) of `dgamma(rho, k + obsCnt, scale = theta/(1 + theta·expCnt))` over the used estimates;
     - `rhoEst` is the `which.max` within `[0.01, 0.8]`, `rhoFWHM` the range at half the maximum;
     - `doPlot` draws the curve on the null device (`Rplots.pdf` in the working directory), not an output;
   - **`setContaminationFraction`:**
     - above 1 stops;
     - above 0.5 stops, unless `forceAccept`, which the script's `tryCatch` sets on any error (the script's comment says 0.8; SoupX's code says 0.5);
     - above 0.3 warns;
     - otherwise `rho` is set for every cell;
     - the 60 rerun logs: `rho` from 0.01 (21 runs, the range's lower edge) to 0.50 (2 runs, exactly at the limit, which does not stop); two warnings above 0.3; no run took the fallback; `tenx_amellifera` used 2 markers and 1 estimate (both warnings).
5. **`adjustCounts(method = "subtraction", roundToInt = TRUE)`**, through the clusters:
   - the cluster sums (`Matrix(sparse = TRUE)`);
   - each cluster's `nUMIs` (`sum`) and `rho` (weighted by `nUMIs`);
   - per cluster, `alloc(nUMIs·rho, counts, est)`:
     - the expected soup spread over the genes in proportion to `est`, capped at the counts;
     - the excess redistributed in the order of `counts/est`, with `cumsum` (long double), `sum`, `order` and `ifelse`;
   - only positive entries kept (`sparseMatrix(giveCsparse = FALSE)`, a `TsparseMatrix`; the log's deprecation warning);
   - each cluster's soup counts (`tmp$toc − out`) **expanded to its cells** (`expandClusters`):
     - per gene with some but not all counts soup, `alloc` over the cells' entries with weights `nUMIs·rho`;
     - a gene with no soup gets zero;
     - a gene whose counts are all soup gets them all;
   - the clusters' blocks `cbind`ed, reordered to the cells' order, and subtracted from `toc`;
   - **the rounding:** `floor(x) + rbinom(length(x), 1, x − floor(x))` over the stored entries in column order. nmath's `rbinom` returns without drawing when `p = 0`, so only the fractional entries draw from R's stream, in that order.
6. **What the workflow does after the call:**
   - `CreateSeuratObject` (which replaces `_` by `-` in the row names);
   - `percent.mt` on the RNA counts (C3j);
   - the chain: SCTransform, the PCA guard (`context = "soupx"`), RunPCA, RunUMAP, FindNeighbors, FindClusters, the silhouette and purity;
   - saved as `seurat_soupx_<arm>_<sample>.rds`, with the `temp` level files;
   - **never saved:** the soup profile, the markers, the estimates, the posterior, `rho`, `rhoFWHM` and the unrounded counts. The log has the marker and estimate counts and `rho` to two digits.

### G2. Map of random-number use

| Point | R's stream | Notes |
|---|---|---|
| `set_workflow_seed()` in the script's preamble | reset | `Read10X`, `readRDS`, `SoupChannel` and the setters draw nothing (M41 probe) |
| `set.seed(12345)` before `autoEstCont` | reset | |
| `autoEstCont`, `quickMarkers`, `estimateNonExpressingCells` | none (M41 probe) | |
| `adjustCounts`'s subtraction, `alloc`, `expandClusters` | none | (`method = "multinomial"`, not the workflow's, calls `sample`) |
| the rounding | one `rbinom(1, p)` per fractional entry, in column order | inversion (`n·p < 30`): one or more `unif_rand` per draw |
| the chain | `SCTransform(seed.use)`, RunPCA, RunUMAP, FindClusters reset their own seeds | as C2 |

### G3. Rust design

**The licence (decision G-1 below).** SoupX is GPL-2-only. Its terms are incompatible with the GPL-3 under which scRust is distributed (A6), and with the AGPL-3 of `rcompat`'s dqrng port. Since a port of its code is a derivative of it, the port cannot go into the `scrust` binary as it stands. **This is not legal advice:** Harvard's Office of the General Counsel or OTD would confirm any of the routes below. The routes:
- **(a) A separate binary, `scrust-soupx`, under GPL-2-only.** It has its own crate (`crates/soupx`, GPL-2.0-only), in this repository. It may link only code whose licence is compatible with the GPL-2:
  - `scio` would have to be offered under "GPL-2.0-or-later" as well (scRust's own code: the copyright holder's decision; M42 audits it for ported code);
  - a GPL-2-compatible subset of `rcompat`, the nmath ports (R is GPL-2-or-later), split into its own crate without dqrng (AGPL-3) or MCMCprecision (GPL-3);
  - **not** the clustering crates: sctransform, glmGamPoi, irlba, bluster and BiocNeighbors are GPL-3. `--cluster` would then run `scrust cluster` as a separate program on the written files. That is two programs communicating through files, an aggregate, not in-memory hand-off (A3's rule bends here).
- **(b) Ask SoupX's author** (Matthew Young) for permission to use SoupX's code under GPL-2-or-later or GPL-3. If granted, the port joins `scrust` like the other tools, with in-process clustering. The answer may take time; (a) can proceed meanwhile and fold into `scrust` later.
- **(c) An implementation from the paper** (Young & Behjati 2020) without the code. This cannot be exact: the outputs depend on choices only the code records (`alloc`'s redistribution, the tf-idf and quantile cuts, the grid, the rounding). And a clean room needs someone who has not read the code, which this planning has.

**New:**
- in `nmath` (the GPL-2.0-or-later crate M42 split out of `rcompat`, route (a)): nmath's `dgamma` (`dpois_raw` with R 4.5's `ebd0`, `stirlerr`), `pgamma` and `ppois`, `qgamma` (`qchisq_appr`, the Newton steps), `phyper` (`pdhyper`, `dbinom_raw`), `rbinom` (inversion and BTPE with nmath's static state); R's `which.max`; and, in `rcollate`, the character sort of `factor` and `order`: R's `Scollate`, which in the workflow's R (built with ICU, `LC_COLLATE` en_US.UTF-8) compares through ICU 78.3's root collator (M42 found it; the draft assumed glibc's `strcoll`), with position breaking ties;
- in `soupx`: the soup profile, `quickMarkers`, the marker filter, `estimateNonExpressingCells`, the posterior and `setContaminationFraction` (with `forceAccept` and the script's fallback), `adjustCounts`' subtraction through the clusters (`alloc`, `expandClusters`) and at cell level (`clusters = FALSE`), the rounding.

**Reading the raw matrix:** only the barcodes with 0 < total < 100 enter the soup. Since M40, `scio` streams a sorted matrix, so each barcode's entries are kept until its total is known, then added in Matrix's order. The raw matrix is never held whole. R holds it whole, so this is the memory benchmark: the workflow's SoupX jobs peaked at up to 61 GiB.

**Where the clusters come from** (as F-1):
- (a) `--clusters <file>`, matched by barcode;
- (b) clustering on the fly: the input cells through C3h with the workflow's preset, which is what the base objects hold (K12; M17, M32). Under licence route (a) that runs `scrust cluster` as a separate program.

SoupX has no clustering of its own (`autoEstCont` requires clusters; `adjustCounts` without them works cell by cell).

**Command:**
```
scrust-soupx --counts <10x filtered dir> --raw <10x raw dir> --out <dir>
             [--clusters <file>] [--soup-range 0,100] [--rho <x> | auto-estimation options:
              --tfidf-min 1 --soup-quantile 0.9 --max-markers 100 --contamination-range 0.01,0.8
              --rho-max-fdr 0.2 --prior-rho 0.05 --prior-rho-sd 0.1 --force-accept]
             [--no-round] [--seed 12345] [--threads N]
             [--cluster] [--cluster-preset workflow] [--cluster-params <file.toml>] [--cluster-export]
             [--mt-genes <file>]
```
(`scrust soupx` under licence route (b).) The script's fallback, `forceAccept` on any error of the first attempt, is the default. `--rho` sets the fraction by hand, as `setContaminationFraction`.

**Library entry point** (A3): `soupx::run(counts, raw: Option<SoupProfile or a stream>, labels, &Params, rng, observer) -> Corrected`. `Corrected` holds every output the files hold. There is no file I/O inside.

**Outputs** (every output of the original, and the counts; decision G-2):
- `soup_profile.tsv`: each gene's ID, symbol, `est` and `counts`;
- `markers.tsv`: `quickMarkers`' table as `autoEstCont` keeps it (`fit$markersUsed`);
- `estimates.tsv`: `fit$dd`, one row per marker and cluster;
- `posterior.tsv`: `rho` on the grid, the posterior and the prior (the plot's data);
- `metadata.tsv`: per cell, `nUMIs`, the cluster and `rho`;
- `summary.json`: `rhoEst`, `rhoFWHM`, the counts of markers and estimates, the warnings and whether `forceAccept` was used, the soup's barcodes and total, the parameters, the versions, the seed, the digest of `.Random.seed` after the rounding, the timings, the peak RSS and the manifest;
- `corrected/` (A3, the bold matrix): the rounded counts, what the saved object's RNA counts hold, and what the doublet callers read on this arm;
- `corrected_unrounded/` (G-2): `adjustCounts`' result before the rounding (the MTX header's `real` field, `%.17g`);
- with clusters computed on the fly: `clusters/`;
- with `--cluster`: `corrected_clusters/` (C3f, C3h).

**`scrust-soupx validate`:** compares the stage dumps and outputs with R's (G5). Nothing before the chain uses BLAS.

**Decisions** (all three decided by the user on 2026-12-17):
- **G-1, the licence route: (a) and (b) together, the user's decision of 2026-12-17** (the user's words: "Separate binary + ask author"). The GPL-2-only `scrust-soupx` is built now (route (a)), and SoupX's author is asked meanwhile for permission to use SoupX's code under GPL-3 (route (b)); if granted, the port folds into `scrust`. Route (a) needs `scio` and the nmath part of `rcompat` offered under GPL-2.0-or-later as well (M42 audits them for ported code and records their licences). The alternatives, not chosen: the separate binary without asking the author; waiting for the author before writing Rust.
- **G-2, the unrounded counts: write both, the user's decision of 2026-12-17** (the user's words: "Write both"). `corrected_unrounded/` (what `adjustCounts` returns without `roundToInt`) and `corrected/` (the workflow's rounded counts). Both stay on the raw count scale (A3). Like decontX's (M35), the unrounded counts get roles in `docs/output_manifest.md` (scale `raw_counts`, file names a 10x reader finds). The alternative, not chosen: only the rounded counts.
- **G-3, the directory names: `corrected/`, the user's decision of 2026-12-17** (after the workflow's `corrected_counts`): `corrected/`, `corrected_unrounded/`, `corrected_clusters/`. The alternative, not chosen: `adjusted/` (after SoupX's `adjustCounts`).

### G4. Validation data

**Inputs:** the filtered and raw matrices, and the base objects' labels: M33's exports, the same 60 base objects. `validation/soupx_panel.tsv` lists the 60 runs:
- the dimensions and the soup barcodes;
- the clusters;
- the markers, estimates and `rho` from the logs;
- the jobs' nodes, CPU types, time and peak RSS (sacct).

**Reference scripts** (A4):
- `export_soupx.R`: each saved object's cells, RNA counts, clustering and metadata (the rerun of 2026-12-03 made new objects);
- `reference_soupx.R`: the direct run of the script's calls. It writes every output of SoupX as plain files (G3's), the unrounded and the rounded counts, then the chain's files. Each run must reproduce the saved counts and clustering;
- `instrumented_soupx.R`: the same run, dumping every stage:
  - the soup barcodes;
  - `quickMarkers`' internal tables (`nObs`, tf, idf, q-values, the second best);
  - the marker order before and after each filter;
  - `estimateNonExpressingCells`' matrices;
  - the posterior;
  - each `alloc` call's inputs and output;
  - the uniforms behind each `rbinom`, and `.Random.seed` after;
- runs with `forceAccept`: the panel never takes the fallback, so a tier-T run with a lowered limit (`contaminationRange`, the prior), or a constructed case, reaches it. Also a run with `clusters = FALSE` (cell-level subtraction), the original's path without clusters.

**Tier T:** the workflow's test data (`soupx_tenx_test`, `soupx_emptydrops_test`), with the test base objects' labels.

**Tier P:**

| Role | Run | Why |
|---|---|---|
| small | `tenx_SRR18256555` | B4's small sample; DoubletFinder's input in Step 1 |
| medium, emptyDrops arm | `emptydrops_10xmousebrain` | B4's medium sample; `rho` at the range's edge (0.01) |
| most cells | `emptydrops_sscovelli` | 79,409 cells; the time benchmark |
| most entries | `tenx_amellifera` | the largest raw matrix (3.3 M barcodes): the memory benchmark; 2 markers, 1 estimate, both warnings |
| most features | `tenx_ghirsutum2` | 99,452 features; `rho` 0.25 |
| the limit | `tenx_ghirsutum1` | `rho` 0.50, at `setContaminationFraction`'s stop |
| fewest markers | `emptydrops_sc109` | 29 markers, 1,122 cells |
| above 0.3 | `emptydrops_chickenamygdala` | `rho` 0.34, the warning |

**Full panel:** the 60 outputs of the rerun:
- the rounded counts against the saved objects' RNA counts (barcodes, features, every entry);
- with `--cluster`, the saved objects' labels, levels, silhouette widths and purities (K12).

R is not re-run for the panel.

**The floor:** SoupX uses no BLAS. M41 runs T and P under both profiles' kernels to confirm that its files are identical. The chain after it is Part C's.

### G5. Acceptance criteria (in `tolerances.toml`)

| Stage | Check | Criterion |
|---|---|---|
| S0 primitives | `dgamma`, `pgamma`, `ppois`, `qgamma`, `phyper`, `rbinom` (with its stream), collation, against R's vectors | exact |
| S1 soup and markers | the soup profile; `quickMarkers`' tables; the markers after each filter | exact |
| S2 estimate | `estimateNonExpressingCells`; `fit$dd`; the posterior; `rhoEst`, `rhoFWHM`; the stops, warnings and fallback | exact |
| S3 counts | each `alloc`; the unrounded counts; the rounded counts and `.Random.seed` after | exact |
| Outputs | every file against the direct runs' | identical on any kernel |
| Saved outputs (T, P and the panel) | `corrected/` against the saved objects' RNA counts | identical |
| Clustering | `--cluster` against the saved objects (K12) and the two commands; on the fly against the base labels | as K12 |
| In memory | the library's output written, against the command's files | byte-identical |
| Threads | outputs at 1 and many `--threads` | byte-identical |
| Performance | peak RSS and time against the direct R run and the workflow's job | lower memory and time |

### G6. Milestones

| ID | Content | Done when |
|---|---|---|
| M41 | Sources (fetched while planning), the panel table, and reference data:<br>- **probes:** that the installed functions are the tarball's (as D's P1); that nothing draws before the rounding, and `rbinom` only for fractional entries; the stored pattern (explicit zeros) of `adjustCounts`' result and of the saved counts; which locale's collation production ran with, and whether C and en_US collation change any output on T and P; that `soup_channel$tod <- raw` changes nothing;<br>- `export_soupx.R` for T, P and the 60;<br>- direct runs on T and P in both profiles, instrumented runs in one, and the `forceAccept` and `clusters = FALSE` runs on T (**new R runs: approved by the user on 2026-12-17**, the user's words: "Approve M41 runs");<br>- R's memory and time, per phase | every direct run reproduces its saved counts and clustering; SoupX's files the same under both kernels; the probes recorded; fixtures in the manifest |
| M42 | The licence route's groundwork (G-1): the crate split and the licence audit of `scio` and `rcompat`; `rcompat` additions (S0) and their vectors | S0 exact; the crates' licences recorded in `NOTICE` |
| M43 | The soup profile (streamed), `quickMarkers`, the marker filter, `estimateNonExpressingCells`, the posterior, `setContaminationFraction` | S1–S2 exact on T and P |
| M44 | `adjustCounts` (subtraction through the clusters and per cell), the rounding; the command, the outputs, the library entry point (A3), validation | S3 exact; every file identical to the direct runs'; `corrected/` identical to the saved counts on T and P; the in-memory test in `cargo test`; independent of `--threads` |
| M45 | `--cluster` and clustering on the fly (as the licence route allows) | the clustering's checks on T and P in both profiles; on the fly gives the base labels |
| M46 | Full panel (60 runs, production profile), the benchmark (A7 step 6) and the guide (A7 step 7) | all 60 identical; the rows in `docs/benchmarks.md`; the guide checked |

**Status (2026-12-17): M41 met** ([docs/validation/soupx.md](validation/soupx.md), M41): P1 holds (20 of 20 SoupX functions); `rbinom(n, 1, p)` draws nothing for p = 0 or 1, and nothing draws before the rounding on any of the 38 runs; through the clusters `adjustCounts` keeps `toc`'s stored pattern, explicit zeros included (all 60 saved objects hold them), while the cell-level path keeps only positive entries; `soup_channel$tod <- raw` changes nothing. The direct runs on T and P (10 runs × 2 profiles) reproduce the saved counts on 20 of 20 (255 million entries per profile) and the saved clustering on 10 of 10 in the production profile; SoupX's files are identical under both kernels (14 of 14); the instrumented runs (10) equal the direct runs and dump every stage, every `alloc` call among them; tier T's `forceAccept` and `clusters = FALSE` runs give the fallback's and the cell-level references; the 60 saved objects are exported, their base objects M33's. Collation: the jobs ran under en_US.UTF-8; C and en_US order the genes differently on 8 of 10 runs, which changes only `markers.tsv`'s order on `emptydrops_sscovelli` (ties in tf-idf), never the markers used, `rho` or the counts. New R runs approved by the user on 2026-12-17.

**Status (2026-12-17): M42 met** ([docs/validation/soupx.md](validation/soupx.md), M42): the licence route's groundwork and S0. With the copyright holder's consent (2026-12-17, "Consent"), the thirteen `rcompat` modules ported from R's own code, glibc's or written here moved to a new crate, `nmath`, and `nmath`, `scio` and the new `rcollate` are GPL-2.0-or-later (NOTICE); `rcompat` re-exports `nmath`, so no other crate changed. `crates/rcollate/tests/licences.rs` checks that the GPL-2-only binary's crates link only GPL-2-compatible ones. S0 is exact: `dgamma`, `pgamma`, `ppois`, `qgamma`, `pnorm`, `dbinom`, `dhyper`, `phyper`, `which.max` and `rbinom` (with R's stream) against R's vectors, and, on M41's ten instrumented runs, every `ppois`, BH, `qgamma` interval, posterior value, `which.max` and `phyper` q-value SoupX computed (39,351,052 values). Collation: R's `Scollate` goes through ICU, not glibc; `rcollate` links ICU 78.3 (the user's decision, "Link ICU 78.3") and orders all 2,297,584 feature names of the 62 runs as R does. No new R reference runs (the vectors read no `.rds`).

**Status (2026-12-18): M43 met** ([docs/validation/soupx.md](validation/soupx.md), M43): the crate `soupx` (GPL-2.0-only), with the soup profile streamed from the raw matrix, `quickMarkers` and the marker filter, `estimateNonExpressingCells`, the estimates, the posterior, `rho` and `setContaminationFraction` with the workflow's fallback to `forceAccept`. S1–S2 are exact against M41's ten instrumented runs, every stage and output (139,111,362 checks), and tier T's two `forceAccept` runs (16,674); CI checks tier T from committed fixtures. No new R runs.

**Status (2026-12-18): M44 met** ([docs/validation/soupx.md](validation/soupx.md), M44): `adjustCounts` (through the clusters with `alloc` and `expandClusters`, and cell by cell), the rounding, the library entry point (`soupx::run`, A3), the outputs, and the GPL-2.0-only program `scrust-soupx` with `validate`; the roles of the unrounded corrected counts in `docs/output_manifest.md` (G-2). S3 is exact against M41's direct runs in both profiles (every table byte for byte, both count directories entry for entry, R's stream after the rounding; 510,135,886 checks per profile), the instrumented runs' stages (768,971,127) and tier T's `forceAccept` and cell-level runs; the command on T and P validates against the direct runs and the saved counts on all 10, at 8 and 1 threads alike, at 0.30–3.73 GiB (R: 1.6–15.5 GiB to SoupX's end). CI checks tier T from committed fixtures. No new R runs.

**Status (2026-12-18): M45 met** ([docs/validation/soupx.md](validation/soupx.md), M45): `scrust-soupx`'s clustering chain in its two places, clustering on the fly (without `--clusters`; `clusters/`) and `--cluster` (`corrected_clusters/`, with `--cluster-export`, `--cluster-preset`, `--cluster-params`, `--cluster-metadata`, `--mt-genes`). Under licence route (a) both run `scrust cluster` as a separate program (found next to `scrust-soupx`, on `PATH`, or by `--scrust`), so the two programs share only files: on the fly before `scrust-soupx` reads anything, `--cluster` after it has written `corrected/` and freed its data, so the peaks do not add up. Both directories are nested outputs. On T and P in both profiles (10 runs each), `corrected_clusters/` equals the two-command route's and M41's direct R runs' clustering of the same profile; against the saved objects it is identical in the production profile (Part C's floor in the portable one); clustering on the fly gives the base objects' labels on all 20 runs and leaves SoupX's files unchanged. No new R runs.

**Status (2026-12-19): M46 met; Step 6 complete** ([docs/validation/soupx.md](validation/soupx.md), M46; [docs/benchmarks.md](benchmarks.md)): `scrust-soupx --clusters <base labels> --raw <raw> --cluster --cluster-export` on all 60 SoupX outputs of the workflow's rerun, production profile on Sapphire Rapids: `corrected/` identical to the saved objects' RNA counts (1.6 billion values), the one command equal to the two commands (2,580 files), the clustering identical to the saved objects with the logged numbers (9.3 million values), clustering on the fly equal to the base objects' labels with the same SoupX files, rho, markers and estimates as the jobs logged, every manifest checks; 0.71 h in all at 8 threads against the jobs' 5.85 h, at a median 13% of their peak memory ([`soupx_m46.tsv`](validation/soupx_m46.tsv); `[soupx.M46_panel]`). The benchmark (`soupx.R` at `eafeafe` against `scrust-soupx-18403aa` with `scrust-18403aa`, eight runs, three repeats, 1 and 32 threads; every run checked): SoupX alone 1.6–3.9× less CPU time than R at one thread and 3.7–8.3× less memory; the whole rule in one command 1.7–3.1× less CPU time, 5.2–20× less memory, 8.4–11× sooner at 32 threads. Writing the unrounded counts takes most of `scrust-soupx`'s time at one thread (65–83% for all its writing), as for decontX. The guide's page `docs/guide/soupx.md`, the chaining page (the rule in one command, `scrust-soupx` on emptyDrops' `cells/`), the index and its schematics, and `validate.md`; `check_docs.py`, which now reads `scrust-soupx` lines, passes all 2,243 checks on fresh runs in both profiles. No new R reference runs, no Rust changes. Outside the code, route (b) of G-1 remains: SoupX's author's answer.

**What belongs in Step 6, and what can follow:**
- **In Step 6:** M41–M46.
- **Can follow:**
  - `adjustCounts`' other methods: `soupOnly`, and `multinomial` (which calls `sample`);
  - the manual route: `calculateContaminationFraction` with the user's gene sets, and `estimateNonExpressingCells` without clusters;
  - `load10X`'s own reading of Cell Ranger's clusters;
  - the plots.

### G7. Risks and mitigations

- **Collation.** `factor(rownames(toc))` sorts gene names by the locale's collation, and `order(gene, −tfidf)` with a character key does too (method `"shell"`, `Scollate`).
  - Ties in tf-idf between genes then fall in that order, and the cut at 100 markers can depend on it.
  - Mitigation:
    - M41 finds the locale the workflow's jobs ran with, and compares C and en_US collation on T and P;
    - the port uses R's own collation if it matters.
  - M41's finding: en_US.UTF-8; C instead changes only `markers.tsv`'s order on one of 10 runs (`[soupx.collation]`).
  - M42's finding: R built with ICU compares through ICU's collator, not glibc's `strcoll`: in the workflow's env, ICU 78.3's root rules (`icuGetCollate("actual")`). The user decided on 2026-12-17 to link the same ICU 78.3 ("Link ICU 78.3"): `envs/rust-dev.yml` pins the R env's exact build, and `rcollate` gives R's order of all 2,297,584 feature names of the 62 runs (`[soupx.S0_collation]`).
- **The 100-marker cut and `which.max`:** a last-bit difference in a tf-idf, a p-value or the posterior can swap a marker or move `rho` by 0.001. That changes every count.
  - Mitigation: S0 exact against R's vectors first; S1–S2 dumped per stage.
- **Long-double sums** (`sum`, `cumsum`, `mean`, `rowSums`' doubles) in `alloc` and the posterior.
  - Mitigation: `rcompat`'s long-double primitives (M34, M35).
- **The rounding's stream:** `rbinom` draws only for fractional entries, so the stored pattern and the order of the entries decide which uniform each one takes.
  - Mitigation: M41's probe of the pattern; S3 with the uniforms dumped.
- **The licence:** route (a) keeps GPL-3 code out of `scrust-soupx`, which a crate split must guarantee.
  - Mitigation: a CI check that `scrust-soupx`'s dependency tree holds only crates with compatible licence fields (`cargo metadata`).
- **Memory:** R holds the raw matrix (up to 3.3 M barcodes) and dense per-cluster sums. The jobs peaked at up to 61 GiB.
  - Mitigation: the streamed soup profile; sparse cluster sums.

---

## Part H: Step 7, CellBender

CellBender 0.3.2's `remove-background`, as the workflow's rule `cellbender` runs it on the 30 samples of the arm `cellbender_fromraw`. Part H was researched on 2026-12-20 (M47; the user's words: "Plan Step 7"), as Part G was before M41. Status: **planned (2026-12-20); H-1 to H-4 decided by the user on 2026-12-20; H-5 (M48's new runs) approved and H-3 amended by the user on 2026-12-21; M48 met (2026-12-21) and the go/no-go (H-1) decided by the user on 2026-12-21: go, with the speed re-checked in M51; M49 met (2026-12-26); M50 met (2026-12-27); M51 met (2026-12-30)**.

Sources:
- the workflow's pinned image, `us.gcr.io/broad-dsde-methods/cellbender@sha256:093f2caf…`, as Snakemake cached it: `.snakemake/singularity/b4dd971feee1dd46881b72739f4f4937.simg` in the pipeline's checkout;
- CellBender 0.3.2's installed package, copied out of the image to `data/cellbender/m47/cellbender-0.3.2-src.tar` (BSD-3-Clause). It runs Python 3.7.16, torch 1.13.1+cu117 and pyro 1.8.6.

The code path below was read in that copy. One probe ran CellBender itself on CPU (H1, "Speed"). H1 and H2 record the code path, the first step of A7's cycle; milestones M48–M53 (H6) carry out the rest, with a go/no-go decision after M48 (H-1).

**CellBender is different in kind** (A7):
- It is a variational autoencoder trained by stochastic gradient descent, in float32, on a GPU.
- A port on CPUs cannot give its outputs bit for bit (H2). Its trained parameters, cell calls and denoised counts can only agree within a floor of CellBender's own variation, as BLAS-dependent checks agree within the R-vs-R floor (A5b).
- Its preprocessing and its last stage (the MCKP estimator, given the posterior) are deterministic on the CPU and can be exact.

### H1. Reference behaviour

**The rule** (`workflow/rules/cellbender.smk`, pipeline `eafeafe`):
- It runs `cellbender_adaptive_run.py` in the image, on the gpu partition: one A100 80 GB, 1 CPU, 50 GB.
- The wrapper runs `cellbender remove-background --cuda --input <raw_feature_bc_matrix.h5> --output <out>.h5 --learning-rate 0.0001`, in its own working directory (for the checkpoint `ckpt.tar.gz`).
  - It passes no `--seed`: 0.3.2 has none, and seeds itself with `consts.RANDOM_SEED = 1234` (`run.py:82, 626`).
  - Every other option is at its default: model `full`, 150 epochs, `z_dim` 64, `z_layers` [512], estimator `mckp`, FPR 0.01.
- **Adaptive re-run:** the wrapper reads the HTML report's automated assessment of the learning curve.
  - If the report recommends it, CellBender is run again at half the learning rate (5e-5).
  - The re-run is kept only if its own curve is judged normal.
  - The wrapper copies the kept run's `.h5`, `_filtered.h5` and report to `results/cellbender/` and writes `_adaptive_status.txt`.
  - `cellbender_adaptive_summary.tsv` collects the outcomes. On the 30 samples: 24 normal at first try, 3 resolved by the re-run (10xmousebrain, chickenamygdala, smansoni; re-run kept), 3 not resolved (SRR18256555, pvitticeps, spurpuratus; initial run kept).
- **Downstream:**
  - `cellbender2seurat.R` reads `_filtered.h5` (`scCustomize::Read_CellBender_h5_Mat`), drops zero-count barcodes (`min.features = 1`) and runs the chain. These are the 30 `cellbender_fromraw_*` objects of Part C's panel, and the input of DoubletFinder and scDblFinder on that arm.
  - `cellbendercells_matrix.R` takes `_filtered.h5`'s barcodes only (CellBender's cell calls) and builds their raw counts into `cellbendercells/`. These are the 30 `filtered_seurat_cellbendercells_*` objects.

**The code path** (`remove_background/`; file:line references are to the copy):
1. **Reading:** CellRanger v3 h5, genes × barcodes CSC, read and transposed to barcodes × genes CSR (`data/io.py:667–807`). Features with no counts are dropped (`data/dataset.py:231`).
2. **Priors** (`data/priors.py:313`):
   - an Otsu threshold on log counts (`np.histogram`, 256 bins, float32);
   - up to five rounds of a Gaussian KDE (scipy's `gaussian_kde`, Scott's bandwidth) on 1,000 log-resampled points, evaluated on a fixed grid;
   - the cell and empty count priors, expected cells and total droplets (capped at the transition point + 20,000, redone above 70,000);
   - the crossover and the size standard deviations.
3. **Trimming:**
   - features whose expected ambient count in cells is at most 0.1 are excluded (`dataset.py:273`);
   - barcodes are ordered by `np.argsort(counts)[::-1]` (numpy's introsort, not stable: ties decide the boundary and the order) and cut at `total_droplets`. The empty pool comes after them (`dataset.py:311`);
   - `chi_ambient` and `chi_bar` are normalised column sums (`dataset.py:403`).
4. **The model** (`model.py`, `vae/`; about 2,052·G + 638,093 parameters for G analysed genes, 41 M at G = 20,000):
   - **encoder of z:** Linear(G→512), Softplus, then two heads to 64 (loc, log-scale);
   - **encoder of the other latents:**
     - a BatchNorm1d(G) and a Dropout1d(0.5) feed two three-layer nets, for the cell logit and for the droplet efficiency ε;
     - hand-made features enter at each layer: log total, log nnz, the overlap with the empty peak, and the norm of z's loc;
     - an offset is frozen from the first minibatch;
   - **decoder:** Linear(64→512), BatchNorm1d, ReLU, Linear(512→G), Softmax;
   - **likelihood:** a moment-matched negative binomial for the convolution of the cell's NB counts with the Poisson background (`distributions/NegativeBinomialPoissonConvApprox.py`). It is Poisson where μ < 1e-5·λ. The y = cell/empty indicator is enumerated (`TraceEnum_ELBO`), so the ELBO sums over it exactly;
   - **regularisers:** the cell logit's prior; a Poisson term on empties; the efficiency's mean. A soft supervision term acts on detached values: it changes the reported ELBO, not the gradients.
5. **Training** (`train.py`, `run.py:597–803`):
   - pyro's `ClippedAdam` (element-wise clip 10), wrapped in `OneCycleLR` (max LR 10× the given one), one optimiser and scheduler per parameter;
   - batches of 204 training droplets plus 51 empties drawn with replacement; 90% of droplets train, the rest test every 5 epochs;
   - the encoders stay in train mode throughout (`CompositeEncoder` is a dict, so `.train()`/`.eval()` never reach them), test passes included;
   - a checkpoint is written every few minutes and at the end; the retry logic is off by default.
6. **Posterior** (`posterior.py`):
   - for cells with p > 0.5, in batches of 128, 20 draws from the guide;
   - each draw computes a [B, G, ≤20] table of noise-count log-probabilities, averaged in log space;
   - written to `<out>_posterior.h5`.
7. **MCKP estimator** (`estimation.py`, always on the CPU): per-gene noise targets for FPR 0.01 (the Mean estimator, float64), then a multiple-choice knapsack over the posterior per chunk of genes (pandas sort, diff, `nsmallest`).
8. **Outputs** (`run.py:141–538`, `io.py`):
   - `<out>.h5` (every raw barcode) and `<out>_filtered.h5` (cells, p > 0.5): CellRanger v3 layout, int32 denoised counts (raw minus the noise; genes not analysed restored from raw), with `droplet_latents/`, `global_latents/` and `metadata/` (learning curves, the analysed barcodes' and features' indices);
   - `<out>_posterior.h5`; `<out>_cell_barcodes.csv`; `<out>_metrics.csv` (17 rows, `%.3f`);
   - `<out>.pdf`; `<out>_report.html` (a Jupyter notebook run by nbconvert); `<out>.log`; `ckpt.tar.gz`.

**Determinism in production.** The gpu partition has one GPU type (A100 SXM4 80 GB), and CellBender seeds itself:
- **Repeat runs are identical.** On the 22 samples whose kept run is the initial one, first run on 2026-08-03 and again on 2026-08-28 (zmaysGSM5552419 on 2026-11-17) at the same learning rate, `results/cellbender/`'s `_metrics.csv` and `_cell_barcodes.csv` (left from the first run, see below) are byte-identical to the second run's in `scratch/cellbender/<sample>/initial/`. So CellBender on these GPUs repeats itself, at least to the metrics' three decimals and the cell calls.
- **Stale files in the workflow's results** (a finding for the pipeline, not for scRust): the wrapper copies only the `.h5` files and the report. `results/cellbender/`'s `_metrics.csv`, `_cell_barcodes.csv`, `.pdf` and `.log` are therefore the 2026-08-03 run's:
  - for the three samples whose re-run was kept, they belong to the discarded initial run (they differ from the kept run's);
  - for the five samples added later (aaegypti, athaliana, drerio, ghirsutum1, ghirsutum2), they are absent;
  - the kept run's own files are in `scratch/cellbender/<sample>/<initial|rerun>/`, which is the reference here.

**Speed** (the production logs; M47's probe, `validation/slurm/m47_cpu_probe.sbatch`, job 3936306):
- **On the GPU,** training took 1.4–20.9 s per epoch (150 epochs), and a whole run 2–118 min of wall time (median 23 min over 31 logs, the re-runs counted).
- **On CPU** (the same image without `--cuda`, 32 threads of a Xeon 8480CL, 10 epochs):

  | Sample | GPU s/epoch | CPU s/epoch | Posterior + MCKP on CPU | Peak RSS |
  |---|---|---|---|---|
  | nvectensis | 1.4 | 48.1 | 3.6 min | 3.7 GiB |
  | sc109 | 3.6 | 121.2 | 9.5 min | 11.0 GiB |
  | obOLsample1 | 4.5 | 75.5 | 20.3 min | 17.5 GiB |

  - CellBender's own CPU path is 17–34× slower per epoch than the GPU: 150 epochs would take 2–5 h on these samples, against 6.5–30 min on the GPU.
  - The MCKP estimator runs on the CPU in both (215 s on the GPU job for sc109, 181 s here).
- **What a CPU implementation is up against:**
  - The work per epoch is about 15k·N·G flops (N analysed droplets, G genes), dominated by the five G-wide GEMMs of the encoders and the decoder, forward and backward. On sc109 (N = 15,662, G = 24,181) that is about 6e12 per epoch.
  - torch's CPU path reached about 50 Gflop/s there, the GPU about 1.6 Tflop/s.
  - A node of 32 Sapphire Rapids cores peaks near 4 Tflop/s in float32 GEMM. A CPU implementation that keeps the GEMMs near peak could come within a small factor of the GPU; one that does not would be no faster than CellBender's own CPU path.
  - This is M48's speed probe (P4), and the go/no-go decision (H-1).

### H2. Map of random-number use and exactness

**Draws, in order** (CellBender's own RNGs, seeded 1234):
1. **torch's CPU Mersenne Twister:** the `nn.Linear` initialisations (Kaiming-uniform weights, then uniform biases), in construction order. They are built on the CPU and then moved to the GPU.
2. **numpy's legacy MT19937:**
   - the train/test masks (analysed droplets, then the empty pool);
   - the shuffles;
   - `len(train_loader)`, which runs a full pass of draws before training starts;
   - one `choice` of empties per batch;
   - a reshuffle each epoch.
3. **torch's CUDA Philox, per step, in the guide's order:**
   - φ's Gamma; ρ's Beta (two Gammas each); d_empty's normal;
   - the Dropout1d mask;
   - the cell logit's normal; z's normals; d_cell's normal; ε's Gamma.
4. **The posterior:** 20 traced draws per cell batch continue the CUDA stream left by training. The `.pdf` (`pca_lowrank`) and the report draw too, and change nothing else.

**What can be exact:**
- reading;
- the priors (numpy's `histogram`, `median`, pairwise `mean` and `std`; scipy's 1-D `gaussian_kde`);
- the trimming, with numpy's introsort `argsort` for int64 ported exactly, checked against the `metadata/barcodes_analyzed_inds` and `features_analyzed_inds` in every saved `.h5`;
- `chi_ambient`; the numpy stream; the torch CPU initial weights; the learning-rate schedule (checked against `metadata/learning_curve_learning_rate_value`);
- the MCKP estimator, the restoration of the genes not analysed, the outputs and the metrics, given CellBender's posterior and cell probabilities. The noise targets come from a float64 Mean estimator that production ran on the GPU, so a target can rarely differ by one.

**What cannot:**
- **Training.** The CUDA Philox stream depends on the kernels' launch grid (the GPU model). Gamma and Beta draws use rejection loops. CUDA's `logf`, `expf` and `lgammaf` and cuBLAS's summation order differ from any CPU's. About 150 × (N/204) Adam steps amplify every difference.
- **The posterior,** which draws from the trained guide.
- **CellBender's own CPU path,** which would not match either: torch and MKL's reductions vary with the threads.

### H3. Rust design

**A crate `cellbender`** (GPL-3, in `scrust`; BSD-3 upstream, credited in `NOTICE`) and the command `scrust cellbender`:
- **Library entry point** (A3): from the raw counts in memory to typed outputs in memory. Every stage is a function with its dump for validation, as in Parts E–G.
- **Reading the raw matrix:** Cell Ranger's `raw_feature_bc_matrix.h5`, which the rule reads, and also a 10x directory, which `scio` reads now.
- **The model:**
  - forward and backward written for this one model, not a general autodiff framework, so the threads cannot change the result (A5's rule that the outputs are byte-identical at any `--threads`);
  - the GEMMs through the BLAS that `rcompat` already links (OpenBLAS's sgemm), or a tuned kernel of our own if P4 shows a gain;
  - the Gamma, Beta and normal draws from one seeded stream (`--seed`, default 1234), designed for reproducibility across threads.
- **Outputs:**
  - every output of the original (H-4): the two `.h5` files with their latents and metadata, the posterior `.h5`, the cell barcodes CSV, the metrics CSV, and the learning curve;
  - count data out (A3): `denoised/` (the filtered file's counts, raw scale) and `cells/` (the cell calls' raw counts, which `cellbendercells_matrix.R` builds), as 10x directories, with the manifest and `summary.json`;
  - **the adaptive re-run** as an option (`--adaptive`): the report's assessment of the learning curve, ported as a function of the curve, then the re-run at half the rate;
  - `--cluster`: the chain on `denoised/` (C3h), as `cellbender2seurat.R` runs it.
- **`scrust cellbender validate`:** the exact stages against CellBender's dumps; the graded outputs against the floor (H5).

### H4. Validation data

**Inputs:** the 30 samples' `raw_feature_bc_matrix.h5` (read in place), and the kept runs' complete outputs in `scratch/cellbender/<sample>/<kept run>/` (the posterior `.h5` and the checkpoint included). `validation/cellbender_panel.tsv` (M48) lists them:
- the priors, barcodes and features from the logs;
- the outcome of the adaptive step, and the learning rate kept;
- the jobs' nodes, GPUs, time and peak RSS (sacct).

**Tier T:** the workflow's test data (`scratch/cellbender/test`).

**Tier P:** nvectensis (small, fastest), sc109 (B4's emptyDrops sample), SRR18256555 (small; re-run not resolved), chickenamygdala (re-run kept), obOLsample1 (medium), ghirsutum2 (the most barcodes analysed, 28,716 + 34,032, with 137,221 empties; 20.9 s/epoch; Part C's memory outlier), eberryi (the most probable cells, 29,708, against 12,990 empties), sscovelli (the time benchmark of other steps).

**Reference runs** (M48, new, on the gpu partition, with the user's approval; H-5):
- **instrumented runs** on T and P: CellBender with a dumping overlay (a copy of the package on `PYTHONPATH`, the image unchanged). They dump:
  - the priors, the trimming's indices and `chi_ambient`;
  - the numpy and torch states after each draw group;
  - the initial weights;
  - the parameters at chosen epochs;
  - the per-epoch ELBO, the posterior and the MCKP targets;
- **the floor:**
  - the production command again on T and P (confirming the repeat runs bit for bit);
  - the same with seeds other than 1234 (five per sample, through the overlay);
  - CellBender's own CPU path with seed 1234;
  - the spread of these runs around the production run defines the floor of every graded check (H5).

**Full panel:** the 30 samples against the kept runs, and the clustering against the 30 `cellbender_fromraw` and 30 `cellbendercells` objects.

### H5. Acceptance criteria (in `tolerances.toml`; H-2)

| Stage | Check | Criterion |
|---|---|---|
| Reading, priors, trimming | the priors, expected cells, total droplets; the analysed barcodes and features (their order included); `chi_ambient`, `chi_bar` | exact |
| Streams | numpy's MT19937 (masks, shuffles, choices); the initial weights; the learning-rate schedule | exact |
| Estimator | MCKP, the restoration and the metrics from CellBender's posterior and cell probabilities | exact (the noise targets allowed to differ by one) |
| Model pieces | the forward and backward pass of one batch from CellBender's dumped parameters: the ELBO, the gradients | float32 rounding (relative 1e-5) |
| Trained model | the cell calls (Jaccard), the cell probabilities, the ambient profile, the latents, the learning curve's end | within the floor: no further from the production run than CellBender's other seeds are |
| Denoised counts | per cell and per gene, the counts removed; the totals in the metrics | within the floor |
| Downstream | `--cluster` on `denoised/` against the saved `cellbender_fromraw` objects (clusters, ARI), and the `cells/` clustering against the `cellbendercells` objects | within the floor of the same chain run on CellBender's other seeds |
| In memory | the library's output written, against the command's files | byte-identical |
| Threads | outputs at 1 and many `--threads` | byte-identical |
| Performance | peak RSS and wall time against the GPU job, and against CellBender's own CPU path | no slower than the GPU job by more than the factor H-1 sets; lower memory |

### H6. Milestones

| ID | Content | Done when |
|---|---|---|
| M47 | This plan; the CPU probe | Part H approved; H-1 to H-4 decided |
| M48 | Reference data and the go/no-go: the panel table; the instrumented runs, the repeat runs and the floor runs (H4); the h5 reading and writing (H-3); **P4, the speed probe**: one epoch's GEMMs and elementwise work in Rust on 32 cores, timed against the GPU's epoch on T and P | repeat runs identical (or their spread recorded); the floor measured; P4's time per epoch; the user's go/no-go (H-1) |
| M49 | Reading, priors, trimming, the streams and the initial weights | all exact on T, P and the 30 samples' saved indices |
| M50 | The estimator and the outputs from CellBender's posterior; the h5 writers; count data out | exact on T and P |
| M51 | The model's forward and backward pass, and training; the speed re-checked (H-1) | one batch within float32 rounding; trained models within the floor on T and P; a whole run's time against the GPU job's (stop if above about 3×) |
| M52 | The posterior, the whole command, the adaptive re-run, `--cluster`, `validate` | outputs within the floor on T and P; in memory and threads identical |
| M53 | The full panel (30), the benchmark (against the GPU jobs and CellBender's CPU path), the guide | the panel within the floor; the rows in `docs/benchmarks.md`; the guide checked |

**Decisions** (H-1 to H-4 decided by the user on 2026-12-20; H-5 decided, H-3 amended and H-1's go/no-go decided on 2026-12-21):
- **H-1, the scope and the go/no-go: (a), the user's decision of 2026-12-20** (the user's words: "Go/no-go after M48").
  - (a, chosen) Plan the whole port, but stop after M48 for a go/no-go on P4's speed and the floor's width. A CPU port is worth it if it runs within a set factor of the GPU job (say 2×) on a CPU node: those queue sooner and cost far less (Slurm billed each production GPU job 840, against 25 for M47's 32-core probe job).
  - **The go/no-go after M48: go, re-checked at M51, the user's decision of 2026-12-21** (the user's words: "Go, re-check at M51").
    - The evidence:
      - P4's epoch on 32 cores is 3.1–4.3× the A100's;
      - a whole run is an estimated 1.8–2.4× the GPU job, a lower bound;
      - the billing is 25 against 840;
      - CellBender's own CPU run is about one seed away from its GPU run.
    - M51 times the real training, and Part H stops there if a whole run exceeds about 3× the GPU job.
    - Not chosen: go without a further gate; no-go (stop after M48, keeping `hdf5io` and the reference data).
    - **CPU only, confirmed by the user on 2026-12-25** (the user's words: "keep the CPU-only port as planned").
      - Not chosen: an optional GPU backend, through cuBLAS and CUDA kernels of our own or through libtorch. It would roughly double the model's work, and CUDA's libraries are proprietary, so a separate binary with its own licence terms would be needed. Training through torch would also be no faster than CellBender's own.
      - Option (c) (CellBender trains, scrust ports the deterministic ends) is the fallback if M51's re-check fails.
  - Not chosen: (b) commit to the whole port now; (c) port only the deterministic ends: reading CellBender's outputs into `scio` (count data out, the clustering), and the MCKP estimator from its posterior. The training stays in CellBender.
- **H-2, the criterion: floor and exact stages, the user's decision of 2026-12-20** (the user's words: "Floor + exact stages"). Graded against CellBender's own floor (its other seeds and its CPU path), not exact. This departs from A4, as A7 foresaw for this tool. The exact stages stay exact.
- **H-3, HDF5: link libhdf5, the user's decision of 2026-12-20** (the user's words: "Link libhdf5"), **amended on 2026-12-21** (the user's words: "Own FFI").
  - (a, chosen) Link the HDF5 C library (BSD-3-like licence), pinned in `envs/rust-dev.yml` as ICU is (M42): libhdf5 2.2.0 (`nompi_h918fce0_103`; 2.3.0's libcurl needs a zstd the toolchain's binutils build does not take).
  - Amended (M48): through `extern "C"` declarations of our own (`crates/hdf5io`, GPL-2.0-or-later), as for ICU and OpenBLAS, not the `hdf5-metno` crate first proposed, which would have brought the workspace's first crates.io dependencies (about ten crates) into a workspace whose only dependencies are the standard library and the conda env's C libraries (A3).
  - Not chosen: (b) a minimal pure-Rust reader and writer for the CellRanger layout (chunked, gzip and shuffle filters).
- **H-4, the outputs: as proposed, the user's decision of 2026-12-20** (the user's words: "Yes, as proposed"). Every output of the original (A3), with two exceptions proposed to follow later, as the plots did in Parts F and G: the PDF of plots, and the HTML report. The report's automated assessment, which the adaptive re-run needs, is ported as data. `ckpt.tar.gz` (a pickle of torch objects) is replaced by a checkpoint of scrust's own.
- **H-5, the reference runs: approved by the user on 2026-12-21, the CPU path on seven samples** (the user's words: "All, CPU on 7").
  - All 63 GPU runs: T and the eight P samples, each with the production command again (`prod`), an instrumented run (`inst`) and five other seeds (`seed1`–`seed5`); about 33 GPU-hours.
  - CellBender's own CPU path (seed 1234, 32 threads) on T and six P samples. Not on ghirsutum2 and eberryi: scaling their GPU training by M47's 17–34× gives 21–41 h and 9–17 h, against the 2–5 h first estimated from the three probed samples.

**Status (2026-12-20): M47 met** ([docs/validation/cellbender.md](validation/cellbender.md), M47): Part H written from CellBender 0.3.2's package in the workflow's pinned image, the rule and its wrapper, and the production logs and outputs; the CPU probe (job 3936306) finds CellBender's own CPU path 17–34× slower per epoch than the production A100 runs; CellBender repeats itself on the A100s (22 samples' metrics and cell barcodes byte-identical across runs). H-1 to H-4 decided by the user on 2026-12-20. No reference runs.

**Status (2026-12-21): M48 met** ([docs/validation/cellbender.md](validation/cellbender.md), M48):
- **The panel table:** `validation/cellbender_panel.tsv`. amellifera and zmaysGSM5552419's kept runs loaded a finished checkpoint (0 epochs). Tier T's workflow outputs are stubs, so M48's `prod` run is T's reference.
- **The runs:** 63 GPU runs and CellBender's CPU path on seven samples.
  - The production command and the instrumented run equal the production outputs byte for byte (every `.h5` dataset), so the dumps are CellBender's own.
  - The floor is measured on T and P: 0.04–9% of the cell calls flip between seeds.
  - eberryi's test ELBO is unstable in CellBender itself.
  - CellBender's own CPU path fell outside the five-seed floor on three of seven samples (up to 2.4×). By the user's decision of 2026-12-25 (the user's words: "Count CPU run in floor"), the floor is the maximum over the five seeds and the CPU run.
- **`.h5` I/O:** `crates/hdf5io` (H-3 as amended) reads all 30 inputs equal to their directories.
- **P4:** 3.1–4.3× the GPU per epoch at 16 + 16 threads. sgemm is identical across threads under the SapphireRapids kernel, not under Haswell.
- **The go/no-go (H-1):** go, re-checked at M51.
- **The batching corrected:** B = ⌊0.8·batch⌋ + ⌊0.25·⌊0.8·batch⌋⌋, so 255 rows.

**Status (2026-12-26): M49 met** ([docs/validation/cellbender.md](validation/cellbender.md), M49):
- **Scope.** The reading, the priors, the trimming, `chi_ambient`, numpy's stream through 150 epochs and the initial weights.
- **Result.** All exact:
  - T and P against the instrumented runs' dumps: 3,105 checks;
  - the 30 panel samples against the kept runs' `.h5` and logs: 330 checks;
  - 0 differing (job 5496135).
- **Findings for H2:**
  - numpy's `log` and `exp` are its own AVX512F kernels, not the C library's; they are ported bit for bit;
  - numpy's float64 reductions sum in chunks of 8,192 elements;
  - torch's `uniform_` fuses its multiply-add;
  - the image's C library is glibc 2.27, not 2.17.

**Status (2026-12-27): M50 met** ([docs/validation/cellbender.md](validation/cellbender.md), M50):
- **Scope.** From CellBender's posterior to its outputs:
  - the noise targets and the MCKP estimator;
  - the denoised counts;
  - the `.h5` writers, in PyTables' layout;
  - `_metrics.csv` and `_cell_barcodes.csv`;
  - count data out (`denoised/`, `cells/`).
- **Result.** All exact:
  - T and P against the instrumented runs (the dumped targets and every output file): 917 checks;
  - the 30 panel samples against the kept runs' files and the workflow's `cellbendercells/`: 3,048 checks;
  - 0 differing (job 5710773).
- **Findings for H1:**
  - the cell-level metrics see only the cells' counts, because CellBender zeroes the other rows of the raw matrix in place;
  - the targets, computed on the GPU in production, are reproduced to the bit on the CPU;
  - MCKP's ties follow pandas 1.3.5's `nsmallest`;
  - the files' layout is PyTables 3.7.0's (chunk shapes, filters, attribute character sets).

**Status (2026-12-30): M51 met** ([docs/validation/cellbender.md](validation/cellbender.md), M51):
- **Scope.** The model `full` and its guide, one minibatch's loss and its gradients, ClippedAdam with OneCycleLR, the training loop with its test passes, and the encoder's latents map.
- **Result:**
  - one batch: the port's error against float64 is within 100× torch's own float32 error, or at most 1e-5, on all 1,755 quantities (T and P at three points; job 6318691). This criterion replaces H5's "relative 1e-5", which torch's own float32 misses on 918 of them (the user's decision of 2026-12-29, "Factor 100");
  - trained models: within the floor on T and P, 61 of 63 checks, with eberryi's test ELBO excluded as for the floor and sc109's train ELBO (0.0891 against 0.0825) counted as within CellBender's seed spread (the user's decision of 2026-12-29, "Pass as seed spread"); jobs 6392054 and 6392072;
  - the same results at any thread count.
- **Speed (H-1).** On 32 threads the port takes 2.2–3.3× the GPU's time per epoch. Its training alone takes 1.0–1.5× the GPU job's whole run. A whole run's time awaits the posterior: H-1's stop at about 3× is re-checked at M52.
- **Findings for H1:**
  - `chi_ambient`'s constraint is a softmax (pyro's `transform_to(simplex)`), not stick-breaking;
  - the encoders stay in training mode, with dropout and running BatchNorm statistics, until `Posterior` puts them in eval mode for the latents map;
  - the likelihood's sums need float64, and the NBPC backward must follow torch's operations in their order;
  - OpenBLAS's threaded sgemm is not thread-invariant for the forward product with K = G, so the port tiles its products itself.

### H7. Risks and mitigations

- **Speed.** On CPUs the port may not approach the GPU (torch's CPU path is 17–34× slower).
  - Mitigation: P4 before any port of the model; H-1's go/no-go.
- **The floor's width.** If CellBender's seed-to-seed spread is wide (cell calls near p = 0.5, the adaptive verdict), a port can pass while differing visibly from production.
  - Mitigation: report the floor itself, per check, with the panel. Grade the downstream clustering too.
- **Training failures.** The production runs include three whose learning curve stays abnormal after the re-run. A port with another stream may differ in which run the adaptive step keeps.
  - Mitigation: grade the adaptive verdicts against the floor runs' verdicts.
- **numpy's unstable sort and float32 histograms** decide the analysed barcodes.
  - Mitigation: port the exact algorithms (introsort; the float32 path); check against every saved `.h5`'s indices.
- **Memory.** CellBender holds dense [255, G] batches and a [128, G, 20] posterior table (about 0.2 GiB at G = 20,000). The jobs asked for 50 GB.
  - Mitigation: stream the posterior per batch; sparse inputs.

### H8. Deferred ideas

- **Consensus cell calling over several seeds** (the user's idea of 2026-12-26: "maybe at a later date we can revisit whether it is possible to do runs with multiple seeds per sample and find a way to do consensus calling"). Deferred, not scheduled.
  - **Why:** M48's floor shows that CellBender's cell calls depend on its seed. Between seeds, 0.04–9% of the analysed droplets change call; on sc109, seed 3 keeps all but 29 of `prod`'s 9,853 cells and adds 1,375. Production fixes the seed at 1234, so its borderline calls are one draw among many.
  - **A first look needs no new runs.** M48's six GPU runs per sample on T and P (`prod`, `seed1`–`seed5`), and the CPU run on seven of them, are enough to test:
    - how many droplets every run calls, most runs call, or only some call;
    - a majority vote, or the mean cell probability across seeds;
    - what consensus does to the counts removed per cell.
  - **Where it would fit:** an option of `scrust cellbender` after M53, outside matching the original (A3). The CPU port makes several seeds per sample cheap: each is a 32-core job, not a GPU job.

---

## Verification

- **This document:** check it against the source facts: DoubletFinder 2.0.6 function bodies, `doubletfinder.R`, and the production logs and sacct numbers.
- **Each milestone:** its "Done when" column. `cargo test` covers tier T on every change; sbatch validation runs produce tier-P and full-panel reports in `docs/validation/`.
- **Step 1 complete:** M6 met (with M7 as the full-panel confirmation), and the benchmark table shows the memory and time gains over the direct R run.
- **Part C:** check it against the sources (Seurat 5.5.1, SeuratObject 5.4.0, sctransform 0.4.3, RcppAnnoy 0.0.23, bluster 1.20.0, BiocNeighbors 2.4.0 and assorthead 1.4.0's knncolle), the workflow's scripts, and the production logs.
- **Step 2 complete:** M11–M15 and M15b met, with M16 (the parameter grid) and M17 (the full panel) as confirmation, and the benchmark showing the memory and time gains over the direct R run of the chain.
- **Part D:** check it against the sources (scDblFinder 1.24.10, xgboost 3.2.0.1, BiocSingular 1.26.1, scater 1.38.1, scuttle 1.20.0, irlba 2.4.1, BiocNeighbors 2.4.0 and assorthead 1.4.0), the workflow's `scdblfinder.R`, the probes of 2026-12-01 (`data/scdblfinder/probes/`) and the production logs.
- **Step 3 complete:** M23, M24 and M26 met, with M25 (the full panel) as confirmation, and the benchmark showing the memory and time gains over the direct R run.
- **Part E:** check it against the sources (DropletUtils 1.30.0, edgeR 4.8.2, dqrng 0.3.2, BH 1.90.0-1, beachmat 2.26.0, scuttle 1.20.0), DropletUtils' conda recipe (its host requirements), the workflow's `emptydrops.R` at `9dbbf1e`, and the rerun's 30 outputs of 2026-12-03.
- **Step 4 complete:** M30, M31 and M32 met: every stage exact, the full panel identical, and the benchmark showing the memory and time gains over the direct R run.
- **Part F:** check it against the sources (decontX 1.8.0, MCMCprecision 0.4.2, withr 3.0.3, scater 1.38.1, scuttle 1.20.0, uwot 0.2.5, irlba 2.4.1, RcppAnnoy 0.0.23, FNN 1.1.4.1, RSpectra 0.16-2, dbscan 1.2.7, R 4.5.3's `rbeta` and `kmeans`), decontX's conda recipe (its host requirements), the workflow's `decontx.R` at `eafeafe`, and the rerun's 60 outputs of 2026-12-03.
- **Step 5 complete:** M35–M39 met (F-4): every stage of the decontamination exact, the full panel identical, and the benchmark showing the memory and time gains over the direct R run.
- **Step 6 complete:** M41–M46 met: every stage of SoupX exact, the full panel identical, and the benchmark showing the memory and time gains over the direct R run.
