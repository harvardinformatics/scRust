## Notes

The benchmark's harness (docs/benchmarks.md describes the method; this file is appended to `data/benchmarks/benchmark.md` by `report.py`). Submit the jobs from the repository's top directory.

### Findings

- **CPU time:**
  - R ÷ Rust at one thread:
    - the clustering chain: 2.6–7.1× without `--export`, 2.1–4.6× with it;
    - DoubletFinder alone: 2.9–3.6×;
    - the whole DoubletFinder rule: 2.7–3.0×.
  - At 32 threads, Rust uses 3–20% more CPU time than at one thread and finishes 11–30× sooner than R in wall time.
- **Peak memory:**
  - R ÷ Rust: 8–40× for the clustering, 9–38× for DoubletFinder.
  - R peaks at 3.1 to 153 GiB, Rust at 0.15 to 4.5 GiB.
- **R's I/O:**
  - **Clustering rules:** reading and writing take 21–64% of R's CPU time.
    - Writing takes 15–43%. It is mostly `saveRDS`, which serializes and gzips the whole Seurat object on one CPU.
    - Reading takes 2–27%. The SoupX rules also read the base object's `.rds` and the raw matrix.
  - **DoubletFinder:** I/O takes 1–2% of R's CPU time alone and 4–11% for the whole rule, because DoubletFinder is compute-bound.
  - **Memory:** I/O does not drive R's memory.
    - By the end of reading, R holds 3–36% of its peak: the input plus R's packages.
    - Writing adds nothing.
    - The peak comes from the computation: SCTransform or RunPCA in the clustering, and DoubletFinder's final run (its distance matrix) or its sweep.
- **Rust's I/O:**
  - **Clustering, CPU time at one thread:**
    - Without `--export`, reading and writing take 5–18% of the CPU time: reading the gzipped counts 3–15%, writing 2–4%.
    - With `--export`, they take 13–53%. Most of it is writing the corrected counts as gzipped text: 46% of the CPU time on the two 11,831-cell objects, whose corrected counts are the densest.
  - **DoubletFinder, CPU time:** I/O takes 3–12% alone and 6–22% for the whole rule. The whole rule writes `singlets/` and reads them back.
  - **Memory:** reading sets much of Rust's small peak.
    - At one thread, 35–81% of the peak is reached by the end of reading: the parsed counts and their decompressed text.
    - Writing adds at most 6% at one thread, and up to 32% at 32 threads, where each thread holds compression buffers.
- **Rust's parallel writer:**
  - At 32 threads, writing the neighbour graphs and the export's matrices costs 8–22 s of system CPU time on the large objects, against at most 2 s at one thread.
  - That is most of the extra CPU time its writing takes at 32 threads (`sys_write_s` in `benchmark_kinds.tsv`). It is kernel time from the threads' memory handling, not waiting for the disk.
  - This is room for improvement in the writer, not a measurement artefact.
- **M15: DoubletFinder clustering its own input, and the whole rule in one process** (`doubletfinder_m15`; docs/benchmarks.md has the tables):
  - Clustering its own input (`h`) adds the clustering's CPU time, 1.13–1.64× `d`'s at one thread, and no memory: its peak stays DoubletFinder's, or below it on the smallest object (0.89×).
  - The whole rule in one process (`p`) takes `d` + `r`'s CPU time at one thread (0.98–1.04×) at the same peak. The in-process re-clustering takes 0.93–0.98× `r`'s CPU time (each object's median): the second command's start and its reading of `singlets/`. That is under 2% of the rule. At 32 threads `p` finishes 3–12% sooner.
  - Within one repeat, `p`'s DoubletFinder phases took 0.93–1.06× `d`'s CPU time, the same code run twice. That is more than the hand-off saves, so such comparisons need the repeats and the per-phase records.
- **M15b: the chain with SCTransform's `vars.to.regress`** (`cluster_regress`; docs/benchmarks.md has the tables):
  - Against R's scripts as they ran with the regression (before the pipeline's commit 8d34de1): 2.7–6.7× less CPU time at one thread, 2.1–3.7× with `--export`, 8.8–44× less memory, 14–20× sooner at 32 threads.
  - The regression costs Rust nothing measurable: on the same node `n` took 0.98–1.01× `b`'s CPU time (seven pairs). The medians across nodes (0.99–1.12× at one thread) mix nodes whose repeats differ by up to 15%: comparing variants, compare runs on the same node.
  - It raises R's peak by up to 12% (cellbender_fromraw_ghirsutum2: 118 against 105 GiB).
- **M26: scDblFinder** (`scdblfinder`; docs/benchmarks.md has the tables):
  - Against `scdblfinder.R` as the rerun ran it: scDblFinder alone takes 1.3–4.9× less CPU time at one thread and 3.6–9.7× less memory; the whole rule in one process 1.7–4.2× less CPU time, 7.4–31× less memory, and finishes 2.4–9.0× sooner at 32 threads.
  - xgboost's training takes 39–79% of `scrust scdblfinder`'s CPU time and runs on one thread at any `--threads` (`--xgb-threads 1` fixes its sums, as production ran), so `s` gains least in wall time at 32 threads (1.5–6.5× sooner than R).
  - The whole rule in one process (`p`) takes `s` + `r`'s CPU time (0.96–0.99×) at the same peak, as DoubletFinder's did.
  - `checks.tsv` keeps the earlier runs' rows as they were made: the rerun has since rewritten the saved objects their `.rds` sizes were compared with; `checks.py` run again compares them with the new sizes.
- **xgboost's training on `--threads`** (`scdblfinder_xgb`, 2026-12-10; docs/benchmarks.md has the table): at 32 threads the training takes 3.1–13× less wall time and `scrust scdblfinder` alone finishes 2.0–6.7× sooner than with M26's binary on the same node (5.4–13× sooner than R); at one thread nothing changes. Four of the fifteen 32-thread repeats, on two nodes, used 1.8–2.4× the CPU time of the others.

- **M32: emptyDrops** (`emptydrops`; docs/benchmarks.md has the tables):
  - Against `emptydrops.R` as the rerun of 2026-12-03 ran it: emptyDrops alone takes 1.6–6.6× less CPU time at one thread and 3.1–6.1× less memory; the whole rule in one process 1.8–3.6× less CPU time, 3.8–18× less memory, and finishes 6.4–14× sooner at 32 threads.
  - The whole rule in one process (`p`) takes `e` + `c`'s CPU time (0.90–1.03×) at the same peak (1.0–1.04×).
  - At 32 threads `p` uses 1.5–3.6× its one-thread CPU time; where was not measured (`emptydrops_bench.py` reads totals only).

- **M39: decontX** (`decontx`; docs/benchmarks.md has the tables):
  - Against `decontx.R` at `eafeafe`: decontX alone (`d`) takes 1.2–4.8× less CPU time at one thread and 2.6–6.3× less memory (1.0–2.7× less CPU time with `--umap`, `u`, as R's decontX always computes its UMAP); the whole rule in one process (`p`) 1.4–3.7× less CPU time, 3.4–24× less memory, and finishes 4.2–9.5× sooner at 32 threads.
  - `p` takes `d` + `c`'s CPU time (0.96–1.01×) at the same peak (1.0×).
  - Writing takes 48–71% of `d`'s wall time at one thread (7–160 s), almost all of it `decontaminated_unrounded/` as gzipped `%.17g` text; at 32 threads 3–33 s. Measured from the time each output is first opened, in `procmon.fds.tsv`.
  - On amellifera, `d`'s 5.2 GiB peak is reached while reading the raw matrix whole for the background (about 20 s), not in the EM (about 37 s).
  - `--umap` adds 9–57 s at one thread, and 400 s on sscovelli (79,409 cells).
  - At 32 threads `d` uses 3.1–6.5× its one-thread CPU time and finishes only 1.4–2.8× sooner.

- **M46: SoupX** (`soupx`; docs/benchmarks.md has the tables):
  - Against `soupx.R` at `eafeafe`: SoupX alone (`s`) takes 1.6–3.9× less CPU time at one thread and 3.7–8.3× less memory, and finishes 7.5–11× sooner at 32 threads; the whole rule in one command (`p`) 1.7–3.1× less CPU time, 5.2–20× less memory, and finishes 8.4–11× sooner at 32 threads.
  - `p` takes `s` + `c`'s CPU time (0.99–1.02×) at the same peak (1.0×): `p` runs `scrust cluster` as a separate program, so it saves only the second command's start.
  - Writing takes 65–83% of `s`'s wall time at one thread (5.6–147 s), most of it `corrected_unrounded/` as gzipped `%.17g` text (about 118 of 147 s on amellifera, from `procmon.fds.tsv`); at 32 threads 0.6–5.9 s, with the writer's pool (M40). `s` uses 1.00–1.01× its one-thread CPU time at 32 threads and finishes 2.5–4.8× sooner.
  - R's `.rds` is within 12 bytes of the rerun's (24 runs; `checks.py`'s soupx rows are in `checks_soupx.tsv`, as `checks.tsv` is M26's record and its earlier rows' sizes would change if made again).
  - Repeats: amellifera's one-thread runs spread by 17–19% (one repeat on a slower node), its `c32` by 52%.

- **M40: the writer's pool and streamed reading** (`decontx` and `emptydrops` re-run with `VARIANTS`, `scrust-2b7ba1a`; docs/benchmarks.md has the tables, `data/m40/compare.tsv` the medians before and after by `m40_compare.py`):
  - Every Rust variant of both benchmarks was re-run in place; the earlier records were copied first to `data/m40/before/runs/`, and the manifest's entries for them point there. Every run's files are byte for byte the earlier binary's.
  - At 32 threads: kernel time 0.3–8 s against 10–1,765 s, context switches 1,500–47,000 against 0.17–20 million. `d` uses 1.01–1.02× its one-thread CPU time (3.1–6.6× before), the other variants 1.00–1.26× (up to 13×). The extra CPU time of M32 and M39 was the parallel writer's, as the first benchmark's `sys_write_s` suggested.
  - `d`'s peak at one thread is 1.4–3.6× lower with the raw matrix streamed (amellifera 5.17 → 2.30 GiB); `e`'s 1.4–1.5×.
  - At one thread writing still takes most of `d`'s wall time (148 of 215 s on amellifera): the encoder, whose bytes must not change, bounds it.
  - Compare variants on the same node: opatagonica's one-thread `c`, `u` and `p` took 1.03–1.25× longer than before, on another node, and its earlier repeats spread as widely.

### What each side runs (like for like)

- **R** runs the preprocessing workflow's own scripts as its jobs run them. The scripts are copies with phase-marker lines added and nothing else changed: `validation/benchmark/workflow/scripts/`, made by `make_workflow_copies.py`, which checks that removing the markers gives back each source byte for byte. The sources are the pipeline repo's `workflow/scripts/` at HEAD `ea053fa` (clean); each one's git blob id is in `validation/benchmark/workflow/SOURCES.tsv`.
  - **The workflow's settings:**
    - 1 CPU, as `profiles/slurm` sets `cpus_per_task: 1` for these rules;
    - `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and the other four `*_NUM_THREADS` variables set to 1, as Snakemake's `shell()` sets them to the rule's threads;
    - `OPENBLAS_CORETYPE` unset;
    - the production R env (R 4.5.3, Seurat 5.5.1, DoubletFinder 2.0.6);
    - `SCRNASEQ_PREPROCESS_SEED=12345`;
    - each rule's inputs from the production run, read only.
  - **The outputs** are written under `data/benchmarks/`. The large ones are deleted after their sizes are recorded.
  - **Checks** (`checks.tsv`): each clustering run's number of clusters equals the workflow log's. Each DoubletFinder run's equals the number Rust's clustering of the same singlets finds. Each output `.rds` is within 10 bytes of the size of the workflow's saved `.rds`; the objects record the time of each command.
- **Rust** runs the binary built from main's code as verified for M13 (`bin/scrust-b6f6e4e`, sha256 `6b373bdc…`), in the production profile (OpenBLAS's SapphireRapids kernel). Each run uses `--threads 1` or `--threads 32` and gets 32 CPUs either way, as in M13's benchmark.
  - **Its inputs** are the counts each chain starts from: `data/clustering/<object>/input`, and for DoubletFinder `data/doubletfinder/<object>/input` (the counts plus `seurat_clusters.tsv`). Both were exported once from the saved objects.
  - **Checks:** each run's outputs equal the reference runs' byte for byte. For the clustering that is M13's benchmark run. For DoubletFinder it is R's direct run: `cells.tsv`, `sweep_stats.tsv` and `bcmvn.tsv`. The export's corrected-count matrices differ only in a comment line that names the input's path, so their data lines are compared.
- **The clustering chain:** R's side is the rule's script without the steps no port does. Those steps are SoupX, in `soupx.R` for the rules soupx and soupx_emptydrops; emptyDrops with logNormCounts and `as.Seurat`, in `emptydrops.R`; and RunUMAP, in every script. They are timed as their own phases and shown apart, in "R's scripts, whole".
  - **R's side therefore covers:** R's startup and packages; reading the rule's inputs into the object; PercentageFeatureSet, SCTransform, RunPCA, FindNeighbors, FindClusters, and silhouette with purity; `saveRDS` and the two cluster-id files (emptydrops also writes its filtered matrix directory); and R's exit.
  - **Rust's side** is `scrust cluster --counts <input> --preset workflow`, without `--export` and with it, as two rows. With `--export` is the like for like for the outputs: R's `.rds` holds the whole SCT assay, the corrected counts included. Without `--export` is the chain and its own files alone.
- **DoubletFinder, in two rows.** The workflow's `doubletfinder.R` runs DoubletFinder (readRDS, paramSweep … doubletFinder, subset to the singlets), then clusters the singlets again (SCTransform → … → purity, plus RunUMAP), then saveRDS.
  - **DoubletFinder alone.**
    - R's side: R's startup and packages, readRDS, and the DoubletFinder phases: paramSweep, summarizeSweep and find.pK, nExp and doubletFinder, and the subset to the singlets.
    - R writes nothing in this part, because its outputs are saved only after the re-clustering. R's write share is therefore shown as "none".
    - Rust's side: `scrust doubletfinder`. Its write is `cells.tsv`, `sweep_stats.tsv`, `bcmvn.tsv` and `singlets/`, plus its manifest and summary.json.
  - **The whole rule:** DoubletFinder plus the re-clustering of the singlets, without RunUMAP. RunUMAP is shown apart, in "R's scripts, whole".
    - R's side: the script without RunUMAP.
    - Rust's side: `scrust doubletfinder`, then `scrust cluster --counts <its singlets/> --preset workflow --export`. The export is used because R's `.rds` holds the SCT assay.
    - These are two processes. Their CPU and wall times add up, and the peak is the larger of the two.
    - The `singlets/` hand-off counts as I/O at both ends: written by `scrust doubletfinder`, read by `scrust cluster`. R keeps the singlets in memory instead. M15's in-process route (below) keeps them in memory too.
- **M15: clustering on the fly and the re-clustering in one process** (tool `doubletfinder_m15`, the same code for its four variants, so they compare like for like: `d`, `r` and `p` ran with `bin/scrust-8ab8fc8`; `h` ran again with `bin/scrust-49e8be7` (`VARIANTS=h`, recorded in each repeat's `env_replaced.txt`), whose changes are all in `h`'s path, the settling of the allocator after clustering on the fly among them):
  - `d`: `scrust doubletfinder --clusters` (DoubletFinder alone, the labels given), and `r`: `scrust cluster --counts <its singlets/> --preset workflow --export` (the two-command route's second command), as above;
  - `h`: `scrust doubletfinder` without `--clusters`: it clusters its own input in process first (clustering on the fly). Against `d`, it shows the hook's cost;
  - `p`: `scrust doubletfinder --clusters ... --recluster --recluster-export`: the whole rule in one process, the singlets handed to the clustering from memory, with the export as `r` writes it. Against `d` + `r`, it shows what the in-process hand-off saves; against R's whole rule, the port's gain.
  - The in-process clusterings record their stages on the command's clock (`clustering: <stage>`, `recluster: <stage>`), which `analyze.py` classifies as `r`'s stages. The re-clustering writes `singlets_clusters/` (`recluster/` in the runs of binaries before M15's final commit, which `analyze.py` also reads). From M15 on, the chain's stage files are written in its write phase, not after each stage; `analyze.py` knows the binaries that wrote them after each stage (`STAGE_WRITER`), and applies the pca writer's calibration to those only.
- **M15b: the chain with SCTransform's `vars.to.regress`** (tool `cluster_regress`, on the seven tier-P clustering objects):
  - R's side: the same rules' scripts as they were before the pipeline's commit 8d34de1 (2026-10-30), which still passed `vars.to.regress = "percent.mt"` to SCTransform: `validation/benchmark/workflow_regress/`, made by `make_workflow_copies.py --rev 8d34de1^ --out workflow_regress`, each source's git blob id in its `SOURCES.tsv`. The four scripts these rules run differ from `workflow/`'s sources in that argument and two comment lines only, so against the `cluster` rows they show what the regression costs R. Checks: the number of clusters and the cluster ids equal M15b's R reference run of the same chain (`data/clustering/m15b/runs/<object>/pm/`).
  - Rust's side: `scrust cluster --counts <input> --preset workflow --vars-to-regress percent.mt`, without `--export` and with it. Where the workflow's pattern finds no mitochondrial feature (soupx_emptydrops_sscovelli, filtered_seurat_emptydrops_sscovelli, cellbender_fromraw_ghirsutum2), R regresses an all-zero `percent.mt` and scrust refuses the pattern, so scrust is given the same all-zero covariate through `--mt-genes` (`data/clustering/m15b/inputs/<object>/zero_genes.txt`, features without counts), as M15b's validation runs are. Checks: the files equal M15b's validation run of the case pm (`data/clustering/m15b/rust/<label>/<object>/pm/production/run`), byte for byte.
  - What the regression costs: R's runs against the `cluster` rows' R runs; Rust's against the same binary's chain without the regression, variant `b` (`b1`, `b32`: `VARIANTS="b1 b32"`, added to each repeat after its other variants, recorded in its `env_replaced.txt`; its files equal M13's benchmark run's, as the `cluster` rows' do). The `cluster` rows ran M13's binary, so they are not the like for like for Rust.

- **M26: scDblFinder** (tool `scdblfinder`, one binary for its three variants, `bin/scrust-a92100a`):
  - R's side: `scdblfinder.R` and its helpers as the workflow's rerun after its fix ran them (pipeline `eafeafe`): `validation/benchmark/workflow_scdblfinder/`, made by `make_workflow_copies.py --rev eafeafe --out workflow_scdblfinder --only scdblfinder.R silhouette_utils.R regression_utils.R` (`regression_utils.R` copied without markers). Its phases: `read` (readRDS), `sdf_convert` (as.SingleCellExperiment), `sdf_call` (the training watch, set.seed, scDblFinder and its check), `sdf_subset`, then the re-clustering (`percent_mt` .. `silhouette`, kind recluster), RunUMAP apart, `write_rds` and `write_cluster_ids`. "scDblFinder alone" is R's startup, read and the `sdf_*` phases. Checks: the clusters against the rerun's job log (`validation/scdblfinder_recluster_panel.tsv`), scDblFinder's messages against that log (M18's `log.json`), in order, and the `.rds` size against the rerun's.
  - Rust's side: `s`: `scrust scdblfinder` (its four tables against R's production direct runs, M18); `r`: `scrust cluster --counts <its singlets/> --preset workflow --export`; `p`: `scrust scdblfinder --recluster --recluster-export` (its tables against R's, its `singlets_clusters/` against `r`'s files). The `singlets` phase of `scrust scdblfinder` keeps the singlets in memory (compute); `singlets/` is written in its write phase.
- **xgboost's training on `--threads`** (tool `scdblfinder_xgb`, `SCRUST_BIN=bin/scrust-436f7fd`, branch `xgb_parallel_dev`): `scrust scdblfinder` as M26's `s`, with M26's binary (`$SCRUST_BIN_BASE`, default `bin/scrust-a92100a`; variants `a1`, `a32`, recorded as `variant_binary` in their `env.txt`) and with `$SCRUST_BIN` (`s1`, `s32`), in one job, on one node, in the order `a1 s1 a32 s32`. Checks: every run's four tables against R's production direct runs (M18), and `s`'s seven files against `a`'s of the same thread count. `analyze.py`, run again, would add these runs to `benchmark_runs.tsv` and `benchmark_kinds.tsv` (no summary table lists the tool); it was not run again, so the tables of record are M26's. `xgb_parallel.py` makes their table, `data/benchmarks/xgb_parallel.tsv`, with the training's wall time from each run's `summary.json`.

- **M32: emptyDrops** (tool `emptydrops`, one binary for its three variants, `bin/scrust-7a78e77`; the six tier-P samples, objects `filtered_seurat_emptydrops_<sample>`):
  - R's side: `emptydrops.R` and its helpers as the workflow's rerun of 2026-12-03 ran them (pipeline `eafeafe`, unchanged since `9dbbf1e`): `validation/benchmark/workflow_emptydrops/`, made by `make_workflow_copies.py --rev eafeafe --out workflow_emptydrops --only emptydrops.R silhouette_utils.R regression_utils.R` (its markers are `SCRIPTS_BY_OUT`'s, since `logNormCounts` and `as.Seurat` are now ported). Its phases: `read` (read10xCounts), `emptydrops` (set.seed, emptyDrops, the cut and the subset), `lognorm`, `as_seurat` (as.Seurat, the matrix's parts, gc, RenameAssays), `percent_mt` .. `silhouette`, RunUMAP apart, `write_rds`, `write_cluster_ids` and `write_matrix`. "emptyDrops alone" is R's startup, packages, read and `emptydrops`; R writes nothing in that part. Checks: the clusters against the rerun's job log (`validation/clustering_panel.tsv`), the called cells' matrix directory against the rerun's saved `_emptydrops_filtered_matrix/` (decompressed, file by file), and the `.rds` size against the rerun's.
  - Rust's side: `e`: `scrust emptydrops --raw <raw>` (its files against R's production direct run, M27, through `scrust validate emptydrops`); `c`: `scrust cluster --counts <its cells/> --preset workflow --percent-mt --log-norm-counts --metadata <cells_metadata.tsv> --export` (the metadata file is M32's panel run's); `p`: `scrust emptydrops --cluster --cluster-export --sample <sample>` (its files against R's, its `cells/` against `e`'s, its `cells_clusters/` against `c`'s). `analyze.py` is not run for this tool; `emptydrops_bench.py` makes its tables, `data/benchmarks/emptydrops.tsv`, from each run's `procmon.json` and R's phase marks.

- **M39: decontX** (tool `decontx`, one binary for its four variants, `bin/scrust-88316f3`; the six tier-P runs, objects `decontx_raw_<run>`):
  - R's side: `decontx.R` and its helpers as the workflow's rerun of 2026-12-03 ran them (pipeline `eafeafe`): `validation/benchmark/workflow_decontx/`, made by `make_workflow_copies.py --rev eafeafe --out workflow_decontx --only decontx.R silhouette_utils.R regression_utils.R` (markers in `SCRIPTS_BY_OUT`), with `DECONTX_THREADS=1` as the rule sets it. Its phases: `read` (Read10X of the filtered matrix), `read_base_rds` (the base object), `labels`, `read_raw` (Read10X of the raw matrix), `background` (its subset), `decontx` (set.seed and decontX, which always computes its own UMAP), `round`, `create_seurat`, `percent_mt` .. `silhouette`, RunUMAP apart, `write_rds` and `write_cluster_ids`. "decontX alone" is R's startup, packages, the reads, `labels`, `background` and `decontx`; R writes nothing in that part. Checks: the clusters against the rerun's job log (`validation/clustering_panel.tsv`), the cells dropped after rounding against M33's record of the rerun (`validation/decontx_panel.tsv`), and the `.rds` size against the rerun's.
  - Rust's side, the filtered and raw matrices read in place with the base object's labels (M33's `export/base/labels.tsv`): `d`: `scrust decontx --clusters <labels> --raw <raw>` (decontX alone, without its UMAP, which the workflow never uses); `u`: the same with `--umap` (the like for like for R's call); `c`: `scrust cluster --counts <d's decontaminated/> --preset workflow --percent-mt --export`; `p`: `scrust decontx --cluster --cluster-export` (the whole rule in one process). `d`, `u` and `p` against R's direct run in the production profile (M33, through `scrust validate decontx`); `p`'s decontX files against `d`'s, its `decontaminated_clusters/` against `c`'s. `decontx_bench.py` makes the tables, `data/benchmarks/decontx.tsv`. The jobs need more than the default time (`BENCH_TIME=0-04:00:00`: `u` at one thread).

- **M46: SoupX** (tool `soupx`, two binaries from one commit, `SCRUST_SOUPX_BIN=bin/scrust-soupx-18403aa` and `SCRUST_BIN=bin/scrust-18403aa`; the eight tier-P runs, objects `soupx_<run>`):
  - R's side: `soupx.R` and its helpers as the workflow's rerun ran them (pipeline `eafeafe`): `validation/benchmark/workflow_soupx/`, made by `make_workflow_copies.py --rev eafeafe --out workflow_soupx --only soupx.R silhouette_utils.R regression_utils.R` (markers in `SCRIPTS_BY_OUT`). Its phases: `read` (Read10X of the filtered matrix), `read_raw` (the raw matrix), `read_base_rds` (the base object), `channel` (SoupChannel), `labels`, `autoestcont` (set.seed and autoEstCont), `adjust` (adjustCounts), `create_seurat`, `percent_mt` .. `silhouette`, RunUMAP apart, `write_rds` and `write_cluster_ids`. "SoupX alone" is R's startup, packages, the reads, `channel`, `labels`, `autoestcont` and `adjust`; R writes nothing in that part. Checks: the clusters against the rerun's job log (`validation/clustering_panel.tsv`), SoupX's messages (markers, estimates, rho, the fallback, the expansion) against that log (`validation/soupx_panel.tsv`'s log column), in order, and the `.rds` size against the rerun's.
  - Rust's side, the filtered and raw matrices read in place with the base object's labels: `s`: `scrust-soupx --clusters <labels> --raw <raw>` (SoupX alone); `c`: `scrust cluster --counts <s's corrected/> --preset workflow --percent-mt --export`; `p`: `scrust-soupx --cluster --cluster-export --scrust <scrust>` (the whole rule in one command; `scrust cluster` runs as its child, whose CPU time and peak the rusage includes). `s` and `p` against R's direct run in the production profile (`scrust-soupx validate --reference data/soupx/<run>/runs/direct-production-c1`); `p`'s SoupX files against `s`'s, its `corrected_clusters/` against `c`'s. `soupx_bench.py` makes the tables, `data/benchmarks/soupx.tsv`. The jobs ran with `BENCH_TIME=0-03:00:00`.

### Definitions

- **Input cells:** the cells entering the clustering chain, or for DoubletFinder the cells of the input object. **Genes:** the features of the count matrix. **Nonzeros:** its stored entries. All three come from the object's export record.
- **CPU time:** user + system time of the process, over all its threads and its waited-for children (getrusage: R's `proc.time()` at each mark, `wait4` at the end). **Wall time:** from the start of the process to its exit. Both are medians over the repeats.
- **Peak memory:** peak RSS (VmHWM).
  - R: the largest of the per-phase peaks. The benchmark resets VmHWM at each phase's start by writing 5 to `/proc/self/clear_refs`; this works on these nodes' 4.18 kernel, and was tested.
  - Rust: `ru_maxrss` from `wait4`, which equals VmHWM. Rust's VmHWM is never reset.
- **Phases:**
  - **read:** the inputs read and turned into the in-memory object.
    - R: from the first input read to the object the next step uses: Read10X, readRDS, read10xCounts or Read_CellBender_h5_Mat, plus CreateSeuratObject where it is built straight from the read matrix.
    - Rust: the load phase. That is a digest pass over the inputs, or with `--export` the `counts/` copy's read, then the parse. DoubletFinder reads the counts again for `singlets/` and for its input digests; that is counted as read too.
  - **compute:** the computation.
  - **write:** every output written.
    - R: `saveRDS` (serialization with gzip, on one CPU), the cluster-id files, and emptydrops' 10x matrix directory.
    - Rust: each stage's files, which it writes right after that stage's computation; the labels and metadata; summary.json; with `--export`, the `counts/` copy and `sct/`; and the manifest, which re-reads every output to hash it.
  - **startup** (R and its packages; Rust's process start) and **exit:** in the total, not in the I/O shares.
- **CPU time due to I/O:** the read phase's CPU time and the write phase's CPU time, each as a % of the total CPU time, and their sum. The table shows them as `read + write = sum`. Each is rounded on its own, so the parts can differ from the sum by a point.
- **Memory due to reading:** the peak RSS reached by the end of the read phase, as a % of the run's peak. It covers the input held in memory, the read buffers, and for R the interpreter and its packages.
- **Memory added by writing:** the write phase's peak minus the RSS when writing began, as a % of the run's peak. Rust writes after each stage, so this is the largest such increase over its write stretches.
- **R ÷ Rust:** the ratio of the medians.

### Caveats

- **Different files, the same computation.**
  - **What each side reads:**
    - R reads the rule's original inputs, as the workflow does. Depending on the rule, that is the 10x directories, the base object's `.rds`, the raw droplet matrix, the CellBender `.h5`, or the input object's `.rds`.
    - Rust reads the counts the chain starts from, exported once from the saved objects as gzipped Matrix Market, plus the cluster labels for DoubletFinder.
  - **The bytes differ.** `benchmark_table.tsv` gives them in `R_input_bytes` and `Rust*_input_bytes`.
  - **R's read includes SoupX's own inputs.** For the SoupX rules, that is the raw matrix and the base object, and "R's scripts, whole" gives their share.
  - **What is compared is the same.** Every Rust run's outputs equal the reference runs' byte for byte. Every R run reproduces the workflow's clusters, and an `.rds` of the workflow's size.
- **R's steps that no port does** (SoupX; emptyDrops with logNormCounts and `as.Seurat`; RunUMAP) are left out of R's columns and shown apart. R's process still carries their memory: the chain's phases start from whatever those steps left allocated.
- **Lustre.**
  - Inputs and outputs are all on `/n/holylfs05`.
  - Each run's inputs were evicted from the node's page cache first, using posix_fadvise DONTNEED, checked with mincore. So every run reads from the file system, as a workflow job on a fresh node would.
  - Writes land in the page cache and are flushed in the background, with no fsync except Rust's `counts/` copy.
  - I/O wall times vary with Lustre's load, and so does R's package loading (its wall time ranges widely while its CPU time stays about the same). CPU times vary much less.
- **R's measurements are exact per phase.** CPU comes from `proc.time()` at each mark, and peaks from VmHWM reset at each phase. A mark costs about 2 ms, and a run has about 17. R's getrusage `maxrss` is not used, because the resets change it.
- **Rust's measurements are sampled per phase; its totals are exact.**
  - **Per-phase CPU:** from `/proc/<pid>/stat` sampled every 10 ms, aligned with `summary.json`'s phase marks to within about 10 ms.
  - **Writing inside a stage:** found from the files open and the bytes written. Rust formats a text file in memory before it opens it, so the formatting of a stage's first file is invisible to the sampler.
  - **The pca calibration.** The largest such file is `pca/embeddings.tsv`. `scrust pca` writes the same files with the same function and times that as a phase of its own (`runs/calib/pca`), so the unseen part is moved from compute to write. The other stages' first files are small.
  - **Peaks and totals:** the run's peak and total CPU are exact (getrusage). Per-phase peaks are sampled, unless VmHWM rose within the phase.
- **Rust's write includes its bookkeeping:** the manifest re-reads every output to hash it, and it writes summary.json. R writes no checksums.
- **Compression:** R's `saveRDS` compresses on one CPU. Rust compresses its `.gz` outputs on all its threads.
- **Threads.**
  - R runs on one CPU, as the workflow's jobs do.
  - Rust at 1 thread had 32 CPUs available but used one.
  - At 32 threads, Rust's CPU time includes the cost of parallel work, so it is higher than at one thread while its wall time is lower.
- **DoubletFinder's `singlets/`:** in the whole-rule row, Rust writes the singlets to disk and reads them back for the clustering; both are counted as I/O. R keeps them in memory.
- **Memory due to reading, for R,** includes R and its packages: 0.4 to 0.7 GiB before any input is read. Rust's binary takes a few MiB.
- **The workflow's own jobs (sacct)** are given for comparison in "R's scripts, whole".
  - Their step `.0` is Snakemake's job step, which also runs Snakemake's Python process and the conda activation.
  - Their MaxRSS is the step's processes together, sampled every 30 s by Slurm's cgroup plugin (`JobAcctGatherFrequency task=30`, page cache excluded). It misses short peaks such as SCTransform's, so the exact peaks here can exceed it.
  - Those jobs ran once each, in November, on nodes shared with the rest of the workflow, so differences of ±20% are within the repeat spread seen here.

### Files

All files are under `data/benchmarks/`, which git ignores.

- **`benchmark_table.tsv`:** one row per tool × object (× Rust variant), with medians, `_min` and `_max`.
- **`benchmark_runs.tsv`:** one row per run and segment (phase), with the raw measurements: CPU, system CPU, wall, RSS at start, peak and end, and the `/proc/<pid>/io` bytes. Runs on other CPU models are marked `included = no`.
- **`benchmark_kinds.tsv`:** one row per run, with its totals by kind and its I/O shares. The runs on 8480+ nodes are in `benchmark_other_cpu.tsv` instead.
- **`checks.tsv`:** each run's output checks.
- **`sacct_workflow.tsv`:** the workflow jobs' accounting.
- **`runs/`:** every run's own records: markers, sampler, `env.txt`, `summary.json` and `outputs.tsv`. `runs/calib/pca` holds the pca writer's calibration.
- **The harness,** in the repository's `validation/benchmark/` since M15 (it was `data/benchmarks/scripts/`, which is kept as it ran for the first tables; moved, its paths are the repository's, and the binary is `$SCRUST_BIN`):
  - `procmon.py`: the sampler;
  - `workflow/scripts/`: the R copies plus `bench_markers.R`, made by `make_workflow_copies.py`, with `SOURCES.tsv`;
  - `run_r.sbatch`, `run_rust.sbatch` and `run_rust_batch.sbatch`: the jobs, with the submit scripts and the run list `r_runs.tsv`;
  - `pca_calib.sbatch`: the calibration;
  - `test_proc_features.sbatch`: the check of the `/proc` features;
  - `analyze.py`, `checks.py`, `report.py` and `sacct_workflow.sh`: the tables.
- **Regenerating,** from the repository's top directory (`BENCH_OUT=<dir>` writes the tables and `benchmark.md` there instead of `data/benchmarks/`):

  ```
  PYTHONNOUSERSITE=1 python3 -I validation/benchmark/analyze.py && PYTHONNOUSERSITE=1 python3 -I validation/benchmark/checks.py > data/benchmarks/checks.tsv && PYTHONNOUSERSITE=1 python3 -I validation/benchmark/report.py
  ```
- **Pilots:** `runs/*/*/soupx_tenx_SRR18256555/rep0*` are the pilots. They are left out of the tables.
