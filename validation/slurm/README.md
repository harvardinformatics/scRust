# validation/slurm

sbatch wrappers for everything that runs on compute nodes (docs/PLAN.md A2 and A4):

- the export scripts and the direct and instrumented reference runs in `validation/R/`; anything that reads `.rds` files runs this way, never on a login node;
- tier-P and full-panel validation (`scrust validate ...`, from M3 on);
- memory and time benchmarks.

Start each wrapper from [`template.sbatch`](template.sbatch), which:

- sources the node guard, `/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh`. It reads one byte of a file stored on holylfs05 OST 51 and exits with code 75 if that hasn't returned within 30 s, instead of letting the job hang unkillably on a node that lost that storage target;
- excludes the nodes known to have lost it (`--exclude=holy8a32608,holy8a24102`) and runs under the `informatics` account (`-A informatics`);
- sources [`env.sh`](../../env.sh): the project env, OpenBLAS pinned to one kernel and one thread for R and Rust alike, and no user-level R, Perl or Python libraries;
- prints an environment fingerprint (node, CPU model, glibc, OpenBLAS kernel and threads, rustc, commit) to the log.

## Reference profiles (A5b)

| Profile | `OPENBLAS_CORETYPE` | Nodes | Use |
|---|---|---|---|
| portable | `Haswell` (env.sh's default) | any x86-64 node with AVX2 | development, CI, fixtures that can be regenerated on any cluster |
| production | `auto` (OpenBLAS detects `SapphireRapids`) | Sapphire Rapids: `--partition=sapphire`, or `--constraint=sapphirerapids` elsewhere | comparisons with the saved production outputs; all 150 production DoubletFinder jobs ran on Sapphire Rapids |

Use one CPU per job for anything that calls BLAS (`--cpus-per-task=1`), as the production jobs did.

The production profile must leave `OPENBLAS_CORETYPE` unset: env.sh unsets it when it is `auto`. Passing a value to OpenBLAS does not reproduce detection: on Sapphire Rapids, `OPENBLAS_CORETYPE=SapphireRapids` and a literal `OPENBLAS_CORETYPE=auto` both select `Cooperlake` (measured with `scrust fingerprint`, M2).

[`scrust fingerprint`](../../crates/scrust/src/fingerprint.rs) prints the fingerprint as JSON: node, SLURM job, CPU model and flags, the OpenBLAS core, configuration and thread count actually in use, the OpenBLAS library loaded, and glibc. Build it once with `cargo build --release -p scrust`; the R reference scripts record its output in their `summary.json`.

## DoubletFinder (M2)

Submit from the repository's top directory. Objects and their pipeline paths are in [`../doubletfinder_datasets.tsv`](../doubletfinder_datasets.tsv) (tiers T and P) and, for the full panel's other objects, [`../doubletfinder_panel.tsv`](../doubletfinder_panel.tsv) (M7); the export wrappers look in both. Outputs go to `data/doubletfinder/<object>/` and are never overwritten.

- [`export_doubletfinder.sbatch`](export_doubletfinder.sbatch) `<object>...`: exports inputs and saved-output fields (reads `.rds`).
- [`export_doubletfinder_singlets.sbatch`](export_doubletfinder_singlets.sbatch) `<object>...` (M6b): exports the saved outputs' RNA counts, the singlets' counts, to `saved/singlets/`, next to an existing M2 export (reads `.rds`). It needs no particular CPU type, so `-p shared,sapphire` starts it sooner. 32 GB covers every object.
- [`reference_doubletfinder.sbatch`](reference_doubletfinder.sbatch) `<portable|production> <direct|instrumented> <object>...`: reference runs into `runs/<mode>-<profile>-<cpu arch>/`, under `/usr/bin/time -v`. The job stops if OpenBLAS does not report the profile's core (`Haswell`, or `SapphireRapids`). Other CPU types for the portable profile: `--partition=shared` (Cascade Lake), `--partition=serial_requeue --constraint=genoa` (AMD Genoa).
- [`compare_doubletfinder.sbatch`](compare_doubletfinder.sbatch) `<object>...`: the M2 checks (cross-check against the saved workflow output, instrumented against direct, CPU types, portable against production); small objects can run it with `bash`.

Memory used for the reference runs (`--mem`): tier T 4 GB; soupx_tenx_SRR18256555 16 GB; soupx_tenx_10xmousebrain 40–48 GB; soupx_emptydrops_4500871lane 64–72 GB; soupx_emptydrops_sscovelli 200 GB; cellbender_fromraw_ghirsutum2 250 GB (the measured peaks are in docs/validation/doubletfinder_m2.md).

## DoubletFinder core (M3)

After `cargo build --release -p scrust`, from the repository's top directory. The core uses no BLAS, so these jobs take several CPUs; results do not depend on the thread count.

- [`m3_doubletfinder.sbatch`](m3_doubletfinder.sbatch) `<object>...`: for every instrumented reference run of each object, the Rust core on that run's embeddings (`scrust doubletfinder --from-stages`, with stage dumps) into `data/doubletfinder/<object>/rust/m3/<run>/`, then `scrust validate doubletfinder` against the same run (`validate.json`, `validate.md`). 16 CPUs and 16 GB cover every object (the ten objects take 30 s in one job).
- [`m3_benchmark.sbatch`](m3_benchmark.sbatch) `[<object>] [<run>]`: wall time and peak RSS under `/usr/bin/time -v` of `scrust knn` (the final run's neighbour search) and of the whole core, at 1 thread and at `SLURM_CPUS_PER_TASK` threads (default soupx_emptydrops_sscovelli, 32 CPUs), into `data/doubletfinder/<object>/rust/m3-benchmark/<job id>/`.

Logs go to `<job name>-<job id>.sbatch.log` in the submit directory, which `.gitignore` excludes.

## PCA (M5)

After `cargo build --release -p scrust`, from the repository's top directory, with a pinned copy of the binary (`cp target/release/scrust data/doubletfinder/logs/bin/scrust-<label>`, passed as `SCRUST_BIN`), so that a rebuild cannot change what a queued job runs:

- [`m5_pca.sbatch`](m5_pca.sbatch) `<label> <object>...`: for every instrumented reference run of each object, `scrust validate pca` (stage S3 in all 7 contexts, teacher-forced on R's PCA input and after Rust's own SCTransform) under that run's OpenBLAS profile, the core checked first, into `data/doubletfinder/<object>/rust/<label>/<run>/` (`validate.json`, `validate.md`, `sources.txt`, `fingerprint.json`, `time_v.txt`). OpenBLAS runs one thread; irlba's two large products are split across the job's CPUs only where that keeps R's bits, so the CPU count changes the time only. 8 CPUs and 48 GB cover every object.
- [`m5_benchmark.sbatch`](m5_benchmark.sbatch) `rust|r <object> [<sct dir>]`: `scrust pca --npcs 10` at 1 thread and at `SLURM_CPUS_PER_TASK` threads (`--cpus-per-task=32 --mem=32G`), or R's `RunPCA()` through [`runpca_reference.R`](../R/runpca_reference.R) (`--cpus-per-task=1 --mem=48G`), under `/usr/bin/time -v`, on the same SCTransform output (default: R's own, from the M4 benchmark of the object's final run), in the portable profile; the outputs are compared byte for byte (`data/doubletfinder/<object>/rust/m5-benchmark/final/`).

## The whole tool (M6)

After `cargo build --release -p scrust`, from the repository's top directory, with a pinned copy of the binary passed as `SCRUST_BIN` (as for M5):

- [`m6_doubletfinder.sbatch`](m6_doubletfinder.sbatch) `<label> <object>...`: for each object and each OpenBLAS profile its reference runs use (portable, production), `scrust doubletfinder` from the export's counts and cluster labels, with stage dumps at the level of the profile's instrumented R run, then `scrust validate doubletfinder` against every reference run of that profile (instrumented: the final files, the `result` section, every stage array S1–S7, every `.Random.seed` checkpoint and scalar; direct: the final files and the `result` section) and against the saved workflow output, into `data/doubletfinder/<object>/rust/<label>/<profile>/` (`run/`, `vs_<R run>.{json,md}`, `vs_saved.{json,md}`, `fingerprint.json`, `time_v.txt`). The saved-output comparison includes `run/singlets/` against the export in `saved/singlets/` (M6b) wherever that export exists. The OpenBLAS core is checked before each run. 8 CPUs and 48 GB cover every object; the ten objects take about 20 minutes in one job.
- [`m6_benchmark.sbatch`](m6_benchmark.sbatch) `<label> <object> <threads>...`: `scrust doubletfinder` without dumps at each thread count under `/usr/bin/time -v`, in the production profile (`--cpus-per-task=32 --mem=32G`), compared with the object's direct production R run (whose `time_v.txt` is R's wall time and peak RSS on the same input and CPU type) and the runs with each other, into `data/doubletfinder/<object>/rust/<label>/t<threads>/`.

## The full panel (M7)

All 150 production DoubletFinder objects of [`../doubletfinder_panel.tsv`](../doubletfinder_panel.tsv), one array task per object (task i: the table's data row i). The table records, for each object, its pipeline paths and the workflow job that wrote its saved output: the job, its Snakemake run, node, CPU type (the node's SLURM feature), time and peak RSS (sacct). From the repository's top directory:

- [`m7_export.sbatch`](m7_export.sbatch): the one-time exports of an object, run with `bash` inside the task: `export_doubletfinder.sbatch` (inputs and compared fields), then `export_doubletfinder_singlets.sbatch` (the saved output's RNA counts), each unless already done. Exports need no particular CPU type (`--partition=shared,sapphire`); 1 CPU and 24 GB cover every object (peak 8.6 GiB).
- [`m7_panel.sbatch`](m7_panel.sbatch) `<label>`: `scrust doubletfinder` without stage dumps on the object's export, then `scrust validate doubletfinder --saved` against the saved workflow output (the doublet set, the kept cells' pANN, the column names, so pK and nExp, and `singlets/` against the saved RNA counts), into `data/doubletfinder/<object>/rust/<label>/production/` (`run/`, `vs_saved.{json,md}`, `fingerprint.json`, `node_features.txt`, `time_v.txt`, `stderr.txt`). The production profile: the task runs on `sapphire`, stops unless the node has the CPU feature of the object's workflow job and OpenBLAS, left to detect the CPU, reports that CPU's core (`SapphireRapids`); it fails unless all nine checks are made and identical. 8 CPUs and 32 GB cover every object (peak 6.6 GiB, at most 2.4 minutes). With a pinned copy of the binary, as for M6.
- [`doubletfinder_panel.sh`](doubletfinder_panel.sh) `<snakemake log>...`: writes the panel table to stdout from the pipeline's Snakemake logs (the DoubletFinder jobs' SLURM ids), sacct (node, state, elapsed time, peak RSS of step `.0`) and scontrol (the node's CPU-type feature). It reads no `.rds`, so a login node is enough; it stops if an object had more than one job or a job did not complete.

```bash
c=$(git rev-parse --short HEAD)
cp target/release/scrust data/doubletfinder/logs/bin/scrust-m7-$c
mkdir -p data/doubletfinder/logs/m7
E=$(sbatch --parsable --array=1-150%50 --output=data/doubletfinder/logs/m7/%x-%A_%a.sbatch.log validation/slurm/m7_export.sbatch)
SCRUST_BIN=$PWD/data/doubletfinder/logs/bin/scrust-m7-$c sbatch --export=ALL --array=1-150%50 --dependency=aftercorr:$E \
    --output=data/doubletfinder/logs/m7/%x-%A_%a.sbatch.log validation/slurm/m7_panel.sbatch m7-$c
```

`--dependency=aftercorr` starts each object's Rust run once its own export task has succeeded.

## The clustering chain's reference data (M8)

Submit from the repository's top directory. Objects, dump levels, pipeline paths and the earlier exports reused are in [`../clustering_datasets.tsv`](../clustering_datasets.tsv) (tiers T and P); every production object's workflow job, node and CPU type in [`../clustering_panel.tsv`](../clustering_panel.tsv), written by `Rscript validation/R/clustering_panel.R validation/clustering_panel.tsv <the two Snakemake logs of rerun #2>` (no `.rds`; a login node is enough). Outputs go to `data/clustering/<object>/` and are never overwritten. All 840 production jobs, and the 27 test-reference jobs, ran on Sapphire Rapids.

- [`export_clustering.sbatch`](export_clustering.sbatch) `<object>...`: the one-time exports (reads `.rds`). No particular CPU type. Peak RSS at most 11.9 GiB (filtered_seurat_emptydrops_sscovelli) and at most 8 minutes per object, longest where the counts are written rather than linked; 4 GB covers tier T, 24 GB every P object.
- [`reference_clustering.sbatch`](reference_clustering.sbatch) `<portable|production> <direct|instrumented> <object>...`: reference runs into `runs/<mode>-<profile>-<cpu arch>[-noumap][-v5]/`, under `/usr/bin/time -v`. The production profile stops unless the node has the CPU feature of the object's workflow job and OpenBLAS, left to detect the CPU, reports its core (`SapphireRapids`). Variants through the environment: `CL_UMAP=no` (no RunUMAP), `CL_ASSAY=v5` (the emptyDrops objects through the v5 path), `CL_LEVEL`, `CL_PURITY_LISTS`. Measured peaks (`/usr/bin/time -v`): at most 0.93 GiB on tier T, 2.5 to 23.4 GiB on the small and medium P objects, 55.6 to 62.2 GiB on the two 79,409-cell objects (the v5 path the most) and 104.1 GiB on cellbender_fromraw_ghirsutum2; ask for 6 GB, 32 GB, 96 GB and 160 GB. Several configurations can share one job: `sbatch --wrap "CL_UMAP=no bash validation/slurm/reference_clustering.sbatch production direct <objects>; ..."`.
- [`markers_clustering.sbatch`](markers_clustering.sbatch) `<object>...`: the marker references (reads `.rds`; no BLAS, any CPU type).
- [`optimizer_clustering.sbatch`](optimizer_clustering.sbatch) `<object>...`: the instrumented modularity optimizer on the saved SNN graph (no `.rds`; tier T runs with `bash` in seconds). Build it first: `bash validation/cpp/build.sh`.
- [`compare_clustering.sbatch`](compare_clustering.sbatch) `<object>...`: every run against its saved object, and the pairs of runs M8 compares (instrumented against direct, Haswell against SapphireRapids kernels, Cascade Lake against Sapphire Rapids, without against with UMAP, v5 against v3), into `data/clustering/compare/<object>/`. Plain files only; tier T can run it with `bash`.
- [`floor_scale_data.sbatch`](floor_scale_data.sbatch) `<object>...`: the portable profile's scale.data against the saved object's, for the objects whose runs kept it only as a digest (reads `.rds`; portable profile, Sapphire Rapids), into `floor/scale_data_portable.json`. Measured peaks: 55.6 and 58.6 GiB on the 79,409-cell objects (6 minutes each), 104.2 GiB on cellbender_fromraw_ghirsutum2 (11 minutes); ask for 96 GB and 160 GB. M8 also ran it on soupx_tenx_SRR18256555 (2.5 GiB, under a minute) as a cross-check against its full scale.data.
- [`floor_clustering.sbatch`](floor_clustering.sbatch) `<out.tsv> <tables.md>`: every portable run against its saved object, output by output (the R-vs-R floor), and the report's tables. Run it after `floor_scale_data.sbatch`. Plain files only; no particular CPU type. On all 34 objects: peak 1.9 GiB, 2.5 minutes; ask for 16 GB.
- [`fixtures_clustering.sh`](fixtures_clustering.sh): copies the committed tier-T subset into `tests/fixtures/clustering/` (plain files; a login node is enough).

During M8 the `sapphire` queue was held up by another run under the same account, so most Sapphire Rapids jobs ran on the `test` partition (Sapphire Rapids nodes; at most 5 jobs and 12 hours per job), and CPU-independent jobs on `shared` and `serial_requeue`.

## The neighbour stage (M9)

`scrust neighbors` (FindNeighbors: Annoy and the SNN graph) against R, teacher-forced on R's own embeddings; results in [`docs/validation/clustering_m9.md`](../../docs/validation/clustering_m9.md). Nothing here uses BLAS or reads `.rds`, so any CPU type will do. Submit from the repository's top directory after `cargo build --release -p scrust`; outputs are never overwritten.

- [`neighbors_references.sbatch`](neighbors_references.sbatch) `edge` | `real <object>/<run>...`: the R references M8 did not make, by [`../R/neighbors_references.R`](../R/neighbors_references.R) — the constructed edge cases into `data/neighbors/edge/`, or FindNeighbors with `annoy.metric` cosine and manhattan (`METRICS` to change) on instrumented runs' embeddings into `data/clustering/<object>/neighbors/<run>/<metric>/`. M9 ran it on the 27 tier-T objects (portable and production instrumented runs), soupx_tenx_SRR18256555 (both) and soupx_emptydrops_sscovelli (portable): 12 GB is plenty for tier T and the small object (job peak 0.6 GiB, 1.3 minutes for the 56 runs' two metrics), 24 GB for the 79,409-cell one (peak 2.9 GiB, 4 minutes); the edge cases take 42 s and 0.5 GiB.
- [`m9_neighbors.sbatch`](m9_neighbors.sbatch) `<object>...`: `scrust neighbors --annoy yes` on the embeddings of every instrumented run (Euclidean) and of every reference above (cosine, manhattan), each followed by `scrust validate neighbors` against its R run, into `data/clustering/<object>/rust/m9/<run>/<metric>/`. `SCRUST_BIN` pins a copy of the binary (M9 used `data/clustering/bin/scrust-m9-db5e474`); `EUCLIDEAN_ONLY=1` skips the other metrics. All 212 comparisons of the 34 objects took 3.4 minutes on 16 CPUs (2.1 for the 98 Euclidean ones, 1.2 for the 114 others).
- [`m9_edge.sbatch`](m9_edge.sbatch): the same on every edge case, into `data/neighbors/edge-rust/` with `status.tsv`; seconds, so `bash` on a login node is enough.
- [`m9_benchmark.sbatch`](m9_benchmark.sbatch) `<object>...`: R's FindNeighbors alone against `scrust neighbors` at 1 and 32 threads on one node, and the outputs at 1 and 32 threads compared byte for byte, into `data/clustering/<object>/rust/m9-bench/`.
- [`fixtures_neighbors.sh`](fixtures_neighbors.sh): copies the committed edge-case fixture into `tests/fixtures/neighbors/edge/` (plain files; a login node is enough).

## FindClusters (M10)

`scrust cluster` (FindClusters: the modularity optimizer and GroupSingletons) against R, teacher-forced on R's own SNN graphs; results in [`docs/validation/clustering_m10.md`](../../docs/validation/clustering_m10.md). Nothing here uses BLAS or reads `.rds`, so any CPU type will do. Submit from the repository's top directory after `cargo build --release -p scrust` and `bash validation/cpp/build.sh` (the instrumented optimizer); outputs are never overwritten.

- [`cluster_references.sbatch`](cluster_references.sbatch) `settings <object>...` | `edge` | `bench <object>...`: the R references M8 did not make, by [`../R/cluster_references.R`](../R/cluster_references.R) — FindClusters with the workflow's call and one argument changed on each object's saved graph, into `data/clustering/<object>/cluster_refs/<setting>/` (the tier decides the settings; `SETTINGS=a,b` picks some), the constructed edge cases into `data/clustering/edge/`, or FindClusters alone at the workflow's settings, timed (`cluster_refs/bench.json`). M10 ran the settings on all 34 objects, one job per tier-P object and three for tier T: 13 to 20 s per tier-T object (14 settings), 0.5 to 4.2 minutes for the tier-P objects up to 26,598 cells and 10.6 to 15.5 minutes for the three larger ones (12 settings), each within 16 GB; the edge cases take under a minute.
- [`m10_cluster.sbatch`](m10_cluster.sbatch) `<object>...`: `scrust cluster --snn --keep-stages` on the graph of every M8 instrumented run (the workflow's settings) and of every reference setting above, each followed by `scrust validate cluster` against its R run and the instrumented optimizer (and, for tier P, the workflow job's logged numbers), into `data/clustering/<object>/rust/m10/<run>/` and `rust/m10/refs/<setting>/`; where R stopped, Rust must stop with R's message. The `resolutions` setting is rerun at one thread and compared byte for byte. `SCRUST_BIN` pins a copy of the binary (M10 used `data/clustering/bin/scrust-m10-5ddbd97`); `SKIP_REFS=1` runs only the instrumented runs.
- [`m10_benchmark.sbatch`](m10_benchmark.sbatch) `<object>...`: R's FindClusters alone against `scrust cluster` at the workflow's settings (one thread) and with five resolutions at 1 and 32 threads, on one node, the five-resolution outputs compared byte for byte, into `data/clustering/<object>/rust/m10/bench/`.
- [`fixtures_cluster.sh`](fixtures_cluster.sh): copies the committed edge-case fixture into `tests/fixtures/clustering/edge/`, with the digests and printed lines of R's files (plain files and Python's standard library; a login node is enough).

## The corrected counts and the export (M13)

Results: [`docs/validation/clustering.md`](../../docs/validation/clustering.md) (M13). `SCRUST_BIN` pins a copy of the binary (M13 used `data/clustering/bin/scrust-m13-9ce0adb`).

- [`m13_cluster.sbatch`](m13_cluster.sbatch) `<label> portable|production <object>...`: M12's `m12_cluster.sbatch` with `--export`: `scrust cluster --counts --preset workflow --export` with the stage dumps at the level of M8's instrumented runs, `scrust validate manifest` on the run, `scrust validate cluster` against every R run of the profile (K10 from the stage dumps, the files on their data lines, R's digests, the saved object, K10 teacher-forced) and against the other profile's instrumented run (the mismatched kernels), and on tier T a second run at one thread compared file by file, the export and the manifest's entries included. Tier T: 8 CPUs and 24 GB, about 2 minutes for the 27 objects; tier P: 8 CPUs and 64 GB.
- [`m13_threads.sh`](m13_threads.sh) `<label a> <label b> <profile> <object>...`: two such runs at different thread counts, every file byte for byte, `summary.json` by its result section and its manifest's entries.
- [`m13_unchanged.sh`](m13_unchanged.sh) `<old label> <new label> [regrade]`: every report of an earlier label against the same comparison's report of M13's label (or, with `regrade`, the earlier runs re-graded by [`m13_regrade.sbatch`](m13_regrade.sbatch) `<label> <object>...`, which runs `scrust validate cluster` of the new binary on each earlier run against the same R runs, into `<earlier run dir>/<label>/`), check by check.
- [`m13_noexport.sbatch`](m13_noexport.sbatch) `<label> <object>...`: M12's validation run of each object (portable profile, M12's options, no `--export`) made again with M13's binary, every file against M12's run byte for byte, its manifest checked (8 CPUs, 64 GB, `shared`).
- [`m13_benchmark.sbatch`](m13_benchmark.sbatch) `<label> <object>...`: `scrust cluster --counts --preset workflow`, with and without `--export`, at 1 and 32 threads, in the production profile (32 CPUs, 96 GB, partition `test`), into `data/clustering/<object>/rust/<label>/bench/`.
- [`m13_doubletfinder.sbatch`](m13_doubletfinder.sbatch) `<label> m6|m7 <object>...`: `scrust doubletfinder` again with M13's binary and M6's or M7's options, every file against M6b's or M7's run byte for byte, and its manifest checked; production runs need a Sapphire Rapids node. It runs an object and profile once per label, so the objects of both sets run with M6's options; [`m13_step1_shared.sh`](m13_step1_shared.sh) `<label>` compares those with M7's runs too (plain files; a login node is enough).
- [`m13_guard.sbatch`](m13_guard.sbatch) `<label> <profile> <object>...`: the guard tests on the M13 runs' exports and on a `scrust sctransform --corrected-counts` output: Seurat's `Read10X` in the production R env ([`../R/guard_read10x.R`](../R/guard_read10x.R)) and scanpy's `read_10x_mtx` with every prefix in `.envs/loaders-py` ([`../python/guard_read10x.py`](../python/guard_read10x.py)). 4 CPUs and 32 GB; about a minute per object.
- [`m13_kernel_tests.sbatch`](m13_kernel_tests.sbatch) `[auto|<kernel>]`: `cargo test --workspace --release` under another kernel than the fixtures', into `data/clustering/m13_kernel_tests/<kernel>/`.
- [`m13_report.sh`](m13_report.sh) `<label> [bench|k10]`, [`m13_manifest.sh`](m13_manifest.sh), [`fixtures_m13.sh`](fixtures_m13.sh): the report's tables, the manifest's section, the committed K10 fixtures (plain files; a login node is enough).

## The loaders (M14)

Install the R loader into the repository's library first, through a batch job (`R CMD INSTALL --library=.rlib loaders/R/scrustio` in the production R env; [`m14_tests.sbatch`](m14_tests.sbatch) does it), and create `.envs/loaders-py` from `envs/loaders-py.linux-64.pin.txt`.

- [`m14_loaders.sbatch`](m14_loaders.sbatch) `<label> <profile> <object>|df:<input>...`: K11 for the three loaders on the exports of an earlier validation run (`data/clustering/<object>/rust/<label>/<profile>/run`): [`../R/loader_compare.R`](../R/loader_compare.R) (Seurat and SingleCellExperiment against the saved `.rds`), [`../python/loader_compare.py`](../python/loader_compare.py) (AnnData against M8's export), and the 10x readers on the export ([`../R/guard_read10x.R`](../R/guard_read10x.R), [`../python/guard_read10x.py`](../python/guard_read10x.py)); `df:<input>`, the `scrust doubletfinder` output against the saved DoubletFinder object. Output in `data/clustering/<object>/loaders/<label>/<profile>/`. No BLAS: any CPU type (`shared`). 8 GB covers tier T (about 40 s an object); tier P needs 24 GB (3,108 cells) to 128 GB (the 59,323- and 79,409-cell objects, both loaders, the saved object and the round trips at once). `LOADERS_PY` overrides the Python interpreter; `M14_STEPS` (default `r,python,guard`) runs only the steps it names (`M14_STEPS=r`: the R loaders' comparisons alone, 48 GB for the 79,409-cell objects).
- [`m14_markers.sbatch`](m14_markers.sbatch) `<label> <profile> <object>...`, as an array (`--array=0-<n-1>`): K13 on the Seurat loader's object, one object per task, into `.../loaders/<label>/<profile>/markers/`. 4 GB for tier T; 32 GB for tier P (at most 9.8 GB used).
- [`m14_m17.sbatch`](m14_m17.sbatch) `<label> <profile> <object>...`: M17's comparison (`loader_compare.R --loaders seurat --files no --round-trip no`) under `/usr/bin/time -v`, one object after another, into `.../loaders/<label>/<profile>/m17/`.
- [`m14_tests.sbatch`](m14_tests.sbatch): installs the R loader into `.rlib/` and runs both packages' own tests (R: `loaders/R/scrustio/tests/scrustio_tests.R`; Python: pytest in `.envs/loaders-py`), with the `scrust` binary making their outputs; [`m14_cargo_tests.sbatch`](m14_cargo_tests.sbatch): `cargo test --workspace`, debug and release.
- [`m14_report.sh`](m14_report.sh) `<label> [k11|k13|m17|floor|notrebuilt|components]`, [`m14_manifest.sh`](m14_manifest.sh): the report's tables and the manifest's section (plain files; a login node is enough).

## Clustering on the fly and the singlets' re-clustering (M15)

Results: [`docs/validation/clustering.md`](../../docs/validation/clustering.md) (M15). Each Rust job takes a pinned copy of the binary as `SCRUST_BIN` (M15's in `data/doubletfinder/logs/bin/scrust-m15-<commit>`). The comparisons are [`../python/compare_runs.py`](../python/compare_runs.py) (two output directories, file by file, `summary.json` as JSON with its timings and command line aside) and [`../python/compare_saved_clustering.py`](../python/compare_saved_clustering.py) (a scrust clustering against a saved object's export, and the numbers its workflow job logged), run in `.envs/loaders-py`.

- [`m15_export.sbatch`](m15_export.sbatch), as an array (`--array=1-150%50`): the one-time exports of the 150 saved DoubletFinder objects' re-clustering (`export_clustering.R --level labels`, its counts linked to M7's export of the saved singlets and checked against the object), into `data/clustering/doubletfinder_<object>/` (the panel's name). Reads `.rds`; any CPU type; at most 11.4 GiB and a few minutes per object (48 GB asked).
- [`m15_panel.sbatch`](m15_panel.sbatch) `<label>`, as an array over [`../doubletfinder_panel.tsv`](../doubletfinder_panel.tsv) (`--array=1-150%50`), in the production profile on each workflow job's CPU type, as M7: five runs per object, each in a working directory of its own with the same relative paths (M7's command, then the two-command route's `scrust cluster --counts run/singlets`; clustering on the fly; the whole rule in one process with `--recluster`; `scrust cluster --counts` on the input alone), and the checks (Step 1 against M7's run; K12's labels, files, saved-output checks and logged numbers, and `clusters/` against `scrust cluster`'s output; the re-clustering's (a) and (b); the manifests, nested outputs included), into `data/doubletfinder/<object>/rust/<label>/production/` (`checks/`, `row.tsv`, `time_*.txt`). 8 CPUs and 32 GB; at most about 10 minutes per object.
- [`m15_recluster.sbatch`](m15_recluster.sbatch) `<label> portable|production`, as an array (`--array=1-10`: the five tier-T and five tier-P objects): the re-clustering in process against the two-command route, with and without the export, and both against the saved objects; clustering on the fly with both scores against `scrust cluster --counts --stats silhouette,purity`'s output and against the saved inputs; into `.../<label>/<profile>_recluster/`. The portable profile runs on any node (`--partition=shared`).
- [`m15_memory.sbatch`](m15_memory.sbatch) `<label> <repeats> <object>...`: peak RSS, wall, user and system time at `scrust doubletfinder`'s in-process hand-offs, repeated on one node, into `.../<label>/memory/memory.tsv`: clustering on the fly, settled at the hand-off and not, against the labels given; the whole rule in one process, settled before the re-clustering and not, against the two commands. The unsettled and extra-settled runs use the trial builds of [`m15_trial_bins.sh`](m15_trial_bins.sh) `<commit>` (`NOSETTLE_BIN`, `SETTLE2_BIN`): the commit's source with the one call removed or added, never shipped.
- [`m15_tests.sbatch`](m15_tests.sbatch) and [`m15_cargo_tests.sbatch`](m15_cargo_tests.sbatch): the loaders' own tests (with the nested outputs) and `cargo test --workspace`, debug and release, as M14's.
- [`m15_manifest.sh`](m15_manifest.sh) `<label> <cargo tests job> <loader tests job>`: the manifest's section; [`../python/report_m15.py`](../python/report_m15.py) `<label> [--tsv <file>]`: the report's tables (plain files; a login node is enough).

The benchmark's harness is in [`../benchmark/`](../benchmark/README.md) since M15 (`docs/benchmarks.md`).

## scDblFinder's reference data (M18)

Results: [`docs/validation/scdblfinder.md`](../../docs/validation/scdblfinder.md) (M18). Outputs in `data/scdblfinder/<object>/runs/<mode>-<profile>-c<cpus>/`.

- [`m18_scdblfinder.sbatch`](m18_scdblfinder.sbatch) `<portable|production> <direct|instrumented|inputcheck|sct_direct|sct_instrumented> <object>...`: the reference runs (`../R/reference_scdblfinder.R`, `../R/instrumented_scdblfinder.R`) and, on tier T, the input check (`../R/scdblfinder_input_check.R`, then the direct run on the workflow's test `.rds` as `rds_direct-*`) and the SCT route's runs (the call from before the fix, `sct_direct-*`, and instrumented, `sct_instrumented-*` with `stages/q0_input/`, M20). Checks the OpenBLAS kernel of the profile before running.
- [`m20_tier_p.sbatch`](m20_tier_p.sbatch) `<portable|production>`: the scdblfinder crate's tests in release, the ignored tier-P ones included (Q1-Q6 against the instrumented runs; Q4, and Q5 chained on it, under the profile's kernel; Q6 also at 8 threads against M18's replays). M20, M21, M22.
- [`m23_tiers.sbatch`](m23_tiers.sbatch) `<portable|production>`: `scrust scdblfinder` end to end on tiers T (both routes) and P (RNA route) against M18's direct runs of the profile (`scrust validate scdblfinder`: the files byte for byte, the result field by field) and the saved outputs, `--threads` 1 against 8 byte for byte, then the teacher-forced Q7/Q8 test on tier P. M23.
- [`m24_recluster.sbatch`](m24_recluster.sbatch) `<portable|production>` (with `--array=1-15` and `SCRUST_BIN=<copy>`): `scrust scdblfinder --recluster` on tiers T (both routes) and P (RNA route): (a) against the two-command route (`scrust scdblfinder`, then `scrust cluster --counts <out>/singlets`), with and without the export; (b) against the saved objects' re-clustering (`m24_export.sbatch`'s exports, M8's for the SCT route; on P the rerun's logged numbers); (c) without `--recluster`, against M23's runs; the peak memory against the two commands'. Into `data/scdblfinder/m24/<profile>/<object>_<route>/`. M24.
- [`m25_panel.sbatch`](m25_panel.sbatch) (with `--array=1-150%50` and `SCRUST_BIN=<copy>`): `scrust scdblfinder --recluster` on each of the rerun's 150 outputs, production profile: against the saved output (`scrust validate scdblfinder --saved`), the saved re-clustering and its logged numbers, the two-command route, and every manifest; into `data/scdblfinder/m25/<object>/`. [`m25_manifests.sbatch`](m25_manifests.sbatch) makes the manifests check again on the finished runs. M25.
- [`m18_submit.sh`](m18_submit.sh) `<profile> <mode> <cpus> <T|P|object>...`: submits it once per object with the memory and time of [`../scdblfinder_datasets.tsv`](../scdblfinder_datasets.tsv) (1.5 times for instrumented runs).
- [`m18_xgb_harness.sbatch`](m18_xgb_harness.sbatch) `build` (with `--cpus-per-task=8`), or `run <instrumented run dir>...`: builds the xgboost harness ([`../xgb_harness/build.sh`](../xgb_harness/build.sh)) into `data/scdblfinder/xgb_harness/build/`, or replays every training call of each instrumented run and compares it with R's (`../R/compare_xgb_harness.R`), into `<run>/harness/` (`HARNESS_TAG=harness-c8` with 8 CPUs: the same replay at 8 threads, `<run>/harness-c8/`).
- [`m18_compare.sh`](m18_compare.sh) `<T|P|object>...`: the comparisons of runs ([`../python/m18_compare_runs.py`](../python/m18_compare_runs.py)): instrumented against direct, the `.rds` route against the export, the two kernels (outputs, and stage by stage), 1 against 8 CPUs; into `data/scdblfinder/compare/m18/`. The trees of the two kernels up to the PCs' signs: [`../python/m18_tree_floor.py`](../python/m18_tree_floor.py). Plain files; a login node is enough.
- [`scdblfinder_panel.sh`](scdblfinder_panel.sh) `<snakemake log>...`: the full panel's table, [`../scdblfinder_panel.tsv`](../scdblfinder_panel.tsv), from the rerun's Snakemake logs, sacct and scontrol (an object submitted twice gets its last, completed job; the failed ones are listed). A login node is enough.
- [`m18_export.sbatch`](m18_export.sbatch) `rerun` (with `--array=1-150`), or `testref|prefix_sct <object>...`: the exports of saved outputs (`../R/export_scdblfinder.R`): the rerun's 150 (input, saved output and log from the panel's table), or tier T's test references after the fix (`testref`) and before it (`prefix_sct`); into `data/scdblfinder/<object>/export/<kind>/`.
- [`m24_export.sbatch`](m24_export.sbatch) `testref|rerun <object>...`: the exports of the saved scDblFinder objects' re-clustering of the singlets (`../R/export_clustering.R` at level `labels`, the singlets' counts reused from M18's exports): tier T's test references after the fix, or the rerun's outputs; into `data/clustering/scdblfinder_<kind>_<object>/`. M24; with `rerun` and `--array=1-150%50`, the whole panel, skipping the exports already made (M25).
- [`m18_prefix_sct.sh`](m18_prefix_sct.sh): tier T's scDblFinder test references from before the fix, from the pipeline repo's git history at `ea053fa` (read-only), into `data/scdblfinder/prefix_sct/`.
- [`../python/m18_saved_check.py`](../python/m18_saved_check.py): the checks against the saved outputs (the inputs' counts, the singlets' counts, the runs' singlets, doublets and messages, the SCT route), into `docs/validation/scdblfinder_m18_saved.tsv`. Plain files; a login node is enough.
- [`../python/m18_report.py`](../python/m18_report.py) and [`../python/m18_manifest.py`](../python/m18_manifest.py): the report's table (`docs/validation/scdblfinder_m18.tsv`) and the manifest's section (run its hashing through srun: it reads the extracted `.rds` files).

## emptyDrops' reference data (M27)

Results: [`docs/validation/emptydrops.md`](../../docs/validation/emptydrops.md) (M27). Outputs in `data/emptydrops/<object>/runs/<mode>-<profile>-c<cpus>/` and `data/emptydrops/<object>/export/`.

- [`m27_emptydrops.sbatch`](m27_emptydrops.sbatch) `<portable|production> <probe|direct|instrumented|export> [<object>...]`: P1 (`../R/probe_emptydrops.R`), the direct and instrumented runs on the objects' raw matrices (`../R/reference_emptydrops.R`, `../R/instrumented_emptydrops.R`), or the export of saved objects (`../R/export_emptydrops.R`; tier T from the pipeline's `tests/reference_outputs/`, the 30 from the rerun's `results/emptydrops/`). Checks the OpenBLAS kernel of the profile before running. The memory and time of [`../emptydrops_datasets.tsv`](../emptydrops_datasets.tsv) go on the sbatch line.
- [`m27_harness.sbatch`](m27_harness.sbatch) `<build dir> [<instrumented run dir>...]`: builds the Monte Carlo harness ([`../emptydrops_harness/build.sh`](../emptydrops_harness/build.sh)) if absent, then runs it on each instrumented run's `stages/` and compares its `n.above` with R's, into `<run>/harness/`.
- [`emptydrops_panel.sh`](emptydrops_panel.sh) `<snakemake log>...`: the full panel's table, [`../emptydrops_panel.tsv`](../emptydrops_panel.tsv), from the rerun's Snakemake log, the raw matrices' headers, the saved barcodes, sacct and scontrol. A login node is enough.
- [`../python/m27_compare.py`](../python/m27_compare.py), [`../python/m27_report.py`](../python/m27_report.py) and [`../python/m27_manifest.py`](../python/m27_manifest.py): the comparisons (against the saved `_filtered_matrix/` and objects, across kernels, instrumented against direct, the harness), the report's table (`docs/validation/emptydrops_m27.tsv`) and the manifest's section (run its hashing through srun).

## emptyDrops' primitives (M28)

- [`m28_cargo_tests.sbatch`](m28_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M15b's, into `data/emptydrops/m28/cargo_tests/<job id>/` (each test's outcome in `results.tsv`). Its R0 tests read M27's runs under `data/emptydrops/`.

## emptyDrops' deterministic stages (M29)

- [`m29_stages.sbatch`](m29_stages.sbatch): `crates/emptydrops/tests/m29_stages.rs` in a release build with tier P's ignored test included: R1, R2, R4 and R5 on tier T and the six tier-P objects, from each M27 instrumented run's raw matrix, into `data/emptydrops/m29/stages/<job id>/stages.txt`.
- [`m29_cargo_tests.sbatch`](m29_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M28's, into `data/emptydrops/m29/cargo_tests/<job id>/`.

## emptyDrops' Monte Carlo, the command and the library entry point (M30)

- [`m30_stages.sbatch`](m30_stages.sbatch): `crates/emptydrops/tests/m30_stages.rs` in a release build with tier P's ignored test included: R3 teacher-forced on tier T, and the whole call through `emptydrops::run::run` from each raw matrix on tier T and the six tier-P objects, against M27's instrumented run and both direct runs, into `data/emptydrops/m30/stages/<job id>/stages.txt`.
- [`m30_tiers.sbatch`](m30_tiers.sbatch): `scrust emptydrops` on the seven objects at `--threads 8` and `--threads 1` (the two outputs compared byte for byte), then `scrust validate emptydrops` against both direct runs and the workflow's saved `_filtered_matrix/`, into `data/emptydrops/m30/tiers/<job id>/` (`tiers.tsv`: one row per object, with time and peak RSS).
- [`m30_cargo_tests.sbatch`](m30_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M29's, into `data/emptydrops/m30/cargo_tests/<job id>/`.

## The called cells' clustering (M31)

- [`m31_cluster.sbatch`](m31_cluster.sbatch) (`--array=1-7`, `portable` or `production`): `scrust emptydrops --cluster` with and without `--cluster-export` on tier T and the six tier-P objects, against the two-command route (byte for byte), M27's direct R run of the same profile (the clustering and option A's parts), and the saved object (`export_emptydrops.R`'s `saved/`, with the numbers the job logged on P), into `data/emptydrops/m31/<profile>/<object>/`; peak memory of each route in `checks/memory.tsv`. The first round, before the allocator was settled at the hand-off, is kept in `data/emptydrops/m31/run1/`.
- [`m14_tests.sbatch`](m14_tests.sbatch): the loaders' tests, with M31's (the logcounts and size factors against scuttle's own `logNormCounts()`).
- [`m31_cargo_tests.sbatch`](m31_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M30's, into `data/emptydrops/m31/cargo_tests/<job id>/`.

## emptyDrops' full panel and guide (M32)

- [`m32_panel.sbatch`](m32_panel.sbatch) (with `--array=1-30` and `SCRUST_BIN=<copy>`): `scrust emptydrops --cluster --cluster-export` on each of the rerun's 30 outputs (`validation/emptydrops_panel.tsv`), production profile, from the raw matrix read in place: `cells/` against the saved `_emptydrops_filtered_matrix/` (`scrust validate emptydrops --saved`), the two-command route (byte for byte), the saved object's clustering with its logged numbers and option A's parts, and every manifest; into `data/emptydrops/m32/panel/<sample>/`. `validation/python/m32_summary.py` summarises the runs.
- [`m14b_runs.sbatch`](m14b_runs.sbatch) and [`m14b_examples.sbatch`](m14b_examples.sbatch): the guide's runs and examples, now with `scrust emptydrops` on the test raw matrix (`raw/`) and its in-process route against the two commands.
- The benchmark's runs are `validation/benchmark/`'s (`run_r.sbatch` and `run_rust.sbatch`, tool `emptydrops`).

## decontX's reference data (M33)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M33). Outputs in `data/decontx/<run>/runs/<mode>-<profile>-c<cpus>/` and `data/decontx/<run>/export/`.

- [`m33_decontx.sbatch`](m33_decontx.sbatch) `<portable|production> <probe|direct|own|instrumented|instrumented-own|direct-nobg|instrumented-nobg|umap-cost|export> [<run>...]`: the probes (`../R/probe_decontx.R`), the direct runs with the base object's clusters and the chain, and with `z = NULL` (`../R/reference_decontx.R`), the direct and instrumented runs with `background = NULL` (M35: `--background none`, no chain; the reference of `scrust decontx` without `--raw`), the instrumented runs (`../R/instrumented_decontx.R`), the UMAP's cost (`../R/umap_cost_decontx.R`), or the export of a saved object and its base object's labels (`../R/export_decontx.R`; tier T from the pipeline's `tests/reference_outputs/`, P and F from the rerun's `results/`). Runs are named `<arm>_<sample>` ([`../decontx_datasets.tsv`](../decontx_datasets.tsv), then [`../decontx_panel.tsv`](../decontx_panel.tsv)).
- [`decontx_panel.sh`](decontx_panel.sh) `<snakemake log>...`: the full panel's table, [`../decontx_panel.tsv`](../decontx_panel.tsv), from the rerun's Snakemake log, the matrices' headers, the decontX logs' dropped cells, sacct and scontrol, and (once the exports exist) the base objects' cluster counts. A login node is enough.
- [`../python/m33_compare.py`](../python/m33_compare.py) (`<run>...`, or `--panel`), [`../python/m33_report.py`](../python/m33_report.py) and [`../python/m33_manifest.py`](../python/m33_manifest.py): the comparisons (against the saved counts and clustering and the base labels, across kernels, instrumented against direct; the 60 exports), the report's table (`docs/validation/decontx_m33.tsv`) and the manifest's section (run them on a compute node: they read the decompressed matrices).

## decontX's primitives (M34)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M34).

- [`m34_vectors.sbatch`](m34_vectors.sbatch): [`../R/x0_vectors.R`](../R/x0_vectors.R) on a compute node (it compiles Rcpp's sugar with `Rcpp::cppFunction`), into `tests/fixtures/rcompat/x0_*.tsv`; the build directory and the log in `data/decontx/x0/`.
- [`m34_cargo_tests.sbatch`](m34_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M31's, into `data/decontx/m34/cargo_tests/<job id>/` (each test's outcome in `results.tsv`). Its X0 test on R's runs (`crates/rcompat/tests/x0_decontx.rs`) reads M33's instrumented runs under `data/decontx/`.

## decontX's EM, the command and the library entry point (M35)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M35).

- [`m35_x123.sbatch`](m35_x123.sbatch): X1-X3 (`crates/decontx/tests/x123_decontx.rs`) on all twenty instrumented runs (M33's twelve and the eight without a background), tiers T and P (`SCRUST_X123_RUNS=all`; `cargo test` alone checks tier T's four), in release; the log in `data/decontx/logs/m35/`.
- [`m35_tiers.sbatch`](m35_tiers.sbatch): `scrust decontx` on tiers T and P (eight runs) with the base objects' labels, at 8 and at 1 thread, validated against M33's direct runs in both profiles and against the saved objects' RNA counts, with each output's manifest; into `data/decontx/m35/tiers/<job id>/` (`tiers.tsv`: one row per run).
- [`m35_cargo_tests.sbatch`](m35_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M34's, into `data/decontx/m35/cargo_tests/<job id>/`.

## decontX's clustering chain (M36)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M36).

- [`m36_cluster.sbatch`](m36_cluster.sbatch) `portable|production` (`--array=1-8`: tier T's two runs, then tier P's six): `scrust decontx --cluster [--cluster-export]` against the two-command route (`scrust decontx`, then `scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt [--export]`), clustering on the fly against the run given the base labels and against `scrust cluster --counts <counts> --percent-mt --stats none`, `decontaminated_clusters/` against M33's direct runs' `cluster/` and the saved objects, `clusters/` against the base labels, and each route's peak RSS; into `data/decontx/m36/<profile>/<run>/`.
- [`m36_cargo_tests.sbatch`](m36_cargo_tests.sbatch): `cargo test --workspace`, debug and release, into `data/decontx/m36/cargo_tests/<job id>/`.

## decontX's UMAP (M37)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M37).

- [`m37_stages.sbatch`](m37_stages.sbatch): every stage of decontX's UMAP teacher-forced, and the UMAP end to end, on the eight instrumented runs with `z` given (`crates/decontx/tests/umap_stages.rs`, `SCRUST_UMAP_RUNS=all`), under the dumps' kernel; the log in `data/decontx/logs/m37/`.
- [`m37_tiers.sbatch`](m37_tiers.sbatch) `portable|production` (`--array=1-8`): `scrust decontx --umap` against M33's direct run of the same profile, every file and `umap.tsv` included; into `data/decontx/m37/<profile>/<run>/`.
- [`m37_cargo_tests.sbatch`](m37_cargo_tests.sbatch): `cargo test --workspace`, debug and release, into `data/decontx/m37/cargo_tests/<job id>/`.

## decontX's own clustering (M38)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M38).

- [`m33_decontx.sbatch`](m33_decontx.sbatch) `<profile> own-kmeans <run>`: R's `decontX(z = NULL, dbscanEps = 1e-6)`, which reaches decontX's `kmeans` fallback and stops ("argument is not a matrix"); the job fails by design, and its log (in `data/decontx/logs/m38/`) is the reference of the port's stop.
- [`m38_tiers.sbatch`](m38_tiers.sbatch) `portable|production` (`--array=1-4`): `scrust decontx --own-clusters` against M33's run of `decontX(z = NULL)` of the same profile, every file, `umap.tsv` and the clusters included; into `data/decontx/m38/<profile>/<run>/`. `SCRUST_BIN` names a copy of the binary, so a concurrent build cannot replace it.
- [`m38_cargo_tests.sbatch`](m38_cargo_tests.sbatch): `cargo test --workspace`, debug and release, into `data/decontx/m38/cargo_tests/<job id>/`.

## decontX's full panel and guide (M39)

Results: [`docs/validation/decontx.md`](../../docs/validation/decontx.md) (M39). The guide's runs are `m14b_runs.sbatch` and `m14b_examples.sbatch` (label `m39-88316f3`), with `validation/docs/runs.sh`'s decontX lines.

- [`m39_panel.sbatch`](m39_panel.sbatch) (with `--array=1-60` and `SCRUST_BIN=<copy>`): `scrust decontx --cluster --cluster-export` on each of the rerun's 60 outputs (`validation/decontx_panel.tsv`), production profile, the filtered and raw matrices read in place with the base object's labels: `decontaminated/` against the saved object's RNA counts (`scrust validate decontx --saved`), the two-command route (byte for byte), the saved object's clustering with its logged numbers, clustering on the fly (the base labels, and the same decontX files), and every manifest; into `data/decontx/m39/panel/<run>/`. `validation/python/m39_summary.py` summarises the runs.


## SoupX's reference data (M41)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M41). Outputs in `data/soupx/<run>/runs/<mode>-<profile>-c<cpus>/` and `data/soupx/<run>/export/`; logs in `data/soupx/logs/m41/`.

- [`m41_soupx.sbatch`](m41_soupx.sbatch) `<portable|production> <probe|direct|force|cells|instrumented|export> [<run>...]`: the probes (`../R/probe_soupx.R`), the direct runs of `soupx.R`'s calls with the chain (`../R/reference_soupx.R`), the `forceAccept` fallback (`force`: `contaminationRange = c(0.6, 0.8)`) and the cell-level subtraction (`cells`: `adjustCounts(clusters = FALSE)`), the instrumented runs (`../R/instrumented_soupx.R`: every stage through `trace()`, SoupX's GPL-2 code called, not copied; every `alloc` call in full on tier T, as digests on P), or the export of a saved object (`../R/export_soupx.R`; its base object checked against M33's export of the same labels). Runs are named `<arm>_<sample>` ([`../soupx_datasets.tsv`](../soupx_datasets.tsv), then [`../soupx_panel.tsv`](../soupx_panel.tsv)); give tier P's runs the table's memory and time (`--mem`, `--time`; the instrumented runs twice the memory and 4 hours).
- [`soupx_panel.sh`](soupx_panel.sh) `<snakemake log>...`: the full panel's table, [`../soupx_panel.tsv`](../soupx_panel.tsv), from the rerun's Snakemake log (the rules `soupx` and `soupx_emptydrops`), the matrices' headers, the SoupX logs' markers, estimates, `rho` and warnings, sacct and scontrol, and M33's base objects' cluster counts. A login node is enough.
- [`../python/m41_compare.py`](../python/m41_compare.py) (`<run>...`, or `--panel`) and [`../python/m41_manifest.py`](../python/m41_manifest.py): the comparisons (against the saved counts and clustering and the base labels, across kernels, instrumented against direct, the collation probe; the 60 exports) and the manifest's section (run them on a compute node: they read the decompressed matrices).

## SoupX's primitives, S0 (M42)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M42).

- [`m42_vectors.sbatch`](m42_vectors.sbatch): `../R/s0_vectors.R`, R's vectors for `crates/nmath`'s S0 functions into `tests/fixtures/nmath/s0_*` (then `gzip -9n`), and R's `levels(factor())` of every run's feature names into `data/soupx/s0/collation/`, under `LC_COLLATE` en_US.UTF-8 (R compares through ICU 78.3). Reads no `.rds`.
- [`m42_cargo_tests.sbatch`](m42_cargo_tests.sbatch): `cargo test --workspace`, debug and release, with `SCRUST_S0_RUNS=all` (the S0 tests on M41's instrumented runs and on the 62 runs' collation must find their data); into `data/m42/cargo_tests/<job id>/`.
- [`../python/m42_manifest.py`](../python/m42_manifest.py): the manifest's M42 section.

## SoupX's S1–S2 (M43)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M43).

- [`m43_cargo_tests.sbatch`](m43_cargo_tests.sbatch): `cargo test --workspace`, debug and release, with `SCRUST_S0_RUNS=all SCRUST_S12_RUNS=all` (S1–S2 on M41's instrumented and `forceAccept` runs, reading the raw matrices; give it `--mem=64G`); into `data/m43/cargo_tests/<job id>/`.
- [`../python/m43_manifest.py`](../python/m43_manifest.py): the manifest's M43 section.

## SoupX's S3 and scrust-soupx (M44)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M44).

- [`m44_tiers.sbatch`](m44_tiers.sbatch) (`--array=1-10`, `SCRUST_SOUPX_BIN=<pinned copy>`; `--mem=96G` covers every run): `scrust-soupx` on tiers T and P at 8 and 1 threads, `scrust-soupx validate` against M41's direct runs and the saved counts; into `data/soupx/m44/tiers/<run>/`.
- [`m44_cargo_tests.sbatch`](m44_cargo_tests.sbatch): `cargo test --workspace`, debug and release, with `SCRUST_S0_RUNS=all SCRUST_S12_RUNS=all` (S3 reads the raw matrices; give it `--mem=96G`); into `data/m44/cargo_tests/<job id>/`.
- [`../python/m44_manifest.py`](../python/m44_manifest.py): the manifest's M44 section.

## scrust-soupx's clustering chain (M45)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M45).

- [`m45_cluster.sbatch`](m45_cluster.sbatch) (`--array=1-10`, `portable` or `production`; `SCRUST_SOUPX_BIN` and `SCRUST_BIN`, pinned copies of both programs): `scrust-soupx` with clustering on the fly and `--cluster` (with and without `--cluster-export`) against the two-command route, M41's direct R runs of the profile, the saved objects and the base labels; into `data/soupx/m45/<profile>/<run>/`.
- [`m45_cargo_tests.sbatch`](m45_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M44's; into `data/m45/cargo_tests/<job id>/`.
- [`../python/m45_manifest.py`](../python/m45_manifest.py): the manifest's M45 section.

## SoupX's full panel, benchmark and guide (M46)

Results: [`docs/validation/soupx.md`](../../docs/validation/soupx.md) (M46). The guide's runs are `m14b_runs.sbatch` and `m14b_examples.sbatch` (label `m46-18403aa`; `m14b_runs.sbatch` now also takes `SCRUST_SOUPX_BIN` and puts `scrust-soupx` on `PATH`), with `validation/docs/runs.sh`'s SoupX lines.

- [`m46_panel.sbatch`](m46_panel.sbatch) (`--array=1-60`; `SCRUST_SOUPX_BIN` and `SCRUST_BIN`, pinned copies of both programs): `scrust-soupx --cluster --cluster-export` on the 60 outputs of the workflow's rerun, production profile, in process, as the two commands and clustering on the fly; against the saved objects' counts and clustering and the base labels; into `data/soupx/m46/panel/<run>/`.
- [`m46_cargo_tests.sbatch`](m46_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M45's; into `data/m46/cargo_tests/<job id>/`.
- [`../python/m46_summary.py`](../python/m46_summary.py): the panel's summary and [`docs/validation/soupx_m46.tsv`](../../docs/validation/soupx_m46.tsv).
- [`../python/m46_manifest.py`](../python/m46_manifest.py): the manifest's M46 section.

## CellBender's planning (M47)

Results: [`docs/validation/cellbender.md`](../../docs/validation/cellbender.md) (M47); the plan is docs/PLAN.md Part H.

- [`m47_cpu_probe.sbatch`](m47_cpu_probe.sbatch) (`--array=1-3`): CellBender 0.3.2 itself, from the workflow's pinned image, on CPU (32 threads, 10 epochs) on three samples, timed against the GPU's epochs in the production logs; into `data/cellbender/m47/probe/<sample>/`. Not a reference run.
- [`../python/m47_manifest.py`](../python/m47_manifest.py): the manifest's M47 section.

## CellBender's reference data, the floor and the speed probe (M48)

Results: [`docs/validation/cellbender.md`](../../docs/validation/cellbender.md) (M48). The samples (tier T and tier P), their inputs and the learning rate of each kept run are in [`m48_samples.sh`](m48_samples.sh), which the scripts source.

- [`../python/m48_panel.py`](../python/m48_panel.py): [`validation/cellbender_panel.tsv`](../cellbender_panel.tsv), the 30 samples of the workflow's CellBender arm from its adaptive status files and kept runs' logs (read only).
- [`m48_gpu_runs.sbatch`](m48_gpu_runs.sbatch) (`--array=0-62`, nine samples x seven variants; ghirsutum2's tasks 42-48 with a longer time): the reference runs on the gpu partition, in the workflow's pinned image, with its resources: `prod` (the production command again), `inst` (through [`../python/cellbender_launch.py`](../python/cellbender_launch.py) with `CB_DUMP`: CellBender's own code, wrapped in memory to dump its intermediate state), `seed1`-`seed5` (the launcher with `CB_SEED`); into `data/cellbender/m48/runs/<sample>/<variant>/`.
- [`m48_cpu_runs.sbatch`](m48_cpu_runs.sbatch) (`--array=0,1,2,3,4,5,8`): CellBender's own CPU path (seed 1234, 32 threads) on T and six P samples (H-5); into `data/cellbender/m48/runs/<sample>/cpu/`.
- [`m48_floor.sbatch`](m48_floor.sbatch): [`../python/m48_floor.py`](../python/m48_floor.py), every run and the workflow's kept run against `prod`; into `data/cellbender/m48/floor/`.
- [`m48_h5.sbatch`](m48_h5.sbatch): `crates/hdf5io`'s reader of Cell Ranger's `.h5` against the Matrix Market directory beside it, for the 30 inputs.
- [`m48_p4.sbatch`](m48_p4.sbatch) and [`m48_p4_threads.sbatch`](m48_p4_threads.sbatch): P4, the speed probe (`crates/cellbender/examples/p4.rs`), on 32 Sapphire Rapids cores, and its threads (OpenBLAS's and its own) set apart; into `data/cellbender/m48/p4/`.
- [`m48_cargo_tests.sbatch`](m48_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M46's; into `data/m48/cargo_tests/<job id>/`.
- [`m48_manifest.sbatch`](m48_manifest.sbatch): [`../python/m48_manifest.py`](../python/m48_manifest.py), the manifest's M48 section (it hashes the runs).

## CellBender's reading, priors, trimming, streams and initial weights (M49)

Results: [`docs/validation/cellbender.md`](../../docs/validation/cellbender.md) (M49).

- [`m49_check.sbatch`](m49_check.sbatch): `crates/cellbender/examples/m49_check.rs` on T and the eight P samples against the instrumented runs' dumps (M48), and on the 30 panel samples against the kept runs' `.h5` and logs ([`../cellbender_panel.tsv`](../cellbender_panel.tsv)); into `data/cellbender/m49/check/checks_<job id>.tsv`.
- [`m49_vectors.sbatch`](m49_vectors.sbatch): numpy 1.21.6's own outputs in CellBender's image, from [`../python/m49_npmath_vectors.py`](../python/m49_npmath_vectors.py) (`np.log`, `np.exp`) and [`../python/m49_npsort_vectors.py`](../python/m49_npsort_vectors.py) (`np.argsort`, `np.sort`); into `data/cellbender/m49/npmath/` and `npsort/`, which `crates/cellbender/tests/npmath.rs` and `npsort.rs` read (`--ignored`).
- [`m49_cargo_tests.sbatch`](m49_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M48's; into `data/m49/cargo_tests/<job id>/`.
- [`../python/m49_manifest.py`](../python/m49_manifest.py): the manifest's M49 section.

## CellBender's estimator, outputs and count data out (M50)

Results: [`docs/validation/cellbender.md`](../../docs/validation/cellbender.md) (M50).

- [`m50_check.sbatch`](m50_check.sbatch): `crates/cellbender/examples/m50_check.rs`. It writes CellBender's outputs and count data out from each run's posterior and compares them with the run's own files:
  - T and the eight P samples against the instrumented runs (M48), with their dumped noise targets;
  - the 30 panel samples against the kept runs ([`../cellbender_panel.tsv`](../cellbender_panel.tsv));
  - both tiers against the workflow's `cellbendercells/` where it exists;
  - results go to `data/cellbender/m50/check/checks_<job id>.tsv`.
- [`m50_cargo_tests.sbatch`](m50_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M49's; into `data/m50/cargo_tests/<job id>/`.
- [`../python/m50_manifest.py`](../python/m50_manifest.py): the manifest's M50 section.

## CellBender's model, gradients and training (M51)

Results: [`docs/validation/cellbender.md`](../../docs/validation/cellbender.md) (M51).

- [`m51_onebatch.sbatch`](m51_onebatch.sbatch): CellBender's one-batch reference runs in its image, CPU only, from [`../python/m51_onebatch.py`](../python/m51_onebatch.py). They cover T and the eight P samples at the initial point, epoch 10 and epoch 150, in float32 (draws recorded, then replayed) and float64 (replayed). Output goes to `data/cellbender/m51/onebatch/<sample>/`.
- [`m51_check.sbatch`](m51_check.sbatch): `crates/cellbender/examples/m51_onebatch.rs` on those batches. It writes the graded table to `data/cellbender/m51/check/onebatch_<job id>.tsv` and the exact checks to its log (learning rates, initial parameters, the first step).
- [`m51_train.sbatch`](m51_train.sbatch): `crates/cellbender/examples/m51_train.rs`. It trains T and the P samples on 32 threads, then grades them against the floor with [`../python/m51_grade.py`](../python/m51_grade.py). Output goes to `data/cellbender/m51/train/<sample>/`.
- [`m51_threads.sbatch`](m51_threads.sbatch): the same training at different thread counts, compared file by file. Output goes to `data/cellbender/m51/threads/<job id>/`.
- [`m51_cargo_tests.sbatch`](m51_cargo_tests.sbatch): `cargo test --workspace`, debug and release, as M50's; into `data/m51/cargo_tests/<job id>/`.
- [`../python/m51_manifest.py`](../python/m51_manifest.py): the manifest's M51 section.
