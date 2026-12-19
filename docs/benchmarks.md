# R vs Rust: benchmarks

This page compares each Rust port with the workflow's R step it replaces. It reports CPU time, peak memory, the share of each that goes to reading and writing files, and the size of the input.

It grows with the ports. Each new tool adds its rows, with the same method and columns, and the findings are updated (docs/PLAN.md, A7's cycle, step 6).

**Last updated:** 2026-12-19. The first benchmark covers DoubletFinder (Step 1) and the clustering chain (M11–M13). M15 added DoubletFinder clustering its own input, and its whole rule in one process. M15b added the chain with SCTransform's `vars.to.regress`. M26 added scDblFinder (Step 3), alone and its whole rule. On 2026-12-10, scDblFinder alone again, with xgboost's training on `--threads`. M32 added emptyDrops (Step 4), alone and its whole rule. M39 added decontX (Step 5), alone, with its UMAP, and its whole rule. M40 re-measured decontX's and emptyDrops' Rust runs with the writer's worker pool and the streamed raw matrix. M46 added SoupX (Step 6), alone and its whole rule, in two commands and in one.

## Findings (2026-11-19; scDblFinder 2026-12-09 and 2026-12-10; emptyDrops 2026-12-12; decontX 2026-12-16; M40 2026-12-17; SoupX 2026-12-19)

- **CPU time:** at one thread, Rust uses 2.1–7.1× less CPU time than R:
  - the clustering chain: 2.6–7.1× without `--export`, 2.1–4.6× with it;
  - DoubletFinder alone: 2.9–3.6×;
  - the whole DoubletFinder rule: 2.7–3.0×.
- **Peak memory:** Rust uses 8–40× less. R peaks at 3.1–153 GiB, Rust at 0.15–4.5 GiB.
- **Elapsed time:** at 32 threads Rust finishes 11–30× sooner than R. It uses only 3–20% more CPU time than at one thread.
- **R's file I/O:**
  - In the clustering rules, reading and writing take 21–64% of R's CPU time. Most of it is `saveRDS`, which compresses the whole Seurat object on one CPU.
  - DoubletFinder is compute-bound: I/O takes 1–2% of its CPU time.
  - I/O does not drive R's memory. Its peak comes from SCTransform and RunPCA, or from DoubletFinder's final run and parameter sweep.
- **Rust's file I/O:**
  - Without `--export`, reading and writing take 5–18% of Rust's CPU time.
  - With `--export`, they take 13–53%, mostly writing the corrected counts as gzipped text.
  - Reading the counts sets much of Rust's small peak: 35–81% of it is reached by the end of reading.
- **Fixed in M40:** at 32 threads, Rust's parallel `.mtx.gz` writer spent 8–22 s of kernel (system) CPU time on the large objects, against at most 2 s at one thread. M40's worker pool brings it to at most 8 s on the largest runs measured since, against up to 1,765 s ([below](#m40-the-writers-pool-and-streamed-reading)). The clustering chain's and DoubletFinder's rows above are not re-measured.
- **Clustering on the fly (M15):** `scrust doubletfinder` without labels adds the clustering's CPU time (1.13–1.64× the run given the labels, at one thread) and no memory: its peak stays DoubletFinder's.
- **The whole DoubletFinder rule in one process (M15):**
  - It takes the same CPU time and peak as the two commands at one thread (0.98–1.04× the CPU time).
  - The hand-off saves the second command's start and its reading of `singlets/`. That is under 2% of the rule, within the spread of DoubletFinder's own runs.
  - At 32 threads it finishes 3–12% sooner.
  - Against R's whole rule: 2.7–3.0× less CPU time, 9–38× less memory.
- **scDblFinder (M26):** against `scdblfinder.R` as the workflow's rerun ran it:
  - **scDblFinder alone:** 1.3–4.9× less CPU time than R at one thread, and 3.6–9.7× less memory.
  - **The whole rule** (scDblFinder, then the singlets' re-clustering), in one process: 1.7–4.2× less CPU time at one thread, 1.6–4.1× at 32 threads; 2.4–9.0× sooner at 32 threads; 7.4–31× less memory. R peaks at 2.9–75 GiB, Rust at 0.17–2.9 GiB.
  - **Where Rust's time goes:** xgboost's training, 39–79% of `scrust scdblfinder`'s CPU time at one thread (210 of 265 s on soupx_emptydrops_4500871lane), 90–92% of it in ColMaker's split search. In M26's binary it ran on one thread at any `--threads`, so at 32 threads `scrust scdblfinder` alone finished only 1.5–6.5× sooner than R.
  - **xgboost's training on `--threads` (2026-12-10):** the training now splits across the threads only work whose result does not depend on the split (the five CV folds at once, the split search by feature, the rows), with `--xgb-threads 1`'s sums and every output unchanged. At 32 threads the training takes 3.1–13× less wall time, and `scrust scdblfinder` alone finishes 2.0–6.7× sooner than with M26's binary on the same node, so 5.4–13× sooner than R. At one thread nothing changes (0.99–1.04× the wall time). [Below](#scdblfinder-xgboosts-training-on---threads-2026-12-10).
  - **In one process** the whole rule takes the two commands' CPU time and peak (0.96–0.99× the CPU, 1.0–1.1× the peak), as DoubletFinder's did.
- **emptyDrops (M32):** against `emptydrops.R` as the workflow's rerun of 2026-12-03 ran it ([below](#emptydrops-m32)):
  - **emptyDrops alone:** 1.6–6.6× less CPU time than R at one thread, and 3.1–6.1× less memory; 4.8–17× sooner at 32 threads.
  - **The whole rule** (emptyDrops, `logNormCounts`, then the called cells' clustering), in one process: 1.8–3.6× less CPU time at one thread, 3.8–18× less memory, and 6.4–14× sooner at 32 threads. R peaks at 3.2–61 GiB, Rust at 0.24–4.5 GiB.
  - **In one process** the whole rule takes the two commands' CPU time (0.90–1.03×) and peak (1.0–1.04×).
- **decontX (M39):** against `decontx.R` as the workflow ran it at `eafeafe` ([below](#decontx-m39)):
  - **decontX alone:** 1.2–4.8× less CPU time than R at one thread, and 2.6–6.3× less memory; 3.5–8.5× sooner at 32 threads. R's decontX always computes its own UMAP; with `--umap`, Rust takes 1.0–2.7× less CPU time.
  - **The whole rule** (decontX, then the decontaminated counts' clustering), in one process: 1.4–3.7× less CPU time at one thread, 3.4–24× less memory, and 4.2–9.5× sooner at 32 threads. R peaks at 2.9–62 GiB, Rust at 0.28–5.2 GiB.
  - **In one process** the whole rule takes the two commands' CPU time (0.96–1.01×) and peak (1.0×).
  - **Writing and the raw matrix (M40):** writing took 48–71% of `scrust decontx`'s wall time at one thread (95–160 s on the four largest objects), almost all of it the unrounded counts as gzipped `%.17g` text, and on amellifera reading the raw matrix whole set Rust's peak. M40 streams the raw matrix: decontX's peak falls 1.4–3.6× (5.17 → 2.30 GiB on amellifera). Writing takes 7–14% less time at one thread (five of six objects) and 4–6× less at 32 threads; at one thread it is bound by the encoder, whose bytes must not change ([below](#m40-the-writers-pool-and-streamed-reading)).
- **SoupX (M46):** against `soupx.R` as the workflow ran it at `eafeafe` ([below](#soupx-m46)):
  - **SoupX alone:** 1.6–3.9× less CPU time than R at one thread, and 3.7–8.3× less memory; 7.5–11× sooner at 32 threads.
  - **The whole rule** (SoupX, then the corrected counts' clustering), in one command: 1.7–3.1× less CPU time at one thread, 5.2–20× less memory, and 8.4–11× sooner at 32 threads. R peaks at 2.8–62 GiB, Rust at 0.23–3.7 GiB.
  - **In one command** (`scrust-soupx --cluster`, which runs `scrust cluster` as a separate program) the whole rule takes the two commands' CPU time (0.99–1.02×) and peak (1.0×).
  - **Where Rust's time goes:** at one thread, writing takes 65–83% of `scrust-soupx`'s wall time (5.6–147 s), most of it `corrected_unrounded/` as gzipped `%.17g` text, as for decontX. At 32 threads the writer's pool brings it to 0.6–5.9 s, and `scrust-soupx` finishes 2.5–4.8× sooner than at one thread for 1.00–1.01× its CPU time.
- **The chain with `vars.to.regress` (M15b):** against R's scripts as they ran with the regression, Rust takes 2.7–6.7× less CPU time at one thread (2.1–3.7× with `--export`), 8.8–44× less memory, and finishes 14–20× sooner at 32 threads. The regression costs Rust nothing measurable (0.98–1.01× on the same node) and raises R's peak by up to 12%.

## Method

- **R** runs copies of the workflow's own scripts, with phase-marker lines added and nothing else changed (checked byte for byte; sources at pipeline commit `ea053fa`; for M15b's rows, at `8d34de1^`, when they still regressed `percent.mt`; for M26's, `scdblfinder.R` and its two helpers at `eafeafe`, as the workflow's rerun after its fix ran them; for M32's, `emptydrops.R` and its two helpers at `eafeafe`, as the rerun of 2026-12-03 ran them; for M39's, `decontx.R` and its two helpers at `eafeafe`; for M46's, `soupx.R` and its two helpers at `eafeafe`).
  - It runs as the workflow's jobs do: 1 CPU, the six `*_NUM_THREADS` set to 1, the production R env, seed 12345, the production inputs.
  - Steps not yet ported are timed but left out of the comparison: RunUMAP (SoupX until M46; emptyDrops with `logNormCounts` and `as.Seurat` until M32). Their cost is in the [last table](#workflow-steps-not-yet-ported).
- **Rust** runs `scrust` (binary built from `b6f6e4e`; M15's rows, `8ab8fc8` and `49e8be7`, [below](#doubletfinder-clustering-its-own-input-and-the-whole-rule-in-one-process-m15); M15b's, `25fe846`, [below](#the-chain-with-sctransforms-varstoregress-m15b); M26's, `a92100a`, [below](#scdblfinder-m26); xgboost's training on `--threads`, `436f7fd` against `a92100a`, [below](#scdblfinder-xgboosts-training-on---threads-2026-12-10); M32's, `7a78e77`, [below](#emptydrops-m32); M39's, `88316f3`, [below](#decontx-m39); M46's, `scrust-soupx` and `scrust` from `18403aa`, [below](#soupx-m46)) in the production profile, at `--threads 1` and `--threads 32`.
- **Repeats and nodes:** each case runs 3 times, and the tables give the median. All runs are on Xeon Platinum 8480CL nodes of the `sapphire` partition.
  - Inputs are evicted from the page cache before each run, so every read is cold.
  - Most R runs shared a node with other benchmark runs, as the workflow's 1-CPU jobs do. Repeats vary by up to 25% in CPU time for R and 13% for Rust.
- **Checks:** every run was checked before it was counted.
  - Every Rust output is byte-identical to the reference runs.
  - Every R run reproduces the workflow's number of clusters, and its `.rds` is within 10 bytes of the workflow's saved one (M46's within 12). M15b's R runs, which have no saved object, reproduce the clusters and cluster ids of M15b's R reference runs of the same chain. M26's R runs also reproduce scDblFinder's messages in the rerun's job log, line for line (so its doublets), and their `.rds` is within 3 bytes of the rerun's. M46's R runs reproduce SoupX's messages in the rerun's job log (markers, estimates, rho, the expansion), line for line.
  - `checks.tsv`'s rows of the earlier runs are kept as they were made: the workflow's rerun has since rewritten the saved objects their `.rds` sizes were compared with.
- **The harness** is in [`validation/benchmark/`](../validation/benchmark/README.md) (since M15): the sampler `procmon.py`, the R script copies, the jobs (`run_r.sbatch`, `run_rust.sbatch`, with the binary as `SCRUST_BIN`), and the analysis and report scripts. Moved from `data/benchmarks/scripts/` and run again over the first benchmark's runs, it gives the first tables, `checks.tsv` and `benchmark.md`'s tables byte for byte (the notes `report.py` appends are now the harness's README); the copy in `data/benchmarks/scripts/` is kept as it ran.
- **Data** are in `data/benchmarks/`, which is not in git:
  - `benchmark.md`: the full tables, with ranges, the read and write parts and the 32-thread columns;
  - `benchmark_table.tsv`, `benchmark_runs.tsv` and `benchmark_kinds.tsv`: the numbers;
  - `checks.tsv`: the checks (M46's SoupX rows in `checks_soupx.tsv`);
  - `runs/`: every run's records, and `bin/`: the binaries.

## How to read the tables

| Column | Meaning |
|---|---|
| **input cells** | The cells entering the chain, or in the DoubletFinder object. |
| **CPU s** | CPU seconds: processor time, user plus system, summed over all threads and child processes. At one thread it is close to the elapsed time. |
| **peak GiB** | The most memory (resident RAM) the run held at any moment. For R, it is the largest of the per-phase peaks, which are reset at each phase through `/proc/self/clear_refs`. For Rust, it is `ru_maxrss`. |
| **I/O: % CPU** | The share of CPU time spent reading the inputs plus writing the outputs. R writes with `saveRDS` and the cluster-id files. Rust writes its output files and the manifest, which re-reads every output to compute its checksum. R's startup (loading packages) counts in the total but not in the I/O share. |
| **I/O: % of peak** | How much of the peak memory was already in use when reading finished: the memory due to loading the data. For R this includes R and its packages (0.4–0.7 GiB). Writing adds little at one thread, usually under 1% of the peak and at most 6% (Rust, the smallest object), so it is not shown. |
| **Rust with `--export`** | The same run, also writing the export the loaders read: a copy of `counts/`, the corrected counts and their log1p as gzipped text, the residuals as `scale_data.npy`, and the model tables. |
| **R ÷ Rust** | The ratio of the medians, against Rust at one thread without `--export`. |

### Clustering chain (SCTransform → PCA → neighbours → clusters → silhouette and purity)

R runs on 1 CPU, Rust on 1 thread.

| object | input cells | R: CPU s / peak GiB | R I/O: % CPU · % of peak | Rust: CPU s / peak GiB | Rust I/O: % CPU · % of peak | Rust with `--export`: CPU s / peak GiB · I/O % CPU | R ÷ Rust: CPU · peak |
|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 3,108 | 61 / 3.05 | 35 · 35 | 10.3 / 0.15 | 8 · 58 | 13.3 / 0.16 · 21 | 5.9× · 20× |
| soupx_tenx_10xmousebrain | 11,831 | 255 / 12.1 | 64 · 36 | 35.9 / 1.44 | 18 · 80 | 76.0 / 1.44 · 53 | 7.1× · 8.4× |
| filtered_seurat_tenx_10xmousebrain | 11,831 | 199 / 12.5 | 55 · 19 | 36.4 / 1.44 | 18 · 80 | 77.2 / 1.44 · 53 | 5.5× · 8.7× |
| soupx_emptydrops_4500871lane | 26,598 | 289 / 23.9 | 46 · 17 | 79.8 / 1.48 | 10 · 81 | 99.0 / 1.48 · 16 | 3.6× · 16× |
| soupx_emptydrops_sscovelli | 79,409 | 705 / 62.3 | 36 · 10 | 271 / 3.15 | 6 · 58 | 328 / 3.34 · 13 | 2.6× · 20× |
| filtered_seurat_emptydrops_sscovelli | 79,409 | 777 / 58.5 | 34 · 4 | 270 / 3.15 | 5 · 58 | 329 / 3.35 · 13 | 2.9× · 19× |
| cellbender_fromraw_ghirsutum2 | 59,323 | 791 / 105.2 | 21 · 3 | 286 / 2.65 | 5 · 77 | 374 / 3.06 · 17 | 2.8× · 40× |

### DoubletFinder

R runs on 1 CPU, Rust on 1 thread.

- **Alone:** R's startup, `readRDS` and DoubletFinder's sweep and final run, against all of `scrust doubletfinder`. R writes nothing in this part, so its I/O share is reading alone.
- **Whole rule:** the workflow's DoubletFinder script without RunUMAP. It runs DoubletFinder, keeps the singlets, re-clusters them and saves the `.rds`.
  - Rust's side is `scrust doubletfinder` followed by `scrust cluster --export` on its `singlets/`.
  - Their CPU times are added, and the peak is the larger of the two.
  - `singlets/` counts as I/O when written and when read; R keeps the singlets in memory.
- **Peak memory** is the same in both rows. By the end of reading, R has reached 3–10% of it and Rust 35–51%.

| object | input cells | Alone, R: CPU s / peak GiB · I/O % CPU | Alone, Rust: CPU s / peak GiB · I/O % CPU | Whole rule, R: CPU s · I/O % CPU | Whole rule, Rust: CPU s · I/O % CPU | R ÷ Rust: CPU (alone · whole) · peak |
|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 3,108 | 201 / 5.13 · 1 | 62.9 / 0.24 · 3 | 228 · 4 | 74.7 · 6 | 3.2× · 3.0× · 22× |
| soupx_tenx_10xmousebrain | 11,831 | 660 / 23.3 · 1 | 212 / 2.53 · 12 | 793 · 11 | 279 · 21 | 3.1× · 2.8× · 9.2× |
| soupx_emptydrops_4500871lane | 26,598 | 708 / 37.0 · 1 | 247 / 2.39 · 10 | 879 · 7 | 330 · 12 | 2.9× · 2.7× · 15× |
| soupx_emptydrops_sscovelli | 79,409 | 1,446 / 127.7 · 2 | 404 / 4.41 · 11 | 1,973 · 8 | 682 · 12 | 3.6× · 2.9× · 29× |
| cellbender_fromraw_ghirsutum2 | 59,323 | 1,837 / 153.2 · 1 | 566 / 4.02 · 8 | 2,481 · 6 | 892 · 12 | 3.2× · 2.8× · 38× |

### Elapsed time at 1 and 32 threads

Wall-clock seconds, start to exit. R always runs on 1 CPU. At 32 threads Rust's peak is 0.18–3.41 GiB for the clustering and 0.46–4.50 GiB for DoubletFinder.

| tool | object | R | Rust, 1 thread | Rust, 32 threads | R ÷ Rust at 32 threads |
|---|---|---|---|---|---|
| clustering (without / with `--export`) | soupx_tenx_SRR18256555 | 72.7 | 10.4 / 13.5 | 2.71 / 3.20 | 27× / 23× |
| | soupx_tenx_10xmousebrain | 257 | 36.3 / 76.3 | 12.4 / 16.6 | 21× / 16× |
| | filtered_seurat_tenx_10xmousebrain | 201 | 36.7 / 77.6 | 12.9 / 17.5 | 16× / 11× |
| | soupx_emptydrops_4500871lane | 293 | 80.3 / 99.5 | 20.2 / 23.5 | 14× / 12× |
| | soupx_emptydrops_sscovelli | 709 | 272 / 329 | 54.5 / 64.0 | 13× / 11× |
| | filtered_seurat_emptydrops_sscovelli | 785 | 271 / 330 | 51.5 / 61.4 | 15× / 13× |
| | cellbender_fromraw_ghirsutum2 | 800 | 288 / 376 | 44.5 / 60.0 | 18× / 13× |
| DoubletFinder (alone / whole rule) | soupx_tenx_SRR18256555 | 203 / 229 | 63.1 / 75.1 | 8.25 / 11.2 | 25× / 21× |
| | soupx_tenx_10xmousebrain | 664 / 798 | 213 / 280 | 43.3 / 58.0 | 15× / 14× |
| | soupx_emptydrops_4500871lane | 713 / 884 | 248 / 331 | 37.7 / 56.9 | 19× / 16× |
| | soupx_emptydrops_sscovelli | 1,452 / 1,981 | 406 / 685 | 52.2 / 109 | 28× / 18× |
| | cellbender_fromraw_ghirsutum2 | 1,844 / 2,491 | 569 / 897 | 62.1 / 116 | 30× / 22× |

### DoubletFinder clustering its own input, and the whole rule in one process (M15)

R's whole rule is the one in the DoubletFinder table above; there are no new R runs. Rust runs each of its four rows three times, at 1 and 32 threads, all with the same code on these paths: `scrust-8ab8fc8` for the rows given the labels and both rule rows, and `scrust-49e8be7` for clustering its own input. `scrust-49e8be7` changes only that row's path: it settles the allocator after clustering on the fly. M15's later commits change nothing these runs compute or allocate. They rename the re-clustering's directory, shorten `result.clustering`, and move the settling into `scio`.

- **Labels given:** `scrust doubletfinder --clusters`, as in the DoubletFinder table, measured again with M15's binary.
- **Clustering its own input:** `scrust doubletfinder` without `--clusters`. The workflow's chain clusters the input in the same process first, keeping only the labels; then DoubletFinder runs as with the labels given.
- **Rule, two commands:** `scrust doubletfinder --clusters`, then `scrust cluster --counts <its singlets/> --preset workflow --export`, as in the DoubletFinder table. CPU times are added; the peak is the larger of the two.
- **Rule, one process:** `scrust doubletfinder --clusters ... --recluster --recluster-export`. The singlets go to the clustering in memory, and the files are the two commands' files: every run was checked against them.

CPU seconds / peak GiB at one thread:

| object | input cells | labels given | clustering its own input | rule, two commands | rule, one process | R's rule | own input ÷ labels given: CPU · peak | one process ÷ two commands: CPU · peak | R ÷ one process: CPU · peak |
|---|---|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 3,108 | 64.7 / 0.27 | 73.2 / 0.24 | 76.8 / 0.27 | 76.4 / 0.27 | 228 / 5.13 | 1.13 · 0.89 | 0.994 · 1.00 | 3.0× · 19× |
| soupx_tenx_10xmousebrain | 11,831 | 209 / 2.53 | 237 / 2.52 | 275 / 2.53 | 270 / 2.53 | 793 / 23.25 | 1.13 · 1.00 | 0.982 · 1.00 | 2.9× · 9× |
| soupx_emptydrops_4500871lane | 26,598 | 246 / 2.40 | 326 / 2.40 | 333 / 2.40 | 330 / 2.40 | 879 / 36.98 | 1.33 · 1.00 | 0.991 · 1.00 | 2.7× · 15× |
| soupx_emptydrops_sscovelli | 79,409 | 408 / 4.41 | 671 / 4.40 | 696 / 4.41 | 721 / 4.41 | 1,973 / 128 | 1.64 · 1.00 | 1.036 · 1.00 | 2.7× · 29× |
| cellbender_fromraw_ghirsutum2 | 59,323 | 569 / 4.02 | 835 / 4.03 | 918 / 4.02 | 916 / 4.02 | 2,481 / 153 | 1.47 · 1.00 | 0.997 · 1.00 | 2.7× · 38× |

Elapsed seconds at 1 / 32 threads:

| object | labels given | clustering its own input | rule, two commands | rule, one process | R's rule | one process ÷ two commands, 1 / 32 threads | R ÷ one process at 32 threads |
|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 65.0 / 9.31 | 73.4 / 10.2 | 77.2 / 12.3 | 76.7 / 11.9 | 229 | 0.994 / 0.967 | 19× |
| soupx_tenx_10xmousebrain | 210 / 43.5 | 237 / 49.5 | 276 / 58.3 | 271 / 53.5 | 798 | 0.982 / 0.918 | 15× |
| soupx_emptydrops_4500871lane | 247 / 43.2 | 328 / 62.1 | 334 / 66.0 | 331 / 59.4 | 884 | 0.991 / 0.899 | 15× |
| soupx_emptydrops_sscovelli | 410 / 54.5 | 674 / 104 | 699 / 120 | 725 / 105 | 1,981 | 1.037 / 0.877 | 19× |
| cellbender_fromraw_ghirsutum2 | 573 / 72.4 | 838 / 108 | 924 / 131 | 919 / 122 | 2,491 | 0.995 / 0.928 | 20× |

- **Clustering its own input** adds the clustering's CPU time: 1.13–1.64× the CPU time with the labels given. It adds no memory: the peak stays DoubletFinder's own, or below it on the smallest object (0.89×), where settling the allocator after the clustering also lowers DoubletFinder's peak.
- **The whole rule in one process** takes the same CPU time as the two commands at one thread (0.98–1.04×), at the same peak, which DoubletFinder sets. The hand-off saves the second command's start and its reading of `singlets/`. The in-process re-clustering takes 0.93–0.98× the separate command's CPU time (the median of each object's three repeats). That is under 2% of the rule, less than the spread of DoubletFinder's own phases between the two routes within a repeat: they are the same code, and took 0.93–1.06× as long at one thread. At 32 threads, where reading is a larger share of the elapsed time, the one process finishes 3–12% sooner.
- **Against R's whole rule,** the one process takes 2.7–3.0× less CPU time and 9–38× less memory at one thread, and finishes 15–20× sooner at 32 threads.

### The chain with SCTransform's `vars.to.regress` (M15b)

The clustering chain with SCTransform's `vars.to.regress = "percent.mt"`, on the seven tier-P clustering objects, three repeats, as above.

- **R** runs the same rules' scripts as they were before the pipeline's commit 8d34de1 (2026-10-30), which still passed `vars.to.regress = "percent.mt"` to SCTransform (`validation/benchmark/workflow_regress/`). They differ from the current scripts in that argument and a comment only, so against the clustering table's R runs they show what the regression costs R. Each run's clusters and cluster ids equal M15b's R reference run of the same chain.
- **Rust** runs `scrust cluster --counts <input> --preset workflow --vars-to-regress percent.mt` (binary `scrust-25fe846`, M15b's validation binary), without and with `--export`. Where the workflow's pattern finds no mitochondrial feature (soupx_emptydrops_sscovelli, filtered_seurat_emptydrops_sscovelli, cellbender_fromraw_ghirsutum2), R regresses an all-zero `percent.mt`, which scrust refuses by default; scrust is given the same all-zero column through `--mt-genes` with features that have no counts, as in M15b's validation. Every run's files equal M15b's validation run of the same case, byte for byte. The same binary without the regression (`b`) is the like for like for what the regression costs Rust; its files equal M13's benchmark run's.

At one thread (CPU seconds / peak GiB; the ratios to the chain without the regression to three decimals):

| object | R with vars.to.regress: CPU s / peak GiB | R: ÷ without (CPU, peak) | Rust with: CPU s / wall s / peak GiB | Rust: ÷ without (CPU, peak) | with --export: CPU s / peak GiB | R ÷ Rust, with: CPU · peak | R ÷ Rust with --export: CPU · peak |
|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 54.5 / 2.98 | 0.891, 0.977 | 11.2 / 11.4 / 0.154 | 1.040, 1.041 | 14.6 / 0.155 | 4.9× · 19× | 3.7× · 19× |
| soupx_tenx_10xmousebrain | 251 / 12.7 | 0.982, 1.049 | 37.7 / 37.9 / 1.45 | 1.059, 1.006 | 78.0 / 1.45 | 6.7× · 8.8× | 3.2× · 8.8× |
| filtered_seurat_tenx_10xmousebrain | 206 / 13.2 | 1.036, 1.054 | 38.2 / 38.5 / 1.45 | 1.022, 1.006 | 78.6 / 1.45 | 5.4× · 9.1× | 2.6× · 9.1× |
| soupx_emptydrops_4500871lane | 302 / 25.3 | 1.045, 1.057 | 80.1 / 80.6 / 1.49 | 0.992, 1.006 | 101 / 1.49 | 3.8× · 17× | 3.0× · 17× |
| soupx_emptydrops_sscovelli | 813 / 67.7 | 1.153, 1.087 | 301 / 303 / 3.15 | 1.120, 1.001 | 353 / 3.34 | 2.7× · 21× | 2.3× · 20× |
| filtered_seurat_emptydrops_sscovelli | 842 / 62.5 | 1.085, 1.068 | 268 / 269 / 3.15 | 0.994, 1.001 | 328 / 3.35 | 3.1× · 20× | 2.6× · 19× |
| cellbender_fromraw_ghirsutum2 | 835 / 118.1 | 1.056, 1.122 | 310 / 312 / 2.66 | 1.070, 1.002 | 398 / 3.06 | 2.7× · 44× | 2.1× · 39× |

At 32 threads (Rust's columns; R runs on 1 CPU):

| object | R with vars.to.regress: CPU s / peak GiB | R: ÷ without (CPU, peak) | Rust with: CPU s / wall s / peak GiB | Rust: ÷ without (CPU, peak) | with --export: CPU s / peak GiB | R ÷ Rust, with: CPU · peak | R ÷ Rust with --export: CPU · peak |
|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 54.5 / 2.98 | 0.891, 0.977 | 11.4 / 2.89 / 0.186 | 1.033, 1.032 | 14.2 / 0.322 | 4.8× · 16× | 3.8× · 9.3× |
| soupx_tenx_10xmousebrain | 251 / 12.7 | 0.982, 1.049 | 41.3 / 13.1 / 1.45 | 1.094, 1.006 | 81.4 / 1.45 | 6.1× · 8.8× | 3.1× · 8.8× |
| filtered_seurat_tenx_10xmousebrain | 206 / 13.2 | 1.036, 1.054 | 42.6 / 13.5 / 1.45 | 1.077, 1.006 | 81.6 / 1.45 | 4.8× · 9.1× | 2.5× · 9.1× |
| soupx_emptydrops_4500871lane | 302 / 25.3 | 1.045, 1.057 | 97.5 / 21.2 / 1.49 | 1.060, 1.006 | 113 / 1.49 | 3.1× · 17× | 2.7× · 17× |
| soupx_emptydrops_sscovelli | 813 / 67.7 | 1.153, 1.087 | 336 / 55.8 / 3.20 | 1.043, 1.001 | 379 / 3.41 | 2.4× · 21× | 2.1× · 20× |
| filtered_seurat_emptydrops_sscovelli | 842 / 62.5 | 1.085, 1.068 | 311 / 52.0 / 3.20 | 1.010, 1.000 | 362 / 3.42 | 2.7× · 20× | 2.3× · 18× |
| cellbender_fromraw_ghirsutum2 | 835 / 118.1 | 1.056, 1.122 | 376 / 52.3 / 2.69 | 1.178, 1.003 | 445 / 3.11 | 2.2× · 44× | 1.9× · 38× |

- **Against R with the regression,** at one thread Rust takes 2.7–6.7× less CPU time without `--export` and 2.1–3.7× less with it, and 8.8–44× less memory. At 32 threads it finishes 14–20× sooner without `--export` and 12–17× sooner with it (R's elapsed time against Rust's).
- **What the regression costs Rust: nothing measurable.** Run on the same node, the regressed chain took 0.98–1.01× the CPU time of the same binary's chain without it (seven pairs of repeats). The medians across nodes, 0.99–1.12× at one thread and 1.01–1.18× at 32 threads, reflect the nodes: repeats of one variant on different nodes differ by up to 15% (soupx_emptydrops_sscovelli's 1.12 comes from two repeats on a slower node, 301 s against 263 s for the third). The peak is the same (1.000–1.006×; 1.04× on the smallest object, 6 MB). The regression itself is one QR and a few passes over `scale.data`'s rows, against SCTransform's model fits.
- **What it costs R:** R's peak rises by up to 12% with the regression (cellbender_fromraw_ghirsutum2: 118 GiB against 105 GiB; 1.05–1.09× on the five medium and large objects; 0.98× on the smallest). R's CPU time moves by −11% to +15%, within its repeats' spread (up to 25%); its runs without the regression are the first benchmark's.

### scDblFinder (M26)

R runs `scdblfinder.R` as the workflow's rerun after its fix ran it (the RNA counts, `SerialParam`), on 1 CPU. Rust runs one binary, `scrust-a92100a`, for every row:

- **scDblFinder alone:** R's startup, `readRDS`, `as.SingleCellExperiment`, the call and the subset to the singlets, against `scrust scdblfinder`. R writes nothing in this part.
- **Rule, two commands:** `scrust scdblfinder`, then `scrust cluster --counts <its singlets/> --preset workflow --export`. CPU times are added; the peak is the larger of the two.
- **Rule, one process:** `scrust scdblfinder --recluster --recluster-export`, the singlets re-clustered from memory. Against R's whole script without RunUMAP.

Every Rust run's `cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv` equal R's direct runs (M18, the production profile), and the one-process route's `singlets_clusters/` equals the two commands' files.

CPU s / wall s / peak GiB at one thread:

| object | input cells | R: scDblFinder | Rust: scDblFinder | R ÷ Rust: CPU · peak | R: whole rule | Rust: two commands | Rust: one process | R ÷ one process: CPU · peak |
|---|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 3,108 | 55.9 / 62.6 / 1.53 | 11.3 / 11.5 / 0.157 | 4.9× · 9.7× | 103 / 114 / 2.86 | 24.5 / 24.8 / 0.157 | 24.3 / 24.5 / 0.174 | 4.2× · 16× |
| soupx_tenx_10xmousebrain | 11,831 | 144 / 145 / 6.03 | 73.3 / 73.7 / 1.41 | 2.0× · 4.3× | 321 / 325 / 12.4 | 142 / 143 / 1.41 | 138 / 138 / 1.42 | 2.3× · 8.8× |
| soupx_emptydrops_4500871lane | 26,598 | 333 / 335 / 5.56 | 265 / 266 / 1.55 | 1.3× · 3.6× | 582 / 586 / 21.4 | 351 / 353 / 1.55 | 349 / 350 / 1.55 | 1.7× · 14× |
| soupx_emptydrops_sscovelli | 79,409 | 397 / 441 / 10.4 | 205 / 205 / 2.25 | 1.9× · 4.6× | 1,004 / 1,054 / 47.6 | 435 / 437 / 2.27 | 431 / 432 / 2.40 | 2.3× · 20× |
| cellbender_fromraw_ghirsutum2 | 59,323 | 275 / 302 / 8.93 | 217 / 218 / 2.44 | 1.3× · 3.7× | 942 / 973 / 74.5 | 480 / 482 / 2.44 | 462 / 464 / 2.44 | 2.0× · 31× |

At 32 threads (CPU s / wall s / peak GiB):

| object | Rust: scDblFinder | R ÷ Rust: wall | Rust: one process | R ÷ one process: wall · peak |
|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 11.8 / 9.69 / 0.188 | 6.5× | 25.2 / 12.6 / 0.362 | 9.0× · 7.9× |
| soupx_tenx_10xmousebrain | 74.5 / 52.5 / 1.67 | 2.8× | 141 / 63.1 / 1.67 | 5.2× · 7.4× |
| soupx_emptydrops_4500871lane | 268 / 231 / 1.84 | 1.5× | 361 / 245 / 1.84 | 2.4× · 12× |
| soupx_emptydrops_sscovelli | 201 / 117 / 2.44 | 3.8× | 491 / 164 / 2.59 | 6.4× · 18× |
| cellbender_fromraw_ghirsutum2 | 221 / 143 / 2.89 | 2.1× | 500 / 178 / 2.89 | 5.5× · 26× |

- **xgboost's training sets Rust's time.** In `scrust scdblfinder`'s own phases at one thread (medians), the training (`classifier`) takes 8 of 11 CPU s on soupx_tenx_SRR18256555, 38 of 73 on soupx_tenx_10xmousebrain, 210 of 265 on soupx_emptydrops_4500871lane, 80 of 205 on soupx_emptydrops_sscovelli and 111 of 217 on cellbender_fromraw_ghirsutum2. R's call takes 24, 93, 289, 327 and 231 s (its marker does not split the call into stages). The training runs on one thread at any `--threads`, because xgboost sums its node statistics per thread and `--xgb-threads` (1, as production ran) fixes those sums, so that the trees are R's. The other phases (reading, cxds, the PCA, the kNN features, writing) use the threads: on sscovelli the kNN features take 85.6 s at one thread and 10.1 s at 32. Since 2026-12-10 the training runs on the threads too, with the same results: [below](#scdblfinder-xgboosts-training-on---threads-2026-12-10).
- **R's peak** is set by the re-clustering's SCTransform, not by scDblFinder: 21.6 GiB on soupx_emptydrops_4500871lane against 5.6 GiB in the call. Rust's peak is `scrust scdblfinder`'s own, and the re-clustering in one process adds nothing on the larger objects.
- **In one process** the whole rule takes the two commands' CPU time (0.96–0.99×) and peak (1.0–1.1×): the hand-off saves the second command's start and its reading of `singlets/`.

### scDblFinder: xgboost's training on `--threads` (2026-12-10)

`scrust scdblfinder` (scDblFinder alone, M26's `s`) with M26's binary, `scrust-a92100a`, and with `scrust-436f7fd` (branch `xgb_parallel_dev`), whose training runs on `--threads`: the five cross-validation folds grow their trees at once once each round's draws are made in fold order, each tree's split search runs feature by feature, and predictions, gradients and the column sorts run by row or column. Same harness and method as M26 (production profile, 8480CL nodes, inputs evicted, three repeats, medians), with both binaries in each job, on the same node, in the order `a1 s1 a32 s32` (`run_rust.sbatch scdblfinder_xgb`; table by `validation/benchmark/xgb_parallel.py`, in `data/benchmarks/xgb_parallel.tsv`). Every run's four tables equal R's production direct runs (M18), and the new binary's seven files equal the old one's at the same thread count (60 runs, 450 comparisons, all identical).

CPU s / wall s / peak GiB; training: wall s of the `classifier` phase:

| object | threads | M26's binary | training | this binary | training | wall: M26's ÷ this | R ÷ this: wall |
|---|---|---|---|---|---|---|---|
| soupx_tenx_SRR18256555 | 1 | 12.3 / 12.4 / 0.157 | 8.15 | 12.4 / 12.5 / 0.157 | 8.23 | 0.99× | |
| | 32 | 12.7 / 10.1 / 0.189 | 8.17 | 17.3 / 4.67 / 0.189 | 2.67 | 2.2× | 13× |
| soupx_tenx_10xmousebrain | 1 | 73.7 / 74.0 / 1.41 | 35.7 | 74.2 / 74.7 / 1.41 | 36.0 | 0.99× | |
| | 32 | 84.5 / 53.6 / 1.67 | 38.0 | 186 / 26.8 / 1.67 | 10.5 | 2.0× | 5.4× |
| soupx_emptydrops_4500871lane | 1 | 265 / 266 / 1.55 | 211 | 265 / 266 / 1.55 | 211 | 1.0× | |
| | 32 | 268 / 230 / 1.84 | 212 | 284 / 34.4 / 1.84 | 16.3 | 6.7× | 9.7× |
| soupx_emptydrops_sscovelli | 1 | 209 / 210 / 2.25 | 82.0 | 201 / 202 / 2.25 | 80.3 | 1.0× | |
| | 32 | 206 / 118 / 2.44 | 82.1 | 209 / 42.1 / 2.44 | 6.27 | 2.8× | 10× |
| cellbender_fromraw_ghirsutum2 | 1 | 213 / 214 / 2.44 | 111 | 214 / 215 / 2.44 | 111 | 1.0× | |
| | 32 | 222 / 143 / 2.89 | 112 | 234 / 42.7 / 2.90 | 10.1 | 3.4× | 7.1× |

R's wall times are M26's (scDblFinder alone, one CPU).

- **The training at 32 threads** takes 3.1–3.6× less wall time on the two smaller objects and 11–13× less on the three larger ones. The smaller ones have fewer rows per tree, so less of the work can be split; on all five, the rest of the run (reading, cxds, the PCA's sequential parts, writing) now sets most of the wall time.
- **At one thread nothing changes:** the same CPU time, wall time and peak as M26's binary (0.99–1.04× the wall time, within the repeats' spread).
- **The peak is unchanged:** the five folds' boosters, data and caches were all held at once already; growing their trees at once adds only each thread's small scratch.
- **CPU time at 32 threads** is 1.0–1.1× M26's binary's on 11 of the 15 repeats; the training's thread starts add 2–12 s of system time. The other four, all on two nodes (holy8a28107: three, holy8a30501: one), used 1.8–2.4× the CPU time of the same object's repeats elsewhere, and up to 1.8× the wall time. On those nodes M26's binary also used 4–30% more CPU at 32 threads than elsewhere, and both binaries ran faster than elsewhere at one thread, so it reads as those nodes running many busy threads slower (shared cores or memory), which the new binary's parallel training exposes more. The medians of soupx_tenx_10xmousebrain include two of them.
- **Not measured again:** the whole rule (`r`, `p`), whose re-clustering this change does not touch: its training part gains as `s` does.

### emptyDrops (M32)

R runs `emptydrops.R` as the workflow's rerun of 2026-12-03 ran it (`read10xCounts`, `emptyDrops`, `logNormCounts`, `as.Seurat`, the chain, `saveRDS` and the called cells' matrix), on 1 CPU, on the six tier-P samples. Rust runs one binary, `scrust-7a78e77`, for every row:

- **emptyDrops alone:** R's startup, `read10xCounts`, and `set.seed`, `emptyDrops`, the cut and the subset, against `scrust emptydrops`. R writes nothing in this part; Rust writes its table, the ambient profile and `cells/`.
- **Rule, two commands:** `scrust emptydrops`, then `scrust cluster --counts <its cells/> --preset workflow --percent-mt --log-norm-counts --metadata <cells_metadata.tsv> --export`. CPU times are added; the peak is the larger of the two.
- **Rule, one process:** `scrust emptydrops --cluster --cluster-export`, the cells clustered from memory with the saved object's own parts. Against R's whole script without RunUMAP.

Every R run reproduces the rerun's number of clusters and its called cells' matrix, file by file, and its `.rds` is within 8 bytes of the rerun's (18 runs). Every Rust run's files equal R's production direct runs (M27, `scrust validate emptydrops`), and the one-process route's `cells/` and `cells_clusters/` equal the two commands' files (108 runs, 648 comparisons, all identical). Table by `validation/benchmark/emptydrops_bench.py`, in `data/benchmarks/emptydrops.tsv`.

CPU s / wall s / peak GiB at one thread:

| object | input barcodes | R: emptyDrops | Rust: emptyDrops | R ÷ Rust: CPU · peak | R: whole rule | Rust: two commands | Rust: one process | R ÷ one process: CPU · peak |
|---|---|---|---|---|---|---|---|---|
| filtered_seurat_emptydrops_SRR18256555 | 318,803 | 37.0 / 37.3 / 1.46 | 5.57 / 5.63 / 0.24 | 6.6× · 6.1× | 84.5 / 85.1 / 3.17 | 25.9 / 26.1 / 0.24 | 23.2 / 23.3 / 0.24 | 3.6× · 13× |
| filtered_seurat_emptydrops_sc109 | 2,247,864 | 180 / 181 / 4.89 | 47.9 / 48.0 / 1.41 | 3.8× · 3.5× | 236 / 237 / 5.40 | 69.2 / 69.6 / 1.41 | 68.2 / 68.6 / 1.41 | 3.5× · 3.8× |
| filtered_seurat_emptydrops_10xmousebrain | 1,872,742 | 91.2 / 91.8 / 5.87 | 40.2 / 40.3 / 1.66 | 2.3× · 3.5× | 341 / 344 / 12.4 | 155 / 156 / 1.66 | 150 / 151 / 1.67 | 2.3× · 7.4× |
| filtered_seurat_emptydrops_ghirsutum2 | 3,130,002 | 188 / 189 / 8.16 | 65.6 / 65.9 / 2.63 | 2.9× · 3.1× | 338 / 340 / 16.2 | 136 / 137 / 2.63 | 130 / 131 / 2.63 | 2.6× · 6.2× |
| filtered_seurat_emptydrops_sscovelli | 2,222,933 | 245 / 246 / 7.61 | 103 / 104 / 2.17 | 2.4× · 3.5× | 1,201 / 1,211 / 60.7 | 493 / 495 / 3.35 | 510 / 513 / 3.45 | 2.4× · 18× |
| filtered_seurat_emptydrops_amellifera | 3,345,311 | 184 / 185 / 14.0 | 116 / 117 / 4.28 | 1.6× · 3.3× | 942 / 946 / 35.6 | 529 / 531 / 4.32 | 519 / 521 / 4.48 | 1.8× · 7.9× |

At 32 threads (CPU s / wall s / peak GiB):

| object | Rust: emptyDrops | R ÷ Rust: wall | Rust: one process | R ÷ one process: wall · peak |
|---|---|---|---|---|
| filtered_seurat_emptydrops_SRR18256555 | 5.66 / 2.26 / 0.24 | 17× | 34.2 / 6.21 / 0.29 | 14× · 11× |
| filtered_seurat_emptydrops_sc109 | 48.1 / 14.7 / 1.41 | 12× | 152 / 21.3 / 1.41 | 11× · 3.8× |
| filtered_seurat_emptydrops_10xmousebrain | 40.1 / 15.5 / 1.67 | 5.9× | 534 / 43.8 / 1.67 | 7.8× · 7.4× |
| filtered_seurat_emptydrops_ghirsutum2 | 73.6 / 26.1 / 2.62 | 7.3× | 318 / 40.8 / 2.62 | 8.3× · 6.2× |
| filtered_seurat_emptydrops_sscovelli | 109 / 24.0 / 2.17 | 10× | 1,331 / 113 / 3.57 | 11× · 17× |
| filtered_seurat_emptydrops_amellifera | 116 / 39.0 / 4.28 | 4.8× | 1,862 / 147 / 4.55 | 6.4× · 7.8× |

- **R's emptyDrops** takes 19.5–213 CPU s (medians), most of it the Monte Carlo; `read10xCounts` 3.2–32.6 s. Rust's whole `scrust emptydrops` (reading, the call and writing) takes 1.6–6.6× less.
- **R's peak** comes from the clustering, SCTransform or RunPCA (60.7 GiB on sscovelli against 7.6 GiB up to the end of emptyDrops), except on sc109, whose 1,122 cells leave the peak to `logNormCounts` and `as.Seurat` on the raw matrix's object (5.4 GiB). Rust's peak is the larger of its two steps', and the clustering in one process adds up to 0.16 GiB (sscovelli, amellifera), as M31 found.
- **At 32 threads** `scrust emptydrops` finishes 2.5–4.3× sooner than at one: its Monte Carlo splits its iterations, while reading the raw matrix and writing stay largely serial. The whole rule's CPU time grows 1.5–3.6× at 32 threads, far more than the clustering chain's 3–20% in the first benchmark; this benchmark did not measure where (no per-phase analysis), so it was a thing to look into. It was the `.mtx.gz` writer's kernel time at 32 threads; since M40 the whole rule uses 1.00–1.16× its one-thread CPU time ([below](#m40-the-writers-pool-and-streamed-reading)).
- **In one process** the whole rule takes the two commands' CPU time (0.90–1.03×) and peak (1.0–1.04×): the hand-off saves the second command's start and its reading of `cells/`.

### decontX (M39)

R runs `decontx.R` as the workflow runs it at `eafeafe` (`Read10X` of the filtered and raw matrices, `readRDS` of the base object for its clusters, the background's subset, `set.seed` and `decontX`, the rounding, `CreateSeuratObject`, `add_percent_mt`, the chain, `saveRDS` and the cluster metadata), on 1 CPU with `DECONTX_THREADS=1`, on six samples of the panel (four tier P, two F, three each from the `tenx` and `emptydrops` arms). Rust runs one binary, `scrust-88316f3`, for every row:

- **decontX alone:** R's startup, the three reads, the labels, the background, and `set.seed`, `decontX` (which runs its own UMAP of the decontaminated counts), against `scrust decontx --counts <filtered> --clusters <the base's labels> --raw <raw>`. R writes nothing in this part; Rust writes its 10 files. **With `--umap`** Rust also computes decontX's UMAP, as R's always does.
- **Rule, two commands:** `scrust decontx`, then `scrust cluster --counts <its decontaminated/> --preset workflow --percent-mt --export`. CPU times are added; the peak is the larger of the two.
- **Rule, one process:** `scrust decontx --cluster --cluster-export`, the decontaminated counts clustered from memory. Against R's whole script without RunUMAP.

Every R run reproduces the workflow's number of clusters and its count of cells dropped by the rounding (18 runs). Every Rust run's decontX files equal R's production direct runs (`scrust validate decontx`), and the one-process route's files equal the two commands' (162 runs, 756 checks, all identical). Table by `validation/benchmark/decontx_bench.py`, in `data/benchmarks/decontx.tsv`.

CPU s / wall s / peak GiB at one thread:

| object | cells | R: decontX (with its UMAP) | Rust: decontX | R ÷ Rust: CPU · peak | Rust: with `--umap` | R ÷ `--umap`: CPU · peak |
|---|---|---|---|---|---|---|
| decontx_raw_tenx_SRR18256555 | 3,108 | 56.8 / 57.4 / 1.77 | 11.8 / 11.9 / 0.28 | 4.8× · 6.3× | 20.7 / 20.9 / 0.30 | 2.7× · 5.9× |
| decontx_raw_tenx_ghirsutum2 | 6,777 | 186 / 199 / 7.52 | 91.2 / 91.6 / 2.86 | 2.0× · 2.6× | 126 / 126 / 2.86 | 1.5× · 2.6× |
| decontx_raw_emptydrops_10xmousebrain | 12,289 | 161 / 175 / 6.87 | 134 / 134 / 2.14 | 1.2× · 3.2× | 166 / 167 / 2.15 | 1.0× · 3.2× |
| decontx_raw_tenx_opatagonica | 15,636 | 117 / 125 / 3.87 | 35.1 / 35.3 / 0.67 | 3.3× · 5.8× | 64.9 / 65.2 / 1.11 | 1.8× · 3.5× |
| decontx_raw_tenx_amellifera | 29,235 | 351 / 357 / 13.5 | 233 / 234 / 5.17 | 1.5× · 2.6× | 289 / 290 / 5.17 | 1.2× · 2.6× |
| decontx_raw_emptydrops_sscovelli | 79,409 | 707 / 712 / 13.1 | 215 / 216 / 2.92 | 3.3× · 4.5× | 615 / 617 / 5.38 | 1.1× · 2.4× |

The whole rule at one thread (CPU s / wall s / peak GiB):

| object | R: whole rule | Rust: two commands | Rust: one process | R ÷ one process: CPU · peak |
|---|---|---|---|---|
| decontx_raw_tenx_SRR18256555 | 92.7 / 93.7 / 2.91 | 25.3 / 25.5 / 0.28 | 25.0 / 25.3 / 0.28 | 3.7× · 10× |
| decontx_raw_tenx_ghirsutum2 | 264 / 277 / 15.1 | 135 / 136 / 2.86 | 133 / 134 / 2.86 | 2.0× · 5.3× |
| decontx_raw_emptydrops_10xmousebrain | 286 / 302 / 12.6 | 213 / 214 / 2.14 | 208 / 209 / 2.14 | 1.4× · 5.9× |
| decontx_raw_tenx_opatagonica | 238 / 246 / 15.8 | 81.3 / 81.7 / 0.67 | 81.8 / 82.3 / 0.67 | 2.9× · 24× |
| decontx_raw_tenx_amellifera | 602 / 608 / 17.5 | 361 / 363 / 5.17 | 356 / 359 / 5.17 | 1.7× · 3.4× |
| decontx_raw_emptydrops_sscovelli | 1,289 / 1,297 / 61.6 | 569 / 572 / 3.26 | 549 / 551 / 3.26 | 2.3× · 19× |

At 32 threads (CPU s / wall s / peak GiB):

| object | Rust: decontX | R ÷ Rust: wall | Rust: with `--umap` | R ÷ `--umap`: wall | Rust: one process | R ÷ one process: wall · peak |
|---|---|---|---|---|---|---|
| decontx_raw_tenx_SRR18256555 | 41.3 / 6.73 / 0.32 | 8.5× | 56.2 / 11.2 / 0.35 | 5.1× | 68.0 / 9.90 / 0.37 | 9.5× · 7.9× |
| decontx_raw_tenx_ghirsutum2 | 283 / 44.6 / 2.86 | 4.5× | 314 / 65.1 / 2.86 | 3.1× | 350 / 52.2 / 2.86 | 5.3× · 5.3× |
| decontx_raw_emptydrops_10xmousebrain | 497 / 47.8 / 2.14 | 3.7× | 530 / 65.8 / 2.15 | 2.7× | 566 / 61.2 / 2.14 | 4.9× · 5.9× |
| decontx_raw_tenx_opatagonica | 229 / 25.4 / 0.76 | 4.9× | 310 / 48.8 / 1.11 | 2.6× | 351 / 42.6 / 0.93 | 5.8× · 17× |
| decontx_raw_tenx_amellifera | 820 / 103 / 5.17 | 3.5× | 991 / 140 / 5.17 | 2.5× | 1,181 / 145 / 5.17 | 4.2× · 3.4× |
| decontx_raw_emptydrops_sscovelli | 791 / 83.5 / 2.93 | 8.5× | 1,396 / 212 / 5.38 | 3.4× | 1,180 / 141 / 3.61 | 9.2× · 17× |

- **R's decontX** (with its UMAP) takes 32.9–602 CPU s (medians); the three reads 11.6–132.5 s. R's peak comes from the clustering, SCTransform or RunPCA (61.6 GiB on sscovelli against 13.1 GiB up to the end of decontX).
- **Where Rust's time goes** (from the times each output is first opened): at one thread, `scrust decontx` spends 48–71% of its wall time writing (7–160 s), almost all of it on `decontaminated_unrounded/`, decontX's unrounded counts as gzipped `%.17g` text, and the rest on `decontaminated/`. On amellifera: reading the filtered matrix about 10 s, the raw matrix for the background about 20 s, the EM about 37 s, then 160 s of writing. At 32 threads the write takes 3–33 s.
- **Rust's peak** on amellifera (5.2 GiB) is reached while reading the raw matrix whole for the background, not in the EM; the clustering in one process adds nothing (1.0×) except at 32 threads (up to 0.7 GiB, sscovelli).
- **decontX's UMAP** (`--umap`) adds 9–57 s at one thread on five objects and 400 s on sscovelli (79,409 cells).
- **At 32 threads** `scrust decontx` finishes 1.4–2.8× sooner than at one thread, and uses 3.1–6.5× its CPU time: the EM and the writer split their work, while reading the raw matrix stays serial. As with emptyDrops, the CPU growth was a thing to look into: it was the writer's kernel time, fixed in M40, after which `scrust decontx` uses 1.01–1.02× its one-thread CPU time at 32 threads and finishes 2.5–4.2× sooner ([below](#m40-the-writers-pool-and-streamed-reading)).
- **In one process** the whole rule takes the two commands' CPU time (0.96–1.01×) and peak (1.0×): the hand-off saves the second command's start and its reading of `decontaminated/`.

### SoupX (M46)

R runs `soupx.R` as the workflow runs it at `eafeafe` (`Read10X` of the filtered and raw matrices, `readRDS` of the base object for its clusters, `SoupChannel`, the labels, `set.seed` and `autoEstCont`, `adjustCounts`, `CreateSeuratObject`, `add_percent_mt`, the chain, `saveRDS` and the cluster metadata), on 1 CPU, on the eight tier-P runs of the panel (four from each of the `tenx` and `emptydrops` arms). Rust runs two binaries built from one commit, `scrust-soupx-18403aa` and `scrust-18403aa` (the same Rust sources as main at `ac90bdd`):

- **SoupX alone:** R's startup, the three reads, `SoupChannel`, the labels, `autoEstCont` and `adjustCounts`, against `scrust-soupx --counts <filtered> --clusters <the base's labels> --raw <raw>`. R writes nothing in this part; Rust writes its files (`corrected/` and `corrected_unrounded/` among them).
- **Rule, two commands:** `scrust-soupx`, then `scrust cluster --counts <its corrected/> --preset workflow --percent-mt --export`. CPU times are added; the peak is the larger of the two.
- **Rule, one command:** `scrust-soupx --cluster --cluster-export`, which runs `scrust cluster` on its corrected counts as a separate program (`scrust-soupx` is GPL-2.0-only; PLAN G-1). The rusage counts the child's CPU time and peak. Against R's whole script without RunUMAP.

Every R run reproduces the workflow's number of clusters and SoupX's messages in the rerun's job log, in order, and its `.rds` is within 12 bytes of the rerun's (24 runs). Every Rust run's SoupX files equal R's production direct runs (`scrust-soupx validate`), and the one command's files equal the two commands' (144 runs, 1,008 checks, all identical). Table by `validation/benchmark/soupx_bench.py`, in `data/benchmarks/soupx.tsv`.

CPU s / wall s / peak GiB at one thread:

| object | cells | R: SoupX | Rust: SoupX | R ÷ Rust: CPU · peak |
|---|---|---|---|---|
| soupx_emptydrops_sc109 | 1,122 | 68.3 / 69.1 / 4.16 | 24.0 / 24.2 / 0.50 | 2.8× · 8.3× |
| soupx_tenx_SRR18256555 | 3,108 | 30.9 / 32.4 / 1.52 | 7.85 / 7.93 / 0.23 | 3.9× · 6.6× |
| soupx_tenx_ghirsutum1 | 6,821 | 148 / 150 / 5.78 | 41.2 / 41.4 / 1.04 | 3.6× · 5.6× |
| soupx_tenx_ghirsutum2 | 6,777 | 160 / 160 / 6.95 | 57.6 / 57.9 / 1.32 | 2.8× · 5.3× |
| soupx_emptydrops_10xmousebrain | 12,289 | 162 / 163 / 8.66 | 98.3 / 98.8 / 2.09 | 1.6× · 4.2× |
| soupx_tenx_amellifera | 29,235 | 357 / 369 / 16.5 | 190 / 191 / 3.66 | 1.9× · 4.5× |
| soupx_emptydrops_chickenamygdala | 47,621 | 111 / 114 / 5.03 | 51.4 / 51.6 / 1.23 | 2.2× · 4.1× |
| soupx_emptydrops_sscovelli | 79,409 | 247 / 248 / 12.7 | 157 / 158 / 3.46 | 1.6× · 3.7× |

The whole rule at one thread (CPU s / wall s / peak GiB):

| object | R: whole rule | Rust: two commands | Rust: one command | R ÷ one command: CPU · peak |
|---|---|---|---|---|
| soupx_emptydrops_sc109 | 102 / 103 / 4.16 | 36.9 / 37.3 / 0.50 | 37.0 / 37.3 / 0.50 | 2.8× · 8.3× |
| soupx_tenx_SRR18256555 | 64.6 / 67.1 / 2.82 | 20.7 / 20.9 / 0.23 | 20.7 / 21.0 / 0.23 | 3.1× · 12× |
| soupx_tenx_ghirsutum1 | 254 / 257 / 14.0 | 82.8 / 83.3 / 1.04 | 82.6 / 83.0 / 1.04 | 3.1× · 13× |
| soupx_tenx_ghirsutum2 | 270 / 271 / 15.1 | 103 / 104 / 1.32 | 103 / 104 / 1.32 | 2.6× · 11× |
| soupx_emptydrops_10xmousebrain | 336 / 338 / 13.4 | 173 / 174 / 2.09 | 173 / 174 / 2.09 | 1.9× · 6.4× |
| soupx_tenx_amellifera | 654 / 687 / 19.1 | 314 / 316 / 3.66 | 314 / 316 / 3.66 | 2.1× · 5.2× |
| soupx_emptydrops_chickenamygdala | 498 / 509 / 34.4 | 270 / 271 / 1.74 | 275 / 276 / 1.74 | 1.8× · 20× |
| soupx_emptydrops_sscovelli | 862 / 867 / 62.4 | 504 / 506 / 3.46 | 499 / 501 / 3.46 | 1.7× · 18× |

At 32 threads (CPU s / wall s / peak GiB):

| object | Rust: SoupX | R ÷ Rust: wall | Rust: one command | R ÷ one command: wall · peak |
|---|---|---|---|---|
| soupx_emptydrops_sc109 | 24.2 / 8.56 / 0.77 | 8.1× | 38.7 / 12.3 / 0.77 | 8.4× · 5.4× |
| soupx_tenx_SRR18256555 | 7.93 / 2.88 / 0.38 | 11× | 22.2 / 6.02 / 0.38 | 11× · 7.4× |
| soupx_tenx_ghirsutum1 | 41.5 / 16.6 / 1.28 | 9.0× | 83.9 / 25.0 / 1.29 | 10× · 11× |
| soupx_tenx_ghirsutum2 | 57.7 / 20.6 / 1.59 | 7.8× | 104 / 29.8 / 1.59 | 9.1× · 9.5× |
| soupx_emptydrops_10xmousebrain | 98.8 / 20.9 / 2.36 | 7.8× | 177 / 36.8 / 2.36 | 9.2× · 5.7× |
| soupx_tenx_amellifera | 191 / 49.3 / 3.93 | 7.5× | 327 / 80.6 / 3.93 | 8.5× · 4.9× |
| soupx_emptydrops_chickenamygdala | 51.7 / 13.1 / 1.50 | 8.7× | 314 / 56.6 / 1.79 | 9.0× · 19× |
| soupx_emptydrops_sscovelli | 157 / 32.9 / 3.73 | 7.5× | 525 / 95.1 / 3.73 | 9.1× · 17× |

- **R's SoupX** takes 30.9–357 CPU s (medians): the three reads 11.6–158 s, `autoEstCont` 3.8–23.3 s, `adjustCounts` 6.9–167 s. R's peak comes from the clustering (62.4 GiB on sscovelli against 12.7 GiB up to the end of `adjustCounts`). RunUMAP, left out of the rule, takes 4.8–93.3 s.
- **Where Rust's time goes** (from `summary.json`'s phases): at one thread, `scrust-soupx` spends 65–83% of its wall time writing (5.6–147 s). On amellifera: reading the filtered matrix 7.6 s, the raw matrix's soup profile 14.6 s, SoupX itself (the estimate and the correction) 19.2 s, then 147 s of writing, about 118 s of it `corrected_unrounded/` (the unrounded counts as gzipped `%.17g` text, as decontX's) and 28 s `corrected/`. At 32 threads the write takes 0.6–5.9 s.
- **Rust's peak** is reached in SoupX's own steps (the estimate and the correction), 1.7–3.0× its peak after reading both matrices.
- **At 32 threads** `scrust-soupx` finishes 2.5–4.8× sooner than at one thread for 1.00–1.01× its CPU time: the writer splits its work, while reading and SoupX's own steps stay serial. The one command uses 1.01–1.14× its one-thread CPU time.
- **In one command** the whole rule takes the two commands' CPU time (0.99–1.02×) and peak (1.0×): `scrust cluster` runs as a separate program in both, so the one command saves only its own start.
- **Repeats:** R's spread by up to 27% in CPU time (SRR18256555's SoupX alone), Rust's by up to 19% at one thread (amellifera, one repeat on a slower node) and 52% for amellifera's `scrust cluster` at 32 threads.

### M40: the writer's pool and streamed reading

M40 changed how scrust writes `.mtx.gz` files and reads the raw matrix, not what it writes ([docs/validation/m40.md](validation/m40.md)):
- the parallel writer keeps one pool of workers for the whole file, at most two pieces per thread ahead, its compressor's tables and buffers reused; before, it started its threads afresh for every batch of pieces, each piece allocating anew, which at 32 threads became the kernel's memory handling;
- `%.17g` is formatted without allocating;
- `scrust decontx --raw` sums the background while the raw matrix streams by, instead of holding it whole; every reader of a `.mtx.gz` parses it as it decompresses.

`run_rust.sbatch`'s `VARIANTS` re-ran every Rust variant of the decontX and emptyDrops benchmarks with `scrust-2b7ba1a`, same method and node type (three repeats). Every run's files are byte for byte the earlier binary's, and pass the same checks against R (144 decontX and 108 emptyDrops runs). The tables of M32 and M39 above keep the earlier binaries' numbers; the earlier records are in `data/m40/before/`, and `data/m40/compare.tsv` has the medians of every variant before and after ([`m40_compare.py`](../validation/benchmark/m40_compare.py)). CPU time is the median user time plus the median kernel time.

decontX alone (`d`), before → after:

| object | 1 thread: wall s | 1 thread: peak GiB | 32 threads: CPU s | 32 threads: kernel s | 32 threads: context switches | 32 threads: wall s |
|---|---|---|---|---|---|---|
| decontx_raw_tenx_SRR18256555 | 11.9 → 10.4 | 0.28 → 0.15 | 41.4 → 10.5 | 26.7 → 0.262 | 730,000 → 1,464 | 6.73 → 4.17 |
| decontx_raw_tenx_ghirsutum2 | 91.6 → 80.9 | 2.86 → 0.79 | 278 → 81.4 | 176 → 1.09 | 2,886,000 → 5,716 | 44.6 → 31.2 |
| decontx_raw_emptydrops_10xmousebrain | 134 → 118 | 2.14 → 1.32 | 499 → 118 | 343 → 1.36 | 3,358,000 → 3,181 | 47.8 → 28.1 |
| decontx_raw_tenx_opatagonica | 35.3 → 36.4 | 0.67 → 0.43 | 233 → 37.1 | 168 → 0.789 | 1,692,000 → 8,829 | 25.4 → 11.4 |
| decontx_raw_tenx_amellifera | 234 → 215 | 5.17 → 2.30 | 820 → 215 | 472 → 2.37 | 5,945,000 → 5,706 | 103 → 52.6 |
| decontx_raw_emptydrops_sscovelli | 216 → 190 | 2.92 → 2.02 | 776 → 191 | 517 → 1.93 | 5,682,000 → 5,259 | 83.5 → 48.3 |

The whole rule in one process (`p`) at 32 threads, before → after:

| object | decontX: CPU s | decontX: kernel s | decontX: wall s | emptyDrops: CPU s | emptyDrops: kernel s | emptyDrops: wall s |
|---|---|---|---|---|---|---|
| SRR18256555 | 68 → 23.9 | 39.6 → 0.791 | 9.9 → 6.66 | 34.4 → 22.2 | 10.4 → 0.776 | 6.25 → 4.81 |
| ghirsutum2 | 345 → 125 | 197 → 2.02 | 52.2 → 37.7 | 318 → 119 | 179 → 2.21 | 40.8 → 28.2 |
| 10xmousebrain | 568 → 194 | 334 → 3.58 | 61.2 → 39.2 | 534 → 133 | 363 → 2.55 | 43.8 → 26 |
| opatagonica | 352 → 100 | 179 → 2.5 | 42.6 → 21 | – | – | – |
| amellifera | 1,165 → 345 | 593 → 5 | 145 → 73.1 | 1,866 → 509 | 1,260 → 8.01 | 147 → 94.8 |
| sscovelli | 1,156 → 553 | 550 → 5.95 | 140 → 100 | 1,313 → 522 | 740 → 5.52 | 114 → 71.6 |
| sc109 | – | – | – | 151 → 73.7 | 78.3 → 2.81 | 21.3 → 16.9 |

- **At 32 threads** the kernel's share is gone: 0.3–8 s of kernel time in every variant against 10–1,765 s, and 1,500–47,000 context switches against 0.17–20 million. `scrust decontx` now uses 1.01–1.02× its one-thread CPU time and finishes 2.5–4.2× sooner than at one thread (1.4–2.8× before); every other variant uses 1.00–1.26× (up to 13× before). The whole rule in one process finishes 1.4–2.0× sooner than before for decontX and 1.3–1.7× for emptyDrops.
- **decontX's peak** at one thread falls 1.4–3.6× without the raw matrix held whole; emptyDrops alone 1.4–1.5×, as its raw matrix's text is no longer decompressed whole. The clustering's peak (`c`) is unchanged.
- **At one thread** wall times fall 0–18% in most variants. Writing still takes most of `scrust decontx`'s time (148 of 215 s on amellifera): the same bytes need the same LZ77 search, so the encoder's speed bounds it. A faster compressor would change every `.gz` output and its recorded hash. On opatagonica `c1`, `u1` and `p1` took 1.03–1.25× longer, on another node; the earlier repeats spread as widely (45–58 s for `c1`).

### Workflow steps not yet ported

R's CPU seconds for the steps inside the benchmarked scripts that no port covers yet (median of the same 3 runs). SoupX left this table in M46: its rows are [above](#soupx-m46). This is today's cost for the ports still to come; each port moves its rows into a table of its own above.

| R step | rule (script) | CPU s, by object |
|---|---|---|
| RunUMAP | every clustering rule; the DoubletFinder, scDblFinder, decontX and SoupX rules | clustering 9.4–95.7; DoubletFinder 7.6–81.4; scDblFinder 11.1–93.3; decontX 8.5–95.6; SoupX 4.8–93.3 |

Not measured yet: CellBender (GPU), the marker steps (FindMarkers) and the post-hoc filtering.

## Updating this page

- **With each port:**
  1. Benchmark the R step and the port with this method.
  2. Add the tool's rows, using these columns, and its elapsed times.
  3. Move it out of the not-yet-ported table.
  4. Update the findings and the date.
  5. Record the scrust commit and the R env.
- **Chained tools:** a tool that hands its result to the next in memory gets a row next to the same tools run as separate commands, with one binary for both, as M15's DoubletFinder rows do. That row measures what the in-process hand-off saves.
- **The harness** is `validation/benchmark/` (since M15): submit its jobs from the repository's top directory, with the binary as `SCRUST_BIN`; `VARIANTS` re-measures some of a repeat's variants with a later binary, for the variants whose code it changes.
- **The parallel writer** was re-measured for decontX and emptyDrops in M40; the clustering chain's, DoubletFinder's and scDblFinder's rows still show the earlier writer.
- **Re-run everything** only if the method changes, such as another node type or R env, and say so here.
