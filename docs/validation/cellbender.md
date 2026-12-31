# CellBender (Step 7)

Validation of the CellBender port (docs/PLAN.md Part H), milestone by milestone. Every file is listed in [`validation/manifest.toml`](../../validation/manifest.toml) (`milestone = "M47"` onwards).

## M47: planning, and CellBender's speed on CPU

M47 is Part H, the plan. Its findings are recorded there (H1, H2). One probe ran CellBender itself, to answer A7's question before committing to a port: how fast is CellBender without a GPU?

**The probe** ([`m47_cpu_probe.sbatch`](../../validation/slurm/m47_cpu_probe.sbatch), job 3936306):
- the workflow's pinned image (CellBender 0.3.2, torch 1.13.1, pyro 1.8.6), without `--cuda`, `--cpu-threads 32`, on Xeon 8480CL nodes;
- three samples' raw matrices, `--learning-rate 0.0001`, and 10 epochs instead of 150;
- not a reference run: its outputs are not the workflow's and are kept only as the probe's record (`data/cellbender/m47/probe/<sample>/`).

| Sample | Barcodes analysed (cells + others; empties) | Genes | GPU s/epoch (production) | CPU s/epoch | Posterior + MCKP on CPU | Wall time, 10 epochs | Peak RSS |
|---|---|---|---|---|---|---|---|
| nvectensis | 2,205 + 5,695; 40,823 | 15,610 | 1.4 | 48.1 | 3.6 min | 13.7 min | 3.7 GiB |
| sc109 | 1,900 + 13,762; 76,036 | 24,181 | 3.6 | 121.2 | 9.6 min | 34.0 min | 11.0 GiB |
| obOLsample1 | 8,609 + 16,386; 44,162 | 14,786 | 4.5 | 75.5 | 20.3 min | 34.6 min | 17.5 GiB |

- **The preprocessing is the same on the CPU:** the analysed barcodes and genes equal the production logs' on all three.
- **Per epoch, CellBender's CPU path is 17–34× slower than its GPU path.** At 150 epochs that is 2–5 h, against 6.5–30 min for the whole GPU job. It used about 19 of the 32 cores (`time.txt`).
- **The MCKP estimator runs on the CPU in both** (sc109: 181 s here, 215 s in the GPU job).
- **What a CPU port is up against:** about 6e12 flops per epoch on sc109. That is about 50 Gflop/s for torch's CPU path and 1.6 Tflop/s for the GPU, while the node's float32 GEMM peak is near 4 Tflop/s. Whether a Rust implementation gets close is M48's probe P4 (Part H, H-1).

**From the production records** (PLAN H1):
- **CellBender repeats itself on the A100s:** 22 samples' first runs (2026-08-03) and later runs left byte-identical metrics and cell barcodes.
- **Stale or absent files:** the workflow's `results/cellbender/` holds the first runs' `_metrics.csv`, `_cell_barcodes.csv`, `.pdf` and `.log`, which are stale for the three samples whose re-run was kept and absent for five samples added later. The kept runs' own files are in `scratch/cellbender/`.

## M48: reference data, the floor, and the speed probe (P4)

M48 makes Part H's reference data (H4) and answers H-1's question: is a CPU port fast enough to be worth it? The new runs were approved by the user on 2026-12-21 (H-5): 63 GPU runs (T and the 8 P samples, each as `prod`, `inst` and `seed1`–`seed5`) and CellBender's own CPU path on T and 6 P samples. All runs use the workflow's pinned image, and each runs in its own directory (`data/cellbender/m48/runs/<sample>/<variant>/`).

### The panel

[`validation/cellbender_panel.tsv`](../../validation/cellbender_panel.tsv) ([`m48_panel.py`](../../validation/python/m48_panel.py)) lists the 30 samples. For each it gives:
- the input, and the outcome of the adaptive step;
- the kept run and its learning rate;
- the priors, the barcodes and the genes analysed, from the kept logs;
- the time per epoch, the epochs, the training and MCKP times.

Outcomes:
- 24 samples were normal on the first try;
- 3 were re-run and kept the re-run (5e-05);
- 3 were re-run without resolving, and kept the first run.

Sacct no longer holds the production jobs, so their nodes and memory are not in the table. Findings:
- **amellifera and zmaysGSM5552419's kept runs trained no epochs.** They loaded a finished checkpoint, and their logs show 0 epochs. Their outputs are those of an earlier run whose log is gone. M53 compares against their outputs as they stand.
- **Tier T's workflow reference is unusable.** The workflow's test run resumed from an existing `ckpt.tar.gz`, and its `.h5` outputs were later replaced by 165–170-byte stubs ("fake … cellbender output"). M48's `prod` run on T is tier T's reference.

### Determinism on the A100s

- **The production command repeats itself bit for bit:**
  - `prod` again equals the August production runs of nvectensis and SRR18256555 (losses, metrics, barcodes);
  - on all nine samples, the instrumented run (`inst`, through [`cellbender_launch.py`](../../validation/python/cellbender_launch.py)) equals `prod` byte for byte in every dataset of the three `.h5` outputs (the posterior included) and both CSVs;
  - on the eight P samples, the kept production run (`kept`) equals `prod` byte for byte in the same way (T has no usable kept run).
- **The dumps are therefore CellBender's own.** `inst` writes the RNG states after each draw group, the trimming's indices and priors, the loaders' orders, the initial weights, the weights at epochs 1, 2, 10, 50, 100 and 150, the per-step and per-epoch losses, and the MCKP targets. M49–M52 check against them.
- **The batching is now known exactly:**
  - batch = min(256, ⌊0.9N/2⌋); the cells take ⌊0.8·batch⌋ rows, and the empties ⌊0.25⌋ of that, so B = 255 rows on every P sample;
  - the last batch is dropped if it has fewer than 4 rows.

  The probe's step counts equal the instrumented runs' steps per epoch, within the train/test split's rounding (test 3/3, nvectensis 35/35, sc109 69/70, SRR18256555 48/48, chickenamygdala 56/56, obOLsample1 110/111, sscovelli 124/124).

### The floor

[`m48_floor.py`](../../validation/python/m48_floor.py) (job 4125600, job 4155257 with the CPU runs, and job 5183858 with the CPU run counted; the tables are the last's) compares each run against `prod`. Each sample's floor is the largest difference over the floor runs (the five other seeds, and CellBender's CPU path where it ran; see below), in `data/cellbender/m48/floor/floor.tsv`, with every run's values in `floor_long.tsv`.

| Sample | Cells: Jaccard distance | Cells called, rel. | Cell calls flipped | Ambient profile, TV | Counts removed, rel. | Removed per cell, L1 (rel.) | Removed per gene, L1 (rel.) |
|---|---|---|---|---|---|---|---|
| test | 0.0036 | 0.0036 | 0.0026 | 0.014 | 0.013 | 0.19 | 0.012 |
| nvectensis | 0.0016 | 0.00045 | 0.00089 | 0.019 | 0.0033 | 0.19 | 0.0059 |
| sc109 | 0.125 | 0.137 | 0.090 | 0.017 | 0.093 | 0.14 | 0.019 |
| SRR18256555 | 0.0077 | 0.0016 | 0.0076 | 0.014 | 0.0072 | 0.12 | 0.0060 |
| chickenamygdala | 0.069 | 0.064 | 0.057 | 0.013 | 0.050 | 0.082 | 0.0056 |
| obOLsample1 | 0.065 | 0.067 | 0.063 | 0.0079 | 0.043 | 0.063 | 0.016 |
| ghirsutum2 | 0.00076 | 0.00069 | 0.00072 | 0.030 | 0.0027 | 0.27 | 0.0076 |
| eberryi | 0.00038 | 0.00013 | 0.00035 | 0.027 | 0.00066 | 0.21 | 0.011 |
| sscovelli | 0.041 | 0.033 | 0.030 | 0.0086 | 0.027 | 0.074 | 0.0059 |

- **The floor is wide, and differs from sample to sample.**
  - Where cells and empties separate cleanly, the cell calls hardly move across seeds (nvectensis, ghirsutum2, eberryi: under 0.2% flipped).
  - Where they do not, 5–9% of the calls flip (sc109, obOLsample1, chickenamygdala).
  - On every sample, some droplet's cell probability moves by 0.8–1.0 between seeds.
  - The counts removed per cell move by 6–27% (L1 over the total).
- **eberryi's test ELBO is not stable in CellBender itself.** Its last test loss is 2.2e9 in `prod` and runs from 4.5e6 to 1.3e15 across the seeds, while the training loss agrees to 0.07%. A few held-out droplets dominate it. That check is graded on the other samples only.
- **CellBender's CPU path (seed 1234, `cpu`) against the GPU run** (job 4155257, the floor run again once the CPU runs had ended):

  | Sample | Jaccard | Cells called, rel. | Calls flipped | Removed, rel. | Removed per cell, L1 | Outside the five seeds' floor |
  |---|---|---|---|---|---|---|
  | test | 0 | 0 | 0 | 0.0061 | 0.16 | none |
  | nvectensis | 0.00045 | 0.00045 | 0.00025 | 0.0023 | 0.15 | none |
  | sc109 | 0.068 | 0.060 | 0.045 | 0.042 | 0.089 | none |
  | SRR18256555 | 0.0064 | 0.0013 | 0.0063 | 0.0024 | 0.077 | none |
  | chickenamygdala | 0.069 | 0.064 | 0.057 | 0.050 | 0.059 | 5 checks, 1.05–2.4× the floor (cells called 2.4×, counts removed 2.1×) |
  | obOLsample1 | 0.028 | 0.0044 | 0.027 | 0.0014 | 0.063 | removed per cell, L1, 1.003× |
  | sscovelli | 0.041 | 0.033 | 0.030 | 0.027 | 0.060 | 5 checks, 1.07–2.3× the floor (cells called 2.3×) |

  - On another kernel, CellBender with the same seed is a different run. It is about as far from the GPU run as another seed, and not closer.
  - **The five-seed floor is narrower than CellBender's own variation.** CellBender itself, on the CPU, falls outside it on three of seven samples, by up to 2.4×.
  - So a port that follows CellBender exactly would fail some checks of a floor taken as the maximum over five seeds.
  - **The CPU run is therefore counted among the floor runs**, by the user's decision of 2026-12-25 (the user's words: "Count CPU run in floor").
    - Each floor is the maximum over `seed1`–`seed5` and `cpu`.
    - ghirsutum2 and eberryi, which have no CPU run (H-5), keep the five seeds' floor.
    - The floor table above is this floor. Of the 7 samples, it moves on chickenamygdala, sscovelli and, in its fourth digit, obOLsample1.

### Reading and writing `.h5` (H-3)

`crates/hdf5io` declares libhdf5 2.2.0's C API itself (GPL-2.0-or-later, no crates.io dependencies; H-3 as amended). It is a re-entrant lock around the library, which is not thread-safe per call, and it covers:
- groups, datasets and attributes;
- numbers of every width;
- fixed and variable-length strings (NULLTERM as PyTables writes them, NULLPAD as rhdf5 writes them);
- chunked, compressed and extendable layouts.

Its tests:
- `crates/hdf5io/tests/roundtrip.rs`;
- `tests/tenx.rs`:
  - the test sample's `.h5` against its Matrix Market directory;
  - CellBender's own output read back;
  - the ignored test, run by [`m48_h5.sbatch`](../../validation/slurm/m48_h5.sbatch), job 4122182: **all 30 panel inputs equal their directories** (226 s).

### P4: the speed probe

`crates/cellbender/src/probe.rs` and [`examples/p4.rs`](../../crates/cellbender/examples/p4.rs) run one training step at CellBender's shapes on each sample's top G genes and N droplets. This is not CellBender's model: it times the work that dominates it. A step is:
- the 4 forward and 7 backward G-wide GEMMs (OpenBLAS sgemm);
- the negative-binomial likelihood over 2·B·G entries and its gradient;
- batchnorm, dropout;
- ClippedAdam over the G-wide weights.

It leaves out the small layers, the guide and pyro's overhead, so it is a lower bound. Job 4124754 (holy8a24205, Xeon 8480CL, 32 cores, OpenBLAS's own SapphireRapids kernel) ran 16 threads of its own and 16 BLAS threads, 10 steps per sample:

| Sample | G | B × batches | P4 s/epoch (1 thread) | P4 s/epoch (16 + 16) | GPU s/epoch | Ratio | Gflop/s in GEMM |
|---|---|---|---|---|---|---|---|
| test | 529 | 171 × 3 | 0.10 | 0.05 | 0.1 | 0.5× | 134 |
| nvectensis | 15,610 | 255 × 35 | 29.7 | 5.10 | 1.4 | 3.6× | 670 |
| sc109 | 24,181 | 255 × 70 | 116.7 | 14.08 | 3.6 | 3.9× | 831 |
| SRR18256555 | 16,418 | 255 × 48 | 44.9 | 6.90 | 2.0 | 3.5× | 747 |
| chickenamygdala | 20,486 | 255 × 56 | 65.3 | 10.45 | 2.6 | 4.0× | 679 |
| obOLsample1 | 14,786 | 255 × 111 | 111.7 | 13.76 | 4.5 | 3.1× | 892 |
| ghirsutum2 | 47,379 | 255 × 277 | 829.5 | 89.87 | 20.9 | 4.3× | 1,029 |
| eberryi | 9,541 | 255 × 293 | 176.8 | 32.82 | 10.7 | 3.1× | 608 |
| sscovelli | 20,870 | 255 × 124 | 176.9 | 22.99 | 5.9 | 3.9× | 891 |

- **The threads:** job 4124755 (holy8a24208) on sc109 and ghirsutum2, with 8–32 BLAS threads × 8–32 of the probe's own:
  - 16 + 16 was best (sc109 9.40 s, ghirsutum2 65.5 s per epoch);
  - 32 BLAS threads was the worst on both samples (21–28 s and 110–135 s). OpenBLAS's threads spin after each product and take the cores the elementwise work needs;
  - the same configuration ran 1.4–1.5× faster on that node than in job 4124754.
- **sgemm is identical at 1 and 16 threads under the SapphireRapids kernel** on every sample. Under the Haswell kernel (the login node), 1 and 2 threads differed. A port's `--threads` check (H5) holds on the production profile. On the portable profile the thread count enters the results.
- **Against CellBender's own CPU path** (M47, same node type): sc109 121 s against 14 s per epoch, 5–9× faster.
- **The whole run.** The GPU job's wall time is 150 epochs of training plus the posterior and MCKP, which run largely on the CPU in either case. Replacing the training with P4's epochs, and keeping the rest at the GPU job's times, gives a lower bound on a port's run:

  | Sample | GPU job (training + rest), min | Port's estimate, min | Ratio |
  |---|---|---|---|
  | nvectensis | 6.8 (3.5 + 3.3) | 16.0 | 2.4× |
  | sc109 | 20.6 (9.0 + 11.6) | 46.8 | 2.3× |
  | SRR18256555 | 9.9 (5.0 + 4.9) | 22.1 | 2.2× |
  | chickenamygdala | 15.6 (6.5 + 9.1) | 35.3 | 2.3× |
  | obOLsample1 | 30.4 (11.2 + 19.2) | 53.6 | 1.8× |
  | ghirsutum2 | 121.0 (52.2 + 68.7) | 293.4 | 2.4× |
  | eberryi | 41.3 (26.8 + 14.6) | 96.6 | 2.3× |
  | sscovelli | 35.2 (14.8 + 20.5) | 78.0 | 2.2× |

  These estimates are at job 4124754's speeds. At job 4124755's they would be about 1.5–2×.

  What the estimate leaves out:
  - the layers and the guide that P4 omits (P4 is a lower bound);
  - the posterior sampling, which runs on the GPU in CellBender's job (P4 does not time it).

### Wall time and memory of CellBender's own runs

| Sample | GPU `prod`: wall, peak RSS | CellBender on CPU, 32 cores: wall, peak RSS |
|---|---|---|
| test | 0:59, 2.9 GiB | 2:02, 0.7 GiB |
| nvectensis | 6:46, 4.0 GiB | 2:00:15, 3.8 GiB |
| sc109 | 20:35, 14.2 GiB | 6:51:45, 13.2 GiB |
| SRR18256555 | 9:54, 5.3 GiB | 1:37:21, 4.2 GiB |
| chickenamygdala | 15:38, 7.9 GiB | 2:09:51, 6.6 GiB |
| obOLsample1 | 30:27, 19.4 GiB | 5:55:46, 18.3 GiB |
| ghirsutum2 | 2:00:58, 16.7 GiB | not run (H-5) |
| eberryi | 41:20, 12.3 GiB | not run (H-5) |
| sscovelli | 35:14, 16.4 GiB | 8:15:19, 16.2 GiB |

The GPU runs' RSS is host memory. Billing for the jobs: 840 for a GPU job, 25 for a 32-core job (M47).

## M49: reading, priors, trimming, the streams and the initial weights

M49 ports CellBender's deterministic start (docs/PLAN.md H1 steps 1–4, H2) and checks every value of it against CellBender:
- **[`dataset.rs`](../../crates/cellbender/src/dataset.rs):** the features kept, the priors (`data/priors.py`), the noiseless features trimmed, the analysed barcodes and the empty pool, and `chi_ambient` and `chi_bar`.
- **[`loaders.rs`](../../crates/cellbender/src/loaders.rs) and [`rng.rs`](../../crates/cellbender/src/rng.rs):**
  - numpy's legacy `RandomState`;
  - the data loaders' draws from the seed to the end of training: the training/test split, the shuffles, `len(train_loader)`'s pass, one `choice` of empties per batch, the test passes.
- **[`weights.rs`](../../crates/cellbender/src/weights.rs):** torch's CPU generator and the eleven `nn.Linear` layers' initial weights, in construction order.
- **numpy's numerics,** in their exact order of operations:
  - [`npsort.rs`](../../crates/cellbender/src/npsort.rs): numpy 1.21.6's introsort `argsort` and `sort`;
  - [`npmath.rs`](../../crates/cellbender/src/npmath.rs): its AVX512F `exp` and `log`;
  - [`npnum.rs`](../../crates/cellbender/src/npnum.rs): pairwise reductions, `histogram`, `linspace`, `arange`, scipy 1.7.3's `gaussian_kde`.

### What CellBender's numerics turned out to be

- **numpy's `log` and `exp` are not the C library's.**
  - On the workflow's AVX512 nodes, numpy 1.21.6 runs its own AVX512F kernels (`loops_exponent_log.dispatch.c.src`).
  - Against the image's glibc 2.27 they differ in the last bit on 776,631 of the integers 1 to 3,000,000.
  - Ported lane by lane, they equal numpy on about 25 million values: integers 1 to 5,000,000, 10 million of each over the whole range, and special values. That includes numpy's scalar, 0-d, short-array (masked-tail) and strided-input routes (`tests/npmath.rs`).
  - For x within 1/16 of 1, numpy's kernel calls the C library's `log`. In the image that is glibc 2.27's, which is correctly rounded, so `npmath` rounds that range correctly itself.
- **The order of tied droplets is numpy's introsort's.** `np.argsort(counts)[::-1]` decides the analysed barcodes. The port of `quicksort.c.src` and `heapsort.c.src` equals numpy on 2,419 cases (`tests/npsort.rs`), including:
  - the test sample's and sc109's per-barcode counts (2,247,864 barcodes);
  - inputs that send it to heapsort.
- **numpy's float64 reductions run in chunks of 8,192 elements, even without a cast.** Each chunk is summed pairwise, then added to the total in turn. Summing the whole array pairwise in one call differs on sscovelli's `d_std` (the standard deviation of 20,000-odd log counts) in its last two digits.
- **torch's `uniform_` rounds once.** `x * (to - from) + from` is a fused multiply-add in torch 1.13.1's CPU build: the initial weights equal CellBender's with it and differ without it.
- **The C library's `log10`, `pow` and `exp`** (in scipy's KDE and numpy's `logspace`) are the host's glibc 2.28 here, against the image's correctly rounded glibc 2.27. No output depends on the difference on any of the 39 samples.

### The checks

[`m49_check.sbatch`](../../validation/slurm/m49_check.sbatch) runs [`examples/m49_check.rs`](../../crates/cellbender/examples/m49_check.rs) (job 5496135; table `data/cellbender/m49/check/checks_5496135.tsv`):

| Tier | Against | Checks | Differing |
|---|---|---|---|
| T and the 8 P samples | the instrumented runs' dumps (M48) and `prod`'s `.h5` | 3,105 | 0 |
| The 30 panel samples | the kept runs' `.h5` (`metadata/barcodes_analyzed_inds`, `features_analyzed_inds`) and their logs (the panel table) | 330 | 0 |

**Against the dumps**, each sample checks:
- the analysed barcodes, the analysed features and the empty pool, in order;
- `chi_ambient` and `chi_bar` to the float32 bit;
- the eleven priors to the float64 bit;
- `empty_UMI_threshold`, the low-count cutoff and the largest count;
- numpy's whole MT19937 state at each of:
  - the seed;
  - after the dataset;
  - the second seed;
  - before and after the loaders;
  - after `len(train_loader)`;
  - the start and end of all 150 epochs;
- the loaders' index lists, and those of epochs 1–3;
- the decoder's initial `state_dict`;
- torch's CPU generator after all eleven layers are built.

The encoders' initial weights are not in CellBender's `state_dict`, because `CompositeEncoder` is a dict. They are drawn from the same stream before the decoder's, and the decoder's weights and torch's final state match, so they are covered too.

**Against the panel**, each sample checks:
- the analysed indices of the kept run's `.h5`;
- the features with counts and the features analysed;
- the count priors as logged;
- the low-count cutoff;
- the probable cells, additional barcodes and empty droplets;
- the largest surely-empty count.

amellifera's and zmaysGSM5552419's kept runs loaded a finished checkpoint, and their indices agree as well.

**Tests:**
- `tests/m49.rs` repeats the tier-T checks under `cargo test` when the test data and M48's dumps are present; CI skips it.
- The numpy vectors are recorded by [`m49_vectors.sbatch`](../../validation/slurm/m49_vectors.sbatch) (job 5495162). The job regenerated the subagents' first copies byte for byte.

## M50: the estimator, the outputs and count data out

M50 ports what CellBender does once it has a posterior (docs/PLAN.md H1 steps 7–8, H6), and checks it against CellBender's own files:
- **[`estimate.rs`](../../crates/cellbender/src/estimate.rs):**
  - the posterior's dense chunks (`chunked_iterator`);
  - the noise targets per gene (`compute_mean_target_removal_as_function` with the Mean estimator);
  - the MCKP estimator (`mckp_noise_given_log_prob_tensor`, in gene chunks);
  - the denoised counts, with the features not analysed restored from the raw counts.
- **[`outputs.rs`](../../crates/cellbender/src/outputs.rs):** CellBender's output files from the inputs, the posterior file, the global latents and the learning curve:
  - `.h5` and `_filtered.h5`;
  - `_posterior.h5`, rewritten;
  - `_metrics.csv` and `_cell_barcodes.csv`;
  - count data out, as two directories:
    - `denoised/`, the filtered file's counts;
    - `cells/`, the raw counts of the called cells, as the workflow's `cellbendercells_matrix.R` writes them.
- **[`pytables.rs`](../../crates/cellbender/src/pytables.rs):** PyTables 3.7.0's on-disk layout, written through `hdf5io`:
  - chunk shapes (`calc_chunksize`);
  - the maximum dimensions;
  - the filters;
  - the attributes and their character sets.

### What CellBender's last steps turned out to be

- **The cell-level metrics use only the cells' counts.** `csr_set_rows_to_zero` zeroes the raw matrix's non-cell rows in place before the metrics are computed. `total_raw_counts` and the per-droplet `background_fraction` therefore count only the cells' counts.
- **The noise targets need no GPU.** The Mean estimator runs on the GPU in production (`exp(log_prob) @ arange`, float64), and its targets are cast to float32 and summed per gene. Computed in Rust in the same order, the targets equal the instrumented runs' dumps on all 9 samples to the float64 bit (347,265 genes).
- **MCKP's ties follow pandas.** Each gene's `nsmallest` uses pandas 1.3.5's `SelectNSeries`: a k-th smallest, then a stable mergesort. Its ties keep the order of the frames (the positive steps, then the negative ones). The port passes CellBender's own `test_mckp`, all six cases, with one and two chunks.
- **PyTables' layout is part of the output.** The datasets of CellBender's files are written with:
  - PyTables' chunk shapes (65,536 × 2^zone bytes);
  - deflate 1 and shuffle (the barcodes without shuffle);
  - CArray attributes in ASCII, but group and Array attributes in UTF-8.
  
  The port writes the same layout, so every dataset's dtype, shape, maximum shape, storage and attributes match CellBender's.

### The checks

[`m50_check.sbatch`](../../validation/slurm/m50_check.sbatch) runs [`examples/m50_check.rs`](../../crates/cellbender/examples/m50_check.rs) on Haswell (job 5710773; table `data/cellbender/m50/check/checks_5710773.tsv`):

| Tier | Against | Checks | Differing |
|---|---|---|---|
| T and the 8 P samples | the instrumented runs (M48): their dumped noise targets and their output files; `cellbendercells/` where the workflow has it | 917 | 0 |
| The 30 panel samples | the kept runs' output files and the workflow's `cellbendercells/` | 3,048 | 0 |

Each sample checks:
- every member, dtype, shape, maximum shape, storage layout and attribute of `.h5`, `_filtered.h5` and the rewritten `_posterior.h5`, with every value compared bitwise;
- `_metrics.csv` and `_cell_barcodes.csv`, byte for byte;
- `denoised/` against `_filtered.h5`'s counts, and `cells/` against the workflow's `<sample>_cellbendercells_filtered_matrix`: barcodes, features and every entry;
- on T and P, the noise targets against the dump (`mckp/call_1/noise_targets_per_gene.npy`).

T's workflow outputs are stubs, so T has no `cellbendercells/` to compare. The largest sample, raegyptiacus, took 407 s and 17.5 GB in the check, which writes and reads both sides' files.

**Tests:**
- `estimate.rs` carries CellBender's `test_mckp` (`mckp_as_cellbenders_tests`).
- `pytables.rs` checks the chunk shapes against CellBender's files.
- `tests/m50.rs` repeats the tier-T checks under `cargo test` when the test data and M48's runs are present; CI skips it.

## M51: the model, its gradients and training

M51 ports CellBender's model `full` and its training (docs/PLAN.md H1 steps 4–5, H6):
- **[`model.rs`](../../crates/cellbender/src/model.rs):** the model and the guide, one minibatch's loss as pyro's `TraceEnum_ELBO` computes it (the Dice estimator, with `y` enumerated), and its gradients with respect to all 42 parameters. The backward pass is written for this one model, not through a general autodiff framework (H3). It follows torch's autograd operation by operation where the order matters (the NBPC likelihood and the Normal, LogNormal, Gamma and Beta densities), with torch's reparameterised gamma and Dirichlet gradients.
- **[`optim.rs`](../../crates/cellbender/src/optim.rs):** ClippedAdam and OneCycleLR as CellBender builds them (one scheduler per parameter, at the first step), with a correctly rounded cosine.
- **[`train.rs`](../../crates/cellbender/src/train.rs):** the training loop (`run_training`), the test passes every 5 epochs, the decoder's and the encoder's BatchNorm running statistics, and the encoder's latents map (`Posterior._get_latents_map`).
- **[`draws.rs`](../../crates/cellbender/src/draws.rs):** the draws, from counter-based Philox-4x32-10 streams (one per step), so a run is the same at any thread count. They are not torch's streams: a trained model is graded against CellBender's floor (H-2), not bit for bit.
- **[`par.rs`](../../crates/cellbender/src/par.rs):** a persistent thread pool. The matrix products run as single-threaded sgemm tiles of fixed shape on it, so the results do not depend on the thread count. OpenBLAS's own threading does not have that property for the forward shape with K = G.

### What CellBender's training turned out to be

- **`chi_ambient` is a softmax.** pyro's `transform_to(simplex)` is `SoftmaxTransform`, so the unconstrained `chi_ambient` is the log of the simplex, not stick-breaking.
- **The encoders stay in training mode until the posterior.** `CompositeEncoder` is a dict, so `model.train()` and `model.eval()` do not reach the encoders. Their dropout is on in every training step and test pass, and `EncodeNonZLatents`' five BatchNorms update their running statistics (torch's defaults: momentum 0.1, eps 1e-5) at every guide call. `Posterior.__init__` then puts them in eval mode, so the cell probabilities in the output come from the running statistics, without dropout. A first port that kept training mode for the latents map passed every training check but missed the floor on every P sample's cell calls (`data/cellbender/m51/train_v1_trainmode_latents/`, job 6318609).
- **The decoder's BatchNorm is in eval mode in the test passes** (momentum 0.01, eps 0.001).
- **The likelihood's sums need float64.** float32 sums over the genes, in sequence, lose too much: the port sums over genes and droplets in float64. The NBPC backward must follow torch's operations in their order; an analytic form cancels badly for large concentrations.
- **The learning rate needs a correctly rounded cosine.** OneCycleLR calls Python's `math.cos`; the cluster's glibc 2.28 `cos` gives a result one ulp away from it at one step of SRR18256555's schedule, so the port computes a correctly rounded cosine.

### The checks

**One batch** ([`m51_check.sbatch`](../../validation/slurm/m51_check.sbatch), job 6318691; table `data/cellbender/m51/check/onebatch_6318691.tsv`). CellBender runs one batch in its image, CPU only, through [`m51_onebatch.py`](../../validation/python/m51_onebatch.py) (the user's approval of 2026-12-28). The batch is T's and each P sample's first, at the initial point, epoch 10 and epoch 150, in float32 (recorded draws) and float64 (the same draws replayed). The port evaluates the same batch with the same draws. Each quantity (the loss, every site's log-probability sum, every parameter's gradient) is measured against float64:

| | Quantities | Within the criterion |
|---|---|---|
| T and the 8 P samples, 3 points each | 1,755 | 1,755 |

- **Criterion** (the user's decision of 2026-12-29, "Factor 100"): the port's relative error against float64 is at most 100 times torch's own float32 error, or at most 1e-5. PLAN H5's "relative 1e-5" cannot be met by torch itself: its float32 misses it on 918 of the 1,755 quantities.
- **How close:** the median ratio of the port's error to torch's is 1.00; 1,632 of the 1,753 quantities with a nonzero torch error are within 3×, and 43 are above 10×. The five largest ratios (33–90×) are gradients that cancel: `d_cell_scale` (sc109, epoch 10), `d_empty_loc` and `rho_beta` (chickenamygdala, epoch 10), `rho_beta` (ghirsutum2, epoch 150) and `encoder_other.layer3.bias` (SRR18256555, epoch 150). With torch's own `d_empty` values in place of the port's, `d_empty_loc`'s sites match exactly and its gradient does not move: the difference is rounding in a sum that cancels.
- **The loss:** the port's largest relative error against float64 is 1.24e-3, torch's 1.20e-3.
- **Exact checks, from the same job:**
  - the learning rate after every epoch, as float64 bits: 1,350 values, 0 differing;
  - the initial parameters, as float32 bits: 1,648,167 values, 2 differing (sc109's `chi_ambient`, the log of the initial simplex, by one ulp);
  - the parameters after the first step from CellBender's own gradients (ClippedAdam with the schedule): 354,172,437 values, 49,036 differing, by at most 2.3e-2 of that parameter's largest step (sc109's `chi_ambient`; a few ulp of parameters near −10). Elsewhere at most 4.7e-5.

**Trained models** ([`m51_train.sbatch`](../../validation/slurm/m51_train.sbatch), jobs 6392054 and 6392072; `data/cellbender/m51/train/<sample>/grade.tsv`). The port trains each sample for 150 epochs at the kept run's learning rate, on 32 threads (Sapphire Rapids, `OPENBLAS_CORETYPE=auto`). [`m51_grade.py`](../../validation/python/m51_grade.py) measures it from the production run as [`m48_floor.py`](../../validation/python/m48_floor.py) measures CellBender's floor runs, on the 7 checks a trained model gives before the posterior (cells' Jaccard distance, number of cells, largest cell-probability difference, cell-call flips, ambient profile's total variation, and the train and test ELBO at the end):

| Sample | Within the floor |
|---|---|
| T, nvectensis, SRR18256555, chickenamygdala, obOLsample1, ghirsutum2, sscovelli | 7 of 7 |
| eberryi | 6 of 6 (`test_elbo_end_rel` excluded, as for the floor) |
| sc109 | 6 of 7 |

- **sc109's `train_elbo_end_rel`** is 0.0891 against a floor of 0.0825 (seed1's). Its last 10 epochs average −5,371 (sd 51). CellBender's own seed5 averages −5,357 (sd 61) and production −4,932: the port lands among CellBender's seeds, just past the largest of the six. By the user's decision of 2026-12-29 ("Pass as seed spread") it counts as within the seed spread; the floor is unchanged.
- **Thread count** ([`m51_threads.sbatch`](../../validation/slurm/m51_threads.sbatch), job 6562685, after the fix; job 6318692 before it gave the same): T at 1 and 32 threads, and two epochs of sc109 at 8 and 32 threads, give identical learning curves, ambient profiles and cell probabilities.

### Speed (H-1)

Training and the latents map, 32 threads, against the GPU jobs (one A100; [`../../validation/cellbender_panel.tsv`](../../validation/cellbender_panel.tsv)):

| Sample | Port, s/epoch | GPU, s/epoch | Port, training (min) | GPU, whole run (min) | Peak memory (GB) |
|---|---|---|---|---|---|
| nvectensis | 3.5 | 1.4 | 8.7 | 6.6 | 0.9 |
| SRR18256555 | 5.4 | 2.0 | 13.5 | 10.2 | 1.1 |
| chickenamygdala | 6.7 | 2.6 | 16.8 | 13.7 | 1.7 |
| sc109 | 11.1 | 3.6 | 27.8 | 20.9 | 2.1 |
| obOLsample1 | 11.8 | 4.5 | 29.6 | 29.7 | 2.0 |
| sscovelli | 17.6 | 5.9 | 44.2 | 34.5 | 2.4 |
| eberryi | 23.8 | 10.7 | 59.6 | 43.7 | 1.3 |
| ghirsutum2 | 69.5 | 20.9 | 174.2 | 118.9 | 4.1 |

- Per epoch the port takes 2.2–3.3 times the GPU's time.
- The port's training alone takes 1.0–1.5 times the GPU job's whole run (training, a rerun where CellBender made one, and the posterior).
- A whole run's time awaits the posterior (M52). H-1's stop at about 3× is re-checked there.

**Tests:** `cargo test --workspace`, debug and release (job 6392330, `data/m51/cargo_tests/6392330/`): 475 passed and 3 ignored in each, no warnings. `optim.rs` checks the cosine against correctly rounded values and `draws.rs` checks Philox's known answers and the draws' moments.
