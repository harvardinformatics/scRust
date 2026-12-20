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
