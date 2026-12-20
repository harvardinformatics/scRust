# `scrust validate`: checking outputs

`scrust validate` is scRust's validation tool. One subcommand is for everyone: `validate manifest` checks that an output directory still matches its manifest. The others compare a scrust run with an R reference run, for scRust's own validation (docs/PLAN.md A4; the reports in [docs/validation/](../validation/)).

## `scrust validate manifest`

```bash
scrust validate manifest --dir cl
```

| option | what |
|---|---|
| `--dir <dir>` | a scrust output directory |
| `--json <file>` | also write the result as JSON |

It checks that `summary.json`'s manifest describes the directory: every file listed once, every listed file present with its size and SHA-256, every role, scale and format known, every identifier file listed, the naming rules that keep normalised data from being read as raw counts (no 10x file name outside raw counts, no normalised file whose name ends in `matrix.mtx(.gz)`), and, recursively, every nested output against its own manifest. Exit status 0 when the directory matches, 1 otherwise. Run it after copying or moving an output, before handing it on.

## Comparisons with R (for validation)

| subcommand | compares |
|---|---|
| `scrust validate doubletfinder --candidate <dir> [--reference <R run>] [--reference-stages <dir>] [--saved <dir>]` | a `scrust doubletfinder` run with an R run (its files byte for byte, its `result` field by field), with an instrumented R run's stage dumps (every stage bit for bit), and with the workflow's saved output (`--saved`) |
| `scrust validate scdblfinder --candidate <dir> [--reference <R run>] [--saved <dir>]` | a `scrust scdblfinder` run with an R run of the workflow's call (`cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv` byte for byte, or column by column against the floor across kernels; its `result` field by field), and with the workflow's saved output (`--saved`: the doublet set, the singlets, their counts, and scDblFinder's messages in the job's log) |
| `scrust validate emptydrops --candidate <dir> [--reference <R run>] [--saved <dir>]` | a `scrust emptydrops` run with an R run of the workflow's call (`emptydrops.tsv.gz` and `ambient.tsv` byte for byte, the called barcodes at the run's `--fdr`, `cells/` entry by entry, its `result` field by field; emptyDrops uses no BLAS, so every check is exact on any kernel), and with the workflow's saved `<sample>_emptydrops_filtered_matrix/` (`--saved`: the called barcodes, their counts and `features.tsv`) |
| `scrust validate decontx --candidate <dir> [--reference <R run>] [--saved <dir>]` | a `scrust decontx` run with an R run of the workflow's call (`contamination.tsv`'s five columns line by line, `phi.tsv.gz`, `eta.tsv.gz` and `loglik.txt` byte for byte, `decontaminated_unrounded/` and `decontaminated/` entry by entry, `umap.tsv` when both ran under the same OpenBLAS kernel, its `result` field by field; the decontamination uses no BLAS, so those checks are exact on any kernel), and with the workflow's saved object's RNA counts (`--saved`, an export of them: `decontaminated/`'s barcodes, every entry, and Seurat's row names) |
| `scrust-soupx validate --out <dir> [--reference <R run>] [--saved <dir>]` | a `scrust-soupx` run (SoupX's program of its own, [soupx.md](soupx.md#checking-a-run-against-r-scrust-soupx-validate)) with an R run of the workflow's calls (the tables byte for byte, `corrected_unrounded/` and `corrected/` entry by entry; SoupX uses no BLAS, so every check is exact on any kernel), and with the workflow's saved object's RNA counts (`--saved`, an export of them: `corrected/`'s barcodes, every entry, and Seurat's row names). It prints a JSON report |
| `scrust validate sctransform --input <10x dir> --stages <R stage dir> [--mode both\|teacher\|chained] [--contexts <ctx,...>]` | SCTransform in every context of an instrumented DoubletFinder run, teacher-forced and chained |
| `scrust validate pca --input <10x dir> --stages <R stage dir> [--mode ...] [--contexts ...]` | RunPCA the same way |
| `scrust validate neighbors --reference <R run> --candidate <dir>` | a `scrust neighbors --annoy yes` run with R's FindNeighbors (the index byte for byte, every neighbour, both graphs) |
| `scrust validate cluster --reference <R run> --candidate <dir> [--optimizer <dir>] [--panel <tsv> --object <name>] [--saved <dir>] [--saved-kernel <name>] [--counts <10x dir>]` | a `scrust cluster` run with an R run of the workflow's chain, stage by stage, and with the saved object (`--saved`) |

`scrust validate cluster` adds checks for what the candidate ran with: K10, the corrected counts, when it ran with `--export`; with `--optimizer`, every random start's partition when it ran with `--keep-stages`. Each takes `--json <file>` and `--markdown <file>` for its report, and `--threads N` where it computes. The comparisons are graded by kernel: exact when both runs recorded the same OpenBLAS kernel, otherwise the checks that pass through BLAS are graded against the R-vs-R floor in `validation/tolerances.toml` and the report says so. Exit status 0 when nothing differs beyond what the grading allows, 1 otherwise. `scrust validate --help` describes every check.

`scrust validate cluster` matches R's rows by Seurat's feature names: it maps the candidate's names (`features.tsv`'s column 2, as written) to Seurat's by feature id, through the counts' features file (`--counts`, the candidate's recorded input, R's `run.input`, or an export's `counts/`), before matching R's rows by name: the PCA's loadings' features, `scale.data`'s rows (`sct/scale_data.npy`), and K10's model genes (`sct/sct_features.tsv.gz`, renamed by `sct/gene_attr.tsv`'s ids; K10's teacher check accepts either name). So a repeated symbol is not reported as a difference ([formats.md](formats.md#feature-names)).

## Checking this guide

`validation/python/check_docs.py` checks this guide against real outputs: every output table's files, roles and columns against the runs' files, manifests and headers (both ways: no undocumented file); every option a page names against the command's `--help` (both ways); every `scrust` command line in a `bash` block against the commands that were run (`validation/docs/runs.sh`); and every R and Python block, run as written. Every milestone that adds or changes a tool, a file or a loader updates these pages and re-runs it (docs/PLAN.md A7, step 7):

```bash
SCRUST_BIN=<binary> SCRUST_SOUPX_BIN=<scrust-soupx binary> sbatch validation/slurm/m14b_runs.sbatch <label> portable
SCRUST_BIN=<binary> SCRUST_SOUPX_BIN=<scrust-soupx binary> sbatch validation/slurm/m14b_runs.sbatch <label> production
sbatch validation/slurm/m14b_examples.sbatch <label> portable
sbatch validation/slurm/m14b_examples.sbatch <label> production
validation/docs/render_mermaid.sh <render dir>
PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/check_docs.py check --runs data/m14b/runs/<label> --examples data/m14b/examples/<label> --mermaid <render dir>
```

The examples need their profile's runs first; the render needs the docs env (`envs/docs.yml`, then `validation/docs/setup_mermaid.sh`).
