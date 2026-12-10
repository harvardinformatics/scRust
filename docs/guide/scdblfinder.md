# `scrust scdblfinder`: scDblFinder 1.24.10

`scrust scdblfinder` runs scDblFinder 1.24.10 as the workflow's `scdblfinder.R` calls it, `set.seed(12345)` then `scDblFinder(sce, BPPARAM = SerialParam())`, on the single-sample path without clusters. Every stage runs in Rust: the features, the artificial doublets, cxds, the normalisation and the PCA, the kNN features, the three rounds of xgboost's cross-validated training (the path of xgboost 3.2.0.1 that scDblFinder reaches), the threshold and the calls. It reproduces R's outputs bit for bit under R's OpenBLAS kernel. It keeps every output of scDblFinder and also writes the singlets' counts as a new 10x directory, `singlets/`, for the next tool.

```bash
scrust scdblfinder --counts input --out sdf --threads 4
```

## Inputs

| option | what |
|---|---|
| `--counts <dir>` | a 10x directory: the RNA counts, stored zeros kept ([formats.md](formats.md#10x-count-directories)). The features' second field names the rows, as `selected_features.tsv` gives them |
| `--input-assay rna\|sct` | `rna` (the default): scDblFinder on the counts given, as the workflow calls it since its fix (`as.SingleCellExperiment(seurat, assay = "RNA")`). `sct`: on SCTransform's corrected counts, made from these counts in the same process, as the workflow called it before its fix (the object's default assay was SCT). The corrected counts are never written as count data; `singlets/` holds the RNA counts on both routes |
| `--sct-params <file.toml>` | with `--input-assay sct`: SCTransform's parameters, in the `[sctransform]` section `scrust cluster --params` reads ([cluster.md](cluster.md#parameters); the workflow's, `seed.use` 12345, by default; `vars.to.regress` is not supported here) |
| `--params <file.toml>` | scDblFinder's other arguments, by R's names, in a `[scdblfinder]` section, each with scDblFinder's default: `nfeatures` (1352), `dims` (20), `includePCs` (19), `k` (the default ks), `artificialDoublets`, `dbr`, `dbr.sd`, `dbr.per1k` (0.008), `iter` (3), `unident.th` (0.2), `removeUnidentifiable` (true), `nrounds` (0.25), `max_depth` (4) |

`--seed 12345` is the `set.seed()` before the call (the workflow's). `--xgb-threads 1` is the thread count whose sums xgboost's port reproduces: xgboost sums its node statistics per thread, so its trees depend on it, and every production job ran with 1. `--threads N` sets the threads of the port's own work (the neighbours, the distances, the columns, xgboost's training, the re-clustering); no result depends on it. The training splits only work whose result does not depend on the split: the five cross-validation folds grow their trees at once, once each round's draws are made in fold order; each tree's split search runs feature by feature; predictions run row by row.

The `--params` file, for example:

```toml
[scdblfinder]
dbr = 0.05
iter = 2
```

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `cells.tsv` | `doublet_calls` | tsv | `barcode`, `scDblFinder.class`, `scDblFinder.score`, `scDblFinder.weighted`, `scDblFinder.cxds_score` | always: every input cell, in input order, with the columns the call adds to `colData` (`singlet` or `doublet`; doubles as `%.17g`) |
| `table.tsv` | `doublet_table` | tsv | `name`, `type`, `weighted`, `distanceToNearest`, `distanceToNearestDoublet`, `distanceToNearestReal`, `nearestClass`, `ratio.k<k>`..., `lsizes`, `nfeatures`, `nAbove2`, `src`, `cxds_score`, `include.in.training`, `score`, `class` | always: `returnType = "table"`'s table, the real cells (`name`: their barcodes) and then the artificial doublets (`rDbl.1`, ...) |
| `selected_features.tsv` | `doublet_selected_features` | tsv | `feature`, `scDblFinder.selected` | always: each row of the counts scDblFinder was given, by name, and whether its feature selection kept it (`rowData`'s column) |
| `messages.tsv` | `messages` | tsv, no header | — | always: the call's messages and warnings, in order: `message` or `warning`, a tab, the text, as the workflow's log holds them |
| `singlets/matrix.mtx.gz` | `raw_counts` | matrix_market | — | always: the RNA counts without the cells called doublets, every kept column exactly as stored, in input order |
| `singlets/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | always |
| `singlets/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | always: the input's feature lines |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |
| `singlets_clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | with `--recluster` ([below](#re-clustering-the-singlets---recluster-singlets_clusters)) |

`singlets/` is the count data out that every scrust tool which filters or corrects counts writes ([README.md](README.md#two-design-rules)): a plain 10x directory, so `Read10X`, `read_10x_mtx`, DropletUtils or `scrust cluster --counts` take it as the next step's input.

### `summary.json`

| member | what |
|---|---|
| `result` | the route, the cells and features, the selected features, the artificial doublets (`n_artificial`), each round's exclusions (`exclusions_per_round`) and training calls (`rounds`: the excluded rows, the training rows, whether it trained, its rounds), the threshold (`threshold`, and `threshold_3` as the log prints it), `n_doublets`, `n_singlets`, `class_levels`, the table's columns, the messages, the digests of the files and of the final `.Random.seed`; with `--recluster`, `recluster`: its `dir`, `n_cells`, `n_clusters` and `seurat_clusters_levels` |
| `run` | the inputs, `parameters` (scDblFinder's by R's names, the route, the re-clustering's after its preset and file), `singlets` (its size), timings and peak memory per phase, `fingerprint` |
| `files` | the manifest, which lists `singlets_clusters/` by its own `summary.json` ([formats.md](formats.md#nested-outputs)) |

## The SCT route (`--input-assay sct`)

Before its fix, the workflow handed scDblFinder the input object's default assay, SCT, so scDblFinder ran on SCTransform's corrected counts. `--input-assay sct` reproduces that call, for comparison with the outputs saved then: the corrected counts are made from `--counts` in the same process, with `scrust cluster`'s SCTransform (the workflow's parameters, or `--sct-params`), and handed to scDblFinder in memory. Every file is as on the RNA route; `singlets/` still holds the RNA counts, as the workflow subsets the whole object.

```bash
scrust scdblfinder --counts input --input-assay sct --out sdf_sct --threads 4
```

## Re-clustering the singlets (`--recluster`; `singlets_clusters/`)

The workflow's `scdblfinder.R` re-clusters the singlets before saving them. With `--recluster`, after the calls, the singlets go from memory through the clustering chain: `SCTransform`, the PCA guard (in `scdblfinder`'s context), `RunPCA`, `FindNeighbors`, `FindClusters` and the silhouette and purity, as `scrust doubletfinder --recluster` does ([doubletfinder.md](doubletfinder.md#re-clustering-the-singlets---recluster-singlets_clusters)).

| option | what |
|---|---|
| `--recluster` | re-cluster the singlets, into `singlets_clusters/` |
| `--recluster-preset workflow\|seurat` | the preset (`workflow` by default: the workflow's calls) |
| `--recluster-params <file.toml>` | a parameter file, as `scrust cluster --params` reads it |
| `--recluster-export` | also the export, as `scrust cluster --export` writes it (`counts/` a copy of `singlets/`, `sct/`, `README.txt`) |
| `--recluster-metadata <tsv>` | `--metadata` for the singlets, by barcode |

```bash
scrust scdblfinder --counts input --out sdf_recl --recluster --recluster-export --threads 4
```

`singlets_clusters/` holds what `scrust cluster --counts <out>/singlets` writes with the same options, byte for byte, apart from the timings and the command line in its `summary.json` ([chaining.md](chaining.md#in-one-process-scrust-scdblfinder)). The workflow's `nclusters.txt` and `cluster_ids.txt` are its `nclusters.txt` and `cluster_ids.txt`.

## Options that change which files are written

- `--recluster` (and `--recluster-export`): `singlets_clusters/` (with its export).
- `--recluster-metadata`, or a `--recluster-params` file's `percent_mt`, `mt_genes` or `vars_to_regress`: columns of `singlets_clusters/metadata.tsv`.
- Nothing else changes the files written: `--input-assay`, `--params`, `--seed` and `--xgb-threads` change their contents.

## Reading the outputs

With standard readers:

```r
calls <- read.delim("sdf/cells.tsv", colClasses = c("character", "character", "numeric", "numeric", "numeric"))
table(calls$scDblFinder.class)
tab <- read.delim("sdf/table.tsv")
table(tab$type, tab$class)
s <- jsonlite::fromJSON("sdf/summary.json")
c(s$result$threshold, s$result$n_doublets)
singlets <- Seurat::Read10X("sdf/singlets")
```

```python
import json
import pandas as pd
import scanpy as sc
calls = pd.read_csv("sdf/cells.tsv", sep="\t")
print(calls["scDblFinder.class"].value_counts())
table = pd.read_csv("sdf/table.tsv", sep="\t")
print(pd.crosstab(table["type"], table["class"]))
with open("sdf/summary.json") as f:
    print(json.load(f)["result"]["threshold"])
singlets = sc.read_10x_mtx("sdf/singlets")
print(singlets.shape)
```

With the loaders:

```r
library(scrustio)
obj <- load_seurat("sdf")                         # the singlets' counts in RNA; scDblFinder's columns in meta.data
table(obj$scDblFinder.class)
recl <- load_seurat("sdf_recl/singlets_clusters")  # the re-clustering, with its own SCT assay (--recluster-export)
recl <- add_scrust(recl, "sdf_recl")             # scDblFinder's columns for these cells
```

```python
import scrustio
adata = scrustio.load_anndata("sdf")              # layers["counts"]: the singlets; obs: scDblFinder's columns
print(adata.obs["scDblFinder.class"].value_counts())
recl = scrustio.load_anndata("sdf_recl/singlets_clusters")
print(recl.obs["seurat_clusters"].value_counts().head())
```

- `load_seurat("sdf")` and `load_anndata("sdf")` put `singlets/` in the raw-count slot (`RNA` `counts`, `layers["counts"]`) and `cells.tsv`'s columns in the per-cell table, named as scDblFinder names its `colData` columns: `scDblFinder.class` a factor (categorical) with the summary's `class_levels`, and the three scores exactly as written. `X` stays empty: it holds only SCTransform's log1p data.
- `add_scrust(object, "sdf")` adds the columns to an object you already have, by barcode, for all the input's cells. The workflow kept `scDblFinder.class` alone.
- `singlets_clusters/` loads on its own, from its directory; the loaders never open it from the parent.
