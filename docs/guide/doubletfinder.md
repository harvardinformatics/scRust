# `scrust doubletfinder`: DoubletFinder 2.0.6

`scrust doubletfinder` runs DoubletFinder 2.0.6 as the workflow's `doubletfinder.R` calls it, every stage in Rust: `paramSweep` (with SCTransform and RunPCA at each of the six pN values), `summarizeSweep`, `find.pK`, nExp with the homotypic adjustment, and `doubletFinder`. It reproduces R's outputs bit for bit under R's OpenBLAS kernel. It keeps every output of DoubletFinder and also writes the singlets' counts as a new 10x directory, `singlets/`, for the next tool.

```bash
scrust doubletfinder --counts input --clusters cl/seurat_clusters.tsv --out df --threads 4
```

## Inputs

| option | what |
|---|---|
| `--counts <dir>` | a 10x directory: the RNA counts, stored zeros kept ([formats.md](formats.md#10x-count-directories)) |
| `--clusters <tsv>` | cluster labels for the homotypic adjustment: a header line, then each cell's barcode and label, in the matrix's column order. `scrust cluster`'s `seurat_clusters.tsv` is in this layout, and so is an export's |
| `--cluster-levels <txt>` | the labels' levels in order, one per line; by default `seurat_clusters_levels.txt` beside `--clusters`, else the order of first appearance |

Without `--clusters`, the input is clustered first, in the same process ([below](#clustering-on-the-fly-clusters)).

DoubletFinder's parameters, with the workflow's values as defaults: `--seed 12345` (`set.seed()` before `paramSweep` and before `doubletFinder`), `--pcs 10` (`PCs = 1:10`), `--pn 0.25`, `--nexp-rate 0.15` (`nExp_poi = round(0.15 × cells)`), `--pk auto|<value>` (auto: `find.pK`'s choice; a value skips the sweep). `--threads N` sets the threads; no result depends on it.

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `cells.tsv` | `doublet_calls` | tsv | `barcode`, `pANN`, `classification` | always: every input cell, its pANN and `Singlet` or `Doublet` |
| `sweep_stats.tsv` | `doublet_sweep_stats` | tsv | `pN`, `pK`, `BCreal` | always: `summarizeSweep`'s table (one header row, no row names) |
| `bcmvn.tsv` | `doublet_bcmvn` | tsv | `ParamID`, `pK`, `MeanBC`, `VarBC`, `BCmetric` | always: `find.pK`'s table |
| `singlets/matrix.mtx.gz` | `raw_counts` | matrix_market | — | always: the input counts without the doublets, every kept column exactly as stored, in input order |
| `singlets/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | always |
| `singlets/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | always: the input's feature lines |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |
| `clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | without `--clusters` ([below](#clustering-on-the-fly-clusters)) |
| `singlets_clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | with `--recluster` ([below](#re-clustering-the-singlets---recluster-singlets_clusters)) |
| `stages/*` | `stage_dump`, `stage_index`, `stage_scalars` | npy, tsv, json | — | with `--dump-stages light\|standard\|full`: every stage array, random-number checkpoint and scalar in the instrumented R runs' layout, for `scrust validate doubletfinder` |

`singlets/` is the count data out that every scrust tool which filters or corrects counts writes ([README.md](README.md#two-design-rules)): a plain 10x directory, so `Read10X`, `read_10x_mtx`, DropletUtils or `scrust cluster --counts` take it as the next step's input.

### `summary.json`

| member | what |
|---|---|
| `result` | `pK` and `pK_label` (as R writes it), `nExp_poi`, `homotypic_prop`, `nExp`, the doublets made (`n_doublets`), `k`, the column names R writes (`pANN_column`, `classification_column`: `pANN_<pN>_<pK>_<nExp>`, `DF.classifications_<pN>_<pK>_<nExp>`), `n_doublet_calls`, the digest of the final `.Random.seed`; for each nested clustering (`clustering`, `recluster`) its `dir`, `n_cells`, `n_clusters` and `seurat_clusters_levels` |
| `run` | the inputs, `parameters` (DoubletFinder's, and each clustering's after its preset and file), `singlets` (its size), timings and peak memory per phase, `fingerprint` |
| `files` | the manifest, which lists `clusters/` and `singlets_clusters/` by their own `summary.json` ([formats.md](formats.md#nested-outputs)) |

## Clustering on the fly (`clusters/`)

Given no `--clusters`, `scrust doubletfinder` clusters its input first, in the same process, with the chain `scrust cluster` runs, as the workflow clustered DoubletFinder's inputs, and feeds the labels to the homotypic adjustment. The counts are read once for both.

| option | what |
|---|---|
| `--cluster-preset workflow\|seurat` | the parameters' preset (`workflow` by default) |
| `--cluster-params <file.toml>` | a parameter file as `scrust cluster --params` reads it ([cluster.md](cluster.md#parameters)) |
| `--cluster-stats none\|silhouette,purity\|silhouette\|purity` | the scores (none by default; the file's `[stats]` when it has one) |
| `--cluster-metadata <tsv>` | `scrust cluster`'s `--metadata`: columns to carry, and covariates the file's `vars_to_regress` may name |

`clusters/` is what `scrust cluster --counts <input>` writes with the same options, without `pca/`, `neighbors/` or `sct/` (only the labels are kept): `seurat_clusters.tsv` and `seurat_clusters_levels.txt` (the layout `--clusters` reads), `clusters.tsv`, the levels files, `cluster_ids.txt`, `nclusters.txt`, `optimizer_ids.tsv`, `metadata.tsv` and its own `summary.json`. The files are listed in [cluster.md](cluster.md#outputs).

## Re-clustering the singlets (`--recluster`; `singlets_clusters/`)

The workflow's `doubletfinder.R` re-clusters the singlets before saving them. With `--recluster`, after the calls, the singlets go from memory through the same chain: `SCTransform`, the PCA guard (in `doubletfinder`'s context), `RunPCA`, `FindNeighbors`, `FindClusters` and the silhouette and purity.

| option | what |
|---|---|
| `--recluster` | re-cluster the singlets, into `singlets_clusters/` |
| `--recluster-preset workflow\|seurat` | the preset (`workflow` by default) |
| `--recluster-params <file.toml>` | a parameter file |
| `--recluster-export` | also the export, as `scrust cluster --export` writes it (`counts/` a copy of `singlets/`, `sct/`, `README.txt`) |
| `--recluster-metadata <tsv>` | `--metadata` for the singlets, by barcode |

`singlets_clusters/` holds what `scrust cluster --counts <out>/singlets` writes with the same options, byte for byte, apart from the timings and the command line in its `summary.json` ([chaining.md](chaining.md#in-one-process-scrust-doubletfinder)).

### Parameter files

Both clusterings take SCTransform's `vars.to.regress` and `percent.mt` through their parameter file's `[sctransform]` section, with the same rules as `scrust cluster`'s flags ([cluster.md](cluster.md#percentmt-and-varstoregress)). DoubletFinder's own SCTransform runs never regress, as DoubletFinder's R code calls SCTransform. The example's `hook.toml`, for clustering on the fly:

```toml
[sctransform]
vars_to_regress = ["percent.mt", "nCount_RNA"]
mt_genes = "mt_genes.txt"
```

and `re.toml`, for the re-clustering:

```toml
[sctransform]
vars_to_regress = ["percent.mt", "score"]
mt_genes = "mt_genes.txt"
```

```bash
scrust doubletfinder --counts input --out df_fly --cluster-params hook.toml --cluster-metadata metadata.tsv --cluster-stats silhouette,purity --recluster --recluster-export --recluster-params re.toml --recluster-metadata metadata.tsv --dump-stages light --threads 4
```

## Options that change which files are written

- `--clusters`: given, no `clusters/`; left out, `clusters/`.
- `--recluster` (and `--recluster-export`): `singlets_clusters/` (with its export).
- `--cluster-stats`, `--cluster-metadata`, a parameter file's `percent_mt`, `mt_genes` or `vars_to_regress`: columns of `clusters/metadata.tsv`; the `--recluster-*` options likewise for `singlets_clusters/`.
- `--dump-stages none|light|standard|full`: `stages/` (standard adds `scale.data` per context, full the residual matrices and the S4 order positions).
- `--from-stages <dir>`: teacher forcing for validation (the sweep subsample and the PCA embeddings from an instrumented R run's `stages/`); needs `--clusters`.

## Reading the outputs

With standard readers:

```r
calls <- read.delim("df/cells.tsv", colClasses = c("character", "numeric", "character"))
table(calls$classification)
s <- jsonlite::fromJSON("df/summary.json")
c(s$result$pK, s$result$nExp)
singlets <- Seurat::Read10X("df/singlets")
```

```python
import json
import pandas as pd
import scanpy as sc
calls = pd.read_csv("df/cells.tsv", sep="\t")
print(calls["classification"].value_counts())
singlets = sc.read_10x_mtx("df/singlets")
print(singlets.shape)
```

With the loaders:

```r
library(scrustio)
obj <- load_seurat("df")                       # the singlets' counts in RNA; DoubletFinder's calls in meta.data
head(obj[[]])
recl <- load_seurat("df_fly/singlets_clusters")  # the re-clustering, with its own SCT assay (--recluster-export)
recl <- add_scrust(recl, "df_fly")             # DoubletFinder's calls for these cells
```

```python
import scrustio
adata = scrustio.load_anndata("df")            # layers["counts"]: the singlets; obs: the calls
print(adata.obs.columns.tolist())
recl = scrustio.load_anndata("df_fly/singlets_clusters")
```

- `load_seurat("df")` and `load_anndata("df")` put `singlets/` in the raw-count slot (`RNA` `counts`, `layers["counts"]`) and DoubletFinder's calls in the per-cell table, named as DoubletFinder names them (`pANN_0.25_0.29_24`, `DF.classifications_0.25_0.29_24` here). `X` stays empty: it holds only SCTransform's log1p data.
- `add_scrust(object, "df")` adds the calls to an object you already have, by barcode, for all the input's cells.
- A nested output loads on its own, from its directory; the loaders never open it from the parent. `clusters/` holds no counts, so in R add it to an object (`add_scrust(obj, "df_fly/clusters")`); in Python read it through `scrustio.read_manifest("df_fly/clusters")` or pandas.
