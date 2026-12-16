# `scrust decontx`: decontX (decontX 1.8.0)

`scrust decontx` removes ambient RNA from the cells' counts as the workflow's `decontx.R` does: decontX 1.8.0's `decontX(x = counts, z = clusters, background = raw, seed = 12345)` with every other default, then the script's `drop0(round())` and the cells left with no counts. Every stage runs in Rust:
- the background profile `eta` from the raw matrix's empty droplets;
- the labels, renumbered 1..K by first appearance, and theta's start (`rbeta` from R's stream after `set.seed(12345)`);
- `decontXInitialize` and the EM (`decontXEM`, MCMCprecision 0.4.2's `fit_dirichlet`, the log-likelihood) until the largest change in theta is below 0.001;
- `calculateNativeMatrix` and the rounding.

No BLAS is involved, so every result is R's bit for bit on any machine. The command keeps every output of `decontX` and writes the decontaminated counts as new 10x directories: `decontaminated/`, the rounded integer counts that the workflow's saved object holds and the doublet callers read on this arm, and `decontaminated_unrounded/`, decontX's `decontXcounts` as it returns them.

```bash
scrust decontx --counts filtered --raw raw --out dx --threads 4
```

## Inputs

| option | what |
|---|---|
| `--counts <dir>` | the cells' counts: a 10x directory, Cell Ranger's `filtered_feature_bc_matrix/` or `scrust emptydrops`' `cells/` ([formats.md](formats.md#10x-count-directories)) |
| `--clusters <tsv>` | the cells' cluster labels: a header line, then barcode and label (the first two columns), such as `scrust cluster`'s `seurat_clusters.tsv`. The cells are the counts' barcodes that have a label, in the counts' order. Only the partition matters: decontX renumbers the labels. Without it, the cells are clustered on the fly ([below](#where-the-clusters-come-from)) |
| `--own-clusters` | decontX's own clustering instead of labels ([below](#decontxs-own-clustering---own-clusters)) |
| `--raw <dir>` | Cell Ranger's `raw_feature_bc_matrix/`: its barcodes other than the cells' are the background, whose row sums make the contamination profile `eta`. Its feature lines must be the counts'. The workflow always passes it. Without it, decontX estimates `eta` from the other clusters |
| `--max-iter N` | `maxIter` (500) |
| `--delta A,B` | `delta`, theta's beta prior: the start `rbeta(n, A, B)` and, with `--no-estimate-delta`, the fixed prior (10,10) |
| `--no-estimate-delta` | `estimateDelta = FALSE` (by default `fit_dirichlet` re-estimates delta at each iteration) |
| `--convergence X` | the EM stops when the largest change in theta is below X (0.001) |
| `--iter-loglik N` | the log-likelihood every N iterations, and at convergence (10) |
| `--seed N` | decontX's seed: `with_seed(N)` around the call (12345, the workflow's) |
| `--umap` | also decontX's UMAP, `umap.tsv` ([below](#decontxs-umap---umap)) |
| `--var-genes N` | `varGenes`: the UMAP's genes (5000) |
| `--dbscan-eps X` | `dbscanEps`: DBSCAN's first `eps` in decontX's own clustering (1) |

`decontX`'s other arguments (`batch`, `bgBatch`) stay at their defaults, as the workflow calls it. `--threads N` splits the EM's E-step by clusters, the decontaminated counts and the clustering chain; no result depends on it.

Without `--raw`, the contamination profile is estimated from the other clusters at each iteration, as `decontX(x, z)` does:

```bash
scrust decontx --counts filtered --clusters dx/clusters/seurat_clusters.tsv --out dx_nobg --threads 4
```

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `contamination.tsv` | `decontx_contamination` | tsv | `barcode`, `contamination`, `decontX_clusters`, `theta`, `dropped` | always: one row per cell in the counts' order: decontX's contamination, the cell's renumbered label, its theta (the native fraction), and `TRUE` when the rounding left the cell with no counts; doubles as `%.17g` |
| `phi.tsv.gz` | `decontx_phi` | tsv | `id`, `symbol`, `<k>`... | always: decontX's `phi`, genes × K, each cluster's native expression profile |
| `eta.tsv.gz` | `decontx_eta` | tsv | `id`, `symbol`, `<k>`... | always: decontX's `eta`, genes × K, the contamination profile; with `--raw` its columns are equal (the background's profile) |
| `loglik.txt` | `decontx_loglik` | text | — | always: the log-likelihoods decontX records, one per line |
| `umap.tsv` | `decontx_umap` | tsv | `barcode`, `DecontX_UMAP_1`, `DecontX_UMAP_2` | with `--umap` or decontX's own clustering: decontX's `reducedDim` `decontX_UMAP` |
| `decontaminated/matrix.mtx.gz` | `raw_counts` | matrix_market | — | always: `drop0(round(decontXcounts))` without the cells left with no counts: integers on the raw count scale |
| `decontaminated/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | always |
| `decontaminated/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | always: the input's feature lines |
| `decontaminated_unrounded/matrix.mtx.gz` | `decontaminated_unrounded` | matrix_market | — | always: decontX's `decontXcounts` as it returns them: every cell, the input's stored entries, unrounded (MTX field `real`, values `%.17g`) |
| `decontaminated_unrounded/barcodes.tsv.gz` | `decontaminated_unrounded_cells` | tsv, no header | — | always |
| `decontaminated_unrounded/features.tsv.gz` | `decontaminated_unrounded_features` | tsv, no header | — | always |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |
| `clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | when the cells are clustered on the fly ([below](#where-the-clusters-come-from)) |
| `decontaminated_clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | with `--cluster` ([below](#clustering-the-decontaminated-cells---cluster-decontaminated_clusters)) |

`decontaminated/` is the count data out that every scrust tool that corrects counts writes ([README.md](README.md#two-design-rules)). It is a plain 10x directory, so `Read10X`, `read_10x_mtx`, the doublet callers or `scrust cluster --counts` take it as the next step's input. Its counts are the workflow's saved object's RNA counts: the 60 outputs of the workflow's rerun were checked entry by entry (docs/validation/decontx.md, M39).

`decontaminated_unrounded/` holds decontaminated counts on the raw count scale that are not integers. Its files are named as a 10x reader looks for them, but their roles are not `raw_counts`: the loaders never put them in a raw-count slot ([formats.md](formats.md#summaryjson-and-its-manifest)).

### `summary.json`

| member | what |
|---|---|
| `result` | the cells and features (`n_cells`, `n_features`), `K` and the cluster sizes, where the clusters came from (`z_given`, `inputs.cluster_source`; with decontX's own clustering, `own_clusters`: each DBSCAN call's `eps`, labels and noise), the iterations and whether the EM converged, `delta`, the log-likelihoods, the mean contamination, the background's barcodes and total, the facts of `decontXcounts` and of the rounded counts, the dropped cells, `fit_dirichlet`'s restarts and steps, the digests of R's `.Random.seed` (`rng`) and of the files; `cluster` with `--cluster` |
| `run` | the inputs, `parameters`, the threads, timings and peak memory per phase, `fingerprint` |
| `files` | the manifest, which lists `clusters/` and `decontaminated_clusters/` by their own `summary.json` ([formats.md](formats.md#nested-outputs)) |

## Where the clusters come from

decontX needs the cells' clusters (its `z`). The workflow's `decontx.R` passes the base object's clusters: the clustering of the same counts that `tenx2seuratrds.R` or `emptydrops.R` saved. The command takes them in one of three ways, and `summary.json`'s `result.inputs.cluster_source` records which:

- **On the fly** (the default, without `--clusters`): the cells are clustered first, as `scrust cluster --counts <counts> --preset workflow --percent-mt` clusters them, and decontX takes the labels from memory. `clusters/` holds them as `scrust cluster` writes its labels (`seurat_clusters.tsv`, `seurat_clusters_levels.txt`, `metadata.tsv`), without the silhouette and purity unless a `--cluster-params` file sets `stats`. These are the base objects' labels on all 60 outputs of the workflow's rerun.
- **Given** (`--clusters <tsv>`): any labels, such as an earlier `scrust cluster` run's. Given the labels clustering on the fly made, the command writes the same decontX files:

```bash
scrust decontx --counts filtered --clusters dx/clusters/seurat_clusters.tsv --raw raw --out dx_given --threads 4
```

- **decontX's own** (`--own-clusters`; [below](#decontxs-own-clustering---own-clusters)).

decontX needs at least two clusters. As `decontx.R` does (`z = NULL` when the labels have fewer than two levels), labels with one cluster, given or made on the fly, fall back to decontX's own clustering, with a message.

### decontX's own clustering (`--own-clusters`)

With `z = NULL`, decontX clusters the cells itself: its UMAP (as `--umap`; `umap.tsv` is written), then dbscan 1.2.7's `dbscan(umap, eps)` with `minPts` 5, `eps` cut by a quarter while one label results, at most nine calls. The noise label 0 counts as a cluster. Every DBSCAN call is recorded in `summary.json`'s `result.own_clusters`.

```bash
scrust decontx --counts filtered --raw raw --own-clusters --out dx_own --threads 4
```

If every call gives one label, decontX 1.8.0 falls back to `stats::kmeans(t(logcounts), 2)`, which stops in R on sparse counts ("argument is not a matrix": decontX does not import Matrix's `t`). The command stops there too, with that message, and writes nothing; a larger `--dbscan-eps` or given clusters avoid it.

DBSCAN runs on the UMAP, which goes through OpenBLAS: the clusters are R's under R's kernel ([below](#decontxs-umap---umap)).

### decontX's UMAP (`--umap`)

decontX always computes a UMAP of the cells, which nothing in the workflow uses when the clusters are given. The command computes it only with `--umap` (or for its own clustering), into `umap.tsv`: scuttle's `logNormCounts`, the `--var-genes` genes of largest variance, then uwot 0.2.5's `umap` (the PCA to 50 dimensions with irlba, 15 neighbours by FNN's kd-tree below 4,096 cells or by Annoy, the fuzzy graph, the spectral initialisation with RSpectra, the single-precision SGD), inside `with_seed(seed)`.

```bash
scrust decontx --counts filtered --raw raw --umap --out dx_umap --threads 4
```

The PCA goes through OpenBLAS, so the layout is R's under R's kernel, and may differ under another one, as R's own layouts do (docs/validation/decontx.md, M37). Every other file is the same with or without `--umap`.

## Clustering the decontaminated cells (`--cluster`; `decontaminated_clusters/`)

The workflow's `decontx.R` clusters the decontaminated cells before saving them. With `--cluster`, after the call, `decontaminated/`'s cells go from memory through the clustering chain: `percent.mt`, `SCTransform`, the PCA guard (in `decontx`'s context), `RunPCA`, `FindNeighbors`, `FindClusters`, and the silhouette and purity. RunUMAP changes nothing downstream and is left out.

| option | what |
|---|---|
| `--cluster` | cluster the decontaminated cells, into `decontaminated_clusters/` |
| `--cluster-export` | also the export, as `scrust cluster --export` writes it ([cluster.md](cluster.md#the-export---export)) |
| `--cluster-preset workflow\|seurat` | the preset (`workflow` by default: the workflow's calls), for both clusterings |
| `--cluster-params <file.toml>` | a parameter file, as `scrust cluster --params` reads it ([cluster.md](cluster.md#parameters)), for both |
| `--cluster-metadata <tsv>` | `--metadata` for the cells, by barcode: columns for `vars.to.regress`, for both |
| `--mt-genes <file>` | `percent.mt`'s features by id, as `scrust cluster --mt-genes` reads them; by default, the workflow's pattern `"(?i)^mt-"` on Seurat's row names ([cluster.md](cluster.md#percentmt-and-varstoregress)), for both |

"For both": these options apply to clustering on the fly too.

```bash
scrust decontx --counts filtered --raw raw --out dx_cl --cluster --cluster-export --threads 4
```

`decontaminated_clusters/` holds what `scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt` writes with the same options, byte for byte, apart from the timings and the command line in its `summary.json` ([chaining.md](chaining.md#in-one-process-scrust-decontx)). The workflow's `nclusters.txt` and `cluster_ids.txt` are its `nclusters.txt` and `cluster_ids.txt`. Its labels, levels, silhouette widths and purities are the saved objects' on all 60 outputs of the workflow's rerun, in the production profile.

## Options that change which files are written

- `--clusters` or `--own-clusters`: no `clusters/` (with either, the cells are not clustered on the fly); the fallback to decontX's own clustering leaves the `clusters/` of the clustering on the fly that gave one cluster.
- `--umap`, `--own-clusters`, or the fallback to decontX's own clustering: `umap.tsv`.
- `--cluster`: `decontaminated_clusters/`; `--cluster-export`: the export in it (`counts/`, `sct/`, `README.txt`).
- `--cluster-metadata`, `--mt-genes`, or a `--cluster-params` file's `percent_mt`, `mt_genes`, `vars_to_regress` or `stats`: columns of the nested outputs' `metadata.tsv`.
- Nothing else changes the files written: `--raw`, `--max-iter`, `--delta`, `--no-estimate-delta`, `--convergence`, `--iter-loglik`, `--seed`, `--var-genes` and `--dbscan-eps` change their contents.

## Reading the outputs

With standard readers:

```r
ct <- read.delim("dx/contamination.tsv")
summary(ct$contamination)
table(ct$decontX_clusters)
phi <- read.delim("dx/phi.tsv.gz", check.names = FALSE)
dim(phi)
s <- jsonlite::fromJSON("dx/summary.json")
c(s$result$K, s$result$iteration, s$result$inputs$cluster_source)
decon <- Seurat::Read10X("dx/decontaminated")
dim(decon)
unrounded <- Matrix::readMM("dx/decontaminated_unrounded/matrix.mtx.gz")
sum(unrounded)
```

```python
import json
import pandas as pd
import scanpy as sc
ct = pd.read_csv("dx/contamination.tsv", sep="\t")
print(ct["contamination"].describe())
with open("dx/summary.json") as f:
    print(json.load(f)["result"]["K"])
decon = sc.read_10x_mtx("dx/decontaminated")
print(decon.shape)
```

With the loaders:

```r
library(scrustio)
obj <- load_seurat("dx")                           # the decontaminated counts in RNA
ct <- read.delim("dx/contamination.tsv")
obj$decontX_contamination <- ct$contamination[match(colnames(obj), ct$barcode)]
summary(obj$decontX_contamination)
cl <- load_seurat("dx_cl/decontaminated_clusters") # the saved object's layout: RNA counts, SCT, pca, graphs
table(cl$seurat_clusters)
```

```python
import pandas as pd
import scrustio
adata = scrustio.load_anndata("dx")                # layers["counts"]: the decontaminated counts
ct = pd.read_csv("dx/contamination.tsv", sep="\t", index_col="barcode")
adata.obs["decontX_contamination"] = ct.loc[adata.obs_names, "contamination"]
print(adata.obs["decontX_contamination"].describe())
cl = scrustio.load_anndata("dx_cl/decontaminated_clusters")
print(cl.obs["seurat_clusters"].value_counts().head())
```

- `load_seurat("dx")` and `load_anndata("dx")` put `decontaminated/` in the raw-count slot (`RNA` `counts`, `layers["counts"]`). They never put `decontaminated_unrounded/` there: its counts are not integers.
- `decontaminated_clusters/` and `clusters/` load on their own, from their directories, as `scrust cluster` outputs.
