# `scrust cluster`: the clustering chain

`scrust cluster` runs the workflow's clustering chain as Seurat 5.5.1 runs it, bit for bit under the reference's OpenBLAS kernel: `SCTransform(seed.use)`, the workflow's PCA guard (`require_min_cells_for_pca`), `RunPCA(seed.use)`, `FindNeighbors(dims)`, `FindClusters(random.seed)`, and the workflow's `add_silhouette_to_metadata` (bluster 1.20.0's `approxSilhouette` and `neighborPurity`). RunUMAP, which the workflow runs after RunPCA, changes nothing downstream and is left out. With `--export` it also writes SCTransform's normalised data with the input counts, for the loaders.

```bash
scrust cluster --counts input --preset workflow --out cl --threads 4
scrust cluster --counts input --preset workflow --export --percent-mt --out export --threads 4
```

## Inputs: four starting points

| option | what it reads | runs |
|---|---|---|
| `--counts <dir>` | a 10x directory ([formats.md](formats.md#10x-count-directories)) | the whole chain, in one process |
| `--sct <dir>` | a [`scrust sctransform`](sctransform.md) output | RunPCA onwards |
| `--pca <dir>` | a [`scrust pca`](pca.md) output (`embeddings.tsv`), or an R run's `pca/` | FindNeighbors onwards |
| `--snn <dir>` | a [`scrust neighbors`](neighbors.md) output (`snn.mtx.gz` with `knn_index.tsv`), or an R run's `graphs/`; with `--pca`, the silhouette and purity too | FindClusters onwards |

Each stage's directory carries the counts' `nCount_RNA` and `nFeature_RNA` (and `percent.mt`, when computed) forward in its `cell_metadata.tsv`, so every route writes the same files. A sweep over k or the resolution therefore reuses one SCTransform and PCA ([chaining.md](chaining.md#the-staged-chain)):

```bash
scrust sctransform --counts input --seed 12345 --percent-mt --out sct --threads 4
scrust pca --sct sct --npcs 50 --seed 12345 --out pca --threads 4
scrust neighbors --pca pca --dims 1:30 --annoy yes --out nn --threads 4
scrust cluster --sct sct --preset workflow --out cl_sct --threads 4
scrust cluster --pca pca --preset workflow --out cl_pca --threads 4
scrust cluster --snn nn --pca pca --preset workflow --out cl_snn --threads 4
scrust cluster --snn nn --preset workflow --stats none --out cl_snn_only --threads 4
```

Other inputs:

- `--metadata <tsv>`: a per-cell table with a `barcode` column (else its first column). Its other columns are appended to `metadata.tsv` by barcode, and `--vars-to-regress` may name its numeric columns.
- `--params <file.toml>`: the parameters in a file ([below](#parameters)).

## Outputs

`--out` must not hold a previous run. Columns marked [optional] appear only when the option in the last column asks for them.

| path | role | format | columns | written |
|---|---|---|---|---|
| `seurat_clusters.tsv` | `cluster_labels` | tsv | `barcode`, `seurat_clusters` | always; the layout `scrust doubletfinder --clusters` reads |
| `seurat_clusters_levels.txt` | `cluster_levels` | tsv, no header: one level per line | — | always |
| `clusters.tsv` | `cluster_columns` | tsv | `barcode`, `SCT_snn_res.<r>`... | always: one column per resolution, named as Seurat names it |
| `<column>_levels.txt` | `cluster_levels` | tsv, no header: one level per line | — | always: one per resolution column, such as `SCT_snn_res.0.8_levels.txt` |
| `cluster_ids.txt` | `workflow_cluster_ids` | tsv, no header: one level per line | — | always, as the workflow's `write_cluster_metadata` writes it |
| `nclusters.txt` | `workflow_nclusters` | text | — | always: the number of clusters |
| `optimizer_ids.tsv` | `optimizer_ids` | tsv | `barcode`, `SCT_snn_res.<r>`... | always: each resolution's optimizer result before GroupSingletons, numbered by size |
| `metadata.tsv` | `cell_metadata` | tsv | `barcode`, [`nCount_RNA`, `nFeature_RNA`], [`percent.mt`], [`nCount_SCT`, `nFeature_SCT`], `SCT_snn_res.<r>`..., `seurat_clusters`, [`silhouette_width`, `silhouette_other`], [`neighborhood_purity`, `purity_maximum`], [`sizeFactor`], [*--metadata's columns*] | always; the counts' columns from `--counts` (or carried by a staged input), `percent.mt` when asked for, `nCount_SCT` and `nFeature_SCT` with `--export`, the scores as `--stats` asks, `sizeFactor` with `--log-norm-counts`, then `--metadata`'s columns |
| `pca/embeddings.tsv` | `pca_embeddings` | tsv | `barcode`, `PC_<i>`... | from `--counts`, `--sct` or `--pca` ([pca.md](pca.md)) |
| `pca/loadings.tsv` | `pca_loadings` | tsv | `id`, `name`, `PC_<i>`... | from `--counts`, `--sct` or `--pca` |
| `pca/stdev.tsv` | `pca_stdev` | tsv | `pc`, `stdev` | from `--counts`, `--sct` or `--pca` |
| `pca/random_seed.txt` | `rng_state` | text | — | from `--counts`, `--sct` or `--pca` |
| `neighbors/knn_index.tsv` | `knn_index` | tsv | `barcode`, `nn_<i>`... | always ([neighbors.md](neighbors.md)) |
| `neighbors/knn_distance.tsv` | `knn_distance` | tsv | `barcode`, `nn_<i>`... | always |
| `neighbors/nn.mtx.gz` | `graph_nn` | matrix_market | — | always: `SCT_nn`, cells × cells |
| `neighbors/snn.mtx.gz` | `graph_snn` | matrix_market | — | always: `SCT_snn`, cells × cells |
| `neighbors/annoy.ann` | `annoy_index` | annoy | — | with `--annoy yes`, or carried from a `--snn` input that has it |
| `sct/cell_attr.tsv` | `sct_cell_attributes` | tsv | `barcode`, `umi`, `log_umi` | with `--keep-stages` or `--export`, from `--counts` ([sctransform.md](sctransform.md)) |
| `sct/gene_attr.tsv` | `sct_feature_attributes` | tsv | `id`, `name`, `detection_rate`, `gmean`, `amean`, `variance`, `residual_mean`, `residual_variance` | with `--keep-stages` or `--export` |
| `sct/model_pars.tsv` | `sct_model_pars` | tsv | `id`, `name`, `theta`, `(Intercept)`, `log_umi` | with `--keep-stages` or `--export` |
| `sct/model_pars_fit.tsv` | `sct_model_pars_fit` | tsv | `id`, `name`, `theta`, `(Intercept)`, `log_umi` | with `--keep-stages` or `--export` |
| `sct/variable_features.tsv` | `sct_variable_features` | tsv | `id`, `name` | with `--keep-stages` or `--export` |
| `sct/scale_data.npy` | `sct_scale_data` | npy | — | with `--keep-stages` or `--export`: residuals, variable features × cells |
| `sct/corrected_counts.mtx.gz` | `sct_counts` | matrix_market | — | with `--export`: Seurat's SCT `counts`, **not raw counts** |
| `sct/log1p_corrected_counts.mtx.gz` | `sct_data` | matrix_market | — | with `--export`: Seurat's SCT `data` |
| `sct/sct_features.tsv.gz` | `sct_features` | tsv, no header | — | with `--export`: the corrected counts' rows, one name per line |
| `sct/sct_cells.tsv.gz` | `sct_cells` | tsv, no header | — | with `--export`: their columns, one barcode per line |
| `rna_logcounts.mtx.gz` | `rna_logcounts` | matrix_market | — | with `--log-norm-counts` and `--export`: scuttle's `logcounts`, Seurat's RNA `data` layer as the workflow's `emptydrops.R` makes it, **not raw counts**; genes × cells, the entries of `counts/` ([below](#scuttles-lognormcounts---log-norm-counts)) |
| `counts/matrix.mtx.gz` | `raw_counts` | matrix_market | — | with `--export`: the input copied byte for byte (its own name and compression) |
| `counts/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | with `--export` |
| `counts/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | with `--export` |
| `README.txt` | `readme` | text | — | with `--export`: what each file holds and how to load it |
| `stages/*` | `start_partitions`, `stage_dump`, `stage_index`, `stage_scalars` | npy, tsv, json, annoy | — | with `--keep-stages` (every random start's partition, `stages/<column>_partitions.npy`) or `--dump-stages` (the instrumented R runs' layout, for `scrust validate cluster`: arrays, their index, the scalars and, as stage K4, Annoy's index) |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |

The metadata columns, in order:

| column | type | what |
|---|---|---|
| `barcode` | text | the cell, in the counts' column order |
| `nCount_RNA`, `nFeature_RNA` | integer | the cell's total count and number of detected features (`CreateSeuratObject()`'s) |
| `percent.mt` | double | `PercentageFeatureSet()` of the mitochondrial features ([below](#percentmt-and-varstoregress)); `NaN` for a cell without counts |
| `nCount_SCT`, `nFeature_SCT` | integer | the corrected counts' column sums and nonzero counts |
| `SCT_snn_res.<r>` | text | FindClusters' labels at resolution `<r>`, one column per resolution; levels in `<column>_levels.txt` |
| `seurat_clusters` | text | the last resolution's labels; levels in `seurat_clusters_levels.txt` |
| `silhouette_width`, `silhouette_other` | double, text | bluster's approximate silhouette width and the closest other cluster |
| `neighborhood_purity`, `purity_maximum` | double, text | bluster's neighbourhood purity and the cluster with the largest share of the neighbourhood |
| `sizeFactor` | double | scuttle's library-size factor, centred to mean 1 (`--log-norm-counts`) |

The workflow keeps `silhouette_width` and `neighborhood_purity`; scrust also writes bluster's `silhouette_other` and `purity_maximum`, which the workflow drops.

### `summary.json`

| member | what |
|---|---|
| `result` | FindClusters': the graph, its nodes and edges, every resolution (`resolutions`: every start's iterations and modularity, the best start, what FindClusters printed, the singletons), `columns`, `seurat_clusters_levels`, `n_clusters`; each stage's summary (`sctransform`, with `regression` and `percent_mt` when asked for; `pca`; `neighbors`); R's digests of `.Random.seed` after SCTransform and RunPCA (`rng_after_sha256`) and of `scale.data` (`scale_data_sha256`); the scores (`silhouette`, `purity`: the radius and the certificate with every flagged pair) |
| `run` | `parameters` (every stage's, after the preset and the file), the starting point, `stats`, timings and peak memory per stage, `notes` (warnings), `fingerprint` |
| `files` | the manifest ([formats.md](formats.md#summaryjson-and-its-manifest)) |

## Options that change which files are written

- `--export` (from `--counts` only): `counts/`, `sct/` with the corrected counts, `README.txt`, and `nCount_SCT`/`nFeature_SCT` in `metadata.tsv` ([the export](#the-export---export)). The staged starts refuse it: it copies the input counts and corrects every model gene from vst's residuals, which only a run from the counts has.
- `--keep-stages`: `sct/` in `scrust sctransform`'s layout (from `--counts`) and `stages/<column>_partitions.npy`.
- `--dump-stages none|light|standard|full`: the stage dumps in `stages/`, for `scrust validate cluster`; `--purity-lists auto|yes|no` adds purity's neighbour lists (auto: at level full).
- `--stats silhouette,purity|silhouette|purity|none`: which score columns `metadata.tsv` gets (`silhouette,purity` by default).
- `--annoy yes|no`: `neighbors/annoy.ann`.
- `--percent-mt`, `--mt-genes`, `--vars-to-regress percent.mt`: the `percent.mt` column.
- `--log-norm-counts` (from `--counts` only): `sizeFactor` in `metadata.tsv` and, with `--export`, `rna_logcounts.mtx.gz` ([below](#scuttles-lognormcounts---log-norm-counts)).
- `--metadata`: its columns at the end of `metadata.tsv`.
- `--resolution 0.8[,1.2,...]`: one `SCT_snn_res.<r>` column, levels file and `optimizer_ids.tsv` column per resolution.

```bash
scrust cluster --snn nn --preset workflow --resolution 0.4,0.8 --stats none --out cl_res --threads 4
scrust cluster --counts input --preset workflow --annoy yes --dump-stages light --out cl_dump --threads 4
```

## Parameters

Seurat 5.5.1's defaults, applied in this order: the defaults, `--preset workflow` (the workflow's calls: seed 12345 in SCTransform, RunPCA and FindClusters, dims 1:30 and the PCA guard; `seurat` for Seurat's defaults), the `--params` file, the flags. Numbers are read as R reads them; a fraction such as `1/15` is divided in double.

| stage | flags (default) |
|---|---|
| SCTransform | `--sct-seed 1448145`, `--ncells 5000`, `--variable-features 3000`, `--clip-range lo,hi` (±sqrt(N/30)), `--vars-to-regress` (none), `--percent-mt`, `--mt-genes <file>` |
| RunPCA | `--npcs 50`, `--pca-seed 42`, `--weight-by-var true`, `--pca-guard none\|true\|N` |
| FindNeighbors | `--dims 1:10`, `--k 20`, `--trees 50`, `--metric euclidean\|cosine\|manhattan`, `--prune 1/15`, `--search-k -1` |
| FindClusters | `--resolution 0.8[,...]`, `--algorithm 1\|2\|3`, `--starts 10`, `--iterations 10`, `--seed 0`, `--modularity 1\|2`, `--no-group-singletons`, `--graph-name SCT_snn` |
| scores | `--stats silhouette,purity`, `--purity-k 50`, `--purity-weighted true`; the scores use the neighbour search's dims |

The TOML file has the sections `[sctransform]`, `[pca]`, `[neighbors]`, `[cluster]` and `[stats]`, and optionally `preset = "workflow"` at the top. Its keys, and the flag each sets:

| section | key: flag |
|---|---|
| `[sctransform]` | `seed`: `--sct-seed`; `ncells`; `variable_features`; `clip_range`; `vars_to_regress`; `mt_genes`; `percent_mt`; `vst_flavor`; `method`: `--sct-method`; `do_scale` |
| `[pca]` | `npcs`; `seed`: `--pca-seed`; `weight_by_var`; `guard`: `--pca-guard` |
| `[neighbors]` | `dims`; `k`; `trees`; `metric`; `prune`; `search_k`; `nn_method`; `l2_norm` |
| `[cluster]` | `resolution`; `algorithm`; `starts`; `iterations`; `seed`: `--seed`; `modularity`; `group_singletons` (`false` is `--no-group-singletons`); `graph_name` |
| `[stats]` | `compute`: `--stats`; `purity_k`; `purity_weighted` |

A key without a flag named sets the flag of the same name, with `-` for `_`. Lists are TOML arrays (`resolution = [0.4, 0.8]`, `vars_to_regress = ["percent.mt"]`). For example:

```toml
preset = "workflow"
[sctransform]
vars_to_regress = ["percent.mt", "nCount_RNA"]
mt_genes = "mt_genes.txt"          # relative to the TOML file's directory
[cluster]
resolution = [0.4, 0.8]
```

Other code paths are refused with a message: `--vst-flavor` other than v2, `--sct-method` other than glmGamPoi_offset, `--do-scale true`, `--nn-method rann|hnsw`, `--l2-norm true`, `--metric hamming`, `--algorithm 4` (Leiden). `--threads N` sets the threads; no result depends on it.

## `percent.mt` and `vars.to.regress`

None of these options is on by default; without them every output is as before milestone M15b.

- **`percent.mt`** is Seurat's `PercentageFeatureSet()`: the RNA counts of the mitochondrial features divided by `nCount_RNA`, times 100, per cell (`NaN` for a cell without counts). The features are, by default, those whose Seurat row name matches the workflow's pattern `"(?i)^mt-"`, a name starting with `mt-` in any case, after Seurat's renaming ([formats.md](formats.md#feature-names)), so it finds them only where the annotation names them `mt-`. `--mt-genes <file>` lists their ids instead: one id per line, matched against `features.tsv`'s column 1; blank lines and lines starting with `#` are skipped, ids not found are reported and skipped, and a list that matches none is an error.
- **When it is written:** `--percent-mt` adds the column without regressing it; `--mt-genes` and `--vars-to-regress percent.mt` imply it. If no feature matches the pattern, the column is all zeros, with a warning in `run.notes`; regressing it then is an error that names `--mt-genes`.
- **`--vars-to-regress <name>[,<name>...]`** is SCTransform's `vars.to.regress`: the regression of `scale.data` on per-cell covariates before it is centred (`ScaleData`'s `RegressOutMatrix`: `lm()`'s QR once, `qr.resid()` per variable feature). The covariates are `percent.mt`, `nCount_RNA`, `nFeature_RNA`, or numeric columns of `--metadata`, in the formula's order. An unknown or repeated name, a name R cannot use in a formula, or a missing, non-numeric or non-finite value is an error. The regression changes `scale.data` and everything after it (PCA, graphs, labels); SCTransform's model, variable features and corrected counts are those without it, as in R.
- **Where:** these options act where SCTransform runs: `scrust cluster --counts`, `scrust sctransform` (whose `cell_metadata.tsv` carries `percent.mt` to the staged starts, which refuse the options) and, through their parameter files' `[sctransform]`, both of `scrust doubletfinder`'s clusterings.
- **Records:** `summary.json`'s `result.sctransform.percent_mt` gives the definition (the pattern, or the file and its SHA-256), the features matched (their number and the first 50), the ids not found and the cells at 0; `result.sctransform.regression` the covariates, the QR's columns, rank and pivot; `run.parameters.sctransform` the options as given.

```bash
scrust cluster --counts input --preset workflow --vars-to-regress percent.mt,score --mt-genes mt_genes.txt --metadata metadata.tsv --keep-stages --out cl_regress --threads 4
```

```python
import json
pm = json.load(open("cl_regress/summary.json"))["result"]["sctransform"]["percent_mt"]
print(pm["definition"], pm["n_features"], pm["ids_not_found"])
```

## The export (`--export`)

The export keeps the input counts, SCTransform's normalised data and the per-cell metadata together, as plain files, so that the loaders can rebuild a Seurat, SingleCellExperiment or AnnData object as the workflow's chain makes it.

- **`counts/` is the only raw counts**, the input copied byte for byte, and the export's only 10x directory. `Seurat::Read10X("export/counts")` and `scanpy.read_10x_mtx("export/counts")` read it.
- **`sct/` is never in 10x layout.** The corrected counts are integers, but they are not raw counts: `Read10X` and `read_10x_mtx` (with or without `prefix=`) fail on `sct/` and on the export's top directory, by design. Each normalised matrix says so in its comment lines.
- **`README.txt`** says what each file holds and how to load it, with R and Python lines for each.

Read the normalised files directly:

```r
cc <- Matrix::readMM("export/sct/corrected_counts.mtx.gz")
dimnames(cc) <- list(readLines("export/sct/sct_features.tsv.gz"), readLines("export/sct/sct_cells.tsv.gz"))
cc[1:3, 1:3]
```

```python
import gzip, scipy.io
cc = scipy.io.mmread(gzip.open("export/sct/log1p_corrected_counts.mtx.gz")).tocsc()
genes = gzip.open("export/sct/sct_features.tsv.gz", "rt").read().split("\n")[:-1]
print(cc.shape, len(genes))
```

## scuttle's `logNormCounts` (`--log-norm-counts`)

The workflow's `emptydrops.R` makes its object with `as.Seurat(logNormCounts(sce), data = "logcounts")`, so the saved object's RNA `data` layer holds scuttle 1.20.0's log-normalised counts, and its metadata the size factors. `--log-norm-counts` computes them from the input counts, as scuttle does: the library-size factors centred to mean 1, then `log1p(x/sizeFactor)/log(2)` of every stored entry. `sizeFactor` goes into `metadata.tsv`, before `--metadata`'s columns. With `--export`, the values go into `rna_logcounts.mtx.gz`, normalised data with its own role, never written as 10x counts, which the loaders put into the RNA `data` layer ([below](#reading-the-outputs-with-the-loaders)). `scrust emptydrops --cluster-export` passes it ([emptydrops.md](emptydrops.md#the-saved-objects-own-parts---cluster-export)):

```bash
scrust cluster --counts ed_cl/cells --preset workflow --percent-mt --log-norm-counts --metadata ed_cl/cells_metadata.tsv --export --out ed_cells_cl --threads 4
```

## Reading the outputs with the loaders

```r
library(scrustio)
obj <- load_seurat("export")      # RNA counts, SCT assay with its SCTModel, meta.data, pca, graphs, identities
sce <- load_sce("export")         # counts; altExp "SCT" and "SCT_scale_data"; reducedDim "PCA"; colPairs
obj
```

```python
import scrustio
adata = scrustio.load_anndata("export")   # layers["counts"], X (log1p corrected), obsm["X_pca"], obsp["sct_snn"], ...
print(adata)
```

Where each file goes:

| file | `load_seurat` | `load_sce` | `load_anndata` |
|---|---|---|---|
| `counts/` | `RNA` assay, `counts` layer | `counts` assay | `layers["counts"]` |
| `rna_logcounts.mtx.gz` | `RNA` assay, `data` layer | `logcounts` assay (`sizeFactors()` from `metadata.tsv`) | `layers["logcounts"]` |
| `sct/corrected_counts.mtx.gz` | `SCT` assay, `counts` | `altExp(sce, "SCT")`, assay `corrected_counts` | `layers["sct_corrected_counts"]` (0 outside the model's genes, flagged by `var["sct_modelled"]`) |
| `sct/log1p_corrected_counts.mtx.gz` | `SCT` assay, `data` | `altExp(sce, "SCT")`, assay `logcounts` | `X`, with `uns["log1p"]` |
| `sct/scale_data.npy` | `SCT` assay, `scale.data` (rows in the assay's gene order) | `altExp(sce, "SCT_scale_data")`, assay `scaledata` | `obsm["sct_scale_data"]` (`var["sct_variable"]`) |
| `sct/` model files | the `SCTModel` (`model1`) | the altExp's `rowData`, `colData`, `metadata()` | `uns["sct_model"]` |
| `metadata.tsv` | `meta.data`, factors in their levels' order; identities from `seurat_clusters` | `colData` | `obs`, categoricals in their levels' order |
| `pca/` | the `pca` reduction | `reducedDim(sce, "PCA")` (loadings as `"rotation"`) | `obsm["X_pca"]`, `varm["PCs"]`, `uns["pca"]` |
| `neighbors/nn.mtx.gz`, `snn.mtx.gz` | graphs `SCT_nn`, `SCT_snn` | `colPairs` `SCT_nn`, `SCT_snn` | `obsp["sct_nn"]`, `obsp["sct_snn"]` (`uns["sct_snn"]`) |

An output without `--export` holds neither raw counts nor SCT layers, so `load_seurat()` and `load_anndata()` refuse it; to add a clustering's labels and scores to an object you already have, by barcode: `add_scrust(obj, "cl")`. As one line, writing `.rds` or `.h5ad`:

```bash
Rscript -e 'scrustio::save_rds("export", "export.rds")'
python -m scrustio h5ad export export.h5ad
```

The loaders' READMEs ([R](../../loaders/R/scrustio/README.md), [Python](../../loaders/python/scrustio/README.md)) give the details, such as how `load_seurat` draws the SCTModel's `cells_step1` again.
