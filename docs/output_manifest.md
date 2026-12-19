# The output manifest (`summary.json`'s `files` section)

Every scrust command that writes `summary.json` (`scrust sctransform`, `pca`, `neighbors`, `cluster`, `doubletfinder`, `scdblfinder`, `emptydrops`, `decontx`) lists there every file of its output directory: what the file is (its **role**), the **scale** of its values, its format and shape, where its row and column identifiers are, its size and SHA-256, and how the output was made (its **provenance**). This document is the schema's specification (docs/PLAN.md C3f; milestone M13). The loaders (C3g, milestone M14) are written against it: they find each file by its role, and put a matrix only into a slot meant for its scale.

The schema is **`scrust-files`, version 1**. A reader checks both and refuses other versions; a later version that changes the meaning of a field changes the version number. Fields and roles may be added within a version (M15 added the role `nested_output`; M30 `droplet_table` and `ambient_profile`; M31 `rna_logcounts` and `cell_annotations`, with the scale `log_normalized_counts`; M35 `decontx_contamination`, `decontx_phi`, `decontx_eta`, `decontx_loglik` and the unrounded decontaminated counts' three roles, `decontaminated_unrounded`, `decontaminated_unrounded_cells` and `decontaminated_unrounded_features`; M37 `decontx_umap`; M44 SoupX's `soupx_soup_profile`, `soupx_markers`, `soupx_estimates`, `soupx_posterior`, `soupx_metadata` and the unrounded corrected counts' three roles, `corrected_unrounded`, `corrected_unrounded_cells` and `corrected_unrounded_features`); a reader ignores the fields it does not know and the roles it does not use.

The implementation is `crates/scio/src/manifest.rs`; `scrust validate manifest --dir <output dir>` checks a directory against its manifest. For users, the guide in [docs/guide/](guide/README.md) lists each command's files and columns and how to read them (milestone M14b).

## Layout

`summary.json` is one JSON object. Every command writes `result` (what was computed; deterministic), `run` (how the run went: timings, memory, the environment fingerprint) and, last, `files`, the manifest; `scrust sctransform`, `pca`, `neighbors` and `cluster` also write `tool`, `reference` and `scrust_version` at the top, and all but `cluster` (whose parameters are in `run`) `parameters`. A reader takes the manifest from `files` and ignores the other members:

```json
"files": {
  "schema": "scrust-files",
  "version": 1,
  "documentation": "docs/output_manifest.md",
  "command": "cluster",
  "provenance": { ... },
  "entries": [ { ... }, ... ]
}
```

| field | type | meaning |
|---|---|---|
| `schema` | string | always `"scrust-files"` |
| `version` | integer | `1` |
| `documentation` | string | this document's path in the scRust repository |
| `command` | string | the scrust command that wrote the directory: `sctransform`, `pca`, `neighbors`, `cluster`, `doubletfinder`, `scdblfinder` (M23) |
| `provenance` | object | how the output was made (below) |
| `entries` | array of objects | one per file of the directory (below) |

## Provenance

| field | type | meaning |
|---|---|---|
| `scrust_version` | string | scrust's version (`scrust --version`) |
| `command_line` | array of strings | the command line as given: `"scrust"`, the subcommand, its arguments |
| `command` | string | the command as the normalised matrices' comment lines give it: the command line without the options that change no value of the normalised matrices (`--out`, `--threads`, and for `scrust cluster` also `--keep-stages`, `--dump-stages`, `--purity-lists`, `--annoy`, `--metadata`), so that those files do not depend on where or how fast the run went. `--metadata` stays when SCTransform's `vars.to.regress` names its columns (M15b), since they change `scale.data` |
| `inputs` | array of objects | each input the command read: `option` (the option that named it, e.g. `counts`), `path` (as given), `files` (each file read: `name`, relative to `path`; `bytes`; `sha256`). `files` is empty only for `--from-stages` (a validation input). From M15b also `mt-genes` (the list of mitochondrial feature ids `percent.mt` counts) and `metadata` read before the chain when its columns are regressed; each input appears once |
| `reproduces` | array of strings | the original software the outputs reproduce: R packages, functions, versions |
| `parameters` | object | the parameters of the run (the same object as `run.parameters` or `run`'s parameters) |
| `seeds` | object | the random seeds the run reproduces, by where R sets them |

For a 10x input, `inputs[].files` lists the matrix, the barcodes and the features, in that order; their SHA-256 also appear in the normalised matrices' comment lines, as `sha256sum` prints them.

## Entries

| field | type | meaning |
|---|---|---|
| `path` | string | relative to the output directory, `/` between directories |
| `role` | string | what the file is ([Roles](#roles)) |
| `scale` | string | the scale of its values ([Scales](#scales)); `none` for files that hold no matrix of values |
| `format` | string | `matrix_market`, `tsv`, `npy`, `json`, `text` or `annoy` ([Formats](#formats)) |
| `gzip` | boolean | the file is gzipped (its name ends in `.gz`) |
| `header` | boolean or null | `tsv`: whether the first line names the columns; null for other formats |
| `shape` | array of integers or null | `matrix_market`: rows, columns; `tsv`: data rows (without the header), columns; `npy`: the array's shape; null for other formats |
| `nnz` | integer or null | `matrix_market`: stored entries |
| `rows`, `columns` | object or null | where the identifiers of the rows and of the columns are ([Identifiers](#identifiers)); null when there are none, or (a table's columns) when the file's own header names them |
| `description` | string | what the file holds, in words |
| `bytes` | integer | the file's size; null only for `summary.json` itself |
| `sha256` | string | the file's SHA-256, 64 lowercase hex digits; null only for `summary.json` itself |

`summary.json` is listed with role `summary`, without size or checksum: it holds them.

### Completeness

- Every file in the output directory, in any subdirectory, is listed once, except the files of a nested output (below), which its own manifest lists.
- Every listed file exists, with the listed size and SHA-256.
- Every file named in `rows` or `columns` is listed.

A command checks its own manifest before writing `summary.json` and fails if any rule does not hold.

### Nested outputs (M15)

A subdirectory can itself be a scrust output, with its own `summary.json` and manifest, as the command it reproduces writes them. `scrust doubletfinder` writes two:

- `clusters/`, clustering on the fly: the label files and `metadata.tsv` of `scrust cluster --counts <input>`, and its `summary.json` with the clustering's numbers. It has no `pca/` or `neighbors/`, because only the labels are kept;
- `singlets_clusters/`, from `--recluster`: what `scrust cluster --counts <out>/singlets` writes, byte for byte.

`scrust scdblfinder --recluster` (M24) writes `singlets_clusters/` the same way, through the same code.

The rules:

- **The parent's entry.** The parent's manifest lists the nested output's `summary.json` alone, with role `nested_output`, format `json`, scale `none`, its size and its SHA-256. It lists none of the nested output's other files. The nested manifest lists them, with paths relative to the nested directory.
- **The checks recurse.** `Manifest::check` checks a nested output against its own manifest: completeness, sizes and checksums, the naming rules, and that output's own nested outputs in turn, up to eight levels deep. `scrust validate manifest` and every command's check of its own manifest use it. A nested problem is reported under the nested directory's name, as in `clusters/: stray.txt: in the directory, not in the manifest`.
- **No path leaves its output.** Every listed path, a nested output's above all, is relative and has no `..`, `.` or empty component. The checks refuse any other path, absolute or like `../x/summary.json`, and do not follow it.
- **Readers ignore roles they do not use, this one included.** The loaders find the parent's own files by role, one per role, as before, and never open a nested output from the parent.
- **A nested output loads on its own,** from its directory: `load_seurat("<out>/singlets_clusters")` and `add_scrust(obj, "<out>/clusters")` in R; `load_anndata("<out>/singlets_clusters")` in Python, where `clusters/`, which holds no counts, is read through `read_manifest`. So the singlets' re-clustering, which has its own `raw_counts` with `--recluster-export` and its own metadata and graphs, never shadows the DoubletFinder output's files.
- **The parent's summary points to them.** `scrust doubletfinder`'s `result.clustering` and `result.recluster` give each nested clustering's directory, cells, clusters and levels. The clustering's numbers are in the nested `summary.json`.

### Identifiers

```json
"rows":    {"kind": "features", "file": "sct/sct_features.tsv.gz", "column": 1},
"columns": {"kind": "cells",    "file": "metadata.tsv",           "column": "barcode"}
```

| field | type | meaning |
|---|---|---|
| `kind` | string | what the identifiers name: `cells`, `features`, `variable_features`, `components`, `clusters` |
| `file` | string | the listed file that holds them; it may be the entry itself (a table whose first column names its rows) |
| `column` | string or integer | a header name when that file has a header (`header` true), else the column's 1-based number (`1` for a file of one identifier per line) |

The identifiers are in the file's row order, one per row of the entry's dimension. Features of a 10x directory are identified by the features file's column 2 (the names, Seurat's and scanpy's default); its column 1 holds the ids.

### Formats

| `format` | what | R | Python |
|---|---|---|---|
| `matrix_market` | coordinate Matrix Market, `integer` or `real` `general`, 1-based, entries in stored (column-major) order, values as `%.17g` writes them; comment lines after the banner | `Matrix::readMM(path)` | `scipy.io.mmread(path)` |
| `tsv` | tab-separated text; `header` says whether the first line names the columns | `read.delim(path, header = ...)` | `pandas.read_csv(path, sep="\t", header=...)` |
| `npy` | NumPy format 1.0, little-endian `<f8` or `<i4`, matrices in Fortran (column-major) order | `RcppCNPy::npyLoad(path)` | `numpy.load(path)` |
| `json` | JSON | `jsonlite::fromJSON(path)` | `json.load` |
| `text` | plain text (README, one value per line) | `readLines(path)` | `open(path).read()` |
| `annoy` | Annoy's index as RcppAnnoy 0.0.23's `save()` writes it | RcppAnnoy | annoy |

Doubles in text are written with 17 significant digits, so a correctly rounded reader recovers every bit.

### Scales

The scale tells a loader which slot a matrix may go into. Only `raw_counts` is raw counts.

| `scale` | values |
|---|---|
| `raw_counts` | the input's UMI counts (or a subset of its cells), as stored |
| `corrected_counts` | SCTransform's corrected counts: sctransform's `correct()`, every cell corrected to the median sequencing depth and rounded; integers, but **not raw counts** (Seurat's SCT `counts` layer) |
| `log1p_corrected_counts` | `log1p` of the corrected counts (Seurat's SCT `data` layer) |
| `log_normalized_counts` | scuttle's `logNormCounts()` of the raw counts: `log2(x/sizeFactor + 1)` of every stored entry, with the library-size factors centred to mean 1 (Seurat's RNA `data` layer as the workflow's `emptydrops.R` makes it; M31); **not raw counts** |
| `residuals` | SCTransform's Pearson residuals of the variable features, clipped at ±sqrt(cells/30) and centred (Seurat's SCT `scale.data`) |
| `pca_embeddings`, `pca_loadings`, `pca_stdev` | RunPCA's embeddings (`u %*% diag(d)`), loadings and standard deviations |
| `graph_nn`, `graph_snn` | FindNeighbors' `SCT_nn` (0/1) and `SCT_snn` (Jaccard) graphs |
| `neighbour_indices`, `neighbour_distances` | each cell's k nearest neighbours (1-based cell numbers) and their distances |
| `none` | no matrix of values: tables of mixed columns, labels, levels, text, stage dumps |

### Roles

| `role` | file (command) | format, scale | rows; columns |
|---|---|---|---|
| `summary` | `summary.json` (all) | json | |
| `readme` | `README.txt` (`cluster --export`, `sctransform --corrected-counts`) | text | |
| `raw_counts` | `counts/matrix.mtx(.gz)` (`cluster --export`: the input, copied byte for byte); `singlets/matrix.mtx.gz` (`doubletfinder`, `scdblfinder`); `cells/matrix.mtx.gz` (`emptydrops`, M30: the called cells); `decontaminated/matrix.mtx.gz` (`decontx`, M35: the workflow's rounded decontaminated counts, integers) | matrix_market, `raw_counts` | features (the features file, column 2); cells (the barcodes file) |
| `raw_counts_cells` | `counts/barcodes.tsv(.gz)`, `singlets/barcodes.tsv.gz`, `cells/barcodes.tsv.gz`, `decontaminated/barcodes.tsv.gz` | tsv without header | |
| `raw_counts_features` | `counts/features.tsv(.gz)`, `singlets/features.tsv.gz`, `cells/features.tsv.gz`, `decontaminated/features.tsv.gz`: id, name, type | tsv without header | |
| `decontaminated_unrounded` | `decontaminated_unrounded/matrix.mtx.gz` (`decontx`, M35; docs/PLAN.md F3, decision F-2): decontX's `decontXcounts`, unrounded: every cell, the input's stored entries times their native probability. Decontaminated counts on the raw count scale, not integers (MTX field `real`) | matrix_market, `raw_counts` | features (the features file, column 2); cells (the barcodes file) |
| `decontaminated_unrounded_cells`, `decontaminated_unrounded_features` | `decontaminated_unrounded/barcodes.tsv.gz`, `features.tsv.gz` (id, name, type) | tsv without header | |
| `corrected_unrounded` | `corrected_unrounded/matrix.mtx.gz` (`scrust-soupx`, M44; docs/PLAN.md G3, decision G-2): SoupX's `adjustCounts` without `roundToInt`: every cell, the input's stored entries less their soup. Corrected counts on the raw count scale, not integers (MTX field `real`); `corrected/matrix.mtx.gz` (role `raw_counts`) holds them rounded as the workflow does | matrix_market, `raw_counts` | features (the features file, column 2); cells (the barcodes file) |
| `corrected_unrounded_cells`, `corrected_unrounded_features` | `corrected_unrounded/barcodes.tsv.gz`, `features.tsv.gz` (id, name, type) | tsv without header | |
| `rna_cell_metadata` | `cell_metadata.tsv` (`sctransform`, `pca`, `neighbors`): barcode, nCount_RNA, nFeature_RNA, and percent.mt when asked for (M15b: `--percent-mt`, `--mt-genes`, `--vars-to-regress percent.mt`; its shape then has 4 columns) | tsv | cells (`barcode`) |
| `cell_metadata` | `metadata.tsv` (`cluster`): barcode, nCount_RNA, nFeature_RNA, percent.mt (when asked for, M15b), nCount_SCT and nFeature_SCT (with `--export`), each `res.` column, seurat_clusters, silhouette_width, silhouette_other, neighborhood_purity, purity_maximum, then sizeFactor (with `--log-norm-counts`, M31) and `--metadata`'s columns | tsv | cells (`barcode`) |
| `cluster_labels` | `seurat_clusters.tsv`: barcode, seurat_clusters | tsv | cells (`barcode`) |
| `cluster_levels` | `seurat_clusters_levels.txt`, `<column>_levels.txt`: a factor's levels in order, one per line | tsv without header | |
| `cluster_columns` | `clusters.tsv`: barcode, one column per resolution | tsv | cells (`barcode`) |
| `workflow_cluster_ids`, `workflow_nclusters` | `cluster_ids.txt`, `nclusters.txt`, as the workflow's `write_cluster_metadata` writes them | tsv without header; text | |
| `optimizer_ids` | `optimizer_ids.tsv`: each resolution's optimizer result before GroupSingletons | tsv | cells (`barcode`) |
| `sct_cell_attributes` | `cell_attr.tsv`: barcode, umi, log_umi (Seurat's SCTModel `cell.attributes`) | tsv | cells (`barcode`) |
| `sct_feature_attributes` | `gene_attr.tsv`: the model genes' id, name and attributes (SCTModel `feature.attributes`) | tsv | features (`name`) |
| `sct_model_pars` | `model_pars.tsv`: the fitting genes' theta, (Intercept), log_umi | tsv | features (`name`) |
| `sct_model_pars_fit` | `model_pars_fit.tsv`: the regularised parameters of every model gene (SCTModel `model.pars`) | tsv | features (`name`) |
| `sct_variable_features` | `variable_features.tsv`: id, name, highest residual variance first (`VariableFeatures()`) | tsv | variable_features (`name`) |
| `sct_scale_data` | `scale_data.npy` | npy, `residuals` | variable_features (`variable_features.tsv`, `name`); cells (`cell_attr.tsv`, `barcode`) |
| `sct_counts` | `corrected_counts.mtx.gz` | matrix_market, `corrected_counts` | features (`sct_features.tsv.gz`, column 1); cells (`sct_cells.tsv.gz`, column 1) |
| `sct_data` | `log1p_corrected_counts.mtx.gz` | matrix_market, `log1p_corrected_counts` | as `sct_counts` |
| `rna_logcounts` | `rna_logcounts.mtx.gz` (`cluster --export --log-norm-counts`, M31; `emptydrops --cluster-export`'s `cells_clusters/`): scuttle's logcounts, the input counts' entries | matrix_market, `log_normalized_counts` | features (`counts/`'s features file, column 2); cells (`counts/`'s barcodes) |
| `sct_features` | `sct_features.tsv.gz`: the model genes' names, in the counts' order | tsv without header | |
| `sct_cells` | `sct_cells.tsv.gz`: the cells' barcodes | tsv without header | |
| `pca_embeddings` | `pca/embeddings.tsv`: barcode, PC_1, ... | tsv, `pca_embeddings` | cells (`barcode`) |
| `pca_loadings` | `pca/loadings.tsv`: id, name, PC_1, ... | tsv, `pca_loadings` | variable_features (`name`) |
| `pca_stdev` | `pca/stdev.tsv`: pc, stdev | tsv, `pca_stdev` | components (`pc`) |
| `rng_state` | `pca/random_seed.txt`: R's `.Random.seed` after RunPCA | text | |
| `knn_index`, `knn_distance` | `neighbors/knn_index.tsv`, `knn_distance.tsv`: barcode, nn_1, ..., nn_k | tsv, `neighbour_indices`, `neighbour_distances` | cells (`barcode`) |
| `graph_nn`, `graph_snn` | `neighbors/nn.mtx.gz`, `snn.mtx.gz` | matrix_market, `graph_nn`, `graph_snn` | cells, both: `metadata.tsv`'s `barcode` in `scrust cluster`'s output (whose `neighbors/` may hold R's graphs without `knn_index.tsv`), `knn_index.tsv`'s in `scrust neighbors`' |
| `annoy_index` | `neighbors/annoy.ann` (`--annoy yes`) | annoy | |
| `doublet_calls` | `cells.tsv` (`doubletfinder`): barcode, pANN, classification | tsv | cells (`barcode`) |
| `doublet_calls` | `cells.tsv` (`scdblfinder`, M23): barcode, scDblFinder.class, scDblFinder.score, scDblFinder.weighted, scDblFinder.cxds_score | tsv | cells (`barcode`) |
| `doublet_table` | `table.tsv` (`scdblfinder`): scDblFinder's table (`returnType = "table"`): name (the barcodes, then `rDbl.1`, ...), type, the kNN features, the sizes, src, cxds_score, include.in.training, score, class | tsv | |
| `doublet_selected_features` | `selected_features.tsv` (`scdblfinder`): feature (the counts' row names), scDblFinder.selected | tsv | |
| `messages` | `messages.tsv` (`scdblfinder`): the call's messages and warnings, in order: `message` or `warning`, a tab, the text | tsv without header | |
| `droplet_table` | `emptydrops.tsv.gz` (`emptydrops`, M30): emptyDrops' `DataFrame`, one row per barcode in input order: barcode, Total, LogProb, PValue, Limited, FDR (`NA` for the barcodes not tested) | tsv (gzipped) | cells (`barcode`): every barcode of the raw matrix |
| `cell_annotations` | `cells_metadata.tsv` (`emptydrops --cluster-export`, M31): barcode, nCount_originalexp, nFeature_originalexp, Sample (with `--sample`), Barcode: the saved object's metadata columns besides the clustering's, given to the clustering as `--metadata` | tsv | cells (`barcode`) |
| `decontx_contamination` | `contamination.tsv` (`decontx`, M35): one row per cell: barcode, contamination, decontX_clusters (the labels renumbered 1..K), theta, dropped (`TRUE` when the rounding left the cell with no counts) | tsv | cells (`barcode`) |
| `decontx_phi`, `decontx_eta` | `phi.tsv.gz`, `eta.tsv.gz` (`decontx`, M35): genes x K, id, symbol, then one column per cluster | tsv (gzipped) | |
| `decontx_loglik` | `loglik.txt` (`decontx`, M35): the log-likelihoods decontX records, one per line | text | |
| `decontx_umap` | `umap.tsv` (`decontx --umap` or `--own-clusters`, M37, M38): decontX's UMAP, one row per cell: barcode, DecontX_UMAP_1, DecontX_UMAP_2 | tsv | cells (`barcode`) |
| `soupx_soup_profile` | `soup_profile.tsv` (`scrust-soupx`, M44): SoupX's soup profile (`estimateSoup`: the raw droplets with 0 < total < 100), one row per feature in the input's order: id, symbol, est (the feature's share of the soup), counts | tsv | features (`id`) |
| `soupx_markers` | `markers.tsv` (`scrust-soupx`, M44): `autoEstCont`'s markers (`fit$markersUsed`: `quickMarkers`' table, each gene's best row with tf-idf above `tfidfMin`, by decreasing tf-idf) | tsv | |
| `soupx_estimates` | `estimates.tsv` (`scrust-soupx`, M44): `autoEstCont`'s estimates (`fit$dd`), one row per marker and cluster: the non-expression flag, the ratio, counts, the expression FDR, the 95% interval, whether it is used | tsv | |
| `soupx_posterior` | `posterior.tsv` (`scrust-soupx`, M44): the contamination fraction's grid (`seq(0, 1, .001)`), the posterior and the prior (the data of `autoEstCont`'s plot) | tsv | |
| `soupx_metadata` | `metadata.tsv` (`scrust-soupx`, M44): one row per cell, in input order: barcode, nUMIs, clusters (as given), rho (the contamination fraction set) | tsv | cells (`barcode`) |
| `ambient_profile` | `ambient.tsv` (`emptydrops`, M30): the ambient proportions, one row per kept gene: index (its row in the input, 1-based), id, symbol, name (`make.unique` of the symbols), proportion | tsv | features (`name`) |
| `doublet_sweep_stats`, `doublet_bcmvn` | `sweep_stats.tsv`, `bcmvn.tsv` (`doubletfinder`) | tsv | |
| `stage_dump`, `stage_index`, `stage_scalars`, `start_partitions` | `stages/` (`--dump-stages`, `--keep-stages`): the instrumented R runs' layout, for validation | npy, tsv, json | |
| `nested_output` | `clusters/summary.json`, `singlets_clusters/summary.json` (`doubletfinder`, M15; `scdblfinder`, M24; `clusters/` and `corrected_clusters/` of `scrust-soupx`, M45, written by `scrust cluster` run as a separate program): a nested scrust output's own summary, whose manifest lists its files ([Nested outputs](#nested-outputs-m15)) | json, `none` | |

In `scrust cluster`'s output these files sit under `sct/`, `pca/` and `neighbors/` as listed; in `scrust sctransform`'s, `scrust pca`'s and `scrust neighbors`' outputs, at the top. A `path` is always the full relative path.

## The naming rules

They keep normalised data from being taken for raw counts (C3f):

1. A file named as a 10x reader looks for (`matrix.mtx`, `barcodes.tsv`, `features.tsv`, `genes.tsv`, gzipped or not) has role `raw_counts`, `raw_counts_cells` or `raw_counts_features`, or (M35) one of the unrounded decontaminated counts' roles, `decontaminated_unrounded`, `decontaminated_unrounded_cells` or `decontaminated_unrounded_features`, or (M44) SoupX's unrounded corrected counts' roles, `corrected_unrounded`, `corrected_unrounded_cells` or `corrected_unrounded_features`: counts on the raw count scale too, under roles a loader looking for `raw_counts` never takes (decision F-2, docs/PLAN.md F3).
2. A directory holding such a file holds nothing else: no directory holding normalised data has a 10x name, and `scrust cluster --export`'s only 10x directory is `counts/`.
3. No other file's name ends in `matrix.mtx` or `matrix.mtx.gz` (scanpy's `read_10x_mtx(path, prefix=p)` reads `<p>matrix.mtx.gz`).
4. A file with role `raw_counts`, `decontaminated_unrounded` or `corrected_unrounded` has scale `raw_counts`.

So Seurat's `Read10X` and scanpy's `read_10x_mtx`, with or without `prefix=`, fail on `sct/` and on an export's top directory, and read `counts/` (checked by `validation/R/guard_read10x.R` and `validation/python/guard_read10x.py`, M13).

The normalised matrices also say what they are: right after the Matrix Market banner, comment lines state what the matrix holds, that it is **not** raw counts, scrust's version and command (`provenance.command`), and the SHA-256 of each input file.

## For loaders (M14)

The loaders, `loaders/R/scrustio` (Seurat, SingleCellExperiment) and `loaders/python/scrustio` (AnnData), are written against this document (milestone M14; docs/PLAN.md C3g):

- Find files by `role`, never by name; refuse a manifest whose `schema` or `version` is not this one.
- Ignore the roles a loader does not use, `nested_output` among them: a nested output's files are its own manifest's, and it loads on its own, from its directory ([Nested outputs](#nested-outputs-m15)).
- Put a matrix only into a slot meant for its `scale`: `raw_counts` into counts slots (Seurat's RNA `counts`, SingleCellExperiment's `counts`, AnnData's `layers["counts"]`); `corrected_counts` and `log1p_corrected_counts` only into the SCT assay's `counts` and `data` (or `altExp(sce, "SCT")`, AnnData's `layers["sct_corrected_counts"]` and `X`); `residuals` only into `scale.data` (or its equivalents); `log_normalized_counts` only into Seurat's RNA `data` layer (the SingleCellExperiment's `logcounts` assay, AnnData's `layers["logcounts"]`; M31). Each slot takes exactly one role, one scale and one format; the loaders refuse any other, a Matrix Market file whose comment lines say "NOT raw counts" for a raw-count slot, and a file not so marked for a slot of normalised data.
- Take row and column names from `rows` and `columns`, and check their counts against `shape`.
- `sct_scale_data`'s rows are in `VariableFeatures()` order; Seurat keeps `scale.data`'s rows in the SCT assay's gene order (C3g), which `sct_features` gives.
- Check `sha256` before reading, when the user asks for it (a file can be large).
- A file of role `cluster_levels` holds the levels of the column it is named after (`<column>_levels.txt`). Version 1 has no field that links a levels file to its column, so this is the one place the loaders read a file's name: to know which column a file found by its role belongs to, not to find it. Fields may be added within the version: a field naming the column (`levels_of`, say) would let a loader do without the name.
- `metadata.tsv`'s and `cell_metadata.tsv`'s `percent.mt` (M15b, when the output computed it) is a double column, `%.17g` text, `NaN` for a cell without counts: the loaders type it so, after `nFeature_RNA`, as the workflow's objects hold it. What defined it (the workflow's pattern, or a list of feature ids with the file's SHA-256), the features it counts and the ids not found are in `summary.json`'s `result.sctransform.percent_mt`, the regression of SCTransform's `vars.to.regress` in `result.sctransform.regression`; these are records, not files, so the schema does not change.
- Seurat's SCT `data` layer holds the C library's `log1p` of the corrected counts (R's). The loaders read it from the `sct_data` file and check it against `log1p` of `sct_counts`; Python must use `math.log1p` for that check, since numpy's `np.log1p` can differ in the last bit (M14).
