# Formats every command shares

Every scrust output is a directory of plain files: 10x count directories, tab-separated tables, Matrix Market and `.npy` matrices, one-value-per-line text files, and `summary.json`. This page describes each kind once and shows how to read it; the command pages list which files each command writes. The manifest's full schema (every role and scale) is [docs/output_manifest.md](../output_manifest.md).

## 10x count directories

A directory holding `matrix.mtx(.gz)`, `barcodes.tsv(.gz)` and `features.tsv(.gz)` in Cell Ranger v3's layout. scrust reads one as its counts (`--counts`), gzipped or not, and writes one wherever it writes raw counts: `scrust doubletfinder`'s `singlets/` and an export's `counts/`. Nothing else scrust writes has these names ([the naming rules](../output_manifest.md#the-naming-rules)).

| file | contents |
|---|---|
| `matrix.mtx.gz` | coordinate Matrix Market, `integer` or `real` `general`, genes × cells, 1-based, entries in stored (column-major) order, explicit zeros kept, values as `%.17g` writes them |
| `barcodes.tsv.gz` | one barcode per line, the columns |
| `features.tsv.gz` | one feature per line, the rows: id, name, type (`Gene Expression`), tab-separated, no header |

- `singlets/` keeps every kept cell's column exactly as stored in the input, in input order, and the input's feature lines unchanged.
- An export's `counts/` is the input copied byte for byte, whatever its compression; its files keep the input's names.

Read them:

```r
counts <- Seurat::Read10X("df/singlets")                 # dgCMatrix, Seurat's row names
dim(counts)
sce <- DropletUtils::read10xCounts("df/singlets")        # if DropletUtils is installed
```

```python
import scanpy as sc
adata = sc.read_10x_mtx("df/singlets")                   # cells x genes, var_names made unique
print(adata.shape)
```

With the loaders, a 10x directory inside a scrust output loads through that output's manifest: `scrustio::load_seurat("df")` puts `singlets/` in the RNA assay's `counts` layer, `scrustio.load_anndata("df")` in `layers["counts"]` ([doubletfinder.md](doubletfinder.md#reading-the-outputs)).

## Tables (TSV)

Tab-separated text. Most have a header line naming the columns, and the first column is the row's identifier (`barcode` for a table of cells, `id` and `name` for a table of features). Doubles are written with 17 significant digits (`%.17g`), so a correctly rounded reader recovers every bit; a cell with no value for a double column (`percent.mt` of a cell without counts) holds `NaN`. Cluster labels are text, such as `0`, `1`, `2`: keep them as strings and order them by their levels file.

```r
md <- read.delim("cl/metadata.tsv", check.names = FALSE, colClasses = c(barcode = "character", seurat_clusters = "character"))
md$seurat_clusters <- factor(md$seurat_clusters, levels = readLines("cl/seurat_clusters_levels.txt"))
str(md)
```

```python
import pandas as pd
md = pd.read_csv("cl/metadata.tsv", sep="\t", dtype={"barcode": str, "seurat_clusters": str})
levels = open("cl/seurat_clusters_levels.txt").read().split("\n")[:-1]
md["seurat_clusters"] = pd.Categorical(md["seurat_clusters"], categories=levels)
print(md.dtypes)
```

Use `check.names = FALSE` in R: several column names (`percent.mt`, `SCT_snn_res.0.8`, `(Intercept)`) are not syntactic, and `read.delim` would otherwise rename some of them.

## Levels files

`seurat_clusters_levels.txt` and `<column>_levels.txt`: a factor's levels in order, one per line, no header. A levels file belongs to the column it is named after. `scrust doubletfinder --clusters` reads `seurat_clusters_levels.txt` from beside the labels file when `--cluster-levels` is not given.

## Matrix Market

Coordinate Matrix Market (`%%MatrixMarket matrix coordinate integer|real general`), 1-based, entries in stored (column-major) order, values as `%.17g` writes them. scrust writes it for the 10x matrices above, the neighbour graphs (`nn.mtx.gz`, `snn.mtx.gz`, cells × cells) and SCTransform's corrected counts and their log1p. The normalised matrices carry comment lines right after the banner, saying what the matrix holds, that it is **not** raw counts, scrust's version and command, and the SHA-256 of each input file. Matrix Market readers skip comments.

```r
snn <- Matrix::readMM("cl/neighbors/snn.mtx.gz")
md <- read.delim("cl/metadata.tsv", check.names = FALSE)
dimnames(snn) <- list(md$barcode, md$barcode)
```

```python
import scipy.io, gzip
snn = scipy.io.mmread(gzip.open("cl/neighbors/snn.mtx.gz")).tocsr()
print(snn.shape, snn.nnz)
```

The rows and columns are named elsewhere: a matrix's manifest entry says which file and column hold them (its `rows` and `columns`); the command pages give them too.

## `.npy`

NumPy format 1.0, little-endian `<f8` (or `<i4`), matrices in Fortran (column-major) order, as R's own `.npy` writer lays them out: `scale_data.npy` (variable features × cells) and the stage dumps.

```r
m <- scrustio::read_manifest("export")
sd <- scrustio::read_entry(m, "sct_scale_data")          # with its row and column names
dim(sd)
```

(`RcppCNPy::npyLoad()` reads it too, without the names, where RcppCNPy is installed.) `scrustio::read_entry()` reads any listed file by its format, with the row and column names its manifest entry points to: a sparse matrix, a data frame, an array, a list or lines.

```python
import numpy as np
sd = np.load("export/sct/scale_data.npy")                # variable features x cells
print(sd.shape, np.isfortran(sd))
```

## `summary.json` and its manifest

Every command but `scrust knn` writes `summary.json`, one JSON object:

| member | what |
|---|---|
| `result` | what was computed (deterministic: the same in every run of the same inputs and kernel) |
| `run` | how the run went: its parameters (for `scrust cluster` and `scrust doubletfinder`), timings and peak memory per phase, warnings (`notes`), and the environment fingerprint (`fingerprint`: CPU, OpenBLAS kernel and threads, glibc) |
| `parameters` | the run's parameters (`scrust sctransform`, `pca`, `neighbors`) |
| `tool`, `reference`, `scrust_version` | what the command reproduces, and scrust's version (`sctransform`, `pca`, `neighbors`, `cluster`) |
| `files` | the manifest: every file of the directory with its role, scale, format, shape, row and column identifiers, size and SHA-256, and how the output was made (`provenance`: the command line, each input's files and checksums, the R functions reproduced, the parameters and seeds) |

```r
s <- jsonlite::fromJSON("df/summary.json")
s$result$pK
s$files$entries[, c("path", "role", "scale")]
```

```python
import json
s = json.load(open("df/summary.json"))
print(s["result"]["pK"], [e["path"] for e in s["files"]["entries"]])
```

The loaders read the manifest, not the file names: `scrustio::read_manifest("cl")` in R, `scrustio.read_manifest("cl")` in Python, and `python -m scrustio manifest cl` lists the files by role. `scrust validate manifest --dir <dir>` checks that a directory still matches its manifest ([validate.md](validate.md)).

### Nested outputs

A subdirectory can itself be a complete scrust output, with its own `summary.json` and manifest: `scrust doubletfinder`'s `clusters/` and `singlets_clusters/`, each a `scrust cluster` output. The parent's manifest lists only the nested `summary.json`, with role `nested_output`; the nested manifest lists the rest. Read a nested output on its own, from its directory: `scrustio::load_seurat("df_fly/singlets_clusters")`, `scrustio::add_scrust(obj, "df_fly/clusters")`, `scrustio.load_anndata("df_fly/singlets_clusters")`. A loader given the parent never opens them ([docs/output_manifest.md](../output_manifest.md#nested-outputs-m15)).

## Feature names

scrust and the tools around it name features in three ways:

| naming | rule | example: names `A`, `Pakap`, `Pakap`, `mt_Co1` |
|---|---|---|
| **scrust's files** | `features.tsv`'s column 2 as written: a repeated symbol stays repeated | `A`, `Pakap`, `Pakap`, `mt_Co1` |
| **Seurat's row names** | `Read10X()` makes column 2 unique with `make.unique()` (`.1`, `.2`, ...), then `CreateSeuratObject()` replaces `_` and `\|` with `-` | `A`, `Pakap`, `Pakap.1`, `mt-Co1` |
| **AnnData's `var_names`** | scanpy's `read_10x_mtx()` and the Python loader make column 2 unique as anndata's `var_names_make_unique()` does (`-1`, `-2`, ...); `_` is kept | `A`, `Pakap`, `Pakap-1`, `mt_Co1` |

Each file that names features, and how:

| file | identifiers |
|---|---|
| `features.tsv.gz` of `input/`, `singlets/`, `counts/` | id, name, type: the input's lines, unchanged |
| `gene_attr.tsv`, `model_pars.tsv`, `model_pars_fit.tsv`, `variable_features.tsv` (SCTransform's), `loadings.tsv` (RunPCA's) | `id` (column 1 of `features.tsv`) and `name` (column 2, as written) |
| `sct_features.tsv.gz` (the corrected counts' rows) | column 2, as written, one per line |

What the loaders do about it:

- **Seurat (`load_seurat`)** names every row as Seurat would (`scrustio::seurat_feature_names()`), and maps each list of features (the SCT genes, the variable features, the model's genes, the PCA's loadings) onto the counts' rows, by name, or by id where names repeat.
- **SingleCellExperiment (`load_sce`)** uses column 2 made unique with `make.unique()` (`_` kept), with the ids, names and types in `rowData`.
- **AnnData (`load_anndata`)** uses column 2 made unique as `var_names_make_unique()` does, with `var["gene_ids"]` and `var["feature_types"]`.

The workflow's `percent.mt` pattern, `"(?i)^mt-"`, is matched on Seurat's row names, so `mt_Co1` matches as `mt-Co1` ([cluster.md](cluster.md#percentmt-and-varstoregress)). An id list (`--mt-genes`) is matched on column 1 instead, which is unique in Cell Ranger's files.
