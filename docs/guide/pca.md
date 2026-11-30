# `scrust pca`: RunPCA

`scrust pca` runs Seurat 5.5.1's `RunPCA()` on an SCT assay as R computes it, bit for bit under the same OpenBLAS kernel: PrepDR's zero-variance filter, `set.seed(seed.use)`, irlba 2.4.1's truncated SVD of `t(scale.data)`, the standard deviations, the loadings and the embeddings `u %*% diag(d)`.

```bash
scrust pca --sct sct --npcs 50 --seed 12345 --out pca --threads 4
```

## Inputs

| option | what |
|---|---|
| `--sct <dir>` | a [`scrust sctransform`](sctransform.md) output: `scale_data.npy`, `variable_features.tsv` (its rows), `cell_attr.tsv` (its barcodes), and `cell_metadata.tsv`, carried forward |
| `--npcs N` | the number of components (default 50, Seurat's; at most features − 1) |
| `--seed N` | `seed.use` (default 42, Seurat's; the workflow uses 12345) |
| `--threads N` | threads; no result depends on it |

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `embeddings.tsv` | `pca_embeddings` | tsv | `barcode`, `PC_<i>`... | always: the cell embeddings, Seurat's `pca` reduction |
| `loadings.tsv` | `pca_loadings` | tsv | `id`, `name`, `PC_<i>`... | always: the feature loadings, rows in `VariableFeatures()` order (the features PrepDR keeps) |
| `stdev.tsv` | `pca_stdev` | tsv | `pc`, `stdev` | always: the standard deviations, d / sqrt(cells − 1) |
| `random_seed.txt` | `rng_state` | text | — | always: R's `.Random.seed` after RunPCA, one integer per line |
| `cell_metadata.tsv` | `rna_cell_metadata` | tsv | `barcode`, `nCount_RNA`, `nFeature_RNA`, [`percent.mt`] | always: the `--sct` input's, carried forward |
| `summary.json` | `summary` | json | — | always: `parameters`, `result` (irlba's d, iterations, products and convergence, `total_variance`), `run`, `files` |

## Reading the outputs

```r
emb <- read.delim("pca/embeddings.tsv", row.names = 1)
sdev <- read.delim("pca/stdev.tsv")$stdev
dim(emb)
```

```python
import pandas as pd
emb = pd.read_csv("pca/embeddings.tsv", sep="\t", index_col="barcode")
loadings = pd.read_csv("pca/loadings.tsv", sep="\t", index_col="id")
print(emb.shape, loadings.shape)
```

The loaders read a PCA inside a `scrust cluster` output (`pca/`): `load_seurat()` as the `pca` reduction, `load_sce()` as `reducedDim(sce, "PCA")`, `load_anndata()` as `obsm["X_pca"]`, `varm["PCs"]` and `uns["pca"]` ([cluster.md](cluster.md#reading-the-outputs-with-the-loaders)). A `scrust pca` output on its own holds no counts; go on with `scrust neighbors --pca` or `scrust cluster --pca`.
