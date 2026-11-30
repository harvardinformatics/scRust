# `scrust neighbors`: FindNeighbors

`scrust neighbors` runs Seurat 5.5.1's `FindNeighbors()` on cell embeddings, bit for bit: the embedding columns rounded to float, the Annoy forest RcppAnnoy 0.0.23 builds (Annoy 1.17.3), each cell's k nearest neighbours, the 0/1 kNN graph `SCT_nn` and the shared-nearest-neighbour graph `SCT_snn` (`ComputeSNN`, pruned at `prune.SNN`). No BLAS is involved, so its results do not depend on the machine or the thread count.

```bash
scrust neighbors --pca pca --dims 1:30 --annoy yes --out nn --threads 4
```

## Inputs

| option | what |
|---|---|
| `--pca <dir>` | cell embeddings: a [`scrust pca`](pca.md) output (`embeddings.tsv`), or `embeddings.npy` (cells × components) with the barcodes in `barcodes.tsv` beside it or in `../metadata.tsv`, as R reference runs write them |
| `--dims D` | the embedding columns used, 1-based: `a:b`, numbers, comma-separated lists (default `1:10`, Seurat's; the workflow uses `1:30`) |
| `--k N` | `k.param` (default 20) |
| `--trees N` | `n.trees` (default 50) |
| `--metric euclidean\|cosine\|manhattan` | `annoy.metric` (default euclidean) |
| `--prune X` | `prune.SNN` (default `1/15`) |
| `--search-k N` | `search.k` (default -1, the only value FindNeighbors uses) |
| `--annoy yes\|no` | also write the index (default no) |
| `--threads N` | threads for the search and the graphs; the build is sequential, as in RcppAnnoy |

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `knn_index.tsv` | `knn_index` | tsv | `barcode`, `nn_<i>`... | always: each cell's k neighbours, 1-based cell numbers, nearest first |
| `knn_distance.tsv` | `knn_distance` | tsv | `barcode`, `nn_<i>`... | always: their distances, Annoy's floats written exactly |
| `nn.mtx.gz` | `graph_nn` | matrix_market | — | always: `SCT_nn`, cells × cells, 1 at (cell, neighbour); rows and columns in `knn_index.tsv`'s order |
| `snn.mtx.gz` | `graph_snn` | matrix_market | — | always: `SCT_snn`, cells × cells, Jaccard values |
| `annoy.ann` | `annoy_index` | annoy | — | with `--annoy yes`: the index in RcppAnnoy's file format |
| `cell_metadata.tsv` | `rna_cell_metadata` | tsv | `barcode`, `nCount_RNA`, `nFeature_RNA`, [`percent.mt`] | when the `--pca` input carries one |
| `summary.json` | `summary` | json | — | always: `parameters`, `result` (the build's statistics, the graphs' sizes), `run`, `files` |

## Reading the outputs

```r
snn <- Matrix::readMM("nn/snn.mtx.gz")
knn <- read.delim("nn/knn_index.tsv", row.names = 1)
dimnames(snn) <- list(rownames(knn), rownames(knn))
summary(Matrix::rowSums(snn > 0))
```

```python
import gzip, scipy.io
import pandas as pd
knn = pd.read_csv("nn/knn_index.tsv", sep="\t", index_col="barcode")
snn = scipy.io.mmread(gzip.open("nn/snn.mtx.gz")).tocsr()
print(knn.shape, snn.nnz)
```

<!-- check: skip (needs the annoy package, which the loaders' env does not have) -->
```python
from annoy import AnnoyIndex          # if the annoy package is installed
index = AnnoyIndex(30, "euclidean")   # f = the number of dims used
index.load("nn/annoy.ann")
print(index.get_n_items())
```

The loaders read the graphs inside a `scrust cluster` output (`neighbors/`): Seurat's graphs `SCT_nn` and `SCT_snn`, the SingleCellExperiment's `colPairs`, AnnData's `obsp["sct_nn"]` and `obsp["sct_snn"]` ([cluster.md](cluster.md#reading-the-outputs-with-the-loaders)). Go on with `scrust cluster --snn nn` ([cluster.md](cluster.md#inputs-four-starting-points)).
