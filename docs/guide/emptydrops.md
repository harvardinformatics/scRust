# `scrust emptydrops`: emptyDrops (DropletUtils 1.30.0)

`scrust emptydrops` calls cells from a raw droplet matrix as the workflow's `emptydrops.R` does: `set.seed(12345)`, then DropletUtils 1.30.0's `emptyDrops(counts(raw))` with every default, then the barcodes with `FDR < 0.001`. Every stage runs in Rust:
- the totals and the ambient profile, with edgeR 4.8.2's Good–Turing proportions;
- the multinomial log-probabilities;
- the Monte Carlo p-values (dqrng 0.3.2's seeds from R's stream, `pcg32`, Boost 1.90's alias table);
- `barcodeRanks`' knee (`retain`), Benjamini–Hochberg and the call.

No BLAS is involved, so every result is R's bit for bit on any machine. The command keeps every output of `emptyDrops` and writes the called cells' counts as a new 10x directory, `cells/`: the workflow's `<sample>_emptydrops_filtered_matrix/`, which SoupX and decontX read.

```bash
scrust emptydrops --raw raw --out ed --threads 4
```

## Inputs

| option | what |
|---|---|
| `--raw <dir>` | Cell Ranger's `raw_feature_bc_matrix/`: every barcode, every feature, gzipped or not ([formats.md](formats.md#10x-count-directories)) |
| `--lower N` | `emptyDrops`' `lower` (100): the barcodes with at most this many counts make the ambient profile and are not tested |
| `--niters N` | the Monte Carlo's iterations (10000) |
| `--fdr X` | the cells are the barcodes with `FDR < X` (0.001, the workflow's cut since pipeline `665b78d`; it was 0.01 before). Barcodes that were not tested are never called |
| `--seed N` | the `set.seed()` before the call (12345, the workflow's) |

`emptyDrops`' other arguments (`retain`, `test.ambient`, `ignore`, `alpha`, `by.rank`, `known.empty`, `barcode.args`) stay at their defaults, as the workflow calls it. `--threads N` splits the Monte Carlo's iterations into blocks; no result depends on it.

The cut changes only which barcodes are called (`cells/`, the clustering and the summary's counts). The table and the ambient profile are the same at any cut:

```bash
scrust emptydrops --raw raw --fdr 0.01 --out ed_fdr01 --threads 4
```

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `emptydrops.tsv.gz` | `droplet_table` | tsv | `barcode`, `Total`, `LogProb`, `PValue`, `Limited`, `FDR` | always: `emptyDrops`' `DataFrame`, one row per barcode in the input's order; doubles as `%.17g`, `NA` for the barcodes not tested (at or below `--lower`), `Limited` as `TRUE`/`FALSE` |
| `ambient.tsv` | `ambient_profile` | tsv | `index`, `id`, `symbol`, `name`, `proportion` | always: the metadata's `ambient` proportions, one row per gene with counts in the ambient pool: its row in the input (1-based), id, symbol, the row name `emptydrops.R` gives it (`make.unique` of the symbols) and its Good–Turing proportion |
| `cells/matrix.mtx.gz` | `raw_counts` | matrix_market | — | always: the called cells' counts, every kept column exactly as stored, in the input's order |
| `cells/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | always |
| `cells/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | always: the input's feature lines |
| `cells_metadata.tsv` | `cell_annotations` | tsv | `barcode`, `nCount_originalexp`, `nFeature_originalexp`, [`Sample`], `Barcode` | with `--cluster-export`: the saved object's own columns, for `cells_clusters/` ([below](#the-saved-objects-own-parts---cluster-export)) |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |
| `cells_clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | with `--cluster` ([below](#clustering-the-called-cells---cluster-cells_clusters)) |

`cells/` is the count data out that every scrust tool that filters counts writes ([README.md](README.md#two-design-rules)). It is a plain 10x directory, so `Read10X`, `read_10x_mtx`, DropletUtils, SoupX's and decontX's scripts, or `scrust cluster --counts` take it as the next step's input. It holds exactly the files of the workflow's `<sample>_emptydrops_filtered_matrix/` once both are decompressed: the 30 outputs of the workflow's rerun were checked file by file (docs/validation/emptydrops.md, M32).

### `summary.json`

| member | what |
|---|---|
| `result` | the barcodes and features (`n_barcodes`, `n_features`), the genes in the ambient profile (`n_kept_genes`), the droplets tested, `Limited` and retained (`n_tested`, `n_limited`, `n_retained`), `n_cells` at `fdr`; the metadata `emptyDrops` attaches (`lower`, `niters`, `alpha`, `retain`); `barcodeRanks`' `knee` and `inflection` (also as `%.17g` text); Good–Turing's internals (`good_turing`); the digests of R's `.Random.seed` before and after the call (`rng`) and of the files; with `--cluster`, `cluster`: its `dir`, `n_cells`, `n_clusters` and `seurat_clusters_levels` |
| `run` | the raw input, `parameters` (the call's and, with `--cluster`, the clustering's after its preset and file), the threads, `cells` (the size of `cells/`), timings and peak memory per phase, `fingerprint` |
| `files` | the manifest, which lists `cells_clusters/` by its own `summary.json` ([formats.md](formats.md#nested-outputs)) |

## Clustering the called cells (`--cluster`; `cells_clusters/`)

The workflow's `emptydrops.R` clusters the called cells before saving them. With `--cluster`, after the call, the cells go from memory through the clustering chain: `percent.mt`, `SCTransform`, the PCA guard (in `emptydrops`' context), `RunPCA`, `FindNeighbors`, `FindClusters`, and the silhouette and purity. RunUMAP changes nothing downstream and is left out.

| option | what |
|---|---|
| `--cluster` | cluster the called cells, into `cells_clusters/` |
| `--cluster-preset workflow\|seurat` | the preset (`workflow` by default: the workflow's calls) |
| `--cluster-params <file.toml>` | a parameter file, as `scrust cluster --params` reads it ([cluster.md](cluster.md#parameters)) |
| `--cluster-metadata <tsv>` | `--metadata` for the cells, by barcode: columns for `vars.to.regress` |
| `--mt-genes <file>` | `percent.mt`'s features by id, as `scrust cluster --mt-genes` reads them; by default, the workflow's pattern `"(?i)^mt-"` on Seurat's row names ([cluster.md](cluster.md#percentmt-and-varstoregress)) |
| `--cluster-export` | also the export, with the saved object's own parts ([below](#the-saved-objects-own-parts---cluster-export)) |
| `--sample <id>` | the `Sample` column, as the workflow names the sample, with `--cluster-export` |

`cells_clusters/` holds what `scrust cluster --counts <out>/cells --preset workflow --percent-mt` writes with the same options, byte for byte, apart from the timings and the command line in its `summary.json` ([chaining.md](chaining.md#in-one-process-scrust-emptydrops)). The workflow's `nclusters.txt` and `cluster_ids.txt` are its `nclusters.txt` and `cluster_ids.txt`. Its labels, levels, silhouette widths and purities are the saved objects' on all 30 outputs of the workflow's rerun, in the production profile.

### The saved object's own parts (`--cluster-export`)

The workflow's saved object holds two things that the chain's export alone does not:
- scuttle's `logNormCounts()`, as the RNA assay's `data` layer;
- the columns `sizeFactor`, `nCount_originalexp`, `nFeature_originalexp`, `Sample` and `Barcode`.

`--cluster-export` writes them, as `scrust cluster --log-norm-counts --export` with `cells_metadata.tsv` as `--metadata`:
- `cells_clusters/rna_logcounts.mtx.gz`: `log2(x/sizeFactor + 1)` of every stored count, computed as scuttle does. It is normalised data, never 10x counts, and its comment lines say it is **not** raw counts ([cluster.md](cluster.md#the-export---export));
- `sizeFactor` in `cells_clusters/metadata.tsv`: scuttle's library-size factors, centred to mean 1;
- `cells_metadata.tsv`'s columns at the end of `cells_clusters/metadata.tsv`: the counts' totals and detected features under the names `as.Seurat` gives them, the sample id (`--sample`) and the barcode.

```bash
scrust emptydrops --raw raw --out ed_cl --cluster --cluster-export --sample test --threads 4
```

## Options that change which files are written

- `--cluster`: `cells_clusters/`.
- `--cluster-export`: `cells_metadata.tsv`, and in `cells_clusters/` the export (`counts/`, `sct/`, `README.txt`), `rna_logcounts.mtx.gz` and the columns of `metadata.tsv` above.
- `--cluster-metadata`, `--mt-genes`, or a `--cluster-params` file's `percent_mt`, `mt_genes` or `vars_to_regress`: columns of `cells_clusters/metadata.tsv`.
- Nothing else changes the files written: `--lower`, `--niters`, `--fdr` and `--seed` change their contents.

## Reading the outputs

With standard readers:

```r
ed <- read.delim("ed/emptydrops.tsv.gz", colClasses = c("character", rep("numeric", 3), "logical", "numeric"))
table(called = !is.na(ed$FDR) & ed$FDR < 0.001)
ambient <- read.delim("ed/ambient.tsv")
head(ambient[order(-ambient$proportion), ])
s <- jsonlite::fromJSON("ed/summary.json")
c(s$result$knee, s$result$n_cells)
cells <- Seurat::Read10X("ed/cells")
dim(cells)
```

```python
import json
import pandas as pd
import scanpy as sc
ed = pd.read_csv("ed/emptydrops.tsv.gz", sep="\t")
print((ed["FDR"] < 0.001).sum())
with open("ed/summary.json") as f:
    print(json.load(f)["result"]["n_cells"])
cells = sc.read_10x_mtx("ed/cells")
print(cells.shape)
```

With the loaders:

```r
library(scrustio)
obj <- load_seurat("ed")                           # the called cells' counts in RNA
obj
cl <- load_seurat("ed_cl/cells_clusters")          # the saved object's layout: RNA counts and data, SCT, pca, graphs
head(cl[[]][, c("seurat_clusters", "sizeFactor", "Sample")])
sce <- load_sce("ed_cl/cells_clusters")            # counts and logcounts; sizeFactors()
summary(SingleCellExperiment::sizeFactors(sce))
```

```python
import scrustio
adata = scrustio.load_anndata("ed")                # layers["counts"]: the called cells
print(adata.shape)
cl = scrustio.load_anndata("ed_cl/cells_clusters")
print(cl.layers["logcounts"].shape, cl.obs[["sizeFactor", "Sample"]].head())
```

- `load_seurat("ed")` and `load_anndata("ed")` put `cells/` in the raw-count slot (`RNA` `counts`, `layers["counts"]`).
- `cells_clusters/` loads on its own, from its directory, as a `scrust cluster` export. With `--cluster-export`:
  - `rna_logcounts.mtx.gz` goes into Seurat's `RNA` `data` layer, the SingleCellExperiment's `logcounts` assay and AnnData's `layers["logcounts"]`;
  - `metadata.tsv`'s columns are typed as the workflow's object holds them: `Sample` and `Barcode` stay text, even when a sample id looks like a number.
- The loaders never put the logcounts in a raw-count slot.
