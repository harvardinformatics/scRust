# `scrust-soupx`: SoupX (SoupX 1.6.2)

`scrust-soupx` removes the ambient RNA ("soup") from the cells' counts as the workflow's `soupx.R` does: SoupX 1.6.2's `SoupChannel(tod = raw, toc = filtered)`, `setClusters` with the base object's clusters, `set.seed(12345)`, `autoEstCont` (with the script's fallback to `forceAccept = TRUE` after any error), then `adjustCounts(roundToInt = TRUE)`. Every stage runs in Rust:
- the soup profile (`estimateSoup`) from the raw matrix's droplets with 0 < total < 100, read as a stream;
- `quickMarkers` and the marker filter, `estimateNonExpressingCells`, the estimates and the posterior of `autoEstCont`, and `setContaminationFraction`;
- `adjustCounts` (subtraction through the clusters with `alloc` and `expandClusters`), and the random rounding (`floor` plus `rbinom` from R's stream after `set.seed(12345)`).

No BLAS is involved, so every result is R's bit for bit on any machine. Gene names are ordered as R orders them under the job's locale (en_US.UTF-8, through ICU 78.3). The command keeps every output of SoupX and writes the corrected counts as new 10x directories: `corrected/`, the rounded integer counts that the workflow's saved object holds and the doublet callers read on this arm, and `corrected_unrounded/`, `adjustCounts` without rounding.

```bash
scrust-soupx --counts filtered --raw raw --out sx --threads 4
```

## A program of its own

SoupX is licensed GPL-2-only, and scrust as a whole is GPL-3 (with AGPL-3 parts), so the port is a separate program, `scrust-soupx`, under GPL-2.0-only (docs/PLAN.md G-1). Build it beside `scrust`:

```bash
cargo build --release -p scrust-soupx
```

The clustering it needs (on the fly, and `--cluster`) is GPL-3 code, so `scrust-soupx` runs `scrust cluster` as a separate program: the `scrust` beside it, else the one on `PATH`, or the one `--scrust <path>` names. The two programs share only files. `summary.json` records the `scrust` used (`run.scrust`: its path, version and SHA-256) and each command it ran (`run.scrust_commands`).

## Inputs

| option | what |
|---|---|
| `--counts <dir>` | the cells' counts (SoupX's `toc`): a 10x directory, Cell Ranger's `filtered_feature_bc_matrix/` or `scrust emptydrops`' `cells/` ([formats.md](formats.md#10x-count-directories)) |
| `--raw <dir>` | Cell Ranger's `raw_feature_bc_matrix/` (SoupX's `tod`): every droplet. Its feature lines must be the counts'. It is read as a stream, never held whole, for the soup profile |
| `--clusters <tsv>` | the cells' cluster labels: a header line, then barcode and label (the first two columns), such as `scrust cluster`'s `seurat_clusters.tsv` or the base object's labels. Every cell needs one. Without it, the cells are clustered on the fly ([below](#where-the-clusters-come-from)) |
| `--out <dir>` | the output directory; it must not hold a previous run |

The contamination fraction, as `autoEstCont` estimates it (its defaults, as the workflow calls it):

| option | what |
|---|---|
| `--tfidf-min X` | `tfidfMin`: the markers' least tf-idf (1) |
| `--soup-quantile X` | `soupQuantile`: the markers' least soup quantile (0.9) |
| `--max-markers N` | `maxMarkers` (100) |
| `--contamination-range A,B` | `contaminationRange` (0.01,0.8) |
| `--rho-max-fdr X` | `rhoMaxFDR` (0.2) |
| `--prior-rho X`, `--prior-rho-sd X` | `priorRho`, `priorRhoStdDev`: the gamma prior (0.05, 0.1) |
| `--rho X` | set the fraction by hand (`setContaminationFraction`) instead of estimating it |
| `--force-accept` | with `--rho`: accept a fraction above 0.5 (`forceAccept = TRUE`) |

As `soupx.R` does, any error of `autoEstCont` (a fraction above 0.8, among others) makes the command run it again with `forceAccept = TRUE`, with a message; `summary.json` records the first error (`result.first_error`) and the fallback (`result.force_accept_used`).

The correction:

| option | what |
|---|---|
| `--adjust clusters\|cells` | `adjustCounts`' `clusters`: through the clusters (the workflow's), or cell by cell (`clusters = FALSE`) |
| `--seed N` | `set.seed(N)` before `autoEstCont`; the rounding draws from it (12345, the workflow's) |
| `--soup-range A,B` | `soupRange`: the soup droplets' totals, an open interval (0,100) |
| `--collate <locale>` | the R session's `LC_COLLATE` to reproduce (en_US.UTF-8, as the workflow's jobs ran; `C` for byte order). It orders gene names where SoupX sorts them |
| `--threads N` | for writing (default: `SLURM_CPUS_PER_TASK`, else 1), and passed to `scrust cluster`; no file depends on it |

`adjustCounts`' other methods (`soupOnly`, `multinomial`), the manual estimate (`calculateContaminationFraction` with gene sets), `load10X` and the plots are not ported. `setDR`, which `soupx.R` calls for the plots only, changes nothing here.

With a fraction given by hand, the cells' labels from an earlier run, and the correction cell by cell:

```bash
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --rho 0.1 --out sx_rho --threads 4
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --adjust cells --out sx_cells --threads 4
```

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `soup_profile.tsv` | `soupx_soup_profile` | tsv | `id`, `symbol`, `est`, `counts` | always: the soup profile (`estimateSoup`), one row per feature in the input's order: its share of the soup and its counts in the soup droplets; doubles as `%.17g` |
| `markers.tsv` | `soupx_markers` | tsv | `gene`, `cluster`, `geneFrequency`, `geneFrequencyOutsideCluster`, `geneFrequencySecondBest`, `geneFrequencyGlobal`, `secondBestClusterName`, `tfidf`, `idf`, `qval` | when the fraction is estimated (not with `--rho`): `autoEstCont`'s markers (`fit$markersUsed`), by decreasing tf-idf |
| `estimates.tsv` | `soupx_estimates` | tsv | `gene`, `passNonExp`, `rhoEst`, `rhoIdx`, `obsCnt`, `expCnt`, `isExpressedFDR`, `geneIdx`, `tfidf`, `soupIdx`, `soupExp`, `useEst`, `rhoHigh`, `rhoLow` | when the fraction is estimated: `autoEstCont`'s estimates (`fit$dd`), one row per marker and cluster |
| `posterior.tsv` | `soupx_posterior` | tsv | `rho`, `posterior`, `prior` | when the fraction is estimated: the fraction's grid (`seq(0, 1, 0.001)`), the posterior and the prior: the data of `autoEstCont`'s plot |
| `metadata.tsv` | `soupx_metadata` | tsv | `barcode`, `nUMIs`, `clusters`, `rho` | always: one row per cell in the counts' order: SoupX's `metaData` (the cell's total, its label, the fraction set) |
| `corrected/matrix.mtx.gz` | `raw_counts` | matrix_market | — | always: `adjustCounts(roundToInt = TRUE)`: integers on the raw count scale, every cell |
| `corrected/barcodes.tsv.gz` | `raw_counts_cells` | tsv, no header | — | always |
| `corrected/features.tsv.gz` | `raw_counts_features` | tsv, no header | — | always: the input's feature lines |
| `corrected_unrounded/matrix.mtx.gz` | `corrected_unrounded` | matrix_market | — | always: `adjustCounts` without rounding: every cell, the input's stored entries less their soup (MTX field `real`, values `%.17g`) |
| `corrected_unrounded/barcodes.tsv.gz` | `corrected_unrounded_cells` | tsv, no header | — | always |
| `corrected_unrounded/features.tsv.gz` | `corrected_unrounded_features` | tsv, no header | — | always |
| `summary.json` | `summary` | json | — | always ([below](#summaryjson)) |
| `clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | when the cells are clustered on the fly ([below](#where-the-clusters-come-from)) |
| `corrected_clusters/` | `nested_output` (its `summary.json`) | a `scrust cluster` output | — | with `--cluster` ([below](#clustering-the-corrected-cells---cluster-corrected_clusters)) |

`corrected/` is the count data out that every scrust tool that corrects counts writes ([README.md](README.md#two-design-rules)). It is a plain 10x directory, so `Read10X`, `read_10x_mtx`, the doublet callers or `scrust cluster --counts` take it as the next step's input. Its counts are the workflow's saved object's RNA counts: the 60 outputs of the workflow's rerun were checked entry by entry (docs/validation/soupx.md, M46). Through the clusters, `adjustCounts` keeps the input's stored entries, so an entry the correction took to 0 stays stored as an explicit 0, as the saved objects hold it; cell by cell, only positive entries are stored.

`corrected_unrounded/` holds corrected counts on the raw count scale that are not integers. Its files are named as a 10x reader looks for them, but their roles are not `raw_counts`: the loaders never put them in a raw-count slot ([formats.md](formats.md#summaryjson-and-its-manifest)).

### `summary.json`

| member | what |
|---|---|
| `result` | the cells and features (`n_cells`, `n_features`, `n_clusters`), the soup (`soup`: the raw droplets, the soup droplets and their total), the fraction (`rho`; estimated, `rho_est` and `rho_fwhm`), the markers after each filter (`markers_tfidf`, `markers_soup`, `markers_used`), the estimates and those used, `soup_min`, the fallback (`force_accept_used`, `first_error`), SoupX's messages and warnings as R prints them (`messages`, `warnings`), the facts of the unrounded and the rounded counts (`unrounded`, `corrected`: entries, field, explicit zeros), the digest of R's `.Random.seed` after the rounding (`rng_after_rounding_sha256`); `clusters` (where they came from) and `corrected_clusters` with `--cluster` |
| `run` | the program, the threads, timings and peak memory per phase (the clustering's included), `fingerprint`, `scrust` and `scrust_commands` |
| `files` | the manifest: the command, the inputs and their digests, the parameters and seeds; it lists `clusters/` and `corrected_clusters/` by their own `summary.json` ([formats.md](formats.md#nested-outputs)) |

## Where the clusters come from

SoupX needs the cells' clusters, both to estimate the fraction and to subtract the soup. The workflow's `soupx.R` passes the base object's clusters: the clustering of the same counts that `tenx2seuratrds.R` or `emptydrops.R` saved. The command takes them in one of two ways, and `summary.json`'s `result.clusters.source` records which:

- **On the fly** (the default, without `--clusters`): before anything is read, the cells are clustered as the workflow clustered the base object, by `scrust cluster --counts <counts> --preset workflow --percent-mt --stats none`, and SoupX takes the labels from its `seurat_clusters.tsv`. `clusters/` holds that output, without the silhouette and purity unless a `--cluster-params` file sets `stats`. These are the base objects' labels on all 60 outputs of the workflow's rerun.
- **Given** (`--clusters <tsv>`): any labels, such as the base object's or an earlier `scrust cluster` run's. Given the labels clustering on the fly made, the command writes the same SoupX files:

```bash
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --out sx_given --threads 4
```

## Clustering the corrected cells (`--cluster`; `corrected_clusters/`)

The workflow's `soupx.R` clusters the corrected cells before saving them. With `--cluster`, after `corrected/` is written and SoupX's data are freed, `scrust cluster` runs on it: `percent.mt`, `SCTransform`, the PCA guard, `RunPCA`, `FindNeighbors`, `FindClusters`, and the silhouette and purity. RunUMAP changes nothing downstream and is left out.

| option | what |
|---|---|
| `--cluster` | cluster the corrected cells, into `corrected_clusters/` |
| `--cluster-export` | with `--cluster`: also the export, as `scrust cluster --export` writes it ([cluster.md](cluster.md#the-export---export)) |
| `--cluster-preset workflow\|seurat` | the preset (by default the `--cluster-params` file's, else `workflow`: the workflow's calls), for both clusterings |
| `--cluster-params <file.toml>` | a parameter file, as `scrust cluster --params` reads it ([cluster.md](cluster.md#parameters)), for both |
| `--cluster-metadata <tsv>` | `--metadata` for the cells, by barcode: columns for `vars.to.regress`, for both |
| `--mt-genes <file>` | `percent.mt`'s features by id, as `scrust cluster --mt-genes` reads them; by default, the workflow's pattern `"(?i)^mt-"` on Seurat's row names ([cluster.md](cluster.md#percentmt-and-varstoregress)), for both |
| `--scrust <path>` | the `scrust` program to run ([above](#a-program-of-its-own)) |

"For both": these options apply to clustering on the fly too; without either, the command refuses them.

```bash
scrust-soupx --counts filtered --raw raw --out sx_cl --cluster --cluster-export --threads 4
```

`corrected_clusters/` holds what `scrust cluster --counts <out>/corrected --preset workflow --percent-mt` writes with the same options, byte for byte, apart from the timings and the command line in its `summary.json` ([chaining.md](chaining.md#in-one-command-scrust-soupx)). The workflow's `nclusters.txt` and `cluster_ids.txt` are its `nclusters.txt` and `cluster_ids.txt`. Its labels, levels, silhouette widths and purities are the saved objects' on all 60 outputs of the workflow's rerun, in the production profile.

Since the two programs run one after the other, the peak memory of a run is the largest of the three programs' peaks, not their sum.

## Options that change which files are written

- `--clusters`: no `clusters/` (the cells are not clustered on the fly).
- `--rho`: no `markers.tsv`, `estimates.tsv` or `posterior.tsv` (nothing is estimated).
- `--cluster`: `corrected_clusters/`; `--cluster-export`: the export in it (`counts/`, `sct/`, `README.txt`).
- `--cluster-metadata`, `--mt-genes`, or a `--cluster-params` file's `percent_mt`, `mt_genes`, `vars_to_regress` or `stats`: columns of the nested outputs' `metadata.tsv`.
- Nothing else changes the files written: `--adjust`, `--seed`, `--soup-range`, `--collate`, `--force-accept` and the estimate's options change their contents.

## Checking a run against R (`scrust-soupx validate`)

```bash
scrust-soupx validate --out sx --reference <R run dir> --saved <10x dir>
```

`--reference` compares a run with an R run of the workflow's calls that wrote SoupX's outputs as plain files (docs/PLAN.md G4's `reference_soupx.R`): the tables byte for byte, `corrected_unrounded/` and `corrected/` entry by entry. `--saved` compares `corrected/` with the workflow's saved object's RNA counts, exported as a 10x directory: the barcodes, every entry, and Seurat's row names. It prints a JSON report and exits 1 on any difference.

## Reading the outputs

With standard readers:

```r
md <- read.delim("sx/metadata.tsv")
unique(md$rho)
est <- read.delim("sx/estimates.tsv")
table(est$useEst)
s <- jsonlite::fromJSON("sx/summary.json")
c(s$result$rho, s$result$markers_used, s$result$clusters$source)
corrected <- Seurat::Read10X("sx/corrected")
dim(corrected)
unrounded <- Matrix::readMM("sx/corrected_unrounded/matrix.mtx.gz")
sum(unrounded)
```

```python
import json
import pandas as pd
import scanpy as sc
soup = pd.read_csv("sx/soup_profile.tsv", sep="\t")
print(soup.sort_values("est", ascending=False).head())
with open("sx/summary.json") as f:
    print(json.load(f)["result"]["rho"])
corrected = sc.read_10x_mtx("sx/corrected")
print(corrected.shape)
```

With the loaders:

```r
library(scrustio)
obj <- load_seurat("sx")                           # the corrected counts in RNA
md <- read.delim("sx/metadata.tsv")
obj$soupx_nUMIs <- md$nUMIs[match(colnames(obj), md$barcode)]
summary(obj$soupx_nUMIs - obj$nCount_RNA)
cl <- load_seurat("sx_cl/corrected_clusters")      # the saved object's layout: RNA counts, SCT, pca, graphs
table(cl$seurat_clusters)
```

```python
import pandas as pd
import scrustio
adata = scrustio.load_anndata("sx")                # layers["counts"]: the corrected counts
md = pd.read_csv("sx/metadata.tsv", sep="\t", index_col="barcode")
adata.obs["soupx_nUMIs"] = md.loc[adata.obs_names, "nUMIs"]
print(adata.obs["soupx_nUMIs"].describe())
cl = scrustio.load_anndata("sx_cl/corrected_clusters")
print(cl.obs["seurat_clusters"].value_counts().head())
```

- `load_seurat("sx")` and `load_anndata("sx")` put `corrected/` in the raw-count slot (`RNA` `counts`, `layers["counts"]`). They never put `corrected_unrounded/` there: its counts are not integers.
- `corrected_clusters/` and `clusters/` load on their own, from their directories, as `scrust cluster` outputs.
