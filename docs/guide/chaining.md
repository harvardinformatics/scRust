# Chaining the tools

scrust's tools chain on plain files: each reads the last one's directory, with no Seurat object between them. This page shows which outputs feed which tools, what `scrust doubletfinder`, `scrust scdblfinder`, `scrust emptydrops` and `scrust decontx` run in one process and `scrust-soupx` in one command, where R and Python steps join through the loaders, and how a scrust route maps onto the workflow's R steps. The overview's diagrams are in [README.md](README.md#the-tools-and-their-files).

## Which outputs feed which tools

| output | feeds | how |
|---|---|---|
| Cell Ranger's `raw_feature_bc_matrix/` (every barcode) | `scrust emptydrops --raw`, `scrust decontx --raw`, `scrust-soupx --raw` | the droplets emptyDrops tests and the ambient pool ([emptydrops.md](emptydrops.md)); decontX's background ([decontx.md](decontx.md)); SoupX's `tod`, whose droplets with fewer than 100 counts make the soup profile ([soupx.md](soupx.md)) |
| `scrust emptydrops`' `cells/` | `scrust cluster --counts`, `scrust doubletfinder --counts`, `scrust scdblfinder --counts`, `scrust decontx --counts`, `scrust-soupx --counts` (SoupX's `toc`), any 10x reader | the called cells' raw counts: the workflow's `<sample>_emptydrops_filtered_matrix/` ([below](#soupx-and-decontx-read-cells)) |
| a 10x directory (Cell Ranger's, or a workflow step's counts written with `DropletUtils::write10xCounts`) | `scrust cluster --counts`, `scrust sctransform --counts`, `scrust doubletfinder --counts`, `scrust scdblfinder --counts`, `scrust decontx --counts`, `scrust-soupx --counts` | the counts, gzipped or not ([formats.md](formats.md#10x-count-directories)) |
| `scrust cluster`'s `seurat_clusters.tsv` (with `seurat_clusters_levels.txt` beside it) | `scrust doubletfinder --clusters`, `scrust decontx --clusters`, `scrust-soupx --clusters` | DoubletFinder's homotypic adjustment (the levels file is read from beside it); decontX's `z`; SoupX's clusters (`setClusters`) |
| the same labels | R's decontX (`z`), SoupX (`setClusters`), or any tool that takes cluster labels | read with `read.delim` and ordered by the levels file ([below](#cluster-labels-into-r-decontx)) |
| `scrust doubletfinder`'s or `scrust scdblfinder`'s `singlets/` | `scrust cluster --counts`, any 10x reader (`Read10X`, `read_10x_mtx`, DropletUtils) | the singlets' raw counts: the next step's input |
| `scrust decontx`' `decontaminated/` | `scrust cluster --counts`, `scrust doubletfinder --counts`, `scrust scdblfinder --counts`, any 10x reader | the decontaminated counts, rounded as the workflow rounds them: the doublet callers' input on the decontX arm ([decontx.md](decontx.md)) |
| `scrust-soupx`' `corrected/` | `scrust cluster --counts`, `scrust doubletfinder --counts`, `scrust scdblfinder --counts`, any 10x reader | the corrected counts, rounded as SoupX rounds them: the doublet callers' input on the SoupX arm ([soupx.md](soupx.md)) |
| `scrust sctransform`'s output | `scrust pca --sct`, `scrust cluster --sct` | [the staged chain](#the-staged-chain) |
| `scrust pca`'s output | `scrust neighbors --pca`, `scrust cluster --pca`, and `scrust cluster --snn --pca` (for the scores) | |
| `scrust neighbors`' output | `scrust cluster --snn` | |
| `scrust cluster --export`, `scrust doubletfinder`'s, `scrust scdblfinder`'s, `scrust emptydrops`', `scrust decontx`' and `scrust-soupx`' outputs, `singlets_clusters/`, `cells_clusters/`, `decontaminated_clusters/`, `corrected_clusters/`, `scrust sctransform --corrected-counts` | the loaders: Seurat, SingleCellExperiment, AnnData | [below](#where-r-and-python-steps-join) |
| any per-cell table (`metadata.tsv`, `cells.tsv`, a table of your own with a `barcode` column) | `scrust cluster --metadata`, `scrust sctransform --metadata`, `scrust doubletfinder --cluster-metadata`/`--recluster-metadata`, `scrust scdblfinder --recluster-metadata`, `scrust emptydrops --cluster-metadata`, `scrust decontx --cluster-metadata`, `scrust-soupx --cluster-metadata`, `add_scrust()` | its columns carried by barcode; numeric columns as `--vars-to-regress` covariates |

```bash
scrust cluster --counts input --preset workflow --out cl --threads 4
scrust doubletfinder --counts input --clusters cl/seurat_clusters.tsv --out df --threads 4
scrust cluster --counts df/singlets --preset workflow --out df_singlets_cl --threads 4
```

Each port writes its own count data out, named after what it holds, as a 10x directory that feeds the next tool the same way: `singlets/` for the doublet tools, `cells/` for emptyDrops, `decontaminated/` for decontX, `corrected/` for SoupX, and later CellBender's ([README.md](README.md#two-design-rules)).

### The staged chain

`scrust sctransform`, `scrust pca`, `scrust neighbors` and `scrust cluster --sct|--pca|--snn` give the same files as `scrust cluster --counts` with the same parameters: each stage's directory carries the counts' per-cell columns forward (`cell_metadata.tsv`). So a sweep over k or the resolution reuses one SCTransform and PCA:

```bash
scrust sctransform --counts input --seed 12345 --percent-mt --out sct --threads 4
scrust pca --sct sct --npcs 50 --seed 12345 --out pca --threads 4
scrust neighbors --pca pca --dims 1:30 --annoy yes --out nn --threads 4
scrust cluster --snn nn --pca pca --preset workflow --out cl_snn --threads 4
```

The SCTransform options of milestone M15b (`--vars-to-regress`, `--mt-genes`, `--percent-mt`) act where SCTransform runs; `percent.mt` then travels in `cell_metadata.tsv` to the later stages, which refuse the options themselves. The export (`--export`) needs a run from the counts.

### Cluster labels into R decontX

The workflow's `decontx.R` passes the base object's clusters as decontX's `z`. `scrust cluster`'s labels can take their place, from the file, in the matrix's column order:

```r
counts <- Seurat::Read10X("input")
labels <- read.delim("cl/seurat_clusters.tsv", colClasses = "character")
stopifnot(identical(labels$barcode, colnames(counts)))
z <- factor(labels$seurat_clusters, levels = readLines("cl/seurat_clusters_levels.txt"))
res <- decontX::decontX(x = counts, z = as.integer(z), seed = 12345, verbose = FALSE)
summary(res$contamination)
```

(The workflow gives decontX the raw matrix as `background` too, and falls back to `z = NULL` when there are fewer than two clusters.) `scrust decontx --clusters cl/seurat_clusters.tsv` runs the same call in Rust, and without `--clusters` it clusters the counts itself, as the workflow clustered the base object ([decontx.md](decontx.md#where-the-clusters-come-from)). With a Seurat object at hand, `scrustio::add_scrust(obj, "cl")` adds the labels to its metadata by barcode, as factors in their levels' order.

## In one process: `scrust doubletfinder`

`scrust doubletfinder` can run three tools in one process, handing each result to the next in memory:

```mermaid
flowchart LR
    counts[("--counts<br/>10x directory")] --> read["read the counts once"]
    read --> hook{"--clusters<br/>given?"}
    hook -->|"yes"| labelsfile["labels from the file"]
    hook -->|"no"| chain1["the clustering chain<br/>(scrust cluster's library)"]
    chain1 --> clusters["clusters/"]
    chain1 -->|"labels, in memory"| dfcore
    labelsfile --> dfcore["DoubletFinder:<br/>paramSweep, find.pK,<br/>doubletFinder"]
    dfcore --> calls["cells.tsv, sweep_stats.tsv,<br/>bcmvn.tsv, summary.json"]
    dfcore --> singlets[("singlets/")]
    dfcore -->|"--recluster: the singlets,<br/>in memory"| chain2["the clustering chain"]
    chain2 --> recl["singlets_clusters/"]
```

- **Clustering on the fly** (no `--clusters`): the counts, read once, go to the clustering chain, `scrust cluster`'s own library function (`cluster::chain::cluster_counts`), and its labels go to DoubletFinder's homotypic adjustment in memory. `clusters/` holds what `scrust cluster --counts <input>` writes with the same options (without `pca/`, `neighbors/` and `sct/`).
- **`--recluster`**: after the calls, the singlets, kept in memory, go through the same chain. `singlets_clusters/` holds what `scrust cluster --counts <out>/singlets` writes, byte for byte, apart from the timings and the command line in its `summary.json`.

Each tool is one library function, from typed inputs in memory to typed outputs in memory, and the command only reads, calls and writes, so the in-process route gives the same files as the commands run one after the other (docs/PLAN.md A3, "In-memory hand-offs"). Milestones M15 and M15b checked this byte for byte on 150 production objects and on tier T and P; this guide's runs check it again:

```bash
scrust doubletfinder --counts input --out df_fly --cluster-params hook.toml --cluster-metadata metadata.tsv --cluster-stats silhouette,purity --recluster --recluster-export --recluster-params re.toml --recluster-metadata metadata.tsv --dump-stages light --threads 4
scrust cluster --counts input --preset workflow --params hook.toml --metadata metadata.tsv --stats silhouette,purity --out df_fly_hook --threads 4
scrust cluster --counts df_fly/singlets --preset workflow --params re.toml --metadata metadata.tsv --export --out df_fly_recl --threads 4
```

`df_fly/clusters/` equals `df_fly_hook/` (its `pca/` and `neighbors/` aside), and `df_fly/singlets_clusters/` equals `df_fly_recl/`, byte for byte, apart from the timings, the command line and the output directory (`run.outdir`) in `summary.json`.

## In one process: `scrust scdblfinder`

`scrust scdblfinder --recluster` runs the workflow's whole `scdblfinder.R` step in one process: scDblFinder, then the clustering chain on the singlets, handed over in memory. On the SCT route (`--input-assay sct`), SCTransform's corrected counts are made first, in the same process, and handed to scDblFinder in memory too.

```mermaid
flowchart LR
    counts[("--counts<br/>10x directory")] --> read["read the counts once"]
    read --> route{"--input-assay"}
    route -->|"rna"| sdfcore["scDblFinder: features, artificial<br/>doublets, cxds, PCA, kNN,<br/>xgboost rounds, threshold"]
    route -->|"sct"| sct["SCTransform's corrected counts<br/>(scrust cluster's library)"]
    sct -->|"in memory"| sdfcore
    sdfcore --> calls["cells.tsv, table.tsv,<br/>selected_features.tsv,<br/>messages.tsv, summary.json"]
    sdfcore --> singlets[("singlets/<br/>(RNA counts)")]
    sdfcore -->|"--recluster: the singlets,<br/>in memory"| chain["the clustering chain"]
    chain --> recl["singlets_clusters/"]
```

`singlets_clusters/` holds what `scrust cluster --counts <out>/singlets` writes, byte for byte, apart from the timings and the command line in its `summary.json`. Milestones M24 and M25 checked this on tier T and P and on the workflow's 150 outputs; this guide's runs check it again:

```bash
scrust scdblfinder --counts input --out sdf_recl --recluster --recluster-export --threads 4
scrust cluster --counts sdf_recl/singlets --preset workflow --export --out sdf_recl_cl --threads 4
```

`sdf_recl/singlets_clusters/` equals `sdf_recl_cl/`, byte for byte, apart from the timings, the command line and the output directory (`run.outdir`) in `summary.json`.

## In one process: `scrust emptydrops`

`scrust emptydrops --cluster` runs the workflow's whole `emptydrops.R` step in one process: emptyDrops, then the clustering chain on the called cells, handed over in memory. With `--cluster-export` the chain also computes scuttle's `logNormCounts`, and the export holds the saved object's own parts ([emptydrops.md](emptydrops.md#the-saved-objects-own-parts---cluster-export)).

```mermaid
flowchart LR
    raw[("--raw<br/>raw_feature_bc_matrix/")] --> read["read the counts once"]
    read --> edcore["emptyDrops: totals, ambient profile,<br/>Good–Turing, log-probabilities,<br/>Monte Carlo, knee, BH, FDR cut"]
    edcore --> table["emptydrops.tsv.gz, ambient.tsv,<br/>summary.json"]
    edcore --> cells[("cells/<br/>10x, raw counts")]
    edcore -->|"--cluster: the cells,<br/>in memory"| chain["the clustering chain<br/>(--cluster-export: logNormCounts too)"]
    chain --> cl["cells_clusters/"]
    edcore -->|"--cluster-export"| meta["cells_metadata.tsv"]
    meta -.->|"as --metadata"| chain
```

`cells_clusters/` holds what `scrust cluster --counts <out>/cells --preset workflow --percent-mt` writes, with `--log-norm-counts --metadata <out>/cells_metadata.tsv --export` under `--cluster-export`, byte for byte, apart from the timings and the command line in its `summary.json`. Milestones M31 and M32 checked this on tier T and P and on the workflow's 30 outputs; this guide's runs check it again:

```bash
scrust emptydrops --raw raw --out ed_cl --cluster --cluster-export --sample test --threads 4
scrust cluster --counts ed_cl/cells --preset workflow --percent-mt --log-norm-counts --metadata ed_cl/cells_metadata.tsv --export --out ed_cells_cl --threads 4
```

`ed_cl/cells_clusters/` equals `ed_cells_cl/`, byte for byte, apart from the timings, the command line and the output directory (`run.outdir`) in `summary.json`.

### SoupX and decontX read `cells/`

On the workflow's emptyDrops arms, SoupX (`soupx.R`, rule `soupx_emptydrops`) and decontX (`decontx.R`) take the called cells' matrix as their filtered counts, the raw matrix as the ambient source, and the emptyDrops object's clusters. `scrust decontx` and `scrust-soupx` take `cells/` as it is, and cluster it on the fly as `emptydrops.R` clustered it:

```bash
scrust decontx --counts ed/cells --raw raw --out dx_ed --threads 4
scrust-soupx --counts ed/cells --raw raw --out sx_ed --threads 4
```

For R's SoupX and decontX, `cells/` is that matrix, `raw/` the input, and `cells_clusters/seurat_clusters.tsv` the clusters, in `cells/`' column order:

```r
raw <- Seurat::Read10X("raw")
cells <- Seurat::Read10X("ed_cl/cells")
labels <- read.delim("ed_cl/cells_clusters/seurat_clusters.tsv", colClasses = "character")
stopifnot(identical(labels$barcode, colnames(cells)))
sc <- SoupX::SoupChannel(tod = raw, toc = cells, calcSoupProfile = TRUE)
sc <- SoupX::setClusters(sc, setNames(labels$seurat_clusters, labels$barcode))
sc <- SoupX::setContaminationFraction(sc, 0.05)
corrected <- SoupX::adjustCounts(sc, roundToInt = TRUE)
z <- factor(labels$seurat_clusters, levels = readLines("ed_cl/cells_clusters/seurat_clusters_levels.txt"))
res <- decontX::decontX(x = cells, z = as.integer(z), background = raw[rownames(cells), ], seed = 12345, verbose = FALSE)
summary(res$contamination)
```

(The workflow estimates SoupX's contamination fraction with `autoEstCont`; a fixed fraction keeps this example short.)

## In one process: `scrust decontx`

`scrust decontx --cluster` runs the workflow's whole `decontx.R` step in one process: by default the clustering of the counts that gives decontX its `z` (the base object's clustering), then decontX and the rounding, then the clustering chain on the decontaminated cells, each handed to the next in memory.

```mermaid
flowchart LR
    counts[("--counts<br/>10x directory")] --> read["read the counts once"]
    raw[("--raw<br/>raw_feature_bc_matrix/")] --> bg["the background's row sums"]
    read --> src{"the clusters"}
    src -->|"--clusters"| labelsfile["labels from the file"]
    src -->|"default"| chain1["the clustering chain<br/>(scrust cluster's library)"]
    src -->|"--own-clusters, or one cluster"| own["decontX's UMAP<br/>and DBSCAN"]
    chain1 --> clusters["clusters/"]
    chain1 -->|"labels, in memory"| dxcore
    labelsfile --> dxcore
    own --> dxcore
    bg --> dxcore["decontX: rbeta start, EM with<br/>fit_dirichlet, native counts, rounding"]
    dxcore --> files["contamination.tsv, phi, eta,<br/>loglik.txt, summary.json"]
    dxcore --> decon[("decontaminated/<br/>decontaminated_unrounded/")]
    dxcore -->|"--cluster: the cells,<br/>in memory"| chain2["the clustering chain"]
    chain2 --> dcl["decontaminated_clusters/"]
```

`decontaminated_clusters/` holds what `scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt` writes, with `--export` under `--cluster-export`, byte for byte, apart from the timings and the command line in its `summary.json`. Milestones M36 and M39 checked this on tier T and P and on the workflow's 60 outputs; this guide's runs check it again:

```bash
scrust decontx --counts filtered --raw raw --out dx_cl --cluster --cluster-export --threads 4
scrust cluster --counts dx_cl/decontaminated --preset workflow --percent-mt --export --out dx_decon_cl --threads 4
```

`dx_cl/decontaminated_clusters/` equals `dx_decon_cl/`, byte for byte, apart from the timings, the command line and the output directory (`run.outdir`) in `summary.json`.

## In one command: `scrust-soupx`

`scrust-soupx --cluster` runs the workflow's whole `soupx.R` step in one command: by default the clustering of the counts that gives SoupX its clusters (the base object's clustering), then SoupX's estimate, correction and rounding, then the clustering chain on the corrected cells. SoupX is GPL-2-only, so `scrust-soupx` is a program of its own, and it runs `scrust cluster` as a separate program for both clusterings: they hand over files, not memory ([soupx.md](soupx.md#a-program-of-its-own)).

```mermaid
flowchart LR
    counts[("--counts<br/>10x directory")] --> src{"the clusters"}
    raw[("--raw<br/>raw_feature_bc_matrix/")] --> soup["the soup profile<br/>(streamed)"]
    src -->|"--clusters"| labelsfile["labels from the file"]
    src -->|"default"| chain1["scrust cluster<br/>(a separate program)"]
    chain1 --> clusters["clusters/"]
    clusters -->|"seurat_clusters.tsv"| sxcore
    labelsfile --> sxcore
    counts --> sxcore
    soup --> sxcore["SoupX: quickMarkers, autoEstCont,<br/>adjustCounts, rounding"]
    sxcore --> files["soup_profile.tsv, markers.tsv,<br/>estimates.tsv, posterior.tsv,<br/>metadata.tsv, summary.json"]
    sxcore --> corr[("corrected/<br/>corrected_unrounded/")]
    corr -->|"--cluster"| chain2["scrust cluster<br/>(a separate program)"]
    chain2 --> ccl["corrected_clusters/"]
```

`corrected_clusters/` holds what `scrust cluster --counts <out>/corrected --preset workflow --percent-mt` writes, with `--export` under `--cluster-export`, byte for byte, apart from the timings and the command line in its `summary.json`. Milestones M45 and M46 checked this on tier T and P and on the workflow's 60 outputs; this guide's runs check it again:

```bash
scrust-soupx --counts filtered --raw raw --out sx_cl --cluster --cluster-export --threads 4
scrust cluster --counts sx_cl/corrected --preset workflow --percent-mt --export --out sx_corr_cl --threads 4
```

`sx_cl/corrected_clusters/` equals `sx_corr_cl/`, byte for byte, apart from the timings, the command line and the output directory (`run.outdir`) in `summary.json`.

## Where R and Python steps join

Through the loaders, any scrust output becomes the object an R or Python step expects, each matrix in a slot meant for its scale:

| step in | loader | what you get |
|---|---|---|
| R, Seurat | `scrustio::load_seurat(dir)` | a Seurat object as the workflow's chain makes it: `RNA` counts, the `SCT` assay with its `SCTModel`, `meta.data`, `pca`, the graphs, identities ([cluster.md](cluster.md#reading-the-outputs-with-the-loaders)) |
| R, Bioconductor | `scrustio::load_sce(dir)` | a SingleCellExperiment: `counts`, `altExp(sce, "SCT")`, `reducedDim(sce, "PCA")`, `colPairs` |
| R, an object you have | `scrustio::add_scrust(object, dir)` | the output's per-cell columns (DoubletFinder's or scDblFinder's calls, cluster labels, scores) added by barcode |
| Python | `scrustio.load_anndata(dir)` | an AnnData: `layers["counts"]`, `X` (log1p corrected counts), `obsm["X_pca"]`, `obsp["sct_snn"]` |
| a file for elsewhere | `Rscript -e 'scrustio::save_rds(dir, "object.rds")'`, `python -m scrustio h5ad dir object.h5ad` | `.rds` or `.h5ad` in one line |

For example, DoubletFinder's singlets, re-clustered, into Seurat's FindMarkers, and the same output into scanpy:

```r
library(scrustio)
obj <- load_seurat("df_fly/singlets_clusters")
obj <- add_scrust(obj, "df_fly")
markers <- Seurat::FindMarkers(obj, ident.1 = levels(Seurat::Idents(obj))[1], verbose = FALSE)
head(markers)
```

```python
import scanpy as sc
import scrustio
adata = scrustio.load_anndata("df_fly/singlets_clusters")
sc.tl.rank_genes_groups(adata, "seurat_clusters")
print(adata.uns["rank_genes_groups"]["names"][:3])
```

Data on another scale than raw counts never goes into a raw-count slot: the loaders refuse a file whose role or scale does not fit the slot, and the corrected counts, though integers, go only into SCT slots (`SCT` `counts`, `altExp(sce, "SCT")`, `layers["sct_corrected_counts"]`).

## A scrust route for the workflow's R steps

The workflow's R scripts run the same clustering chain after each tool. Each scrust command reproduces one piece, from plain files:

| workflow step (`workflow/scripts/`) | what it runs | scrust |
|---|---|---|
| the conversion scripts (`tenx2seuratrds.R`, `cellbender2seurat.R`) and the ambient correctors' scripts after their tool (`soupx.R`, which `scrust-soupx --cluster` runs whole; `decontx.R`, which `scrust decontx --cluster` runs whole) | `Read10X`, `CreateSeuratObject`, `percent.mt`, `SCTransform(seed.use = 12345)`, the PCA guard, `RunPCA`, `RunUMAP`, `FindNeighbors(dims = 1:30)`, `FindClusters`, `add_silhouette_to_metadata`, `write_cluster_metadata`, `saveRDS` | `scrust cluster --counts <dir> --preset workflow --percent-mt --export` (RunUMAP left out: it changes nothing downstream); `cluster_ids.txt` and `nclusters.txt` are `write_cluster_metadata`'s files; `scrustio::save_rds()` for the `.rds` |
| `soupx.R`, `decontx.R`: the base object's clusters as SoupX's clusters or decontX's `z` | `Idents(seurat_base)` | `seurat_clusters.tsv` of `scrust cluster --counts <base counts>` ([above](#cluster-labels-into-r-decontx)) |
| `doubletfinder.R` | `paramSweep`, `summarizeSweep`, `find.pK`, `doubletFinder` on the input object (clustered by the step before), `subset` to the singlets, then the chain again on them, `saveRDS` | `scrust doubletfinder --counts <dir> --recluster --recluster-export` (clustering its input on the fly, as the workflow clustered it, or `--clusters` with the previous step's labels); `singlets/` for the next tool; `scrustio::save_rds("<out>/singlets_clusters", ...)` for the object the workflow saves |
| `scdblfinder.R` | `as.SingleCellExperiment(seurat, assay = "RNA")`, `scDblFinder(sce, BPPARAM = SerialParam())`, `subset` to the singlets, then the chain again on them, `saveRDS` | `scrust scdblfinder --counts <dir> --recluster --recluster-export`; `singlets/` for the next tool; `scrustio::save_rds("<out>/singlets_clusters", ...)` for the object the workflow saves, and `add_scrust()` for its `scDblFinder.class` ([scdblfinder.md](scdblfinder.md#reading-the-outputs)) |
| `emptydrops.R` | `read10xCounts`, `set.seed(12345)`, `emptyDrops`, the cells at `FDR < 0.001`, `logNormCounts`, `as.Seurat`, `percent.mt`, then the chain, `saveRDS`, and the cells' matrix | `scrust emptydrops --raw <raw dir> --cluster --cluster-export --sample <sample>`; `cells/` is the `_emptydrops_filtered_matrix/` for SoupX and decontX; `scrustio::save_rds("<out>/cells_clusters", ...)` for the object the workflow saves ([emptydrops.md](emptydrops.md)) |
| `decontx.R` | `Read10X` of the filtered and raw matrices, the base object's `Idents` as `z`, `set.seed(12345)`, `decontX(x, z, background = raw, seed = 12345)`, `drop0(round())`, the cells left with no counts dropped, then the chain, `saveRDS` | `scrust decontx --counts <filtered dir> --raw <raw dir> --cluster --cluster-export` (clustering its input on the fly, as the base object was clustered, or `--clusters` with the base labels); `decontaminated/` for the doublet callers; `scrustio::save_rds("<out>/decontaminated_clusters", ...)` for the object the workflow saves ([decontx.md](decontx.md)) |
| `soupx.R` | `Read10X` of the filtered and raw matrices, the base object's `Idents` as SoupX's clusters, `SoupChannel`, `set.seed(12345)`, `autoEstCont` (with the fallback to `forceAccept = TRUE`), `adjustCounts(roundToInt = TRUE)`, then the chain, `saveRDS` | `scrust-soupx --counts <filtered dir> --raw <raw dir> --cluster --cluster-export` (clustering its input on the fly, as the base object was clustered, or `--clusters` with the base labels); `corrected/` for the doublet callers; `scrustio::save_rds("<out>/corrected_clusters", ...)` for the object the workflow saves ([soupx.md](soupx.md)) |
| CellBender itself | the tool | not yet ported: it stays a Python step, reading the 10x directories scrust writes, or the objects the loaders build |

`percent.mt` is always the RNA counts' share in scrust, by the workflow's pattern or an id list. As they ran, `doubletfinder.R` and `scdblfinder.R` computed it on the SCT assay of the singlets' object; the user decided on 2026-11-19 that the workflow computes it on the RNA assay everywhere, so only the objects saved before that hold the SCT assay's share ([cluster.md](cluster.md#percentmt-and-varstoregress); docs/PLAN.md C3j).
