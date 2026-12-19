# The scrust user guide: what each tool writes, and how the tools chain

This guide is for people who run `scrust` and read its outputs. For each command it lists the inputs, every output directory and file with its format and columns, how to read each file with standard readers (Seurat's `Read10X`, scanpy's `read_10x_mtx`, `read.table`/pandas, `jsonlite`/`json`), and how to read it with scRust's loaders (Seurat, SingleCellExperiment, AnnData). It also shows which outputs feed which tools.

| Page | What it covers |
|---|---|
| [formats.md](formats.md) | The formats every command shares: 10x directories, TSV tables, Matrix Market, `.npy`, levels files, `summary.json` and its manifest, nested outputs; feature names (Seurat's, AnnData's, scrust's) |
| [doubletfinder.md](doubletfinder.md) | `scrust doubletfinder`: DoubletFinder 2.0.6; clustering on the fly (`clusters/`) and the singlets' re-clustering (`singlets_clusters/`) |
| [scdblfinder.md](scdblfinder.md) | `scrust scdblfinder`: scDblFinder 1.24.10, on the RNA counts or (`--input-assay sct`) SCTransform's corrected counts; the singlets' re-clustering (`singlets_clusters/`) |
| [emptydrops.md](emptydrops.md) | `scrust emptydrops`: emptyDrops (DropletUtils 1.30.0) from the raw matrix; the called cells (`cells/`) and their clustering (`cells_clusters/`), with the saved object's logcounts and columns |
| [decontx.md](decontx.md) | `scrust decontx`: decontX 1.8.0 with the raw matrix as background; the decontaminated counts (`decontaminated/`, and unrounded), the clusters it takes (on the fly, given, or its own), its UMAP, and the decontaminated cells' clustering (`decontaminated_clusters/`) |
| [soupx.md](soupx.md) | `scrust-soupx`: SoupX 1.6.2 (a GPL-2-only program of its own) with the raw matrix as the soup's source; the corrected counts (`corrected/`, and unrounded), the clusters it takes (on the fly or given), and the corrected cells' clustering (`corrected_clusters/`) |
| [cluster.md](cluster.md) | `scrust cluster`: the workflow's clustering chain from the counts or any stage; the export (`--export`); `vars.to.regress` and `percent.mt`; scuttle's `logNormCounts` (`--log-norm-counts`) |
| [sctransform.md](sctransform.md) | `scrust sctransform`: SCTransform v2, with its corrected counts (`--corrected-counts`) |
| [pca.md](pca.md) | `scrust pca`: RunPCA |
| [neighbors.md](neighbors.md) | `scrust neighbors`: FindNeighbors (Annoy, the kNN and SNN graphs) |
| [knn.md](knn.md) | `scrust knn`: DoubletFinder's exact neighbour stage on its own |
| [validate.md](validate.md) | `scrust validate`: checking an output against its manifest, and against R |
| [chaining.md](chaining.md) | Which outputs feed which tools, what runs in one process, where R and Python steps join, and how a scrust route maps onto the workflow's R steps |

The manifest's schema, for people writing a reader of their own, is in [docs/output_manifest.md](../output_manifest.md). This guide links to it and does not repeat it.

## The tools and their files

```mermaid
flowchart LR
    raw[("raw 10x matrix<br/>every barcode")]
    counts[("10x counts<br/>matrix.mtx.gz<br/>barcodes.tsv.gz<br/>features.tsv.gz")]

    subgraph staged["the chain, one stage at a time"]
        direction LR
        sct["scrust sctransform"] --> pca["scrust pca"] --> nn["scrust neighbors"]
    end

    cl["scrust cluster"]
    df["scrust doubletfinder"]
    sdf["scrust scdblfinder"]
    ed["scrust emptydrops"]
    dx["scrust decontx"]
    sx["scrust-soupx"]

    raw -->|"--raw"| ed
    ed --> edout["emptydrops.tsv.gz,<br/>ambient.tsv"]
    ed --> cells[("cells/<br/>10x, raw counts")]
    ed -.->|"--cluster"| edcl["cells_clusters/"]
    cells -->|"--counts"| cl
    cells -->|"--counts"| df
    cells -->|"--counts"| sdf
    cells -->|"--counts"| sx
    counts -->|"--counts"| sx
    raw -->|"--raw"| sx
    sx --> sxout["soup_profile.tsv, markers.tsv,<br/>estimates.tsv, posterior.tsv"]
    sx --> corr[("corrected/<br/>10x, raw counts")]
    sx -.->|"no --clusters"| sxfly["clusters/"]
    sx -.->|"--cluster"| sxcl["corrected_clusters/"]
    corr -->|"--counts"| df
    corr -->|"--counts"| sdf
    cells -->|"--counts"| dx
    counts -->|"--counts"| dx
    raw -->|"--raw"| dx
    dx --> dxout["contamination.tsv,<br/>phi, eta, loglik.txt"]
    dx --> decon[("decontaminated/<br/>10x, raw counts")]
    dx -.->|"no --clusters"| dxfly["clusters/"]
    dx -.->|"--cluster"| dxcl["decontaminated_clusters/"]
    decon -->|"--counts"| df
    decon -->|"--counts"| sdf
    counts --> sct
    counts -->|"--counts"| cl
    staged -->|"--sct, --pca or --snn"| cl
    counts -->|"--counts"| df
    cl -->|"seurat_clusters.tsv<br/>as --clusters"| df
    counts -->|"--counts"| sdf

    cl --> clout["labels and scores<br/>seurat_clusters.tsv, metadata.tsv,<br/>pca/, neighbors/"]
    cl -->|"--export"| export["export: counts/ (raw, 10x),<br/>sct/ (normalised, never 10x)"]
    df --> calls["cells.tsv, sweep_stats.tsv,<br/>bcmvn.tsv"]
    df --> singlets[("singlets/<br/>10x, raw counts")]
    df -.->|"no --clusters"| fly["clusters/"]
    df -.->|"--recluster"| recl["singlets_clusters/"]
    sdf --> sdfcalls["cells.tsv, table.tsv,<br/>selected_features.tsv, messages.tsv"]
    sdf --> singlets
    sdf -.->|"--recluster"| recl

    singlets -->|"--counts"| cl
    singlets --> reader["any 10x reader:<br/>Read10X, read_10x_mtx"]
```

Solid arrows are files you pass from one command to the next. Dotted arrows are outputs `scrust doubletfinder`, `scrust scdblfinder`, `scrust emptydrops` and `scrust decontx` make in the same process, and `scrust-soupx` in the same command (it runs `scrust cluster` as a separate program): `clusters/`, `singlets_clusters/`, `cells_clusters/`, `decontaminated_clusters/` and `corrected_clusters/` are each a complete `scrust cluster` output, nested in the tool's own ([chaining.md](chaining.md#in-one-process-scrust-doubletfinder), [chaining.md](chaining.md#in-one-process-scrust-scdblfinder), [chaining.md](chaining.md#in-one-process-scrust-emptydrops), [chaining.md](chaining.md#in-one-process-scrust-decontx), [chaining.md](chaining.md#in-one-command-scrust-soupx)). Every output directory also holds a `summary.json` whose manifest lists its files.

## Where R and Python steps join

```mermaid
flowchart LR
    subgraph outputs["scrust outputs"]
        export["scrust cluster --export"]
        dfout["scrust doubletfinder,<br/>scrust scdblfinder<br/>(singlets/, cells.tsv)"]
        edout["scrust emptydrops<br/>(cells/),<br/>scrust decontx<br/>(decontaminated/),<br/>scrust-soupx<br/>(corrected/)"]
        recl["singlets_clusters/<br/>(--recluster-export),<br/>cells_clusters/,<br/>decontaminated_clusters/,<br/>corrected_clusters/<br/>(--cluster-export)"]
        labels["seurat_clusters.tsv<br/>metadata.tsv"]
    end

    subgraph loaders["scrustio loaders, through the manifest"]
        rl["R: load_seurat, load_sce,<br/>add_scrust"]
        pl["Python: load_anndata"]
    end

    outputs --> rl
    outputs --> pl

    rl --> seurat["Seurat object<br/>(RNA, SCT, pca, graphs)"]
    rl --> sce["SingleCellExperiment"]
    pl --> adata["AnnData"]
    seurat --> rsteps["R steps: FindMarkers,<br/>saveRDS"]
    sce --> rsteps
    adata --> pysteps["Python steps: scanpy,<br/>write_h5ad"]
    labels -->|"read.delim, as z"| rsteps
```

The loaders put each matrix only into a slot meant for its scale: raw counts into the raw-count slots, SCTransform's normalised data only into the SCT slots, scuttle's logcounts only into the RNA `data` layer ([cluster.md](cluster.md#reading-the-outputs-with-the-loaders), [chaining.md](chaining.md#where-r-and-python-steps-join)).

## Two design rules

**1. Every output of the original tool, plus count data out.** A port keeps every output of the tool it reimplements, and in addition writes the counts it filtered or corrected as a new count directory in 10x format, which any 10x reader can take for the next step. The directory is named after what it holds. For the doublet tools it holds the cells kept, the singlets, so `scrust doubletfinder` and `scrust scdblfinder` write `singlets/`; `scrust emptydrops` writes the cells it calls, `cells/`; `scrust decontx` writes the decontaminated counts, `decontaminated/`; `scrust-soupx` the corrected counts, `corrected/`. Later ports will name theirs after their own result: for example CellBender's ambient-corrected counts. The directory is gzipped 10x Matrix Market in Cell Ranger v3's layout, with each kept value exactly as stored and the input's feature lines carried over unchanged ([formats.md](formats.md#10x-count-directories)).

**2. Normalised data is never written as 10x count data.** SCTransform's corrected counts are integers, so a tool given them as a 10x directory would take them for raw counts without complaint. They, their log1p and the residuals therefore go into the export's `sct/` directory, under names no 10x reader looks for, each Matrix Market file saying in its comment lines that it is **not** raw counts. Seurat's `Read10X` and scanpy's `read_10x_mtx` refuse `sct/` and the export's top directory by design; the export's only 10x directory is `counts/`, a byte-for-byte copy of the input. The loaders read the normalised files and put each into a slot meant for its scale ([cluster.md](cluster.md#the-export---export), [docs/output_manifest.md](../output_manifest.md#the-naming-rules)). scuttle's logcounts (`scrust cluster --log-norm-counts`, `scrust emptydrops --cluster-export`) are kept the same way, in `rna_logcounts.mtx.gz`.

## Before you start

```bash
source env.sh                       # portable profile: OPENBLAS_CORETYPE=Haswell
cargo build --release -p scrust
cargo build --release -p scrust-soupx   # SoupX's program of its own (GPL-2.0-only)
export PATH=$PWD/target/release:$PATH
scrust --help
```

- **Profiles.** Results that pass through OpenBLAS (SCTransform, RunPCA and what follows them) depend on its kernel in the last bits. `source env.sh` pins the portable kernel, `Haswell`. To reproduce the workflow's saved outputs, which were made on Sapphire Rapids nodes with the kernel OpenBLAS detects, run there with `OPENBLAS_CORETYPE=auto source env.sh`. The file names and columns are the same in both profiles; every run records its kernel in `summary.json` (`run.fingerprint`).
- **Threads.** `--threads N` (default: `SLURM_CPUS_PER_TASK`, else 1). No result depends on it.
- **Output directories.** `--out` must not hold a previous run; scrust never overwrites one.
- **Every option.** `scrust <command> --help` lists them; each page here gives the ones that change which files are written.

## The examples

Every command line in this guide's `bash` blocks was run as written, on the workflow's tier-T test object `soupx_tenx_test` (300 cells, 2,000 genes) and, for `scrust emptydrops`, `scrust decontx` and `scrust-soupx`, the workflow's test raw and filtered matrices, from a working directory holding:

| path | what |
|---|---|
| `input/` | a 10x directory (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) |
| `raw/` | the workflow's test raw matrix, every barcode (2,000 genes, 20,000 barcodes), for `scrust emptydrops`, as `scrust decontx`' background and as `scrust-soupx`' droplets |
| `filtered/` | the workflow's test filtered matrix (300 cells, `raw/`'s genes), for `scrust decontx` and `scrust-soupx` |
| `mt_genes.txt` | feature ids for `percent.mt` (the test object has no `mt-` genes, so a stand-in list of ribosomal genes) |
| `metadata.tsv` | a per-cell table: `barcode`, a numeric column `score`, a text column `label` |
| `hook.toml`, `re.toml` | parameter files for `scrust doubletfinder`'s two clusterings ([doubletfinder.md](doubletfinder.md#parameter-files)) |

The R and Python examples ran in those outputs, with the loaders installed. `validation/python/check_docs.py` checks every file, column, option, command and example this guide names against those runs ([validate.md](validate.md#checking-this-guide)).
