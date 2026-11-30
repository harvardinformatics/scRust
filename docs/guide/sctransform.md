# `scrust sctransform`: SCTransform v2

`scrust sctransform` runs SCTransform v2 as Seurat 5.5.1's `SCTransform()` runs it with its defaults: sctransform 0.4.3's `vst(vst.flavor = "v2")` with glmGamPoi 1.22.0's fits, the Pearson residuals, the variable features and `scale.data`, bit for bit under the same OpenBLAS kernel. It is the first stage of the staged chain ([chaining.md](chaining.md#the-staged-chain)); `scrust cluster --sct` and `scrust pca --sct` read its output.

```bash
scrust sctransform --counts input --seed 12345 --percent-mt --out sct --threads 4
scrust sctransform --counts input --seed 12345 --corrected-counts --vars-to-regress percent.mt,score --mt-genes mt_genes.txt --metadata metadata.tsv --out sct_cc --threads 4
```

## Inputs

| option | what |
|---|---|
| `--counts <dir>` | a 10x directory: the genes × cells counts ([formats.md](formats.md#10x-count-directories)) |
| `--metadata <tsv>` | a per-cell table with a `barcode` column (else the first), whose numeric columns `--vars-to-regress` may name; refused unless one of them is regressed |
| `--mt-genes <file>` | `percent.mt`'s mitochondrial features by id, one per line ([cluster.md](cluster.md#percentmt-and-varstoregress)) |
| `--from-stages <dir>`, `--context <ctx>` | validation: run on the SCT input of one DoubletFinder context (`sweep_pN<pN>` or `final`) of an instrumented R run |

Parameters: `--seed 1448145` (`seed.use`, Seurat's default; the workflow uses 12345), `--variable-features 3000`, `--ncells 5000` (the cells used to fit the per-gene models), `--vars-to-regress <name>[,<name>...]` (none by default), `--percent-mt`, `--corrected-counts`, `--threads N`.

## Outputs

| path | role | format | columns | written |
|---|---|---|---|---|
| `cell_attr.tsv` | `sct_cell_attributes` | tsv | `barcode`, `umi`, `log_umi` | always: vst's cell attributes (Seurat's SCTModel `cell.attributes`) |
| `gene_attr.tsv` | `sct_feature_attributes` | tsv | `id`, `name`, `detection_rate`, `gmean`, `amean`, `variance`, `residual_mean`, `residual_variance` | always: the genes vst keeps (detected in at least 5 cells), in the counts' order |
| `model_pars.tsv` | `sct_model_pars` | tsv | `id`, `name`, `theta`, `(Intercept)`, `log_umi` | always: the fitting genes' parameters, in sampling order |
| `model_pars_fit.tsv` | `sct_model_pars_fit` | tsv | `id`, `name`, `theta`, `(Intercept)`, `log_umi` | always: the regularised parameters of every kept gene (SCTModel `model.pars`) |
| `variable_features.tsv` | `sct_variable_features` | tsv | `id`, `name` | always: the variable features, highest residual variance first (`VariableFeatures()`) |
| `scale_data.npy` | `sct_scale_data` | npy | — | always: `scale.data`, the variable features' residuals clipped to ±sqrt(cells/30) and centred (regressed first with `--vars-to-regress`); float64, variable features × cells, column-major |
| `cell_metadata.tsv` | `rna_cell_metadata` | tsv | `barcode`, `nCount_RNA`, `nFeature_RNA`, [`percent.mt`] | always; `percent.mt` with `--percent-mt`, `--mt-genes` or `--vars-to-regress percent.mt`. `scrust pca`, `neighbors` and `cluster` carry it forward |
| `corrected_counts.mtx.gz` | `sct_counts` | matrix_market | — | with `--corrected-counts`: sctransform's `correct()` counts (integers), Seurat's SCT `counts` layer, **not raw counts**; model genes × cells |
| `log1p_corrected_counts.mtx.gz` | `sct_data` | matrix_market | — | with `--corrected-counts`: their log1p, Seurat's SCT `data` layer |
| `sct_features.tsv.gz` | `sct_features` | tsv, no header | — | with `--corrected-counts`: the model genes, one name per line (both matrices' rows) |
| `sct_cells.tsv.gz` | `sct_cells` | tsv, no header | — | with `--corrected-counts`: the cells, one barcode per line (their columns) |
| `README.txt` | `readme` | text | — | with `--corrected-counts`: what each file holds and how to load it |
| `summary.json` | `summary` | json | — | always |

With `--corrected-counts` the output is the SCT part of `scrust cluster --export`. None of its files has a name a 10x reader looks for, and it holds no raw counts.

`summary.json`: `parameters` (the run's, with `vars_to_regress`, `percent_mt` and `mt_genes` when set); `result` (the sizes, the step-1 cells and genes, `min_variance`, the bandwidth, the clip ranges, the variable features' number, `corrected` with `--corrected-counts`, `regression` with `--vars-to-regress`, `percent_mt` when computed: its definition, the features matched and the ids not found); `run` (timings, peak memory, `notes`, `fingerprint`); `files`.

`percent.mt` and `--vars-to-regress` follow the rules on [cluster.md](cluster.md#percentmt-and-varstoregress); `--vars-to-regress` changes only `scale_data.npy` (and what is computed from it), not the model, the variable features or the corrected counts.

## Reading the outputs

```r
vf <- read.delim("sct/variable_features.tsv")
meta <- read.delim("sct/cell_metadata.tsv", check.names = FALSE)
sd <- scrustio::read_entry(scrustio::read_manifest("sct"), "sct_scale_data")   # variable features x cells
stopifnot(identical(rownames(sd), vf$name))
```

```python
import numpy as np
import pandas as pd
sd = np.load("sct/scale_data.npy")
vf = pd.read_csv("sct/variable_features.tsv", sep="\t")
meta = pd.read_csv("sct/cell_metadata.tsv", sep="\t")
print(sd.shape, len(vf), meta.columns.tolist())
```

With the loaders, an output with `--corrected-counts` loads as the SCT assay alone (it holds no raw counts):

```r
obj <- scrustio::load_seurat("sct_cc")       # an SCT assay with its SCTModel, and the counts' per-cell columns
obj
```

```python
import scrustio
adata = scrustio.load_anndata("sct_cc")      # var: the model genes; X: the log1p corrected counts
print(adata)
```

An output without `--corrected-counts` holds neither raw counts nor the SCT layers, so the loaders refuse it; read it with the standard readers, or go on with `scrust pca --sct`.
