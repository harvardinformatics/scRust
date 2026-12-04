# M18 (docs/PLAN.md D4): shows that the RNA input built from scRust's export of a tier-T object is
# exactly what the fixed workflow hands scDblFinder, as.SingleCellExperiment(seurat, assay = "RNA").
# Reads an .rds: run it only through validation/slurm/m18_scdblfinder.sbatch (mode inputcheck).
#
#   Rscript validation/R/scdblfinder_input_check.R --rds <workflow input .rds> --export <export dir>
#       --out <file.json>
#
# Compares, bitwise (identical(), num.eq = FALSE where it applies):
#   - counts(sce) of the workflow's conversion against the export's dgCMatrix (lib/io.R
#     mtx_read_10x): class, Dim, Dimnames (cells and features in order), @i, @p and @x (stored
#     entries and explicit zeros included);
#   - the same after scDblFinder's own input step, scDblFinder:::.checkSCE(sce), on both objects;
#   - the stored entry count, the explicit zeros and the integer check.
# The end-to-end check (the two routes' scDblFinder outputs byte-identical) is the sbatch's
# comparison of reference_scdblfinder.R run on each.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "scdblfinder.R"))

args <- df_args(list(rds = NULL, export = NULL, out = NULL))
sdf_setup()
seu <- readRDS(args$rds)
sce_wf <- as.SingleCellExperiment(seu, assay = "RNA")
exp <- sdf_load_input(args$export)$sce

same <- function(a, b) identical(a, b, num.eq = FALSE)
cmp <- function(a, b) {
  list(class_a = class(a)[1], class_b = class(b)[1],
       dim_equal = same(dim(a), dim(b)),
       cells_equal = same(colnames(a), colnames(b)),
       features_equal = same(rownames(a), rownames(b)),
       i_equal = same(a@i, b@i), p_equal = same(a@p, b@p), x_equal = same(a@x, b@x),
       identical = same(a, b),
       nnz = length(a@x), explicit_zeros = sum(a@x == 0), all_integer = all(a@x == round(a@x)))
}
raw_wf <- SingleCellExperiment::counts(sce_wf)
coerced_wf <- as(raw_wf, "CsparseMatrix")
counts_exp <- SingleCellExperiment::counts(exp)
chk_wf <- SingleCellExperiment::counts(suppressWarnings(scDblFinder:::.checkSCE(sce_wf)))
chk_exp <- SingleCellExperiment::counts(suppressWarnings(scDblFinder:::.checkSCE(exp)))
layer <- SeuratObject::LayerData(seu, assay = "RNA", layer = "counts")

res <- list(
  rds = args$rds, rds_sha256 = sha256_file(args$rds), export = args$export,
  default_assay = SeuratObject::DefaultAssay(seu),
  workflow_sce = list(main_exp = SingleCellExperiment::mainExpName(sce_wf),
                      assays = SummarizedExperiment::assayNames(sce_wf),
                      alt_exps = SingleCellExperiment::altExpNames(sce_wf),
                      dim = dim(sce_wf), counts_class = class(raw_wf)[1]),
  counts_vs_export = cmp(coerced_wf, counts_exp),
  counts_vs_rna_layer = cmp(coerced_wf, as(layer, "CsparseMatrix")),
  checkSCE_vs_export = cmp(chk_wf, chk_exp),
  cells_vs_metadata_rows = same(colnames(sce_wf), rownames(seu@meta.data))
)
res$equivalent <- isTRUE(res$counts_vs_export$identical) && isTRUE(res$checkSCE_vs_export$identical)
json_write(res, args$out)
cat("equivalent:", res$equivalent, "\n")
if (!res$equivalent) quit(status = 1)
