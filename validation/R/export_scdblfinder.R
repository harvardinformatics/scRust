# One-time export of a saved scDblFinder output of the workflow, and of its job's logged numbers
# (docs/PLAN.md A4 and D4; milestone M18). Reads .rds files, so run it only through
# validation/slurm/m18_export.sbatch, never on a login node.
#
#   Rscript validation/R/export_scdblfinder.R --object <name> --saved <seurat_scdblfinder_<object>.rds> \
#     --input <the input .rds the job read> --export <data/doubletfinder/<object>> --out <dir> [--log <job log>]
#
# The workflow's scdblfinder.R keeps the singlets with subset() (scDblFinder.class == "singlet"); its
# post-hoc SCTransform and clustering add assays and leave the RNA counts as they are. So the saved
# object's cells are the singlets and its RNA "counts" layer is the count-level result, what
# `scrust scdblfinder` writes to singlets/.
#
# <out>/input_check.json  the input .rds's RNA counts (LayerData(seu, "RNA", "counts"), the matrix
#                         as.SingleCellExperiment(seurat, assay = "RNA") hands scDblFinder) against the
#                         export <export>/input (M2, M7) the reference runs read: identical(), slot for
#                         slot, cells and features in order. Recorded, not fatal.
# <out>/saved/cells.tsv    barcode, scDblFinder.class of every kept cell, in output order
# <out>/saved/doublets.txt the input's barcodes minus the kept ones, in input order: the doublet set
# <out>/saved/singlets/    matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz (lib/io.R mtx_write_10x:
#                          entries as stored, explicit zeros included; the feature lines are the
#                          export's) and export.json
# <out>/saved/saved.json   provenance, counts, and whether the singlets' counts equal the input's
#                          restricted to the kept cells, slot for slot (recorded, not fatal)
# <out>/saved/log.json     with --log: scDblFinder's messages in the job's log, in order, and the
#                          numbers parsed from them (artificial doublets, exclusions per round, the
#                          threshold to 3 decimals, the doublets called), and the workflow's line on
#                          the training calls
# <out>/export_run.json    timings, peak RSS, SLURM job and environment fingerprint
#
# Fatal checks: the kept cells are input cells, in input order, all of class "singlet"; the features
# are the input's, in order; the singlets' directory reads back identical.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(object = NULL, saved = NULL, input = NULL, export = NULL, out = NULL, log = ""))
suppressPackageStartupMessages({
  library("Seurat")
  library("Matrix")
})
t0 <- proc.time()[["elapsed"]]
elapsed <- function() proc.time()[["elapsed"]] - t0
saved_dir <- file.path(args$out, "saved")
sing_dir <- file.path(saved_dir, "singlets")
dir.create(sing_dir, recursive = TRUE, showWarnings = FALSE)

rna_counts <- function(o) {
  m <- LayerData(o, assay = "RNA", layer = "counts")
  if (!inherits(m, "dgCMatrix")) stop("counts layer is a ", class(m)[1], ", not a dgCMatrix")
  invisible(validObject(m))
  if (!identical(colnames(m), rownames(o@meta.data))) stop("counts columns are not in meta.data order")
  m
}

# The input the job read, against the export the reference runs read ---------------------------
cat("reading", args$input, "\n")
seu <- readRDS(args$input)
input_version <- as.character(SeuratObject::Version(seu))
input <- rna_counts(seu)
input_default_assay <- DefaultAssay(seu)
rm(seu)
invisible(gc())
read_input_s <- elapsed()
export <- mtx_read_10x(file.path(args$export, "input"))
same <- identical(input, export, num.eq = FALSE)
input_check <- list(
  object = args$object,
  input = normalizePath(args$input),
  input_sha256 = sha256_file(args$input),
  input_bytes = file.size(args$input),
  input_seurat_object_version = input_version,
  input_default_assay = input_default_assay,
  export = normalizePath(file.path(args$export, "input")),
  export_source_sha256 = tryCatch(jsonlite::fromJSON(file.path(args$export, "input", "export.json"))$source_sha256,
                                  error = function(e) NA),
  identical = same,
  same_cells_in_order = identical(colnames(input), colnames(export)),
  same_features_in_order = identical(rownames(input), rownames(export)),
  same_structure = identical(input@i, export@i) && identical(input@p, export@p),
  same_values = length(input@x) == length(export@x) && identical(input@x, export@x),
  n_features = nrow(input), n_cells = ncol(input), nnz = length(input@x),
  nnz_export = length(export@x)
)
rm(export)
invisible(gc())
json_write(input_check, file.path(args$out, "input_check.json"))
check_s <- elapsed()

# The saved output -------------------------------------------------------------------------------
cat("reading", args$saved, "\n")
o <- readRDS(args$saved)
version <- as.character(SeuratObject::Version(o))
counts <- rna_counts(o)
meta <- o@meta.data
default_assay <- DefaultAssay(o)
rna_layers <- Layers(o[["RNA"]])
rm(o)
invisible(gc())
read_saved_s <- elapsed()
if (!"scDblFinder.class" %in% colnames(meta)) stop("the saved object has no scDblFinder.class")
cls <- as.character(meta$scDblFinder.class)
if (!all(cls == "singlet")) stop("the saved object keeps cells that are not singlets")
kept <- rownames(meta)
in_bc <- colnames(input)
if (!all(kept %in% in_bc)) stop("the saved object has cells that are not in the input")
if (!identical(kept, in_bc[in_bc %in% kept])) stop("the saved object changed the cells' order")
if (!identical(rownames(counts), rownames(input))) stop("features differ from the input's (names or order)")
doublets <- in_bc[!in_bc %in% kept]
tsv_write(data.frame(barcode = kept, scDblFinder.class = cls), file.path(saved_dir, "cells.tsv"))
writeLines(doublets, file.path(saved_dir, "doublets.txt"))

# The singlets' counts, against the input's restricted to the kept cells, slot for slot ------------
j <- match(kept, in_bc)
nper <- diff(input@p)[j]
idx <- sequence(nper, from = input@p[j] + 1L)
expected <- new("dgCMatrix", i = input@i[idx], p = as.integer(c(0L, cumsum(nper))), x = input@x[idx],
                Dim = c(nrow(input), length(j)), Dimnames = list(rownames(input), kept))
rm(input, idx)
invisible(gc())
equals_input_subset <- identical(counts, expected, num.eq = FALSE)
subset_detail <- list(
  nnz = length(counts@x), nnz_input_subset = length(expected@x),
  explicit_zeros = sum(counts@x == 0), explicit_zeros_input_subset = sum(expected@x == 0),
  same_structure = identical(counts@i, expected@i) && identical(counts@p, expected@p),
  same_after_drop0 = if (equals_input_subset) TRUE else identical(drop0(counts), drop0(expected), num.eq = FALSE)
)
rm(expected)
invisible(gc())

feature_ids <- NULL
ff <- file.path(args$export, "input", "features.tsv.gz")
if (isTRUE(input_check$same_features_in_order)) {
  feature_ids <- read.delim(ff, header = FALSE, colClasses = "character", quote = "", comment.char = "")[[1]]
}
field <- mtx_write_10x(counts, sing_dir, feature_ids = if (is.null(feature_ids)) rownames(counts) else feature_ids,
                       software = "scRust validation/R/export_scdblfinder.R")
back <- mtx_read_10x(sing_dir)
if (!identical(back, counts, num.eq = FALSE)) stop("round trip changed the matrix")
rm(back)
x <- counts@x
json_write(list(object = args$object, n_features = nrow(counts), n_cells = ncol(counts), nnz = length(x),
                explicit_zeros = sum(x == 0), non_integer_values = sum(x != round(x)), mtx_field = field,
                round_trip_identical = TRUE, feature_ids_from_export = !is.null(feature_ids)),
           file.path(sing_dir, "export.json"))
write_s <- elapsed()

# The job's log ----------------------------------------------------------------------------------
log_info <- NULL
if (nzchar(args$log)) {
  lines <- readLines(args$log, warn = FALSE)
  pat <- "^(Creating ~[0-9]+ artificial doublets\\.\\.\\.|Dimensional reduction|Evaluating kNN\\.\\.\\.|Training model\\.\\.\\.|iter=[0-9]+, [0-9]+ cells excluded from training\\.|Threshold found:.*|[0-9]+ \\([0-9.]+%\\) doublets called)$"
  msgs <- grep(pat, lines, value = TRUE)
  num <- function(re, v) as.integer(sub(re, "\\1", grep(re, v, value = TRUE)))
  called <- grep("doublets called$", msgs, value = TRUE)
  log_info <- list(
    log = normalizePath(args$log),
    log_sha256 = sha256_file(args$log),
    messages = msgs,
    n_artificial_logged = num("^Creating ~([0-9]+) artificial doublets\\.\\.\\.$", msgs),
    exclusions_per_round = num("^iter=[0-9]+, ([0-9]+) cells excluded from training\\.$", msgs),
    threshold_3 = sub("^Threshold found:", "", grep("^Threshold found:", msgs, value = TRUE)),
    n_doublets_logged = num("^([0-9]+) \\(.*$", called),
    percent_logged = sub("^[0-9]+ \\(([0-9.]+)%\\).*$", "\\1", called),
    training_line = grep("^scdblfinder: classifier trained", lines, value = TRUE)
  )
  json_write(log_info, file.path(saved_dir, "log.json"))
}

info <- list(
  object = args$object,
  source = normalizePath(args$saved),
  source_sha256 = sha256_file(args$saved),
  source_bytes = file.size(args$saved),
  seurat_object_version = version,
  default_assay = default_assay,
  rna_layers = rna_layers,
  n_input = length(in_bc),
  n_kept = length(kept),
  n_doublets = length(doublets),
  equals_input_subset = equals_input_subset,
  input_subset = subset_detail,
  log_doublets_agree = if (is.null(log_info)) NA else identical(log_info$n_doublets_logged, length(doublets))
)
json_write(info, file.path(saved_dir, "saved.json"))
json_write(list(timing_s = list(read_input = read_input_s, input_check = check_s - read_input_s,
                                read_saved = read_saved_s - check_s, write = write_s - read_saved_s,
                                total = elapsed()),
                peak_rss_kib = peak_rss_kib(), slurm_job_id = Sys.getenv("SLURM_JOB_ID"),
                fingerprint = fingerprint()),
           file.path(args$out, "export_run.json"))
cat("exported", args$object, ": input", info$n_input, "cells, kept", info$n_kept, ", doublets", info$n_doublets,
    "; input equals the export:", same, "; singlets equal the input subset:", equals_input_subset,
    "; peak RSS", peak_rss_kib(), "KiB,", round(elapsed()), "s\n")
