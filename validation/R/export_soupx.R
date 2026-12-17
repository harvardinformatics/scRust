# Export of a saved SoupX object (the workflow's seurat_soupx_<arm>_<sample>.rds; docs/PLAN.md G4, milestone M41),
# as export_decontx.R (M33) exports decontX's. Reads .rds files, so run it only through
# validation/slurm/m41_soupx.sbatch (mode export), never on a login node.
#
#   Rscript validation/R/export_soupx.R --run <id> --saved <saved .rds> --base <base .rds> \
#     --m33_base <M33's export/base dir> --out <dir> [--level labels]
#
# <out>/input/: the saved object's RNA counts (lib/io.R mtx_write_10x: matrix.mtx.gz, barcodes.tsv.gz,
#   features.tsv.gz with the row names in both columns), assay.txt, export.json (provenance, dimensions, the
#   round trip)
# <out>/saved/: the chain's results (lib/clustering.R cl_write_object at --level, labels by default, with
#   percent.mt, as m24_export.sbatch exports the re-clustering), cluster_ids.txt, object.json (facts)
# <out>/base/base.json: the base object's SHA-256 against M33's export of its labels, which SoupX's runs use
#   (labels.tsv there: barcode, the Idents level, in the object's order)
# <out>/export_run.json: timings, peak RSS, SLURM job and environment fingerprint.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))

args <- df_args(list(run = NULL, saved = NULL, base = NULL, m33_base = NULL, out = NULL, level = "labels"))
cl_setup()
t0 <- proc.time()[["elapsed"]]
elapsed <- function() proc.time()[["elapsed"]] - t0
in_dir <- file.path(args$out, "input")
saved_dir <- file.path(args$out, "saved")
base_dir <- file.path(args$out, "base")
for (d in c(in_dir, saved_dir, base_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
software <- "scRust validation/R/export_soupx.R"

# The base object: M33 exported its labels (data/decontx/<run>/export/base/, the same 60 base objects decontX and
# SoupX share). Its file must be the one M33 read (SHA-256 against M33's base.json); it is not read again.
base_s <- elapsed()
m33 <- file.path(args$m33_base, "base.json")
base_sha <- sha256_file(args$base)
m33_sha <- if (file.exists(m33)) sub('.*"source_sha256": "([0-9a-f]+)".*', "\\1",
                                      grep('"source_sha256"', readLines(m33), value = TRUE)[1]) else NA
json_write(list(run = args$run, source = normalizePath(args$base), source_sha256 = base_sha,
                m33_base = normalizePath(args$m33_base, mustWork = FALSE), m33_source_sha256 = m33_sha,
                same_as_m33 = identical(base_sha, m33_sha)),
           file.path(base_dir, "base.json"))
if (!identical(base_sha, m33_sha)) stop("the base object is not the one M33 exported: ", args$base)

# The saved object ------------------------------------------------------------------------------------
cat("reading", args$saved, "\n")
o <- readRDS(args$saved)
read_s <- elapsed()
cl_check_names(o)
counts <- LayerData(o, assay = "RNA", layer = "counts")
if (!inherits(counts, "dgCMatrix")) stop("RNA counts layer is a ", class(counts)[1], ", not a dgCMatrix")
invisible(validObject(counts))
if (!identical(colnames(counts), colnames(o))) stop("RNA counts columns are not the object's cells")
rna_class <- class(o[["RNA"]])[1]
assay <- switch(rna_class, Assay = "v3", Assay5 = "v5", stop("RNA assay class ", rna_class))
x <- counts@x
info <- list(run = args$run, source = normalizePath(args$saved), source_sha256 = sha256_file(args$saved),
             source_bytes = file.size(args$saved), seurat_object_version = as.character(SeuratObject::Version(o)),
             rna_assay_class = rna_class, assay = assay, rna_layers = Layers(o[["RNA"]]),
             n_features = nrow(counts), n_cells = ncol(counts), nnz = length(x), explicit_zeros = sum(x == 0),
             non_integer_values = sum(x != round(x)), min_value = min(x), max_value = max(x),
             duplicated_features = sum(duplicated(rownames(counts))))
info$mtx_field <- mtx_write_10x(counts, in_dir, software = software)
writeLines(assay, file.path(in_dir, "assay.txt"))
back <- mtx_read_10x(in_dir)
info$round_trip_identical <- identical(back@i, counts@i) && identical(back@p, counts@p) &&
  identical(back@x, counts@x) && identical(colnames(back), colnames(counts))
if (!info$round_trip_identical) stop("round trip changed the counts")
rm(back, x)
invisible(gc())
input_s <- elapsed()

facts <- cl_write_object(o, saved_dir, args$level, software = software,
                         extra = intersect("percent.mt", colnames(o@meta.data)))
writeLines(levels(Idents(o)), file.path(saved_dir, "cluster_ids.txt"))
cmd_params <- lapply(o@commands, function(cmd) {
  p <- slot(cmd, "params")
  p[vapply(p, function(v) is.null(v) || is.atomic(v), logical(1))]
})
json_write(c(facts, list(run = args$run, source = info$source, source_sha256 = info$source_sha256,
                         meta_columns = I(colnames(o@meta.data)), commands = names(o@commands),
                         command_params = cmd_params, misc_names = I(as.character(names(o@misc))))),
           file.path(saved_dir, "object.json"))
json_write(info, file.path(in_dir, "export.json"))
json_write(list(timing_s = list(base = base_s, read_rds = read_s - base_s, input = input_s - read_s,
                                saved = elapsed() - input_s, total = elapsed()),
                peak_rss_kib = peak_rss_kib(), slurm_job_id = Sys.getenv("SLURM_JOB_ID"),
                fingerprint = fingerprint(packages = c("Seurat", "SeuratObject", "Matrix", "Rcpp"))),
           file.path(args$out, "export_run.json"))
cat("exported", args$run, ":", info$n_features, "features x", info$n_cells, "cells (", assay, "),",
    facts$n_clusters, "clusters, level", args$level, "; peak RSS", peak_rss_kib(), "KiB,", round(elapsed()), "s\n")
