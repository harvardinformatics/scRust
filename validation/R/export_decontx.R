# Export of a saved decontX object (the workflow's seurat_decontx_raw_<arm>_<sample>.rds) and of the labels of
# its base object (docs/PLAN.md F4, milestone M33). Reads .rds files, so run it only through
# validation/slurm/m33_decontx.sbatch (mode export), never on a login node.
#
#   Rscript validation/R/export_decontx.R --run <id> --saved <saved .rds> --base <base .rds> \
#     --filtered <10x dir> --out <dir> [--level labels]
#
# <out>/input/: the saved object's RNA counts (lib/io.R mtx_write_10x: matrix.mtx.gz, barcodes.tsv.gz,
#   features.tsv.gz with the row names in both columns), assay.txt, export.json (provenance, dimensions, the
#   round trip)
# <out>/saved/: the chain's results (lib/clustering.R cl_write_object at --level, labels by default, with
#   percent.mt, as m24_export.sbatch exports the re-clustering), cluster_ids.txt, object.json (facts)
# <out>/base/: the base object's clusters as decontx.R reads them: labels.tsv (barcode, the Idents level, in
#   the object's order), levels.txt, base.json (n_clusters, the barcodes against the filtered matrix's, and
#   whether Idents are the seurat_clusters column)
# <out>/export_run.json: timings, peak RSS, SLURM job and environment fingerprint.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))

args <- df_args(list(run = NULL, saved = NULL, base = NULL, filtered = NULL, out = NULL, level = "labels"))
cl_setup()
t0 <- proc.time()[["elapsed"]]
elapsed <- function() proc.time()[["elapsed"]] - t0
in_dir <- file.path(args$out, "input")
saved_dir <- file.path(args$out, "saved")
base_dir <- file.path(args$out, "base")
for (d in c(in_dir, saved_dir, base_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
software <- "scRust validation/R/export_decontx.R"

# The base object's clusters --------------------------------------------------------------------------
cat("reading", args$base, "\n")
b <- readRDS(args$base)
id <- Idents(b)
filtered_barcodes <- {
  con <- gzfile(file.path(args$filtered, "barcodes.tsv.gz"), "r")
  x <- readLines(con)
  close(con)
  x
}
tsv_write(data.frame(barcode = names(id), cluster = as.character(id), stringsAsFactors = FALSE),
          file.path(base_dir, "labels.tsv"))
writeLines(levels(id), file.path(base_dir, "levels.txt"))
json_write(list(run = args$run, source = normalizePath(args$base), source_sha256 = sha256_file(args$base),
                n_cells = length(id), n_clusters = nlevels(droplevels(id[names(id) %in% filtered_barcodes])),
                n_levels = nlevels(id),
                barcodes_are_filtered = identical(names(id), filtered_barcodes),
                barcodes_same_set_as_filtered = identical(sort(names(id)), sort(filtered_barcodes)),
                in_filtered = sum(names(id) %in% filtered_barcodes), filtered_cells = length(filtered_barcodes),
                idents_are_seurat_clusters = "seurat_clusters" %in% colnames(b@meta.data) &&
                  identical(as.character(id), as.character(b$seurat_clusters)),
                rna_assay_class = class(b[["RNA"]])[1]),
           file.path(base_dir, "base.json"))
rm(b, id)
invisible(gc())
base_s <- elapsed()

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
