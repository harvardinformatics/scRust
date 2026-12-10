# Export of a saved emptyDrops object (the workflow's filtered_seurat_emptydrops_<sample>.rds; docs/PLAN.md
# E4, milestone M27). Reads an .rds, so run it only through validation/slurm/m27_emptydrops.sbatch (mode
# export), never on a login node.
#
#   Rscript validation/R/export_emptydrops.R --object <sample> --rds <saved .rds> --out <dir> [--level labels]
#
# <out>/input/: the object's RNA counts as saved (lib/io.R mtx_write_10x; matrix.mtx.gz, barcodes.tsv.gz,
#   features.tsv.gz), assay.txt (v3 or v5), export.json (provenance, dimensions, the round trip)
# <out>/saved/: the chain's results (lib/clustering.R cl_write_object at --level, labels by default, as
#   m24_export.sbatch exports the re-clustering), and the object's own normalisation and metadata (option A,
#   E3; lib/emptydrops.R ed_write_object_extras): normalised/data.mtx.gz (the RNA data layer, scuttle's
#   logcounts), metadata_all.tsv/.json (every meta.data column: sizeFactor, Sample, Barcode, ...),
#   object.json (facts and checks)
# <out>/export_run.json: timings, peak RSS, SLURM job and environment fingerprint.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "emptydrops.R"))

args <- df_args(list(object = NULL, rds = NULL, out = NULL, level = "labels"))
cl_setup()
t0 <- proc.time()[["elapsed"]]
elapsed <- function() proc.time()[["elapsed"]] - t0
in_dir <- file.path(args$out, "input")
saved_dir <- file.path(args$out, "saved")
if (file.exists(file.path(saved_dir, "object.json"))) stop(saved_dir, " exists; not overwriting")
dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(saved_dir, recursive = TRUE, showWarnings = FALSE)

cat("reading", args$rds, "\n")
o <- readRDS(args$rds)
read_s <- elapsed()
cl_check_names(o)
counts <- LayerData(o, assay = "RNA", layer = "counts")
if (!inherits(counts, "dgCMatrix")) stop("RNA counts layer is a ", class(counts)[1], ", not a dgCMatrix")
invisible(validObject(counts))
if (!identical(colnames(counts), colnames(o))) stop("RNA counts columns are not the object's cells")
rna_class <- class(o[["RNA"]])[1]
assay <- switch(rna_class, Assay = "v3", Assay5 = "v5", stop("RNA assay class ", rna_class))
x <- counts@x
info <- list(object = args$object, source = normalizePath(args$rds), source_sha256 = sha256_file(args$rds),
             source_bytes = file.size(args$rds), seurat_object_version = as.character(SeuratObject::Version(o)),
             rna_assay_class = rna_class, assay = assay, rna_layers = Layers(o[["RNA"]]),
             n_features = nrow(counts), n_cells = ncol(counts), nnz = length(x), explicit_zeros = sum(x == 0),
             non_integer_values = sum(x != round(x)), min_value = min(x), max_value = max(x),
             duplicated_features = sum(duplicated(rownames(counts))))
info$mtx_field <- mtx_write_10x(counts, in_dir, software = "scRust validation/R/export_emptydrops.R")
writeLines(assay, file.path(in_dir, "assay.txt"))
back <- mtx_read_10x(in_dir)
info$round_trip_identical <- identical(back@i, counts@i) && identical(back@p, counts@p) &&
  identical(back@x, counts@x) && identical(colnames(back), colnames(counts))
if (!info$round_trip_identical) stop("round trip changed the counts")
rm(back, x)
invisible(gc())
input_s <- elapsed()

extra <- intersect("percent.mt", colnames(o@meta.data))
facts <- cl_write_object(o, saved_dir, args$level, software = "scRust validation/R/export_emptydrops.R", extra = extra)
ed_write_object_extras(o, saved_dir, "scRust validation/R/export_emptydrops.R")
writeLines(c(levels(Idents(o))), file.path(saved_dir, "cluster_ids.txt"))
md <- o@meta.data
if ("sizeFactor" %in% colnames(md)) {
  # scuttle's logcounts from the counts and the saved size factors: log2(x / sf + 1) per stored entry
  dat <- LayerData(o, assay = "RNA", layer = "data")
  sf <- md$sizeFactor
  j <- rep.int(seq_len(ncol(counts)), diff(counts@p))
  facts$data_is_log2_counts_over_sf <- identical(dat@i, counts@i) && identical(dat@p, counts@p) &&
    identical(dat@x, log2(counts@x / sf[j] + 1))
  facts$size_factor_mean <- mean(sf)
}
cmd_params <- lapply(o@commands, function(cmd) {
  p <- slot(cmd, "params")
  p[vapply(p, function(v) is.null(v) || is.atomic(v), logical(1))]
})
json_write(c(facts, list(object = args$object, source = info$source, source_sha256 = info$source_sha256,
                         commands = names(o@commands), command_params = cmd_params,
                         misc_names = I(as.character(names(o@misc))))),
           file.path(saved_dir, "object.json"))
json_write(info, file.path(in_dir, "export.json"))
json_write(list(timing_s = list(read_rds = read_s, input = input_s - read_s, saved = elapsed() - input_s,
                                total = elapsed()),
                peak_rss_kib = peak_rss_kib(), slurm_job_id = Sys.getenv("SLURM_JOB_ID"),
                fingerprint = fingerprint(packages = c("Seurat", "SeuratObject", "scuttle", "Matrix", "Rcpp"))),
           file.path(args$out, "export_run.json"))
cat("exported", args$object, ":", info$n_features, "features x", info$n_cells, "cells (", assay, "),",
    facts$n_clusters, "clusters, level", args$level, "; peak RSS", peak_rss_kib(), "KiB,", round(elapsed()), "s\n")
