# Direct reference run of emptyDrops (DropletUtils 1.30.0) as the workflow's emptydrops.R calls it, and of
# what the script does with the cells (docs/PLAN.md A4, E1 and E4; milestone M27). Run it only through
# validation/slurm/m27_emptydrops.sbatch.
#
#   Rscript validation/R/reference_emptydrops.R --raw <10x raw dir> --sample <id> --out <dir> \
#     [--cluster yes|no] [--level full|standard|light|labels]
#
# Outputs (lib/emptydrops.R):
#   emptydrops.tsv.gz, ambient.tsv, cells_fdr0.001.txt, cells_fdr0.01.txt, rng_after.npy
#   cells/            the called cells' counts, written as the workflow writes <sample>_emptydrops_filtered_matrix/
#   object/           the workflow's object before the chain: normalised/ (scuttle's logcounts, the RNA data
#                     layer) and metadata_all.tsv/.json (sizeFactor, Sample, percent.mt, ...)
#   cluster/          with --cluster yes: the chain on that object (lib/clustering.R cl_chain), written by
#                     cl_write_object at --level, with nclusters.txt and cluster_ids.txt as the workflow
#                     writes them, and the object's extras after the chain (metadata_all.tsv/.json)
#   summary.json      emptyDrops' metadata, the knee, the counts, the R stream, timings and peak RSS per phase,
#                     the environment's fingerprint

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "emptydrops.R"))

args <- df_args(list(raw = NULL, sample = NULL, out = NULL, cluster = "yes", level = "full"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
ed_setup()
phases <- list()
t0 <- proc.time()[["elapsed"]]
mark <- function(name) {
  phases[[name]] <<- list(elapsed_s = proc.time()[["elapsed"]] - t0, peak_rss_kib = peak_rss_kib(),
                          rss_kib = cl_vmrss_kib())
}
info <- ed_run_info(args, "validation/R/reference_emptydrops.R")

sce <- ed_read_raw(args$raw)
mark("read")
call <- ed_call(sce)
mark("emptyDrops")
br <- ed_barcode_ranks(sce, lower = metadata(call$out)$lower)
mark("barcodeRanks")
res <- ed_write_results(call, br, sce, args$out)
mark("write_results")

droputil_filtered <- sce[, call$is.cell]
cells_info <- ed_write_cells_as_workflow(droputil_filtered, file.path(args$out, "cells"))
mark("write_cells")
rm(sce, call)
invisible(gc())
obj <- ed_make_object(droputil_filtered, args$sample)
rm(droputil_filtered)
invisible(gc())
seu <- obj$seurat
ed_write_object_extras(seu, file.path(args$out, "object"), "scRust validation/R/reference_emptydrops.R")
mark("object")

cluster <- NULL
if (identical(args$cluster, "yes")) {
  assign("cl_mark", function(name) invisible(NULL), envir = globalenv())
  ch <- cl_chain(seu, umap = TRUE, mark = mark)
  seu <- ch$seurat
  cdir <- file.path(args$out, "cluster")
  dir.create(cdir, showWarnings = FALSE)
  write_cluster_metadata(seu, file.path(cdir, "nclusters.txt"), file.path(cdir, "cluster_ids.txt"))
  facts <- cl_write_object(seu, cdir, args$level, software = "scRust validation/R/reference_emptydrops.R",
                           extra = "percent.mt")
  ed_write_object_extras(seu, cdir, "scRust validation/R/reference_emptydrops.R")
  cluster <- c(facts, list(optimizer = cl_parse_printed(ch$printed, ch$messages), rng_after = ch$rng,
                           printed = I(ch$printed), messages = I(ch$messages)))
  mark("cluster")
}

json_write(list(result = c(res, list(cells = cells_info, cluster = cluster)),
                run = c(info, list(phases = phases, peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: %d barcodes, %d tested, %d cells (%d at FDR < 0.01), knee %s, peak RSS %s KiB, %.0f s\n",
            res$n_barcodes, res$n_tested, res$n_cells, res$n_cells_fdr0.01, res$knee_17g, peak_rss_kib(),
            proc.time()[["elapsed"]] - t0))
