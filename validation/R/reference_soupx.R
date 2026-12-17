# Direct reference run of SoupX (1.6.2) as the workflow's soupx.R calls it, and of what the script does with the
# corrected counts (docs/PLAN.md A4, G1 and G4; milestone M41). Run it only through
# validation/slurm/m41_soupx.sbatch: it reads the base object's .rds.
#
#   Rscript validation/R/reference_soupx.R --run <id> --filtered <10x dir> --raw <10x raw dir> \
#     --base <base .rds> --out <dir> [--mode workflow|force|cells] [--cluster yes|no]
#     [--level full|standard|light|labels]
#
# Modes:
#   workflow  the script's calls
#   force     both autoEstCont attempts with contaminationRange = c(0.6, 0.8), so that the estimate exceeds
#             setContaminationFraction's limit (0.5): the first attempt stops, and the script's fallback
#             (forceAccept = TRUE) runs. The panel never reaches it (G1); a reference of the fallback, for the
#             port's --contamination-range and the fallback.
#   cells     adjustCounts(clusters = FALSE): the cell-level subtraction (autoEstCont still uses the clusters),
#             the original's path without clusters, which the workflow never takes.
#
# Outputs (lib/soupx.R sx_write_results): soup_profile.tsv, markers.tsv, estimates.tsv, posterior.tsv,
# metadata.tsv, corrected_unrounded/, corrected/, Rplots.pdf (autoEstCont's plot); with --cluster yes,
# cluster/: the chain on the workflow's object (lib/clustering.R cl_chain), written by cl_write_object at --level
# with percent.mt, and nclusters.txt and cluster_ids.txt as the workflow writes them; summary.json: the facts,
# the probes, R's stream, timings and peak RSS per phase, the environment's fingerprint.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))
source(file.path(here, "lib", "soupx.R"))

args <- df_args(list(run = NULL, filtered = NULL, raw = NULL, base = NULL, out = NULL, mode = "workflow",
                     cluster = "yes", level = "full"))
stopifnot(args$mode %in% c("workflow", "force", "cells"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
sx_setup()
WORKFLOW_SEED <- set_workflow_seed()
phases <- list()
t0 <- proc.time()[["elapsed"]]
mark <- function(name) {
  phases[[name]] <<- list(elapsed_s = proc.time()[["elapsed"]] - t0, peak_rss_kib = peak_rss_kib(),
                          rss_kib = cl_vmrss_kib())
}
info <- sx_run_info(args, "validation/R/reference_soupx.R")
software <- "scRust validation/R/reference_soupx.R"

inp <- sx_inputs(args$filtered, args$raw, args$base)
mark("read")
aec_args <- if (identical(args$mode, "force")) list(contaminationRange = c(0.6, 0.8)) else list()
call <- sx_call(inp, aec_args = aec_args, clusters = if (identical(args$mode, "cells")) "none" else "given",
                plot = file.path(args$out, "Rplots.pdf"))
mark("soupx")
res <- sx_write_results(call, inp, args$out, software)
mark("write_results")

cluster <- NULL
if (identical(args$cluster, "yes")) {
  counts <- call$rounded
  rm(call, inp)
  invisible(gc())
  seu <- sx_make_object(counts)
  rm(counts)
  invisible(gc())
  mark("object")
  assign("cl_mark", function(name) invisible(NULL), envir = globalenv())
  ch <- cl_chain(seu, umap = TRUE, mark = mark)
  seu <- ch$seurat
  cdir <- file.path(args$out, "cluster")
  dir.create(cdir, showWarnings = FALSE)
  write_cluster_metadata(seu, file.path(cdir, "nclusters.txt"), file.path(cdir, "cluster_ids.txt"))
  facts <- cl_write_object(seu, cdir, args$level, software = software, extra = "percent.mt")
  cluster <- c(facts, list(optimizer = cl_parse_printed(ch$printed, ch$messages), rng_after = ch$rng,
                           printed = I(ch$printed), messages = I(ch$messages)))
  mark("cluster")
}

json_write(list(result = c(res, list(cluster = cluster)),
                run = c(info, list(mode = args$mode, phases = phases, peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: %d cells, %d markers, %d estimates, rho %s, force %s, peak RSS %s KiB, %.0f s\n",
            res$n_cells, res$markers_used, res$estimates_used, res$rho_est, res$force_accept_used, peak_rss_kib(),
            proc.time()[["elapsed"]] - t0))
