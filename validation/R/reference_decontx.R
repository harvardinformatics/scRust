# Direct reference run of decontX (1.8.0) as the workflow's decontx.R calls it, and of what the script does
# with the decontaminated counts (docs/PLAN.md A4, F1 and F4; milestone M33). Run it only through
# validation/slurm/m33_decontx.sbatch: it reads the base object's .rds.
#
#   Rscript validation/R/reference_decontx.R --run <id> --filtered <10x dir> --raw <10x raw dir> \
#     --base <base .rds> --out <dir> [--z given|own] [--background raw|none] [--dbscan-eps <eps>] [--cluster yes|no]
#     [--level full|standard|light|labels] [--dbscan_eps <eps>]
#
# --background none passes background = NULL (decontX's default: eta estimated from the other clusters), which the
# workflow never does: a reference of the original tool alone, for scrust decontx without --raw (M35).
#
# --z own passes z = NULL (decontX's own clustering: UMAP, DBSCAN, kmeans), which the workflow never does: a
# reference of the original tool alone, for M38. --dbscan_eps passes decontX's dbscanEps (default 1). With 1e-6
# every cell is DBSCAN's noise, all nine tries give one label, and decontX falls back to
# stats::kmeans(t(logcounts), 2), which stops on the sparse logcounts ("argument is not a matrix": decontX does not
# import Matrix's t; M38): those runs record the error, which is the reference.
#
# Outputs (lib/decontx.R dx_write_results): contamination.tsv, phi.tsv.gz, eta.tsv.gz, umap.tsv, loglik.txt,
# decontaminated_unrounded/, decontaminated/; with --cluster yes, cluster/: the chain on the workflow's object
# (lib/clustering.R cl_chain), written by cl_write_object at --level with percent.mt, and nclusters.txt and
# cluster_ids.txt as the workflow writes them; summary.json: the facts, the probes, R's stream, timings and
# peak RSS per phase, the environment's fingerprint.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))

args <- df_args(list(run = NULL, filtered = NULL, raw = NULL, base = NULL, out = NULL, z = "given",
                     background = "raw", cluster = "yes", level = "full", dbscan_eps = "default"))
stopifnot(args$z %in% c("given", "own"), args$background %in% c("raw", "none"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
dx_setup()
WORKFLOW_SEED <- set_workflow_seed()
phases <- list()
t0 <- proc.time()[["elapsed"]]
mark <- function(name) {
  phases[[name]] <<- list(elapsed_s = proc.time()[["elapsed"]] - t0, peak_rss_kib = peak_rss_kib(),
                          rss_kib = cl_vmrss_kib())
}
info <- dx_run_info(args, "validation/R/reference_decontx.R")
software <- "scRust validation/R/reference_decontx.R"

inp <- dx_inputs(args$filtered, args$raw, args$base)
mark("read")
call <- dx_call(inp, own = identical(args$z, "own"), background = identical(args$background, "raw"),
                dbscan_eps = if (identical(args$dbscan_eps, "default")) NULL else as.numeric(args$dbscan_eps))
mark("decontX")
res <- dx_write_results(call, inp, args$out, software)
mark("write_results")

cluster <- NULL
if (identical(args$cluster, "yes")) {
  rd <- dx_round(call$res$decontXcounts)
  rm(call, inp)
  invisible(gc())
  seu <- dx_make_object(rd$counts)
  rm(rd)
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
                run = c(info, list(z = args$z, background = args$background, dbscan_eps = args$dbscan_eps, phases = phases, peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: %d cells, K %d, %d iterations, %d dropped, peak RSS %s KiB, %.0f s\n",
            res$n_cells, res$K, res$iteration, res$rounded$dropped, peak_rss_kib(), proc.time()[["elapsed"]] - t0))
