# The cost of decontX's UMAP inside the workflow's call (docs/PLAN.md F3's decision F-3; milestone M33): on the
# script's inputs, decontX's .decontxInitializeZ as .decontXoneBatch calls it with z given (varGenes 5000,
# dbscanEps 1, estimateCellTypes FALSE, seed 12345: logNormCounts and scater's calculateUMAP), then the whole
# decontX call as the workflow makes it, each timed with its own peak RSS (the kernel's high-water mark reset
# before each through /proc/self/clear_refs). Run it only through validation/slurm/m33_decontx.sbatch (mode
# umap-cost): it reads the base object's .rds.
#
#   Rscript validation/R/umap_cost_decontx.R --run <id> --filtered <10x dir> --raw <10x raw dir> \
#     --base <base .rds> --out <dir>
#
# Output: summary.json (umap: elapsed_s, rss_before_kib, peak_rss_kib; decontx: the same; the UMAP's share of
# decontX's time; whether the UMAP equals the call's), umap.tsv (the UMAP of the separate call).

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))

args <- df_args(list(run = NULL, filtered = NULL, raw = NULL, base = NULL, out = NULL))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
dx_setup()
WORKFLOW_SEED <- set_workflow_seed()
info <- dx_run_info(args, "validation/R/umap_cost_decontx.R")
inp <- dx_inputs(args$filtered, args$raw, args$base)
invisible(gc())

measure <- function(expr) {
  invisible(gc())
  reset <- tryCatch({ writeLines("5", "/proc/self/clear_refs"); TRUE }, error = function(e) FALSE)
  before <- cl_vmrss_kib()
  t0 <- proc.time()
  value <- force(expr)
  t <- proc.time() - t0
  list(value = value, facts = list(elapsed_s = t[["elapsed"]], cpu_s = t[["user.self"]] + t[["sys.self"]],
                                   rss_before_kib = before, peak_rss_kib = peak_rss_kib(), hwm_reset = reset))
}

u <- measure(decontX:::.decontxInitializeZ(object = inp$decon_counts, varGenes = 5000, dbscanEps = 1,
                                           estimateCellTypes = FALSE, seed = WORKFLOW_SEED))
umap <- u$value$umap
tsv_write(data.frame(barcode = colnames(inp$decon_counts), DecontX_UMAP_1 = fmt17(umap[, 1]),
                     DecontX_UMAP_2 = fmt17(umap[, 2]), stringsAsFactors = FALSE), file.path(args$out, "umap.tsv"))
set.seed(WORKFLOW_SEED)
d <- measure(decontX(x = inp$decon_counts, z = inp$z_use, background = inp$background, seed = WORKFLOW_SEED,
                     verbose = FALSE))
call_umap <- d$value$estimates$all_cells$UMAP
json_write(list(result = list(run = args$run, n_cells = ncol(inp$decon_counts), n_features = nrow(inp$decon_counts),
                              K = nlevels(inp$z), umap = u$facts, decontx = d$facts,
                              umap_share_of_decontx_time = u$facts$elapsed_s / d$facts$elapsed_s,
                              umap_equals_calls = identical(unname(umap[, 1:2]), unname(call_umap[, 1:2])),
                              iteration = d$value$estimates$all_cells$iteration),
                run = c(info, list(peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: UMAP %.1f s (peak %s KiB) of decontX %.1f s (peak %s KiB)\n", u$facts$elapsed_s,
            u$facts$peak_rss_kib, d$facts$elapsed_s, d$facts$peak_rss_kib))
