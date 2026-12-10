# Instrumented reference run of emptyDrops (DropletUtils 1.30.0) as the workflow's emptydrops.R calls it
# (docs/PLAN.md E1, E2 and E4; milestone M27): the same call as reference_emptydrops.R, with recording
# wrappers put in DropletUtils' namespace around the internal functions on its path, so every stage's
# inputs and outputs are dumped while the call itself runs unchanged; its results must equal the direct
# run's. Run it only through validation/slurm/m27_emptydrops.sbatch.
#
#   Rscript validation/R/instrumented_emptydrops.R --raw <10x raw dir> --sample <id> --out <dir>
#
# Outputs: emptyDrops' results as reference_emptydrops.R writes them (no cells/, object/ or cluster/), and
# stages/:
#   r1_totals.npy                  .intColSums of every barcode (int32)
#   r1_discard.npy                 the genes dropped (rowSums == 0), 0/1 per raw feature
#   r1_assumed_empty.npy           totals <= lower, 0/1 per barcode
#   r1_ambient_profile.npy         rowSums of the empty droplets over the kept genes
#   r1_good_turing.json            edgeR::goodTuring(ambient profile): count, n, n0, P0, proportion, conf
#   r1_good_turing_proportion.npy  goodTuringProportions(ambient profile), before .safe_good_turing
#   r1_ambient_prop.npy            .safe_good_turing's proportions (the metadata's ambient)
#   r2_blocks.tsv                  colBlockApply's blocks: index, class, nrow, ncol, nnz, nzwhich's order
#                                  (column-major and rows increasing within a column), first column
#   r2_obs_p.npy, r2_rest_p.npy    .compute_multinom_prob_data's output (all blocks, in order) and
#                                  .compute_multinom_prob_rest's
#   r2_keep.npy                    the tested barcodes, 0/1 per barcode
#   r3_order.npy                   order(totals, probs) over the tested barcodes (1-based)
#   r3_run_values.npy, r3_run_lengths.npy   rle of the sorted totals
#   r3_prob_sorted.npy             probs[o], montecarlo_pval's `prob`
#   r3_seeds.npy                   generateSeedVectors' words, one row per iteration (int32, as R holds them)
#   r3_streams.npy                 the iterations' streams
#   r3_rng_after_seeds.npy         .Random.seed right after .setup_pcg_state
#   r3_mc_out.npy                  montecarlo_pval's counts, in sorted order, per call (calls in order)
#   r3_n_above.npy                 .permute_counter's n.above, in the tested barcodes' order
#   r4_interpolate_<k>.json/.npy   barcodeRanks' .interpolate_on_curve calls (k = 1: the windows' right ends,
#                                  2: their midpoints): target distances, cumulative and stepwise distances,
#                                  x, y and the interpolated x and y
#   r5_pvalue_for_bh.npy           the p-values given to p.adjust (0 for Total >= retain; NA untested)
#   calls.json                     each wrapped function's calls, in order, with argument summaries

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "emptydrops.R"))

args <- df_args(list(raw = NULL, sample = NULL, out = NULL))
sdir <- file.path(args$out, "stages")
dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
ed_setup()
info <- ed_run_info(args, "validation/R/instrumented_emptydrops.R")
t0 <- proc.time()[["elapsed"]]

ns <- asNamespace("DropletUtils")
calls <- list()
log_call <- function(.fn, ...) calls[[length(calls) + 1]] <<- c(list(fn = .fn), list(...))
originals <- list()
wrap <- function(name, make) {
  f <- get(name, envir = ns)
  originals[[name]] <<- f
  assignInNamespace(name, make(f), ns = "DropletUtils")
}
bool01 <- function(x) as.integer(as.logical(x))

wrap(".intColSums", function(f) function(m) {
  r <- f(m)
  log_call(".intColSums", ncol = ncol(m), class = class(m)[1])
  if (!file.exists(file.path(sdir, "r1_totals.npy"))) npy_write(file.path(sdir, "r1_totals.npy"), r)
  r
})
wrap(".get_putative_empty", function(f) function(totals, lower, by.rank, known.empty) {
  r <- f(totals, lower, by.rank, known.empty)
  log_call(".get_putative_empty", lower = attr(r, "lower"), n_empty = sum(r))
  npy_write(file.path(sdir, "r1_assumed_empty.npy"), bool01(r))
  r
})
wrap(".compute_ambient_stats", function(f) function(m, totals, assumed.empty) {
  r <- f(m, totals, assumed.empty)
  npy_write(file.path(sdir, "r1_discard.npy"), bool01(r$discard))
  prof <- Matrix::rowSums(r$ambient.m)
  npy_write(file.path(sdir, "r1_ambient_profile.npy"), unname(prof))
  gt <- edgeR::goodTuring(prof)
  json_write(list(count = I(gt$count), n = I(gt$n), n0 = gt$n0, P0 = gt$P0, P0_17g = fmt17(gt$P0),
                  proportion_17g = I(fmt17(gt$proportion)), names = I(names(gt))),
             file.path(sdir, "r1_good_turing.json"))
  npy_write(file.path(sdir, "r1_good_turing_proportion.npy"), unname(edgeR::goodTuringProportions(prof)))
  npy_write(file.path(sdir, "r1_ambient_prop.npy"), unname(r$ambient.prop))
  log_call(".compute_ambient_stats", n_genes_kept = nrow(r$m), n_discard = sum(r$discard),
           sum_profile = sum(prof), still_zero = sum(edgeR::goodTuringProportions(prof) <= 0))
  r
})
blocks <- list()
obs_parts <- list()
wrap(".compute_multinom_prob_data", function(f) function(block, prop, alpha = Inf, BPPARAM = BiocParallel::SerialParam()) {
  r <- f(block, prop, alpha = alpha, BPPARAM = BPPARAM)
  idx <- SparseArray::nzwhich(block, arr.ind = TRUE)
  i <- idx[, 1]
  j <- idx[, 2]
  same <- j[-1] == j[-length(j)]
  first <- if (is.null(attr(block, "from"))) NA else attr(block, "from")
  blocks[[length(blocks) + 1]] <<- data.frame(
    index = length(blocks) + 1L, class = class(block)[1], nrow = nrow(block), ncol = ncol(block),
    nnz = length(i), column_major = !is.unsorted(j), rows_increasing = all(diff(i)[same] > 0),
    stringsAsFactors = FALSE)
  obs_parts[[length(obs_parts) + 1]] <<- r
  r
})
wrap(".compute_multinom_prob_rest", function(f) function(totals, alpha = Inf) {
  r <- f(totals, alpha = alpha)
  npy_write(file.path(sdir, "r2_rest_p.npy"), r)
  log_call(".compute_multinom_prob_rest", n = length(totals), alpha = fmt17(alpha))
  r
})
wrap(".permute_counter", function(f) function(totals, probs, ambient, iter, alpha = Inf, BPPARAM = BiocParallel::SerialParam()) {
  o <- order(totals, probs)
  npy_write(file.path(sdir, "r3_order.npy"), o)
  re <- rle(totals[o])
  npy_write(file.path(sdir, "r3_run_values.npy"), re$values)
  npy_write(file.path(sdir, "r3_run_lengths.npy"), re$lengths)
  npy_write(file.path(sdir, "r3_prob_sorted.npy"), probs[o])
  r <- f(totals, probs, ambient, iter, alpha = alpha, BPPARAM = BPPARAM)
  npy_write(file.path(sdir, "r3_n_above.npy"), r)
  log_call(".permute_counter", n = length(totals), iter = iter, alpha = fmt17(alpha), workers = BiocParallel::bpnworkers(BPPARAM))
  r
})
wrap(".setup_pcg_state", function(f) function(per.core) {
  r <- f(per.core)
  npy_write(file.path(sdir, "r3_rng_after_seeds.npy"), rng_state())
  seeds <- do.call(rbind, unlist(r$seeds, recursive = FALSE))
  npy_write(file.path(sdir, "r3_seeds.npy"), seeds)
  npy_write(file.path(sdir, "r3_streams.npy"), unlist(r$streams))
  log_call(".setup_pcg_state", per_core = I(per.core), seed_class = class(r$seeds[[1]][[1]])[1],
           words = length(r$seeds[[1]][[1]]))
  r
})
mc_out <- list()
wrap("montecarlo_pval", function(f) function(totalval, totallen, prob, ambient, iterations, alpha, seeds, streams) {
  r <- f(totalval = totalval, totallen = totallen, prob = prob, ambient = ambient, iterations = iterations,
         alpha = alpha, seeds = seeds, streams = streams)
  mc_out[[length(mc_out) + 1]] <<- r
  log_call("montecarlo_pval", iterations = iterations, n_runs = length(totalval), n_prob = length(prob),
           n_ambient = length(ambient), alpha = fmt17(alpha))
  r
})
interp <- 0L
wrap(".interpolate_on_curve", function(f) function(target.distance, cumulative.distance, stepwise.distance, x, y) {
  r <- f(target.distance, cumulative.distance, stepwise.distance, x, y)
  interp <<- interp + 1L
  k <- interp
  npy_write(file.path(sdir, sprintf("r4_interpolate_%d_target.npy", k)), target.distance)
  npy_write(file.path(sdir, sprintf("r4_interpolate_%d_x_out.npy", k)), r$x)
  npy_write(file.path(sdir, sprintf("r4_interpolate_%d_y_out.npy", k)), r$y)
  if (k == 1L) {
    npy_write(file.path(sdir, "r4_cumdist.npy"), cumulative.distance)
    npy_write(file.path(sdir, "r4_stepdist.npy"), stepwise.distance)
    npy_write(file.path(sdir, "r4_x.npy"), x)
    npy_write(file.path(sdir, "r4_y.npy"), y)
  }
  log_call(".interpolate_on_curve", k = k, n_target = length(target.distance), n_curve = length(x))
  r
})
# montecarlo_pval is called through bpmapply(FUN = montecarlo_pval) inside .permute_counter, which looks
# it up in the namespace; check that the wrappers are what the functions on the path see.
stopifnot(!identical(get("montecarlo_pval", envir = ns), originals$montecarlo_pval))

sce <- ed_read_raw(args$raw)
call <- ed_call(sce)
br <- ed_barcode_ranks(sce, lower = metadata(call$out)$lower)
res <- ed_write_results(call, br, sce, args$out)

# what the wrappers saw
tsv_write(do.call(rbind, blocks), file.path(sdir, "r2_blocks.tsv"))
npy_write(file.path(sdir, "r2_obs_p.npy"), unlist(obs_parts, use.names = FALSE))
keep <- !is.na(call$out$PValue)
npy_write(file.path(sdir, "r2_keep.npy"), bool01(keep))
npy_write(file.path(sdir, "r3_mc_out.npy"), unlist(mc_out))
p <- call$out$PValue
p[call$out$Total >= metadata(call$out)$retain] <- 0
npy_write(file.path(sdir, "r5_pvalue_for_bh.npy"), p)
json_write(calls, file.path(sdir, "calls.json"))

# consistency of the dumps with the call's output
obs <- unlist(obs_parts, use.names = FALSE)
rest <- npy_read(file.path(sdir, "r2_rest_p.npy"))
checks <- list(
  logprob_is_obs_plus_rest = identical(call$out$LogProb[keep], obs + rest),
  pvalue_is_n_above = identical(call$out$PValue[keep], (npy_read(file.path(sdir, "r3_n_above.npy")) + 1) / 10001),
  fdr_is_bh = identical(call$out$FDR, p.adjust(p, method = "BH")),
  ambient_is_metadata = identical(unname(metadata(call$out)$ambient), npy_read(file.path(sdir, "r1_ambient_prop.npy"))),
  interpolate_calls = interp,
  blocks = length(blocks))
json_write(list(result = c(res, list(checks = checks)),
                run = c(info, list(elapsed_s = proc.time()[["elapsed"]] - t0, peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat("instrumented:", res$n_tested, "tested,", res$n_cells, "cells,", length(blocks), "blocks; checks:",
    paste(names(checks)[vapply(checks, isTRUE, TRUE)], collapse = ","), "\n")
