# SoupX (1.6.2) as the workflow's soupx.R calls it (docs/PLAN.md G1), and the plain-file layout of its results,
# shared by reference_soupx.R (direct runs) and instrumented_soupx.R (milestone M41). Requires lib/io.R,
# lib/clustering.R and lib/decontx.R (dx_capture, dx_feature_lines, dx_write_10x).
#
# The calls follow the pipeline repo's workflow/scripts/soupx.R at eafeafe (which made the rerun of 2026-12-03):
# the libraries it loads, Read10X of the filtered and raw matrices, readRDS of the base object, SoupChannel(tod,
# toc, is10X = TRUE), `soup_channel$tod <- raw`, the base object's Idents and UMAP, setClusters, setDR,
# set.seed(WORKFLOW_SEED), autoEstCont with the script's fallback to forceAccept = TRUE on any error,
# adjustCounts(roundToInt = TRUE), CreateSeuratObject, percent.mt by the workflow's pattern (regression_utils.R
# add_percent_mt() with no mt_genes list: the rerun's samplesheet has none) and the chain (lib/clustering.R
# cl_chain, the same calls). SoupX's own code is not copied here (it is GPL-2-only, A6): it is called, and
# instrumented_soupx.R reads its functions' frames with trace().

SX_MT_PATTERN <- "(?i)^mt-"
SX_PACKAGES <- c("SoupX", "Matrix", "Seurat", "SeuratObject")

sx_setup <- function() {
  suppressPackageStartupMessages({
    library("Seurat")
    library("glmGamPoi")
    library("SoupX")
    library("Matrix")
  })
  options(future.globals.maxSize = 16 * 1024^3)
}

sx_rng_digest <- function() {
  s <- rng_state()
  if (is.null(s)) return("none")
  digest::digest(paste(s, collapse = ","), algo = "sha256", serialize = FALSE)
}

# The script's inputs, as soupx.R builds them, up to setDR. Also the facts the port's reading must reproduce:
# the soup barcodes (0 < total < 100) and their total, and R's stream (nothing between the preamble's
# set_workflow_seed and autoEstCont may draw: the probe).
sx_inputs <- function(filtered, raw, base) {
  rng_preamble <- sx_rng_digest()
  filtered_matrix <- Seurat::Read10X(filtered)
  raw_matrix <- Seurat::Read10X(raw)
  seurat_base <- readRDS(base)
  n_drop <- Matrix::colSums(raw_matrix)
  w <- which(n_drop > 0 & n_drop < 100)
  facts <- list(filtered_features = nrow(filtered_matrix), filtered_cells = ncol(filtered_matrix),
                filtered_nnz = length(filtered_matrix@x), raw_barcodes = ncol(raw_matrix),
                raw_nnz = length(raw_matrix@x),
                raw_rownames_are_filtered = identical(rownames(raw_matrix), rownames(filtered_matrix)),
                soup_barcodes = length(w), soup_total = fmt17(sum(raw_matrix[, w])),
                soup_cells_among = sum(colnames(raw_matrix)[w] %in% colnames(filtered_matrix)))
  soup_channel <- SoupX::SoupChannel(tod = raw_matrix, toc = filtered_matrix, is10X = TRUE)
  facts$tod_dropped_by_estimateSoup <- is.null(soup_channel$tod)
  soup_channel$tod <- raw
  soup_clusters <- as.factor(Idents(seurat_base))
  soup_umap <- Seurat::Embeddings(seurat_base, "umap")
  facts$base_cells <- length(soup_clusters)
  facts$base_levels <- I(levels(soup_clusters))
  facts$base_order_is_filtered <- identical(names(soup_clusters), colnames(filtered_matrix))
  rm(seurat_base, raw_matrix)
  invisible(gc())
  soup_channel <- SoupX::setClusters(soup_channel, clusters = soup_clusters)
  soup_channel <- setDR(soup_channel, DR = soup_umap)
  facts$rng_unchanged_by_inputs <- identical(rng_preamble, sx_rng_digest())
  list(sc = soup_channel, features = dx_feature_lines(filtered), cells = colnames(filtered_matrix),
       facts = facts)
}

# The call as the workflow makes it: set.seed, autoEstCont with the script's fallback, adjustCounts. Also the
# unrounded counts (roundToInt = FALSE), computed between autoEstCont and the rounded call: it draws nothing
# (checked), so the rounded call starts from the stream the workflow's did.
#   `aec_args`: extra arguments to both autoEstCont attempts (M41's forceAccept run: contaminationRange).
#   `clusters`: "given" (the workflow) or "none" (adjustCounts(clusters = FALSE): the cell-level subtraction,
#              the original's path without clusters; autoEstCont still uses the clusters).
# The plot autoEstCont draws (doPlot = TRUE) goes to <plot>.
sx_call <- function(inp, aec_args = list(), clusters = "given", plot = NULL) {
  if (!is.null(plot)) grDevices::pdf(plot)
  set.seed(WORKFLOW_SEED)
  d_seed <- sx_rng_digest()
  t0 <- proc.time()[["elapsed"]]
  first_error <- NULL
  cap <- dx_capture(tryCatch(
    do.call(autoEstCont, c(list(inp$sc), aec_args)),
    error = function(e) {
      first_error <<- conditionMessage(e)
      message("autoEstCont failed (", conditionMessage(e), "); retrying with forceAccept = TRUE.")
      do.call(autoEstCont, c(list(inp$sc), aec_args, list(forceAccept = TRUE)))
    }))
  if (!is.null(plot)) grDevices::dev.off()
  sc <- cap$value
  t_aec <- proc.time()[["elapsed"]] - t0
  d_after_aec <- sx_rng_digest()
  adj_clusters <- if (identical(clusters, "none")) FALSE else NULL
  unrounded <- dx_capture(adjustCounts(sc, clusters = adj_clusters, roundToInt = FALSE))
  d_after_unrounded <- sx_rng_digest()
  t1 <- proc.time()[["elapsed"]]
  rounded <- dx_capture(adjustCounts(sc, clusters = adj_clusters, roundToInt = TRUE))
  t_adj <- proc.time()[["elapsed"]] - t1
  list(sc = sc, unrounded = unrounded$value, rounded = rounded$value, clusters = clusters,
       first_error = first_error, force_accept_used = !is.null(first_error),
       aec = list(printed = cap$printed, messages = cap$messages, warnings = cap$warnings),
       adjust = list(messages = rounded$messages, warnings = rounded$warnings,
                     unrounded_messages = unrounded$messages, unrounded_warnings = unrounded$warnings),
       elapsed_s = list(autoEstCont = t_aec, adjustCounts = t_adj),
       rng = list(seed = WORKFLOW_SEED, after_set_seed_sha256 = d_seed,
                  autoEstCont_draws_nothing = identical(d_seed, d_after_aec),
                  unrounded_draws_nothing = identical(d_seed, d_after_unrounded),
                  after_rounding_sha256 = sx_rng_digest()))
}

sx_num <- function(df) {
  for (n in names(df)) if (is.double(df[[n]])) df[[n]] <- fmt17(df[[n]])
  df
}

# The stored pattern of a result against the input's (explicit zeros, fractional entries): the probe.
sx_pattern <- function(m, toc) {
  m <- as(m, "CsparseMatrix")
  x <- m@x
  list(class = class(m)[1], nnz = length(x), input_nnz = length(toc@x),
       same_pattern_as_input = identical(m@i, toc@i) && identical(m@p, toc@p),
       explicit_zeros = sum(x == 0), fractional = sum(x != floor(x)), negative = sum(x < 0),
       x_sha256 = raw_sha256(x))
}

# Writes SoupX's results and both count directories:
#   soup_profile.tsv     id, symbol, est, counts (one row per feature, the input's order)
#   markers.tsv          fit$markersUsed (quickMarkers' table as autoEstCont keeps it, in its order)
#   estimates.tsv        fit$dd (one row per marker and cluster)
#   posterior.tsv        rho (the grid), posterior, prior
#   metadata.tsv         barcode, nUMIs, clusters, rho
#   corrected_unrounded/ adjustCounts(roundToInt = FALSE) (10x layout, the input's feature lines, %.17g, "real")
#   corrected/           adjustCounts(roundToInt = TRUE): the workflow's corrected_counts (integers)
# Returns the facts for summary.json.
sx_write_results <- function(call, inp, outdir, software) {
  sc <- call$sc
  fit <- sc$fit
  f <- do.call(rbind, strsplit(inp$features, "\t", fixed = TRUE))
  sp <- sc$soupProfile
  if (!identical(rownames(sp), rownames(sc$toc))) stop("soup profile rows are not toc's")
  tsv_write(data.frame(id = f[, 1], symbol = f[, 2], est = fmt17(sp$est), counts = fmt17(sp$counts),
                       stringsAsFactors = FALSE), file.path(outdir, "soup_profile.tsv"))
  tsv_write(sx_num(fit$markersUsed), file.path(outdir, "markers.tsv"))
  tsv_write(sx_num(fit$dd), file.path(outdir, "estimates.tsv"))
  probes <- seq(0, 1, .001)
  v2 <- (fit$priorRhoStdDev / fit$priorRho)**2
  k <- 1 + v2**-2 / 2 * (1 + sqrt(1 + 4 * v2))
  theta <- fit$priorRho / (k - 1)
  tsv_write(data.frame(rho = fmt17(probes), posterior = fmt17(fit$posterior),
                       prior = fmt17(dgamma(probes, k, scale = theta))), file.path(outdir, "posterior.tsv"))
  md <- sc$metaData
  tsv_write(data.frame(barcode = rownames(md), nUMIs = fmt17(md$nUMIs), clusters = md$clusters,
                       rho = fmt17(md$rho), stringsAsFactors = FALSE), file.path(outdir, "metadata.tsv"))
  toc <- sc$toc
  un <- as(call$unrounded, "CsparseMatrix")
  ro <- as(call$rounded, "CsparseMatrix")
  for (m in list(un, ro)) {
    if (!identical(colnames(m), colnames(toc)) || !identical(rownames(m), rownames(toc))) {
      stop("adjustCounts' dimnames are not toc's")
    }
  }
  un_field <- dx_write_10x(un, file.path(outdir, "corrected_unrounded"), inp$features, software)
  ro_field <- dx_write_10x(ro, file.path(outdir, "corrected"), inp$features, software)
  list(
    inputs = inp$facts,
    n_cells = ncol(toc), n_features = nrow(toc), n_clusters = length(unique(md$clusters)),
    rho_est = fmt17(fit$rhoEst), rho_fwhm = I(fmt17(fit$rhoFWHM)), rho_set = I(fmt17(unique(md$rho))),
    markers_used = nrow(fit$markersUsed), estimates = nrow(fit$dd), estimates_used = sum(fit$dd$useEst),
    prior = list(rho = fmt17(fit$priorRho), sd = fmt17(fit$priorRhoStdDev), k = fmt17(k), theta = fmt17(theta)),
    force_accept_used = call$force_accept_used, first_error = call$first_error, clusters_mode = call$clusters,
    soup = list(barcodes = inp$facts$soup_barcodes, total = fmt17(sum(sp$counts))),
    unrounded = c(sx_pattern(un, toc), list(field = un_field)),
    rounded = c(sx_pattern(ro, toc), list(field = ro_field, sum = fmt17(sum(ro@x)))),
    rounded_minus_floor = sum(ro@x - floor(un@x)),
    collate = Sys.getlocale("LC_COLLATE"),
    rng = call$rng, aec_printed = I(call$aec$printed), aec_messages = I(call$aec$messages),
    aec_warnings = I(call$aec$warnings), adjust_messages = I(call$adjust$messages),
    adjust_warnings = I(call$adjust$warnings), elapsed_s = call$elapsed_s,
    fit_names = I(names(fit)), sc_names = I(names(sc)), metadata_columns = I(colnames(md)))
}

# The workflow's object from the corrected counts: CreateSeuratObject and percent.mt (the script's order).
sx_make_object <- function(counts) {
  seurat_soupx <- CreateSeuratObject(counts = counts)
  seurat_soupx[["percent.mt"]] <- PercentageFeatureSet(seurat_soupx, pattern = SX_MT_PATTERN, assay = "RNA")
  seurat_soupx
}

sx_run_info <- function(args, kind) {
  list(kind = kind, run = args$run, filtered = args$filtered, raw = args$raw, base = args$base, outdir = args$out,
       start_time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), collate = Sys.getlocale("LC_COLLATE"),
       ctype = Sys.getlocale("LC_CTYPE"), slurm_job_id = Sys.getenv("SLURM_JOB_ID"),
       profile = Sys.getenv("SCRUST_PROFILE"),
       fingerprint = fingerprint(packages = unique(c(SX_PACKAGES, CL_PACKAGES))))
}
