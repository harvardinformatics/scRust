# decontX (1.8.0) as the workflow's decontx.R calls it (docs/PLAN.md F1), and the plain-file layout of its
# results, shared by reference_decontx.R (direct runs) and instrumented_decontx.R (milestone M33). Requires
# lib/io.R and lib/clustering.R.
#
# Copied from the pipeline repo (scRNAseq-preprocessing, workflow/scripts/decontx.R at eafeafe, which made the
# rerun of 2026-12-03; its decontX call unchanged since 9b45ee7): the libraries it loads, Read10X of the filtered
# and raw matrices, the base object's Idents intersected with the filtered barcodes, the background as the raw
# matrix's rows in the filtered matrix's order, z_use, set.seed(WORKFLOW_SEED) and decontX(x, z, background,
# seed, verbose = FALSE) with every other default, drop0(round()) and the cells left with no counts,
# CreateSeuratObject, percent.mt by the workflow's pattern (regression_utils.R add_percent_mt() with no mt_genes
# list: PercentageFeatureSet(pattern = "(?i)^mt-", assay = "RNA"); the rerun's samplesheet has no mt_genes
# column) and the chain (lib/clustering.R cl_chain, the same calls), verbatim but for the paths.

DX_MT_PATTERN <- "(?i)^mt-"
DX_PACKAGES <- c("decontX", "MCMCprecision", "withr", "plyr", "scater", "scuttle", "uwot", "irlba", "RcppAnnoy",
                 "FNN", "RSpectra", "dbscan", "DelayedArray", "DelayedMatrixStats", "MatrixGenerics",
                 "SingleCellExperiment", "Matrix", "Rcpp", "RcppEigen")

dx_setup <- function() {
  suppressPackageStartupMessages({
    library("Seurat")
    library("glmGamPoi")
    library("decontX")
    library("Matrix")
  })
  options(future.globals.maxSize = 16 * 1024^3)
  # As decontx.R: harmless, decontX's C++ never uses RcppParallel (F1).
  try(RcppParallel::setThreadOptions(numThreads = 1L), silent = TRUE)
}

# Runs `expr`, capturing what it prints and its messages and warnings (still raised as conditions).
dx_capture <- function(expr) {
  msgs <- character()
  warns <- character()
  printed <- utils::capture.output(
    value <- withCallingHandlers(expr,
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }))
  list(value = value, printed = printed, messages = msgs, warnings = warns)
}

dx_rng_digest <- function() {
  s <- rng_state()
  if (is.null(s)) return("none")
  digest::digest(paste(s, collapse = ","), algo = "sha256", serialize = FALSE)
}

# The lines of a 10x directory's features file, as written (the port writes these lines back).
dx_feature_lines <- function(dir) {
  f <- file.path(dir, "features.tsv.gz")
  if (!file.exists(f)) f <- file.path(dir, "genes.tsv")
  con <- if (grepl("\\.gz$", f)) gzfile(f, "r") else file(f, "r")
  on.exit(close(con))
  readLines(con)
}

# The script's inputs, as decontx.R builds them. `base` is the base object's .rds, read as the script reads it.
dx_inputs <- function(filtered, raw, base) {
  filtered_matrix <- Seurat::Read10X(filtered)
  seurat_base <- readRDS(base)
  base_clusters <- as.factor(Idents(seurat_base))
  common <- intersect(colnames(filtered_matrix), names(base_clusters))
  if (length(common) == 0) {
    stop("decontx: no barcodes shared between the filtered matrix and the base Seurat object")
  }
  decon_counts <- filtered_matrix[, common, drop = FALSE]
  z <- droplevels(base_clusters[common])
  facts <- list(
    filtered_features = nrow(filtered_matrix), filtered_cells = ncol(filtered_matrix),
    filtered_nnz = length(filtered_matrix@x), base_cells = length(base_clusters),
    base_levels = I(levels(base_clusters)), common = length(common),
    common_is_filtered = identical(common, colnames(filtered_matrix)),
    base_barcodes_are_filtered = identical(sort(names(base_clusters)), sort(colnames(filtered_matrix))),
    base_order_is_filtered = identical(names(base_clusters), colnames(filtered_matrix)),
    z_levels = I(levels(z)), n_clusters = nlevels(z))
  rm(seurat_base, filtered_matrix)
  invisible(gc())
  raw_matrix <- Seurat::Read10X(raw)
  facts$raw_features <- nrow(raw_matrix)
  facts$raw_barcodes <- ncol(raw_matrix)
  facts$raw_rownames_are_filtered <- identical(rownames(raw_matrix), rownames(decon_counts))
  background <- raw_matrix[rownames(decon_counts), , drop = FALSE]
  rm(raw_matrix)
  invisible(gc())
  facts$background_barcodes_in_cells <- sum(colnames(background) %in% colnames(decon_counts))
  z_use <- if (nlevels(z) >= 2) as.integer(z) else NULL
  list(decon_counts = decon_counts, z = z, z_use = z_use, background = background,
       features = dx_feature_lines(filtered), facts = facts)
}

# The call as the workflow makes it. `own = TRUE` passes z = NULL (decontX's own clustering; M38's references).
# Records R's stream before and after: with_seed restores it, so after the call it must be set.seed(12345)'s.
#
# `background = FALSE` passes background = NULL, decontX's own default (M35): decontX then estimates eta from the
# other clusters (estimate_eta = TRUE). The workflow always passes the raw matrix; these runs are references of the
# original tool alone, for scrust decontx without --raw.
#
# `dbscan_eps` (M38) passes decontX's dbscanEps; NULL leaves its default (1). A tiny value makes every cell DBSCAN's
# noise, so decontX falls back to kmeans (the references of its kmeans path).
dx_call <- function(inp, own = FALSE, background = TRUE, dbscan_eps = NULL) {
  z_use <- if (own) NULL else inp$z_use
  bg <- if (background) inp$background else NULL
  set.seed(WORKFLOW_SEED)
  before <- rng_state()
  t0 <- proc.time()[["elapsed"]]
  cap <- if (is.null(dbscan_eps)) {
    dx_capture(decontX(x = inp$decon_counts, z = z_use, background = bg, seed = WORKFLOW_SEED, verbose = FALSE))
  } else {
    dx_capture(decontX(x = inp$decon_counts, z = z_use, background = bg, seed = WORKFLOW_SEED, verbose = FALSE,
                       dbscanEps = dbscan_eps))
  }
  elapsed <- proc.time()[["elapsed"]] - t0
  after <- rng_state()
  list(res = cap$value, z_given = !is.null(z_use), background = background, elapsed_s = elapsed, printed = cap$printed,
       messages = cap$messages, warnings = cap$warnings,
       rng = list(seed = WORKFLOW_SEED, before_sha256 = digest::digest(paste(before, collapse = ","), algo = "sha256",
                                                                       serialize = FALSE),
                  after_sha256 = dx_rng_digest(), after_is_set_seed = identical(before, after)))
}

# The workflow's rounding: drop0(round()) and the cells left with no counts. Also the probes on round()'s
# ties (R's round(x) at digits 0 is nearbyint: ties to even) and on the stored pattern.
dx_round <- function(counts) {
  rounded <- Matrix::drop0(round(counts))
  nonempty_cells <- Matrix::colSums(rounded) > 0
  x <- counts@x
  fl <- floor(x)
  d <- x - fl
  even <- ifelse(d < 0.5, fl, ifelse(d > 0.5, fl + 1, ifelse(fl %% 2 == 0, fl, fl + 1)))
  probes <- list(n_halves = sum(d == 0.5), round_is_ties_to_even = identical(round(x), even),
                 half_away_differs = sum(d == 0.5 & (fl %% 2 == 1)))
  list(counts = rounded[, nonempty_cells, drop = FALSE], dropped = colnames(counts)[!nonempty_cells],
       nonempty = nonempty_cells, probes = probes)
}

# A 10x directory with the input's feature lines (mtx_write_10x, then the features file replaced).
dx_write_10x <- function(m, dir, feature_lines, software) {
  if (!inherits(m, "dgCMatrix")) m <- as(m, "dgCMatrix")
  if (length(feature_lines) != nrow(m)) stop("feature lines are not one per row")
  field <- mtx_write_10x(m, dir, software = software)
  gz_lines(feature_lines, file.path(dir, "features.tsv.gz"))
  gz_lines(rownames(m), file.path(dir, "rownames.txt.gz"))
  field
}

dx_mat_tsv <- function(m, feature_lines, path) {
  f <- do.call(rbind, strsplit(feature_lines, "\t", fixed = TRUE))
  tab <- data.frame(id = f[, 1], symbol = f[, 2], stringsAsFactors = FALSE)
  for (k in seq_len(ncol(m))) tab[[as.character(k)]] <- fmt17(m[, k])
  con <- gzfile(path, "w")
  writeLines(c(paste(names(tab), collapse = "\t"), do.call(paste, c(tab, sep = "\t"))), con)
  close(con)
}

# Writes decontX's results and the workflow's rounded counts:
#   contamination.tsv          one row per input cell: barcode, contamination, decontX_clusters, theta, dropped,
#                              base_cluster (the base object's level given as z, NA for z = NULL)
#   phi.tsv.gz, eta.tsv.gz     G x K: id, symbol, then the K columns (doubles %.17g)
#   umap.tsv                   barcode, DecontX_UMAP_1, DecontX_UMAP_2 (%.17g)
#   loglik.txt                 the log-likelihoods (%.17g), one per line
#   decontaminated_unrounded/  decontXcounts (10x layout, the input's feature lines, %.17g, MTX field "real")
#   decontaminated/            drop0(round(decontXcounts)) without the cells left with no counts (integers)
# Returns the facts for summary.json.
dx_write_results <- function(call, inp, outdir, software) {
  res <- call$res
  est <- res$estimates$all_cells
  cells <- colnames(inp$decon_counts)
  dc <- res$decontXcounts
  if (!identical(colnames(dc), cells) || !identical(rownames(dc), rownames(inp$decon_counts))) {
    stop("decontXcounts' dimnames are not the input's")
  }
  rd <- dx_round(dc)
  tab <- data.frame(barcode = cells, contamination = fmt17(res$contamination), decontX_clusters = as.integer(res$z),
                    theta = fmt17(est$theta), dropped = ifelse(rd$nonempty, "FALSE", "TRUE"),
                    base_cluster = if (call$z_given) as.character(inp$z) else NA, stringsAsFactors = FALSE)
  tsv_write(tab, file.path(outdir, "contamination.tsv"))
  dx_mat_tsv(est$phi, inp$features, file.path(outdir, "phi.tsv.gz"))
  dx_mat_tsv(est$eta, inp$features, file.path(outdir, "eta.tsv.gz"))
  um <- est$UMAP
  tsv_write(data.frame(barcode = rownames(um), DecontX_UMAP_1 = fmt17(um[, 1]), DecontX_UMAP_2 = fmt17(um[, 2]),
                       stringsAsFactors = FALSE), file.path(outdir, "umap.tsv"))
  writeLines(fmt17(est$logLikelihood), file.path(outdir, "loglik.txt"))
  unrounded_field <- dx_write_10x(dc, file.path(outdir, "decontaminated_unrounded"), inp$features, software)
  rounded_field <- dx_write_10x(rd$counts, file.path(outdir, "decontaminated"), inp$features, software)
  x <- inp$decon_counts
  list(
    inputs = inp$facts,
    n_cells = length(cells), n_features = nrow(dc), K = ncol(est$phi), z_given = call$z_given,
    iteration = est$iteration, delta = I(fmt17(est$delta)), n_loglik = length(est$logLikelihood),
    loglik_last = fmt17(tail(est$logLikelihood, 1)),
    contamination_mean = fmt17(mean(res$contamination)),
    background = if (isTRUE(call$background))
      list(barcodes = ncol(inp$background) - inp$facts$background_barcodes_in_cells,
           total = fmt17(sum(Matrix::colSums(inp$background)[!(colnames(inp$background) %in% cells)])))
    else NULL,
    decontxcounts = list(class = class(dc)[1], nnz = length(dc@x), input_nnz = length(x@x),
                         same_pattern_as_input = identical(dc@i, x@i) && identical(dc@p, x@p),
                         explicit_zeros = sum(dc@x == 0), field = unrounded_field,
                         x_sha256 = raw_sha256(dc@x)),
    rounded = list(n_cells = ncol(rd$counts), nnz = length(rd$counts@x), field = rounded_field,
                   dropped = length(rd$dropped), probes = rd$probes),
    dropped_barcodes = I(rd$dropped),
    estimates_names = I(names(est)), result_names = I(names(res)),
    run_params = list(maxIter = res$runParams$maxIter, delta = I(res$runParams$delta),
                      estimateDelta = res$runParams$estimateDelta, convergence = res$runParams$convergence,
                      varGenes = res$runParams$varGenes, dbscanEps = res$runParams$dbscanEps),
    rng = call$rng, printed = I(call$printed), messages = I(call$messages), warnings = I(call$warnings),
    decontx_elapsed_s = call$elapsed_s)
}

# The workflow's object from the rounded counts: CreateSeuratObject and percent.mt (the script's order).
dx_make_object <- function(counts) {
  seurat_decontx <- CreateSeuratObject(counts = counts)
  seurat_decontx[["percent.mt"]] <- PercentageFeatureSet(seurat_decontx, pattern = DX_MT_PATTERN, assay = "RNA")
  seurat_decontx
}

dx_run_info <- function(args, kind) {
  list(kind = kind, run = args$run, filtered = args$filtered, raw = args$raw, base = args$base, outdir = args$out,
       start_time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
       slurm_job_id = Sys.getenv("SLURM_JOB_ID"), profile = Sys.getenv("SCRUST_PROFILE"),
       fingerprint = fingerprint(packages = unique(c(DX_PACKAGES, CL_PACKAGES))))
}
