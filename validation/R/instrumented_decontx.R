# Instrumented reference run of decontX (1.8.0) as the workflow's decontx.R calls it (docs/PLAN.md F1, F2 and
# F4; milestone M33): the same call as reference_decontx.R, with recording wrappers put in the namespaces of
# decontX, MCMCprecision, scater, uwot and dbscan around the functions on its path, so every stage's inputs
# and outputs are dumped while the call itself runs unchanged; its results must equal the direct run's. No
# wrapper draws from or sets R's stream. Run it only through validation/slurm/m33_decontx.sbatch.
#
#   Rscript validation/R/instrumented_decontx.R --run <id> --filtered <10x dir> --raw <10x raw dir> \
#     --base <base .rds> --out <dir> [--z given|own] [--background raw|none] [--dbscan_eps <eps>]
#
# --background none passes background = NULL (M35): decontXEM then estimates eta, which x2_eta_* record.
#
# Outputs: decontX's results as reference_decontx.R writes them (no cluster/), and stages/:
#   x1_background.json            .checkBackground: the background's barcodes before and after, its total
#   x1_eta_tilda.npy              rowSums(background) + 1e-20, as .decontXoneBatch computes it (recomputed)
#   x1_labels.npy                 .processCellLabels' output: the renumbered labels (factor codes, int32)
#   x1_theta0.npy                 theta from rbeta, as decontXInitialize receives it
#   x1_rng_before_rbeta.npy       .Random.seed recomputed as with_seed(12345) leaves it (set.seed(12345))
#   x1_rng_after_rbeta.npy        .Random.seed when decontXInitialize is called (right after rbeta)
#   x1_phi0.npy, x1_eta0.npy      decontXInitialize's phi and eta (G x K)
#   x2_theta.npy                  the theta decontXEM returns, one column per iteration (nC x iterations)
#   x2_contamination.npy          the contamination decontXEM returns, one column per iteration
#   x2_delta.npy                  delta per iteration (2 x iterations)
#   x2_divergence.npy             max(abs(theta.previous - theta)) per iteration, as the loop computes it
#   x2_phi_<k>.npy                phi after iterations 1, 2, 3 and the last (G x K)
#   x2_phi_sha256.txt             sha256 of every iteration's phi (its doubles, little-endian, column-major)
#   x2_eta_<k>.npy, x2_eta_sha256.txt  the same for eta (M35; with --background raw, eta is the background's)
#   x2_fit_dirichlet.tsv          per call of fit_dirichlet: const, logx_mean, x_mean, x_squares, the start
#                                 (pmax(.01, alpha0)), dirichlet_fp's alpha, sum (doubles %.17g)
#   x2_loglik.tsv                 every decontXLogLik call: call index, value (%.17g; the first is llRound)
#   x3_native.json                calculateNativeMatrix: nnz, same pattern as the input
#   u0_rowvars.npy                scater's rowVars of the logcounts (DelayedArray), every gene
#   u0_top.npy                    the selected rows (1-based, in variance-rank order)
#   u1_rng_before_pca.npy         .Random.seed before uwot's pca_init (irlba's start draws from it)
#   u1_pca.npy                    pca_init's scores (n x 50)
#   u2_nn_idx.npy, u2_nn_dist.npy find_nn's neighbours (n x 15, 1-based) and distances
#   u3_fgraph.mtx.gz              fuzzy_simplicial_set's graph V (as stored)
#   u4_rng_before_init.npy        .Random.seed before spectral_init
#   u4_spectral.npy               spectral_init's coordinates (before scaling and jitter)
#   u4_init.npy                   the coordinates optimize_layout_r starts from (head_embedding, 2 x n)
#   u5_ab.json                    find_ab_params' a and b
#   u5_epochs_per_sample.npy      make_epochs_per_sample's output
#   u6_rng_before_sgd.npy         .Random.seed before optimize_layout_r (the PCG seeds draw from it)
#   u6_sgd.npy                    optimize_layout_r's output (2 x n, before the transpose and centring)
#   z_dbscan.tsv                  with --z own: each dbscan call's eps and labels (one column per call)
#   calls.json                    each wrapped function's calls, in order, with argument summaries

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))

args <- df_args(list(run = NULL, filtered = NULL, raw = NULL, base = NULL, out = NULL, z = "given",
                     background = "raw", dbscan_eps = "default"))
stopifnot(args$z %in% c("given", "own"), args$background %in% c("raw", "none"))
sdir <- file.path(args$out, "stages")
dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
dx_setup()
WORKFLOW_SEED <- set_workflow_seed()
info <- dx_run_info(args, "validation/R/instrumented_decontx.R")
software <- "scRust validation/R/instrumented_decontx.R"
t0 <- proc.time()[["elapsed"]]

calls <- list()
log_call <- function(.fn, ...) calls[[length(calls) + 1]] <<- c(list(fn = .fn), list(...))
wrap <- function(pkg, name, make) {
  ns <- asNamespace(pkg)
  f <- get(name, envir = ns)
  assignInNamespace(name, make(f), ns = pkg)
}
st <- function(name) file.path(sdir, name)
rng_npy <- function(name) npy_write(st(name), rng_state())

# decontX ------------------------------------------------------------------------------------------
wrap("decontX", ".checkBackground", function(f) function(x, background, bgBatch, logfile = NULL, verbose = FALSE) {
  r <- f(x = x, background = background, bgBatch = bgBatch, logfile = logfile, verbose = verbose)
  bg <- r$background
  json_write(list(barcodes_before = ncol(background), barcodes_after = ncol(bg), features = nrow(bg),
                  total = fmt17(sum(Matrix::colSums(bg))), class = class(bg)[1]), st("x1_background.json"))
  # .decontXoneBatch's profile: rowSums(countsBackground) + 1e-20 (Matrix's rowSums)
  npy_write(st("x1_eta_tilda.npy"), unname(Matrix::rowSums(methods::as(bg, "dgCMatrix")) + 1e-20))
  log_call(".checkBackground", barcodes_before = ncol(background), barcodes_after = ncol(bg))
  r
})
wrap("decontX", ".decontxInitializeZ", function(f) function(object, varGenes = 2000, dbscanEps = 1,
                                                            estimateCellTypes = TRUE, seed = 12345) {
  rng_before <- dx_rng_digest()
  r <- f(object = object, varGenes = varGenes, dbscanEps = dbscanEps, estimateCellTypes = estimateCellTypes,
         seed = seed)
  log_call(".decontxInitializeZ", varGenes = varGenes, dbscanEps = dbscanEps,
           estimateCellTypes = estimateCellTypes, seed = seed, rng_unchanged = identical(rng_before, dx_rng_digest()),
           z = if (is.null(r$z)) NULL else I(as.integer(table(r$z))))
  r
})
wrap("decontX", ".processCellLabels", function(f) function(z, numCells) {
  r <- f(z = z, numCells = numCells)
  npy_write(st("x1_labels.npy"), as.integer(r))
  log_call(".processCellLabels", K = nlevels(r), levels = I(levels(r)), input_class = class(z)[1])
  r
})
wrap("decontX", "decontXInitialize", function(f) function(counts, theta, z, pseudocount) {
  npy_write(st("x1_theta0.npy"), theta)
  rng_npy("x1_rng_after_rbeta.npy")
  after <- rng_state()
  # what with_seed(12345) left before rbeta, and rbeta's draws from it (recomputed, then the stream put back)
  set.seed(WORKFLOW_SEED)
  rng_npy("x1_rng_before_rbeta.npy")
  again <- stats::rbeta(length(theta), 10, 10)
  same_after <- identical(rng_state(), after)
  assign(".Random.seed", after, envir = globalenv())
  r <- f(counts = counts, theta = theta, z = z, pseudocount = pseudocount)
  npy_write(st("x1_phi0.npy"), r$phi)
  npy_write(st("x1_eta0.npy"), r$eta)
  log_call("decontXInitialize", n = length(theta), K = ncol(r$phi), theta_is_rbeta_after_set_seed = identical(again, theta),
           rng_after_is_rbeta_after_set_seed = same_after)
  r
})
ll <- character()
wrap("decontX", "decontXLogLik", function(f) function(counts, theta, eta, phi, z, pseudocount) {
  r <- f(counts = counts, theta = theta, eta = eta, phi = phi, z = z, pseudocount = pseudocount)
  ll <<- c(ll, fmt17(r))
  r
})
em <- list(theta = list(), contamination = list(), delta = list(), divergence = numeric(), phi_sha = character(),
           eta_sha = character())
last_phi <- NULL
last_eta <- NULL
wrap("decontX", "decontXEM", function(f) function(counts, counts_colsums, theta, estimate_eta, eta, phi, z,
                                                  estimate_delta, delta, pseudocount) {
  r <- f(counts = counts, counts_colsums = counts_colsums, theta = theta, estimate_eta = estimate_eta, eta = eta,
         phi = phi, z = z, estimate_delta = estimate_delta, delta = delta, pseudocount = pseudocount)
  k <- length(em$divergence) + 1L
  em$theta[[k]] <<- r$theta
  em$contamination[[k]] <<- r$contamination
  em$delta[[k]] <<- r$delta
  em$divergence[k] <<- max(abs(theta - r$theta))
  em$phi_sha[k] <<- raw_sha256(r$phi)
  em$eta_sha[k] <<- raw_sha256(r$eta)
  if (k <= 3) npy_write(st(sprintf("x2_phi_%d.npy", k)), r$phi)
  if (k <= 3) npy_write(st(sprintf("x2_eta_%d.npy", k)), r$eta)
  last_phi <<- r$phi
  last_eta <<- r$eta
  if (k == 1) log_call("decontXEM", estimate_eta = estimate_eta, estimate_delta = estimate_delta,
                       z_class = class(z)[1], colsums_class = class(counts_colsums)[1])
  r
})
wrap("decontX", "calculateNativeMatrix", function(f) function(counts, theta, eta, phi, z, pseudocount) {
  r <- f(counts = counts, theta = theta, eta = eta, phi = phi, z = z, pseudocount = pseudocount)
  json_write(list(nnz = length(r@x), input_nnz = length(counts@x), class = class(r)[1],
                  same_pattern_as_input = identical(r@i, counts@i) && identical(r@p, counts@p),
                  explicit_zeros = sum(r@x == 0), x_sha256 = raw_sha256(r@x)), st("x3_native.json"))
  r
})

# MCMCprecision -----------------------------------------------------------------------------------
fd <- list()
fp_out <- NULL
wrap("MCMCprecision", "dirichlet_fp", function(f) function(alpha, logx_mean, maxit = 1e5L, abstol = 1e-5) {
  r <- f(alpha, logx_mean, maxit = maxit, abstol = abstol)
  fp_out <<- list(start = alpha, out = r, maxit = maxit, abstol = abstol)
  r
})
wrap("MCMCprecision", "fit_dirichlet", function(f) function(x, const, maxit = 1e5, abstol = .1) {
  # the function's own steps before dirichlet_fp, recomputed for the record (no draws)
  x0 <- x
  cst <- NA_real_
  if (min(x0) == 0) {
    cst <- if (missing(const)) min(x0[x0 > 0]) * .01 else const
    x0 <- (x0 + cst) / (1 + 2 * cst)
  }
  x0 <- x0 / rowSums(x0)
  lm <- colMeans(log(x0))
  xm <- colMeans(x0)
  xs <- colMeans(x0^2)
  fp_out <<- NULL
  r <- if (missing(const)) f(x, maxit = maxit, abstol = abstol) else f(x, const, maxit = maxit, abstol = abstol)
  fd[[length(fd) + 1]] <<- c(cst, lm, xm, xs, fp_out$start, r$alpha, r$sum, length(fp_out$start))
  r
})

# scater, uwot, dbscan (decontX's UMAP, and its own clustering) ------------------------------------
wrap("scater", ".get_mat_for_reddim", function(f) function(x, subset_row, ntop, scale, get.var = FALSE) {
  rv <- MatrixGenerics::rowVars(DelayedArray::DelayedArray(x), useNames = TRUE)
  r <- f(x, subset_row = subset_row, ntop = ntop, scale = scale, get.var = get.var)
  npy_write(st("u0_rowvars.npy"), unname(rv))
  top <- match(colnames(r), rownames(x))
  npy_write(st("u0_top.npy"), as.integer(top))
  log_call(".get_mat_for_reddim", ntop = ntop, scale = scale, out_class = class(r)[1], out_dim = I(dim(r)),
           x_class = class(x)[1], top_is_order = identical(top, head(order(rv, decreasing = TRUE), ntop)),
           rowvars_method = class(DelayedArray::DelayedArray(x))[1])
  r
})
wrap("uwot", "pca_init", function(f) function(X, ...) {
  rng_npy("u1_rng_before_pca.npy")
  a <- list(...)
  r <- f(X, ...)
  npy_write(st("u1_pca.npy"), unname(as.matrix(r)))
  log_call("pca_init", X_class = class(X)[1], X_dim = I(dim(X)),
           args = lapply(a[vapply(a, function(v) is.atomic(v) && length(v) <= 2, logical(1))], function(v) v))
  r
})
wrap("uwot", "find_nn", function(f) function(X, k, ...) {
  a <- list(...)
  r <- f(X, k, ...)
  npy_write(st("u2_nn_idx.npy"), r$idx)
  npy_write(st("u2_nn_dist.npy"), r$dist)
  log_call("find_nn", k = k, n = nrow(X), dim = ncol(X),
           args = lapply(a[vapply(a, function(v) is.atomic(v) && length(v) <= 2, logical(1))], function(v) v),
           dist_class = typeof(r$dist))
  r
})
wrap("uwot", "fuzzy_simplicial_set", function(f) function(nn, ...) {
  r <- f(nn, ...)
  V <- if (is.list(r) && !is.null(r$matrix)) r$matrix else r
  mtx_write_plain(methods::as(V, "dgCMatrix"), st("u3_fgraph.mtx.gz"))
  log_call("fuzzy_simplicial_set", class = class(r)[1], nnz = length(V@x))
  r
})
wrap("uwot", "spectral_init", function(f) function(A, ...) {
  rng_npy("u4_rng_before_init.npy")
  r <- f(A, ...)
  if (!is.null(r)) npy_write(st("u4_spectral.npy"), unname(as.matrix(r)))
  log_call("spectral_init", null = is.null(r))
  r
})
wrap("uwot", "find_ab_params", function(f) function(spread = 1, min_dist = 0.001) {
  r <- f(spread = spread, min_dist = min_dist)
  json_write(list(spread = fmt17(spread), min_dist = fmt17(min_dist), a = fmt17(r[["a"]]), b = fmt17(r[["b"]])),
             st("u5_ab.json"))
  r
})
wrap("uwot", "make_epochs_per_sample", function(f) function(weights, n_epochs) {
  r <- f(weights, n_epochs)
  npy_write(st("u5_epochs_per_sample.npy"), as.double(r))
  log_call("make_epochs_per_sample", n_epochs = n_epochs, n = length(weights))
  r
})
wrap("uwot", "optimize_layout_r", function(f) function(head_embedding, ...) {
  rng_npy("u6_rng_before_sgd.npy")
  npy_write(st("u4_init.npy"), unname(head_embedding))
  a <- list(...)
  r <- f(head_embedding, ...)
  npy_write(st("u6_sgd.npy"), unname(r))
  log_call("optimize_layout_r", n_epochs = a$n_epochs, method = a$method, rng_type = a$rng_type,
           batch = a$batch, n_threads = a$n_threads, initial_alpha = a$initial_alpha,
           negative_sample_rate = a$negative_sample_rate, method_args = lapply(a$method_args, fmt17),
           head_class = typeof(head_embedding))
  r
})
db <- list()
wrap("dbscan", "dbscan", function(f) function(x, eps, ...) {
  r <- f(x, eps, ...)
  db[[length(db) + 1]] <<- list(eps = eps, cluster = r$cluster)
  r
})

# The call -----------------------------------------------------------------------------------------
inp <- dx_inputs(args$filtered, args$raw, args$base)
call <- dx_call(inp, own = identical(args$z, "own"), background = identical(args$background, "raw"),
                dbscan_eps = if (identical(args$dbscan_eps, "default")) NULL else as.numeric(args$dbscan_eps))
res <- dx_write_results(call, inp, args$out, software)

n_it <- length(em$divergence)
if (n_it > 0) {
  npy_write(st("x2_theta.npy"), do.call(cbind, em$theta))
  npy_write(st("x2_contamination.npy"), do.call(cbind, em$contamination))
  npy_write(st("x2_delta.npy"), do.call(cbind, em$delta))
  npy_write(st("x2_divergence.npy"), em$divergence)
  npy_write(st(sprintf("x2_phi_%d.npy", n_it)), last_phi)
  writeLines(em$phi_sha, st("x2_phi_sha256.txt"))
  npy_write(st(sprintf("x2_eta_%d.npy", n_it)), last_eta)
  writeLines(em$eta_sha, st("x2_eta_sha256.txt"))
}
if (length(fd)) {
  m <- do.call(rbind, fd)
  tab <- data.frame(call = seq_len(nrow(m)), const = fmt17(m[, 1]), logx_mean_1 = fmt17(m[, 2]),
                    logx_mean_2 = fmt17(m[, 3]), x_mean_1 = fmt17(m[, 4]), x_mean_2 = fmt17(m[, 5]),
                    x_squares_1 = fmt17(m[, 6]), x_squares_2 = fmt17(m[, 7]), start_1 = fmt17(m[, 8]),
                    start_2 = fmt17(m[, 9]), alpha_1 = fmt17(m[, 10]), alpha_2 = fmt17(m[, 11]),
                    sum = fmt17(m[, 12]), stringsAsFactors = FALSE)
  tsv_write(tab, st("x2_fit_dirichlet.tsv"))
}
tsv_write(data.frame(call = seq_along(ll), value = ll, stringsAsFactors = FALSE), st("x2_loglik.tsv"))
if (length(db)) {
  tab <- data.frame(barcode = colnames(inp$decon_counts), stringsAsFactors = FALSE)
  for (i in seq_along(db)) tab[[paste0("eps_", fmt17(db[[i]]$eps))]] <- db[[i]]$cluster
  tsv_write(tab, st("z_dbscan.tsv"))
}
json_write(calls, st("calls.json"))

# The stages' own checks against the result
est <- call$res$estimates$all_cells
checks <- list(
  iterations = n_it, iteration_returned = est$iteration,
  theta_last_is_returned = n_it > 0 && identical(em$theta[[n_it]], est$theta),
  contamination_last_is_returned = n_it > 0 && identical(unname(em$contamination[[n_it]]),
                                                         unname(call$res$contamination)),
  delta_last_is_returned = n_it > 0 && identical(em$delta[[n_it]], est$delta),
  phi_last_is_returned = identical(last_phi, est$phi),
  divergence_last_17g = if (n_it > 0) fmt17(em$divergence[n_it]) else NA,
  divergence_margin_17g = if (n_it > 0) fmt17(0.001 - em$divergence[n_it]) else NA,
  converged = n_it > 0 && em$divergence[n_it] < 0.001,
  loglik_calls = length(ll),
  loglik_returned_are_calls_2_on = identical(ll[-1], fmt17(est$logLikelihood)),
  fit_dirichlet_calls = length(fd),
  dbscan_calls = length(db),
  umap_is_sgd_centred = file.exists(st("u6_sgd.npy")) &&
    identical(unname(scale(t(npy_read(st("u6_sgd.npy"))), center = TRUE, scale = FALSE)[, 1:2]),
              unname(est$UMAP[, 1:2])))
res$checks <- checks
json_write(list(result = res, run = c(info, list(z = args$z, background = args$background, dbscan_eps = args$dbscan_eps, elapsed_s = proc.time()[["elapsed"]] - t0,
                                                 peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: %d iterations (margin %s), %d fit_dirichlet calls, %d loglik calls, peak RSS %s KiB, %.0f s\n",
            n_it, checks$divergence_margin_17g, length(fd), length(ll), peak_rss_kib(), proc.time()[["elapsed"]] - t0))
