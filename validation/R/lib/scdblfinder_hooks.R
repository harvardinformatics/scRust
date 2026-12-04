# Stage dumps for instrumented_scdblfinder.R (docs/PLAN.md D4; stages Q1-Q8 of D5). Requires
# lib/io.R and lib/scdblfinder.R.
#
# Mechanism, as lib/doubletfinder_hooks.R: base R's trace() inserts passive hooks into the
# installed functions, in their namespaces (entry, exit through on.exit, or before one top-level
# statement), and also updates the copies other packages import. The hooks only read values and
# write files: they draw no random numbers, change no argument or local, and run no BLAS. They
# call xgboost only to dump models after their training has finished (xgb.dump, xgb.save.raw,
# xgb.config: const). The proof is in the outputs: the instrumented run's cells.tsv, table.tsv,
# selected_features.tsv and summary.json "result" (with a digest of the final .Random.seed)
# must equal the direct run's byte for byte. The hook on scDblFinder:::.xgbtrain also does the
# workflow's watch on the training calls (lib/scdblfinder.R), since a function holds one trace.
#
# Output, in <run>/stages/ (indices are 0-based; "cells" are the columns of e: the real cells in
# input order, then the artificial doublets):
#   rng.npy, rng.tsv            .Random.seed (int32, 626 per row) at each checkpoint of D2, labels
#   stages.json                 scalars per stage, hook call counts, the files written
#   q1_selected_rows.npy        selFeatures: rows of the input, in the selected order
#   q1_ks.npy                   .defaultKnnKs: the ks
#   q2_parents.npy              getArtificialDoublets: w, the parent cells (positions among the
#                               real cells); q2_libsizes.npy: ls of all real cells
#   q2_pairs.npy                createDoublets: dbl.idx (n x 2, positions among the parents),
#                               after the removal of self-pairs
#   q2_halved.npy               the halved doublets (wAd), in draw order
#   q2_doublets_{i,p,x}.npy     the artificial doublets' counts after rpois (dgCMatrix slots;
#                               level light: q2_doublets_sha256 in stages.json instead)
#   q3_cxds_*.npy               cxds2: the rows used (after the density filter and hvg), binThresh,
#                               ps, obs, S (500 x 500), the scores
#   q4_e_x.npy                  .defaultProcessing: the stored values of e as given to the PCA
#                               (normalised or raw; level light: digest only); q4_center.npy,
#                               irlba's centre; q4_irlba_{d,u,v}.npy; q4_pca.npy (cells x 20)
#   q5_knn_index.npy, q5_knn_distance.npy, q5_table.tsv   .evaluateKNN
#   q6_preds.npy, q6_preds_columns.txt    the training features of every row (dense, as.matrix)
#   q6_train<k>_*               per training call k = 1..3: excluded rows, labels, the boosters'
#                               parameters (as set, in order), folds (rows of
#                               the training set, 0-based, concatenated, with lengths), the CV
#                               evaluation per fold and round, the CV boosters' and the final
#                               model's dumps (text with stats, JSON, config), nrounds, best
#   q7_threshold<k>_*           doubletThresholding call k: the scores it was given, its result
#   q8_table.tsv                .scDblscore's returned table

.sdi <- new.env(parent = emptyenv())

sdi_init <- function(stage_dir, level, input_rows, input_cells) {
  dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
  .sdi$dir <- stage_dir
  .sdi$level <- match.arg(level, c("full", "light"))
  .sdi$input_rows <- input_rows
  .sdi$input_cells <- input_cells
  .sdi$rng <- list()
  .sdi$scalars <- list()
  .sdi$counts <- list()
  .sdi$files <- character()
  .sdi$train <- 0L
  .sdi$thr <- 0L
  .sdi$in_cv <- FALSE
  .sdi$cv_rows <- list()
  .sdi$preds_written <- FALSE
  invisible(TRUE)
}

sdi_count <- function(name) {
  .sdi$counts[[name]] <- (if (is.null(.sdi$counts[[name]])) 0L else .sdi$counts[[name]]) + 1L
}

sdi_rng <- function(label) {
  s <- rng_state()
  if (is.null(s)) s <- rep(NA_integer_, 626)
  .sdi$rng[[length(.sdi$rng) + 1]] <- list(label = label, seed = s)
}

sdi_scalar <- function(stage, ...) {
  l <- list(...)
  cur <- .sdi$scalars[[stage]]
  if (is.null(cur)) cur <- list()
  cur[names(l)] <- l
  .sdi$scalars[[stage]] <- cur
}

sdi_npy <- function(name, x, dtype = NULL) {
  if (is.logical(x)) storage.mode(x) <- "integer"
  x <- unname(x)
  if (!is.null(dim(x))) dimnames(x) <- NULL
  npy_write(file.path(.sdi$dir, paste0(name, ".npy")), x, dtype)
  .sdi$files <- c(.sdi$files, paste0(name, ".npy"))
}

sdi_text <- function(name, lines) {
  writeLines(lines, file.path(.sdi$dir, name))
  .sdi$files <- c(.sdi$files, name)
}

sdi_tsv <- function(name, df) {
  tsv_write(df, file.path(.sdi$dir, name))
  .sdi$files <- c(.sdi$files, name)
}

# SHA-256 of the little-endian bytes of a numeric vector (doubles as f8, integers as i4).
sdi_bytes_sha256 <- function(x) {
  size <- if (is.integer(x)) 4L else 8L
  digest::digest(writeBin(if (is.integer(x)) x else as.double(x), raw(), size = size, endian = "little"),
                 algo = "sha256", serialize = FALSE)
}

# The frame that called the function whose frame is `env`: the first frame on the stack that is
# `env` is the function's own (later ones are the eval() frames that run the trace).
sdi_caller <- function(env) {
  fr <- sys.frames()
  i <- which(vapply(fr, identical, logical(1), env))
  if (!length(i)) stop("sdi: frame not on the stack")
  sys.frame(sys.parents()[i[1]])
}

sdi_idx0 <- function(i) as.integer(i) - 1L

sdi_table <- function(d) {
  d <- as.data.frame(d)
  data.frame(name = rownames(d), lapply(d, sdf_num_or_chr), check.names = FALSE, stringsAsFactors = FALSE)
}

# Hooks ---------------------------------------------------------------------------------------

sdi_scdbl_entry <- function(env) { sdi_count("scDblFinder"); sdi_rng("scDblFinder.entry") }
sdi_scdbl_exit <- function(env, rv) sdi_rng("scDblFinder.exit")

sdi_bpstart_entry <- function(env) sdi_rng("bpstart.entry")
sdi_bpstart_exit <- function(env, rv) sdi_rng("bpstart.exit")

sdi_ks_exit <- function(env, rv) {
  sdi_npy("q1_ks", as.double(rv))
  sdi_scalar("q1", n = env$n, ks = as.double(rv))
}

sdi_selfeatures_exit <- function(env, rv) {
  sdi_count("selFeatures")
  i <- match(rv, .sdi$input_rows)
  if (anyNA(i)) stop("sdi: selected feature not among the input rows")
  sdi_npy("q1_selected_rows", sdi_idx0(i))
  sdi_scalar("q1", n_selected = length(rv), n_rows_given = nrow(env$sce))
}

sdi_gad_entry <- function(env) { sdi_count("getArtificialDoublets"); sdi_rng("getArtificialDoublets.entry") }
sdi_gad_exit <- function(env, rv) {
  sdi_rng("getArtificialDoublets.exit")
  sdi_scalar("q2", n_requested = env$n, n_artificial = ncol(rv$counts))
}

# createDoublets entry: the parents (w, from getArtificialDoublets' frame) and the pairs.
sdi_cd_entry <- function(env) {
  sdi_count("createDoublets")
  sdi_rng("createDoublets.entry")
  pf <- sdi_caller(env)  # getArtificialDoublets, the caller of createDoublets
  if (!is.null(pf$w) && !is.null(pf$ls)) {
    sdi_npy("q2_parents", sdi_idx0(pf$w))
    sdi_npy("q2_libsizes", as.double(pf$ls))
    q <- stats::quantile(pf$ls, c(0.05, 0.95))
    sdi_scalar("q2", n_parents = length(pf$w), quantile_05 = fmt17(q[[1]]), quantile_95 = fmt17(q[[2]]),
               pairs_all = ncol(pf$x)^2 <= pf$n)
  }
  di <- as.matrix(env$dbl.idx)
  storage.mode(di) <- "integer"
  sdi_npy("q2_pairs", di - 1L)
  sdi_scalar("q2", n_pairs = nrow(di), halfSize = env$halfSize, resamp = env$resamp)
}

# The tracer of createDoublets runs at its first statement (entry) and before `if (resamp > 0)`.
sdi_cd_tracer <- function(env) {
  .sdi$cd_phase <- if (is.null(.sdi$cd_phase) || .sdi$cd_phase == 2L) 1L else 2L
  if (.sdi$cd_phase == 1L) sdi_cd_entry(env) else sdi_cd_step(env)
}

# Before `if (resamp > 0)`: the halved set, and the stream before rpois.
sdi_cd_step <- function(env) {
  sdi_rng("createDoublets.before_rpois")
  sdi_npy("q2_halved", sdi_idx0(env$wAd))
  x <- env$x
  sdi_scalar("q2", n_halved = length(env$wAd), prepois_nnz = length(x@x),
             prepois_x_sha256 = sdi_bytes_sha256(x@x))
}

sdi_cd_exit <- function(env, rv) {
  sdi_rng("createDoublets.exit")
  m <- rv
  sdi_scalar("q2", doublets_nnz = length(m@x), doublets_i_sha256 = sdi_bytes_sha256(m@i),
             doublets_p_sha256 = sdi_bytes_sha256(m@p), doublets_x_sha256 = sdi_bytes_sha256(m@x))
  if (.sdi$level == "full") {
    sdi_npy("q2_doublets_i", m@i)
    sdi_npy("q2_doublets_p", m@p)
    sdi_npy("q2_doublets_x", m@x)
  }
}

sdi_cxds_entry <- function(env) {
  sdi_count("cxds2")
  x <- env$x
  sdi_scalar("q3", e_dim = dim(x), e_nnz = length(x@x), e_x_sha256 = sdi_bytes_sha256(x@x),
             e_i_sha256 = sdi_bytes_sha256(x@i), e_p_sha256 = sdi_bytes_sha256(x@p),
             whichDbls_n = length(env$whichDbls))
}

sdi_cxds_exit <- function(env, rv) {
  sdi_scalar("q3", binThresh = as.double(env$binThresh),
             pNonZero_scalar = if (length(env$pNonZero) == 1) fmt17(env$pNonZero) else "per-row",
             nrow_used = NROW(env$x))
  if (!is.null(env$hvg)) sdi_npy("q3_cxds_hvg", sdi_idx0(env$hvg))
  if (!is.null(env$ps)) sdi_npy("q3_cxds_ps", as.double(env$ps))
  if (!is.null(env$obs)) sdi_npy("q3_cxds_obs", as.matrix(env$obs))
  if (!is.null(env$S)) sdi_npy("q3_cxds_S", as.matrix(env$S))
  sdi_npy("q3_cxds_score", as.double(rv))
}

sdi_proc_exit <- function(env, rv) {
  e <- env$e
  sdi_scalar("q4", doNorm = env$doNorm, e_nnz = length(e@x), e_x_sha256 = sdi_bytes_sha256(e@x))
  if (.sdi$level == "full") sdi_npy("q4_e_x", e@x)
  sdi_npy("q4_pca", unname(as.matrix(rv)))
}

sdi_irlba_entry <- function(env) {
  sdi_count("irlba")
  sdi_rng("irlba.entry")
  A <- env$A
  sdi_scalar("q4", irlba_A_class = class(A)[1], irlba_A_dim = dim(A), irlba_nv = env$nv,
             irlba_nu = if (is.null(env$nu)) NA else env$nu, irlba_work = env$work,
             irlba_center_given = !is.null(env$center), irlba_scale_given = !is.null(env$scale))
  if (!is.null(env$center)) sdi_npy("q4_center", as.double(env$center))
}

sdi_irlba_exit <- function(env, rv) {
  sdi_rng("irlba.exit")
  sdi_npy("q4_irlba_d", as.double(rv$d))
  sdi_npy("q4_irlba_u", rv$u)
  sdi_npy("q4_irlba_v", rv$v)
  sdi_scalar("q4", irlba_iter = rv$iter, irlba_mprod = rv$mprod)
}

sdi_knn_exit <- function(env, rv) {
  sdi_count(".evaluateKNN")
  knn <- rv$knn
  sdi_npy("q5_knn_index", sdi_idx0(knn$index))
  sdi_npy("q5_knn_distance", knn$distance)
  sdi_scalar("q5", k = as.double(env$k), md = fmt17(env$md),
             zero_distances_replaced = if (is.null(env$w)) NA else sum(env$w))
  sdi_tsv("q5_table.tsv", sdi_table(rv$d))
}

sdi_score_entry <- function(env) {
  sdi_count(".scDblscore")
  sdi_tsv("q6_input_table.tsv", sdi_table(env$d))
}

sdi_score_exit <- function(env, rv) {
  sdi_tsv("q8_table.tsv", sdi_table(rv))
  sdi_scalar("q8", threshold = fmt17(S4Vectors::metadata(rv)$scDblFinder.threshold))
}

# .xgbtrain: entry and exit of each training call (k = 1..iter). The training rows are
# preds[-w, ] in .scDblscore's frame.
sdi_train_entry <- function(env) {
  .sdi$train <- .sdi$train + 1L
  k <- .sdi$train
  sdi_rng(sprintf("xgbtrain%d.entry", k))
  pf <- sdi_caller(env)  # .scDblscore, the caller of .xgbtrain
  if (!.sdi$preds_written && !is.null(pf$preds)) {
    P <- as.matrix(pf$preds)
    sdi_npy("q6_preds", P)
    sdi_text("q6_preds_columns.txt", colnames(P))
    sdi_npy("q6_score_initial", as.double(pf$d$score))
    .sdi$preds_written <- TRUE
  }
  p <- sprintf("q6_train%d", k)
  w <- pf$w
  sdi_npy(paste0(p, "_excluded"), sdi_idx0(if (is.null(w)) integer(0) else w))
  y <- env$ctype
  y <- if (is.integer(y)) y else as.integer(as.logical(as.integer(y) - 1L))
  sdi_npy(paste0(p, "_labels"), y)
  d2 <- env$d2
  sdi_scalar(p, rows = NROW(d2), cols = NCOL(d2), excluded = length(w),
             d2_sha256 = sdi_bytes_sha256(as.double(as.matrix(d2))))
  .sdi$cv_rows <- list()
  .sdi$boosters <- 0L
  .sdi$booster_rows <- list()
}

sdi_train_exit <- function(env, rv) {
  k <- .sdi$train
  p <- sprintf("q6_train%d", k)
  sdi_rng(sprintf("xgbtrain%d.exit", k))
  # the workflow's watch (lib/scdblfinder.R)
  calls <- get(".scdblfinder_training_calls", envir = globalenv())
  calls$trained <- c(calls$trained, !is.null(rv))
  calls$rows <- c(calls$rows, NROW(env$d2))
  sdi_scalar(p, trained = !is.null(rv))
  if (length(.sdi$cv_rows)) sdi_tsv(paste0(p, "_cv_eval.tsv"), do.call(rbind, .sdi$cv_rows))
  if (length(.sdi$booster_rows)) sdi_tsv(paste0(p, "_boosters.tsv"), do.call(rbind, .sdi$booster_rows))
  res <- env$res
  if (!is.null(res)) {
    el <- as.data.frame(res$evaluation_log)
    sdi_tsv(paste0(p, "_cv_log.tsv"), el)
    sdi_scalar(p, cv_niter = res$niter, best = as.integer(env$best), nrounds = as.integer(env$nrounds),
               cv_params = res$params)
    f <- res$folds
    sdi_npy(paste0(p, "_folds"), sdi_idx0(unlist(f)))
    sdi_npy(paste0(p, "_fold_sizes"), lengths(f))
  }
  if (!is.null(rv)) {
    sdi_text(paste0(p, "_final_dump.txt"), xgboost::xgb.dump(rv, with_stats = TRUE))
    writeBin(xgboost::xgb.save.raw(rv, raw_format = "json"), file.path(.sdi$dir, paste0(p, "_final_model.json")))
    sdi_text(paste0(p, "_final_config.json"), as.character(jsonlite::toJSON(xgboost::xgb.config(rv), auto_unbox = TRUE, digits = NA)))
    sdi_scalar(p, final_rounds = xgboost::xgb.get.num.boosted.rounds(rv))
  }
}

# Each booster's creation: its parameters exactly as xgb.model.parameters<- passes them to
# XGBoosterSetParam, in order (the harness sets the same), and the number of cached DMatrices.
sdi_booster_entry <- function(env) {
  p <- as.list(env$params)
  nm <- gsub(".", "_", names(p), fixed = TRUE)
  val <- vapply(p, function(x) {
    if (is.vector(x) && length(x) == 1) as.character(x)[1] else as.character(jsonlite::toJSON(x, auto_unbox = TRUE))
  }, character(1))
  .sdi$boosters <- .sdi$boosters + 1L
  .sdi$booster_rows[[length(.sdi$booster_rows) + 1]] <- data.frame(
    booster = .sdi$boosters, in_cv = .sdi$in_cv, cache = length(env$cachelist),
    order = seq_along(nm), name = nm, value = unname(val), stringsAsFactors = FALSE)
}

sdi_cv_entry <- function(env) { .sdi$in_cv <- TRUE }
sdi_cv_exit <- function(env, rv) { .sdi$in_cv <- FALSE }

sdi_folds_entry <- function(env) sdi_rng(sprintf("xgbtrain%d.folds.entry", .sdi$train))
sdi_folds_exit <- function(env, rv) sdi_rng(sprintf("xgbtrain%d.folds.exit", .sdi$train))

# Per round, the evaluation of every CV fold, as R parsed it from xgboost's strings.
sdi_after_iter_entry <- function(env) {
  if (!.sdi$in_cv) return(invisible())
  m <- env$iter_feval
  if (is.null(m)) return(invisible())
  m <- as.matrix(m)
  rows <- lapply(seq_len(ncol(m)), function(j) {
    data.frame(iteration = as.integer(env$iteration), fold = j, metric = rownames(m), value = as.double(m[, j]),
               stringsAsFactors = FALSE)
  })
  .sdi$cv_rows[[length(.sdi$cv_rows) + 1]] <- do.call(rbind, rows)
}

# After the CV loop, before xgb.cv resets the boosters: each fold's model.
sdi_after_training_entry <- function(env) {
  if (!.sdi$in_cv) return(invisible())
  p <- sprintf("q6_train%d", .sdi$train)
  folds <- env$model
  for (j in seq_along(folds)) {
    b <- folds[[j]]$bst
    sdi_text(sprintf("%s_cv%d_dump.txt", p, j), xgboost::xgb.dump(b, with_stats = TRUE))
    writeBin(xgboost::xgb.save.raw(b, raw_format = "json"), file.path(.sdi$dir, sprintf("%s_cv%d_model.json", p, j)))
    sdi_text(sprintf("%s_cv%d_config.json", p, j),
             as.character(jsonlite::toJSON(xgboost::xgb.config(b), auto_unbox = TRUE, digits = NA)))
  }
}

sdi_thr_entry <- function(env) {
  .sdi$thr <- .sdi$thr + 1L
  k <- .sdi$thr
  p <- sprintf("q7_threshold%d", k)
  sdi_npy(paste0(p, "_score"), as.double(env$d$score))
  sdi_scalar(p, stringency = env$stringency, returnType = if (is.null(env$returnType)) "threshold" else env$returnType[1])
}

sdi_thr_exit <- function(env, rv) {
  p <- sprintf("q7_threshold%d", .sdi$thr)
  if (is.character(rv)) {
    sdi_npy(paste0(p, "_doublet"), rv == "doublet")
  } else {
    sdi_scalar(p, threshold = fmt17(rv))
  }
}

# Installation ---------------------------------------------------------------------------------

sdi_step <- function(f, pattern) {
  b <- as.list(body(f))
  hit <- which(vapply(b, function(e) any(grepl(pattern, deparse(e), fixed = TRUE)), logical(1)))
  hit <- hit[hit > 1]
  if (length(hit) != 1) stop("sdi: statement '", pattern, "' found ", length(hit), " times")
  hit
}

SDI_TRACED <- list(
  list("scDblFinder", "scDblFinder"), list(".defaultKnnKs", "scDblFinder"),
  list("selFeatures", "scDblFinder"), list("getArtificialDoublets", "scDblFinder"),
  list("createDoublets", "scDblFinder"), list("cxds2", "scDblFinder"),
  list(".defaultProcessing", "scDblFinder"), list("irlba", "irlba"),
  list(".evaluateKNN", "scDblFinder"), list(".scDblscore", "scDblFinder"),
  list(".xgbtrain", "scDblFinder"), list("xgb.cv", "xgboost"),
  list("generate.cv.folds", "xgboost"), list(".execute.cb.after.iter", "xgboost"),
  list(".execute.cb.after.training", "xgboost"), list("xgb.Booster", "xgboost"),
  list("doubletThresholding", "scDblFinder"),
  list("bpstart", "BiocParallel"))

sdi_install <- function() {
  q <- function(fun) bquote(.(as.name(fun))(environment()))
  qx <- function(fun) bquote(.(as.name(fun))(environment(), returnValue(NULL)))
  ns <- asNamespace
  tr <- function(what, pkg, tracer = NULL, exit = NULL, at = NULL) {
    a <- list(what, where = ns(pkg), print = FALSE)
    if (!is.null(tracer)) a$tracer <- tracer
    if (!is.null(exit)) a$exit <- exit
    if (!is.null(at)) a$at <- at
    suppressMessages(do.call(trace, a, quote = TRUE))
  }
  tr("scDblFinder", "scDblFinder", q("sdi_scdbl_entry"), qx("sdi_scdbl_exit"))
  tr(".defaultKnnKs", "scDblFinder", exit = qx("sdi_ks_exit"))
  tr("selFeatures", "scDblFinder", exit = qx("sdi_selfeatures_exit"))
  tr("getArtificialDoublets", "scDblFinder", q("sdi_gad_entry"), qx("sdi_gad_exit"))
  cd <- get("createDoublets", envir = ns("scDblFinder"))
  tr("createDoublets", "scDblFinder", exit = qx("sdi_cd_exit"),
     at = c(2L, sdi_step(cd, "if (resamp > 0)")),
     tracer = q("sdi_cd_tracer"))
  tr("cxds2", "scDblFinder", q("sdi_cxds_entry"), qx("sdi_cxds_exit"))
  tr(".defaultProcessing", "scDblFinder", exit = qx("sdi_proc_exit"))
  tr("irlba", "irlba", q("sdi_irlba_entry"), qx("sdi_irlba_exit"))
  tr(".evaluateKNN", "scDblFinder", exit = qx("sdi_knn_exit"))
  tr(".scDblscore", "scDblFinder", q("sdi_score_entry"), qx("sdi_score_exit"))
  tr(".xgbtrain", "scDblFinder", q("sdi_train_entry"), qx("sdi_train_exit"))
  tr("xgb.cv", "xgboost", q("sdi_cv_entry"), qx("sdi_cv_exit"))
  tr("generate.cv.folds", "xgboost", q("sdi_folds_entry"), qx("sdi_folds_exit"))
  tr(".execute.cb.after.iter", "xgboost", q("sdi_after_iter_entry"))
  tr(".execute.cb.after.training", "xgboost", q("sdi_after_training_entry"))
  tr("xgb.Booster", "xgboost", q("sdi_booster_entry"))
  tr("doubletThresholding", "scDblFinder", q("sdi_thr_entry"), qx("sdi_thr_exit"))
  tr("bpstart", "BiocParallel", q("sdi_bpstart_entry"), qx("sdi_bpstart_exit"))
  invisible(TRUE)
}

sdi_uninstall <- function() {
  for (t in SDI_TRACED) {
    if (t[[1]] == ".xgbtrain") next  # untraced by sdf_run after its check
    suppressMessages(untrace(t[[1]], where = asNamespace(t[[2]])))
  }
}

sdi_finish <- function() {
  labels <- vapply(.sdi$rng, `[[`, character(1), "label")
  seeds <- do.call(rbind, lapply(.sdi$rng, `[[`, "seed"))
  storage.mode(seeds) <- "integer"
  npy_write(file.path(.sdi$dir, "rng.npy"), seeds)
  tsv_write(data.frame(row = seq_along(labels) - 1L, label = labels,
                       mti = seeds[, 2], sha256 = apply(seeds, 1, sdf_digest)),
            file.path(.sdi$dir, "rng.tsv"))
  json_write(list(level = .sdi$level, scalars = .sdi$scalars, counts = .sdi$counts,
                  files = sort(unique(c(.sdi$files, "rng.npy", "rng.tsv")))),
             file.path(.sdi$dir, "stages.json"))
}
