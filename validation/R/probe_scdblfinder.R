# Step 3 planning (docs/PLAN.md Part D): two read-only probes of scDblFinder 1.24.10 and xgboost
# 3.2.0.1 as the workflow's scdblfinder.R calls them, on tier-T input objects. Not a reference run:
# its outputs inform D1 and D2 and are kept only under data/scdblfinder/probes/.
#
# P1, the code and the input:
#   - every function the tarballs define (third_party/src) against the installed namespace's
#     (formals and body, sources removed);
#   - which assay as.SingleCellExperiment(seurat) hands to scDblFinder (the default assay's counts
#     layer), and the RNA route as.SingleCellExperiment(seurat, assay = "RNA").
# P2, random numbers and threads: for each route, scDblFinder(sce, BPPARAM = SerialParam()) after
#   set.seed(12345), as the workflow calls it, with .Random.seed recorded at the entry and exit of the
#   functions on its path, the uniform draws between them counted, and xgboost's settings recorded
#   at each training call; then the same call with returnType = "table" for every column. The
#   workflow route's singlets are compared with the saved test reference's cells.
#
#   Rscript validation/R/probe_scdblfinder.R --input <input .rds> --saved <saved scdblfinder .rds>
#       --out <dir> [--routes sct,rna]

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(input = NULL, saved = NULL, out = NULL, routes = "sct,rna"))
routes <- strsplit(args$routes, ",", fixed = TRUE)[[1]]
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library("Seurat")
  library("scDblFinder")
})
root <- Sys.getenv("SCRUST_ROOT")

# P1a: installed functions against the tarballs -------------------------------------------------
same_as_tarball <- function(pkg, dir) {
  ns <- asNamespace(pkg)
  rows <- list()
  for (f in list.files(file.path(dir, "R"), pattern = "\\.R$", full.names = TRUE)) {
    exprs <- parse(f, keep.source = FALSE)
    for (e in exprs) {
      if (!(is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))))) next
      if (!is.name(e[[2]]) || !is.call(e[[3]]) || !identical(e[[3]][[1]], as.name("function"))) next
      name <- as.character(e[[2]])
      tar <- eval(e[[3]], envir = ns)
      inst <- if (exists(name, envir = ns, inherits = FALSE)) get(name, envir = ns) else NULL
      if (is.null(inst) || !is.function(inst)) {
        rows[[length(rows) + 1]] <- data.frame(package = pkg, file = basename(f), name = name,
                                               status = "not installed")
        next
      }
      if (inherits(inst, "functionWithTrace")) inst <- inst@original
      inst <- utils::removeSource(inst)
      ok <- identical(formals(tar), formals(inst)) && identical(body(tar), body(inst))
      rows[[length(rows) + 1]] <- data.frame(package = pkg, file = basename(f), name = name,
                                             status = if (ok) "identical" else "DIFFERENT")
    }
  }
  do.call(rbind, rows)
}
src <- file.path(root, "third_party", "src")
p1a <- rbind(same_as_tarball("scDblFinder", file.path(src, "scDblFinder-1.24.10")),
             same_as_tarball("xgboost", file.path(src, "xgboost-3.2.0.1")),
             same_as_tarball("BiocSingular", file.path(src, "BiocSingular-1.26.1")),
             same_as_tarball("scater", file.path(src, "scater-1.38.1")),
             same_as_tarball("scuttle", file.path(src, "scuttle-1.20.0")),
             same_as_tarball("irlba", file.path(src, "irlba-2.4.1")))
tsv_write(p1a, file.path(args$out, "p1_functions.tsv"))

# P1b: which assay scDblFinder is given ---------------------------------------------------------
seurat <- readRDS(args$input)
saved <- readRDS(args$saved)
make_sce <- function(route) {
  if (route == "sct") as.SingleCellExperiment(seurat) else as.SingleCellExperiment(seurat, assay = "RNA")
}
p1b <- list(input = args$input, default_assay = DefaultAssay(seurat), assays = Assays(seurat),
            n_cells = ncol(seurat))
for (route in c("sct", "rna")) {
  sce <- make_sce(route)
  assay <- if (route == "sct") DefaultAssay(seurat) else "RNA"
  layer <- as(LayerData(seurat, assay = assay, layer = "counts"), "CsparseMatrix")
  cnt <- as(SingleCellExperiment::counts(sce), "CsparseMatrix")
  p1b[[route]] <- list(main_exp = SingleCellExperiment::mainExpName(sce), dim = dim(cnt),
                       counts_identical_to_layer = isTRUE(all.equal(cnt, layer, tolerance = 0)) &&
                         identical(dimnames(cnt), dimnames(layer)),
                       all_integer = all(cnt@x == round(cnt@x)), nnz = length(cnt@x),
                       alt_exps = SingleCellExperiment::altExpNames(sce))
}

# P2: random-number checkpoints and xgboost's settings -----------------------------------------
draws_between <- function(a, b) {
  # Mersenne-Twister uniforms from state a to state b. Within a block of 624 the index (b[2]) moves;
  # the draw after the block's last regenerates the array.
  if (is.null(a) || is.null(b)) return(NA_real_)
  assign(".Random.seed", a, envir = globalenv())
  n <- 0
  for (i in seq_len(50000)) {
    st <- get(".Random.seed", envir = globalenv())
    if (identical(st[3:626], b[3:626]) && b[2] >= st[2]) return(n + b[2] - st[2])
    k <- 624 - st[2]
    if (k > 0) { stats::runif(k); n <- n + k }
    stats::runif(1); n <- n + 1
  }
  NA_real_
}
events <- NULL
xgb_calls <- NULL
mark <- function(fn, what) {
  events[[length(events) + 1]] <<- list(fn = fn, event = what, seed = rng_state())
}
traced <- list(
  list("scDblFinder", "scDblFinder"), list("bpstart", "scDblFinder"),
  list("getArtificialDoublets", "scDblFinder"), list("createDoublets", "scDblFinder"),
  list("cxds2", "scDblFinder"), list(".defaultProcessing", "scDblFinder"),
  list("irlba", "BiocSingular"), list(".evaluateKNN", "scDblFinder"),
  list(".scDblscore", "scDblFinder"), list(".xgbtrain", "scDblFinder"),
  list("xgb.cv", "scDblFinder"), list("generate.cv.folds", "xgboost"),
  list("xgboost", "scDblFinder"), list("doubletThresholding", "scDblFinder"))
for (t in traced) {
  fn <- t[[1]]
  ex <- if (fn == ".xgbtrain") bquote({
    # Never let the probe's own code fail inside .xgbtrain: scDblFinder's tryCatch would then keep
    # the previous score.
    .rec <- tryCatch({
      .f <- returnValue(NULL)
      .cfg <- if (is.null(.f)) NULL else tryCatch(xgboost::xgb.config(.f), error = function(e) NULL)
      if (is.character(.cfg)) .cfg <- jsonlite::fromJSON(.cfg)
      .gp <- .cfg$learner$generic_param
      .tp <- .cfg$learner$gradient_booster$tree_train_param
      .nr <- if (is.null(.f)) NA else tryCatch(xgboost::xgb.get.num.boosted.rounds(.f), error = function(e) NA)
      .g <- function(x) if (is.null(x)) NA else as.character(x)
      list(rows = NROW(d2), trained = !is.null(.f), nrounds = .nr,
           nthread = .g(.gp$nthread), seed = .g(.gp$seed), subsample = .g(.tp$subsample),
           max_depth = .g(.tp$max_depth), eta = .g(.tp$eta), tree_method = .g(.cfg$learner$gradient_booster$updater),
           base_score = .g(.cfg$learner$learner_model_param$base_score))
    }, error = function(e) list(rows = NA, trained = NA, error = conditionMessage(e)))
    xgb_calls[[length(xgb_calls) + 1]] <<- .rec
    mark(.(fn), "exit")
  }) else bquote(mark(.(fn), "exit"))
  ok <- tryCatch({
    suppressMessages(trace(fn, where = asNamespace(t[[2]]), print = FALSE,
                           tracer = bquote(mark(.(fn), "entry")), exit = ex))
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(ok)) message("could not trace ", fn, ": ", ok)
}

fmt_events <- function(ev) {
  rows <- lapply(seq_along(ev), function(i) {
    prev <- if (i == 1) NULL else ev[[i - 1]]$seed
    data.frame(i = i, fn = ev[[i]]$fn, event = ev[[i]]$event,
               mti = if (is.null(ev[[i]]$seed)) NA else ev[[i]]$seed[2],
               seed_digest = if (is.null(ev[[i]]$seed)) NA else digest::digest(ev[[i]]$seed, algo = "xxhash64"),
               draws_since_previous = if (i == 1) NA else draws_between(prev, ev[[i]]$seed))
  })
  do.call(rbind, rows)
}

p2 <- list()
for (route in routes) {
  sce <- make_sce(route)
  events <- list(); xgb_calls <- list()
  set.seed(12345)
  mark("start", "set.seed(12345)")
  t0 <- proc.time()[["elapsed"]]
  out <- scDblFinder::scDblFinder(sce, BPPARAM = BiocParallel::SerialParam())
  elapsed <- proc.time()[["elapsed"]] - t0
  ev <- fmt_events(events)
  tsv_write(ev, file.path(args$out, paste0("p2_rng_", route, ".tsv")))
  keys <- unique(unlist(lapply(xgb_calls, names)))
  xc <- do.call(rbind, lapply(xgb_calls, function(x) {
    as.data.frame(setNames(lapply(keys, function(k) {
      v <- x[[k]]
      if (is.null(v)) NA_character_ else paste(v, collapse = ",")
    }), keys))
  }))
  if (is.null(xc)) xc <- data.frame(rows = integer(0), trained = logical(0))
  tsv_write(xc, file.path(args$out, paste0("p2_xgb_", route, ".tsv")))
  cls <- as.character(SummarizedExperiment::colData(out)$scDblFinder.class)
  singlets <- colnames(out)[cls == "singlet"]
  cd <- as.data.frame(SummarizedExperiment::colData(out))
  keep <- grep("^scDblFinder\\.", colnames(cd), value = TRUE)
  tab <- data.frame(barcode = colnames(out), lapply(cd[keep], function(v) if (is.numeric(v)) fmt17(v) else as.character(v)),
                    check.names = FALSE)
  tsv_write(tab, file.path(args$out, paste0("p2_cells_", route, ".tsv")))

  # The same call, returning the whole table (artificial doublets included).
  set.seed(12345)
  d <- scDblFinder::scDblFinder(sce, BPPARAM = BiocParallel::SerialParam(), returnType = "table")
  dd <- as.data.frame(d)
  dd <- data.frame(name = rownames(dd), lapply(dd, function(v) if (is.numeric(v)) fmt17(v) else as.character(v)),
                   check.names = FALSE)
  tsv_write(dd, file.path(args$out, paste0("p2_table_", route, ".tsv")))
  same_calls <- identical(dd$class[dd$src == "real"], cls)

  p2[[route]] <- list(
    n_cells = ncol(sce), n_features_in = nrow(sce), elapsed_s = elapsed,
    n_doublets = sum(cls == "doublet"),
    threshold = fmt17(S4Vectors::metadata(out)$scDblFinder.threshold),
    n_selected_features = sum(SummarizedExperiment::rowData(out)$scDblFinder.selected),
    n_artificial = sum(dd$src == "artificial"),
    table_columns = colnames(d), table_calls_equal_workflow_call = same_calls,
    training_calls = nrow(xc), trained = sum(xc$trained == "TRUE", na.rm = TRUE),
    singlets_equal_saved = identical(sort(singlets), sort(colnames(saved))),
    n_saved = ncol(saved),
    saved_minus_run = length(setdiff(colnames(saved), singlets)),
    run_minus_saved = length(setdiff(singlets, colnames(saved))))
}

res <- list(p1_functions = list(n = nrow(p1a), table(p1a$status)), p1_input = p1b, p2 = p2,
            threads = list(slurm_cpus = Sys.getenv("SLURM_CPUS_PER_TASK"),
                           omp_num_threads = Sys.getenv("OMP_NUM_THREADS"),
                           detect_cores = parallel::detectCores(),
                           openblas = Sys.getenv("OPENBLAS_CORETYPE")),
            fingerprint = fingerprint(c("scDblFinder", "xgboost", "BiocParallel", "BiocSingular",
                                        "BiocNeighbors", "scater", "scuttle", "irlba", "Matrix",
                                        "Seurat", "SeuratObject", "SingleCellExperiment")))
res$p1_functions <- list(n = nrow(p1a), statuses = as.list(table(p1a$status)))
capture.output(str(res, max.level = 3), file = file.path(args$out, "probe_str.txt"))
jsonlite::write_json(res, file.path(args$out, "probe.json"), auto_unbox = TRUE, force = TRUE, pretty = TRUE, digits = NA)
cat("done\n")
