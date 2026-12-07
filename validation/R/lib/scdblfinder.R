# scDblFinder exactly as the fixed workflow calls it (docs/PLAN.md D1, the RNA route), shared by
# reference_scdblfinder.R (direct run) and instrumented_scdblfinder.R. Requires lib/io.R and
# lib/doubletfinder.R (df_args).
#
# The call is copied from the pipeline's workflow/scripts/scdblfinder.R (fixed, RNA route): the
# packages loaded in the same order, the same option, as.SingleCellExperiment(seurat, assay = "RNA"),
# the watch on scDblFinder:::.xgbtrain (a passive trace(exit = ) that records whether each training
# call returned a model), set.seed(12345) and scDblFinder(sce, BPPARAM = SerialParam()). What the
# workflow does afterwards (keeping singlets, percent.mt, Seurat re-processing) is not part of the
# tool and is not run. The same call is then repeated with returnType = "table", after the same
# set.seed(12345), for the whole table (artificial doublets included).

WORKFLOW_SEED <- 12345L

sdf_setup <- function() {
  suppressPackageStartupMessages({
    library("Seurat")
    library("scDblFinder")
  })
  options(future.globals.maxSize = 16 * 1024^3)
}

# The SingleCellExperiment scDblFinder is given.
# - An export directory (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz: the RNA assay's counts
#   layer exactly as stored, made by export_doubletfinder.R): the identical dgCMatrix, wrapped as
#   SingleCellExperiment(list(counts = m)). On this path scDblFinder reads only counts(sce), its
#   dimnames and the column count (D1); the equivalence with the workflow's object is checked on
#   tier T (scdblfinder_input_check.R and the .rds route below).
# - A path ending in .rds: the workflow's input object, through the workflow's own conversion,
#   as.SingleCellExperiment(seurat, assay = "RNA").
# route = "rna": the fixed workflow's call (as.SingleCellExperiment(seurat, assay = "RNA")).
# route = "sct": the call before the fix (workflow at ea053fa: as.SingleCellExperiment(seurat), so the
# default assay, SCT, whose counts are SCTransform's corrected counts); .rds inputs only.
sdf_load_input <- function(input, route = "rna") {
  if (!route %in% c("rna", "sct")) stop("route must be rna or sct, not ", route)
  if (grepl("\\.rds$", input)) {
    seu <- readRDS(input)
    sce <- if (route == "sct") as.SingleCellExperiment(seu) else as.SingleCellExperiment(seu, assay = "RNA")
    rm(seu)
    return(list(sce = sce, source = "rds", route = route))
  }
  if (route != "rna") stop("the SCT route reads the input .rds, not an export")
  counts <- mtx_read_10x(input)
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  if (!identical(SingleCellExperiment::counts(sce), counts)) stop("SingleCellExperiment() changed the counts")
  list(sce = sce, source = "export", route = route)
}

# The workflow's watch on the training calls (workflow/scripts/scdblfinder.R), unchanged in effect.
sdf_watch_training <- function() {
  ns <- asNamespace("scDblFinder")
  training_data <- as.name(names(formals(get(".xgbtrain", envir = ns)))[1])
  calls <- new.env(parent = emptyenv())
  calls$trained <- logical(0)
  calls$rows <- integer(0)
  assign(".scdblfinder_training_calls", calls, envir = globalenv())
  invisible(suppressMessages(trace(".xgbtrain", where = ns, print = FALSE, exit = bquote({
    .calls <- get(".scdblfinder_training_calls", envir = globalenv())
    .calls$trained <- c(.calls$trained, !is.null(returnValue(NULL)))
    .calls$rows <- c(.calls$rows, NROW(.(training_data)))
  }))))
  calls
}

# The workflow's check after the call: stop if a non-empty training call failed or none trained.
sdf_check_training <- function(calls) {
  n_calls <- length(calls$trained)
  n_trained <- sum(calls$trained)
  failed_with_data <- sum(!calls$trained & calls$rows > 0L)
  if (n_trained == 0L || failed_with_data > 0L) {
    stop(sprintf("scDblFinder's training failed: %d of %d calls returned no model, %d on a non-empty set",
                 n_calls - n_trained, n_calls, failed_with_data))
  }
  list(calls = n_calls, trained = n_trained, rows = calls$rows, trained_each = calls$trained)
}

# Runs `expr` and records every message and warning, in order, without changing what runs.
sdf_capture <- function(expr, log) {
  withCallingHandlers(expr,
    message = function(m) {
      log$lines <- c(log$lines, paste0("message\t", sub("\n$", "", conditionMessage(m))))
    },
    warning = function(w) {
      log$lines <- c(log$lines, paste0("warning\t", gsub("\n", " ", conditionMessage(w))))
    })
}

sdf_digest <- function(x) digest::digest(paste(x, collapse = ","), algo = "sha256", serialize = FALSE)

# The workflow's call and the table call. `hooks` (instrumented run): functions called before
# and after the workflow's call, to switch its stage dumps on and off.
sdf_run <- function(sce, hooks = NULL) {
  phase <- list()
  t0 <- proc.time()[["elapsed"]]
  mark <- function(name, t_start) {
    phase[[name]] <<- list(elapsed_s = proc.time()[["elapsed"]] - t_start,
                           peak_rss_kib = peak_rss_kib(),
                           cpu_s = sum(proc.time()[c("user.self", "sys.self")]))
  }
  rss_before <- peak_rss_kib()
  log <- new.env()
  log$lines <- character()

  training_calls <- sdf_watch_training()
  if (!is.null(hooks)) hooks$before()
  set.seed(WORKFLOW_SEED)
  t1 <- proc.time()[["elapsed"]]
  out <- sdf_capture(scDblFinder(sce, BPPARAM = BiocParallel::SerialParam()), log)
  mark("scDblFinder", t1)
  rng_workflow <- rng_state()
  if (!is.null(hooks)) hooks$after()
  training <- sdf_check_training(training_calls)
  invisible(suppressMessages(untrace(".xgbtrain", where = asNamespace("scDblFinder"))))
  messages_workflow <- log$lines

  log$lines <- character()
  set.seed(WORKFLOW_SEED)
  t2 <- proc.time()[["elapsed"]]
  tab <- sdf_capture(scDblFinder(sce, BPPARAM = BiocParallel::SerialParam(), returnType = "table"), log)
  mark("scDblFinder_table", t2)
  rng_table <- rng_state()
  messages_table <- log$lines

  list(out = out, tab = tab, training = training, phases = phase, rss_before_kib = rss_before,
       messages_workflow = messages_workflow, messages_table = messages_table,
       rng_workflow = rng_workflow, rng_table = rng_table)
}

sdf_num_or_chr <- function(v) {
  if (is.factor(v)) return(as.character(v))
  if (is.logical(v)) return(v)
  if (is.numeric(v)) return(as.double(v))
  as.character(v)
}

# Writes the outputs (D3's list, as plain files):
#   cells.tsv              barcode, then every scDblFinder.* column the call adds, in input order
#   table.tsv              returnType = "table": every row (real cells, then artificial doublets)
#   selected_features.tsv  feature, scDblFinder.selected (rowData), in input order
#   messages.tsv           the messages and warnings of the workflow's call, in order
#   messages_table.tsv     those of the table call
#   summary.json           "result" (deterministic: equal between runs that agree) and "run"
sdf_write_outputs <- function(res, sce, outdir, run_info) {
  out <- res$out
  cd <- as.data.frame(SummarizedExperiment::colData(out))
  keep <- grep("^scDblFinder\\.", colnames(cd), value = TRUE)
  cells <- data.frame(barcode = colnames(out), lapply(cd[keep], sdf_num_or_chr),
                      check.names = FALSE, stringsAsFactors = FALSE)
  tsv_write(cells, file.path(outdir, "cells.tsv"))

  tab <- res$tab
  td <- as.data.frame(tab)
  table_df <- data.frame(name = rownames(td), lapply(td, sdf_num_or_chr),
                         check.names = FALSE, stringsAsFactors = FALSE)
  tsv_write(table_df, file.path(outdir, "table.tsv"))

  rd <- SummarizedExperiment::rowData(out)
  sel <- data.frame(feature = rownames(out), scDblFinder.selected = rd$scDblFinder.selected,
                    check.names = FALSE, stringsAsFactors = FALSE)
  tsv_write(sel, file.path(outdir, "selected_features.tsv"))
  writeLines(res$messages_workflow, file.path(outdir, "messages.tsv"))
  writeLines(res$messages_table, file.path(outdir, "messages_table.tsv"))

  cls <- as.character(cd$scDblFinder.class)
  th <- S4Vectors::metadata(out)$scDblFinder.threshold
  th_tab <- S4Vectors::metadata(tab)$scDblFinder.threshold
  excl <- as.integer(sub("^message\titer=[0-9]+, ([0-9]+) cells excluded from training\\.$", "\\1",
                         grep("cells excluded from training", res$messages_workflow, value = TRUE)))
  real <- td$src == "real"
  result <- list(
    route = if (is.null(run_info$route)) "rna" else run_info$route,
    n_cells = ncol(sce),
    n_features_in = nrow(sce),
    seed = WORKFLOW_SEED,
    n_selected_features = sum(rd$scDblFinder.selected),
    n_artificial = sum(td$src == "artificial"),
    exclusions_per_round = excl,
    training_calls = res$training$calls,
    training_rows = res$training$rows,
    training_trained = res$training$trained_each,
    threshold = fmt17(th),
    threshold_3 = round(th, 3),
    n_doublets = sum(cls == "doublet"),
    n_singlets = sum(cls == "singlet"),
    class_levels = levels(cd$scDblFinder.class),
    table_columns = colnames(td),
    table_threshold_equal = identical(th, th_tab),
    table_calls_equal_workflow_call = identical(as.character(td$class[real]), cls) &&
      identical(rownames(td)[real], colnames(out)),
    table_scores_equal_workflow_call = identical(td$score[real], cd$scDblFinder.score),
    rng_end_workflow_sha256 = sdf_digest(res$rng_workflow),
    rng_end_table_sha256 = sdf_digest(res$rng_table),
    cells_tsv_sha256 = sha256_file(file.path(outdir, "cells.tsv")),
    table_tsv_sha256 = sha256_file(file.path(outdir, "table.tsv")),
    selected_features_tsv_sha256 = sha256_file(file.path(outdir, "selected_features.tsv"))
  )
  json_write(list(result = result,
                  run = c(run_info, list(phases = res$phases, rss_before_call_kib = res$rss_before_kib,
                                         peak_rss_kib = peak_rss_kib(),
                                         detect_cores = parallel::detectCores(),
                                         slurm_cpus = Sys.getenv("SLURM_CPUS_PER_TASK"),
                                         omp_num_threads = Sys.getenv("OMP_NUM_THREADS")))),
             file.path(outdir, "summary.json"))
  invisible(result)
}

SDF_PACKAGES <- c("scDblFinder", "xgboost", "BiocParallel", "BiocSingular", "BiocNeighbors",
                  "scater", "scuttle", "irlba", "Matrix", "SingleCellExperiment",
                  "SummarizedExperiment", "S4Vectors", "Seurat", "SeuratObject", "Rcpp")

sdf_run_info <- function(args, kind, input_source) {
  list(
    kind = kind,
    input = args$input,
    input_source = input_source,
    outdir = args$out,
    start_time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    slurm_job_id = Sys.getenv("SLURM_JOB_ID"),
    profile = Sys.getenv("SCRUST_PROFILE"),
    fingerprint = fingerprint(SDF_PACKAGES)
  )
}
