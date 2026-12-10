# emptyDrops (DropletUtils 1.30.0) as the workflow's emptydrops.R calls it (docs/PLAN.md E1), and the
# plain-file layout of its results, shared by reference_emptydrops.R (direct runs) and
# instrumented_emptydrops.R (milestone M27). Requires lib/io.R and lib/clustering.R.
#
# Copied from the pipeline repo (scRNAseq-preprocessing, workflow/scripts/emptydrops.R at eafeafe, which
# made the rerun of 2026-12-03; unchanged since 9dbbf1e): the libraries it loads, its read10xCounts()
# and names, set.seed(WORKFLOW_SEED) and emptyDrops(counts(...)) with every default, the cut
# FDR < 0.001, logNormCounts(), as.Seurat(counts = "counts", data = "logcounts"), $Sample,
# RenameAssays(originalexp = "RNA"), percent.mt by the workflow's pattern (regression_utils.R
# add_percent_mt() with no mt_genes list: PercentageFeatureSet(pattern = "(?i)^mt-", assay = "RNA")),
# the chain (lib/clustering.R cl_chain, the same calls) and the 10x directory it writes (writeMM,
# writeLines, write.table, R.utils::gzip), verbatim.

ED_FDR <- 0.001          # the workflow's cut since pipeline 665b78d
ED_FDR_OTHER <- 0.01     # its cut before 665b78d (R5's second cut)
ED_MT_PATTERN <- "(?i)^mt-"
ED_PACKAGES <- c("DropletUtils", "edgeR", "dqrng", "beachmat", "BH", "scuttle", "scater", "BiocParallel",
                 "SingleCellExperiment", "SummarizedExperiment", "DelayedArray", "SparseArray", "S4Arrays",
                 "MatrixGenerics", "Matrix", "Rcpp", "R.utils")

ed_setup <- function() {
  suppressPackageStartupMessages({
    library("Seurat")
    library("DropletUtils")
    library("scater")
    library("glmGamPoi")
    library("Matrix")
    library("R.utils")
  })
  options(future.globals.maxSize = 16 * 1024^3)
  # DropletUtils attaches SummarizedExperiment, whose Assays() masks SeuratObject's; lib/clustering.R's
  # cl_write_object() means SeuratObject's (the assays' names).
  assign("Assays", SeuratObject::Assays, envir = globalenv())
}

# The workflow's read: read10xCounts(raw), barcodes as column names, make.unique(Symbol) as row names.
ed_read_raw <- function(raw) {
  sce <- read10xCounts(raw)
  colnames(sce) <- sce$Barcode
  rownames(sce) <- make.unique(rowData(sce)$Symbol)
  sce
}

# Runs `expr`, capturing what it prints and its messages and warnings (still raised as conditions).
ed_capture <- function(expr) {
  msgs <- character()
  warns <- character()
  printed <- utils::capture.output(
    value <- withCallingHandlers(expr,
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }))
  list(value = value, printed = printed, messages = msgs, warnings = warns)
}

ed_rng_digest <- function() {
  s <- rng_state()
  if (is.null(s)) return("none")
  digest::digest(paste(s, collapse = ","), algo = "sha256", serialize = FALSE)
}

# The call as the workflow makes it: set.seed(12345) and emptyDrops(counts(sce)), then the cut. Also
# records R's stream before and after, and checks the number of uniforms drawn: the state after the
# call must equal set.seed(12345) followed by `expect_uniforms` draws of runif() (E2: 60,000).
ed_call <- function(sce, expect_uniforms = 60000L) {
  set.seed(WORKFLOW_SEED)
  rng_before <- ed_rng_digest()
  t0 <- proc.time()[["elapsed"]]
  cap <- ed_capture(emptyDrops(counts(sce)))
  elapsed <- proc.time()[["elapsed"]] - t0
  after <- rng_state()
  rng_after <- ed_rng_digest()
  set.seed(WORKFLOW_SEED)
  invisible(stats::runif(expect_uniforms))
  uniforms_match <- identical(rng_state(), after)
  assign(".Random.seed", after, envir = globalenv())  # the stream as the call left it
  out <- cap$value
  is.cell <- !is.na(out$FDR) & out$FDR < ED_FDR
  list(out = out, is.cell = is.cell, elapsed_s = elapsed, printed = cap$printed, messages = cap$messages,
       warnings = cap$warnings, rng_before_sha256 = rng_before, rng_after_sha256 = rng_after,
       rng_after = after, rng_after_is_uniforms = uniforms_match, expect_uniforms = expect_uniforms)
}

# barcodeRanks(m, lower = 100) as emptyDrops calls it for `retain` (its metadata: knee, inflection).
ed_barcode_ranks <- function(sce, lower) {
  br <- barcodeRanks(counts(sce), lower = lower)
  list(knee = metadata(br)$knee, inflection = metadata(br)$inflection, rank = br$rank, total = br$total)
}

# The genes emptyDrops keeps (rowSums > 0 over all barcodes), as indices into the raw features.
ed_kept_genes <- function(sce) which(Matrix::rowSums(counts(sce)) != 0)

# The workflow's 10x directory of the called cells (emptydrops.R, "convert emptyDrops-filtered object to
# 10x matrix data structure"), verbatim but for the paths.
ed_write_cells_as_workflow <- function(droputil_filtered, matrix_outdir) {
  cm <- counts(droputil_filtered)
  if (!inherits(cm, "dgCMatrix")) {
    cm <- as(cm, "dgCMatrix")
  }
  matrix_barcodes <- colnames(droputil_filtered)
  matrix_feature_ids <- as.character(rowData(droputil_filtered)$ID)
  matrix_feature_names <- as.character(rowData(droputil_filtered)$Symbol)
  dir.create(matrix_outdir, showWarnings = FALSE, recursive = TRUE)
  writeMM(cm, file.path(matrix_outdir, "matrix.mtx"))
  writeLines(matrix_barcodes, file.path(matrix_outdir, "barcodes.tsv"))
  feature_df <- data.frame(
    id   = matrix_feature_ids,
    name = matrix_feature_names,
    feature_type = "Gene Expression"
  )
  write.table(
    feature_df,
    file.path(matrix_outdir, "features.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = FALSE,
    row.names = FALSE
  )
  R.utils::gzip(file.path(matrix_outdir, "matrix.mtx"), overwrite = TRUE)
  R.utils::gzip(file.path(matrix_outdir, "barcodes.tsv"), overwrite = TRUE)
  R.utils::gzip(file.path(matrix_outdir, "features.tsv"), overwrite = TRUE)
  list(n_cells = ncol(cm), nnz = length(cm@x), class = class(counts(droputil_filtered))[1])
}

# Writes emptyDrops' results:
#   emptydrops.tsv.gz  one row per barcode in input order: barcode, Total, LogProb, PValue, Limited, FDR
#                      (doubles %.17g, NA for untested barcodes; Total and Limited as integers/TRUE/FALSE)
#   ambient.tsv        the metadata's ambient proportions: index (1-based, into the raw features), id,
#                      symbol, name (the row name, make.unique of the symbol), proportion
#   cells_fdr<cut>.txt the called barcodes at the default cut and at the other cut
#   emptydrops.json    the metadata (lower, niters, alpha, retain), barcodeRanks' knee and inflection, the
#                      counts, the R stream's digests, what the call printed
ed_write_results <- function(call, br, sce, outdir) {
  out <- call$out
  md <- metadata(out)
  if (!identical(rownames(out), colnames(sce))) stop("emptyDrops' rows are not the barcodes")
  tab <- data.frame(barcode = rownames(out), Total = as.integer(out$Total), LogProb = out$LogProb,
                    PValue = out$PValue, Limited = out$Limited, FDR = out$FDR, stringsAsFactors = FALSE)
  if (!is.integer(out$Total)) stop("Total is not an integer column")
  lim <- ifelse(is.na(tab$Limited), "NA", ifelse(tab$Limited, "TRUE", "FALSE"))
  lines <- paste(tab$barcode, tab$Total, fmt17(tab$LogProb), fmt17(tab$PValue), lim, fmt17(tab$FDR), sep = "\t")
  gz_lines(c("barcode\tTotal\tLogProb\tPValue\tLimited\tFDR", lines), file.path(outdir, "emptydrops.tsv.gz"))
  kept <- ed_kept_genes(sce)
  amb <- md$ambient
  if (length(amb) != length(kept)) stop("the ambient proportions are not one per kept gene")
  if (!is.null(names(amb)) && !identical(names(amb), rownames(sce)[kept])) stop("the ambient proportions' names are not the kept genes")
  rd <- rowData(sce)
  tsv_write(data.frame(index = kept, id = rd$ID[kept], symbol = rd$Symbol[kept], name = rownames(sce)[kept],
                       proportion = unname(amb), stringsAsFactors = FALSE),
            file.path(outdir, "ambient.tsv"))
  cells <- rownames(out)[call$is.cell]
  other <- !is.na(out$FDR) & out$FDR < ED_FDR_OTHER
  writeLines(cells, file.path(outdir, "cells_fdr0.001.txt"))
  writeLines(rownames(out)[other], file.path(outdir, "cells_fdr0.01.txt"))
  tested <- !is.na(out$PValue)
  res <- list(
    n_barcodes = nrow(out), n_features = nrow(sce), n_kept_genes = length(kept),
    n_tested = sum(tested), n_limited = sum(out$Limited, na.rm = TRUE),
    n_retained = sum(out$Total >= md$retain), n_cells = length(cells), n_cells_fdr0.01 = sum(other),
    fdr = ED_FDR, fdr_other = ED_FDR_OTHER,
    metadata = list(lower = md$lower, niters = md$niters, alpha = fmt17(md$alpha), retain = md$retain,
                    retain_17g = fmt17(md$retain), names = I(as.character(names(md))),
                    ambient_named = !is.null(names(amb))),
    knee = br$knee, inflection = br$inflection, knee_17g = fmt17(br$knee), inflection_17g = fmt17(br$inflection),
    retain_is_knee = identical(md$retain, br$knee),
    total_max = max(out$Total), sum_ambient = sum(amb),
    rng = list(seed = WORKFLOW_SEED, before_sha256 = call$rng_before_sha256, after_sha256 = call$rng_after_sha256,
               after_is_set_seed_then_uniforms = call$rng_after_is_uniforms, uniforms = call$expect_uniforms),
    printed = I(call$printed), messages = I(call$messages), warnings = I(call$warnings),
    emptydrops_elapsed_s = call$elapsed_s)
  npy_write(file.path(outdir, "rng_after.npy"), call$rng_after)
  res
}

# The workflow's object from the called cells (emptydrops.R): logNormCounts, as.Seurat, $Sample,
# RenameAssays, percent.mt. Returns the object and its scuttle normalisation.
ed_make_object <- function(droputil_filtered, sample_id) {
  droputil_filtered <- logNormCounts(droputil_filtered)
  seurat_droputil_filtered <- as.Seurat(droputil_filtered, counts = "counts", data = "logcounts")
  seurat_droputil_filtered$Sample <- sample_id
  seurat_droputil_filtered <- RenameAssays(seurat_droputil_filtered, originalexp = "RNA")
  seurat_droputil_filtered[["percent.mt"]] <- PercentageFeatureSet(seurat_droputil_filtered, pattern = ED_MT_PATTERN,
                                                                   assay = "RNA")
  list(seurat = seurat_droputil_filtered, size_factors = sizeFactors(droputil_filtered),
       logcounts = logcounts(droputil_filtered))
}

# The saved object's own normalisation and metadata (option A, E3): the RNA data layer and every
# metadata column, written from an object (direct run or saved .rds) in one layout:
#   normalised/data.mtx.gz       the RNA data layer (scuttle's logcounts), entries as stored, %.17g; NOT counts
#   normalised/features.tsv.gz, normalised/cells.tsv.gz
#   metadata_all.tsv             barcode and every meta.data column in order (doubles %.17g; factors as labels)
#   metadata_all.json            the columns' classes and the factors' levels
ed_write_object_extras <- function(seu, dir, software) {
  dir.create(file.path(dir, "normalised"), recursive = TRUE, showWarnings = FALSE)
  dat <- LayerData(seu, assay = "RNA", layer = "data")
  if (!inherits(dat, "dgCMatrix")) dat <- as(dat, "dgCMatrix")
  mtx_write_plain(dat, file.path(dir, "normalised", "data.mtx.gz"),
                  c(sprintf("metadata_json: {\"software_version\": \"%s\", \"format_version\": 2}", software),
                    "RNA assay, data layer: scuttle logNormCounts() log2 normalised values, NOT counts."))
  gz_lines(rownames(dat), file.path(dir, "normalised", "features.tsv.gz"))
  gz_lines(colnames(dat), file.path(dir, "normalised", "cells.tsv.gz"))
  md <- seu@meta.data
  tab <- data.frame(barcode = rownames(md), stringsAsFactors = FALSE)
  classes <- list()
  levels_ <- list()
  for (col in colnames(md)) {
    v <- md[[col]]
    classes[[col]] <- class(v)[1]
    if (is.factor(v)) { levels_[[col]] <- I(levels(v)); v <- as.character(v) }
    tab[[col]] <- v
  }
  tsv_write(tab, file.path(dir, "metadata_all.tsv"))
  counts <- LayerData(seu, assay = "RNA", layer = "counts")
  json_write(list(columns = I(colnames(md)), classes = classes, levels = levels_,
                  data_nnz = length(dat@x), data_x_sha256 = raw_sha256(dat@x),
                  data_same_pattern_as_counts = identical(dat@i, counts@i) && identical(dat@p, counts@p),
                  rna_assay_class = class(seu[["RNA"]])[1]),
             file.path(dir, "metadata_all.json"))
}

ed_run_info <- function(args, kind) {
  list(kind = kind, raw = args$raw, sample = args$sample, outdir = args$out,
       start_time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
       slurm_job_id = Sys.getenv("SLURM_JOB_ID"), profile = Sys.getenv("SCRUST_PROFILE"),
       fingerprint = fingerprint(packages = unique(c(ED_PACKAGES, CL_PACKAGES))))
}
