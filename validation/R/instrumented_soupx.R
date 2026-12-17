# Instrumented run of SoupX (1.6.2) as the workflow's soupx.R calls it (docs/PLAN.md G4; milestone M41): the
# direct run's calls and outputs (lib/soupx.R), plus every stage's intermediates, read from SoupX's own
# functions with trace() (SoupX is GPL-2-only, A6: its code is called, not copied). Run it only through
# validation/slurm/m41_soupx.sbatch: it reads the base object's .rds.
#
#   Rscript validation/R/instrumented_soupx.R --run <id> --filtered <10x dir> --raw <10x raw dir> \
#     --base <base .rds> --out <dir> [--alloc full|digest]
#
# <out>/ as reference_soupx.R without cluster/, and <out>/stages/:
#   quickMarkers/      genes.txt (the rows of its tables: factor(rownames(toc))'s levels, in their order),
#                      clusters.txt (the columns), cl_counts.npy, n_obs.npy, tf.npy, ntf.npy, idf.npy, score.npy,
#                      qvals.npy, snd_best.npy (G x K, column-major), snd_best_name.tsv.gz, out.tsv.gz (its table)
#   autoEstCont/       soup_min.txt, targets.txt (the markers used, in order), ute.npy (markers x clusters, the
#                      non-expression flags), exp_cnts.npy, obs_cnts.npy, pp.npy, qq.npy, rhos.npy, rho_idx.npy,
#                      posterior.npy, prior.npy, window.txt (the grid's indices within contaminationRange),
#                      values.json (k, theta, rhoEst, rhoFWHM, the cluster sums' columns)
#   nonExpressing/     cnts.npy, exp.npy (markers x cells), p_ppois.npy, p_bh.npy (before and after BH, markers x
#                      cells), clust_min.npy (clusters x markers), flags.npy (cells x markers)
#   adjustCounts/      cluster_soup.npy is not written (sparse): cluster_corrected.mtx.gz (the inner call's
#                      result, genes x clusters, %.17g), cluster_meta.tsv (nUMIs, rho per cluster), soup_cells.mtx.gz
#                      (expandClusters' result: each cell's soup counts)
#   alloc.tsv.gz       one row per alloc() call, in call order: the caller, tgt, n, and the SHA-256 of bucketLims,
#                      ws and the result (raw_sha256 of the doubles); with --alloc full also alloc_full.tsv.gz
#                      (every call's vectors, %.17g, comma-separated)
#   collation.json     the outputs' digests under LC_COLLATE C and en_US.UTF-8 (the probe of G7)
# summary.json as the direct run's, with the stages' facts.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "clustering.R"))
source(file.path(here, "lib", "decontx.R"))
source(file.path(here, "lib", "soupx.R"))

args <- df_args(list(run = NULL, filtered = NULL, raw = NULL, base = NULL, out = NULL, alloc = "digest"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
sx_setup()
WORKFLOW_SEED <- set_workflow_seed()
t0 <- proc.time()[["elapsed"]]
info <- sx_run_info(args, "validation/R/instrumented_soupx.R")
software <- "scRust validation/R/instrumented_soupx.R"
st <- file.path(args$out, "stages")
for (d in c("quickMarkers", "autoEstCont", "nonExpressing", "adjustCounts")) {
  dir.create(file.path(st, d), recursive = TRUE, showWarnings = FALSE)
}

# The traces ----------------------------------------------------------------------------------------------
ns <- asNamespace("SoupX")
.sx <- new.env()
.sx$frames <- list()
.sx$steps <- list()
# alloc() runs once per gene and cluster in expandClusters (hundreds of thousands of calls on tier P): one
# tab-joined line per call, written as it comes to a scratch file (anything kept in R per call, a list or a
# vector assigned element by element, copies on each call and made the first tier-P runs quadratic).
.sx$con <- file(file.path(st, "alloc_all.tmp"), "w")
.sx$con_full <- if (identical(args$alloc, "full")) file(file.path(st, "alloc_full_all.tmp"), "w") else NULL
.sx$n <- 0L
.sx$alloc_caller <- "?"
.sx$full <- identical(args$alloc, "full")
sx_keep <- function(name, env, value = NULL) {
  .sx$frames[[name]] <- c(.sx$frames[[name]], list(c(as.list(env), list(.return = value))))
}
sx_step <- function(name, value) .sx$steps[[name]] <- value
sx_alloc <- function(env, value) {
  h <- function(v) raw_sha256(as.double(v))
  writeLines(paste(.sx$alloc_caller, fmt17(env$tgt), length(env$bucketLims), h(env$bucketLims), h(env$ws),
                   h(value), sep = "\t"), .sx$con)
  if (.sx$full) {
    writeLines(paste(fmt17(env$tgt), paste(fmt17(env$bucketLims), collapse = ","),
                     paste(fmt17(env$ws), collapse = ","), paste(fmt17(value), collapse = ","), sep = "\t"),
               .sx$con_full)
  }
  .sx$n <- .sx$n + 1L
}
# The index of the step of f's body whose deparsed text starts with `start` (top level of the body).
step_at <- function(f, start) {
  b <- as.list(body(f))
  i <- which(vapply(b, function(e) startsWith(paste(deparse(e), collapse = " "), start), logical(1)))
  if (length(i) != 1) stop("no single step starting with ", start)
  i
}
tr <- function(name, ...) suppressMessages(trace(name, where = ns, print = FALSE, ...))
tr("quickMarkers", exit = quote(sx_keep("quickMarkers", environment(), returnValue())))
tr("autoEstCont", exit = quote(sx_keep("autoEstCont", environment(), returnValue())))
tr("adjustCounts", exit = quote(sx_keep("adjustCounts", environment(), returnValue())))
tr("alloc", exit = quote(sx_alloc(environment(), returnValue())))
# sx_call (lib/soupx.R, in the global environment) finds these first: the namespace's traced functions, whatever
# trace() did to the attached package's exports.
autoEstCont <- get("autoEstCont", envir = ns)
adjustCounts <- get("adjustCounts", envir = ns)
nec <- get("estimateNonExpressingCells", envir = ns)
nec_steps <- c(p_bh = "clustExp = t(apply(", clust_min = "clustExp = do.call(rbind", flags = "clustExp = clustExp >= FDR",
               expand = "clustExp = clustExp[match(")
# One trace() call for both (a second call would replace the first): the tracer before each of those steps
# keeps clustExp (the ppois values, after BH, the clusters' minima, the clusters' flags), the exit the frame.
tr("estimateNonExpressingCells",
   at = as.list(unname(vapply(nec_steps, function(s) step_at(nec, s), integer(1)))),
   tracer = quote(sx_step(paste0("nec_", length(.sx$steps)), clustExp)),
   exit = quote(sx_keep("estimateNonExpressingCells", environment(), returnValue())))
# alloc's caller: the subtraction (adjustCounts at cell or cluster level) or expandClusters.
tr("expandClusters", tracer = quote(.sx$alloc_caller <- "expandClusters"),
   exit = quote({ sx_keep("expandClusters", environment(), returnValue()); .sx$alloc_caller <- "adjustCounts" }))

# The run ---------------------------------------------------------------------------------------------------
inp <- sx_inputs(args$filtered, args$raw, args$base)
read_s <- proc.time()[["elapsed"]] - t0
.sx$alloc_caller <- "adjustCounts"
call <- sx_call(inp, plot = file.path(args$out, "Rplots.pdf"))
soupx_s <- proc.time()[["elapsed"]] - t0 - read_s
res <- sx_write_results(call, inp, args$out, software)

# The rounded call is the second adjustCounts run (sx_call: unrounded first): keep the alloc rows of the first,
# which are the second's too (the same inputs; checked below).
close(.sx$con)
if (.sx$full) close(.sx$con_full)
rows <- readLines(file.path(st, "alloc_all.tmp"))
n_alloc <- length(rows)
if (n_alloc != .sx$n) stop("alloc rows: ", n_alloc, " written, ", .sx$n, " calls")
half <- n_alloc / 2
strip <- function(x) sub("^[^\t]*\t", "", x)  # without the caller
alloc_repeats <- half == floor(half) && half > 0 &&
  identical(strip(rows[seq_len(half)]), strip(rows[half + seq_len(half)]))
keep <- seq_len(if (alloc_repeats) half else n_alloc)
gz_lines(c("caller\ttgt\tn\tlims_sha256\tws_sha256\tout_sha256", rows[keep]), file.path(st, "alloc.tsv.gz"))
if (.sx$full) {
  gz_lines(c("tgt\tlims\tws\tout", readLines(file.path(st, "alloc_full_all.tmp"))[keep]),
           file.path(st, "alloc_full.tsv.gz"))
}
unlink(file.path(st, c("alloc_all.tmp", "alloc_full_all.tmp")))
rm(rows)

# quickMarkers --------------------------------------------------------------------------------------------
qm <- .sx$frames$quickMarkers[[1]]
qd <- file.path(st, "quickMarkers")
writeLines(rownames(qm$nObs), file.path(qd, "genes.txt"))
writeLines(colnames(qm$nObs), file.path(qd, "clusters.txt"))
npy_write(file.path(qd, "cl_counts.npy"), as.double(qm$clCnts[colnames(qm$nObs)]))
qm_tabs <- c(n_obs = "nObs", tf = "tf", ntf = "ntf", score = "score", qvals = "qvals", snd_best = "sndBest")
for (f in names(qm_tabs)) {
  m <- qm[[qm_tabs[[f]]]]
  npy_write(file.path(qd, paste0(f, ".npy")), matrix(as.double(m), nrow = nrow(m)))
}
npy_write(file.path(qd, "idf.npy"), as.double(qm$idf))
gz_lines(c(paste(colnames(qm$sndBestName), collapse = "\t"),
           apply(qm$sndBestName, 1, paste, collapse = "\t")), file.path(qd, "snd_best_name.tsv.gz"))
con <- gzfile(file.path(qd, "out.tsv.gz"), "w")
write.table(sx_num(qm$.return), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)

# autoEstCont -----------------------------------------------------------------------------------------------
aec <- .sx$frames$autoEstCont
aec <- aec[[length(aec)]]  # the accepted attempt
ad <- file.path(st, "autoEstCont")
writeLines(fmt17(aec$soupMin), file.path(ad, "soup_min.txt"))
writeLines(aec$tgts, file.path(ad, "targets.txt"))
npy_write(file.path(ad, "ute.npy"), aec$ute)
aec_tabs <- c(exp_cnts = "expCnts", obs_cnts = "obsCnts", pp = "pp", qq = "qq", rhos = "rhos", rho_idx = "rhoIdx")
for (f in names(aec_tabs)) {
  m <- as.matrix(aec[[aec_tabs[[f]]]])
  npy_write(file.path(ad, paste0(f, ".npy")), matrix(as.double(m), nrow = nrow(m)))
}
npy_write(file.path(ad, "posterior.npy"), as.double(aec$tmp))
npy_write(file.path(ad, "prior.npy"), as.double(aec$xx))
writeLines(as.character(aec$w), file.path(ad, "window.txt"))
json_write(list(k = fmt17(aec$k), theta = fmt17(aec$theta), rho_est = fmt17(aec$rhoEst),
                rho_fwhm = I(fmt17(aec$rhoFWHM)), clusters = I(colnames(aec$ssc$toc)),
                attempts = length(.sx$frames$autoEstCont), markers_tfidf = nrow(aec$mrks),
                markers_soup = nrow(aec$filtPass)),
           file.path(ad, "values.json"))

# estimateNonExpressingCells --------------------------------------------------------------------------------
nec_f <- .sx$frames$estimateNonExpressingCells
nec_f <- nec_f[[length(nec_f)]]
nd <- file.path(st, "nonExpressing")
npy_write(file.path(nd, "cnts.npy"), nec_f$cnts)
npy_write(file.path(nd, "exp.npy"), nec_f$exp)
steps <- unname(.sx$steps)
k_steps <- length(nec_steps)
steps <- steps[(length(steps) - k_steps + 1):length(steps)]  # the accepted attempt's
npy_write(file.path(nd, "p_ppois.npy"), steps[[1]])
npy_write(file.path(nd, "p_bh.npy"), steps[[2]])
npy_write(file.path(nd, "clust_min.npy"), steps[[3]])
npy_write(file.path(nd, "flags.npy"), nec_f$.return)
writeLines(rownames(steps[[3]]), file.path(nd, "clusters.txt"))

# adjustCounts ----------------------------------------------------------------------------------------------
ac <- .sx$frames$adjustCounts
inner <- Filter(function(fr) isFALSE(fr$clusters) && ncol(fr$sc$toc) < ncol(inp$sc$toc), ac)
xd <- file.path(st, "adjustCounts")
if (length(inner) > 0) {
  fr <- inner[[1]]
  mtx_write_plain(as(fr$.return, "CsparseMatrix"), file.path(xd, "cluster_corrected.mtx.gz"))
  tsv_write(data.frame(cluster = rownames(fr$sc$metaData), nUMIs = fmt17(fr$sc$metaData$nUMIs),
                       rho = fmt17(fr$sc$metaData$rho), stringsAsFactors = FALSE), file.path(xd, "cluster_meta.tsv"))
}
ec <- .sx$frames$expandClusters
if (length(ec) > 0) mtx_write_plain(as(ec[[1]]$.return, "CsparseMatrix"), file.path(xd, "soup_cells.mtx.gz"))

# Collation (G7) ----------------------------------------------------------------------------------------------
for (nm in c("quickMarkers", "autoEstCont", "expandClusters", "adjustCounts", "alloc", "estimateNonExpressingCells")) {
  suppressMessages(untrace(nm, where = ns))
}
autoEstCont <- get("autoEstCont", envir = ns)
adjustCounts <- get("adjustCounts", envir = ns)
digests <- function() {
  aec_args <- list(doPlot = FALSE)
  r <- sx_call(inp, aec_args = aec_args)
  list(collate = Sys.getlocale("LC_COLLATE"), rho = fmt17(r$sc$fit$rhoEst),
       markers_sha256 = digest::digest(paste(r$sc$fit$markersUsed$gene, collapse = ","), algo = "sha256",
                                       serialize = FALSE),
       targets_sha256 = digest::digest(paste(r$sc$fit$dd$gene, collapse = ","), algo = "sha256", serialize = FALSE),
       quick_gene_order_sha256 = digest::digest(paste(levels(factor(rownames(inp$sc$toc))), collapse = ","),
                                                algo = "sha256", serialize = FALSE),
       rounded_x_sha256 = raw_sha256(as(r$rounded, "CsparseMatrix")@x),
       unrounded_x_sha256 = raw_sha256(as(r$unrounded, "CsparseMatrix")@x))
}
orig <- Sys.getlocale("LC_COLLATE")
coll <- list(original = orig)
for (loc in c("C", "en_US.UTF-8")) {
  ok <- nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))
  coll[[loc]] <- if (ok) digests() else list(available = FALSE)
}
Sys.setlocale("LC_COLLATE", orig)
same <- function(a, b) identical(a[-1], b[-1])
coll$c_equals_en_us <- !is.null(coll$C$rho) && !is.null(coll[["en_US.UTF-8"]]$rho) &&
  same(coll$C[-match("quick_gene_order_sha256", names(coll$C))],
       coll[["en_US.UTF-8"]][-match("quick_gene_order_sha256", names(coll[["en_US.UTF-8"]]))])
coll$gene_order_differs <- !identical(coll$C$quick_gene_order_sha256, coll[["en_US.UTF-8"]]$quick_gene_order_sha256)
coll$main_rounded_x_sha256 <- res$rounded$x_sha256
json_write(coll, file.path(args$out, "collation.json"))

json_write(list(result = res,
                stages = list(alloc_calls = if (alloc_repeats) half else n_alloc, alloc_repeats = alloc_repeats,
                              autoEstCont_attempts = length(.sx$frames$autoEstCont),
                              adjustCounts_calls = length(ac), collation = coll),
                run = c(info, list(alloc = args$alloc, timing_s = list(read = read_s, soupx = soupx_s,
                                                                       total = proc.time()[["elapsed"]] - t0),
                                   peak_rss_kib = peak_rss_kib()))),
           file.path(args$out, "summary.json"))
cat(sprintf("done: %d cells, %d markers, rho %s, %d alloc calls, collation C == en_US: %s, %.0f s\n",
            res$n_cells, res$markers_used, res$rho_est, if (alloc_repeats) half else n_alloc,
            coll$c_equals_en_us, proc.time()[["elapsed"]] - t0))
