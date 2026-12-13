# Step 5 (docs/PLAN.md F6, milestone M33): the probes of decontX's code path that read no data.
# - P1: the installed R functions are the fetched tarballs' (third_party/src), as Part D's and E's P1: every
#   function each tarball's R/ defines with `name <- function` is compared with the installed namespace's
#   (formals and body, sources removed).
# - P2: which rowVars scater's .get_mat_for_reddim dispatches on DelayedArray(<dgCMatrix>) (the method's
#   package), and which formulas its values equal bit for bit on a logcounts-like matrix.
# - P3: the compile flags of the C++ on decontX's path: R's CXX flags, and in each shared library the count of
#   instructions using ymm (AVX/AVX2) and zmm (AVX-512) registers and of FMA instructions (objdump), with the
#   libraries' sha256.
# - P4: round()'s ties (R's round at digits 0 is ties to even) on halves.
# The probes on data (the base objects' barcodes, decontXcounts' stored pattern, the stream before rbeta and
# after the call, round on the counts) run in every direct and instrumented run (lib/decontx.R,
# instrumented_decontx.R). Run through validation/slurm/m33_decontx.sbatch (mode probe).
#
#   Rscript validation/R/probe_decontx.R --out <dir>

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(out = NULL))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library("decontX")
  library("scater")
  library("Matrix")
})
root <- Sys.getenv("SCRUST_ROOT")

# P1 ------------------------------------------------------------------------------------------------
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
pkgs <- c(decontX = "decontX-1.8.0", MCMCprecision = "MCMCprecision-0.4.2", withr = "withr-3.0.3",
          scater = "scater-1.38.1", scuttle = "scuttle-1.20.0", uwot = "uwot-0.2.5", irlba = "irlba-2.4.1",
          RcppAnnoy = "RcppAnnoy-0.0.23", FNN = "FNN-1.1.4.1", RSpectra = "RSpectra-0.16-2", dbscan = "dbscan-1.2.7")
p1 <- do.call(rbind, lapply(names(pkgs), function(p) same_as_tarball(p, file.path(src, pkgs[[p]]))))
tsv_write(p1, file.path(args$out, "p1_functions.tsv"))

# P2 ------------------------------------------------------------------------------------------------
set.seed(1)
cnt <- Matrix::rsparsematrix(300, 200, 0.2, rand.x = function(n) as.double(rpois(n, 3) + 1))
cnt <- as(cnt, "CsparseMatrix")
sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = cnt))
sce <- scater::logNormCounts(sce, log = TRUE)
lc <- SingleCellExperiment::logcounts(sce)
da <- DelayedArray::DelayedArray(lc)
meth <- selectMethod(MatrixGenerics::rowVars, class(da))
rv <- MatrixGenerics::rowVars(da, useNames = TRUE)
dense <- as.matrix(lc)
n <- ncol(dense)
two_pass <- apply(dense, 1, function(v) { m <- mean(v); sum((v - m)^2) / (n - 1) })
two_pass_plain <- apply(dense, 1, function(v) { m <- sum(v) / n; sum((v - m)^2) / (n - 1) })
p2 <- list(
  logcounts_class = class(lc)[1], delayed_class = class(da)[1],
  method_defined = paste(meth@defined, collapse = ","), method_target = paste(meth@target, collapse = ","),
  method_package = environmentName(environment(meth@.Data)),
  equals = list(
    matrixStats_dense = identical(unname(rv), matrixStats::rowVars(dense)),
    sparseMatrixStats = tryCatch(identical(unname(rv), unname(sparseMatrixStats::rowVars(lc))), error = function(e) NA),
    DelayedMatrixStats = tryCatch(identical(unname(rv), unname(DelayedMatrixStats::rowVars(da))), error = function(e) NA),
    two_pass_mean = identical(unname(rv), unname(two_pass)),
    two_pass_sum_over_n = identical(unname(rv), unname(two_pass_plain))),
  max_abs_diff_matrixStats = fmt17(max(abs(rv - matrixStats::rowVars(dense)))))
npy_write(file.path(args$out, "p2_logcounts_dense.npy"), dense)
npy_write(file.path(args$out, "p2_rowvars.npy"), unname(rv))

# P3 ------------------------------------------------------------------------------------------------
rconf <- function(v) paste(system2(file.path(R.home("bin"), "R"), c("CMD", "config", v), stdout = TRUE), collapse = " ")
objdump <- Sys.which("objdump")
lib_facts <- function(p) {
  so <- file.path(system.file(package = p), "libs", paste0(p, ".so"))
  if (!file.exists(so)) return(list(path = so, present = FALSE))
  out <- list(path = so, sha256 = sha256_file(so))
  if (nzchar(objdump)) {
    d <- system2(objdump, c("-d", "--no-show-raw-insn", so), stdout = TRUE)
    out$instructions <- length(grep("^ +[0-9a-f]+:\t", d))
    out$ymm <- length(grep("%ymm", d, fixed = TRUE))
    out$zmm <- length(grep("%zmm", d, fixed = TRUE))
    out$fma <- length(grep("\tvfn?m(add|sub)[0-9]+", d))
  }
  out
}
p3 <- list(
  CXXFLAGS = rconf("CXXFLAGS"), CXX17FLAGS = rconf("CXX17FLAGS"), CFLAGS = rconf("CFLAGS"),
  CXX17 = rconf("CXX17"), objdump = unname(objdump),
  libs = lapply(c(decontX = "decontX", uwot = "uwot", RSpectra = "RSpectra", FNN = "FNN", dbscan = "dbscan",
                  irlba = "irlba", MCMCprecision = "MCMCprecision", scuttle = "scuttle"), lib_facts))

# P4 ------------------------------------------------------------------------------------------------
h <- c(-2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 1e6 + 0.5)
p4 <- list(x = I(fmt17(h)), round = I(fmt17(round(h))), ties_to_even = identical(round(h), c(-2, -2, -0, 0, 2, 2, 4, 4, 1e6)))

versions <- lapply(c(names(pkgs), "plyr", "DelayedArray", "DelayedMatrixStats", "MatrixGenerics", "sparseMatrixStats",
                     "matrixStats", "Matrix", "Rcpp", "RcppEigen"),
                   function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA))
names(versions) <- c(names(pkgs), "plyr", "DelayedArray", "DelayedMatrixStats", "MatrixGenerics", "sparseMatrixStats",
                     "matrixStats", "Matrix", "Rcpp", "RcppEigen")
summary <- list(
  p1 = list(functions = nrow(p1), identical = sum(p1$status == "identical"),
            different = I(paste(p1$package, p1$name)[p1$status == "DIFFERENT"]),
            not_installed = I(paste(p1$package, p1$name)[p1$status == "not installed"])),
  p2 = p2, p3 = p3, p4 = p4, versions = versions, rng_kind = I(RNGkind()),
  fingerprint = fingerprint(packages = names(versions)))
json_write(summary, file.path(args$out, "probe.json"))
cat(sprintf("P1: %d functions, %d identical, %d different, %d not installed; P2: %s; P4 ties to even: %s\n",
            nrow(p1), summary$p1$identical, length(summary$p1$different), length(summary$p1$not_installed),
            p2$method_package, p4$ties_to_even))
