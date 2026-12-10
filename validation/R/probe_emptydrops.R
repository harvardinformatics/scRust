# Step 4 (docs/PLAN.md E6, milestone M27): probe P1 of emptyDrops, that the installed R functions on its
# code path are the fetched tarballs' (third_party/src), as Part D's P1 checked scDblFinder's. Every function
# each tarball's R/ defines is compared with the installed namespace's (formals and body, sources removed).
# The other probes of M27 (colBlockApply's blocks and nzwhich's order; that emptyDrops prints nothing and
# draws exactly 60,000 uniforms) run in every direct and instrumented run (lib/emptydrops.R ed_call,
# instrumented_emptydrops.R). Reads no data. Run through validation/slurm/m27_emptydrops.sbatch (mode probe).
#
#   Rscript validation/R/probe_emptydrops.R --out <dir>

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(out = NULL))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library("DropletUtils")
  library("edgeR")
  library("dqrng")
  library("beachmat")
  library("scuttle")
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
pkgs <- c(DropletUtils = "DropletUtils-1.30.0", edgeR = "edgeR-4.8.2", dqrng = "dqrng-0.3.2",
          beachmat = "beachmat-2.26.0", scuttle = "scuttle-1.20.0")
p1 <- do.call(rbind, lapply(names(pkgs), function(p) same_as_tarball(p, file.path(src, pkgs[[p]]))))
tsv_write(p1, file.path(args$out, "p1_functions.tsv"))
versions <- lapply(c(names(pkgs), "BH", "BiocParallel", "SparseArray", "DelayedArray", "Matrix", "Rcpp"),
                   function(p) as.character(utils::packageVersion(p)))
names(versions) <- c(names(pkgs), "BH", "BiocParallel", "SparseArray", "DelayedArray", "Matrix", "Rcpp")
summary <- list(
  functions = nrow(p1),
  identical = sum(p1$status == "identical"),
  different = I(paste(p1$package, p1$name)[p1$status == "DIFFERENT"]),
  not_installed = I(paste(p1$package, p1$name)[p1$status == "not installed"]),
  versions = versions,
  rng_kind = I(RNGkind()),
  libs = lapply(c(DropletUtils = "DropletUtils", dqrng = "dqrng", edgeR = "edgeR", beachmat = "beachmat"),
                function(p) {
                  so <- file.path(system.file(package = p), "libs", paste0(p, ".so"))
                  list(path = so, sha256 = if (file.exists(so)) sha256_file(so) else NA)
                }),
  fingerprint = fingerprint(packages = c(names(pkgs), "BH", "BiocParallel", "SparseArray", "Matrix", "Rcpp")))
json_write(summary, file.path(args$out, "probe.json"))
cat(sprintf("P1: %d functions, %d identical, %d different, %d not installed\n", nrow(p1), summary$identical,
            length(summary$different), length(summary$not_installed)))
