# Step 6 (docs/PLAN.md G6, milestone M41): the probes of SoupX's code path that read no data.
# - P1: the installed R functions are the fetched tarball's (third_party/src/SoupX-1.6.2), as Parts D-F's P1:
#   every function its R/ defines with `name <- function` or `name = function` is compared with the installed
#   namespace's (formals and body, sources removed).
# - P2: rbinom(n, 1, p) draws nothing for p = 0 and p = 1 (nmath's early returns), and one or more uniforms
#   otherwise: R's stream after rbinom on such vectors, against runif's.
# - P3: the collation of this R session (LC_COLLATE, LC_CTYPE) and the order sort() and factor() give gene-like
#   names (case, '-', '.', '_', digits) under C and en_US.UTF-8.
# - P4: Matrix's dgCMatrix - dgCMatrix: whether a difference of zero stays stored (the pattern adjustCounts'
#   result keeps), and the class TsparseMatrix arithmetic gives.
# The probes on data (nothing draws before the rounding; the stored pattern of adjustCounts' results; the
# collation's effect on the outputs) run in every direct and instrumented run (lib/soupx.R, instrumented_soupx.R).
# Run through validation/slurm/m41_soupx.sbatch (mode probe).
#
#   Rscript validation/R/probe_soupx.R --out <dir>

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(out = NULL))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library("SoupX")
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
p1 <- same_as_tarball("SoupX", file.path(root, "third_party", "src", "SoupX-1.6.2"))
tsv_write(p1, file.path(args$out, "p1_functions.tsv"))

# P2 ------------------------------------------------------------------------------------------------
digest_rng <- function() digest::digest(paste(.Random.seed, collapse = ","), algo = "sha256", serialize = FALSE)
set.seed(12345)
s0 <- digest_rng()
z <- rbinom(6, 1, c(0, 1, 0, 1, 0, 1))
p2_integral <- identical(s0, digest_rng()) && identical(z, c(0L, 1L, 0L, 1L, 0L, 1L))
set.seed(12345)
p <- c(0.25, 0, 0.5, 1, 0.75, 0.1, 0.9)
b <- rbinom(length(p), 1, p)
after_b <- .Random.seed
set.seed(12345)
u <- runif(5)  # one uniform per fractional p, if inversion takes one each here
p2 <- list(integral_p_draws_nothing = p2_integral, p = I(fmt17(p)), draws = I(b),
           five_uniforms = I(fmt17(u)), stream_after_equals_five_runif = identical(after_b, .Random.seed))

# P3 ------------------------------------------------------------------------------------------------
names_ <- c("Gapdh", "gapdh", "GAPDH", "mt-Nd1", "mt.Nd1", "mt_Nd1", "Mt1", "MT1", "a-b", "a.b", "a_b", "ab",
            "A1", "a1", "a10", "a2", "Trnaa-ggc_1", "Trnaa-ggc", "LOC100", "LOC10", "zeta", "Zeta", "_x", "x")
orig <- Sys.getlocale("LC_COLLATE")
p3 <- list(LC_COLLATE = orig, LC_CTYPE = Sys.getlocale("LC_CTYPE"), names = I(names_))
for (loc in c("C", "en_US.UTF-8")) {
  ok <- nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))
  p3[[loc]] <- if (ok) list(sort = I(sort(names_)), factor_levels = I(levels(factor(names_))),
                            order_with_number = I(names_[order(names_, -seq_along(names_))]))
               else list(available = FALSE)
}
Sys.setlocale("LC_COLLATE", orig)
p3$session_sort <- I(sort(names_))
p3$c_equals_en_us <- identical(p3$C$sort, p3[["en_US.UTF-8"]]$sort)

# P4 ------------------------------------------------------------------------------------------------
a <- sparseMatrix(i = c(1, 2, 3), j = c(1, 1, 2), x = c(2, 5, 1), dims = c(3, 2))
bm <- sparseMatrix(i = c(1, 2), j = c(1, 1), x = c(2, 1.5), dims = c(3, 2))
d <- a - bm
bt <- as(as(as(bm, "dMatrix"), "generalMatrix"), "TsparseMatrix")
d2 <- a - bt
p4 <- list(class = class(d)[1], x = I(fmt17(d@x)), keeps_zero = any(d@x == 0),
           class_with_tsparse = class(d2)[1], x_with_tsparse = I(fmt17(as(d2, "CsparseMatrix")@x)),
           keeps_zero_with_tsparse = any(as(d2, "CsparseMatrix")@x == 0))

versions <- lapply(c("SoupX", "Matrix", "Seurat", "SeuratObject"),
                   function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA))
names(versions) <- c("SoupX", "Matrix", "Seurat", "SeuratObject")
summary <- list(
  p1 = list(functions = nrow(p1), identical = sum(p1$status == "identical"),
            different = I(paste(p1$package, p1$name)[p1$status == "DIFFERENT"]),
            not_installed = I(paste(p1$package, p1$name)[p1$status == "not installed"])),
  p2 = p2, p3 = p3, p4 = p4, versions = versions, rng_kind = I(RNGkind()),
  fingerprint = fingerprint(packages = names(versions)))
json_write(summary, file.path(args$out, "probe.json"))
cat(sprintf("P1: %d functions, %d identical; P2 integral p draws nothing: %s; P3 collate %s, C == en_US: %s; P4 keeps zero: %s\n",
            nrow(p1), summary$p1$identical, p2_integral, orig, p3$c_equals_en_us, p4$keeps_zero))
