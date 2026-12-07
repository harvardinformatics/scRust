#!/usr/bin/env Rscript
# Q0 reference vectors for scDblFinder's primitives (docs/PLAN.md D5; milestone M19), R's part: rpois (R's
# Ahrens-Dieter algorithm, with its state kept between calls), rexp (exp_rand), pbinom (through pbeta and
# TOMS 708's bratio), and as.numeric() of the strings xgboost writes (validation/cxx/q0_std_vectors.cc).
#
# Reads no .rds and uses no BLAS, so it may run on a login node, from the repository root:
#   R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
#   env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 \
#     "$R_ENV/bin/Rscript" validation/R/q0_vectors.R tests/fixtures/rcompat data/scdblfinder/q0/cxds_args.tsv
# The second argument is validation/python/q0_cxds_args.py's output. If <out>/cxx_fixed17.tsv exists (written
# by the C++ program first), it also writes fixed17_parse.tsv.
#
# Doubles are IEEE-754 bit patterns (16 hex digits); lists comma-separated, "-" when empty; integers that
# may exceed .Machine$integer.max as "%.0f". Lines starting with "#" describe the columns.
#
# rpois keeps static variables between calls (the last mean, its table of cumulative probabilities, the
# normal-approximation constants), in R as in C. So rpois.tsv's cases run in file order in one R process
# and must be replayed in that order with one state; its first case starts from the state of a fresh
# process (no earlier rpois call).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: q0_vectors.R <out dir> <cxds_args.tsv>")
out <- args[[1]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(R.version$major == "4", R.version$minor == "5.3")
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))

hex <- function(x) {
  x <- as.double(x)
  if (!length(x)) return(character())
  b <- writeBin(x, raw(), size = 8, endian = "big")
  apply(matrix(as.character(b), nrow = 8), 2, paste, collapse = "")
}
unhex1 <- function(s) readBin(as.raw(strtoi(substring(s, seq(1, 15, 2), seq(2, 16, 2)), 16L)), "double",
                              size = 8, endian = "big")
unhex <- function(h) vapply(h, unhex1, 0, USE.NAMES = FALSE)
lst <- function(v) if (length(v)) paste(v, collapse = ",") else "-"
hexl <- function(x) lst(hex(x))
intl <- function(x) lst(formatC(as.double(x), format = "f", digits = 0))
write_tsv <- function(name, header, rows) {
  path <- file.path(out, name)
  writeLines(c(paste0("# ", header), unlist(rows)), path)
  cat(sprintf("%-22s %6d lines\n", name, length(unlist(rows))))
}
next_unif <- function() hexl(runif(3))

# rpois ---------------------------------------------------------------------------------------------
# kind "single": set.seed(seed); rpois(n, mu) for one mean. kind "mixed": a sequence of means like those of
# createDoublets (mostly 0, halves of small and large integers, runs of equal values), drawn first with
# set.seed(seed + 1000), then set.seed(seed); rpois(length(mu), mu). Each row also gives the next three
# uniforms (the stream's position afterwards). Results as integers ("%.0f"; R returns doubles above
# .Machine$integer.max).
grid <- c(0, 1e-300, 1e-10, 0.25, seq(0.5, 9.5, by = 0.5), 9.999, 9.9999999999, 10, 10 + 1e-12,
          seq(10.5, 30, by = 0.5), 33.5, 40, 50, 75, 100, 150.5, 200, 500, 1000, 1234.5, 1e4, 30000.5,
          1e5, 2e5, 1e6, 1e8)
rows <- list()
for (seed in c(12345L, 1L, 42L)) {
  for (mu in grid) {
    set.seed(seed)
    x <- rpois(200L, mu)
    rows[[length(rows) + 1L]] <- paste("single", seed, hex(mu), intl(x), next_unif(), sep = "\t")
  }
  set.seed(seed + 1000L)
  n <- 6000L
  kind <- sample.int(5L, n, replace = TRUE, prob = c(0.6, 0.2, 0.12, 0.06, 0.02))
  mu <- ifelse(kind == 1L, 0,
        ifelse(kind == 2L, sample.int(20L, n, replace = TRUE) / 2,
        ifelse(kind == 3L, sample.int(200L, n, replace = TRUE) / 2,
        ifelse(kind == 4L, sample.int(4000L, n, replace = TRUE) / 2, sample.int(200000L, n, replace = TRUE) / 2))))
  runs <- sample.int(n - 30L, 40L)
  for (r in runs) mu[r:(r + 9L)] <- mu[r]   # runs of the same mean: the tables kept between calls
  set.seed(seed)
  x <- rpois(n, mu)
  rows[[length(rows) + 1L]] <- paste("mixed", seed, hexl(mu), intl(x), next_unif(), sep = "\t")
}
write_tsv("rpois.tsv", "kind\tseed\tmeans\trpois(n, mu) (200 draws for kind single)\tnext three uniforms; rows in order, one state", rows)

# rexp: exp_rand ----------------------------------------------------------------------------------
rows <- lapply(c(12345L, 1L, 42L, 7L), function(seed) {
  set.seed(seed)
  x <- rexp(2000L)
  paste(seed, hexl(x), next_unif(), sep = "\t")
})
write_tsv("rexp.tsv", "seed\trexp(2000)\tnext three uniforms", rows)

# pbinom: a grid, every combination of lower.tail and log.p -------------------------------------------
sizes <- c(0, 1, 2, 10, 267, 300, 1352, 3108, 11831, 26598, 59323, 79409, 1e6)
probs <- c(0, 1e-300, 1e-100, 1e-10, 1e-4, 0.0123, 0.1, 0.29, 0.3, 0.5, 0.7, 0.9, 0.99, 1 - 1e-10, 1)
rows <- list()
for (n in sizes) for (p in probs) {
  m <- n * p
  qs <- unique(c(-1, 0, 0.5, 1, 2, floor(m) + c(-50, -5, -1, 0, 1, 5, 50), floor(m / 2), floor(m * 1.5),
                 n - 2, n - 1, n, n + 1))
  for (q in qs) for (lt in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE))
    rows[[length(rows) + 1L]] <- paste(hex(q), hex(n), hex(p), as.integer(lt), as.integer(lg),
                                       hex(pbinom(q, n, p, lower.tail = lt, log.p = lg)), sep = "\t")
}
write_tsv("pbinom_grid.tsv", "q\tsize\tprob\tlower.tail\tlog.p\tpbinom(q, size, prob, lower.tail, log.p)", rows)

# pbinom as cxds2 calls it, on its own arguments (M18's instrumented runs) --------------------------
a <- read.delim(args[[2]], header = FALSE, comment.char = "#", colClasses = "character",
                col.names = c("object", "size", "i", "j", "ps_i", "ps_j", "obs"))
ps_i <- unhex(a$ps_i)
ps_j <- unhex(a$ps_j)
prb <- ps_i * (1 - ps_j) + ps_j * (1 - ps_i)  # outer(ps, 1 - ps) + t(outer(ps, 1 - ps)), element [i, j]
obs <- as.double(a$obs)
size <- as.double(a$size)
S <- pbinom(obs - 1, prob = prb, size = size, lower.tail = FALSE, log.p = TRUE)
write_tsv("pbinom_cxds.tsv",
          "object\tsize\tobs\tprb (ps_i * (1 - ps_j) + ps_j * (1 - ps_i))\tpbinom(obs - 1, size, prb, lower.tail = FALSE, log.p = TRUE)",
          paste(a$object, a$size, a$obs, hex(prb), hex(S), sep = "\t"))

# as.numeric() of xgboost's evaluation strings ---------------------------------------------------
cxx <- file.path(out, "cxx_fixed17.tsv")
if (file.exists(cxx)) {
  d <- read.delim(cxx, header = FALSE, comment.char = "#", colClasses = "character")
  write_tsv("fixed17_parse.tsv", "string (C++ fixed, 17 decimals)\tas.numeric(string)",
            paste(d[[2]], hex(as.numeric(d[[2]])), sep = "\t"))
}
