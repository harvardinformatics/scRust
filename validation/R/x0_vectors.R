#!/usr/bin/env Rscript
# X0 reference vectors for decontX's primitives (docs/PLAN.md F5; milestone M34):
#   rbeta (Cheng's BB and BC, nmath's static state carried from case to case, as in one R process);
#   MCMCprecision 0.4.2's inv_digamma, dirichlet_fp and fit_dirichlet (with its steps before the fixed point,
#   as validation/R/instrumented_decontx.R records them, and the random restart);
#   Rcpp 1.1.1's sugar sum, max, colSums and rowSums (compiled by Rcpp::cppFunction with R's Makeconf, as
#   R CMD INSTALL compiled decontX), and base R's rowSums, colSums and colMeans.
#
# Reads no .rds and uses no BLAS; the sugar's compilation takes about a minute, so it runs on a compute node
# (validation/slurm/m34_vectors.sbatch). From the repository root:
#   env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 \
#     "$R_ENV/bin/Rscript" validation/R/x0_vectors.R tests/fixtures/rcompat <build dir>
#
# Doubles are IEEE-754 bit patterns (16 hex digits); lists comma-separated, "-" when empty. Matrices are
# column-major. Lines starting with "#" describe the columns.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: x0_vectors.R <out dir> <build dir>")
out <- args[[1]]
build <- args[[2]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(build, showWarnings = FALSE, recursive = TRUE)
stopifnot(R.version$major == "4", R.version$minor == "5.3")
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
# decontX and MCMCprecision were compiled against Rcpp 1.1.1's headers (their conda recipes); the env has Rcpp
# 1.1.2, whose sugar differs from 1.1.1's only by overflow checks on integer types (tools/safe_math.h:
# safe_add on doubles is a + b), so the double sums compiled here are 1.1.1's (M34, docs/validation/decontx.md).
stopifnot(packageVersion("MCMCprecision") == "0.4.2", packageVersion("Rcpp") == "1.1.2")

hex <- function(x) {
  x <- as.double(x)
  if (!length(x)) return(character())
  b <- writeBin(x, raw(), size = 8, endian = "big")
  apply(matrix(as.character(b), nrow = 8), 2, paste, collapse = "")
}
lst <- function(v) if (length(v)) paste(v, collapse = ",") else "-"
hexl <- function(x) lst(hex(x))
write_tsv <- function(name, header, rows) {
  path <- file.path(out, name)
  writeLines(c(paste0("# ", header), unlist(rows)), path)
  cat(sprintf("%-22s %6d lines\n", name, length(unlist(rows))))
}
# the value and whether a warning was raised
warned <- function(expr) {
  w <- FALSE
  v <- withCallingHandlers(expr, warning = function(c) { w <<- TRUE; invokeRestart("muffleWarning") })
  list(value = v, warned = w)
}

# --- rbeta -----------------------------------------------------------------------------------------------
# One R process: nmath's static state carries from case to case, in this order.
rb_cases <- list(
  list(12345, 300, 10, 10),            # decontX's call on tier T's size
  list(12345, 5000, 10, 10),
  list(1, 200, 2, 5),                  # BB, shape1 < shape2
  list(2, 200, 5, 2),                  # BB, shape1 > shape2
  list(3, 100, 1.5, 1.0001),
  list(4, 100, 300, 500),
  list(13, 50, 1e6, 1e6),
  list(5, 200, 0.5, 0.5),              # BC
  list(6, 200, 0.3, 4),
  list(7, 200, 4, 0.3),
  list(8, 100, 1, 1),
  list(9, 100, 1, 3),
  list(10, 100, 0.01, 0.02),
  list(14, 100, 1e-3, 1e5),            # w at DBL_MAX
  list(15, 100, 1e-300, 0.5),
  list(11, 60, c(2, 0.5, 2, 2), c(3, 0.5, 3, 7)),   # the set-up redone and skipped in turn
  list(12, 16, c(0, Inf, 2, 0, -1, NaN, Inf, 3), c(0, Inf, 0, 5, 1, 1, 2, Inf)),  # the degenerate shapes
  list(16, 3, numeric(0), 1),
  list(17, 0, 2, 2),
  list(12345, 300, 10, 10)             # the same shapes again: the set-up skipped from the first call
)
write_tsv("x0_rbeta.tsv",
          "seed\tn\tshape1\tshape2\trbeta(n, shape1, shape2) after set.seed(seed)\t.Random.seed after\tthe next three uniforms",
          lapply(rb_cases, function(cs) {
            set.seed(cs[[1]])
            x <- suppressWarnings(rbeta(cs[[2]], cs[[3]], cs[[4]]))
            after <- .Random.seed
            paste(cs[[1]], cs[[2]], hexl(cs[[3]]), hexl(cs[[4]]), hexl(x), lst(after), hexl(runif(3)), sep = "\t")
          }))

# --- inv_digamma -----------------------------------------------------------------------------------------
set.seed(20261213)
y_cases <- list(
  around = c(-2.3, -2.22, -2.2199999999999998, -2.21, -1, 0, 0.5772156649015329, 1, 2),
  wide = c(-50, -10, -5, -3, 3, 5, 10, 20, 50, 300),
  random = sort(rnorm(200, 0, 3)),
  digammas = digamma(c(0.01, 0.1, 0.5, 1, 2, 10, 12.8, 100, 1e4, 1e6)),
  special = c(NaN, NA, Inf, -Inf, 0, -0, 700, 710, -1e308),
  empty = numeric(0)
)
id_rows <- list()
for (nm in names(y_cases)) for (it in c(0L, 1L, 5L, 10L)) {
  r <- MCMCprecision:::inv_digamma(y_cases[[nm]], iter = it)
  id_rows[[length(id_rows) + 1]] <- paste(nm, it, hexl(y_cases[[nm]]), hexl(r), sep = "\t")
}
write_tsv("x0_inv_digamma.tsv", "case\titer\ty\tinv_digamma(y, iter)", id_rows)

# --- dirichlet_fp ----------------------------------------------------------------------------------------
fp_cases <- list(
  list("decontx_like", c(12.8, 10.1), c(-0.6007799199862692, -0.8451412150667301), 100000L, 0.1),
  list("tight", c(12.8, 10.1), c(-0.6007799199862692, -0.8451412150667301), 100000L, 1e-10),
  list("three", c(1, 2, 3), log(c(0.2, 0.3, 0.4)), 100000L, 1e-5),
  list("maxit_hit", c(0.5, 0.5), c(-0.7, -0.75), 3L, 1e-12),
  list("maxit_zero", c(0.5, 0.5), c(-0.7, -0.75), 0L, 0.1),
  list("from_far", c(1e3, 1e3), c(-0.69, -0.70), 100000L, 0.1),
  list("small", c(0.01, 0.01), c(-5, -0.02), 100000L, 0.1),
  list("nan_start", c(NaN, 1), c(-0.7, -0.7), 100000L, 0.1),
  list("inf_start", c(Inf, Inf), c(-0.6931471805599453, -0.6931471805599453), 100000L, 0.1)
)
write_tsv("x0_dirichlet_fp.tsv", "case\tmaxit\tabstol\talpha\tlogx_mean\tdirichlet_fp(...)\twarned",
          lapply(fp_cases, function(cs) {
            r <- warned(MCMCprecision:::dirichlet_fp(cs[[2]], cs[[3]], maxit = cs[[4]], abstol = cs[[5]]))
            paste(cs[[1]], cs[[4]], hex(cs[[5]]), hexl(cs[[2]]), hexl(cs[[3]]), hexl(r$value),
                  as.integer(r$warned), sep = "\t")
          }))

# --- fit_dirichlet ---------------------------------------------------------------------------------------
# The steps before dirichlet_fp, recomputed as instrumented_decontx.R recomputes them (R code, no draws).
fd_steps <- function(x, const) {
  cst <- NA_real_
  if (min(x) == 0) {
    cst <- if (missing(const)) min(x[x > 0]) * .01 else const
    x <- (x + cst) / (1 + 2 * cst)
  }
  x <- x / rowSums(x)
  xm <- colMeans(x)
  xs <- colMeans(x^2)
  list(const = cst, logx_mean = colMeans(log(x)), x_mean = xm, x_squares = xs,
       start = pmax(.01, (xm - xs) / (xs - xm^2) * xm))
}
set.seed(4242)
contam <- function(n, a, b) { c <- rbeta(n, a, b); cbind(1 - c, c) }
rdir <- function(n, a) { g <- sapply(a, function(ai) rgamma(n, ai)); g / rowSums(g) }
fd_cases <- list(
  decontx_300 = list(contam(300, 2, 20)),
  decontx_2000 = list(contam(2000, 1.2, 8)),
  decontx_3000 = list(contam(3000, 0.8, 30)),
  zeros = list({ m <- contam(500, 2, 10); m[c(3, 70, 400), ] <- matrix(c(1, 0), 3, 2, byrow = TRUE); m }),
  zeros_both = list({ m <- contam(200, 2, 10); m[5, ] <- c(0, 1); m[9, ] <- c(1, 0); m }),
  const_given = list({ m <- contam(200, 2, 10); m[5, ] <- c(1, 0); m }, 1e-4),
  const_unused = list(contam(200, 2, 10), 0.5),
  three = list(rdir(1000, c(2, 5, 1))),
  four = list(rdir(300, c(0.5, 0.5, 3, 10))),
  unnormalised = list(matrix(runif(400, 1, 10), 200, 2)),
  one_row = list(matrix(c(0.3, 0.7), 1, 2)),
  equal_rows = list(matrix(rep(c(0.5, 0.5), each = 50), 50, 2)),   # moment start NaN: the runif restart
  one_column = list(matrix(1, 20, 1))
)
fd_rows <- list()
set.seed(777)
for (nm in names(fd_cases)) {
  cs <- fd_cases[[nm]]
  x <- cs[[1]]
  st <- if (length(cs) > 1) fd_steps(x, cs[[2]]) else fd_steps(x)
  before <- .Random.seed
  r <- warned(if (length(cs) > 1) MCMCprecision::fit_dirichlet(x, cs[[2]]) else MCMCprecision::fit_dirichlet(x))
  after <- .Random.seed
  fd_rows[[length(fd_rows) + 1]] <- paste(
    nm, nrow(x), ncol(x), if (length(cs) > 1) hex(cs[[2]]) else "-", hexl(x),
    hexl(st$const), hexl(st$logx_mean), hexl(st$x_mean), hexl(st$x_squares), hexl(st$start),
    hexl(r$value$alpha), hex(r$value$sum), as.integer(r$warned), lst(before), lst(after), sep = "\t")
}
write_tsv("x0_fit_dirichlet.tsv",
          paste("case\tnrow\tncol\tconst given\tx (column-major)\tconst used (NA if none)\tlogx.mean\tx.mean",
                "x.squares\tstart\talpha\tsum\twarned\t.Random.seed before\t.Random.seed after", sep = "\t"),
          fd_rows)

# --- sums: Rcpp sugar and base R --------------------------------------------------------------------------
Rcpp::cppFunction(cacheDir = build, code = '
Rcpp::List x0_sugar(Rcpp::NumericVector v, Rcpp::NumericMatrix m) {
  double s = Rcpp::sum(v);
  double mx = Rcpp::max(v);
  Rcpp::NumericVector cs = Rcpp::colSums(m);
  Rcpp::NumericVector rs = Rcpp::rowSums(m);
  return Rcpp::List::create(Rcpp::Named("sum") = s, Rcpp::Named("max") = mx,
                            Rcpp::Named("colSums") = cs, Rcpp::Named("rowSums") = rs);
}')
set.seed(99)
sum_cases <- list(
  small = c(1, 2, 3, 4, 5, 6),
  cancel = c(1e16, 1, -1e16, 1, 3, 1e-3),
  negzero = c(-0, -0, -0, -0),
  nan_first = c(NaN, 1, NA, 2),
  na_first = c(NA, 1, NaN, 2),
  inf = c(Inf, -Inf, 1, 2),
  ties = c(3, 7, 7, 1, 7, 2),
  random = runif(3000) * 10^runif(3000, -8, 8),
  contamination = rbeta(2000, 2, 20)
)
sum_rows <- lapply(names(sum_cases), function(nm) {
  v <- sum_cases[[nm]]
  nc <- if (length(v) %% 3 == 0) 3L else 2L
  m <- matrix(v, ncol = nc)
  s <- x0_sugar(v, m)
  paste(nm, nrow(m), nc, hexl(v), hex(s$sum), hex(s$max), hexl(s$colSums), hexl(s$rowSums),
        hexl(rowSums(m)), hexl(colSums(m)), hexl(colMeans(m)), sep = "\t")
})
write_tsv("x0_sums.tsv",
          paste("case\tnrow\tncol\tv (and m, column-major)\tRcpp sum(v)\tRcpp max(v)\tRcpp colSums(m)",
                "Rcpp rowSums(m)\trowSums(m)\tcolSums(m)\tcolMeans(m)", sep = "\t"),
          sum_rows)
