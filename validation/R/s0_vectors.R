#!/usr/bin/env Rscript
# S0 reference vectors for SoupX's primitives (docs/PLAN.md G5; milestone M42), R 4.5.3's nmath and base R:
#   dgamma, pgamma, ppois, qgamma, pnorm, dbinom (dbinom_raw), dhyper, phyper, which.max;
#   rbinom (nmath's static state carried from case to case, as in one R process), with .Random.seed after
#   each case;
#   collation: levels(factor(<gene names>)) of every run's features as Read10X names them (column 2 made
#   unique), under the session's LC_COLLATE (the workflow's: en_US.UTF-8, which R compares through ICU).
#
# Reads no .rds and uses no BLAS. From the repository root, through validation/slurm/m42_vectors.sbatch:
#   env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 \
#     "$R_ENV/bin/Rscript" validation/R/s0_vectors.R <fixtures dir> <collation dir>
#
# Doubles are IEEE-754 bit patterns (16 hex digits). Lines starting with "#" describe the columns. The
# fixtures go to <fixtures dir> as s0_*.tsv (m42_vectors.sbatch gzips them with gzip -9n, M40's rule); the collation of the 62 runs' features (large) to <collation dir>,
# one file per run (the names in R's level order, gzipped), and a committed sample of tier T's.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: s0_vectors.R <fixtures dir> <collation dir>")
out <- args[[1]]
coll_dir <- args[[2]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(coll_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(R.version$major == "4", R.version$minor == "5.3")
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
stopifnot(capabilities("ICU"), Sys.getlocale("LC_COLLATE") == "en_US.UTF-8")

hex <- function(x) {
  x <- as.double(x)
  if (!length(x)) return(character())
  b <- writeBin(x, raw(), size = 8, endian = "big")
  apply(matrix(as.character(b), nrow = 8), 2, paste, collapse = "")
}
write_tsv <- function(name, header, lines) {
  writeLines(c(paste0("# ", header), lines), file.path(out, paste0("s0_", name, ".tsv")))
  cat(sprintf("%-16s %7d lines\n", name, length(lines)))
}
tf <- c(FALSE, TRUE)

# --- grids --------------------------------------------------------------------------------------------------
set.seed(42)
xs <- sort(unique(c(0, 1e-300, 1e-20, 1e-8, 1e-3, 0.01, 0.1, 0.5, 0.999, 1, 1.5, 2, 3, 7.5, 10, 25, 49.5, 50, 99,
                    100, 1e3, 1e4, 1e5, 1e7, 1e10, 1e15, 1e300, round(runif(40, 0, 200), 3), rexp(20, 0.01))))
shapes <- sort(unique(c(1e-12, 1e-6, 0.01, 0.3, 0.5, 0.99, 1, 1.0000001, 1.5, 2, 3, 10, 30, 49.5, 99.5, 101,
                        1e3, 1e5, 1e7, round(runif(20, 0, 500), 2) + 1)))

# --- dgamma(x, shape, scale, log) -------------------------------------------------------------------------
lines <- character()
for (sh in shapes) for (sc in c(1e-4, 0.0333, 1, 7)) for (x in xs) for (lg in tf) {
  lines <- c(lines, paste(hex(x), hex(sh), hex(sc), as.integer(lg), hex(dgamma(x, sh, scale = sc, log = lg)), sep = "\t"))
}
# SoupX's posterior: dgamma(rho, k + obsCnt, scale = theta / (1 + theta * expCnt)) over the grid
v2 <- (0.10 / 0.05)^2
k <- 1 + v2^-2 / 2 * (1 + sqrt(1 + 4 * v2))
theta <- 0.05 / (k - 1)
for (obs in c(0, 1, 2, 5, 17, 120, 3000)) for (ex in c(0.5, 3.3, 40, 1234.5, 98765)) {
  for (rho in seq(0, 1, .001)[c(1, 2, 11, 51, 101, 251, 501, 801, 1001)]) {
    sc <- theta / (1 + theta * ex)
    lines <- c(lines, paste(hex(rho), hex(k + obs), hex(sc), 0L, hex(dgamma(rho, k + obs, scale = sc)), sep = "\t"))
  }
}
write_tsv("dgamma", "x shape scale log value", lines)

# --- pgamma(x, shape, scale = 1, lower, log) ---------------------------------------------------------------
lines <- character()
for (sh in shapes) for (x in xs) for (lw in tf) for (lg in tf) {
  lines <- c(lines, paste(hex(x), hex(sh), as.integer(lw), as.integer(lg),
                          hex(pgamma(x, sh, lower.tail = lw, log.p = lg)), sep = "\t"))
}
write_tsv("pgamma", "x shape lower log value", lines)

# --- ppois(q, lambda, lower, log) ---------------------------------------------------------------------------
qs <- c(-1, 0, 1, 2, 3, 5, 10, 29, 30, 31, 99, 100, 1000, 12345, 1e6, Inf)
lambdas <- sort(unique(c(0, 1e-10, 1e-3, 0.08, 0.5, 1, 2.5, 9.99, 10, 30, 99.5, 1000, 1e5, 1e7,
                         round(rexp(30, 0.02), 4))))
lines <- character()
for (q in qs) for (la in lambdas) for (lw in tf) for (lg in tf) {
  lines <- c(lines, paste(hex(q), hex(la), as.integer(lw), as.integer(lg),
                          hex(ppois(q, la, lower.tail = lw, log.p = lg)), sep = "\t"))
}
write_tsv("ppois", "q lambda lower log value", lines)

# --- qgamma(p, shape, scale = 1, lower, log = FALSE) --------------------------------------------------------
ps <- sort(unique(c(1e-300, 1e-100, 1e-20, 1e-8, 0.001, 0.025, 0.1, 0.5, 0.9, 0.975, 0.999, 1 - 1e-10, 1 - 1e-15,
                    0, 1, runif(10))))
qshapes <- sort(unique(c(1e-12, 1e-3, 0.1, 0.5, 1, 2, 3, 6, 18, 121, 3001, 1e5, 1e7)))
lines <- character()
for (p in ps) for (sh in qshapes) for (lw in tf) {
  lines <- c(lines, paste(hex(p), hex(sh), as.integer(lw), hex(qgamma(p, sh, lower.tail = lw)), sep = "\t"))
}
for (p in c(-1e-3, -0.5, -10, -700)) for (sh in c(0.5, 2, 30)) for (lw in tf) {
  lines <- c(lines, paste(hex(p), hex(sh), as.integer(lw) + 2L, hex(qgamma(p, sh, lower.tail = lw, log.p = TRUE)),
                          sep = "\t"))
}
write_tsv("qgamma", "p shape lower(+2: log.p) value", lines)

# --- pnorm(x, lower, log) ----------------------------------------------------------------------------------
zs <- sort(unique(c(0, 1e-300, 1e-17, 1e-9, 0.1, 0.6744897, 0.67448975, 0.6745, 1, 2, 5.656854, 5.66, 8.2924,
                    8.3, 10, 20, 37.5, 38.4674, 38.5, 1e3, 1e170, 1e200, Inf, rnorm(30, 0, 6))))
zs <- sort(unique(c(zs, -zs)))
lines <- character()
for (z in zs) for (lw in tf) for (lg in tf) {
  lines <- c(lines, paste(hex(z), as.integer(lw), as.integer(lg), hex(pnorm(z, lower.tail = lw, log.p = lg)), sep = "\t"))
}
write_tsv("pnorm", "x lower log value", lines)

# --- dbinom(x, size, prob, log) -----------------------------------------------------------------------------
lines <- character()
for (n in c(0, 1, 2, 5, 30, 100, 1000, 1e6)) for (p in c(0, 1e-9, 0.01, 0.3, 0.5, 0.7, 0.999999, 1)) {
  for (x in unique(c(0, 1, 2, floor(n / 3), floor(n * p), n - 1, n))) for (lg in tf) {
    if (x < 0) next
    lines <- c(lines, paste(hex(x), hex(n), hex(p), as.integer(lg), hex(dbinom(x, n, p, log = lg)), sep = "\t"))
  }
}
write_tsv("dbinom", "x size prob log value", lines)

# --- dhyper and phyper(q, m, n, k, lower, log) --------------------------------------------------------------
# SoupX's quickMarkers: phyper(nObs - 1, nTot, ncol(toc) - nTot, clCnts, lower.tail = FALSE)
hyp <- list(c(10, 50, 250, 60), c(0, 5, 295, 40), c(59, 150, 150, 60), c(3, 3, 1119, 10),
            c(2, 300, 79109, 4000), c(450, 9000, 70409, 2500), c(1, 1, 1, 1), c(5, 10, 3, 8),
            c(12000, 30000, 49409, 20000), c(-1, 4, 4, 4), c(4, 4, 4, 4))
for (i in 1:60) {
  tot <- sample(c(300, 1122, 6777, 12289, 79409), 1)
  m <- sample(0:tot, 1)
  kk <- sample(1:tot, 1)
  q <- sample(max(0, kk - (tot - m)):min(kk, m), 1)
  hyp[[length(hyp) + 1]] <- c(q, m, tot - m, kk)
}
lines <- character()
for (h in hyp) {
  for (lw in tf) for (lg in tf) {
    lines <- c(lines, paste("p", hex(h[1]), hex(h[2]), hex(h[3]), hex(h[4]), as.integer(lw), as.integer(lg),
                            hex(phyper(h[1], h[2], h[3], h[4], lower.tail = lw, log.p = lg)), sep = "\t"))
  }
  for (lg in tf) {
    lines <- c(lines, paste("d", hex(h[1]), hex(h[2]), hex(h[3]), hex(h[4]), 0L, as.integer(lg),
                            hex(dhyper(h[1], h[2], h[3], h[4], log = lg)), sep = "\t"))
  }
}
write_tsv("hyper", "kind(p/d) q m n k lower log value", lines)

# --- which.max ------------------------------------------------------------------------------------------------
wm <- list(c(1, 3, NaN, 3), c(NaN, -Inf), c(NA, 2, 2), c(0.5), c(-Inf, -Inf), c(1, NA_real_, 5, 5, 4))
lines <- vapply(wm, function(v) paste(paste(hex(v), collapse = ","),
                                      if (length(which.max(v))) which.max(v) - 1L else -1L, sep = "\t"), "")
write_tsv("which_max", "values(comma) index0(-1: none)", lines)

# --- rbinom -----------------------------------------------------------------------------------------------------
# One R process: nmath's static state carries from case to case, in this order.
rb_cases <- list(
  list(12345, 2000, 1, "frac"),         # SoupX's rounding: rbinom(n, 1, x - floor(x))
  list(12345, 500, 1, "frac0"),         # with integral entries (p = 0) among them
  list(1, 300, 1, 0.5), list(2, 300, 1, 0.999),
  list(3, 200, 10, 0.3), list(4, 200, 29, 0.97),
  list(5, 300, 100, 0.4),               # BTPE
  list(6, 300, 1000, 0.05), list(7, 300, 1e5, 0.73), list(8, 100, 200, 0.5),
  list(9, 100, 31, 0.98), list(10, 50, 0, 0.3), list(11, 50, 7, 0), list(12, 50, 7, 1)
)
lines <- character()
for (cs in rb_cases) {
  set.seed(cs[[1]])
  n <- cs[[2]]
  size <- cs[[3]]
  prob <- cs[[4]]
  if (identical(prob, "frac")) {
    x <- rexp(n, 0.3)
    prob <- x - floor(x)
  } else if (identical(prob, "frac0")) {
    x <- rexp(n, 0.3)
    idx <- sample(n, n %/% 3)
    x[idx] <- floor(x[idx])
    prob <- x - floor(x)
  }
  before <- .Random.seed
  r <- rbinom(n, size, prob)
  lines <- c(lines, paste(cs[[1]], n, hex(size), paste(hex(prob), collapse = ","), paste(r, collapse = ","),
                          paste(before, collapse = ","), paste(.Random.seed, collapse = ","), sep = "\t"))
}
write_tsv("rbinom", "seed n size prob(comma, recycled) draws .Random.seed_before .Random.seed_after", lines)

# --- collation ----------------------------------------------------------------------------------------------
pipe <- "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing"
abs <- function(p) if (startsWith(p, "/")) p else file.path(pipe, p)
tab <- rbind(read.delim("validation/soupx_datasets.tsv", stringsAsFactors = FALSE)[, c("run", "filtered")],
             read.delim("validation/soupx_panel.tsv", stringsAsFactors = FALSE)[, c("run", "filtered")])
tab <- tab[!duplicated(tab$run), ]
n_names <- 0
for (i in seq_len(nrow(tab))) {
  f <- file.path(abs(tab$filtered[i]), "features.tsv.gz")
  con <- gzfile(f, "r")
  feat <- read.delim(con, header = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character")
  names_ <- make.unique(feat[[2]])  # Read10X(gene.column = 2, unique.features = TRUE)
  lev <- levels(factor(names_))
  con <- gzfile(file.path(coll_dir, paste0(tab$run[i], ".txt.gz")), "w")
  writeLines(lev, con)
  close(con)
  n_names <- n_names + length(lev)
  if (tab$run[i] == "tenx_test") {
    writeLines(lev, file.path(out, "s0_collation_tenx_test.txt"))
  }
}
cat(sprintf("collation: %d runs, %d names\n", nrow(tab), n_names))
writeLines(c(paste("collate", Sys.getlocale("LC_COLLATE")), paste("icu", icuGetCollate("actual")),
             paste("icu_version", extSoftVersion()[["ICU"]])), file.path(coll_dir, "session.txt"))
