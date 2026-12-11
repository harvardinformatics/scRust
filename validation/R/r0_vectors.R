#!/usr/bin/env Rscript
# R0 reference vectors for emptyDrops' primitives (docs/PLAN.md E5; milestone M28), R's part:
# dqrng::generateSeedVectors (R's stream through R_unif_index(2^32)), p.adjust(method = "BH"),
# findInterval (every flag), rle (integers and doubles) and order() by an integer and a double key.
# The C++ part (pcg32, convert_seed, Boost's uniform_int, uniform_01 and discrete_distribution) is
# validation/cxx/r0_boost_vectors.cc.
#
# Reads no .rds and uses no BLAS; seconds of CPU, so a login node is enough. From the repository root:
#   R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
#   env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 \
#     "$R_ENV/bin/Rscript" validation/R/r0_vectors.R tests/fixtures/rcompat
#
# Doubles are IEEE-754 bit patterns (16 hex digits); lists comma-separated, "-" when empty; integer NA as
# "NA". Index results are R's (1-based). Lines starting with "#" describe the columns.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: r0_vectors.R <out dir>")
out <- args[[1]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(R.version$major == "4", R.version$minor == "5.3")
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
stopifnot(packageVersion("dqrng") == "0.3.2")

hex <- function(x) {
  x <- as.double(x)
  if (!length(x)) return(character())
  b <- writeBin(x, raw(), size = 8, endian = "big")
  apply(matrix(as.character(b), nrow = 8), 2, paste, collapse = "")
}
lst <- function(v) if (length(v)) paste(v, collapse = ",") else "-"
hexl <- function(x) lst(hex(x))
intl <- function(x) lst(ifelse(is.na(x), "NA", as.character(x)))
write_tsv <- function(name, header, rows) {
  path <- file.path(out, name)
  writeLines(c(paste0("# ", header), unlist(rows)), path)
  cat(sprintf("%-22s %6d lines\n", name, length(unlist(rows))))
}

# --- generateSeedVectors -------------------------------------------------------------------------------
# The workflow's call: set.seed(12345), then generateSeedVectors(10000, nwords = 2) (DropletUtils'
# .setup_pcg_state with one worker). The others vary the seed, the count and the words per seed.
seed_cases <- list(c(12345, 10000, 2), c(0, 5, 2), c(1, 3, 1), c(42, 4, 3), c(-1, 10, 4),
                   c(2147483647, 100, 2), c(1448145, 1000, 2), c(7, 0, 2))
write_tsv("r0_seed_vectors.tsv",
          "seed\tnseeds\tnwords\tthe words, seed by seed\t.Random.seed after\tthe next three uniforms",
          lapply(seed_cases, function(cs) {
            set.seed(cs[1])
            v <- dqrng::generateSeedVectors(cs[2], nwords = cs[3])
            words <- unlist(v)
            after <- .Random.seed
            paste(cs[1], cs[2], cs[3], intl(words), lst(after), hexl(runif(3)), sep = "\t")
          }))

# --- p.adjust(method = "BH") ---------------------------------------------------------------------------
set.seed(20261210)
bh_cases <- list(
  empty = numeric(0),
  one = 0.3,
  two = c(0.04, 0.01),
  ties = c(0.01, 0.02, 0.02, 0.02, 0.5, 0.5, 1),
  unif = runif(1000),
  rounded = round(runif(500), 2),
  with_na = { p <- runif(200); p[sample(200, 20)] <- NA; p },
  with_nan = { p <- runif(50); p[c(3, 17)] <- NaN; p[40] <- NA; p },
  all_na = c(NA_real_, NA_real_),
  one_left = c(NA, 0.2, NA),
  zeros = c(rep(0, 30), runif(70)),
  above_one = c(0.5, 2, 1.5, 0.1),
  infinite = c(0.1, Inf, 0.3),
  negative = c(-0.1, 0.2, 0.3),
  emptydrops_like = {
    # (n.above + 1) / 10001 with many ties, zeros where Total >= retain, NA for the untested
    n.above <- c(sample(0:20, 300, replace = TRUE), sample(0:10000, 700, replace = TRUE))
    p <- (n.above + 1) / 10001
    p[sample(1000, 100)] <- 0
    c(rep(NA, 50), p, rep(NA, 25))
  },
  tiny = c(1e-300, 5e-324, 1e-20, 0.5)
)
write_tsv("r0_p_adjust.tsv", "case\tp\tp.adjust(p, \"BH\")",
          lapply(names(bh_cases), function(nm) {
            p <- bh_cases[[nm]]
            paste(nm, hexl(p), hexl(p.adjust(p, "BH")), sep = "\t")
          }))

# --- findInterval --------------------------------------------------------------------------------------
set.seed(1)
fi_vecs <- list(
  ties = c(1, 2, 2, 2, 3, 5, 5, 8),
  one = 4,
  empty = numeric(0),
  long = sort(round(runif(60) * 100, 1)),
  curve = cumsum(c(0, sqrt(diff(log10(1:60))^2 + diff(log10(sort(rpois(60, 50) + 1, decreasing = TRUE)))^2))),
  with_inf = c(-Inf, 0, 1, Inf)
)
fi_x <- function(v) {
  pts <- if (length(v)) c(v, v + 0.5, v - 0.25, min(v) - 1, max(v) + 1) else c(0, 1)
  pts <- pts[is.finite(pts)]
  c(sample(pts), NaN, NA, -Inf, Inf, pts[1])
}
flags <- expand.grid(rc = c(FALSE, TRUE), ai = c(FALSE, TRUE), lo = c(FALSE, TRUE), na = c(FALSE, TRUE))
fi_rows <- list()
for (nm in names(fi_vecs)) {
  v <- fi_vecs[[nm]]
  x <- fi_x(v)
  for (k in seq_len(nrow(flags))) {
    f <- flags[k, ]
    r <- findInterval(x, v, rightmost.closed = f$rc, all.inside = f$ai, left.open = f$lo, checkNA = f$na)
    fi_rows[[length(fi_rows) + 1]] <- paste(nm, as.integer(f$rc), as.integer(f$ai), as.integer(f$lo), 1L,
                                            as.integer(f$na), hexl(v), hexl(x), intl(r), sep = "\t")
  }
}
# unsorted vec without the check (the result depends on ilo carried between x's), and the check's error
uns <- c(3, 1, 4, 1, 5, 9, 2, 6)
ux <- c(2.5, 0, 7, 1, 4, 10, 3)
for (lo in c(FALSE, TRUE)) {
  r <- findInterval(ux, uns, left.open = lo, checkSorted = FALSE)
  fi_rows[[length(fi_rows) + 1]] <- paste("unsorted", 0L, 0L, as.integer(lo), 0L, 1L, hexl(uns), hexl(ux),
                                          intl(r), sep = "\t")
}
e <- tryCatch(findInterval(ux, uns), error = function(e) "error")
fi_rows[[length(fi_rows) + 1]] <- paste("unsorted_checked", 0L, 0L, 0L, 1L, 1L, hexl(uns), hexl(ux),
                                        if (identical(e, "error")) "error" else intl(e), sep = "\t")
e <- tryCatch(findInterval(1, c(1, NA, 2)), error = function(e) "error")
fi_rows[[length(fi_rows) + 1]] <- paste("na_vec_checked", 0L, 0L, 0L, 1L, 1L, hexl(c(1, NA, 2)), hexl(1),
                                        if (identical(e, "error")) "error" else intl(e), sep = "\t")
write_tsv("r0_find_interval.tsv",
          "case\trightmost.closed\tall.inside\tleft.open\tcheckSorted\tcheckNA\tvec\tx\tfindInterval (or error)",
          fi_rows)

# --- rle -----------------------------------------------------------------------------------------------
set.seed(2)
rle_int <- list(
  empty = integer(0), one = 5L, runs = c(1L, 1L, 2L, 2L, 2L, 3L, 1L, 1L),
  na = c(1L, NA, NA, 1L, 1L, NA), totals = sort(rpois(2000, 3) + 100L)
)
rle_dbl <- list(
  empty = numeric(0), runs = c(0.5, 0.5, 1, 1, 1),
  zeros = c(-0, 0, 0, -0, 1), nan = c(NaN, NaN, NA, NA, 1, 1, NaN),
  sorted = sort(round(runif(500), 1))
)
rle_rows <- c(
  lapply(names(rle_int), function(nm) { r <- rle(rle_int[[nm]])
    paste("int", nm, intl(rle_int[[nm]]), intl(r$lengths), intl(r$values), sep = "\t") }),
  lapply(names(rle_dbl), function(nm) { r <- rle(rle_dbl[[nm]])
    paste("double", nm, hexl(rle_dbl[[nm]]), intl(r$lengths), hexl(r$values), sep = "\t") }))
write_tsv("r0_rle.tsv", "type\tcase\tx\tlengths\tvalues", rle_rows)

# --- order(a, b): an integer and a double key ---------------------------------------------------------
set.seed(3)
ord_cases <- list(
  empty = list(integer(0), numeric(0)),
  ties = list(c(2L, 1L, 2L, 1L, 2L), c(0.5, 0.5, -0, 0, 0.5)),
  na = list(c(1L, NA, 1L, NA, 0L), c(NA, 1, NaN, 0, 2)),
  emptydrops_like = list(as.integer(101 + rpois(3000, 20)), round(-rexp(3000) * 50, 0)),
  random = list(sample(c(-5:5, NA), 500, replace = TRUE), sample(c(runif(20), -0, 0, NA, NaN), 500, replace = TRUE))
)
write_tsv("r0_order2.tsv", "case\tinteger key\tdouble key\torder(a, b)",
          lapply(names(ord_cases), function(nm) {
            a <- ord_cases[[nm]][[1]]; b <- ord_cases[[nm]][[2]]
            paste(nm, intl(a), hexl(b), intl(order(a, b)), sep = "\t")
          }))
