# M18 (docs/PLAN.md D3, D4, D5's Q6): compares the xgboost harness's replay of one training call
# with what R's instrumented run dumped for it (validation/R/instrumented_scdblfinder.R). Reads no
# .rds. Run through validation/slurm/m18_xgb_harness.sbatch (mode run).
#
#   Rscript validation/R/compare_xgb_harness.R --stages <run>/stages --call <k> --harness <dir>
#       --out <file.tsv>
#
# Checks (all exact):
#   cv<j>_dump, cv<j>_model  each CV booster's xgb.dump(with_stats = TRUE) text and JSON model,
#                            byte for byte
#   cv_eval                  every fold's train and test logloss of every round, as R parses the
#                            C++ string (strsplit and as.numeric, as xgb.iter.eval does), against
#                            the values R's callbacks received (compared as %.17g text: injective)
#   cv_config, final_config  the boosters' configurations (xgb.config), as R records them
#   final_dump, final_model  the final model's dump and JSON model, byte for byte
#   predictions              predict() on every row, bitwise, against the score R handed to the
#                            next doubletThresholding call (q7_threshold<k+1>_score.npy)

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args

args <- df_args(list(stages = NULL, call = NULL, harness = NULL, out = NULL))
k <- as.integer(args$call)
S <- args$stages
H <- args$harness
p <- function(...) file.path(S, sprintf(...))
same_bytes <- function(a, b) {
  file.exists(a) && file.exists(b) && identical(readBin(a, "raw", file.size(a)), readBin(b, "raw", file.size(b)))
}
# The instrumented run records a booster's configuration as
# jsonlite::toJSON(xgb.config(b), auto_unbox = TRUE, digits = NA), and xgb.config() is
# jsonlite::fromJSON() of XGBoosterSaveJsonConfig's string: the harness's raw string goes through
# the same two steps, then the texts are compared.
cfg_equal <- function(r_file, h_file) {
  h <- as.character(jsonlite::toJSON(jsonlite::fromJSON(paste(readLines(h_file, warn = FALSE), collapse = "\n")),
                                     auto_unbox = TRUE, digits = NA))
  identical(paste(readLines(r_file, warn = FALSE), collapse = "\n"), h)
}

st <- jsonlite::fromJSON(file.path(S, "stages.json"), simplifyVector = FALSE)
sc <- st$scalars[[sprintf("q6_train%d", k)]]
nfold <- length(npy_read(p("q6_train%d_fold_sizes.npy", k)))

cv_dump <- vapply(seq_len(nfold), function(j) same_bytes(p("q6_train%d_cv%d_dump.txt", k, j),
                                                      file.path(H, sprintf("cv%d_dump.txt", j))), logical(1))
cv_model <- vapply(seq_len(nfold), function(j) same_bytes(p("q6_train%d_cv%d_model.json", k, j),
                                                       file.path(H, sprintf("cv%d_model.json", j))), logical(1))
cv_config <- vapply(seq_len(nfold), function(j) cfg_equal(p("q6_train%d_cv%d_config.json", k, j),
                                                       file.path(H, sprintf("cv%d_config.json", j))), logical(1))

# The evaluation strings, parsed as xgb.iter.eval parses them.
# cv_eval.tsv: iteration, fold, then the C++ string, which itself holds tabs.
ev_lines <- strsplit(readLines(file.path(H, "cv_eval.tsv"))[-1], "\t", fixed = TRUE)
ev <- data.frame(iteration = vapply(ev_lines, `[`, "", 1), fold = vapply(ev_lines, `[`, "", 2),
                 eval = vapply(ev_lines, function(x) paste(x[-(1:2)], collapse = "\t"), ""),
                 stringsAsFactors = FALSE)
parsed <- do.call(rbind, lapply(seq_len(nrow(ev)), function(i) {
  mat <- matrix(strsplit(ev$eval[i], "\\s+|:")[[1]][-1], nrow = 2)
  data.frame(iteration = as.integer(ev$iteration[i]), fold = as.integer(ev$fold[i]),
             metric = mat[1, ], value = fmt17(as.numeric(mat[2, ])), stringsAsFactors = FALSE)
}))
r_ev <- read.delim(p("q6_train%d_cv_eval.tsv", k), colClasses = "character", quote = "")
key <- function(d) paste(d$iteration, d$fold, d$metric)
cv_eval_equal <- nrow(parsed) == nrow(r_ev) && identical(key(parsed), key(r_ev)) && identical(parsed$value, r_ev$value)

final_dump <- same_bytes(p("q6_train%d_final_dump.txt", k), file.path(H, "final_dump.txt"))
final_model <- same_bytes(p("q6_train%d_final_model.json", k), file.path(H, "final_model.json"))
final_config <- cfg_equal(p("q6_train%d_final_config.json", k), file.path(H, "final_config.json"))
r_pred <- npy_read(p("q7_threshold%d_score.npy", k + 1L))
h_pred <- npy_read(file.path(H, "predictions.npy"))
pred_equal <- identical(r_pred, h_pred, num.eq = FALSE)
pred_maxdiff <- if (length(r_pred) == length(h_pred)) max(abs(r_pred - h_pred)) else NA

n_trees <- function(f) sum(grepl("^booster\\[", readLines(f)))
res <- data.frame(
  call = k, rows = sc$rows, nfold = nfold, cv_niter = sc$cv_niter, nrounds = sc$nrounds,
  cv_dump_equal = all(cv_dump), cv_model_equal = all(cv_model), cv_config_equal = all(cv_config),
  cv_eval_values = nrow(r_ev), cv_eval_equal = cv_eval_equal,
  final_trees = n_trees(file.path(H, "final_dump.txt")),
  final_dump_equal = final_dump, final_model_equal = final_model, final_config_equal = final_config,
  predictions = length(h_pred), predictions_equal = pred_equal, predictions_max_abs_diff = pred_maxdiff,
  gradients_bytes = file.size(file.path(H, "gradients.bin")),
  all_equal = all(cv_dump, cv_model, cv_config, cv_eval_equal, final_dump, final_model, final_config, pred_equal))
tsv_write(res, args$out)
print(res)
