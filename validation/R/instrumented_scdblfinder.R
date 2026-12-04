# Instrumented reference run of scDblFinder 1.24.10 (xgboost 3.2.0.1), the fixed workflow's call on
# the RNA counts (docs/PLAN.md D4; milestone M18): the same run as reference_scdblfinder.R, with
# every stage D4 lists dumped to <out>/stages/ and .Random.seed at each checkpoint of D2
# (lib/scdblfinder_hooks.R). Its outputs outside stages/ must equal the direct run's byte for
# byte (the hooks are passive). Run it only through validation/slurm/m18_scdblfinder.sbatch.
#
#   Rscript validation/R/instrumented_scdblfinder.R --input <export dir> --out <dir> --level full|light
#
# Levels: "full" writes every array; "light" (the largest tier-P objects) replaces the
# artificial doublets' counts and the PCA input's values by SHA-256 digests of their bytes.
# The training inputs the xgboost harness replays (q6_*) are written at both levels.

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "scdblfinder.R"))
source(file.path(here, "lib", "scdblfinder_hooks.R"))

args <- df_args(list(input = NULL, out = NULL, level = "full"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
sdf_setup()
t0 <- proc.time()[["elapsed"]]
inp <- sdf_load_input(args$input)
t_read <- proc.time()[["elapsed"]] - t0
gc()
sce <- inp$sce
sdi_init(file.path(args$out, "stages"), args$level, rownames(sce), colnames(sce))
hooks <- list(before = sdi_install, after = function() { sdi_uninstall(); sdi_finish() })
res <- sdf_run(sce, hooks = hooks)
info <- sdf_run_info(args, "instrumented_scdblfinder.R", inp$source)
info$read_input_s <- t_read
info$dump_level <- args$level
r <- sdf_write_outputs(res, sce, args$out, info)
cat(sprintf("done: %d cells, %d doublets, threshold %s\n", r$n_cells, r$n_doublets, r$threshold))
