# Direct reference run of scDblFinder 1.24.10 (xgboost 3.2.0.1) as the fixed workflow calls it,
# on the RNA counts (docs/PLAN.md A4, D1 and D4; milestone M18). Run it only through
# validation/slurm/m18_scdblfinder.sbatch: an .rds input must never be read on a login node.
#
#   Rscript validation/R/reference_scdblfinder.R --input <export dir | input .rds> --out <dir> [--route rna|sct]
#
# --input is normally an export directory of the RNA counts (data/doubletfinder/<object>/input,
# made by export_doubletfinder.R). On tier T it can also be the workflow's input .rds, which goes
# through as.SingleCellExperiment(seurat, assay = "RNA") as in the workflow: the two must give
# byte-identical outputs (the input's equivalence, M18). --route sct (an .rds only) makes the call as the
# workflow made it before its fix (ea053fa: as.SingleCellExperiment(seurat), the SCT assay): the SCT
# route's interim check on tier T, against the test references saved before the fix.
# Outputs: see lib/scdblfinder.R (sdf_write_outputs).

args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args0, value = TRUE))))
source(file.path(here, "lib", "io.R"))
source(file.path(here, "lib", "doubletfinder.R"))  # df_args
source(file.path(here, "lib", "scdblfinder.R"))

args <- df_args(list(input = NULL, out = NULL, route = "rna"))
dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
sdf_setup()
t0 <- proc.time()[["elapsed"]]
inp <- sdf_load_input(args$input, args$route)
t_read <- proc.time()[["elapsed"]] - t0
gc()
res <- sdf_run(inp$sce)
info <- sdf_run_info(args, "reference_scdblfinder.R", inp$source)
info$read_input_s <- t_read
info$route <- inp$route
r <- sdf_write_outputs(res, inp$sce, args$out, info)
cat(sprintf("done: %d cells, %d doublets, threshold %s\n", r$n_cells, r$n_doublets, r$threshold))
