#!/bin/bash
# Milestone M50 (docs/PLAN.md Part H, H5's "Estimator" row): the estimator, the outputs and the count data out
# from CellBender's own posterior, against CellBender's files:
#   - T and the eight P samples: M48's instrumented runs (data/cellbender/m48/runs/<s>/inst; their outputs equal
#     production's byte for byte), with the noise targets against the run's dump/mckp, and cells/ against the
#     workflow's cellbendercells matrix (none for T);
#   - the 30 panel samples (validation/cellbender_panel.tsv): the kept runs in the workflow's scratch, and cells/
#     against the workflow's cellbendercells matrices.
# The example crates/cellbender/examples/m50_check.rs; our files are written to data/cellbender/m50/work/<sample>.
# From the repository's top directory:
#   sbatch validation/slurm/m50_check.sbatch
# Output: data/cellbender/m50/check/checks_<job id>.tsv and data/cellbender/m50/logs/check_<job id>.out.
#SBATCH -J scrust-m50-check
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 0-06:00:00
#SBATCH -o data/cellbender/m50/logs/check_%j.out
#SBATCH -e data/cellbender/m50/logs/check_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source ./env.sh
source validation/slurm/m48_samples.sh
echo "host=$(hostname) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
cargo build -q --release -p cellbender --example m50_check
bin=target/release/examples/m50_check
out=data/cellbender/m50/check
work=data/cellbender/m50/work
mkdir -p "$out"
tsv="$out/checks_${SLURM_JOB_ID:-local}.tsv"
printf 'sample\tstage\tcheck\tn\tn_differ\tdetail\n' > "$tsv"
cb=$pipe/results/cellbendercells
for i in "${!SAMPLES[@]}"; do
  s=${SAMPLES[$i]}
  run=data/cellbender/m48/runs/$s/inst
  cells=()
  [ -d "$cb/${s}_cellbendercells_filtered_matrix" ] && cells=(--cells "$cb/${s}_cellbendercells_filtered_matrix")
  /usr/bin/time -f "$s: %e s, %M KB" "$bin" "$s" "${INPUTS[$i]}" "$run" "$work/$s" --dump "$run/dump" "${cells[@]}" >> "$tsv"
  rm -rf "$work/$s"
done
tail -n +2 validation/cellbender_panel.tsv | while IFS=$'\t' read -r sample input rest; do
  kept_dir=$(printf '%s\n' "$rest" | awk -F'\t' '{print $NF}')
  /usr/bin/time -f "panel:$sample: %e s, %M KB" "$bin" "panel:$sample" "$input" "$kept_dir" "$work/panel_$sample" \
    --cells "$cb/${sample}_cellbendercells_filtered_matrix" >> "$tsv"
  rm -rf "$work/panel_$sample"
done
echo "rows: $(($(wc -l < "$tsv") - 1)); differing: $(awk -F'\t' 'NR > 1 && $5 != 0' "$tsv" | wc -l)"
awk -F'\t' 'NR > 1 && $5 != 0' "$tsv" | cut -c1-500
