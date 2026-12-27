#!/bin/bash
# Milestone M49 (docs/PLAN.md Part H, H5's exact rows): the port's reading, priors, trimming, chi_ambient,
# numpy's stream through training and torch's initial weights, against CellBender:
#   - T and the eight P samples: against the instrumented run's dumps (data/cellbender/m48/runs/<s>/inst/dump)
#     and the analysed indices of M48's prod output;
#   - the 30 panel samples (validation/cellbender_panel.tsv): the analysed barcodes and features against
#     the kept run's output .h5, and the quantities its log reports.
# The example crates/cellbender/examples/m49_check.rs. From the repository's top directory:
#   sbatch validation/slurm/m49_check.sbatch
# Output: data/cellbender/m49/check/checks_<job id>.tsv and data/cellbender/m49/logs/check_<job id>.out.
#SBATCH -J scrust-m49-check
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 0-02:00:00
#SBATCH -o data/cellbender/m49/logs/check_%j.out
#SBATCH -e data/cellbender/m49/logs/check_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source ./env.sh
source validation/slurm/m48_samples.sh
echo "host=$(hostname) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
cargo build -q --release -p cellbender --example m49_check
bin=target/release/examples/m49_check
out=data/cellbender/m49/check
mkdir -p "$out"
tsv="$out/checks_${SLURM_JOB_ID:-local}.tsv"
printf 'sample\tstage\tcheck\tn\tn_differ\tdetail\n' > "$tsv"
for i in "${!SAMPLES[@]}"; do
  s=${SAMPLES[$i]}
  run=data/cellbender/m48/runs/$s
  "$bin" "$s" "${INPUTS[$i]}" --dump "$run/inst/dump" --h5 "$run/prod/cellbender_$s.h5" >> "$tsv"
done
cols="features_nonzero features_analysed prior_cell_counts prior_empty_counts count_threshold probable_cells additional_barcodes empty_droplets largest_surely_empty"
tail -n +2 validation/cellbender_panel.tsv | while IFS=$'\t' read -r sample input outcome kept lr f fnz fa pc pe ct pcl ab ed lse rest; do
  kept_dir=$(printf '%s\n' "$rest" | awk -F'\t' '{print $NF}')
  "$bin" "panel:$sample" "$input" --h5 "$kept_dir/cellbender_$sample.h5" \
    --expect features_nonzero=$fnz --expect features_analysed=$fa --expect prior_cell_counts=$pc \
    --expect prior_empty_counts=$pe --expect count_threshold=$ct --expect probable_cells=$pcl \
    --expect additional_barcodes=$ab --expect empty_droplets=$ed --expect largest_surely_empty=$lse >> "$tsv"
done
echo "rows: $(($(wc -l < "$tsv") - 1)); differing: $(awk -F'\t' 'NR > 1 && $5 != 0' "$tsv" | wc -l)"
awk -F'\t' 'NR > 1 && $5 != 0' "$tsv"
