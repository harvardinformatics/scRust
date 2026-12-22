#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H, P4; decision H-1): the speed probe. crates/cellbender/examples/p4.rs times the
# arithmetic of one training step of CellBender's model (crates/cellbender/src/probe.rs) at each sample's own sizes
# (the production logs' features and droplets analysed, validation/cellbender_panel.tsv; tier T from M48's run of
# it) on its own counts, with 1 thread and with 16 + 16 (the probe's own and OpenBLAS's, which share the job's
# cores: m48_p4_threads.sbatch finds 32 + 32 oversubscribes them), on 32 cores of a Sapphire Rapids node (not the
# whole node: the CPU job a port would run as). OpenBLAS's production profile: OPENBLAS_CORETYPE=auto (env.sh), its own threads
# set by the probe. From the repository's top directory:
#   sbatch validation/slurm/m48_p4.sbatch
# Output: data/cellbender/m48/p4/p4_<job id>.tsv (and the log in data/cellbender/m48/logs/).
#SBATCH -J scrust-m48-p4
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -t 0-02:00:00
#SBATCH -o data/cellbender/m48/logs/p4_%j.out
#SBATCH -e data/cellbender/m48/logs/p4_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OPENBLAS_CORETYPE=auto
source ./env.sh
source validation/slurm/m48_samples.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
cargo build --release -p cellbender --example p4
mkdir -p data/cellbender/m48/p4
out=data/cellbender/m48/p4/p4_${SLURM_JOB_ID}.tsv
: > "$out"
panel=validation/cellbender_panel.tsv
for s in "${!SAMPLES[@]}"; do
    sample=${SAMPLES[$s]}
    if [ "$sample" = test ]; then
        sizes="529 383 319"      # data/cellbender/m48/runs/test/prod/cellbender.log
    else
        sizes=$(awk -F'\t' -v s="$sample" 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $1==s{print $c["features_analysed"], $c["probable_cells"]+$c["additional_barcodes"], $c["empty_droplets"]}' "$panel")
    fi
    # shellcheck disable=SC2086
    target/release/examples/p4 "$sample" "${INPUTS[$s]}" $sizes 10 1,16 | { [ -s "$out" ] && tail -n +2 || cat; } >> "$out"
done
cat "$out"
