#!/bin/bash
# M44 (docs/PLAN.md G5, G6): scrust-soupx on tiers T and P (validation/soupx_datasets.tsv, one array task per run,
# --array=1-10), as the workflow calls SoupX: the filtered and raw matrices read in place, the base object's labels
# (M33's export, data/decontx/<run>/export/base/labels.tsv). For each run:
# - at 8 threads and at 1: the files identical (summary.json aside);
# - scrust-soupx validate against M41's direct run (production profile; SoupX uses no BLAS) and against the saved
#   object's RNA counts (data/soupx/<run>/export/input/);
# - time and peak RSS (summary.json, /usr/bin/time -v).
# Submit from the repository's top directory, with the pinned binary:
#   SCRUST_SOUPX_BIN=data/soupx/m44/bin/scrust-soupx-<commit> sbatch --array=1-10 validation/slurm/m44_tiers.sbatch
# Output: data/soupx/m44/tiers/<run>/{t8,t1}/, validate.json, validate_saved.json, threads.txt, time_v_t8.txt.
#
#SBATCH --job-name=scrust-m44-tiers
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=0-01:00:00
#SBATCH --output=data/soupx/logs/m44/%x-%A_%a.log

set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
BIN=${SCRUST_SOUPX_BIN:?set SCRUST_SOUPX_BIN to the pinned binary}
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
row=$(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1 { print $1 "\t" $5 "\t" $6 }' validation/soupx_datasets.tsv)
run=$(cut -f1 <<< "$row")
abs() { case $1 in /*) echo "$1" ;; *) echo "$PIPE/$1" ;; esac; }
filtered=$(abs "$(cut -f2 <<< "$row")"); raw=$(abs "$(cut -f3 <<< "$row")")
labels=data/decontx/$run/export/base/labels.tsv
out=data/soupx/m44/tiers/$run
[ -e "$out" ] && { echo "$out exists; not overwriting" >&2; exit 1; }
partial=$out.partial.$SLURM_JOB_ID
mkdir -p "$partial"
echo "== $run on $(hostname): $(lscpu | sed -n 's/^Model name: *//p'); $BIN"
for t in 8 1; do
    /usr/bin/time -v -o "$partial/time_v_t$t.txt" "$BIN" --counts "$filtered" --raw "$raw" --clusters "$labels" \
        --out "$partial/t$t" --threads $t
done
same=yes
for f in $(cd "$partial/t8" && find . -type f ! -name summary.json | sort); do
    cmp -s "$partial/t8/$f" "$partial/t1/$f" || { same=no; echo "differs between threads: $f"; }
done
echo "identical at 8 and 1 threads: $same" | tee "$partial/threads.txt"
status=0
"$BIN" validate --out "$partial/t8" --reference "data/soupx/$run/runs/direct-production-c1" > "$partial/validate.json" || status=1
"$BIN" validate --out "$partial/t8" --saved "data/soupx/$run/export/input" > "$partial/validate_saved.json" || status=1
head -1 "$partial/validate.json" "$partial/validate_saved.json"
mv "$partial" "$out"
[ "$same" = yes ] || status=1
exit $status
