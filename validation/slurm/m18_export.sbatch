#!/bin/bash
# Milestone M18 (docs/PLAN.md D4): exports of saved scDblFinder outputs (validation/R/export_scdblfinder.R),
# next to M2's and M7's exports of the same inputs (data/doubletfinder/<object>/input), which must exist.
# Reads .rds files, so it runs only as a batch job. From the repository's top directory:
#   sbatch --array=1-150 validation/slurm/m18_export.sbatch rerun
#       the full panel (validation/scdblfinder_panel.tsv, task i: data row i): the workflow's rerun after
#       its fix (RNA route); its input .rds, saved output and job log
#   sbatch validation/slurm/m18_export.sbatch testref <object> [...]
#       tier T: the workflow's test references (tests/reference_outputs/, remade after the fix, RNA
#       route; no job logs), with the test input objects
#   sbatch validation/slurm/m18_export.sbatch prefix_sct <object> [...]
#       tier T: the test references saved before the fix (SCT route), taken from the pipeline repo's git
#       history at ea053fa into data/scdblfinder/prefix_sct/ (validation/slurm/m18_prefix_sct.sh)
# Output: data/scdblfinder/<object>/export/<kind>/ (input_check.json, saved/, export_run.json,
# time_v.txt), written to a .partial directory first; an existing export is never overwritten.
# The largest objects peaked at about ... (see docs/validation/scdblfinder.md); 48 GB covers them.
#
#SBATCH --job-name=scrust-m18-export
#SBATCH -A informatics
#SBATCH --partition=shared,sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x-%A_%a.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"

PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
RSCRIPT=(env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 "$R_ENV/bin/Rscript")
kind=${1:?usage: m18_export.sbatch <rerun|testref|prefix_sct> [<object> ...]}
shift
status=0

col() {  # table object column-name
    awk -F'\t' -v o="$2" -v c="$3" 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == o { print $h[c]; exit }' "$1"
}

export_one() {  # object saved input log
    local obj=$1 saved=$2 input=$3 log=$4
    local base=data/scdblfinder/$obj/export out=data/scdblfinder/$obj/export/$kind
    [ -f "data/doubletfinder/$obj/input/matrix.mtx.gz" ] || { echo "$obj: no M2/M7 export" >&2; status=1; return; }
    [ -e "$out" ] && { echo "$out exists; not overwriting" >&2; status=1; return; }
    local partial=$out.partial.${SLURM_JOB_ID:-$$}
    rm -rf "$partial"
    mkdir -p "$partial"
    local extra=()
    [ -n "$log" ] && extra=(--log "$log")
    echo "== $obj ($kind)"
    if ! /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/export_scdblfinder.R \
            --object "$obj" --saved "$saved" --input "$input" --export "data/doubletfinder/$obj" \
            --out "$partial" "${extra[@]}"; then
        echo "$obj: export failed; partial output left in $partial" >&2
        status=1
        return
    fi
    mv "$partial" "$out"
}

case $kind in
    rerun)
        panel=validation/scdblfinder_panel.tsv
        if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
            set -- "$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == i + 1 { print $1 }' "$panel")"
        fi
        for obj in "$@"; do
            [ -n "$obj" ] && [ -n "$(col $panel "$obj" saved)" ] || { echo "not in $panel: '$obj'" >&2; status=2; continue; }
            export_one "$obj" "$PIPE/$(col $panel "$obj" saved)" "$PIPE/$(col $panel "$obj" input)" "$PIPE/$(col $panel "$obj" log)"
        done
        ;;
    testref|prefix_sct)
        for obj in "$@"; do
            rds=$(col validation/scdblfinder_datasets.tsv "$obj" rds)
            [ "$(col validation/scdblfinder_datasets.tsv "$obj" tier)" = T ] || { echo "$obj: not a tier-T object" >&2; status=2; continue; }
            if [ "$kind" = testref ]; then
                saved=$PIPE/tests/reference_outputs/testdata/results/scdblfinder/seurat_scdblfinder_$obj.rds
            else
                saved=data/scdblfinder/prefix_sct/seurat_scdblfinder_$obj.rds
            fi
            [ -f "$saved" ] || { echo "$obj: no $saved" >&2; status=1; continue; }
            export_one "$obj" "$saved" "$PIPE/$rds" ""
        done
        ;;
    *) echo "kind must be rerun, testref or prefix_sct" >&2; exit 2 ;;
esac
exit $status
