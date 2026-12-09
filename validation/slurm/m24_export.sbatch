#!/bin/bash
# Milestone M24 (docs/PLAN.md D4, D5 "Re-clustering"): one-time exports of the saved scDblFinder objects'
# re-clustering of the singlets (scdblfinder.R after scDblFinder: SCTransform, RunPCA, FindNeighbors,
# FindClusters, add_silhouette_to_metadata): their metadata (seurat_clusters, SCT_snn_res.0.8,
# silhouette_width, neighborhood_purity, nCount_SCT, nFeature_SCT and the RNA columns) and the factors'
# levels, by validation/R/export_clustering.R at level "labels", as M15 exported DoubletFinder's. The chain
# input, the singlets' RNA counts, was exported by M18 (data/scdblfinder/<object>/export/<kind>/saved/
# singlets/); input/ links to it, and the export checks the saved object's counts against it, slot for
# slot. Reads .rds files, so it runs only as a batch job. From the repository's top directory:
#   sbatch validation/slurm/m24_export.sbatch testref <object> [...]
#       tier T: the workflow's test references (tests/reference_outputs/, remade after the fix, RNA route)
#   sbatch validation/slurm/m24_export.sbatch rerun <object> [...]
#       the workflow's rerun after its fix (RNA route; validation/scdblfinder_panel.tsv)
#   sbatch --array=1-150%50 validation/slurm/m24_export.sbatch rerun
#       the full panel (milestone M25): task i exports the table's data row i; an export already made
#       (M24's five tier-P objects) is skipped
# The test references saved before the fix (SCT route) need no export: M8's exports
# (data/clustering/scdblfinder_<object>/) hold the same singlets.
# Output: data/clustering/scdblfinder_<kind>_<object>/{input,saved}/, export_run.json and
# export_time_v.txt, written to a .partial directory first; an existing export is never overwritten.
#
#SBATCH --job-name=scrust-m24-export
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"

PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
RSCRIPT=(env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 "$R_ENV/bin/Rscript")
kind=${1:?usage: m24_export.sbatch <testref|rerun> <object> [...]}
shift
status=0
array_skip=0
if [ $# -eq 0 ] && [ "$kind" = rerun ] && [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    set -- "$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == i + 1 { print $1 }' validation/scdblfinder_panel.tsv)"
    [ -n "$1" ] || { echo "validation/scdblfinder_panel.tsv has no data row $SLURM_ARRAY_TASK_ID" >&2; exit 2; }
    array_skip=1
fi

col() {  # table object column-name
    awk -F'\t' -v o="$2" -v c="$3" 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == o { print $h[c]; exit }' "$1"
}

for obj in "$@"; do
    case $kind in
        testref)
            [ "$(col validation/scdblfinder_datasets.tsv "$obj" tier)" = T ] || { echo "$obj: not a tier-T object" >&2; status=2; continue; }
            saved=$PIPE/tests/reference_outputs/testdata/results/scdblfinder/seurat_scdblfinder_$obj.rds
            markers=$PIPE/tests/reference_outputs/testdata/results/scdblfinder/seurat_scdblfinder_${obj}_markergenes.csv
            ;;
        rerun)
            rel=$(col validation/scdblfinder_panel.tsv "$obj" saved)
            [ -n "$rel" ] || { echo "not in validation/scdblfinder_panel.tsv: '$obj'" >&2; status=2; continue; }
            saved=$PIPE/$rel
            markers=$PIPE/${rel%.rds}_markergenes.csv
            ;;
        *) echo "kind must be testref or rerun" >&2; exit 2 ;;
    esac
    name=scdblfinder_${kind}_$obj
    out=data/clustering/$name
    counts_from=data/scdblfinder/$obj/export/$kind/saved/singlets
    for f in "$saved" "$markers" "$counts_from/matrix.mtx.gz"; do
        [ -f "$f" ] || { echo "$obj: no $f" >&2; status=1; continue 2; }
    done
    if [ -e "$out" ]; then
        if [ $array_skip = 1 ]; then echo "skip $out: exists"; continue; fi
        echo "$out exists; not overwriting" >&2; status=1; continue
    fi
    partial=data/clustering/$name.partial.${SLURM_JOB_ID:-$$}
    rm -rf "$partial"
    mkdir -p "$partial"
    echo "== $name (labels) from $saved"
    if ! /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/export_clustering.R --object "$name" \
            --rds "$saved" --markers "$markers" --out "$partial" --level labels --counts-from "$counts_from"; then
        echo "$name: export failed; partial output left in $partial" >&2
        status=1
        continue
    fi
    sed -n 's/^\s*\(Elapsed (wall clock) time\|Maximum resident set size\).*: /&/p' "$partial/time_v.txt"
    # input/'s links are relative, and the partial directory sits at the same depth as the final one
    mkdir -p "$out"
    for d in input saved; do mv "$partial/$d" "$out/$d"; done
    mv "$partial/export_run.json" "$out/export_run.json"
    mv "$partial/time_v.txt" "$out/export_time_v.txt"
    rmdir "$partial"
    for f in matrix.mtx.gz barcodes.tsv.gz features.tsv.gz; do
        [ -r "$out/input/$f" ] || { echo "$out/input/$f does not resolve" >&2; status=1; }
    done
    echo "done $name"
done
exit $status
