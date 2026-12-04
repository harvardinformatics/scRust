#!/bin/bash
# M18 (docs/PLAN.md D3, D4): the xgboost harness.
#   sbatch --cpus-per-task=8 validation/slurm/m18_xgb_harness.sbatch build
#       builds data/scdblfinder/xgb_harness/build/xgb_harness (validation/xgb_harness/build.sh)
#   sbatch [--cpus-per-task=N] validation/slurm/m18_xgb_harness.sbatch run <instrumented run dir> [...]
#       replays every training call of each instrumented run (validation/R/instrumented_scdblfinder.R)
#       that trained, and compares it with R's dumps (validation/R/compare_xgb_harness.R). Give the
#       job the CPU count of the R run it replays (xgboost's thread count follows the CPUs).
#       Output: <run dir>/$HARNESS_TAG/call<k>/ and <run dir>/$HARNESS_TAG/compare.tsv, with
#       HARNESS_TAG=harness by default; the floor's thread check replays the 1-CPU R runs with
#       --cpus-per-task=8 and HARNESS_TAG=harness-c8 (the comparison with R then shows whether
#       xgboost's trees depend on its thread count)
#
#SBATCH --job-name=scrust-m18-xgb
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
mode=$1
shift
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' cpus=${SLURM_CPUS_PER_TASK:-1}" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
RSCRIPT=(env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 "$R_ENV/bin/Rscript")
B=data/scdblfinder/xgb_harness/build
HX=$B/xgb_harness
tag=${HARNESS_TAG:-harness}

case $mode in
    build)
        validation/xgb_harness/build.sh "$PWD/$B"
        ;;
    run)
        [ -x "$HX" ] || { echo "build the harness first" >&2; exit 2; }
        for run in "$@"; do
            S=$run/stages
            [ -f "$S/stages.json" ] || { echo "no stages in $run" >&2; exit 2; }
            rm -rf "$run/$tag"
            mkdir -p "$run/$tag"
            for k in 1 2 3 4 5 6 7 8 9; do
                [ -f "$S/q6_train${k}_labels.npy" ] || break
                trained=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['scalars']['q6_train$k']['trained'])" "$S/stages.json")
                if [ "$trained" != True ]; then
                    echo "== $run call $k: R trained no model (empty training set); skipped"
                    printf 'call\tskipped\n%s\tempty training set\n' "$k" > "$run/$tag/skipped_call$k.tsv"
                    continue
                fi
                read -r niter nrounds < <(python3 -I -c "import json,sys; s=json.load(open(sys.argv[1]))['scalars']['q6_train$k']; print(s['cv_niter'], s['nrounds'])" "$S/stages.json")
                out=$run/$tag/call$k
                mkdir -p "$out"
                echo "== $run call $k: niter=$niter nrounds=$nrounds"
                /usr/bin/time -v -o "$out/time_v.txt" "$HX" \
                    --preds "$S/q6_preds.npy" --columns "$S/q6_preds_columns.txt" --excluded "$S/q6_train${k}_excluded.npy" \
                    --labels "$S/q6_train${k}_labels.npy" --folds "$S/q6_train${k}_folds.npy" \
                    --fold-sizes "$S/q6_train${k}_fold_sizes.npy" --boosters "$S/q6_train${k}_boosters.tsv" \
                    --niter "$niter" --nrounds "$nrounds" --out "$out"
                "${RSCRIPT[@]}" validation/R/compare_xgb_harness.R --stages "$S" --call "$k" \
                    --harness "$out" --out "$out/compare.tsv"
            done
            python3 -I - "$run/$tag" <<'EOF'
import glob, os, sys
d = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(d, "call*", "compare.tsv"))):
    lines = open(f).read().splitlines()
    if not rows:
        rows.append(lines[0])
    rows.extend(lines[1:])
open(os.path.join(d, "compare.tsv"), "w").write("\n".join(rows) + "\n")
EOF
        done
        ;;
    *) echo "mode must be build or run" >&2; exit 2 ;;
esac
