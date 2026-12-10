#!/bin/bash
# M27 (docs/PLAN.md E4): builds the emptyDrops Monte Carlo harness (validation/emptydrops_harness/build.sh)
# and runs it on instrumented runs' stage dumps, comparing its result with R's montecarlo_pval output.
#   sbatch validation/slurm/m27_harness.sbatch <build dir> [<instrumented run dir> ...]
# Each run dir's harness output goes to <run dir>/harness/ (traced iterations 1, 2, 5000 and 10000), with
# compare.json: above.npy against stages/r3_mc_out.npy.
#
#SBATCH --job-name=scrust-m27-harness
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=0-01:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
B=$1
shift
[ -x "$B/emptydrops_harness" ] || bash validation/emptydrops_harness/build.sh "$B"
for run in "$@"; do
    out=$run/harness
    if [ -e "$out" ]; then echo "$out exists; not overwriting" >&2; exit 1; fi
    mkdir -p "$out.partial"
    /usr/bin/time -v -o "$out.partial/time_v.txt" "$B/emptydrops_harness" "$run/stages" "$out.partial" 1 2 5000 10000
    PYTHONNOUSERSITE=1 python3 -I - "$run/stages/r3_mc_out.npy" "$out.partial/above.npy" > "$out.partial/compare.json" <<'PY'
import sys, json, struct
def npy(p):
    b = open(p, 'rb').read()
    hl = struct.unpack('<H', b[8:10])[0]
    h = b[10:10 + hl].decode()
    d = h.split("'descr': '")[1].split("'")[0]
    return d, b[10 + hl:]
r, h = npy(sys.argv[1]), npy(sys.argv[2])
same = r[0] == h[0] and r[1] == h[1]
n = len(r[1]) // 4
diff = sum(1 for i in range(n) if r[1][4*i:4*i+4] != h[1][4*i:4*i+4]) if len(r[1]) == len(h[1]) else None
print(json.dumps({"r": sys.argv[1], "harness": sys.argv[2], "identical": same, "n": n, "positions_differing": diff}, indent=2))
PY
    cat "$out.partial/compare.json"
    mv "$out.partial" "$out"
done
