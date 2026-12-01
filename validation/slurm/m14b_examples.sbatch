#!/bin/bash
# Milestone M14b: the user guide's R, Python and shell examples (docs/guide/), run as written in one
# profile's runs of the guide's commands (validation/slurm/m14b_runs.sbatch). Each example runs in
# a working directory of its own holding links to every run output, so that nothing it writes lands
# in an output. R runs in the production R env with scrustio installed into a job-local library
# (never into the env), named by R_LIBS alone; Python in .envs/loaders-py, isolated, with the loader
# on its path (validation/docs/pyrun.py stands in for `python`).
#   sbatch validation/slurm/m14b_examples.sbatch <label> portable|production
# Output, never overwritten: data/m14b/examples/<label>/<profile>/: <page>_<n>.{R,py,sh} (the
# examples, from check_docs.py extract), <page>_<n>.log, status.tsv (page, n, exit status),
# versions.txt. validation/python/check_docs.py check --examples reads status.tsv.
#
#SBATCH --job-name=scrust-m14b-ex
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=0-01:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 2 ] || { echo "usage: m14b_examples.sbatch <label> portable|production" >&2; exit 2; }
label=$1 profile=$2
[ "$profile" = production ] && export OPENBLAS_CORETYPE=auto
source ./env.sh
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
PY=$root/.envs/loaders-py/bin/python
runs=$root/data/m14b/runs/$label/$profile
[ -d "$runs" ] || { echo "no $runs" >&2; exit 1; }
out=$root/data/m14b/examples/$label/$profile
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{bin,rlib,cache,work}
echo "host=$(hostname) OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} commit=$(git rev-parse --short HEAD)"

env -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$PY" -I validation/python/check_docs.py extract --out "$tmp"
env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 \
    "$R_ENV/bin/R" CMD INSTALL --no-docs --no-multiarch --library="$tmp/rlib" loaders/R/scrustio > "$tmp/install.log" 2>&1 \
    || { cat "$tmp/install.log" >&2; exit 1; }
printf '#!/bin/bash\nexec env -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 %q -I %q "$@"\n' "$PY" "$root/validation/docs/pyrun.py" > "$tmp/bin/python"
chmod +x "$tmp/bin/python"
{
    echo "R: $("$R_ENV/bin/R" --version | head -n 1)"
    echo "Python: $("$PY" --version)"
    echo "scrust: $(readlink -f "$runs/bin/scrust") $("$runs/bin/scrust" --version)"
} > "$tmp/versions.txt"

# every example in a directory of its own, with links to the runs' outputs and inputs
printf 'page\tn\tstatus\n' > "$tmp/status.tsv"
status=0
tail -n +2 "$tmp/examples.tsv" | while IFS=$'\t' read -r page n lang line file skip; do
    [ -n "$skip" ] && { printf '%s\t%s\tskipped\n' "$page" "$n" >> "$tmp/status.tsv"; continue; }
    w=$tmp/work/${file%.*}
    mkdir -p "$w"
    for e in "$runs"/*; do
        case $(basename "$e") in bin|help|runs.log|binary.txt|fingerprint.json|checks) ;; *) ln -s "$e" "$w/" ;; esac
    done
    case $lang in
        r) cmd=(Rscript "$tmp/$file") ;;
        python) cmd=(python "$tmp/$file") ;;
        sh) cmd=(bash "$tmp/$file") ;;
    esac
    set +e
    (cd "$w" && env -u R_LIBS_USER -u R_LIBS_SITE -u PERL5LIB R_LIBS="$tmp/rlib" PYTHONNOUSERSITE=1 \
        PATH="$tmp/bin:$R_ENV/bin:$PATH" MPLCONFIGDIR="$tmp/cache/mpl" NUMBA_CACHE_DIR="$tmp/cache/numba" \
        XDG_CACHE_HOME="$tmp/cache" XDG_CONFIG_HOME="$tmp/cache" HOME="$tmp/cache" \
        "${cmd[@]}") > "$tmp/${file%.*}.log" 2>&1
    s=$?
    set -e
    printf '%s\t%s\t%s\n' "$page" "$n" "$s" >> "$tmp/status.tsv"
    echo "$file (line $line): exit $s"
done
mv "$tmp" "$out"
awk -F'\t' 'NR > 1 && $3 != "0" && $3 != "skipped"' "$out/status.tsv" | sed 's/^/FAILED: /'
echo "done: $out"
