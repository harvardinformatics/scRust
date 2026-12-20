#!/bin/bash
# Milestone M14b: the user guide's runs (docs/guide/), every scrust command line it shows, run as
# written (validation/docs/runs.sh) on tier-T inputs, in one profile (portable: OPENBLAS_CORETYPE=
# Haswell; production: OpenBLAS's own kernel on Sapphire Rapids). validation/python/check_docs.py
# then checks the guide's files, columns, options and commands against them, and
# validation/slurm/m14b_examples.sbatch runs the guide's R and Python examples in them.
#   SCRUST_BIN=<copy> SCRUST_SOUPX_BIN=<copy> sbatch validation/slurm/m14b_runs.sbatch <label> portable|production
# (SCRUST_SOUPX_BIN, M46: SoupX's GPL-2-only program, put on PATH as scrust-soupx beside scrust)
# Output, never overwritten: data/m14b/runs/<label>/<profile>/: the working directory (inputs and
# every run's output), bin/scrust (a link to the binary), help/<command>.txt (each command's
# --help), fingerprint.json, runs.log, binary.txt.
#
#SBATCH --job-name=scrust-m14b-runs
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=0-01:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 2 ] || { echo "usage: m14b_runs.sbatch <label> portable|production" >&2; exit 2; }
label=$1 profile=$2
case $profile in
    portable) ;;                              # env.sh's default kernel, Haswell
    production) export OPENBLAS_CORETYPE=auto ;;
    *) echo "profile: portable or production, not '$profile'" >&2; exit 2 ;;
esac
source ./env.sh

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
[ -x "$bin" ] || { echo "no $bin" >&2; exit 1; }
soupx=$(realpath "${SCRUST_SOUPX_BIN:-target/release/scrust-soupx}")
[ -x "$soupx" ] || { echo "no $soupx" >&2; exit 1; }
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
want=$([ "$profile" = production ] && echo SapphireRapids || echo Haswell)
[ "$core" = "$want" ] || { echo "the $profile profile needs the $want kernel; this node gives '$core'" >&2; exit 1; }

out=$root/data/m14b/runs/$label/$profile
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{bin,help,input}
ln -s "$bin" "$tmp/bin/scrust"
ln -s "$soupx" "$tmp/bin/scrust-soupx"
echo "binary=$bin sha256=$(sha256sum "$bin" | cut -d' ' -f1) $("$bin" --version)" | tee "$tmp/binary.txt"
echo "binary=$soupx sha256=$(sha256sum "$soupx" | cut -d' ' -f1) $("$soupx" --version)" | tee -a "$tmp/binary.txt"
"$bin" fingerprint > "$tmp/fingerprint.json"
for c in "" doubletfinder scdblfinder emptydrops decontx sctransform pca neighbors cluster knn validate; do
    "$bin" $c --help > "$tmp/help/${c:-scrust}.txt"
done
"$soupx" --help > "$tmp/help/soupx.txt"

# the inputs (validation/docs/runs.sh)
src=$root/data/doubletfinder/soupx_tenx_test/input
given=$root/data/clustering/m15b/inputs/soupx_tenx_test
cp "$src"/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz} "$tmp/input/"
cp "$given/mt_genes.txt" "$given/metadata.tsv" "$tmp/"
mkdir -p "$tmp/raw"
cp "$root"/tests/fixtures/emptydrops/test/input/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz} "$tmp/raw/"
mkdir -p "$tmp/filtered"
cp "$root"/tests/fixtures/decontx/tenx_test/filtered/{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz} "$tmp/filtered/"
printf '[sctransform]\nvars_to_regress = ["percent.mt", "nCount_RNA"]\nmt_genes = "mt_genes.txt"\n' > "$tmp/hook.toml"
printf '[sctransform]\nvars_to_regress = ["percent.mt", "score"]\nmt_genes = "mt_genes.txt"\n' > "$tmp/re.toml"

cd "$tmp"
export PATH="$tmp/bin:$PATH"
if ! bash -x "$root/validation/docs/runs.sh" > runs.log 2>&1; then
    tail -n 30 runs.log >&2
    echo "a run failed; partial output left in $tmp" >&2
    exit 1
fi
grep -c '^+ scrust' runs.log | sed 's/^/scrust commands run: /'
# the in-process route against the commands run one after the other (docs/guide/chaining.md),
# byte for byte; summary.json as JSON without the timings, the command line and run.outdir (the
# two routes write to directories of different names)
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"
mkdir -p checks
$py "$root/validation/python/compare_runs.py" df_fly_hook df_fly/clusters --only-left pca --only-left neighbors --ignore summary.json:run.outdir \
    --json checks/inprocess_clusters.json > checks/inprocess_clusters.txt 2>&1 \
    || { cat checks/inprocess_clusters.txt >&2; echo "clusters/ differs from scrust cluster's" >&2; exit 1; }
$py "$root/validation/python/compare_runs.py" df_fly_recl df_fly/singlets_clusters --ignore summary.json:run.outdir \
    --json checks/inprocess_recluster.json > checks/inprocess_recluster.txt 2>&1 \
    || { cat checks/inprocess_recluster.txt >&2; echo "singlets_clusters/ differs from scrust cluster's" >&2; exit 1; }
$py "$root/validation/python/compare_runs.py" sdf_recl_cl sdf_recl/singlets_clusters --ignore summary.json:run.outdir \
    --json checks/inprocess_sdf_recluster.json > checks/inprocess_sdf_recluster.txt 2>&1 \
    || { cat checks/inprocess_sdf_recluster.txt >&2; echo "scdblfinder's singlets_clusters/ differs from scrust cluster's" >&2; exit 1; }
$py "$root/validation/python/compare_runs.py" ed_cells_cl ed_cl/cells_clusters --ignore summary.json:run.outdir \
    --json checks/inprocess_ed_cluster.json > checks/inprocess_ed_cluster.txt 2>&1 \
    || { cat checks/inprocess_ed_cluster.txt >&2; echo "emptydrops' cells_clusters/ differs from scrust cluster's" >&2; exit 1; }
$py "$root/validation/python/compare_runs.py" dx_decon_cl dx_cl/decontaminated_clusters --ignore summary.json:run.outdir \
    --json checks/inprocess_dx_cluster.json > checks/inprocess_dx_cluster.txt 2>&1 \
    || { cat checks/inprocess_dx_cluster.txt >&2; echo "decontx' decontaminated_clusters/ differs from scrust cluster's" >&2; exit 1; }
$py "$root/validation/python/compare_runs.py" sx_corr_cl sx_cl/corrected_clusters --ignore summary.json:run.outdir \
    --json checks/inprocess_sx_cluster.json > checks/inprocess_sx_cluster.txt 2>&1 \
    || { cat checks/inprocess_sx_cluster.txt >&2; echo "scrust-soupx's corrected_clusters/ differs from scrust cluster's" >&2; exit 1; }
# scrust decontx given the labels clustering on the fly made (docs/guide/decontx.md): the same decontX files
n=0
for f in contamination.tsv phi.tsv.gz eta.tsv.gz loglik.txt decontaminated_unrounded/matrix.mtx.gz decontaminated_unrounded/barcodes.tsv.gz \
         decontaminated_unrounded/features.tsv.gz decontaminated/matrix.mtx.gz decontaminated/barcodes.tsv.gz decontaminated/features.tsv.gz; do
    cmp -s "dx/$f" "dx_given/$f" || { echo "dx_given/$f differs from dx/$f" >&2; exit 1; }
    n=$((n + 1))
done
echo "$n of $n files identical; 0 differing" > checks/given_dx.txt
# scrust-soupx given the labels clustering on the fly made (docs/guide/soupx.md): the same SoupX files
n=0
for f in soup_profile.tsv markers.tsv estimates.tsv posterior.tsv metadata.tsv corrected_unrounded/matrix.mtx.gz corrected_unrounded/barcodes.tsv.gz \
         corrected_unrounded/features.tsv.gz corrected/matrix.mtx.gz corrected/barcodes.tsv.gz corrected/features.tsv.gz; do
    cmp -s "sx/$f" "sx_given/$f" || { echo "sx_given/$f differs from sx/$f" >&2; exit 1; }
    n=$((n + 1))
done
echo "$n of $n files identical; 0 differing" > checks/given_sx.txt
tail -n 1 checks/inprocess_*.txt
cd "$root"
mv "$tmp" "$out"
echo "done: $out"
