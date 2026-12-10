#!/bin/bash
# Milestone M23 (docs/PLAN.md D5, D6): `scrust scdblfinder` end to end on tiers T and P, against M18's R direct
# runs of the same profile (`scrust validate scdblfinder`: the files byte for byte, the result field by field) and
# the workflow's saved outputs (the doublets, the singlets, the logged messages, singlets/ against the saved RNA
# counts); and independent of --threads (1 and 8, the files compared byte for byte). Tier T: the RNA route
# (against the 1- and 8-CPU direct runs and the test references) and the SCT route (against the SCT-route direct
# runs and the test references saved before the workflow's fix); tier P: the RNA route (against the 1-CPU direct
# runs, the production profile's 8-CPU runs, and the rerun's saved outputs). Then the teacher-forced Q7/Q8 test on
# tier P (crates/scdblfinder/tests/q78.rs, ignored by default). Submit once per profile:
#   sbatch validation/slurm/m23_tiers.sbatch portable
#   sbatch validation/slurm/m23_tiers.sbatch production
# From the repository's top directory. Output: the job log (%x-%j.sbatch.log, or --output); the runs in
# data/scdblfinder/m23/<profile>/, or $M23_OUT/<profile>/ (a later check that must leave M23's runs as they are).
#
#SBATCH --job-name=scrust-m23-tiers
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
profile=${1:?usage: m23_tiers.sbatch <portable|production>}
case $profile in
    portable) ;;
    production) export OPENBLAS_CORETYPE=auto ;;
    *) echo "profile must be portable or production" >&2; exit 2 ;;
esac
source ./env.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | sed -n 1p)" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown) OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto}"
cargo build --release -p scrust 2>&1 | tail -n 2
bin=target/release/scrust
base=${M23_OUT:-data/scdblfinder/m23}/$profile
rm -rf "$base"
mkdir -p "$base"
fail=0

# scrust scdblfinder, timed; args: output dir, then the command's options
run() {
    local out=$1
    shift
    /usr/bin/time -f "time: %e s wall, %M KiB peak RSS" "$bin" scdblfinder --out "$out" "$@" 2>&1
}
validate() {
    echo "-- validate $*"
    "$bin" validate scdblfinder "$@" 2>&1 || fail=1
}
# the files of two runs, byte for byte (the summaries differ only in their timings and command lines)
same_files() {
    local f ok=1
    for f in cells.tsv table.tsv selected_features.tsv messages.tsv singlets/matrix.mtx.gz singlets/barcodes.tsv.gz singlets/features.tsv.gz; do
        cmp -s "$1/$f" "$2/$f" || { echo "threads: $f differs between $1 and $2"; ok=0; fail=1; }
    done
    [ $ok = 1 ] && echo "threads: $1 and $2 identical (7 files)"
}

for obj in soupx_tenx_test soupx_emptydrops_test decontx_raw_tenx_test decontx_raw_emptydrops_test cellbender_fromraw_test; do
    echo "== $obj (tier T)"
    in=data/doubletfinder/$obj/input
    r=data/scdblfinder/$obj
    run "$base/$obj/rna" --counts "$in" --threads 8
    validate --candidate "$base/$obj/rna" --reference "$r/runs/direct-$profile-c1" --saved "$r/export/testref/saved"
    validate --candidate "$base/$obj/rna" --reference "$r/runs/direct-$profile-c8"
    run "$base/$obj/rna_t1" --counts "$in" --threads 1
    same_files "$base/$obj/rna" "$base/$obj/rna_t1"
    run "$base/$obj/sct" --counts "$in" --input-assay sct --threads 8
    validate --candidate "$base/$obj/sct" --reference "$r/runs/sct_direct-$profile-c1" --saved "$r/export/prefix_sct/saved"
    run "$base/$obj/sct_t1" --counts "$in" --input-assay sct --threads 1
    same_files "$base/$obj/sct" "$base/$obj/sct_t1"
done

for obj in soupx_tenx_SRR18256555 soupx_tenx_10xmousebrain soupx_emptydrops_4500871lane soupx_emptydrops_sscovelli cellbender_fromraw_ghirsutum2; do
    echo "== $obj (tier P)"
    in=data/doubletfinder/$obj/input
    r=data/scdblfinder/$obj
    run "$base/$obj/rna" --counts "$in" --threads 8
    validate --candidate "$base/$obj/rna" --reference "$r/runs/direct-$profile-c1" --saved "$r/export/rerun/saved"
    if [ -d "$r/runs/direct-$profile-c8" ]; then
        validate --candidate "$base/$obj/rna" --reference "$r/runs/direct-$profile-c8"
    fi
    run "$base/$obj/rna_t1" --counts "$in" --threads 1
    same_files "$base/$obj/rna" "$base/$obj/rna_t1"
done

echo "== Q7/Q8 teacher-forced, tier P"
cargo test --release -p scdblfinder --test q78 -- --include-ignored --nocapture q78_tier_p 2>&1 | grep -v "^ok " || fail=1
echo "m23_tiers $profile: $([ $fail = 0 ] && echo PASS || echo FAIL)"
exit $fail
