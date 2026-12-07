#!/bin/bash
# M18: submits validation/slurm/m18_scdblfinder.sbatch once per object, with the memory and time
# of validation/scdblfinder_datasets.tsv (instrumented runs get 1.5 times the memory and time).
# From the repository's top directory:
#   validation/slurm/m18_submit.sh <portable|production> <direct|instrumented|inputcheck|sct_direct|sct_instrumented> <cpus> \
#       <T|P|object> [...]
# "T" and "P" stand for every object of that tier. Extra sbatch options go in $M18_SBATCH_OPTS
# (for example --partition=test). Prints one line per job: job id, object, profile, mode, cpus.
set -euo pipefail
profile=$1 mode=$2 cpus=$3
shift 3
objs=()
for a in "$@"; do
    case $a in
        T|P) mapfile -t -O "${#objs[@]}" objs < <(awk -F'\t' -v t="$a" 'NR > 1 && $2 == t { print $1 }' validation/scdblfinder_datasets.tsv) ;;
        *) objs+=("$a") ;;
    esac
done
scale() {  # memory like 16G, time like 0-02:00:00 -> 1.5 times
    case $1 in
        *G) echo "$(( ${1%G} * 3 / 2 ))G" ;;
        *-*) IFS='-:' read -r d h m s <<< "$1"; t=$(( (10#$d * 24 * 60 + 10#$h * 60 + 10#$m) * 3 / 2 ));
             printf '%d-%02d:%02d:00\n' $(( t / 1440 )) $(( t % 1440 / 60 )) $(( t % 60 )) ;;
    esac
}
for obj in "${objs[@]}"; do
    row=$(awk -F'\t' -v o="$obj" '$1 == o' validation/scdblfinder_datasets.tsv)
    [ -n "$row" ] || { echo "unknown object $obj" >&2; exit 2; }
    mem=$(cut -f7 <<< "$row"); time=$(cut -f8 <<< "$row")
    if [ "$mode" = instrumented ] || [ "$mode" = sct_instrumented ]; then mem=$(scale "$mem"); time=$(scale "$time"); fi
    # shellcheck disable=SC2086
    id=$(sbatch --parsable --cpus-per-task="$cpus" --mem="$mem" --time="$time" ${M18_SBATCH_OPTS:-} \
        --job-name="m18-$mode-$profile-c$cpus-$obj" validation/slurm/m18_scdblfinder.sbatch "$profile" "$mode" "$obj")
    printf '%s\t%s\t%s\t%s\tc%s\n' "$id" "$obj" "$profile" "$mode" "$cpus"
done
