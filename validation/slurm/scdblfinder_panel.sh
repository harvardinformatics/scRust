#!/bin/bash
# Writes the full panel's table for scDblFinder (milestone M18; docs/PLAN.md D4) to stdout: one row per
# production scDblFinder object of the workflow's rerun after its fix (RNA route), with its pipeline
# paths and the SLURM job that wrote its saved output. Reads the pipeline repo's Snakemake logs and
# samplesheet (read-only), and queries sacct and scontrol; reads no .rds, so a login node is enough.
# From the repository's top directory:
#   bash validation/slurm/scdblfinder_panel.sh <snakemake log> [<snakemake log> ...] > validation/scdblfinder_panel.tsv
# For M18, the rerun (main @ eafeafe) and its relaunch, in that order:
#   .snakemake/log/2026-12-03T103823.118107.snakemake.log .snakemake/log/2026-12-04T225100.763685.snakemake.log
#
# - The jobs: each log's "Job <n> has been submitted with SLURM jobid <id> (log: .../rule_scdblfinder
#   [_cellbender]/<wildcards>/<id>.log)", logs in the order given. An object submitted more than once
#   (out of memory, then submitted again by the relaunch) gets its last job, which must have
#   completed; the earlier ones must have failed, and are listed in failed_jobs.
# - Columns: object, tier (T/P if the object is in validation/scdblfinder_datasets.tsv, else F), arm,
#   sample, input, saved, log (pipeline-relative), workflow_job, workflow_run (the log's time stamp),
#   workflow_node (sacct NodeList), workflow_cpu (the node's CPU-type feature, from scontrol),
#   workflow_elapsed (sacct Elapsed), workflow_max_rss_kib (sacct MaxRSS of step .0, the srun that runs
#   scdblfinder.R, in KiB), workflow_req_mem (sacct ReqMem), failed_jobs (earlier jobs of the object,
#   job:state:ReqMem, comma-separated; - if none).
# - Rows: the samplesheet's samples in order, then the arms soupx_tenx, soupx_emptydrops,
#   decontx_raw_tenx, decontx_raw_emptydrops, cellbender_fromraw (as validation/doubletfinder_panel.tsv).
# It stops if an object's last job did not complete with exit code 0, or an earlier one did not fail.

set -euo pipefail
PIPELINE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
[ $# -ge 1 ] || { echo "usage: scdblfinder_panel.sh <snakemake log> [<snakemake log> ...]" >&2; exit 2; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# object, job, run, in submission order
for log in "$@"; do
    run=$(basename "$log" .snakemake.log)
    grep -o "has been submitted with SLURM jobid [0-9]* (log: [^)]*/rule_scdblfinder[a-z_]*/[^/]*/[0-9]*\.log)" "$PIPELINE/$log" |
        sed -E "s#.*SLURM jobid ([0-9]+) \(log: .*/(rule_scdblfinder[a-z_]*)/([^/]+)/[0-9]+\.log\)#\2\t\3\t\1\t$run#"
done | awk -F'\t' 'BEGIN { OFS = "\t" } { print ($1 == "rule_scdblfinder_cellbender" ? "cellbender_fromraw_" $2 : $2), $3, $4 }' > "$tmp/all.tsv"

ids=$(cut -f2 "$tmp/all.tsv" | paste -sd,)
sacct -j "$ids" -X -n -P --format=JobID,NodeList,State,ExitCode,Elapsed,ReqMem > "$tmp/alloc.txt"
sacct -j "$ids" -n -P --units=K --format=JobID,MaxRSS | awk -F'|' '$1 ~ /\.0$/ { sub(/\.0$/, "", $1); sub(/K$/, "", $2); print $1 "|" $2 }' > "$tmp/rss.txt"

# the last job of each object, and its earlier ones
awk -F'\t' -v OFS='\t' '
    FILENAME ~ /alloc.txt$/ { split($0, f, "|"); st[f[1]] = f[3]; ec[f[1]] = f[4]; mem[f[1]] = f[6]; next }
    {
        if ($1 in job) {
            j = job[$1]
            if (st[j] == "COMPLETED") { print "earlier job " j " of " $1 " completed; which wrote the output?" > "/dev/stderr"; bad = 1 }
            failed[$1] = (failed[$1] == "" ? "" : failed[$1] ",") j ":" st[j] ":" mem[j]
        }
        job[$1] = $2; run[$1] = $3
    }
    END {
        for (o in job) {
            j = job[o]
            if (st[j] != "COMPLETED" || ec[j] != "0:0") { print "last job " j " of " o ": " st[j] " " ec[j] > "/dev/stderr"; bad = 1 }
            print o, j, run[o], (o in failed) ? failed[o] : "-"
        }
        exit bad
    }' "$tmp/alloc.txt" "$tmp/all.tsv" > "$tmp/jobs.tsv"

for node in $(cut -d'|' -f2 "$tmp/alloc.txt" | sort -u); do
    feats=$(scontrol show node "$node" | sed -n 's/.*AvailableFeatures=\([^ ]*\).*/\1/p')
    cpu=$(tr ',' '\n' <<< "$feats" | grep -xE 'sapphirerapids|emeraldrapids|icelake|cascadelake|skylake|genoa|milan|rome' | head -n 1 || true)
    echo "$node|${cpu:-unknown}"
done > "$tmp/cpu.txt"

tail -n +2 "$PIPELINE/samplesheet.tsv" | cut -f1 > "$tmp/samples.txt"
awk -F'\t' 'NR > 1 { print $1 "\t" $2 }' validation/scdblfinder_datasets.tsv > "$tmp/datasets.txt"
awk -F'\t' -v OFS='\t' '
    FILENAME ~ /cpu.txt$/      { split($0, f, "|"); cpu[f[1]] = f[2]; next }
    FILENAME ~ /alloc.txt$/    { split($0, f, "|"); node[f[1]] = f[2]; el[f[1]] = f[5]; mem[f[1]] = f[6]; next }
    FILENAME ~ /rss.txt$/      { split($0, f, "|"); rss[f[1]] = f[2]; next }
    FILENAME ~ /datasets.txt$/ { ds[$1] = $2; next }
    FILENAME ~ /jobs.tsv$/     { job[$1] = $2; run[$1] = $3; failed[$1] = $4; next }
    FILENAME ~ /samples.txt$/  { order[++ns] = $1; next }
    END {
        print "object", "tier", "arm", "sample", "input", "saved", "log", "workflow_job", "workflow_run",
              "workflow_node", "workflow_cpu", "workflow_elapsed", "workflow_max_rss_kib", "workflow_req_mem", "failed_jobs"
        na = split("soupx_tenx soupx_emptydrops decontx_raw_tenx decontx_raw_emptydrops cellbender_fromraw", arms, " ")
        for (s = 1; s <= ns; s++) for (a = 1; a <= na; a++) {
            o = arms[a] "_" order[s]
            if (!(o in job)) continue
            arm = arms[a]
            if (arm == "cellbender_fromraw") input = "results/cellbender_fromraw/seurat_cellbender_fromraw_" order[s] ".rds"
            else { d = (arm ~ /^soupx/) ? "soupx" : "decontx_raw"; input = "results/" d "/seurat_" o ".rds" }
            j = job[o]
            print o, (o in ds) ? ds[o] : "F", arm, order[s], input, "results/scdblfinder/seurat_scdblfinder_" o ".rds",
                  "results/logs/scdblfinder/scdblfinder_" o ".log", j, run[o], node[j], cpu[node[j]], el[j], rss[j], mem[j], failed[o]
            n++
        }
        if (n != length(job)) { print "jobs of objects not in the samplesheet x arms: " length(job) - n > "/dev/stderr"; exit 1 }
    }' "$tmp/cpu.txt" "$tmp/alloc.txt" "$tmp/rss.txt" "$tmp/datasets.txt" "$tmp/jobs.tsv" "$tmp/samples.txt"
