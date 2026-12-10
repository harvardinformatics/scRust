#!/bin/bash
# Writes the full panel's table for emptyDrops (milestone M27; docs/PLAN.md E4) to stdout: one row per
# sample of the workflow's rerun of 2026-12-03, with its raw matrix, its saved outputs and the SLURM job
# that wrote them. Reads the pipeline repo's Snakemake log and samplesheet (read-only), each raw matrix's
# MatrixMarket header and each saved barcodes file, and queries sacct and scontrol; reads no .rds, so a
# login node is enough.
# From the repository's top directory:
#   bash validation/slurm/emptydrops_panel.sh .snakemake/log/2026-12-03T103823.118107.snakemake.log \
#       > validation/emptydrops_panel.tsv
#
# - The jobs: the log's "Job <n> has been submitted with SLURM jobid <id> (log: .../rule_emptydrops/
#   <sample>/<id>.log)". A sample submitted more than once gets its last job, which must have completed;
#   the earlier ones must have failed, and are listed in failed_jobs.
# - Columns: sample, tier (P if in the list below, else F), raw (the samplesheet's tenx_datadir +
#   /raw_feature_bc_matrix), saved (the .rds), matrix (the _emptydrops_filtered_matrix directory) and log
#   (both pipeline-relative), features, barcodes, entries (the raw matrix's header), cells (lines of the
#   saved barcodes.tsv.gz), workflow_job, workflow_run (the log's time stamp), workflow_node (sacct
#   NodeList), workflow_cpu (the node's CPU-type feature, from scontrol), workflow_elapsed (sacct Elapsed),
#   workflow_max_rss_kib (sacct MaxRSS of step .0, in KiB), workflow_req_mem (sacct ReqMem), failed_jobs
#   (job:state:ReqMem, comma-separated; - if none).
# - Rows: the samplesheet's samples in order. It stops if a sample's last job did not complete with exit
#   code 0, an earlier one did not fail, or a submitted sample is not in the samplesheet.

set -euo pipefail
PIPELINE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
TIER_P="SRR18256555 sc109 10xmousebrain sscovelli amellifera ghirsutum2"
[ $# -ge 1 ] || { echo "usage: emptydrops_panel.sh <snakemake log> [<snakemake log> ...]" >&2; exit 2; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for log in "$@"; do
    run=$(basename "$log" .snakemake.log)
    grep -o "has been submitted with SLURM jobid [0-9]* (log: [^)]*/rule_emptydrops/[^/]*/[0-9]*\.log)" "$PIPELINE/$log" |
        sed -E "s#.*SLURM jobid ([0-9]+) \(log: .*/rule_emptydrops/([^/]+)/[0-9]+\.log\)#\2\t\1\t$run#"
done > "$tmp/all.tsv"

ids=$(cut -f2 "$tmp/all.tsv" | paste -sd,)
sacct -j "$ids" -X -n -P --format=JobID,NodeList,State,ExitCode,Elapsed,ReqMem > "$tmp/alloc.txt"
sacct -j "$ids" -n -P --units=K --format=JobID,MaxRSS | awk -F'|' '$1 ~ /\.0$/ { sub(/\.0$/, "", $1); sub(/K$/, "", $2); print $1 "|" $2 }' > "$tmp/rss.txt"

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

# sample, raw, features, barcodes, entries, cells, for the samples that have a job
tail -n +2 "$PIPELINE/samplesheet.tsv" | cut -f1,2 | while IFS=$'\t' read -r s dir; do
    grep -q "^$s	" "$tmp/jobs.tsv" || continue
    raw=$dir/raw_feature_bc_matrix
    dims=$(set +o pipefail; zcat "$raw/matrix.mtx.gz" 2>/dev/null | grep -v -m 1 '^%' | tr ' ' '\t')
    cells=$(zcat "$PIPELINE/results/emptydrops/${s}_emptydrops_filtered_matrix/barcodes.tsv.gz" | wc -l)
    printf '%s\t%s\t%s\t%s\n' "$s" "$raw" "$dims" "$cells"
done > "$tmp/samples.tsv"

awk -F'\t' -v OFS='\t' -v tierp="$TIER_P" '
    BEGIN { n = split(tierp, t, " "); for (i = 1; i <= n; i++) inp[t[i]] = 1 }
    FILENAME ~ /cpu.txt$/   { split($0, f, "|"); cpu[f[1]] = f[2]; next }
    FILENAME ~ /alloc.txt$/ { split($0, f, "|"); node[f[1]] = f[2]; el[f[1]] = f[5]; mem[f[1]] = f[6]; next }
    FILENAME ~ /rss.txt$/   { split($0, f, "|"); rss[f[1]] = f[2]; next }
    FILENAME ~ /jobs.tsv$/  { job[$1] = $2; run[$1] = $3; failed[$1] = $4; next }
    FILENAME ~ /samples.tsv$/ {
        if (!header++) print "sample", "tier", "raw", "saved", "matrix", "log", "features", "barcodes", "entries", "cells",
                             "workflow_job", "workflow_run", "workflow_node", "workflow_cpu", "workflow_elapsed",
                             "workflow_max_rss_kib", "workflow_req_mem", "failed_jobs"
        s = $1; j = job[s]
        print s, (s in inp) ? "P" : "F", $2, "results/emptydrops/filtered_seurat_emptydrops_" s ".rds",
              "results/emptydrops/" s "_emptydrops_filtered_matrix", "results/logs/emptydrops/emptydrops_" s ".log",
              $3, $4, $5, $6, j, run[s], node[j], cpu[node[j]], el[j], rss[j], mem[j], failed[s]
        seen++
    }
    END { if (seen != length(job)) { print "jobs of samples not in the samplesheet: " length(job) - seen > "/dev/stderr"; exit 1 } }
' "$tmp/cpu.txt" "$tmp/alloc.txt" "$tmp/rss.txt" "$tmp/jobs.tsv" "$tmp/samples.tsv"
