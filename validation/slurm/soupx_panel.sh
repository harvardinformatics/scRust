#!/bin/bash
# Writes the full panel's table for SoupX (milestone M41; docs/PLAN.md G4) to stdout: one row per SoupX
# output of the workflow's rerun of 2026-12-03 (30 samples x the tenx and emptydrops arms: the rules soupx and
# soupx_emptydrops), with its inputs, its saved object and the SLURM job that wrote it. Adapted from
# decontx_panel.sh (M33). Reads the pipeline repo's Snakemake log, samplesheet and SoupX logs (read-only), the matrices' MatrixMarket headers and barcodes files, and queries sacct and
# scontrol; reads no .rds, so a login node is enough. With data/decontx/<run>/export/base/base.json present
# (M33's export of the same base objects, which decontX and SoupX share), the base object's number of
# clusters is filled in.
# From the repository's top directory:
#   bash validation/slurm/soupx_panel.sh .snakemake/log/2026-12-03T103823.118107.snakemake.log \
#       > validation/soupx_panel.tsv
#
# - The jobs: the log's "Job <n> has been submitted with SLURM jobid <id> (log: .../rule_soupx/<sample>/<id>.log)"
#   (tenx) or ".../rule_soupx_emptydrops/<sample>/<id>.log" (emptydrops). A run submitted more than once gets its last job, which must have completed;
#   the earlier ones must have failed, and are listed in failed_jobs.
# - Columns: run (<arm>_<sample>), tier (P if in the list below, else F), arm, sample, filtered (the arm's
#   called cells: Cell Ranger's filtered_feature_bc_matrix, or the rerun's <sample>_emptydrops_filtered_matrix,
#   pipeline-relative), raw (the samplesheet's tenx_datadir + /raw_feature_bc_matrix), base (the base object:
#   seurat_filtered/filtered_seurat_tenx_<sample>.rds or emptydrops/filtered_seurat_emptydrops_<sample>.rds),
#   saved (soupx/seurat_soupx_<arm>_<sample>.rds), log (pipeline-relative); features, cells, entries (the
#   filtered matrix's header); raw_barcodes, raw_entries (the raw matrix's header); from the log: markers_tfidf,
#   markers_soup, markers_used (autoEstCont's "<n> genes passed tf-idf cut-off and <n> soup quantile filter.
#   Taking the top <n>."), estimates ("Using <n> independent estimates of rho."), rho_log ("Estimated global rho
#   of <x>", two digits), warnings (SoupX's warning lines: "Fewer than", "very high", "Extremely high"; - if
#   none), force_accept (whether the script's fallback ran); base_clusters (from M33's export, or NA); workflow_job, workflow_run (the log's time stamp), workflow_node (sacct NodeList), workflow_cpu (the
#   node's CPU-type feature, from scontrol), workflow_elapsed (sacct Elapsed), workflow_max_rss_kib (sacct
#   MaxRSS of step .0, in KiB), workflow_req_mem (sacct ReqMem), failed_jobs (job:state:ReqMem,
#   comma-separated; - if none).
# - Rows: the samplesheet's samples in order, tenx then emptydrops. It stops if a run's last job did not
#   complete with exit code 0, an earlier one did not fail, or a submitted sample is not in the samplesheet.

set -euo pipefail
PIPELINE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
TIER_P="tenx_SRR18256555 emptydrops_10xmousebrain emptydrops_sscovelli tenx_amellifera tenx_ghirsutum2 tenx_ghirsutum1 emptydrops_sc109 emptydrops_chickenamygdala"
[ $# -ge 1 ] || { echo "usage: soupx_panel.sh <snakemake log> [<snakemake log> ...]" >&2; exit 2; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for log in "$@"; do
    run=$(basename "$log" .snakemake.log)
    grep -o "has been submitted with SLURM jobid [0-9]* (log: [^)]*/rule_soupx[a-z_]*/[^/]*/[0-9]*\.log)" "$PIPELINE/$log" |
        sed -E "s#.*SLURM jobid ([0-9]+) \(log: .*/rule_soupx(_emptydrops)?/([^/]+)/[0-9]+\.log\)#\1|\2|\3#" |
        awk -F'|' -v OFS='\t' -v run="$run" '{ print ($2 == "" ? "tenx" : "emptydrops") "_" $3, $1, run }'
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

header() {  # matrix dir -> "rows<TAB>cols<TAB>entries"
    (set +o pipefail; zcat "$1/matrix.mtx.gz" 2>/dev/null | grep -v -m 1 '^%' | awk -v OFS='\t' '{ print $1, $2, $3 }')
}

# run, arm, sample, filtered, raw, base, saved, log, features, cells, entries, raw_barcodes, raw_entries,
# markers_tfidf, markers_soup, markers_used, estimates, rho_log, warnings, force_accept, clusters
for arm in tenx emptydrops; do
    tail -n +2 "$PIPELINE/samplesheet.tsv" | cut -f1,2 | while IFS=$'\t' read -r s dir; do
        r=${arm}_$s
        grep -q "^$r	" "$tmp/jobs.tsv" || continue
        raw=$dir/raw_feature_bc_matrix
        if [ "$arm" = tenx ]; then
            filtered=$dir/filtered_feature_bc_matrix
            base=results/seurat_filtered/filtered_seurat_tenx_$s.rds
            fpath=$filtered
        else
            filtered=results/emptydrops/${s}_emptydrops_filtered_matrix
            base=results/emptydrops/filtered_seurat_emptydrops_$s.rds
            fpath=$PIPELINE/$filtered
        fi
        log=results/logs/soupx/soupx_${r}.log
        f=$(header "$fpath")
        rw=$(header "$raw" | cut -f2,3)
        mk=$(sed -n 's/^\([0-9]*\) genes passed tf-idf cut-off and \([0-9]*\) soup quantile filter.  Taking the top \([0-9]*\)\.$/\1\t\2\t\3/p' "$PIPELINE/$log")
        [ "$(wc -l <<< "$mk")" = 1 ] && [ -n "$mk" ] || { echo "$r: no single marker line in $log" >&2; exit 1; }
        est=$(sed -n 's/^Using \([0-9]*\) independent estimates of rho\.$/\1/p' "$PIPELINE/$log")
        rho=$(sed -n 's/^Estimated global rho of \([0-9.]*\)$/\1/p' "$PIPELINE/$log")
        warn=$( (grep -oE 'Fewer than [0-9]+ [a-z -]+|Estimated contamination is very high \([0-9.]+\)|Extremely high contamination estimated \([0-9.e+-]+\)' "$PIPELINE/$log" || true) | paste -sd';')
        fa=$(grep -q 'retrying with forceAccept = TRUE' "$PIPELINE/$log" && echo yes || echo no)
        bj=data/decontx/$r/export/base/base.json
        k=NA
        [ -f "$bj" ] && k=$(sed -n 's/^ *"n_clusters": \([0-9]*\),\{0,1\}$/\1/p' "$bj" | head -n 1)
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$r" "$arm" "$s" "$filtered" "$raw" "$base" \
            "results/soupx/seurat_soupx_${r}.rds" "$log" "$f" "$rw" "$mk" "${est:?}" "${rho:?}" "${warn:--}" "$fa" "${k:-NA}"
    done
done > "$tmp/runs.tsv"

awk -F'\t' -v OFS='\t' -v tierp="$TIER_P" '
    BEGIN { n = split(tierp, t, " "); for (i = 1; i <= n; i++) inp[t[i]] = 1 }
    FILENAME ~ /cpu.txt$/   { split($0, f, "|"); cpu[f[1]] = f[2]; next }
    FILENAME ~ /alloc.txt$/ { split($0, f, "|"); node[f[1]] = f[2]; el[f[1]] = f[5]; mem[f[1]] = f[6]; next }
    FILENAME ~ /rss.txt$/   { split($0, f, "|"); rss[f[1]] = f[2]; next }
    FILENAME ~ /jobs.tsv$/  { job[$1] = $2; run[$1] = $3; failed[$1] = $4; next }
    FILENAME ~ /runs.tsv$/ {
        if (!header++) print "run", "tier", "arm", "sample", "filtered", "raw", "base", "saved", "log", "features", "cells",
                             "entries", "raw_barcodes", "raw_entries", "markers_tfidf", "markers_soup", "markers_used",
                             "estimates", "rho_log", "warnings", "force_accept", "base_clusters", "workflow_job",
                             "workflow_run", "workflow_node", "workflow_cpu", "workflow_elapsed", "workflow_max_rss_kib",
                             "workflow_req_mem", "failed_jobs"
        r = $1; j = job[r]
        print r, (r in inp) ? "P" : "F", $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13, $14, $15,
              $16, $17, $18, $19, $20, $21, j, run[r], node[j], cpu[node[j]], el[j], rss[j], mem[j], failed[r]
        seen++
    }
    END { if (seen != length(job)) { print "jobs of runs not in the samplesheet: " length(job) - seen > "/dev/stderr"; exit 1 } }
' "$tmp/cpu.txt" "$tmp/alloc.txt" "$tmp/rss.txt" "$tmp/jobs.tsv" "$tmp/runs.tsv"
