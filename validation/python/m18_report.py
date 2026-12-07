"""Milestone M18 (docs/PLAN.md D6): the tables of docs/validation/scdblfinder.md's M18 section, from
the files on disk. From the repository's top directory (reads no .rds):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m18_report.py \\
      --tsv docs/validation/scdblfinder_m18.tsv [--md <tables.md>]

One row per reference run (data/scdblfinder/<object>/runs/<mode>-<profile>-c<cpus>/), with:
  - the run: node, CPU, OpenBLAS kernel, CPUs, SLURM job;
  - the result: cells, features, the selected features, artificial doublets, each round's
    exclusions and training rows, the threshold, the doublets called;
  - memory and time: the workflow's call alone (wall time and the process's peak RSS when it
    returned, from summary.json), the table call, and the whole job (/usr/bin/time -v);
  - for instrumented runs, the xgboost harness: training calls replayed and reproduced exactly
    (<run>/harness/compare.tsv), and at 8 threads (<run>/harness-c8/compare.tsv);
and one row per comparison (data/scdblfinder/compare/m18/<object>/<comparison>.tsv,
validation/slurm/m18_compare.sh): whether the outputs are byte-identical, how many files differ.
"""

import argparse
import csv
import glob
import json
import os
import re


def time_v(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.strip()
        if line.startswith("Maximum resident set size"):
            out["job_max_rss_kib"] = int(line.split(":")[-1])
        elif line.startswith("Elapsed (wall clock) time"):
            t = line.split("): ")[-1].split(":")
            s = 0.0
            for x in t:
                s = s * 60 + float(x)
            out["job_wall_s"] = round(s, 1)
        elif line.startswith("User time"):
            out["job_user_s"] = float(line.split(":")[-1])
        elif line.startswith("System time"):
            out["job_sys_s"] = float(line.split(":")[-1])
    return out


def harness(run, tag):
    f = os.path.join(run, tag, "compare.tsv")
    if not os.path.exists(f):
        return "", ""
    rows = list(csv.DictReader(open(f), delimiter="\t"))
    skipped = len(glob.glob(os.path.join(run, tag, "skipped_call*.tsv")))
    eq = sum(1 for r in rows if r["all_equal"] == "TRUE")
    return f"{eq}/{len(rows)}", skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True)
    args = ap.parse_args()
    tiers = {r["object"]: r for r in csv.DictReader(open("validation/scdblfinder_datasets.tsv"), delimiter="\t")}
    rows = []
    for obj, info in tiers.items():
        for run in sorted(glob.glob(f"data/scdblfinder/{obj}/runs/*")):
            name = os.path.basename(run)
            if ".partial" in name or not os.path.exists(os.path.join(run, "summary.json")):
                continue
            m = re.match(r"(direct|instrumented|rds_direct|sct_direct)-(portable|production)-c(\d+)$", name)
            if not m:
                continue
            s = json.load(open(os.path.join(run, "summary.json")))
            r, u = s["result"], s["run"]
            fp = u.get("fingerprint", {})
            ph = u.get("phases", {})
            h1, sk1 = harness(run, "harness")
            h8, sk8 = harness(run, "harness-c8")
            row = {
                "kind": "run", "object": obj, "tier": info["tier"], "run": name, "mode": m.group(1), "route": r.get("route", "rna"),
                "profile": m.group(2), "cpus": int(m.group(3)), "slurm_job": u.get("slurm_job_id", ""),
                "node": fp.get("host", ""), "cpu_model": fp.get("cpu_model", ""),
                "openblas_core": fp.get("openblas_corename", ""),
                "cells": r["n_cells"], "features_in": r["n_features_in"],
                "selected_features": r["n_selected_features"], "artificial": r["n_artificial"],
                "exclusions": ",".join(map(str, r["exclusions_per_round"])),
                "training_rows": ",".join(map(str, r["training_rows"])),
                "trained": ",".join("T" if t else "F" for t in r["training_trained"]),
                "threshold": r["threshold"], "threshold_3": r["threshold_3"], "doublets": r["n_doublets"],
                "call_s": round(ph.get("scDblFinder", {}).get("elapsed_s", float("nan")), 2),
                "call_peak_rss_kib": ph.get("scDblFinder", {}).get("peak_rss_kib", ""),
                "rss_before_call_kib": u.get("rss_before_call_kib", ""),
                "table_call_s": round(ph.get("scDblFinder_table", {}).get("elapsed_s", float("nan")), 2),
                "read_input_s": round(u.get("read_input_s", float("nan")), 2),
                "harness_equal": h1, "harness_skipped": sk1, "harness_c8_equal": h8,
                "rng_end_sha256": r["rng_end_workflow_sha256"][:16],
                "cells_tsv_sha256": r["cells_tsv_sha256"][:16],
            }
            row.update(time_v(os.path.join(run, "time_v.txt")))
            rows.append(row)
    latest = {}
    sf = "data/scdblfinder/compare/m18/summary.tsv"
    if os.path.exists(sf):
        for line in open(sf):
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            latest[(p[0], p[1])] = p
    for (obj, label), p in sorted(latest.items()):
        kv = dict(x.split("=", 1) for x in p[2:] if "=" in x)
        rows.append({"kind": "comparison", "object": obj, "tier": tiers.get(obj, {}).get("tier", ""),
                     "run": label, "outputs_equal": kv.get("outputs_equal", ""),
                     "files_differing": kv.get("files_differing", ""), "files": kv.get("files", "")})
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    os.makedirs(os.path.dirname(os.path.abspath(args.tsv)), exist_ok=True)
    with open(args.tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {args.tsv}")


if __name__ == "__main__":
    main()
