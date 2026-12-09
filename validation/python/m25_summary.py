"""Milestone M25: the summary of validation/slurm/m25_panel.sbatch's 150 runs (data/scdblfinder/m25/<object>/),
for docs/validation/scdblfinder.md. From the repository's top directory (it reads small text files only; a
login node is enough):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m25_summary.py [--tsv docs/validation/scdblfinder_m25.tsv]

Prints the checks over the panel (saved, a_files, b_saved, manifests: each run's own, and the manifests
check of validation/slurm/m25_manifests.sbatch, checks/manifests.txt), the values compared, and scrust's
time and peak memory with --recluster against the workflow job's (validation/scdblfinder_panel.tsv), by
arm and overall. With --tsv, one row per object, in the panel's order.
"""

import csv
import json
import os
import statistics
import sys

PANEL = "validation/scdblfinder_panel.tsv"
ROOT = "data/scdblfinder/m25"


def seconds(t):
    """`/usr/bin/time`'s and sacct's [h:]mm:ss[.ss] as seconds."""
    parts = [float(x) for x in t.split(":")]
    s = 0.0
    for p in parts:
        s = s * 60 + p
    return s


def time_v(path):
    out = {}
    with open(path) as f:
        for line in f:
            k, _, v = line.strip().rpartition(": ")
            if k == "Elapsed (wall clock) time (h:mm:ss or m:ss)":
                out["wall_s"] = seconds(v)
            elif k == "Maximum resident set size (kbytes)":
                out["peak_kib"] = int(v)
    return out


def main():
    tsv = sys.argv[sys.argv.index("--tsv") + 1] if "--tsv" in sys.argv else None
    with open(PANEL, newline="") as f:
        panel = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    rows = []
    for p in panel:
        obj = p["object"]
        d = f"{ROOT}/{obj}"
        if not os.path.isdir(f"{d}/checks"):
            rows.append({"object": obj, "arm": p["arm"], "pass": "missing"})
            continue
        saved = json.load(open(f"{d}/checks/saved.json"))
        a = json.load(open(f"{d}/checks/a_files.json"))
        b = json.load(open(f"{d}/checks/b_saved.json"))
        man_path = f"{d}/checks/manifests.txt"
        man = None
        if os.path.exists(man_path):
            text = open(man_path).read()
            man = text.count("pass:") == 2 and "not in the manifest" not in text and "FAIL" not in text
        s = json.load(open(f"{d}/inprocess/run/summary.json"))
        res = s["result"]
        ti, tw = time_v(f"{d}/time_inprocess.txt"), seconds(p["workflow_elapsed"])
        row = {
            "object": obj, "tier": p["tier"], "arm": p["arm"], "sample": p["sample"],
            "cells": res["recluster"]["n_cells"] + res["n_doublets"], "doublets": res["n_doublets"],
            "singlets": res["recluster"]["n_cells"], "clusters": res["recluster"]["n_clusters"],
            "saved": "identical" if saved["pass"] else "DIFFERS",
            "saved_checks": len(saved["checks"]), "saved_values": sum(c["n"] for c in saved["checks"]),
            "a_files": "identical" if a["differing"] == 0 and a["files"] > 0 else "DIFFERS", "a_files_n": a["files"],
            "b_saved": "identical" if b["pass"] else "DIFFERS", "b_values": sum(c["compared"] for c in b["checks"]),
            "manifests": {True: "pass", False: "FAIL", None: "not made"}[man],
            "workflow_job": p["workflow_job"], "workflow_node": p["workflow_node"],
            "workflow_wall_s": tw, "workflow_max_rss_kib": int(p["workflow_max_rss_kib"]),
            "threads": s["run"]["threads"], "wall_s": ti["wall_s"], "peak_rss_kib": ti["peak_kib"],
        }
        row["pass"] = all(row[k] in ("identical", "pass") for k in ("saved", "a_files", "b_saved", "manifests"))
        row["speedup"] = tw / ti["wall_s"]
        row["memory_ratio"] = ti["peak_kib"] / row["workflow_max_rss_kib"]
        rows.append(row)
    done = [r for r in rows if r["pass"] != "missing"]
    print(f"{len(done)} of {len(rows)} runs; pass {sum(r['pass'] is True for r in done)}")
    for k in ("saved", "a_files", "b_saved", "manifests"):
        print(f"  {k}: " + ", ".join(f"{v} {sum(r[k] == v for r in done)}" for v in sorted({r[k] for r in done})))
    print(f"  saved values {sum(r['saved_values'] for r in done)}; a_files files {sum(r['a_files_n'] for r in done)}; "
          f"b_saved values {sum(r['b_values'] for r in done)}")
    print(f"  doublets {sum(r['doublets'] for r in done)} of {sum(r['cells'] for r in done)} cells")
    for arm in [None] + sorted({r["arm"] for r in done}):
        rs = [r for r in done if arm is None or r["arm"] == arm]
        sp, mr = [r["speedup"] for r in rs], [r["memory_ratio"] for r in rs]
        print(f"  {arm or 'all':22} n={len(rs):3}  time: workflow / scrust median {statistics.median(sp):.1f}x "
              f"(min {min(sp):.1f}x, max {max(sp):.1f}x); peak: scrust / workflow median {statistics.median(mr):.2f} "
              f"(max {max(mr):.2f}); scrust total {sum(r['wall_s'] for r in rs) / 3600:.2f} h, "
              f"workflow total {sum(r['workflow_wall_s'] for r in rs) / 3600:.2f} h")
    big = sorted(done, key=lambda r: -r["cells"])[:5]
    print("  the five largest:")
    for r in big:
        print(f"    {r['object']:40} {r['cells']:7} cells  scrust {r['wall_s']:.0f} s, {r['peak_rss_kib'] / 1048576:.2f} GiB"
              f"  workflow {r['workflow_wall_s']:.0f} s, {r['workflow_max_rss_kib'] / 1048576:.2f} GiB")
    if tsv:
        keys = [k for k in done[0].keys()]
        with open(tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(keys)
            for r in rows:
                w.writerow([(f"{r[k]:.4g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys])


if __name__ == "__main__":
    main()
