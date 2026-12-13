"""M33: one row per decontX reference run, from the runs' summary.json and time_v.txt and m33_compare.py's report.

    PYTHONNOUSERSITE=1 python -I validation/python/m33_report.py <compare.json> > docs/validation/decontx_m33.tsv

Columns: run, tier, mode (direct, own, instrumented, instrumented-own, umap-cost), profile, cells, features, K (the
labels decontX used), iterations, delta (the last, %.17g), divergence_margin (0.001 minus the last max |delta theta|;
instrumented runs only), contamination_mean, dropped (cells rounding leaves with no counts), same_pattern (decontXcounts
keeps the input's stored entries), halves (entries of decontXcounts at an exact .5), rng_restored (R's stream after the
call is set.seed(12345)'s), printed (lines, messages and warnings the call produced), decontx_s (the call's elapsed
seconds), umap_s, umap_peak_rss_kib, decontx_peak_rss_kib (umap-cost runs: the UMAP alone and the whole call, each
with the peak reset), max_rss_kib (/usr/bin/time -v), saved_counts (decontaminated/ against the saved RNA counts;
direct runs), saved_clustering (cluster/ against the saved object's; direct runs), labels_are_base (the z given is
the base object's), checks (the instrumented run's own checks), workflow_elapsed, workflow_max_rss_kib (the rerun's
job, validation/decontx_panel.tsv; tier T has none).
"""
import json
import os
import re
import sys

D = "data/decontx"


def tsv(path, key):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return {r[key]: r for r in (dict(zip(head, line.rstrip("\n").split("\t"))) for line in f)}


def max_rss(path):
    if not os.path.exists(path):
        return ""
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", open(path).read())
    return m.group(1) if m else ""


def main(compare):
    rep = json.load(open(compare))
    ds = tsv("validation/decontx_datasets.tsv", "run")
    panel = tsv("validation/decontx_panel.tsv", "run")
    cols = ["run", "tier", "mode", "profile", "cells", "features", "K", "iterations", "delta", "divergence_margin",
            "contamination_mean", "dropped", "same_pattern", "halves", "rng_restored", "printed", "decontx_s",
            "umap_s", "umap_peak_rss_kib", "decontx_peak_rss_kib", "max_rss_kib", "saved_counts", "saved_clustering",
            "labels_are_base", "checks", "workflow_elapsed", "workflow_max_rss_kib"]
    print("\t".join(cols))
    for name in ds:
        rdir = os.path.join(D, name, "runs")
        if not os.path.isdir(rdir):
            continue
        o = rep.get(name, {})
        for run in sorted(n for n in os.listdir(rdir) if ".partial" not in n):
            d = os.path.join(rdir, run)
            mode, profile = run.rsplit("-", 2)[0], run.rsplit("-", 2)[1]
            s = json.load(open(os.path.join(d, "summary.json")))
            r = s["result"]
            row = {c: "" for c in cols}
            row.update(run=name, tier=ds[name]["tier"], mode=mode, profile=profile,
                       max_rss_kib=max_rss(os.path.join(d, "time_v.txt")),
                       workflow_elapsed=panel.get(name, {}).get("workflow_elapsed", ""),
                       workflow_max_rss_kib=panel.get(name, {}).get("workflow_max_rss_kib", ""))
            if mode == "umap-cost":
                row.update(cells=r["n_cells"], features=r["n_features"], iterations=r["iteration"],
                           decontx_s=round(r["decontx"]["elapsed_s"], 1), umap_s=round(r["umap"]["elapsed_s"], 1),
                           umap_peak_rss_kib=r["umap"]["peak_rss_kib"], decontx_peak_rss_kib=r["decontx"]["peak_rss_kib"],
                           checks=r["umap_equals_calls"])
            else:
                ch = r.get("checks", {})
                row.update(cells=r["n_cells"], features=r["n_features"], K=r["K"], iterations=r["iteration"],
                           delta=",".join(r["delta"]), divergence_margin=ch.get("divergence_margin_17g", ""),
                           contamination_mean=r["contamination_mean"], dropped=r["rounded"]["dropped"],
                           same_pattern=r["decontxcounts"]["same_pattern_as_input"],
                           halves=r["rounded"]["probes"]["n_halves"], rng_restored=r["rng"]["after_is_set_seed"],
                           printed=len(r["printed"]) + len(r["messages"]) + len(r["warnings"]),
                           decontx_s=round(r["decontx_elapsed_s"], 1),
                           checks=all(v for v in ch.values() if isinstance(v, bool)) if ch else "")
                sv = o.get("saved", {}).get(run)
                if sv:
                    row.update(saved_counts=sv["counts_identical"], saved_clustering=sv.get("clustering_identical", ""))
                b = o.get("base", {}).get(run)
                if b:
                    row["labels_are_base"] = b["labels_are_base"]
            print("\t".join(str(row[c]) for c in cols))


if __name__ == "__main__":
    main(sys.argv[1])
