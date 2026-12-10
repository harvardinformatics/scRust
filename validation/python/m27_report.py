"""M27: one row per emptyDrops reference run, from the runs' summary.json and time_v.txt and m27_compare.py's report.

    PYTHONNOUSERSITE=1 python -I validation/python/m27_report.py <compare.json> > docs/validation/emptydrops_m27.tsv

Columns: object, tier, run (mode-profile-cpus), barcodes, kept_genes, tested, limited, retained, cells, cells_fdr0.01,
knee, inflection, rng_60000_uniforms (the stream after the call is set.seed(12345) and 60,000 uniforms), printed
(lines, messages and warnings the call produced), emptydrops_s (the call's elapsed seconds), read_s, total_s
(the script's, from the phases), max_rss_kib (/usr/bin/time -v), saved (cells/ against the saved
_filtered_matrix/: identical or not; direct runs only), harness (montecarlo_pval against R's; instrumented runs
only), checks (the instrumented run's own consistency checks), workflow_elapsed, workflow_max_rss_kib (the
rerun's job, validation/emptydrops_panel.tsv; tier T has none).
"""
import json
import os
import re
import sys

D = "data/emptydrops"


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
    ds = tsv("validation/emptydrops_datasets.tsv", "object")
    panel = tsv("validation/emptydrops_panel.tsv", "sample")
    cols = ["object", "tier", "run", "barcodes", "kept_genes", "tested", "limited", "retained", "cells", "cells_fdr0.01",
            "knee", "inflection", "rng_60000_uniforms", "printed", "emptydrops_s", "read_s", "total_s", "max_rss_kib",
            "saved", "harness", "checks", "workflow_elapsed", "workflow_max_rss_kib"]
    print("\t".join(cols))
    for obj in ds:
        o = rep.get(obj, {})
        for run in o.get("runs", []):
            d = os.path.join(D, obj, "runs", run)
            s = json.load(open(os.path.join(d, "summary.json")))
            r, info = s["result"], s["run"]
            ph = info.get("phases", {})
            saved = o.get("saved", {}).get(run, {}).get("all_identical", "")
            h = o.get("harness", {}).get(run, {})
            row = {
                "object": obj, "tier": ds[obj]["tier"], "run": run, "barcodes": r["n_barcodes"],
                "kept_genes": r["n_kept_genes"], "tested": r["n_tested"], "limited": r["n_limited"],
                "retained": r["n_retained"], "cells": r["n_cells"], "cells_fdr0.01": r["n_cells_fdr0.01"],
                "knee": r["knee_17g"], "inflection": r["inflection_17g"],
                "rng_60000_uniforms": r["rng"]["after_is_set_seed_then_uniforms"],
                "printed": len(r["printed"]) + len(r["messages"]) + len(r["warnings"]),
                "emptydrops_s": round(r["emptydrops_elapsed_s"], 1),
                "read_s": round(ph["read"]["elapsed_s"], 1) if "read" in ph else "",
                "total_s": round(max(p["elapsed_s"] for p in ph.values()), 1) if ph else round(info.get("elapsed_s", 0), 1),
                "max_rss_kib": max_rss(os.path.join(d, "time_v.txt")),
                "saved": saved, "harness": h.get("identical", ""),
                "checks": all(v for v in r.get("checks", {}).values() if isinstance(v, bool)) if "checks" in r else "",
                "workflow_elapsed": panel.get(obj, {}).get("workflow_elapsed", ""),
                "workflow_max_rss_kib": panel.get(obj, {}).get("workflow_max_rss_kib", ""),
            }
            print("\t".join(str(row[c]) for c in cols))


if __name__ == "__main__":
    main(sys.argv[1])
