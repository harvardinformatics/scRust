"""M41 (docs/PLAN.md G4, G6): checks of the SoupX reference runs, written as one JSON per run. Adapted from
m33_compare.py.

    PYTHONNOUSERSITE=1 python -I validation/python/m41_compare.py <run> [<run> ...] > report.json

For each run (validation/soupx_datasets.tsv), under data/soupx/<run>/:
- saved: each direct run's corrected/ against the saved object's RNA counts (export/input/: the matrix's
  dimensions and entries, the barcodes, and the row names against the export's feature names after
  CreateSeuratObject's replacement of "_" by "-"), and its cluster/ against the saved object's clustering
  (export/saved/: every metadata column both hold, the level files, cluster_ids.txt);
- base: the clusters the direct run gave SoupX (metadata.tsv's clusters) against the base object's labels (M33's
  export, data/decontx/<run>/export/base/labels.tsv), and the export's check that the base object is M33's;
- kernels: the runs of the two profiles (direct, force, cells), file by file. SoupX's files (everything but
  cluster/ and the plot) must be identical; cluster/ is listed as identical or not;
- instrumented: the instrumented run's SoupX files against the direct run of its profile, its collation probe and
  its stage facts;
- summary: the facts each run recorded (markers, estimates, rho, the stored pattern, R's stream, time and peak RSS).
With --panel instead of runs: for each of the 60 runs of validation/soupx_panel.tsv, from its export, that the saved
object holds the filtered matrix's cells and features as integers, and that its base object is M33's.
Reads only plain files.
"""
import gzip
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SX_FILES = ["soup_profile.tsv", "markers.tsv", "estimates.tsv", "posterior.tsv", "metadata.tsv",
            "corrected_unrounded", "corrected"]
SKIP = {"summary.json", "time_v.txt", "fingerprint_wrapper.json", "Rplots.pdf", "collation.json"}


def content(path):
    with open(path, "rb") as f:
        b = f.read()
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


def lines(path):
    return content(path).decode().splitlines()


def tree(d):
    out = {}
    for base, _, files in os.walk(d):
        for name in files:
            p = os.path.join(base, name)
            out[os.path.relpath(p, d)] = p
    return out


def strip_mtx_comments(b):
    """A Matrix Market file without its comment lines after the banner (the writer's metadata line)."""
    ls = b.split(b"\n")
    return b"\n".join([ls[0]] + [x for x in ls[1:] if not x.startswith(b"%")])


def same(a, b):
    ca, cb = content(a), content(b)
    if a.endswith(".mtx.gz"):
        ca, cb = strip_mtx_comments(ca), strip_mtx_comments(cb)
    return ca == cb


def compare_dirs(a, b, only=None, skip=()):
    ta, tb = tree(a), tree(b)
    same_, differ, missing = [], [], []
    for k in sorted(set(ta) | set(tb)):
        if os.path.basename(k) in SKIP or k.startswith("stages/"):
            continue
        if only is not None and not any(k == o or k.startswith(o + "/") for o in only):
            continue
        if any(k == s or k.startswith(s + "/") for s in skip):
            continue
        if k not in ta or k not in tb:
            missing.append(k)
        elif same(ta[k], tb[k]):
            same_.append(k)
        else:
            differ.append(k)
    return {"identical": not differ and not missing, "n_same": len(same_), "differ": differ, "missing": missing}


def tsv(path):
    ls = lines(path)
    head = ls[0].split("\t")
    return head, [x.split("\t") for x in ls[1:]]


def check_saved(run, export):
    res = {}
    mine = os.path.join(run, "corrected")
    theirs = os.path.join(export, "input")
    res["matrix"] = strip_mtx_comments(content(os.path.join(mine, "matrix.mtx.gz"))) == \
        strip_mtx_comments(content(os.path.join(theirs, "matrix.mtx.gz")))
    res["barcodes"] = content(os.path.join(mine, "barcodes.tsv.gz")) == content(os.path.join(theirs, "barcodes.tsv.gz"))
    rn = lines(os.path.join(mine, "rownames.txt.gz"))
    saved_rn = [x.split("\t")[1] for x in lines(os.path.join(theirs, "features.tsv.gz"))]
    res["rownames"] = rn == saved_rn
    # CreateSeuratObject replaces "_" with "-" in feature names (Seurat's own rule; the saved object's row names)
    res["rownames_seurat"] = [x.replace("_", "-") for x in rn] == saved_rn
    res["rownames_with_underscore"] = sum("_" in x for x in rn)
    res["counts_identical"] = res["matrix"] and res["barcodes"] and res["rownames_seurat"]
    cl = os.path.join(run, "cluster")
    sv = os.path.join(export, "saved")
    if os.path.isdir(cl):
        hc, rc = tsv(os.path.join(cl, "metadata.tsv"))
        hs, rs = tsv(os.path.join(sv, "metadata.tsv"))
        cols = {}
        for c in hc:
            if c in hs:
                i, j = hc.index(c), hs.index(c)
                cols[c] = len(rc) == len(rs) and all(x[i] == y[j] for x, y in zip(rc, rs))
        res["metadata"] = cols
        res["levels"] = {f: content(os.path.join(cl, f)) == content(os.path.join(sv, f))
                         for f in ["seurat_clusters_levels.txt", "SCT_snn_res.0.8_levels.txt", "idents_levels.txt"]
                         if os.path.exists(os.path.join(sv, f))}
        res["cluster_ids"] = content(os.path.join(cl, "cluster_ids.txt")) == content(os.path.join(sv, "cluster_ids.txt"))
        res["clustering_identical"] = all(cols.values()) and all(res["levels"].values()) and res["cluster_ids"]
    return res


def check_base(run, name):
    hb, rb = tsv(os.path.join(ROOT, "data", "decontx", name, "export", "base", "labels.tsv"))
    lab = dict((r[0], r[1]) for r in rb)
    hc, rc = tsv(os.path.join(run, "metadata.tsv"))
    i = hc.index("clusters")
    return {"clusters_are_base": all(lab.get(r[0]) == r[i] for r in rc), "cells": len(rc)}


def summary_facts(run):
    s = json.load(open(os.path.join(run, "summary.json")))
    r = s["result"]
    keep = ["n_cells", "n_features", "n_clusters", "rho_est", "rho_fwhm", "rho_set", "markers_used", "estimates",
            "estimates_used", "force_accept_used", "first_error", "clusters_mode", "soup", "unrounded", "rounded",
            "rounded_minus_floor", "collate", "inputs", "rng", "aec_messages", "aec_warnings", "adjust_warnings",
            "elapsed_s"]
    out = {k: r.get(k) for k in keep if k in r}
    run_ = s["run"]
    out["peak_rss_kib"] = run_.get("peak_rss_kib")
    out["phases"] = run_.get("phases")
    if r.get("cluster"):
        out["cluster"] = {k: r["cluster"].get(k) for k in ["n_clusters", "optimizer"] if k in r["cluster"]}
    return out


def main(runs):
    report = {}
    for name in runs:
        base = os.path.join(ROOT, "data", "soupx", name)
        rdir = os.path.join(base, "runs")
        names = sorted(n for n in (os.listdir(rdir) if os.path.isdir(rdir) else []) if ".partial" not in n)
        o = {"runs": names, "summary": {n: summary_facts(os.path.join(rdir, n)) for n in names}}
        export = os.path.join(base, "export")
        for n in names:
            if n.startswith("direct-") and os.path.isdir(export):
                o.setdefault("saved", {})[n] = check_saved(os.path.join(rdir, n), export)
            if n.startswith(("direct-", "force-", "cells-", "instrumented-")):
                o.setdefault("base", {})[n] = check_base(os.path.join(rdir, n), name)
        if os.path.isdir(export):
            o["export_base"] = json.load(open(os.path.join(export, "base", "base.json")))
        for kind in ("direct", "force", "cells"):
            d = {p: os.path.join(rdir, f"{kind}-{p}-c1") for p in ("portable", "production")}
            if all(os.path.isdir(v) for v in d.values()):
                o[f"kernels_{kind}"] = {"soupx": compare_dirs(d["portable"], d["production"], only=SX_FILES),
                                        "cluster": compare_dirs(d["portable"], d["production"], only=["cluster"])}
        for n in names:
            if not n.startswith("instrumented-"):
                continue
            prof = n.split("-")[-2]
            dd = os.path.join(rdir, f"direct-{prof}-c1")
            sj = json.load(open(os.path.join(rdir, n, "summary.json")))
            o.setdefault("instrumented", {})[n] = {"stages": sj.get("stages")}
            if os.path.isdir(dd):
                o["instrumented"][n]["vs_direct"] = compare_dirs(os.path.join(rdir, n), dd, only=SX_FILES)
        report[name] = o
    json.dump(report, sys.stdout, indent=1)
    print()


def panel():
    out = {}
    with open(os.path.join(ROOT, "validation", "soupx_panel.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, x.rstrip("\n").split("\t"))) for x in f]
    for r in rows:
        e = os.path.join(ROOT, "data", "soupx", r["run"], "export")
        b = json.load(open(os.path.join(e, "base", "base.json")))
        i = json.load(open(os.path.join(e, "input", "export.json")))
        out[r["run"]] = {
            "base_is_m33s": b["same_as_m33"],
            "saved_cells": i["n_cells"], "filtered_cells": int(r["cells"]),
            "saved_is_filtered": i["n_cells"] == int(r["cells"]),
            "saved_features_are_filtered": i["n_features"] == int(r["features"]),
            "saved_integer": i["non_integer_values"] == 0 and i["mtx_field"] == "integer",
            "saved_explicit_zeros": i["explicit_zeros"]}
    keys = [k for k in next(iter(out.values())) if isinstance(next(iter(out.values()))[k], bool)]
    summary = {k: sum(v[k] for v in out.values()) for k in keys}
    summary["runs"] = len(out)
    summary["runs_with_explicit_zeros"] = sum(v["saved_explicit_zeros"] > 0 for v in out.values())
    json.dump({"summary": summary, "runs": out}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    if sys.argv[1:] == ["--panel"]:
        panel()
    else:
        main(sys.argv[1:])
