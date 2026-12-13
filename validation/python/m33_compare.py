"""M33 (docs/PLAN.md F4, F6): checks of the decontX reference runs, written as one JSON per run.

    PYTHONNOUSERSITE=1 python -I validation/python/m33_compare.py <run> [<run> ...] > report.json

For each run (validation/decontx_datasets.tsv), under data/decontx/<run>/:
- saved: each direct run's decontaminated/ against the saved object's RNA counts (export/input/: the matrix's
  dimensions and entries, the barcodes, and the row names against the export's feature names after
  CreateSeuratObject's replacement of "_" by "-"), and its
  cluster/ against the saved object's clustering (export/saved/: every metadata column both hold, the level
  files, cluster_ids.txt);
- base: the labels the direct run gave decontX (contamination.tsv's base_cluster) against the base object's
  (export/base/labels.tsv), and the export's checks of the base barcodes;
- kernels: the direct runs of the two profiles, file by file. decontX's files (everything but umap.tsv and
  cluster/) must be identical; umap.tsv's largest coordinate difference is the floor for M37 (X4); cluster/ is
  listed as identical or not. The same for the z = NULL runs (own-*), whose UMAP decides the labels;
- instrumented: the instrumented run's decontX files against the direct run of its profile, and its checks;
- summary: the facts each run recorded (K, iterations, delta, dropped cells, the probes, R's stream, time and
  peak RSS).
With --panel instead of runs: for each of the 60 runs of validation/decontx_panel.tsv, from its export, the base
object's checks (its barcodes are the filtered matrix's, in order; the number of clusters; Idents are seurat_clusters)
and that the saved object holds the filtered matrix's cells less the dropped ones the log reports.
Reads only plain files.
"""
import gzip
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DX_FILES = ["contamination.tsv", "phi.tsv.gz", "eta.tsv.gz", "loglik.txt", "decontaminated_unrounded",
            "decontaminated"]
SKIP = {"summary.json", "time_v.txt", "fingerprint_wrapper.json"}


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


def umap_diff(a, b):
    ha, ra = tsv(a)
    hb, rb = tsv(b)
    if [r[0] for r in ra] != [r[0] for r in rb]:
        return {"same_cells": False}
    d = 0.0
    nd = 0
    for x, y in zip(ra, rb):
        for i in (1, 2):
            if x[i] != y[i]:
                nd += 1
                d = max(d, abs(float(x[i]) - float(y[i])))
    span = max(abs(float(r[i])) for r in ra for i in (1, 2))
    return {"same_cells": True, "identical": nd == 0, "values_differing": nd, "values": 2 * len(ra),
            "max_abs_diff": d, "max_abs_coordinate": span}


def check_saved(run, export):
    res = {}
    mine = os.path.join(run, "decontaminated")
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


def check_base(run, export):
    hb, rb = tsv(os.path.join(export, "base", "labels.tsv"))
    lab = dict((r[0], r[1]) for r in rb)
    hc, rc = tsv(os.path.join(run, "contamination.tsv"))
    i = hc.index("base_cluster")
    return {"labels_are_base": all(lab.get(r[0]) == r[i] for r in rc), "cells": len(rc),
            "base": json.load(open(os.path.join(export, "base", "base.json")))}


def summary_facts(run):
    s = json.load(open(os.path.join(run, "summary.json")))
    r = s["result"]
    keep = ["n_cells", "n_features", "K", "z_given", "iteration", "delta", "n_loglik", "loglik_last",
            "contamination_mean", "background", "decontxcounts", "rounded", "inputs", "rng", "printed", "messages",
            "warnings", "decontx_elapsed_s", "checks"]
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
        base = os.path.join(ROOT, "data", "decontx", name)
        rdir = os.path.join(base, "runs")
        names = sorted(n for n in (os.listdir(rdir) if os.path.isdir(rdir) else []) if ".partial" not in n)
        o = {"runs": names, "summary": {n: summary_facts(os.path.join(rdir, n)) for n in names}}
        export = os.path.join(base, "export")
        for n in names:
            if n.startswith("direct-") and os.path.isdir(export):
                o.setdefault("saved", {})[n] = check_saved(os.path.join(rdir, n), export)
                o.setdefault("base", {})[n] = check_base(os.path.join(rdir, n), export)
        for kind in ("direct", "own"):
            d = {p: os.path.join(rdir, f"{kind}-{p}-c1") for p in ("portable", "production")}
            if all(os.path.isdir(v) for v in d.values()):
                o[f"kernels_{kind}"] = {
                    "decontx": compare_dirs(d["portable"], d["production"], only=DX_FILES),
                    "umap": umap_diff(os.path.join(d["portable"], "umap.tsv"), os.path.join(d["production"], "umap.tsv")),
                    "cluster": compare_dirs(d["portable"], d["production"], only=["cluster"])}
        for kind, direct in (("instrumented", "direct"), ("instrumented-own", "own")):
            for n in names:
                if not n.startswith(kind + "-") or (kind == "instrumented" and n.startswith("instrumented-own")):
                    continue
                prof = n.split("-")[-2]
                dd = os.path.join(rdir, f"{direct}-{prof}-c1")
                if os.path.isdir(dd):
                    o.setdefault("instrumented_vs_direct", {})[f"{n} vs {direct}-{prof}-c1"] = \
                        compare_dirs(os.path.join(rdir, n), dd, only=DX_FILES + ["umap.tsv"])
        report[name] = o
    json.dump(report, sys.stdout, indent=1)
    print()


def panel():
    out = {}
    with open(os.path.join(ROOT, "validation", "decontx_panel.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, x.rstrip("\n").split("\t"))) for x in f]
    for r in rows:
        e = os.path.join(ROOT, "data", "decontx", r["run"], "export")
        b = json.load(open(os.path.join(e, "base", "base.json")))
        i = json.load(open(os.path.join(e, "input", "export.json")))
        out[r["run"]] = {
            "base_barcodes_are_filtered": b["barcodes_are_filtered"], "base_clusters": b["n_clusters"],
            "idents_are_seurat_clusters": b["idents_are_seurat_clusters"],
            "saved_cells": i["n_cells"], "filtered_cells": int(r["cells"]), "dropped": int(r["dropped"]),
            "saved_is_filtered_less_dropped": i["n_cells"] == int(r["cells"]) - int(r["dropped"]),
            "saved_features_are_filtered": i["n_features"] == int(r["features"]),
            "saved_integer": i["non_integer_values"] == 0 and i["mtx_field"] == "integer"}
    keys = [k for k in next(iter(out.values())) if isinstance(next(iter(out.values()))[k], bool)]
    summary = {k: sum(v[k] for v in out.values()) for k in keys}
    summary["runs"] = len(out)
    summary["min_base_clusters"] = min(v["base_clusters"] for v in out.values())
    json.dump({"summary": summary, "runs": out}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    if sys.argv[1:] == ["--panel"]:
        panel()
    else:
        main(sys.argv[1:])
