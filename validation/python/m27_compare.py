"""M27 (docs/PLAN.md E4, E6): checks of the emptyDrops reference runs, written as one JSON per object.

    PYTHONNOUSERSITE=1 python -I validation/python/m27_compare.py <object> [<object> ...] > report.json

For each object (validation/emptydrops_datasets.tsv), under data/emptydrops/<object>/:
- saved: each direct run's cells/ against the workflow's saved <sample>_emptydrops_filtered_matrix/
  (decompressed: barcodes, matrix.mtx, features; on tier T the features are also checked column by column, in
  case the saved file lacked the gene ids in column 1, but pipeline 9dbbf1e refreshed it too and it is identical);
- kernels: the direct runs of the two profiles, file by file (emptyDrops' files must be identical; the
  chain's files are listed as identical or not);
- instrumented: the instrumented run's emptyDrops files against the direct runs', and its own checks;
- harness: the harness's montecarlo_pval against R's (harness/compare.json);
- export: the saved object's sizeFactor and RNA data layer (option A) and the clustering's labels against the
  production direct run's.
Reads only plain files.
"""
import gzip
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PIPE = "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing"
ED_FILES = ["emptydrops.tsv.gz", "ambient.tsv", "cells_fdr0.001.txt", "cells_fdr0.01.txt", "rng_after.npy"]
CELLS = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]


def content(path):
    """Bytes of a file, decompressed if gzipped."""
    with open(path, "rb") as f:
        b = f.read()
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


def digest(path):
    return hashlib.sha256(content(path)).hexdigest()


def datasets():
    rows = {}
    with open(os.path.join(ROOT, "validation", "emptydrops_datasets.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            rows[r["object"]] = r
    return rows


def tree(d):
    out = {}
    for base, _, files in os.walk(d):
        for name in files:
            p = os.path.join(base, name)
            out[os.path.relpath(p, d)] = p
    return out


SKIP = {"summary.json", "time_v.txt", "fingerprint_wrapper.json"}


def compare_dirs(a, b, only=None):
    ta, tb = tree(a), tree(b)
    keys = sorted(set(ta) | set(tb))
    same, differ, missing = [], [], []
    for k in keys:
        if os.path.basename(k) in SKIP or k.startswith("harness/") or k.startswith("stages/"):
            continue
        if only is not None and not any(k == o or k.startswith(o + "/") for o in only):
            continue
        if k not in ta or k not in tb:
            missing.append(k)
        elif content(ta[k]) == content(tb[k]):
            same.append(k)
        else:
            differ.append(k)
    return {"identical": len(differ) == 0 and len(missing) == 0, "n_same": len(same), "differ": differ,
            "missing": missing}


def check_saved(run, saved_dir, raw_dir, tier):
    res = {}
    for f in CELLS:
        mine = content(os.path.join(run, "cells", f))
        theirs = content(os.path.join(saved_dir, f))
        if f == "features.tsv.gz" and tier == "T":
            m = [l.split(b"\t") for l in mine.splitlines()]
            t = [l.split(b"\t") for l in theirs.splitlines()]
            raw = [l.split(b"\t") for l in content(os.path.join(raw_dir, f)).splitlines()]
            res[f] = {"identical": mine == theirs,
                      "columns_2_3_identical": [x[1:] for x in m] == [x[1:] for x in t],
                      "column_1_is_raw_ids": [x[0] for x in m] == [x[0] for x in raw],
                      "saved_column_1_is_symbol": [x[0] for x in t] == [x[1] for x in t]}
        else:
            res[f] = {"identical": mine == theirs}
    res["all_identical"] = all(v["identical"] or v.get("columns_2_3_identical", False) for v in res.values())
    return res


def tsv(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return head, [line.rstrip("\n").split("\t") for line in f]


def check_export(run, export):
    """Option A: sizeFactor and the RNA data layer; the clustering's labels and levels."""
    res = {}
    a = os.path.join(run, "object")
    b = os.path.join(export, "saved")
    if not os.path.isdir(b):
        return {"present": False}
    res["normalised_data"] = content(os.path.join(a, "normalised", "data.mtx.gz")).split(b"\n", 2)[2] == \
        content(os.path.join(b, "normalised", "data.mtx.gz")).split(b"\n", 2)[2]
    ha, ra = tsv(os.path.join(a, "metadata_all.tsv"))
    hb, rb = tsv(os.path.join(b, "metadata_all.tsv"))
    cols = {}
    for c in ha:
        if c in hb:
            ia, ib = ha.index(c), hb.index(c)
            cols[c] = len(ra) == len(rb) and all(x[ia] == y[ib] for x, y in zip(ra, rb))
    res["metadata_before_chain"] = cols
    res["saved_columns"] = hb
    cl = os.path.join(run, "cluster")
    if os.path.isdir(cl):
        hc, rc = tsv(os.path.join(cl, "metadata_all.tsv"))
        ccols = {}
        for c in hc:
            if c in hb:
                ic, ib = hc.index(c), hb.index(c)
                ccols[c] = len(rc) == len(rb) and all(x[ic] == y[ib] for x, y in zip(rc, rb))
        res["metadata_after_chain"] = ccols
        res["levels"] = {f: content(os.path.join(cl, f)) == content(os.path.join(b, f))
                         for f in ["seurat_clusters_levels.txt", "SCT_snn_res.0.8_levels.txt", "idents_levels.txt"]
                         if os.path.exists(os.path.join(b, f))}
        res["cluster_ids"] = content(os.path.join(cl, "cluster_ids.txt")) == content(os.path.join(b, "cluster_ids.txt"))
    return res


def main(objects):
    ds = datasets()
    report = {}
    for obj in objects:
        r = ds[obj]
        base = os.path.join(ROOT, "data", "emptydrops", obj)
        runs = os.path.join(base, "runs")
        names = sorted(os.listdir(runs)) if os.path.isdir(runs) else []
        names = [n for n in names if ".partial" not in n]
        o = {"runs": names}
        saved_dir = os.path.join(PIPE, r["matrix"])
        for n in names:
            run = os.path.join(runs, n)
            s = json.load(open(os.path.join(run, "summary.json")))["result"]
            o.setdefault("summary", {})[n] = {k: s.get(k) for k in [
                "n_barcodes", "n_kept_genes", "n_tested", "n_limited", "n_retained", "n_cells", "n_cells_fdr0.01",
                "knee_17g", "inflection_17g", "retain_is_knee", "total_max", "printed", "messages", "warnings"]}
            o["summary"][n]["rng"] = s["rng"]
            if "checks" in s:
                o["summary"][n]["checks"] = s["checks"]
            if n.startswith("direct-"):
                o.setdefault("saved", {})[n] = check_saved(run, saved_dir, r["raw"], r["tier"])
            h = os.path.join(run, "harness", "compare.json")
            if os.path.exists(h):
                o.setdefault("harness", {})[n] = json.load(open(h))
                o["harness"][n]["harness_json"] = json.load(open(os.path.join(run, "harness", "harness.json")))
        d = {p: os.path.join(runs, f"direct-{p}-c1") for p in ["portable", "production"]}
        if all(os.path.isdir(v) for v in d.values()):
            o["kernels_emptydrops"] = compare_dirs(d["portable"], d["production"], only=ED_FILES + ["cells", "object"])
            o["kernels_cluster"] = compare_dirs(d["portable"], d["production"], only=["cluster"])
        for p, dd in d.items():
            inst = [n for n in names if n.startswith("instrumented-")]
            if inst and os.path.isdir(dd):
                o.setdefault("instrumented_vs_direct", {})[f"{inst[0]} vs direct-{p}-c1"] = \
                    compare_dirs(os.path.join(runs, inst[0]), dd, only=ED_FILES)
        export = os.path.join(base, "export")
        for p, dd in d.items():
            if os.path.isdir(dd) and os.path.isdir(export):
                o.setdefault("export", {})[f"direct-{p}-c1"] = check_export(dd, export)
        report[obj] = o
    json.dump(report, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main(sys.argv[1:])
