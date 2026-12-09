"""Milestone M24: the summary of validation/slurm/m24_recluster.sbatch's runs (data/scdblfinder/m24/<profile>/
<object>_<route>/), for docs/validation/scdblfinder.md. From the repository's top directory (it reads small
text files only; a login node is enough):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m24_summary.py [--tsv <file>]

Prints, per profile, the runs whose checks (a) (a_files, a_export, manifests) and (c) (c_m23) hold, and
check (b) against the saved objects: the values compared and differing per column, and for the
silhouette widths and purities the largest absolute difference (from the candidate's metadata.tsv and
the export's, the in-process run with the export); then each run's peak RSS against the two commands'
and M23's run's (checks/memory.tsv). With --tsv, one row per run.
"""

import csv
import glob
import json
import os
import sys

csv.field_size_limit(sys.maxsize)
ROOT = "data/scdblfinder/m24"
EXPORTS = "data/clustering"


def saved_dir(obj, route):
    if route == "sct":
        return f"{EXPORTS}/scdblfinder_{obj}/saved"
    kind = "testref" if obj.endswith("_test") else "rerun"
    return f"{EXPORTS}/scdblfinder_{kind}_{obj}/saved"


def column(path, name):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        return {row["barcode"]: row[name] for row in r}


def max_abs(cand, saved, name):
    a, b = column(cand, name), column(saved, name)
    d = [abs(float(a[k]) - float(b[k])) for k in a if k in b and a[k] != b[k] and a[k] != "NA" and b[k] != "NA"]
    return max(d) if d else 0.0


def main():
    tsv = sys.argv[sys.argv.index("--tsv") + 1] if "--tsv" in sys.argv else None
    rows = []
    for run in sorted(r for r in glob.glob(f"{ROOT}/*/*_*/checks") if ".partial." not in r):
        d = os.path.dirname(run)
        profile = d.split("/")[-2]
        obj, route = os.path.basename(d).rsplit("_", 1)
        checks = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(f"{run}/*.json")}
        ac = all(checks[k]["differing"] == 0 and checks[k]["files"] > 0 for k in ("a_files", "a_export", "c_m23"))
        b = checks["b_saved"]["checks"]
        diff = {c["check"]: (c["differing"], c["compared"]) for c in b if c["status"] != "not made"}
        cand = f"{d}/inprocess_export/run/singlets_clusters/metadata.tsv"
        sv = f"{saved_dir(obj, route)}/metadata.tsv"
        with open(f"{run}/memory.tsv") as f:
            mem = list(csv.DictReader(f, delimiter="\t"))[0]
        rows.append({
            "profile": profile, "object": obj, "route": route, "a_c": "identical" if ac else "DIFFER",
            "a_c_files": sum(checks[k]["files"] for k in ("a_files", "a_export", "c_m23")),
            "b_pass": checks["b_saved"]["pass"],
            "b_values": sum(n for _, n in diff.values()),
            "b_differing": {k: v[0] for k, v in diff.items() if v[0]},
            "silhouette_max_abs": max_abs(cand, sv, "silhouette_width"),
            "purity_max_abs": max_abs(cand, sv, "neighborhood_purity"),
            "inprocess_gib": int(mem["inprocess_kib"]) / 1048576, "two_scdblfinder_gib": int(mem["two_scdblfinder_kib"]) / 1048576,
            "two_cluster_gib": int(mem["two_cluster_kib"]) / 1048576, "m23_gib": int(mem["m23_kib"]) / 1048576,
        })
    for p in sorted({r["profile"] for r in rows}):
        rs = [r for r in rows if r["profile"] == p]
        print(f"== {p}: {len(rs)} runs; (a) and (c) identical in {sum(r['a_c'] == 'identical' for r in rs)}; "
              f"{sum(r['a_c_files'] for r in rs)} files; (b) identical in {sum(r['b_pass'] for r in rs)}; {sum(r['b_values'] for r in rs)} values compared")
        for r in rs:
            print(f"  {r['object']:32} {r['route']}  (a),(c) {r['a_c']}  (b) {'identical' if r['b_pass'] else r['b_differing']}"
                  f"  sil {r['silhouette_max_abs']:.3g} pur {r['purity_max_abs']:.3g}"
                  f"  peak {r['inprocess_gib']:.2f} GiB (two: {r['two_scdblfinder_gib']:.2f}, {r['two_cluster_gib']:.2f}; M23 {r['m23_gib']:.2f})")
    if tsv:
        with open(tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            keys = list(rows[0].keys())
            w.writerow(keys)
            for r in rows:
                w.writerow([json.dumps(r[k], sort_keys=True) if isinstance(r[k], dict) else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k]) for k in keys])


if __name__ == "__main__":
    main()
