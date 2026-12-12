"""Compare the saved emptyDrops object's own parts with a scrust clustering's export (milestone M31, option A).

The candidate is `scrust emptydrops --cluster --cluster-export`'s `cells_clusters/` (or `scrust cluster --counts
<cells> --percent-mt --export --log-norm-counts --metadata <cells_metadata.tsv>`'s output); the reference is an
export of the saved object or of an R direct run's object (`validation/R/export_emptydrops.R`'s `saved/`, or
`reference_emptydrops.R`'s `object/` or `cluster/`), which holds `metadata_all.tsv` (every meta.data column) and
`normalised/data.mtx.gz` (the RNA assay's data layer, scuttle's logcounts). Checks, each identical or not:

- the cells: the barcodes, in order;
- the metadata columns the saved object has besides the clustering's: nCount_originalexp, nFeature_originalexp,
  Sample, Barcode, sizeFactor and percent.mt (as text: both sides write doubles with 17 significant digits, so
  equal text is equal bits);
- the RNA data layer: `rna_logcounts.mtx.gz` against `normalised/data.mtx.gz`, the size line and every data line
  (the comment lines set aside).

Usage:
  python -I compare_saved_object.py <candidate dir> <saved dir> [--columns a,b,...] [--json <report.json>]

Exit status 0 when every check is made and identical.
"""

import csv
import gzip
import json
import sys

COLUMNS = ["nCount_originalexp", "nFeature_originalexp", "Sample", "Barcode", "sizeFactor", "percent.mt"]


def read_tsv(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    return rows[0], rows[1:]


def mtx_lines(path):
    """The size line and the data lines of a (gzipped) Matrix Market file, without the banner and comments."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return [line.rstrip("\n") for line in f if not line.startswith("%")]


def main(argv):
    args = argv[1:]
    out_json = None
    columns = COLUMNS
    pos = []
    i = 0
    while i < len(args):
        if args[i] == "--json":
            out_json = args[i + 1]
            i += 2
        elif args[i] == "--columns":
            columns = args[i + 1].split(",")
            i += 2
        else:
            pos.append(args[i])
            i += 1
    if len(pos) != 2:
        sys.stderr.write(__doc__)
        return 2
    cand, saved = pos
    checks = []

    def check(name, ok, detail=""):
        checks.append({"check": name, "identical": bool(ok), "detail": detail})
        print(f"{name}: {'identical' if ok else 'DIFFERS'}{' (' + detail + ')' if detail else ''}")

    ch, crows = read_tsv(f"{cand}/metadata.tsv")
    sh, srows = read_tsv(f"{saved}/metadata_all.tsv")
    cb, sb = [r[0] for r in crows], [r[0] for r in srows]
    check("cells", cb == sb, f"{len(sb)} saved, {len(cb)} run")
    for col in columns:
        if col not in sh:
            check(col, False, "not in the saved metadata")
            continue
        if col not in ch:
            check(col, False, "not in the run's metadata.tsv")
            continue
        a, b = [r[ch.index(col)] for r in crows], [r[sh.index(col)] for r in srows]
        nd = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
        first = next((k for k, (x, y) in enumerate(zip(a, b)) if x != y), None)
        check(col, nd == 0, "" if nd == 0 else f"{nd} differ; first at cell {first + 1}: run {a[first]!r}, saved {b[first]!r}" if first is not None else f"{nd} differ")
    a, b = mtx_lines(f"{cand}/rna_logcounts.mtx.gz"), mtx_lines(f"{saved}/normalised/data.mtx.gz")
    nd = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
    check("RNA data layer", nd == 0, f"{len(b) - 1} entries saved, {len(a) - 1} written" + ("" if nd == 0 else f"; {nd} lines differ"))
    ok = all(c["identical"] for c in checks)
    if out_json:
        with open(out_json, "w") as f:
            json.dump({"candidate": cand, "saved": saved, "identical": ok, "checks": checks}, f, indent=2)
            f.write("\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
