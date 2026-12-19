"""Check the user guide (docs/guide/) against real outputs (milestone M14b; docs/PLAN.md A7 step 7).

The guide names files, columns, roles, formats, options, commands and code examples. This script
checks each against runs of scrust that executed the guide's command lines as written
(validation/docs/runs.sh, run by validation/slurm/m14b_runs.sbatch in both profiles), and reads the
results of the guide's R and Python examples (validation/slurm/m14b_examples.sbatch) and of the
Mermaid render (validation/docs/render_mermaid.sh). Every later milestone that adds or changes a
tool, a file or a loader updates the guide and runs this again.

Checks (each one row of the report):
- tables: every Markdown table row has as many cells as its header (an unescaped `|` inside a
  code span splits a cell on GitHub);
- links: every relative link resolves to a file of the repository, and its `#anchor` to a heading
  of the target page (GitHub's slugs);
- paths: every repository path the guide names in a code span (validation/..., docs/..., loaders/...,
  crates/..., envs/...) exists;
- outputs: each command page's output table (header `path | role | format | columns | written`),
  against the runs of that command in every profile: every file the runs wrote matches a row,
  every row matches a file of some run, the manifest's role is one the row names, its format is
  the row's, and every table's header line matches the row's columns (optional groups in [...],
  `<x>` a name part, `...` a repeated column, an italic placeholder any further columns);
- options: every `--option` a page names is an option of some scrust command (`--help`), and every
  option of the page's command is named on its page; each `scrust <command>` line in a bash block
  uses only that command's options;
- commands: every `scrust ...` line in a bash block is one of runs.sh's lines (so it ran as
  written), unless it holds a `<placeholder>`;
- toml: every toml block parses, with the sections and keys `scrust cluster --params` takes
  (crates/cluster/src/chain_params.rs's TOML_KEYS);
- examples: every r, python and runnable bash block (other than scrust lines, which runs.sh ran) ran
  without error in both profiles' runs, unless marked `<!-- check: skip (reason) -->`;
- mermaid: every mermaid block rendered.

Usage:
  python -I check_docs.py extract --out <dir>
      writes the examples to run: <dir>/<page>_<n>.{R,py,sh} and examples.tsv
  python -I check_docs.py check --runs data/m14b/runs/<label> [--examples data/m14b/examples/<label>]
                         [--mermaid <render dir>] [--json <file>] [--tsv <file>] [--markdown <file>]
Exit status 0 when every check holds.
"""

import argparse
import fnmatch
import glob
import gzip
import json
import os
import re
import sys
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GUIDE = os.path.join(ROOT, "docs", "guide")
PROFILES = ("portable", "production")

# Each command page, its command and the runs (validation/docs/runs.sh's output directories) that
# its output table must describe. A nested output belongs to the cluster page.
PAGES = {
    "cluster.md": ("cluster", ["cl", "export", "cl_regress", "cl_sct", "cl_pca", "cl_snn", "cl_snn_only", "cl_res",
                               "cl_dump", "df_singlets_cl", "df_fly_hook", "df_fly_recl", "df_fly/clusters",
                               "df_fly/singlets_clusters", "sdf_recl/singlets_clusters", "sdf_recl_cl",
                               "ed_cl/cells_clusters", "ed_cells_cl", "dx/clusters", "dx_cl/clusters",
                               "dx_cl/decontaminated_clusters", "dx_ed/clusters", "dx_decon_cl", "sx/clusters",
                               "sx_cl/clusters", "sx_cl/corrected_clusters", "sx_ed/clusters", "sx_corr_cl"]),
    "sctransform.md": ("sctransform", ["sct", "sct_cc"]),
    "pca.md": ("pca", ["pca"]),
    "neighbors.md": ("neighbors", ["nn"]),
    "doubletfinder.md": ("doubletfinder", ["df", "df_fly"]),
    "scdblfinder.md": ("scdblfinder", ["sdf", "sdf_sct", "sdf_recl"]),
    "emptydrops.md": ("emptydrops", ["ed", "ed_fdr01", "ed_cl"]),
    "decontx.md": ("decontx", ["dx", "dx_given", "dx_nobg", "dx_umap", "dx_own", "dx_cl", "dx_ed"]),
    # M46: SoupX's GPL-2-only program, scrust-soupx (its --help is saved as help/soupx.txt)
    "soupx.md": ("soupx", ["sx", "sx_given", "sx_rho", "sx_cells", "sx_cl", "sx_ed"]),
    "knn.md": ("knn", []),
    "validate.md": ("validate", []),
}
OUTPUT_HEADER = ["path", "role", "format", "columns", "written"]
# the command lines checked against runs.sh: scrust's, and (M46) scrust-soupx's
SCRUST_LINE = ("scrust ", "scrust-soupx ")
OPT = r"(?<![\w-])--[a-z][a-z0-9-]*[a-z0-9]"
REPO_PATH = re.compile(r"^(validation|docs|loaders|crates|envs|tests)/[A-Za-z0-9_./*-]+$")


# --- reading the guide --------------------------------------------------------------------------

def pages():
    return sorted(os.path.basename(p) for p in glob.glob(os.path.join(GUIDE, "*.md")))


def read(page):
    with open(os.path.join(GUIDE, page), encoding="utf-8") as f:
        return f.read()


def blocks(text):
    """Fenced code blocks: (language, first line number, lines, skip reason or None)."""
    out, lines, i = [], text.split("\n"), 0
    while i < len(lines):
        m = re.match(r"^```(\w*)\s*$", lines[i])
        if m and m.group(1):
            lang, start, body = m.group(1), i + 1, []
            skip = None
            j = i - 1
            while j >= 0 and not lines[j].strip():
                j -= 1
            if j >= 0:
                sm = re.match(r"^<!--\s*check:\s*skip\s*(.*?)\s*-->$", lines[j].strip())
                if sm:
                    skip = sm.group(1) or "marked skip"
            i += 1
            while i < len(lines) and not re.match(r"^```\s*$", lines[i]):
                body.append(lines[i])
                i += 1
            out.append((lang, start + 1, body, skip))
        i += 1
    return out


def outside_code(text):
    """The text without fenced blocks."""
    return re.sub(r"(?ms)^```.*?^```\s*$", "", text)


def split_row(line):
    """A table row's cells, split on unescaped `|` (GitHub splits inside code spans too)."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith("\\|"):
        s = s[:-1]
    cells, cur, k = [], "", 0
    while k < len(s):
        if s[k] == "\\" and k + 1 < len(s) and s[k + 1] == "|":
            cur += "|"
            k += 2
            continue
        if s[k] == "|":
            cells.append(cur.strip())
            cur = ""
        else:
            cur += s[k]
        k += 1
    cells.append(cur.strip())
    return cells


def tables(text):
    """Markdown tables outside code: (first line number, header cells, rows of cells, raw rows)."""
    out, lines, i = [], outside_code_lines(text), 0
    while i < len(lines):
        n, line = lines[i]
        if line.lstrip().startswith("|") and i + 1 < len(lines) and re.match(r"^\s*\|?\s*:?-{3,}", lines[i + 1][1]):
            header = split_row(line)
            rows, raw = [], []
            i += 2
            while i < len(lines) and lines[i][1].lstrip().startswith("|"):
                rows.append(split_row(lines[i][1]))
                raw.append(lines[i])
                i += 1
            out.append((n, header, rows, raw))
            continue
        i += 1
    return out


def outside_code_lines(text):
    out, inb = [], False
    for n, line in enumerate(text.split("\n"), 1):
        if re.match(r"^```", line):
            inb = not inb
            continue
        if not inb:
            out.append((n, line))
    return out


def code_spans(cell):
    return re.findall(r"`([^`]+)`", cell)


# --- the runs -----------------------------------------------------------------------------------

def load_manifest(d):
    p = os.path.join(d, "summary.json")
    if not os.path.isfile(p):
        return None
    with open(p) as f:
        return json.load(f).get("files")


def run_files(d):
    """The files of an output, relative paths, without those of nested outputs (their own)."""
    m = load_manifest(d)
    nested = set()
    if m:
        nested = {os.path.dirname(e["path"]) for e in m["entries"] if e["role"] == "nested_output"}
    out = []
    for dp, dn, fn in os.walk(d):
        rel = os.path.relpath(dp, d)
        rel = "" if rel == "." else rel
        if rel and any(rel.startswith(n + "/") for n in nested):
            continue
        if rel in nested:
            # a nested output: only its summary.json is the parent's (role nested_output)
            out += [os.path.join(rel, f) for f in fn if f == "summary.json"]
            continue
        for f in fn:
            out.append(os.path.join(rel, f) if rel else f)
    return sorted(out), m


def header_line(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        return f.readline().rstrip("\n")


def help_options(runs):
    """Each command's options, from the --help the runs saved (help/<command>.txt)."""
    hd = None
    for prof in PROFILES:
        if os.path.isdir(os.path.join(runs, prof, "help")):
            hd = os.path.join(runs, prof, "help")
            break
    if hd is None:
        raise SystemExit(f"{runs}: no <profile>/help/")
    out = {}
    for f in glob.glob(os.path.join(hd, "*.txt")):
        cmd = os.path.basename(f)[:-4]
        with open(f) as fh:
            out[cmd] = set(re.findall(OPT, fh.read()))
    return out


# --- matching a documented path and columns -----------------------------------------------------

def path_regex(pattern):
    """A documented path: `<x>` is one name part, `*` anything, a trailing `/` a nested output."""
    if pattern.endswith("/"):
        pattern = pattern + "summary.json"
    rx, k = "", 0
    while k < len(pattern):
        if pattern[k] == "<":
            e = pattern.index(">", k)
            rx += r"[^/]+"
            k = e + 1
        elif pattern[k] == "*":
            rx += r".+"
            k += 1
        else:
            rx += re.escape(pattern[k])
            k += 1
    return re.compile("^" + rx + "$")


def columns_regex(spec):
    """The columns cell: backticked names, [optional groups], `x<i>`... (one or more), *any*."""
    tokens = re.findall(r"\[|\]|`[^`]+`(?:\.\.\.)?|\*[^*]+\*", spec)
    rx, first = "", True
    depth_first = []

    def name_rx(name):
        out, k = "", 0
        while k < len(name):
            if name[k] == "<":
                e = name.index(">", k)
                out += r"[^\t]+"
                k = e + 1
            else:
                out += re.escape(name[k])
                k += 1
        return out

    # the placeholder for further columns (*--metadata's columns*) never takes a column the row
    # names itself, so that a misnamed optional column cannot hide in it
    named = [name_rx(t[1:].split("`")[0]) for t in tokens if t.startswith("`")]
    not_named = "(?!(?:" + "|".join(named) + r")(?:\t|$))" if named else ""
    for t in tokens:
        if t == "[":
            depth_first.append(first)
            rx += "(?:"
        elif t == "]":
            rx += ")?"
            depth_first.pop()
        elif t.startswith("*"):
            rx += (r"(?:\t" + not_named + r"[^\t]+)*") if not first else (r"(?:" + not_named + r"[^\t]+(?:\t" + not_named + r"[^\t]+)*)?")
        else:
            rep = t.endswith("...")
            name = t[1:].split("`")[0]
            one = ("" if first else r"\t") + name_rx(name)
            if rep:
                rx += "(?:" + one + ")(?:" + r"\t" + name_rx(name) + ")*"
            else:
                rx += one
            first = False
    return re.compile("^" + rx + "$")


# --- the checks ---------------------------------------------------------------------------------

class Report:
    def __init__(self):
        self.rows = []

    def add(self, check, page, item, ok, detail=""):
        self.rows.append({"check": check, "page": page, "item": item, "status": "ok" if ok else ("note" if ok is None else "FAIL"), "detail": detail})

    def failed(self):
        return [r for r in self.rows if r["status"] == "FAIL"]


def check_tables(rep, page, text):
    for n, header, rows, raw in tables(text):
        bad = [(ln, len(r)) for (ln, _), r in zip(raw, rows) if len(r) != len(header)]
        rep.add("tables", page, f"table at line {n} ({len(rows)} rows)", not bad,
                "; ".join(f"line {ln}: {k} cells, header {len(header)}" for ln, k in bad))


def slug(heading):
    s = heading.strip().lower()
    s = re.sub(r"[`*]", "", s)
    s = re.sub(r"[^\w\- ]", "", s)
    return s.replace(" ", "-")


def anchors(path):
    with open(path, encoding="utf-8") as f:
        text = f.read()
    seen, out = {}, set()
    for _, line in outside_code_lines(text):
        m = re.match(r"^#{1,6}\s+(.*)$", line)
        if m:
            s = slug(m.group(1))
            k = seen.get(s, 0)
            out.add(s if k == 0 else f"{s}-{k}")
            seen[s] = k + 1
    return out


def check_links(rep, page, text):
    n_ok = 0
    for _, line in outside_code_lines(text):
        for target in re.findall(r"\]\(([^)\s]+)\)", line):
            if re.match(r"^[a-z]+://", target) or target.startswith("mailto:"):
                continue
            path, _, anchor = target.partition("#")
            full = os.path.normpath(os.path.join(GUIDE, path)) if path else os.path.join(GUIDE, page)
            ok = os.path.exists(full)
            detail = "" if ok else f"{target}: no {os.path.relpath(full, ROOT)}"
            if ok and anchor and full.endswith(".md"):
                ok = anchor in anchors(full)
                detail = "" if ok else f"{target}: no heading #{anchor} in {os.path.relpath(full, ROOT)}"
            if ok:
                n_ok += 1
            else:
                rep.add("links", page, target, False, detail)
    rep.add("links", page, f"{n_ok} links", True)


def check_paths(rep, page, text):
    n = 0
    for span in set(re.findall(r"`([^`\n]+)`", text)):
        for tok in span.split():
            tok = tok.rstrip(",;:)")
            if REPO_PATH.match(tok):
                matches = glob.glob(os.path.join(ROOT, tok)) if "*" in tok else ([tok] if os.path.exists(os.path.join(ROOT, tok)) else [])
                n += 1
                if not matches:
                    rep.add("paths", page, tok, False, "not in the repository")
    rep.add("paths", page, f"{n} repository paths", True)


def check_outputs(rep, page, text, runs, counts):
    cmd, dirs = PAGES.get(page, (None, []))
    if not dirs:
        return
    docs = []
    for n, header, rows, _ in tables(text):
        if [h.lower() for h in header] == OUTPUT_HEADER:
            for r in rows:
                pats = code_spans(r[0])
                if not pats:
                    continue
                docs.append({"pattern": pats[0], "rx": path_regex(pats[0]), "roles": set(code_spans(r[1])),
                             "format": r[2], "columns": r[3], "seen": set(), "line": n})
    if not docs:
        rep.add("outputs", page, "output table", False, "no table with header " + " | ".join(OUTPUT_HEADER))
        return
    for prof in PROFILES:
        for d in dirs:
            full = os.path.join(runs, prof, d)
            if not os.path.isdir(full):
                rep.add("outputs", page, f"{prof}/{d}", False, "no such run directory")
                continue
            files, man = run_files(full)
            entries = {e["path"]: e for e in (man or {}).get("entries", [])}
            for f in files:
                hits = [x for x in docs if x["rx"].match(f)]
                if not hits:
                    rep.add("outputs", page, f"{prof}/{d}/{f}", False, "written but not documented")
                    continue
                x = hits[0]
                x["seen"].add(f"{d}/{f}")
                counts["files"] += 1
                e = entries.get(f)
                if e is None:
                    rep.add("outputs", page, f"{prof}/{d}/{f}", False, "not in the run's manifest")
                    continue
                problems = []
                if e["role"] not in x["roles"]:
                    problems.append(f"role {e['role']}, documented {sorted(x['roles'])}")
                fmt = x["format"].lower()
                fmts = {re.split(r"[ :(]", p.strip())[0] for p in fmt.split(",")}
                if e["format"] not in fmts and e["role"] != "nested_output":
                    problems.append(f"format {e['format']}, documented '{x['format']}'")
                if e["format"] == "tsv" and ("no header" in fmt) == bool(e.get("header")):
                    problems.append(f"header {e.get('header')}, documented '{x['format']}'")
                if e["format"] == "tsv" and e.get("header") and not x["pattern"].startswith("stages/"):
                    if "`" not in x["columns"]:
                        problems.append("a table with a header, but no columns documented")
                    else:
                        line = header_line(os.path.join(full, f))
                        if not columns_regex(x["columns"]).match(line):
                            problems.append(f"header {line.replace(chr(9), ',')[:200]} does not match '{x['columns']}'")
                        else:
                            counts["columns"] += len(line.split("\t"))
                            counts["headers"] += 1
                rep.add("outputs", page, f"{prof}/{d}/{f}", not problems, "; ".join(problems))
    for x in docs:
        rep.add("outputs", page, f"row `{x['pattern']}`", bool(x["seen"]),
                f"matched {len(x['seen'])} file(s) across the runs" if x["seen"] else "documented, but no run wrote it")
        counts["rows"] += 1


def prose_and_scrust(text):
    """The page without the lines of code blocks that run something else than scrust (cargo,
    sbatch, Rscript, python, R and Python code), whose options are not scrust's."""
    out, inb, lang = [], False, ""
    for line in text.split("\n"):
        m = re.match(r"^```(\w*)", line)
        if m:
            inb, lang = (not inb), m.group(1)
            continue
        if not inb or (lang == "bash" and line.strip().startswith(SCRUST_LINE)):
            out.append(line)
    return "\n".join(out)


def check_options(rep, page, text, helpopts, counts):
    all_opts = set().union(*helpopts.values())
    named = set(re.findall(OPT, prose_and_scrust(text)))
    for o in sorted(named - all_opts):
        rep.add("options", page, o, False, "not an option of any scrust command")
    cmd = PAGES.get(page, (None,))[0]
    if cmd:
        own = helpopts.get(cmd, set()) - {"--help", "--version"}
        missing = sorted(own - named)
        rep.add("options", page, f"scrust {cmd}: {len(own)} options", not missing, ("not on the page: " + ", ".join(missing)) if missing else "")
        counts["options"] += len(own)
    # each scrust line in a bash block: only its command's options
    for lang, start, body, _ in blocks(text):
        if lang != "bash":
            continue
        for k, line in enumerate(body):
            m = re.match(r"^\s*scrust\s+(\w+)(.*)$", line)
            sx = re.match(r"^\s*scrust-soupx(\s.*)$", line)
            if sx:
                # scrust-soupx (M46): a program of its own, whose --help (help/soupx.txt) holds validate's options too
                bad = sorted(set(re.findall(OPT, sx.group(1))) - helpopts.get("soupx", set()))
                if bad:
                    rep.add("options", page, f"line {start + k}: scrust-soupx", False, "not its options: " + ", ".join(bad))
                continue
            if not m or m.group(1) not in helpopts:
                continue
            bad = sorted(set(re.findall(OPT, m.group(2))) - helpopts[m.group(1)])
            if bad:
                rep.add("options", page, f"line {start + k}: scrust {m.group(1)}", False, "not its options: " + ", ".join(bad))


def norm(line):
    return " ".join(line.split())


def runs_sh_lines():
    with open(os.path.join(ROOT, "validation", "docs", "runs.sh")) as f:
        return {norm(l) for l in f if l.strip().startswith(SCRUST_LINE)}


def check_commands(rep, page, text, ran, counts, shown):
    for lang, start, body, skip in blocks(text):
        if lang != "bash":
            continue
        for k, line in enumerate(body):
            s = line.split("#")[0].strip() if not line.strip().startswith("Rscript") else line.strip()
            if not s.startswith(SCRUST_LINE):
                continue
            if "<" in s or s == "scrust --help":
                rep.add("commands", page, f"line {start + k}: {s[:80]}", None, "a template or --help: options checked only")
                continue
            ok = norm(s) in ran
            shown.add(norm(s))
            counts["commands"] += 1
            rep.add("commands", page, f"line {start + k}: {s[:100]}", ok, "" if ok else "not run as written (validation/docs/runs.sh)")


def toml_keys():
    with open(os.path.join(ROOT, "crates", "cluster", "src", "chain_params.rs")) as f:
        src = f.read()
    body = src[src.index("const TOML_KEYS"):]
    body = body[:body.index("];")]
    keys = set(re.findall(r'\("(\w+)", "(\w+)", "[\w-]+"\)', body))
    # scrust scdblfinder --params (M26): the [scdblfinder] section's keys, by R's names, as
    # params_from_toml matches them
    with open(os.path.join(ROOT, "crates", "scrust", "src", "cmd_scdblfinder.rs")) as f:
        src = f.read()
    body = src[src.index("pub fn params_from_toml"):]
    body = body[:body.index("\n}\n")]
    keys |= {("scdblfinder", k) for k in re.findall(r'^\s*"([\w.]+)" =>', body, re.M)}
    return keys


def check_toml(rep, page, text):
    keys = toml_keys()
    for lang, start, body, _ in blocks(text):
        if lang != "toml":
            continue
        try:
            t = tomllib.loads("\n".join(body))
        except tomllib.TOMLDecodeError as e:
            rep.add("toml", page, f"line {start}", False, str(e))
            continue
        bad = []
        for sec, v in t.items():
            if not isinstance(v, dict):
                if sec != "preset":
                    bad.append(sec)
                continue
            bad += [f"[{sec}] {k}" for k in v if (sec, k) not in keys]
        rep.add("toml", page, f"line {start}", not bad, ("unknown: " + ", ".join(bad)) if bad else "")


RUNNABLE_BASH = re.compile(r"^\s*(Rscript|python) ")


def examples():
    """The examples to run: (page, n, language, first line, code)."""
    out = []
    for page in pages():
        n = 0
        for lang, start, body, skip in blocks(read(page)):
            code = None
            if lang in ("r", "python"):
                code = "\n".join(body) + "\n"
            elif lang == "bash":
                lines = [l for l in body if RUNNABLE_BASH.match(l) and "<" not in l]
                if lines:
                    code = "set -euo pipefail\n" + "\n".join(lines) + "\n"
                    lang = "sh"
            if code is None:
                continue
            n += 1
            out.append((page, n, lang, start, code, skip))
    return out


def cmd_extract(args):
    os.makedirs(args.out, exist_ok=True)
    ext = {"r": "R", "python": "py", "sh": "sh"}
    with open(os.path.join(args.out, "examples.tsv"), "w") as f:
        f.write("page\tn\tlanguage\tline\tfile\tskip\n")
        for page, n, lang, start, code, skip in examples():
            name = f"{page[:-3]}_{n}.{ext[lang]}"
            with open(os.path.join(args.out, name), "w") as g:
                g.write(code)
            f.write(f"{page}\t{n}\t{lang}\t{start}\t{name}\t{skip or ''}\n")
    print(f"{len(examples())} examples written to {args.out}")


def check_examples(rep, exdir, counts):
    if not exdir:
        rep.add("examples", "-", "R and Python examples", False, "no --examples directory given")
        return
    want = examples()
    for prof in PROFILES:
        st = os.path.join(exdir, prof, "status.tsv")
        if not os.path.isfile(st):
            rep.add("examples", "-", f"{prof}/status.tsv", False, "missing")
            continue
        with open(st) as f:
            got = {(r.split("\t")[0], r.split("\t")[1]): r.rstrip("\n").split("\t") for r in f.readlines()[1:]}
        for page, n, lang, start, code, skip in want:
            name = f"{page[:-3]}_{n}"
            r = got.get((page, str(n)))
            if skip:
                rep.add("examples", page, f"{prof}: {name} ({lang}, line {start})", None, f"skipped: {skip}")
                continue
            if r is None:
                rep.add("examples", page, f"{prof}: {name} ({lang}, line {start})", False, "not run")
                continue
            ext = {"r": "R", "python": "py", "sh": "sh"}[lang]
            ran_file = os.path.join(exdir, prof, f"{name}.{ext}")
            if not os.path.isfile(ran_file) or open(ran_file).read() != code:
                rep.add("examples", page, f"{prof}: {name} ({lang}, line {start})", False, "the page's code differs from the code that ran: run the examples again")
                continue
            ok = r[2] == "0"
            if ok:
                counts["examples"] += 1
            rep.add("examples", page, f"{prof}: {name} ({lang}, line {start})", ok, "" if ok else f"exit {r[2]}; see {prof}/{name}.log")


def check_mermaid(rep, mdir):
    if not mdir:
        rep.add("mermaid", "-", "render", False, "no --mermaid directory given")
        return
    with open(os.path.join(mdir, "render.tsv")) as f:
        rows = [l.rstrip("\n").split("\t") for l in f.readlines()[1:]]
    want = sum(1 for p in pages() for b in blocks(read(p)) if b[0] == "mermaid")
    for r in rows:
        rep.add("mermaid", r[0], f"block {r[1]} (line {r[2]})", r[3] == "rendered", f"{r[4]} bytes of SVG")
    rep.add("mermaid", "-", f"{want} blocks in the guide, {len(rows)} rendered", want == len(rows))


def cmd_check(args):
    rep = Report()
    counts = {"files": 0, "rows": 0, "headers": 0, "columns": 0, "options": 0, "commands": 0, "examples": 0}
    helpopts = help_options(args.runs)
    ran = runs_sh_lines()
    shown = set()
    for page in pages():
        text = read(page)
        check_tables(rep, page, text)
        check_links(rep, page, text)
        check_paths(rep, page, text)
        check_outputs(rep, page, text, args.runs, counts)
        check_options(rep, page, text, helpopts, counts)
        check_commands(rep, page, text, ran, counts, shown)
        check_toml(rep, page, text)
    for line in sorted(ran - shown):
        rep.add("commands", "runs.sh", line[:100], None, "run, not shown in the guide")
    for prof in PROFILES:
        log = os.path.join(args.runs, prof, "runs.log")
        ok = os.path.isfile(log) and os.path.isfile(os.path.join(args.runs, prof, "fingerprint.json"))
        rep.add("runs", "-", f"{prof}: runs.log, fingerprint.json", ok)
        if ok:
            with open(os.path.join(args.runs, prof, "fingerprint.json")) as f:
                fp = json.load(f)
            rep.add("runs", "-", f"{prof}: kernel", None, f"{fp.get('openblas_corename')} on {fp.get('cpu_model')}")
    check_examples(rep, args.examples, counts)
    check_mermaid(rep, args.mermaid)

    failed = rep.failed()
    summary = {"runs": args.runs, "examples": args.examples, "mermaid": args.mermaid, "counts": counts,
               "checks": len(rep.rows), "failed": len(failed), "notes": sum(r["status"] == "note" for r in rep.rows)}
    if args.json:
        with open(args.json, "w") as f:
            json.dump({"summary": summary, "rows": rep.rows}, f, indent=1)
    if args.tsv:
        with open(args.tsv, "w") as f:
            f.write("check\tpage\titem\tstatus\tdetail\n")
            for r in rep.rows:
                f.write("\t".join(str(r[k]).replace("\t", " ") for k in ("check", "page", "item", "status", "detail")) + "\n")
    by = {}
    for r in rep.rows:
        b = by.setdefault(r["check"], [0, 0, 0])
        b[{"ok": 0, "FAIL": 1, "note": 2}[r["status"]]] += 1
    lines = ["| check | ok | failed | notes |", "|---|---|---|---|"] + [f"| {k} | {v[0]} | {v[1]} | {v[2]} |" for k, v in by.items()]
    if args.markdown:
        with open(args.markdown, "w") as f:
            f.write("\n".join(lines) + "\n")
    for r in failed:
        print(f"FAIL {r['check']} {r['page']}: {r['item']}: {r['detail']}")
    print("\n".join(lines))
    print("counts: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    print(f"{len(rep.rows)} checks, {len(failed)} failed")
    return 0 if not failed else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("--runs", required=True)
    c.add_argument("--examples")
    c.add_argument("--mermaid")
    c.add_argument("--json")
    c.add_argument("--tsv")
    c.add_argument("--markdown")
    c.add_argument("--guide", help="another copy of docs/guide/ (the check's own test: a copy with planted mistakes)")
    args = ap.parse_args(argv)
    if getattr(args, "guide", None):
        global GUIDE
        GUIDE = os.path.abspath(args.guide)
    return cmd_extract(args) if args.cmd == "extract" else cmd_check(args)


if __name__ == "__main__":
    sys.exit(main())
