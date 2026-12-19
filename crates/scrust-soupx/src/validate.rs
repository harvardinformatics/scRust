//! `scrust-soupx validate` (docs/PLAN.md G3, G5; milestone M44): an output directory against an R run of the
//! reference script (`validation/R/reference_soupx.R`: the same tables and the two 10x directories) and against
//! the saved object's RNA counts (an export's `input/`, as `validation/R/export_soupx.R` writes it):
//! - the tables byte for byte;
//! - each 10x directory's entries (row, column, value) in stored order, its barcodes and features;
//! - `--saved`: `corrected/` against the saved counts, entries and barcodes, the row names after Read10X's
//!   `make.unique` and CreateSeuratObject's replacement of `_` and `|` by `-` (the saved object's).
//! Prints a JSON report and fails when anything differs.

use std::path::Path;

use scio::Json;

use crate::args::Args;

const TABLES: [&str; 5] = ["soup_profile.tsv", "markers.tsv", "estimates.tsv", "posterior.tsv", "metadata.tsv"];

fn text(p: &Path) -> Option<String> {
    scio::tenx::read_text(p).ok()
}

/// The entries of a 10x directory's matrix, and its header line's field and dimensions.
fn entries(dir: &Path) -> Result<(String, Vec<(u32, u32, u64)>), String> {
    let t = text(&dir.join("matrix.mtx.gz")).or_else(|| text(&dir.join("matrix.mtx"))).ok_or_else(|| format!("{}: no matrix.mtx(.gz)", dir.display()))?;
    let mut lines = t.lines();
    let banner = lines.next().unwrap_or("").to_string();
    let mut body = lines.filter(|l| !l.starts_with('%'));
    let dims = body.next().unwrap_or("").to_string();
    let mut v = Vec::new();
    for l in body {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() != 3 {
            return Err(format!("{}: bad line {l:?}", dir.display()));
        }
        let x: f64 = f[2].parse().map_err(|_| format!("{}: bad value {}", dir.display(), f[2]))?;
        v.push((f[0].parse().unwrap_or(0), f[1].parse().unwrap_or(0), x.to_bits()));
    }
    Ok((format!("{} | {dims}", banner.split_whitespace().nth(3).unwrap_or("")), v))
}

fn lines(p: &Path) -> Vec<String> {
    text(p).map(|t| t.lines().map(str::to_string).collect()).unwrap_or_default()
}

fn compare_dirs(mine: &Path, theirs: &Path, features_too: bool) -> Json {
    let mut o = vec![];
    match (entries(mine), entries(theirs)) {
        (Ok((ha, a)), Ok((hb, b))) => {
            let first = a.iter().zip(&b).position(|(x, y)| x != y);
            o.push(("header_identical", Json::Bool(ha == hb)));
            o.push(("entries", Json::Int(a.len() as i64)));
            o.push(("entries_identical", Json::Bool(a.len() == b.len() && first.is_none())));
            if let Some(i) = first {
                o.push(("first_difference", Json::Int(i as i64)));
            }
        }
        (Err(e), _) | (_, Err(e)) => o.push(("error", Json::Str(e))),
    }
    o.push(("barcodes_identical", Json::Bool(lines(&mine.join("barcodes.tsv.gz")) == lines(&theirs.join("barcodes.tsv.gz")))));
    if features_too {
        o.push(("features_identical", Json::Bool(lines(&mine.join("features.tsv.gz")) == lines(&theirs.join("features.tsv.gz")))));
    }
    Json::obj(o)
}

fn all_true(j: &Json) -> bool {
    match j {
        Json::Bool(b) => *b,
        Json::Object(m) => m.iter().all(|(k, v)| k == "entries" || k == "first_difference" || all_true(v)),
        Json::Str(_) => false,
        _ => true,
    }
}

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse(argv, &[])?;
    args.only(&["out", "reference", "saved"])?;
    let out = args.path("out")?;
    let mut report = vec![];
    if let Some(r) = args.get("reference") {
        let r = Path::new(r);
        let mut tables = vec![];
        for t in TABLES {
            let (a, b) = (text(&out.join(t)), text(&r.join(t)));
            if a.is_none() && b.is_none() {
                continue;
            }
            tables.push((t, Json::Bool(a.is_some() && a == b)));
        }
        report.push(("tables", Json::obj(tables)));
        report.push(("corrected_unrounded", compare_dirs(&out.join("corrected_unrounded"), &r.join("corrected_unrounded"), true)));
        report.push(("corrected", compare_dirs(&out.join("corrected"), &r.join("corrected"), true)));
    }
    if let Some(s) = args.get("saved") {
        let s = Path::new(s);
        let mut o = match compare_dirs(&out.join("corrected"), s, false) {
            Json::Object(m) => m,
            _ => unreachable!(),
        };
        // the saved object's row names: the features' symbols made unique, then Seurat's replacement
        let symbols: Vec<String> = lines(&out.join("corrected/features.tsv.gz")).iter().map(|l| l.split('\t').nth(1).unwrap_or("").to_string()).collect();
        let saved: Vec<String> = lines(&s.join("features.tsv.gz")).iter().map(|l| l.split('\t').nth(1).unwrap_or("").to_string()).collect();
        o.push(("rownames_seurat_identical".into(), Json::Bool(scio::features::seurat_names(&symbols) == saved)));
        report.push(("saved", Json::Object(o)));
    }
    if report.is_empty() {
        return Err("give --reference and/or --saved".into());
    }
    let report = Json::obj(report);
    let ok = all_true(&report);
    println!("{}", scio::json::to_file_text(&Json::obj(vec![("identical", Json::Bool(ok)), ("report", report)])));
    if ok {
        Ok(())
    } else {
        Err("differences found (see the report)".into())
    }
}
