//! `scrust validate scdblfinder` (docs/PLAN.md D5; milestone M23): a `scrust scdblfinder` run against
//! an R direct run of the workflow's call (`validation/R/reference_scdblfinder.R`), kernel-gated, and
//! against the workflow's saved output as exported (`export_scdblfinder.R`'s `saved/`).
//!
//! Against the R run (`--reference`):
//! - `cells.tsv`, `table.tsv`, `selected_features.tsv` and `messages.tsv` byte for byte when both runs
//!   recorded the same OpenBLAS kernel. Under different kernels (tolerance mode), the tables column by
//!   column: the PCA's last bits reach the kNN features and the scores, so `score` is graded against
//!   `[scdblfinder.floor.kernel]`'s `Q8_score`, `weighted` against `Q5_weighted` and the distances
//!   against `Q5_knn_distance`; every other column, the selected features and the messages stay
//!   exact (the floor found the calls, the threshold and the logged numbers identical across kernels);
//! - `summary.json`'s result, field by field: the sizes, the artificial doublets, each round's
//!   exclusions, training rows and whether it trained, the threshold, the calls, the table's columns,
//!   the digest of the final `.Random.seed`.
//!
//! Against the saved output (`--saved`): the doublets (`doublets.txt`), the singlets in order (the saved
//! `cells.tsv`), scDblFinder's messages in the job's log (`log.json`, where the export has one), and
//! `singlets/` against the saved object's RNA counts.

use crate::cli::Args;
use doubletfinder::validate::{compare_singlets, Check, Report, Status};
use scio::grade::{self, Class, Floor, Mode, Outcome};
use scio::{Json, Table};
use std::path::Path;

/// `validation/tolerances.toml`, as built.
const TOLERANCES: &str = include_str!("../../../validation/tolerances.toml");

const FILES: [&str; 4] = ["cells.tsv", "table.tsv", "selected_features.tsv", "messages.tsv"];

fn check(stage: &str, name: &str, status: Status, n: usize, n_differ: usize, detail: impl Into<String>) -> Check {
    Check { stage: stage.into(), name: name.into(), status, n, n_differ, detail: detail.into() }
}

fn read_json(p: &Path) -> Result<Json, String> {
    let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    Json::parse(&t).map_err(|e| format!("{}: {e}", p.display()))
}

/// Two JSON values as the same R value: numbers bitwise (integers and doubles alike), a scalar and a
/// one-element vector alike.
fn same_value(a: &Json, b: &Json) -> bool {
    let items = |j: &Json| -> Vec<Json> {
        match j {
            Json::Vector(v) | Json::List(v) => v.clone(),
            x => vec![x.clone()],
        }
    };
    let (x, y) = (items(a), items(b));
    x.len() == y.len()
        && x.iter().zip(&y).all(|(p, q)| match (p.as_f64(), q.as_f64()) {
            (Some(u), Some(v)) => u.to_bits() == v.to_bits(),
            _ => p == q,
        })
}

/// The floor key a table column is graded against in tolerance mode (`None`: exact).
fn floor_key(column: &str) -> Option<&'static str> {
    match column {
        "score" | "scDblFinder.score" => Some("Q8_score"),
        "weighted" | "scDblFinder.weighted" => Some("Q5_weighted"),
        "distanceToNearest" | "distanceToNearestDoublet" | "distanceToNearestReal" => Some("Q5_knn_distance"),
        _ => None,
    }
}

/// One table, column by column (tolerance mode).
fn compare_columns(name: &str, r: &Table, c: &Table, mode: &Mode, floor: &Floor, checks: &mut Vec<Check>) {
    if r.header != c.header || r.rows.len() != c.rows.len() {
        checks.push(check("files", name, Status::Differ, 1, 1, format!("header or rows differ: R {} x {}, run {} x {}", r.rows.len(), r.header.len(), c.rows.len(), c.header.len())));
        return;
    }
    for (j, col) in r.header.iter().enumerate() {
        let (a, b): (Vec<&str>, Vec<&str>) = (r.rows.iter().map(|x| x[j].as_str()).collect(), c.rows.iter().map(|x| x[j].as_str()).collect());
        let nd = a.iter().zip(&b).filter(|(x, y)| x != y).count();
        let what = format!("{name}:{col}");
        if nd == 0 {
            checks.push(check("files", &what, Status::Identical, a.len(), 0, ""));
            continue;
        }
        let Some(key) = floor_key(col) else {
            checks.push(check("files", &what, Status::Differ, a.len(), nd, "exact in any mode (BLAS-free, or found identical across kernels)"));
            continue;
        };
        let parse = |v: &[&str]| -> Vec<f64> { v.iter().map(|s| scio::parse17(s).unwrap_or(f64::NAN)).collect() };
        let s = grade::stats(&parse(&a), &parse(&b), a.len(), 1, false);
        let (status, detail) = match grade::grade(&s, Class::BlasDependent, mode, floor, key) {
            Outcome::Identical => (Status::Identical, String::new()),
            Outcome::WithinFloor => (Status::WithinFloor, format!("{} ({key}: {})", s.describe(), floor.describe(key))),
            Outcome::Differ(m) => (Status::Differ, format!("{}: {m}", s.describe())),
        };
        checks.push(check("files", &what, status, a.len(), nd, detail));
    }
}

/// The run against an R direct run.
pub fn compare(reference: &Path, candidate: &Path) -> Result<Report, String> {
    let (rs, cs) = (read_json(&reference.join("summary.json"))?, read_json(&candidate.join("summary.json"))?);
    let mode = grade::mode(grade::recorded_kernel(Some(&rs)).as_deref(), grade::recorded_kernel(Some(&cs)).as_deref());
    let floor = Floor::from_toml(TOLERANCES, "scdblfinder.floor.kernel")?;
    let mut checks = Vec::new();
    for f in FILES {
        let (a, b) = (std::fs::read(reference.join(f)), std::fs::read(candidate.join(f)));
        let (Ok(a), Ok(b)) = (a, b) else {
            checks.push(check("files", f, Status::Missing, 0, 0, "absent on one side"));
            continue;
        };
        if a == b {
            checks.push(check("files", f, Status::Identical, a.len(), 0, "byte for byte"));
            continue;
        }
        let first = String::from_utf8_lossy(&a).lines().zip(String::from_utf8_lossy(&b).lines()).position(|(x, y)| x != y).map(|l| l + 1);
        let tabular = matches!(f, "cells.tsv" | "table.tsv");
        if mode.is_exact() || !tabular {
            checks.push(check("files", f, Status::Differ, a.len(), 1, format!("bytes differ (first at line {}); {}", first.map_or("-".into(), |l| l.to_string()), if mode.is_exact() { "exact mode" } else { "exact in any mode" })));
            continue;
        }
        let (r, c) = (Table::parse(&String::from_utf8_lossy(&a)).ok_or("empty table")?, Table::parse(&String::from_utf8_lossy(&b)).ok_or("empty table")?);
        compare_columns(f, &r, &c, &mode, &floor, &mut checks);
    }
    let (rr, cr) = (rs.get("result").ok_or("R's summary.json: no result")?, cs.get("result").ok_or("summary.json: no result")?);
    for (rk, ck) in [
        ("route", "route"),
        ("n_cells", "n_cells"),
        ("n_features_in", "n_features_in"),
        ("seed", "seed"),
        ("n_selected_features", "n_selected_features"),
        ("n_artificial", "n_artificial"),
        ("exclusions_per_round", "exclusions_per_round"),
        ("training_calls", "training_calls"),
        ("training_rows", "training_rows"),
        ("training_trained", "training_trained"),
        ("threshold", "threshold"),
        ("threshold_3", "threshold_3"),
        ("n_doublets", "n_doublets"),
        ("n_singlets", "n_singlets"),
        ("class_levels", "class_levels"),
        ("table_columns", "table_columns"),
        ("rng_end_workflow_sha256", "rng_end_sha256"),
    ] {
        match (rr.get(rk), cr.get(ck)) {
            (Some(a), Some(b)) => {
                let same = same_value(a, b);
                checks.push(check("result", ck, if same { Status::Identical } else { Status::Differ }, 1, (!same) as usize, if same { String::new() } else { format!("R {}, run {}", a.to_text(0), b.to_text(0)) }));
            }
            _ => checks.push(check("result", ck, Status::Missing, 0, 0, "absent on one side")),
        }
    }
    let grading = checks.iter().map(|c| (if c.stage == "files" && floor_key(c.name.split(':').nth(1).unwrap_or("")).is_some() { Class::BlasDependent } else { Class::BlasFree }, String::new())).collect();
    Ok(Report { reference: reference.to_path_buf(), candidate: candidate.to_path_buf(), checks, mode: Some(mode), grading })
}

/// The run against the saved output as exported.
pub fn compare_saved(saved: &Path, candidate: &Path) -> Result<Report, String> {
    let stage = "saved";
    let mut checks = Vec::new();
    let cells = Table::read(&candidate.join("cells.tsv")).map_err(|e| e.to_string())?;
    let (Some(bc), Some(cl)) = (cells.col("barcode"), cells.col("scDblFinder.class")) else {
        return Err("cells.tsv: expected barcode and scDblFinder.class".into());
    };
    let run_doublets: Vec<&str> = cells.rows.iter().filter(|r| r[cl] == "doublet").map(|r| r[bc].as_str()).collect();
    let text = std::fs::read_to_string(saved.join("doublets.txt")).map_err(|e| format!("{}: {e}", saved.join("doublets.txt").display()))?;
    let saved_doublets: Vec<&str> = text.lines().filter(|l| !l.is_empty()).collect();
    let (a, b): (std::collections::BTreeSet<&str>, std::collections::BTreeSet<&str>) = (run_doublets.iter().copied().collect(), saved_doublets.iter().copied().collect());
    let nd = a.symmetric_difference(&b).count();
    checks.push(check(stage, "doublet set", if nd == 0 { Status::Identical } else { Status::Differ }, saved_doublets.len(), nd, format!("{} saved, {} called", saved_doublets.len(), run_doublets.len())));
    let kept = Table::read(&saved.join("cells.tsv")).map_err(|e| e.to_string())?;
    let (Some(kb), Some(kc)) = (kept.col("barcode"), kept.col("scDblFinder.class")) else {
        return Err("saved cells.tsv: expected barcode and scDblFinder.class".into());
    };
    let run_singlets: Vec<(&str, &str)> = cells.rows.iter().filter(|r| r[cl] == "singlet").map(|r| (r[bc].as_str(), r[cl].as_str())).collect();
    let saved_singlets: Vec<(&str, &str)> = kept.rows.iter().map(|r| (r[kb].as_str(), r[kc].as_str())).collect();
    let nd = if run_singlets.len() == saved_singlets.len() { run_singlets.iter().zip(&saved_singlets).filter(|(a, b)| a != b).count() } else { run_singlets.len().max(saved_singlets.len()) };
    checks.push(check(stage, "singlets", if nd == 0 { Status::Identical } else { Status::Differ }, saved_singlets.len(), nd, format!("{} kept cells, in order, with their class", saved_singlets.len())));
    // the messages the job logged
    let log = saved.join("log.json");
    if log.is_file() {
        let j = read_json(&log)?;
        let logged: Vec<String> = match j.get("messages") {
            Some(Json::Vector(v)) | Some(Json::List(v)) => v.iter().filter_map(|m| m.as_str().map(str::to_string)).collect(),
            _ => return Err(format!("{}: no messages", log.display())),
        };
        let mt = std::fs::read_to_string(candidate.join("messages.tsv")).map_err(|e| e.to_string())?;
        let ours: Vec<String> = mt.lines().filter_map(|l| l.strip_prefix("message\t").map(str::to_string)).collect();
        let nd = if ours.len() == logged.len() { ours.iter().zip(&logged).filter(|(a, b)| a != b).count() } else { ours.len().max(logged.len()) };
        checks.push(check(stage, "logged messages", if nd == 0 { Status::Identical } else { Status::Differ }, logged.len(), nd, format!("{} lines logged, line for line", logged.len())));
    } else {
        checks.push(check(stage, "logged messages", Status::NotApplicable, 0, 0, "the saved output comes without its log"));
    }
    compare_singlets(&saved.join("singlets"), &candidate.join("singlets"), &mut checks).map_err(|e| e.to_string())?;
    Ok(Report { reference: saved.to_path_buf(), candidate: candidate.to_path_buf(), checks, mode: None, grading: Vec::new() })
}

pub fn report(argv: &[String]) -> Result<(Report, Args), String> {
    let args = Args::parse(argv)?;
    args.only(&["reference", "candidate", "saved", "json", "markdown"])?;
    let candidate = args.path("candidate")?;
    let mut report = match args.get("reference") {
        Some(r) => Some(compare(Path::new(r), &candidate)?),
        None => None,
    };
    if let Some(s) = args.get("saved") {
        let s = compare_saved(Path::new(s), &candidate)?;
        report = Some(match report {
            Some(mut r) => {
                for _ in &s.checks {
                    r.grading.push((Class::BlasDependent, "exact (the floor: the calls identical across kernels)".into()));
                }
                r.checks.extend(s.checks);
                r
            }
            None => s,
        });
    }
    Ok((report.ok_or("--reference or --saved is required")?, args))
}
