//! `scrust validate emptydrops` (docs/PLAN.md E5; milestone M30): a `scrust emptydrops` run against an R
//! direct run of the workflow's call (`validation/R/reference_emptydrops.R`) and against the workflow's saved
//! `<sample>_emptydrops_filtered_matrix/`. emptyDrops uses no BLAS, so every check is exact on any kernel.
//!
//! Against the R run (`--reference`):
//! - `emptydrops.tsv.gz` (decompressed) and `ambient.tsv`, byte for byte;
//! - the called barcodes against R's `cells_fdr0.001.txt` or `cells_fdr0.01.txt`, at the run's `--fdr`;
//! - `cells/` against R's `cells/` (at the workflow's cut): the barcodes, the feature lines, every stored
//!   entry and value;
//! - `summary.json`'s result, field by field: the counts, the metadata (`lower`, `niters`, `alpha`,
//!   `retain`), the knee and the inflection, the largest total, the sum of the ambient proportions, and the
//!   digests of R's `.Random.seed` before and after the call.
//!
//! Against the saved output (`--saved`, the workflow's `_filtered_matrix/` directory): `cells/`, as above.

use crate::cli::Args;
use doubletfinder::validate::{compare_singlets, Check, Report, Status};
use scio::Json;
use std::path::Path;

fn check(stage: &str, name: &str, status: Status, n: usize, n_differ: usize, detail: impl Into<String>) -> Check {
    Check { stage: stage.into(), name: name.into(), status, n, n_differ, detail: detail.into() }
}

fn read_json(p: &Path) -> Result<Json, String> {
    let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    Json::parse(&t).map_err(|e| format!("{}: {e}", p.display()))
}

/// Two JSON values as the same value: numbers bitwise, anything else as text.
fn same_value(a: &Json, b: &Json) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
        _ => a.to_text(0) == b.to_text(0),
    }
}

/// A file's bytes, decompressed when gzipped.
fn bytes(p: &Path) -> Option<Vec<u8>> {
    scio::tenx::read_maybe_gz(p).ok()
}

fn compare_bytes(stage: &str, name: &str, a: Option<Vec<u8>>, b: Option<Vec<u8>>, checks: &mut Vec<Check>) {
    let (Some(a), Some(b)) = (a, b) else {
        checks.push(check(stage, name, Status::Missing, 0, 0, "absent on one side"));
        return;
    };
    if a == b {
        checks.push(check(stage, name, Status::Identical, a.len(), 0, "byte for byte"));
        return;
    }
    let (ta, tb) = (String::from_utf8_lossy(&a), String::from_utf8_lossy(&b));
    let (na, nb) = (ta.lines().count(), tb.lines().count());
    let nd = ta.lines().zip(tb.lines()).filter(|(x, y)| x != y).count() + na.abs_diff(nb);
    let first = ta.lines().zip(tb.lines()).position(|(x, y)| x != y).map_or("-".into(), |l| (l + 1).to_string());
    checks.push(check(stage, name, Status::Differ, na, nd, format!("{nd} lines differ (first at line {first}); R {na} lines, run {nb}")));
}

/// The 10x directory `cells/` against another (R's, or the saved one), as `compare_singlets` compares the
/// singlets, its checks renamed.
fn compare_cells(stage: &str, reference: &Path, candidate: &Path, what: &str, checks: &mut Vec<Check>) -> Result<(), String> {
    let mut own = Vec::new();
    compare_singlets(reference, candidate, &mut own).map_err(|e| e.to_string())?;
    for mut c in own {
        c.stage = stage.into();
        c.name = c.name.replacen("singlets", "cells", 1);
        c.detail = c.detail.replace("saved", what);
        checks.push(c);
    }
    Ok(())
}

/// The run against an R direct run.
pub fn compare(reference: &Path, candidate: &Path) -> Result<Report, String> {
    let (rs, cs) = (read_json(&reference.join("summary.json"))?, read_json(&candidate.join("summary.json"))?);
    let (rr, cr) = (rs.get("result").ok_or("R's summary.json: no result")?, cs.get("result").ok_or("summary.json: no result")?);
    let mut checks = Vec::new();
    for f in ["emptydrops.tsv.gz", "ambient.tsv"] {
        compare_bytes("files", f, bytes(&reference.join(f)), bytes(&candidate.join(f)), &mut checks);
    }

    // the cells at the run's cut
    let fdr = cr.get("fdr").and_then(|v| v.as_f64()).ok_or("summary.json: no fdr")?;
    let cut_file = if fdr == 0.001 {
        Some("cells_fdr0.001.txt")
    } else if fdr == 0.01 {
        Some("cells_fdr0.01.txt")
    } else {
        None
    };
    let ours = scio::tenx::read_barcodes(&candidate.join("cells")).map_err(|e| format!("{}: {e}", candidate.join("cells").display()))?;
    match cut_file {
        Some(f) => {
            let text = std::fs::read_to_string(reference.join(f)).map_err(|e| format!("{}: {e}", reference.join(f).display()))?;
            let theirs: Vec<&str> = text.lines().collect();
            let nd = if ours.len() == theirs.len() { ours.iter().zip(&theirs).filter(|(a, b)| a != b).count() } else { ours.len().max(theirs.len()) };
            checks.push(check("cells", &format!("cells at FDR < {fdr}"), if nd == 0 { Status::Identical } else { Status::Differ }, theirs.len(), nd, format!("R {} ({f}), run {}, in order", theirs.len(), ours.len())));
        }
        None => checks.push(check("cells", &format!("cells at FDR < {fdr}"), Status::NotApplicable, 0, 0, "R's runs record the cells at 0.001 and 0.01 only")),
    }
    if fdr == 0.001 {
        compare_cells("cells", &reference.join("cells"), &candidate.join("cells"), "R", &mut checks)?;
    } else {
        checks.push(check("cells", "cells/", Status::NotApplicable, 0, 0, "R's cells/ is at the workflow's cut, 0.001"));
    }

    // summary.json's result
    let n_cells_key = if fdr == 0.01 { "n_cells_fdr0.01" } else { "n_cells" };
    let mut fields: Vec<(&str, Option<&Json>, Option<&Json>)> = vec![
        ("n_barcodes", rr.get("n_barcodes"), cr.get("n_barcodes")),
        ("n_features", rr.get("n_features"), cr.get("n_features")),
        ("n_kept_genes", rr.get("n_kept_genes"), cr.get("n_kept_genes")),
        ("n_tested", rr.get("n_tested"), cr.get("n_tested")),
        ("n_limited", rr.get("n_limited"), cr.get("n_limited")),
        ("n_retained", rr.get("n_retained"), cr.get("n_retained")),
        ("knee", rr.get("knee"), cr.get("knee")),
        ("inflection", rr.get("inflection"), cr.get("inflection")),
        ("knee_17g", rr.get("knee_17g"), cr.get("knee_17g")),
        ("inflection_17g", rr.get("inflection_17g"), cr.get("inflection_17g")),
        ("total_max", rr.get("total_max"), cr.get("total_max")),
        ("sum_ambient", rr.get("sum_ambient"), cr.get("sum_ambient")),
    ];
    if cut_file.is_some() {
        fields.push(("n_cells", rr.get(n_cells_key), cr.get("n_cells")));
    }
    let (rm, cm) = (rr.get("metadata"), cr.get("metadata"));
    for k in ["lower", "niters", "retain", "retain_17g"] {
        fields.push((k, rm.and_then(|m| m.get(k)), cm.and_then(|m| m.get(k))));
    }
    let (rg, cg) = (rr.get("rng"), cr.get("rng"));
    for k in ["seed", "before_sha256", "after_sha256", "uniforms"] {
        fields.push((k, rg.and_then(|m| m.get(k)), cg.and_then(|m| m.get(k))));
    }
    for (k, a, b) in fields {
        match (a, b) {
            (Some(a), Some(b)) => {
                let same = same_value(a, b);
                checks.push(check("result", k, if same { Status::Identical } else { Status::Differ }, 1, (!same) as usize, if same { String::new() } else { format!("R {}, run {}", a.to_text(0), b.to_text(0)) }));
            }
            _ => checks.push(check("result", k, Status::Missing, 0, 0, "absent on one side")),
        }
    }
    // alpha: Inf, which R's JSON writer gave as null in the first of M27's runs (tier T, production)
    match (rm.and_then(|m| m.get("alpha")), cm.and_then(|m| m.get("alpha"))) {
        (Some(Json::Null), Some(b)) => checks.push(check("result", "alpha", if b.as_str() == Some("Inf") { Status::Identical } else { Status::Differ }, 1, (b.as_str() != Some("Inf")) as usize, "R's JSON holds null, its writer's Inf")),
        (Some(a), Some(b)) => {
            let same = same_value(a, b);
            checks.push(check("result", "alpha", if same { Status::Identical } else { Status::Differ }, 1, (!same) as usize, ""));
        }
        _ => checks.push(check("result", "alpha", Status::Missing, 0, 0, "absent on one side")),
    }
    Ok(Report { reference: reference.to_path_buf(), candidate: candidate.to_path_buf(), checks, mode: None, grading: Vec::new() })
}

/// The run's `cells/` against the workflow's saved `_filtered_matrix/`.
pub fn compare_saved(saved: &Path, candidate: &Path) -> Result<Report, String> {
    let mut checks = Vec::new();
    compare_cells("saved", saved, &candidate.join("cells"), "saved", &mut checks)?;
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
                r.checks.extend(s.checks);
                r
            }
            None => s,
        });
    }
    Ok((report.ok_or("--reference or --saved is required")?, args))
}
