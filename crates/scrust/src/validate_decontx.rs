//! `scrust validate decontx` (docs/PLAN.md F5; milestone M35): a `scrust decontx` run against an R direct run
//! of the workflow's call (`validation/R/reference_decontx.R`) and against the workflow's saved object's RNA
//! counts. decontX's decontamination uses no BLAS, so every check is exact on any kernel.
//!
//! Against the R run (`--reference`):
//! - `contamination.tsv`: its five columns, line by line (R's sixth, `base_cluster`, is the label it was given);
//! - `phi.tsv.gz`, `eta.tsv.gz` (decompressed) and `loglik.txt`, byte for byte;
//! - `decontaminated_unrounded/` and `decontaminated/`: the barcodes and the feature lines, the MTX banner,
//!   the size line and every entry's text (the comment line names the software that wrote it);
//! - `summary.json`'s result, field by field: the cells, K, the iterations, `delta`, the log-likelihoods'
//!   number and last, the mean contamination, the background, the counts' facts (the SHA-256 of
//!   `decontXcounts`' values), the rounding's, the dropped barcodes and the digests of R's `.Random.seed`.
//!
//! Against the saved object (`--saved`, an export's `input/`: the saved object's RNA counts): `decontaminated/`'s
//! barcodes in order, every stored entry and value, and the row names (Seurat's: `make.unique` of the symbols,
//! `_` and `|` replaced by `-`) against the saved features.

use crate::cli::Args;
use doubletfinder::validate::{Check, Report, Status};
use scio::Json;
use std::path::Path;

fn check(stage: &str, name: &str, status: Status, n: usize, n_differ: usize, detail: impl Into<String>) -> Check {
    Check { stage: stage.into(), name: name.into(), status, n, n_differ, detail: detail.into() }
}

fn read_json(p: &Path) -> Result<Json, String> {
    let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    Json::parse(&t).map_err(|e| format!("{}: {e}", p.display()))
}

fn same_value(a: &Json, b: &Json) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
        _ => a.to_text(0) == b.to_text(0),
    }
}

fn text(p: &Path) -> Option<String> {
    scio::tenx::read_maybe_gz(p).ok().map(|b| String::from_utf8_lossy(&b).into_owned())
}

/// Two lists of lines, in order.
fn compare_lines(stage: &str, name: &str, a: Option<Vec<String>>, b: Option<Vec<String>>, checks: &mut Vec<Check>) {
    let (Some(a), Some(b)) = (a, b) else {
        checks.push(check(stage, name, Status::Missing, 0, 0, "absent on one side"));
        return;
    };
    let nd = a.iter().zip(&b).filter(|(x, y)| x != y).count() + a.len().abs_diff(b.len());
    let first = a.iter().zip(&b).position(|(x, y)| x != y).map_or("-".into(), |l| (l + 1).to_string());
    let detail = if nd == 0 { format!("{} lines", a.len()) } else { format!("{nd} lines differ (first at line {first}); R {} lines, run {}", a.len(), b.len()) };
    checks.push(check(stage, name, if nd == 0 { Status::Identical } else { Status::Differ }, a.len(), nd, detail));
}

fn lines(t: Option<String>) -> Option<Vec<String>> {
    t.map(|t| t.lines().map(str::to_string).collect())
}

/// A Matrix Market file's banner and its lines after the comments (the size line and the entries).
fn mtx_body(p: &Path) -> Option<Vec<String>> {
    let t = text(&scio::tenx::find(p, "matrix.mtx").ok()?)?;
    let mut l = t.lines();
    let mut out = vec![l.next()?.to_string()];
    out.extend(l.filter(|x| !x.starts_with('%')).map(str::to_string));
    Some(out)
}

/// The run against an R direct run.
pub fn compare(reference: &Path, candidate: &Path) -> Result<Report, String> {
    let (rs, cs) = (read_json(&reference.join("summary.json"))?, read_json(&candidate.join("summary.json"))?);
    let (rr, cr) = (rs.get("result").ok_or("R's summary.json: no result")?, cs.get("result").ok_or("summary.json: no result")?);
    let mut checks = Vec::new();
    let five = |t: Option<String>| t.map(|t| t.lines().map(|l| l.split('\t').take(5).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>());
    compare_lines("files", "contamination.tsv (columns 1-5)", five(text(&reference.join("contamination.tsv"))), five(text(&candidate.join("contamination.tsv"))), &mut checks);
    for f in ["phi.tsv.gz", "eta.tsv.gz", "loglik.txt"] {
        compare_lines("files", f, lines(text(&reference.join(f))), lines(text(&candidate.join(f))), &mut checks);
    }
    for d in ["decontaminated_unrounded", "decontaminated"] {
        let (rd, cd) = (reference.join(d), candidate.join(d));
        for f in ["barcodes.tsv", "features.tsv"] {
            let get = |p: &Path| scio::tenx::find(p, f).ok().and_then(|q| scio::tenx::read_lines(&q).ok());
            compare_lines(d, f, get(&rd), get(&cd), &mut checks);
        }
        compare_lines(d, "matrix.mtx (banner, size, entries)", mtx_body(&rd), mtx_body(&cd), &mut checks);
    }

    // umap.tsv (--umap, M37): through OpenBLAS, so compared when both runs used the same kernel (R's own layouts
    // differ between kernels, M33)
    let kernel = |j: &Json| j.get("run").and_then(|r| r.get("fingerprint")).and_then(|f| f.get("openblas_corename")).and_then(|v| v.as_str()).map(str::to_string);
    if candidate.join("umap.tsv").exists() {
        let (kr, kc) = (kernel(&rs), kernel(&cs));
        if kr.is_some() && kr == kc {
            compare_lines("files", "umap.tsv", lines(text(&reference.join("umap.tsv"))), lines(text(&candidate.join("umap.tsv"))), &mut checks);
        } else {
            checks.push(check("files", "umap.tsv", Status::NotApplicable, 0, 0, format!("OpenBLAS kernel {} in R's run, {} in this one: the UMAP goes through BLAS, and R's own layouts differ between kernels (M33)", kr.unwrap_or_default(), kc.unwrap_or_default())));
        }
    }
    let mut fields: Vec<(String, Option<&Json>, Option<&Json>)> = Vec::new();
    for k in ["n_cells", "n_features", "K", "z_given", "iteration", "delta", "n_loglik", "loglik_last", "contamination_mean", "dropped_barcodes"] {
        fields.push((k.into(), rr.get(k), cr.get(k)));
    }
    for (o, ks) in [
        ("background", &["barcodes", "total"][..]),
        ("decontxcounts", &["nnz", "input_nnz", "same_pattern_as_input", "explicit_zeros", "field", "x_sha256"][..]),
        ("rounded", &["n_cells", "nnz", "field", "dropped"][..]),
        ("rng", &["seed", "before_sha256", "after_sha256", "after_is_set_seed"][..]),
        ("run_params", &["maxIter", "delta", "estimateDelta", "convergence", "varGenes", "dbscanEps"][..]),
    ] {
        for k in ks {
            fields.push((format!("{o}.{k}"), rr.get(o).and_then(|m| m.get(k)), cr.get(o).and_then(|m| m.get(k))));
        }
    }
    // without a background (decontX's default, no --raw) both record none
    let no_background = matches!(rr.get("background"), Some(Json::Null)) && matches!(cr.get("background"), Some(Json::Null));
    if no_background {
        fields.retain(|(k, _, _)| !k.starts_with("background."));
        checks.push(check("result", "background", Status::Identical, 1, 0, "none on both sides (no --raw)"));
    }
    for (k, a, b) in fields {
        match (a, b) {
            (Some(a), Some(b)) => {
                let same = same_value(a, b);
                checks.push(check("result", &k, if same { Status::Identical } else { Status::Differ }, 1, (!same) as usize, if same { String::new() } else { format!("R {}, run {}", a.to_text(0), b.to_text(0)) }));
            }
            _ => checks.push(check("result", &k, Status::Missing, 0, 0, "absent on one side")),
        }
    }
    Ok(Report { reference: reference.to_path_buf(), candidate: candidate.to_path_buf(), checks, mode: None, grading: Vec::new() })
}

/// The run's `decontaminated/` against the saved object's RNA counts (an export's `input/`).
pub fn compare_saved(saved: &Path, candidate: &Path) -> Result<Report, String> {
    let mut checks = Vec::new();
    let stage = "saved";
    let cd = candidate.join("decontaminated");
    let (rb, cb) = (scio::tenx::read_barcodes(saved).map_err(|e| e.to_string())?, scio::tenx::read_barcodes(&cd).map_err(|e| e.to_string())?);
    compare_lines(stage, "decontaminated barcodes", Some(rb), Some(cb), &mut checks);
    let saved_rows: Vec<String> = scio::tenx::read_features(saved).map_err(|e| e.to_string())?.into_iter().map(|f| f.id).collect();
    let names: Vec<String> = scio::tenx::read_features(&cd).map_err(|e| e.to_string())?.into_iter().map(|f| f.name).collect();
    compare_lines(stage, "decontaminated row names (Seurat's)", Some(saved_rows), Some(scio::features::seurat_names(&names)), &mut checks);
    let (rm, cm) = (scio::sparse::read_mtx(saved).map_err(|e| e.to_string())?, scio::sparse::read_mtx(&cd).map_err(|e| e.to_string())?);
    let same_pattern = rm.nrow == cm.nrow && rm.ncol == cm.ncol && rm.p == cm.p && rm.i == cm.i;
    let nd = if same_pattern { rm.x.iter().zip(&cm.x).filter(|(a, b)| a.to_bits() != b.to_bits()).count() } else { rm.nnz().max(cm.nnz()) };
    let detail = format!("saved {} x {}, {} entries; written {} x {}, {} entries{}", rm.nrow, rm.ncol, rm.nnz(), cm.nrow, cm.ncol, cm.nnz(), if same_pattern { "" } else { "; the stored entries differ" });
    checks.push(check(stage, "decontaminated matrix", if nd == 0 { Status::Identical } else { Status::Differ }, rm.nnz(), nd, detail));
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
