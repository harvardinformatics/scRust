//! `scrust-soupx`: SoupX 1.6.2 as the workflow's `soupx.R` calls it (docs/PLAN.md Part G; milestone M44), a
//! separate GPL-2-only program (decision G-1). A thin layer: it reads the inputs, calls [`soupx::run::run`] and
//! writes [`soupx::output`]'s files and `summary.json` with the output manifest (docs/output_manifest.md).
//!
//!   scrust-soupx --counts <10x filtered dir> --raw <10x raw dir> --clusters <labels.tsv> --out <dir> [options]
//!   scrust-soupx validate --out <dir> [--reference <R run dir>] [--saved <10x dir>]

mod args;
mod validate;

use std::collections::HashMap;
use std::path::Path;

use scio::counts::Counts;
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::text::fmt17;
use scio::Json;
use soupx::estimate::Params;
use soupx::output::{self, CORRECTED, ESTIMATES, MARKERS, METADATA, POSTERIOR, SOUP_PROFILE, UNROUNDED};
use soupx::profile::{SoupBuilder, SoupProfile};
use soupx::run::{run, Corrected, Rho, RunParams};

use args::{Args, Phases};

const USAGE: &str = "\
scrust-soupx: SoupX 1.6.2's ambient RNA correction, as the workflow's soupx.R calls it (GPL-2.0-only)

  scrust-soupx --counts <dir> --raw <dir> --clusters <file> --out <dir> [options]
  scrust-soupx validate --out <dir> [--reference <R run dir>] [--saved <10x dir>]

Inputs:
  --counts <dir>         the cells: a 10x directory (Cell Ranger's filtered matrix, or emptyDrops' cells)
  --raw <dir>            the raw droplets: a 10x directory with the same features; read as a stream, never
                         held whole, for the soup profile (droplets with a total in --soup-range)
  --clusters <file>      every cell's cluster: barcode<TAB>label with a header line (scrust cluster's
                         seurat_clusters.tsv, or the base object's labels)
Contamination (autoEstCont, then the workflow's fallback to forceAccept after any error):
  --tfidf-min 1  --soup-quantile 0.9  --max-markers 100  --contamination-range 0.01,0.8
  --rho-max-fdr 0.2  --prior-rho 0.05  --prior-rho-sd 0.1
  --rho <x>              set the fraction by hand (setContaminationFraction) instead of estimating it
  --force-accept         with --rho: accept a fraction above 0.5
Correction (adjustCounts, method subtraction):
  --adjust clusters|cells   through the clusters (the workflow's) or cell by cell (clusters = FALSE)
  --seed 12345           set.seed before autoEstCont; the rounding draws from it
  --soup-range 0,100     the soup droplets' totals (open interval)
  --collate en_US.UTF-8  the R session's LC_COLLATE to reproduce (C: byte order)
  --threads N            for writing (default: SLURM_CPUS_PER_TASK or 1); the files do not depend on it
Outputs in --out: soup_profile.tsv, markers.tsv, estimates.tsv, posterior.tsv (with autoEstCont),
metadata.tsv, corrected_unrounded/ (adjustCounts without rounding: real values), corrected/ (rounded: the
workflow's corrected counts), summary.json (the result, the run, and the files' manifest).
";

const SWITCHES: [&str; 1] = ["force-accept"];

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let r = match argv.first().map(String::as_str) {
        None | Some("--help") | Some("-h") => {
            print!("{USAGE}");
            Ok(())
        }
        Some("--version") => {
            println!("scrust-soupx {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        Some("validate") => validate::main(&argv[1..]),
        Some(_) => main_run(&argv),
    };
    if let Err(e) = r {
        eprintln!("scrust-soupx: {e}");
        std::process::exit(1);
    }
}

/// `--clusters`: barcode<TAB>label after a header line.
fn read_labels(path: &Path) -> Result<HashMap<String, String>, String> {
    let text = scio::tenx::read_text(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut map = HashMap::new();
    for (n, line) in text.lines().enumerate().skip(1) {
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let mut f = line.split('\t');
        let (Some(b), Some(l)) = (f.next(), f.next()) else {
            return Err(format!("{}: line {}: not barcode<TAB>label", path.display(), n + 1));
        };
        if map.insert(b.to_string(), l.to_string()).is_some() {
            return Err(format!("{}: barcode {b} listed twice", path.display()));
        }
    }
    Ok(map)
}

/// The soup profile of the raw matrix, read as a stream; a file not sorted by column is read whole instead.
fn soup_profile(raw: &Path, features: &[String], range: (f64, f64)) -> Result<SoupProfile, String> {
    let raw_features = scio::tenx::read_lines(&scio::tenx::find(raw, "features.tsv").map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    if raw_features != features {
        return Err(format!("{}: the raw matrix's features are not the counts' (SoupChannel requires the same genes in the same order)", raw.display()));
    }
    let b: std::cell::RefCell<Option<SoupBuilder>> = std::cell::RefCell::new(None);
    let nrow = features.len();
    let (_, sorted) = scio::sparse::read_mtx_stream(
        raw,
        &mut |s| {
            if s.nrow != nrow {
                return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, format!("{}: {} rows for {nrow} features", raw.display(), s.nrow)));
            }
            *b.borrow_mut() = Some(SoupBuilder::new(s.nrow, s.ncol, range));
            Ok(())
        },
        &mut |i, j, x| b.borrow_mut().as_mut().unwrap().add(i, j, x),
    )
    .map_err(|e| e.to_string())?;
    if sorted {
        return Ok(b.into_inner().unwrap().finish());
    }
    let m = Counts::read(raw).map_err(|e| e.to_string())?;
    Ok(SoupProfile::from_counts(&m, range))
}

fn pair(s: &str, what: &str) -> Result<(f64, f64), String> {
    let v: Vec<&str> = s.split(',').collect();
    match (v.len(), v.first().and_then(|a| a.parse().ok()), v.get(1).and_then(|b| b.parse().ok())) {
        (2, Some(a), Some(b)) => Ok((a, b)),
        _ => Err(format!("--{what}: two numbers, a,b")),
    }
}

fn params(args: &Args) -> Result<RunParams, String> {
    let d = Params::default();
    let mut p = RunParams::workflow();
    p.rho = match args.get("rho") {
        Some(r) => {
            let rho: f64 = r.parse().map_err(|_| "--rho: a number".to_string())?;
            for o in ["tfidf-min", "soup-quantile", "max-markers", "contamination-range", "rho-max-fdr", "prior-rho", "prior-rho-sd"] {
                if args.get(o).is_some() {
                    return Err(format!("--{o}: for the estimate, not with --rho"));
                }
            }
            Rho::Given { rho, force_accept: args.flag("force-accept") }
        }
        None => {
            if args.flag("force-accept") {
                return Err("--force-accept goes with --rho (the estimate falls back to it by itself, as the workflow does)".into());
            }
            let range = match args.get("contamination-range") {
                Some(s) => pair(s, "contamination-range")?,
                None => d.contamination_range,
            };
            Rho::Auto(Params {
                tfidf_min: args.number("tfidf-min", d.tfidf_min)?,
                soup_quantile: args.number("soup-quantile", d.soup_quantile)?,
                max_markers: args.number("max-markers", d.max_markers)?,
                contamination_range: range,
                rho_max_fdr: args.number("rho-max-fdr", d.rho_max_fdr)?,
                prior_rho: args.number("prior-rho", d.prior_rho)?,
                prior_rho_std_dev: args.number("prior-rho-sd", d.prior_rho_std_dev)?,
            })
        }
    };
    p.adjust_by_clusters = match args.get("adjust").unwrap_or("clusters") {
        "clusters" => true,
        "cells" => false,
        o => return Err(format!("--adjust {o}: clusters or cells")),
    };
    p.seed = args.number("seed", p.seed)?;
    if let Some(c) = args.get("collate") {
        p.collate = c.to_string();
    }
    Ok(p)
}

fn params_json(p: &RunParams, soup_range: (f64, f64)) -> Json {
    let mut v = vec![];
    match &p.rho {
        Rho::Auto(a) => {
            v.push(("rho", Json::Str("autoEstCont".into())));
            v.push(("tfidf_min", Json::Str(fmt17(a.tfidf_min))));
            v.push(("soup_quantile", Json::Str(fmt17(a.soup_quantile))));
            v.push(("max_markers", Json::Int(a.max_markers as i64)));
            v.push(("contamination_range", Json::Vector(vec![Json::Str(fmt17(a.contamination_range.0)), Json::Str(fmt17(a.contamination_range.1))])));
            v.push(("rho_max_fdr", Json::Str(fmt17(a.rho_max_fdr))));
            v.push(("prior_rho", Json::Str(fmt17(a.prior_rho))));
            v.push(("prior_rho_sd", Json::Str(fmt17(a.prior_rho_std_dev))));
        }
        Rho::Given { rho, force_accept } => {
            v.push(("rho", Json::Str(fmt17(*rho))));
            v.push(("force_accept", Json::Bool(*force_accept)));
        }
    }
    v.push(("adjust", Json::Str(if p.adjust_by_clusters { "clusters" } else { "cells" }.into())));
    v.push(("method", Json::Str("subtraction".into())));
    v.push(("soup_range", Json::Vector(vec![Json::Str(fmt17(soup_range.0)), Json::Str(fmt17(soup_range.1))])));
    v.push(("collate", Json::Str(p.collate.clone())));
    Json::obj(v)
}

/// R's digest of `.Random.seed`: SHA-256 of the integers joined by commas.
fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

fn strs(v: &[String]) -> Json {
    Json::Vector(v.iter().map(|s| Json::Str(s.clone())).collect())
}

/// `summary.json`'s `result`.
fn result_json(c: &Corrected, unrounded: &scio::tenx::Written, corrected: &scio::tenx::Written) -> Json {
    let mut v = vec![
        ("n_cells", Json::Int(c.barcodes.len() as i64)),
        ("n_features", Json::Int(c.feature_lines.len() as i64)),
        ("rho", Json::Str(fmt17(c.rho))),
        (
            "soup",
            Json::obj(vec![
                ("raw_droplets", Json::Int(c.soup.raw_droplets as i64)),
                ("droplets", Json::Int(c.soup.droplets as i64)),
                ("total", Json::Str(fmt17(c.soup.total))),
            ]),
        ),
    ];
    if let Some(e) = &c.estimate {
        let f = &e.fit;
        v.push(("rho_est", Json::Str(fmt17(f.rho_est))));
        v.push(("rho_fwhm", Json::Vector(vec![Json::Str(fmt17(f.rho_fwhm.0)), Json::Str(fmt17(f.rho_fwhm.1))])));
        v.push(("n_clusters", Json::Int(f.clusters.len() as i64)));
        v.push(("markers_tfidf", Json::Int(f.markers.len() as i64)));
        v.push(("markers_soup", Json::Int(f.filt_pass as i64)));
        v.push(("markers_used", Json::Int(f.targets.len() as i64)));
        v.push(("estimates", Json::Int(f.dd.len() as i64)));
        v.push(("estimates_used", Json::Int(f.dd.iter().filter(|d| d.use_est).count() as i64)));
        v.push(("soup_min", Json::Str(fmt17(f.soup_min))));
        v.push(("force_accept_used", Json::Bool(e.first_error.is_some())));
        v.push(("first_error", e.first_error.clone().map(Json::Str).unwrap_or(Json::Null)));
        v.push(("messages", strs(&e.log.messages)));
        v.push(("warnings", strs(&e.log.warnings)));
    }
    if let Some(l) = &c.given_log {
        v.push(("messages", strs(&l.messages)));
        v.push(("warnings", strs(&l.warnings)));
    }
    let integral = |m: &scio::sparse::CscMatrix| m.x.iter().filter(|&&x| x != x.floor()).count();
    v.push((
        "unrounded",
        Json::obj(vec![
            ("nnz", Json::Int(unrounded.nnz as i64)),
            ("field", Json::Str(unrounded.field.into())),
            ("fractional", Json::Int(integral(&c.adjusted.unrounded) as i64)),
            ("explicit_zeros", Json::Int(c.adjusted.unrounded.x.iter().filter(|&&x| x == 0.0).count() as i64)),
        ]),
    ));
    v.push((
        "corrected",
        Json::obj(vec![
            ("nnz", Json::Int(corrected.nnz as i64)),
            ("field", Json::Str(corrected.field.into())),
            ("explicit_zeros", Json::Int(c.corrected.x.iter().filter(|&&x| x == 0.0).count() as i64)),
        ]),
    ));
    v.push(("rng_after_rounding_sha256", Json::Str(rng_digest(&c.random_seed))));
    Json::obj(v)
}

fn main_run(argv: &[String]) -> Result<(), String> {
    let args = Args::parse(argv, &SWITCHES)?;
    args.only(&[
        "counts", "raw", "clusters", "out", "tfidf-min", "soup-quantile", "max-markers", "contamination-range", "rho-max-fdr", "prior-rho", "prior-rho-sd", "rho",
        "force-accept", "adjust", "seed", "soup-range", "collate", "threads",
    ])?;
    let mut phases = Phases::new();
    let start_time = args::utc_now();
    let counts_dir = args.path("counts")?;
    let raw_dir = args.path("raw")?;
    let clusters_path = args.path("clusters")?;
    let out = args.path("out")?;
    let threads = args.threads()?;
    let p = params(&args)?;
    let soup_range = match args.get("soup-range") {
        Some(s) => pair(s, "soup-range")?,
        None => (0.0, 100.0),
    };
    // the output directory: new or empty of our files
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    for f in [SOUP_PROFILE, MARKERS, ESTIMATES, POSTERIOR, METADATA, UNROUNDED, CORRECTED, "summary.json"] {
        if out.join(f).exists() {
            return Err(format!("{}: already holds {f}; use an empty --out", out.display()));
        }
    }
    // read
    let counts = Counts::read(&counts_dir).map_err(|e| format!("--counts {}: {e}", counts_dir.display()))?;
    let labels = read_labels(&clusters_path)?;
    let missing: Vec<&String> = counts.barcodes.iter().filter(|b| !labels.contains_key(*b)).collect();
    if !missing.is_empty() {
        return Err(format!(
            "--clusters: {} of {} cells have no cluster (e.g. {}); SoupX's setClusters needs one for every cell",
            missing.len(),
            counts.n_cells(),
            missing[0]
        ));
    }
    let clusters: Vec<String> = counts.barcodes.iter().map(|b| labels[b].clone()).collect();
    phases.mark("read_counts");
    let soup = soup_profile(&raw_dir, &counts.feature_lines, soup_range)?;
    phases.mark("soup_profile");
    // call
    let c = run(&counts, soup, clusters, &p)?;
    drop(counts);
    phases.mark("soupx");
    // write
    let software = format!("scrust-soupx {}", env!("CARGO_PKG_VERSION"));
    let (_, written) = output::write(&c, &out, &software, threads).map_err(|e| e.to_string())?;
    phases.mark("write");
    // the manifest (C3f)
    let digest_dir = |option: &str, dir: &Path| -> Result<ProvInput, String> {
        let files = scio::tenx::input_files(dir).map_err(|e| e.to_string())?;
        ProvInput::digest(option, dir, &files.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())
    };
    let inputs = vec![
        digest_dir("counts", &counts_dir)?,
        digest_dir("raw", &raw_dir)?,
        ProvInput::digest("clusters", clusters_path.parent().unwrap_or(Path::new("")), &[clusters_path.as_path()]).map_err(|e| e.to_string())?,
    ];
    let mut command_line = vec!["scrust-soupx".to_string()];
    command_line.extend(argv.iter().cloned());
    let mut m = Manifest::new(
        "soupx",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line,
            command: scio::manifest::canonical_command("soupx", argv, &["out", "threads"], &SWITCHES),
            inputs,
            reproduces: vec![
                "SoupX 1.6.2 (SoupChannel, setClusters, autoEstCont, adjustCounts(roundToInt = TRUE)), as scRNAseq-preprocessing's workflow/scripts/soupx.R calls it".into(),
                "R 4.5.3 (nmath; collation through ICU 78.3)".into(),
            ],
            parameters: params_json(&p, soup_range),
            seeds: Json::obj(vec![("set.seed before autoEstCont; the rounding's rbinom draws from it", Json::Int(p.seed as i64))]),
        },
    );
    m.push(Manifest::summary_entry());
    m.push(
        Entry::new(SOUP_PROFILE, "soupx_soup_profile", "none", "tsv", "the soup profile (estimateSoup): one row per feature in the input's order: id, symbol, est (the feature's share of the soup), counts")
            .header(true)
            .rows(Ids::named("features", SOUP_PROFILE, "id")),
    );
    if c.estimate.is_some() {
        m.push(Entry::new(MARKERS, "soupx_markers", "none", "tsv", "autoEstCont's markers (fit$markersUsed)").header(true));
        m.push(Entry::new(ESTIMATES, "soupx_estimates", "none", "tsv", "autoEstCont's estimates (fit$dd), one row per marker and cluster").header(true));
        m.push(Entry::new(POSTERIOR, "soupx_posterior", "none", "tsv", "the contamination fraction's grid, posterior and prior").header(true));
    }
    m.push(
        Entry::new(METADATA, "soupx_metadata", "none", "tsv", "one row per cell, in input order: barcode, nUMIs, clusters, rho")
            .header(true)
            .rows(Ids::named("cells", METADATA, "barcode")),
    );
    let push_dir = |m: &mut Manifest, dir: &str, w: &scio::tenx::Written, roles: [&str; 3], what: &str| {
        let (mf, bf, ff) = (format!("{dir}/matrix.mtx.gz"), format!("{dir}/barcodes.tsv.gz"), format!("{dir}/features.tsv.gz"));
        m.push(Entry::new(&mf, roles[0], "raw_counts", "matrix_market", what).shape(&[w.nrow, w.ncol]).nnz(w.nnz).rows(Ids::numbered("features", &ff, 2)).columns(Ids::numbered("cells", &bf, 1)));
        m.push(Entry::new(&bf, roles[1], "none", "tsv", "the cells' barcodes, one per line, in input order").header(false));
        m.push(Entry::new(&ff, roles[2], "none", "tsv", "the input's feature lines: id, name, type").header(false));
    };
    push_dir(
        &mut m,
        UNROUNDED,
        &written.unrounded,
        scio::manifest::CORRECTED_UNROUNDED_ROLES,
        "SoupX's adjustCounts without roundToInt: every cell, the input's stored entries less their soup (corrected counts on the raw count scale, not integers; MTX field real)",
    );
    push_dir(
        &mut m,
        CORRECTED,
        &written.corrected,
        scio::manifest::RAW_ROLES,
        "the corrected counts as the workflow keeps them: adjustCounts(roundToInt = TRUE), the stored entries rounded at random (floor + rbinom); integers on the raw count scale (the saved object's RNA counts)",
    );
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    m.fill_digests(&out, threads).map_err(|e| e.to_string())?;
    let problems = m.check(&out, false).map_err(|e| e.to_string())?;
    if !problems.is_empty() {
        return Err(format!("the output manifest does not describe {}: {}", out.display(), problems.join("; ")));
    }
    let result = result_json(&c, &written.unrounded, &written.corrected);
    let run_info = Json::obj(vec![
        ("program", Json::Str(format!("scrust-soupx {}", env!("CARGO_PKG_VERSION")))),
        ("start_time", Json::Str(start_time)),
        ("threads", Json::Int(threads as i64)),
        ("slurm_job_id", std::env::var("SLURM_JOB_ID").map(Json::Str).unwrap_or(Json::Null)),
        ("elapsed_s", Json::Num(phases.elapsed())),
        ("phases", phases.to_json()),
        ("peak_rss_kib", args::peak_rss_kib().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null)),
        ("fingerprint", args::fingerprint()),
    ]);
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", m.to_json())]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    let fa = c.estimate.as_ref().map(|e| e.first_error.is_some()).unwrap_or(false);
    eprintln!(
        "scrust-soupx: {} cells, rho {}{}; {} soup droplets; {:.1} s, {} threads, peak RSS {:.2} GiB",
        c.barcodes.len(),
        fmt17(c.rho),
        if fa { " (forceAccept)" } else { "" },
        c.soup.droplets,
        phases.elapsed(),
        threads,
        args::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
