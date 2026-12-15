//! `scrust decontx` (docs/PLAN.md F3, F5; milestone M35) on the committed tier-T fixtures
//! (`tests/fixtures/decontx/`), so on every machine and in CI. The two runs of the workflow's test data:
//! `tenx_test` (Cell Ranger's filtered matrix, `tenx_test/filtered/`) and `emptydrops_test` (emptyDrops' cells:
//! the test raw matrix's columns listed in `tests/fixtures/emptydrops/test/reference/cells_fdr0.001.txt`), each
//! with the base object's labels (`labels.tsv`) and the test raw matrix (`tests/fixtures/emptydrops/test/input/`)
//! as the background:
//!
//! - **against R:** the command must give R's direct run of the workflow's call (`reference/`, the portable
//!   profile; decontX uses no BLAS): `contamination.tsv` (its first five columns), `phi.tsv.gz`, `eta.tsv.gz`
//!   and `loglik.txt`, and in `summary.json` the cells, K, the iterations, `delta`, the log-likelihoods, the
//!   background, the SHA-256 of `decontXcounts`' values, the rounding and the digests of `.Random.seed`;
//! - **against the saved object:** `decontaminated/` holds the saved object's RNA counts
//!   (`tests/fixtures/doubletfinder/decontx_raw_*_test/input/`), checked by `scrust validate decontx --saved`;
//! - **in memory:** the library entry point's result, written, gives the command's files byte for byte;
//! - **threads:** the files do not depend on `--threads`;
//! - **the manifest** describes the output;
//! - **without a background** (no `--raw`; decontX estimates `eta`): against R's run with `background = NULL`
//!   (`reference_nobg/`, M35), and independent of `--threads`;
//! - **refusals:** one cluster, no `--clusters`, the later milestones' options, a previous run in `--out`.
//!
//! Tier P runs through validation/slurm/m35_tiers.sbatch; the stage-by-stage checks (X1-X3) are
//! crates/decontx/tests/x123_decontx.rs.

use decontx::run::{run, Labels, NoObserver, Params};
use scio::{Counts, Json};
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const FILES: [&str; 10] = [
    "contamination.tsv",
    "phi.tsv.gz",
    "eta.tsv.gz",
    "loglik.txt",
    "decontaminated_unrounded/matrix.mtx.gz",
    "decontaminated_unrounded/barcodes.tsv.gz",
    "decontaminated_unrounded/features.tsv.gz",
    "decontaminated/matrix.mtx.gz",
    "decontaminated/barcodes.tsv.gz",
    "decontaminated/features.tsv.gz",
];

fn scrust(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).args(args).output().expect("failed to run the scrust binary")
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m35").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.parent().unwrap()).unwrap();
    d
}

fn raw() -> PathBuf {
    fixtures().join("emptydrops/test/input")
}

/// The run's counts directory: the filtered matrix (tenx_test), or emptyDrops' cells written from the raw
/// matrix (emptydrops_test), as the workflow's `<sample>_emptydrops_filtered_matrix/` holds them.
fn counts(run: &str) -> PathBuf {
    if run == "tenx_test" {
        return fixtures().join("decontx/tenx_test/filtered");
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m35_inputs").join(run);
    if !dir.join("matrix.mtx.gz").exists() {
        let input = Counts::read(&raw()).unwrap();
        let cells = std::fs::read_to_string(fixtures().join("emptydrops/test/reference/cells_fdr0.001.txt")).unwrap();
        let want: std::collections::HashSet<&str> = cells.lines().collect();
        let keep: Vec<bool> = input.barcodes.iter().map(|b| want.contains(b.as_str())).collect();
        let tmp = dir.with_extension(format!("tmp{}", std::process::id()));
        input.keep_cells(&keep).write(&tmp, "scrust m35 test", 1).unwrap();
        let _ = std::fs::rename(&tmp, &dir);
    }
    dir
}

fn decontx(run: &str, out: &Path, extra: &[&str]) -> Output {
    let (c, l, r) = (counts(run), fixtures().join(format!("decontx/{run}/labels.tsv")), raw());
    let mut args = vec!["decontx", "--counts", c.to_str().unwrap(), "--clusters", l.to_str().unwrap(), "--raw", r.to_str().unwrap(), "--out", out.to_str().unwrap()];
    args.extend_from_slice(extra);
    let o = scrust(&args);
    assert!(o.status.success(), "scrust decontx {run} {extra:?}: {}", String::from_utf8_lossy(&o.stderr));
    o
}

fn text(p: &Path) -> String {
    String::from_utf8(scio::tenx::read_maybe_gz(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))).unwrap()
}

fn json(p: &Path) -> Json {
    Json::parse(&std::fs::read_to_string(p).unwrap()).unwrap()
}

fn same(a: &Json, b: &Json) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
        _ => a.to_text(0) == b.to_text(0),
    }
}

#[test]
fn decontx_reproduces_r_on_tier_t() {
    for run in ["tenx_test", "emptydrops_test"] {
        let reference = fixtures().join(format!("decontx/{run}/reference"));
        let out = tmp(run);
        decontx(run, &out, &["--threads", "3"]);
        let five = |t: String| t.lines().map(|l| l.split('\t').take(5).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
        assert!(five(text(&out.join("contamination.tsv"))) == five(text(&reference.join("contamination.tsv"))), "{run}: contamination.tsv differs from R's");
        for f in ["phi.tsv.gz", "eta.tsv.gz", "loglik.txt"] {
            assert!(text(&out.join(f)) == text(&reference.join(f)), "{run}: {f} differs from R's");
        }
        let (r, c) = (json(&reference.join("summary.json")), json(&out.join("summary.json")));
        let (rr, cr) = (r.get("result").unwrap(), c.get("result").unwrap());
        for k in ["n_cells", "n_features", "K", "iteration", "delta", "n_loglik", "loglik_last", "contamination_mean", "dropped_barcodes"] {
            assert!(same(rr.get(k).unwrap(), cr.get(k).unwrap()), "{run}: result {k}: R {}, run {}", rr.get(k).unwrap().to_text(0), cr.get(k).unwrap().to_text(0));
        }
        for (o, ks) in [("background", &["barcodes", "total"][..]), ("decontxcounts", &["nnz", "explicit_zeros", "field", "x_sha256"][..]), ("rounded", &["n_cells", "nnz", "field", "dropped"][..]), ("rng", &["before_sha256", "after_sha256"][..])] {
            for k in ks {
                let (a, b) = (rr.get(o).unwrap().get(k).unwrap(), cr.get(o).unwrap().get(k).unwrap());
                assert!(same(a, b), "{run}: result {o}.{k}: R {}, run {}", a.to_text(0), b.to_text(0));
            }
        }
        // decontaminated/ is the saved object's RNA counts; the manifest describes the output
        let saved = fixtures().join(format!("doubletfinder/decontx_raw_{run}/input"));
        let o = scrust(&["validate", "decontx", "--saved", saved.to_str().unwrap(), "--candidate", out.to_str().unwrap()]);
        assert!(o.status.success(), "{run}: scrust validate decontx --saved: {}", String::from_utf8_lossy(&o.stderr));
        let o = scrust(&["validate", "manifest", "--dir", out.to_str().unwrap()]);
        assert!(o.status.success(), "{run}: the manifest: {}", String::from_utf8_lossy(&o.stderr));
        // the unrounded directory is the input's stored pattern
        let (input, unrounded) = (Counts::read(&counts(run)).unwrap(), Counts::read(&out.join("decontaminated_unrounded")).unwrap());
        assert_eq!((&unrounded.matrix.p, &unrounded.matrix.i, &unrounded.barcodes, &unrounded.feature_lines), (&input.matrix.p, &input.matrix.i, &input.barcodes, &input.feature_lines), "{run}: decontaminated_unrounded/'s pattern");
    }
}

#[test]
fn decontx_in_memory_and_threads() {
    let run_name = "tenx_test";
    let one = tmp("threads1");
    decontx(run_name, &one, &["--threads", "1"]);
    let many = tmp("threads5");
    decontx(run_name, &many, &["--threads", "5"]);
    // in memory: the library's result, written as the command writes it
    let mem = tmp("in_memory");
    std::fs::create_dir_all(&mem).unwrap();
    let cells = Counts::read(&counts(run_name)).unwrap();
    let t = std::fs::read_to_string(fixtures().join("decontx/tenx_test/labels.tsv")).unwrap();
    let labels: std::collections::HashMap<&str, &str> = t.lines().skip(1).map(|l| l.split_once('\t').unwrap()).collect();
    let z = cells.barcodes.iter().map(|b| labels[b.as_str()].to_string()).collect();
    let background = Counts::read(&raw()).unwrap();
    let d = run(Cow::Owned(cells), Some(&background), Labels::Given(z), &Params::workflow(), 2, &mut NoObserver).unwrap();
    decontx::output::write(&d, &mem, 1).unwrap();
    for f in FILES {
        let a = std::fs::read(one.join(f)).unwrap();
        assert!(a == std::fs::read(many.join(f)).unwrap(), "{f} depends on --threads");
        assert!(a == std::fs::read(mem.join(f)).unwrap(), "{f}: the in-memory route differs from the command's");
    }
    let (a, b) = (json(&one.join("summary.json")), json(&many.join("summary.json")));
    assert_eq!(a.get("result"), b.get("result"), "summary.json's result depends on --threads");
}

#[test]
fn decontx_without_background() {
    for run in ["tenx_test", "emptydrops_test"] {
        let (c, l) = (counts(run), fixtures().join(format!("decontx/{run}/labels.tsv")));
        let reference = fixtures().join(format!("decontx/{run}/reference_nobg"));
        let mut outs = Vec::new();
        for t in ["1", "4"] {
            let out = tmp(&format!("no_background_{run}_{t}"));
            let o = scrust(&["decontx", "--counts", c.to_str().unwrap(), "--clusters", l.to_str().unwrap(), "--out", out.to_str().unwrap(), "--threads", t]);
            assert!(o.status.success(), "{run} without --raw: {}", String::from_utf8_lossy(&o.stderr));
            outs.push(out);
        }
        for f in FILES {
            assert!(std::fs::read(outs[0].join(f)).unwrap() == std::fs::read(outs[1].join(f)).unwrap(), "{run} without --raw, {f} depends on --threads");
        }
        // against R's run with background = NULL (decontX's default: eta estimated each iteration)
        let five = |t: String| t.lines().map(|l| l.split('\t').take(5).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
        assert!(five(text(&outs[0].join("contamination.tsv"))) == five(text(&reference.join("contamination.tsv"))), "{run} without --raw: contamination.tsv differs from R's");
        for f in ["phi.tsv.gz", "eta.tsv.gz", "loglik.txt"] {
            assert!(text(&outs[0].join(f)) == text(&reference.join(f)), "{run} without --raw: {f} differs from R's");
        }
        let (r, s) = (json(&reference.join("summary.json")), json(&outs[0].join("summary.json")));
        let (rr, cr) = (r.get("result").unwrap(), s.get("result").unwrap());
        assert_eq!(cr.get("background"), Some(&Json::Null));
        for k in ["n_cells", "K", "iteration", "delta", "loglik_last", "contamination_mean", "dropped_barcodes"] {
            assert!(same(rr.get(k).unwrap(), cr.get(k).unwrap()), "{run} without --raw: result {k}");
        }
        for (o, k) in [("decontxcounts", "x_sha256"), ("rounded", "nnz"), ("rounded", "dropped"), ("rng", "after_sha256")] {
            assert!(same(rr.get(o).unwrap().get(k).unwrap(), cr.get(o).unwrap().get(k).unwrap()), "{run} without --raw: result {o}.{k}");
        }
        let o = scrust(&["validate", "manifest", "--dir", outs[0].to_str().unwrap()]);
        assert!(o.status.success(), "the manifest: {}", String::from_utf8_lossy(&o.stderr));
    }
}

#[test]
fn decontx_rejects_what_it_does_not_do() {
    let (c, l, r) = (counts("tenx_test"), fixtures().join("decontx/tenx_test/labels.tsv"), raw());
    let out = tmp("refusals");
    let one = tmp("one_cluster.tsv");
    let labels = std::fs::read_to_string(&l).unwrap();
    std::fs::write(&one, labels.lines().enumerate().map(|(i, x)| if i == 0 { format!("{x}\n") } else { format!("{}\t0\n", x.split('\t').next().unwrap()) }).collect::<String>()).unwrap();
    let base = |clusters: &Path| vec!["decontx".to_string(), "--counts".into(), c.display().to_string(), "--clusters".into(), clusters.display().to_string(), "--raw".into(), r.display().to_string(), "--out".into(), out.display().to_string()];
    for (extra, clusters, why) in [
        (vec![], one.as_path(), "one cluster"),
        (vec!["--own-clusters"], l.as_path(), "decontX's own clustering (M38)"),
        (vec!["--umap"], l.as_path(), "decontX's UMAP (M37)"),
        (vec!["--cluster"], l.as_path(), "the chain (M36)"),
        (vec!["--delta", "1"], l.as_path(), "a delta of one number"),
        (vec!["--max-iter", "0"], l.as_path(), "no iteration"),
    ] {
        let mut a = base(clusters);
        a.extend(extra.iter().map(|s| s.to_string()));
        let a: Vec<&str> = a.iter().map(String::as_str).collect();
        let o = scrust(&a);
        assert_eq!(o.status.code(), Some(2), "{why}: {}", String::from_utf8_lossy(&o.stderr));
        assert!(!out.join("summary.json").exists(), "{why}: wrote an output");
    }
    let o = scrust(&["decontx", "--counts", c.to_str().unwrap(), "--out", out.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2), "no --clusters: {}", String::from_utf8_lossy(&o.stderr));
    decontx("tenx_test", &out, &[]);
    let o = scrust(&base(&l).iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(o.status.code(), Some(2), "a previous run in --out: {}", String::from_utf8_lossy(&o.stderr));
}
