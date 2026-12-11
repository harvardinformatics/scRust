//! `scrust emptydrops` (docs/PLAN.md E3, E5; milestone M30) on the committed tier-T fixtures
//! (`tests/fixtures/emptydrops/test/`), so on every machine and in CI:
//!
//! - **against R:** from the workflow's test raw matrix (`input/`), the command must give R's direct run of
//!   the workflow's call (`reference/`, the portable profile) byte for byte: `emptydrops.tsv.gz`
//!   (decompressed) and `ambient.tsv`; the called barcodes at the default cut and at `--fdr 0.01`
//!   (`cells_fdr*.txt`); and in `summary.json` the counts, the knee, `retain` and the digests of
//!   `.Random.seed` before and after the call. `cells/` must be the input's counts of the called barcodes,
//!   every stored entry as it is, with the input's feature lines. emptyDrops uses no BLAS, so this holds
//!   under any kernel;
//! - **in memory:** the library entry point's result, written, gives the command's files byte for byte;
//! - **threads:** the files do not depend on `--threads`;
//! - **the manifest** describes the output, and `scrust validate emptydrops` passes against `reference/`;
//! - **refusals:** unknown options, a previous run in `--out`, an `--fdr` out of range.
//!
//! Tier P and the saved outputs run through validation/slurm/m30_tiers.sbatch.

use emptydrops::run::{run, NoObserver, Params};
use scio::{Counts, Json};
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const FILES: [&str; 5] = ["emptydrops.tsv.gz", "ambient.tsv", "cells/matrix.mtx.gz", "cells/barcodes.tsv.gz", "cells/features.tsv.gz"];

fn scrust(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).args(args).output().expect("failed to run the scrust binary")
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/emptydrops/test")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m30").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.parent().unwrap()).unwrap();
    d
}

fn emptydrops(out: &Path, extra: &[&str]) -> Output {
    let input = fixtures().join("input");
    let mut args = vec!["emptydrops", "--raw", input.to_str().unwrap(), "--out", out.to_str().unwrap()];
    args.extend_from_slice(extra);
    let o = scrust(&args);
    assert!(o.status.success(), "scrust emptydrops {extra:?}: {}", String::from_utf8_lossy(&o.stderr));
    o
}

fn text(p: &Path) -> String {
    String::from_utf8(scio::tenx::read_maybe_gz(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))).unwrap()
}

fn json(p: &Path) -> Json {
    Json::parse(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The input's counts of the barcodes listed in `cells`, in input order.
fn input_restricted(cells: &str) -> Counts {
    let input = Counts::read(&fixtures().join("input")).unwrap();
    let want: std::collections::HashSet<&str> = cells.lines().collect();
    let keep: Vec<bool> = input.barcodes.iter().map(|b| want.contains(b.as_str())).collect();
    input.keep_cells(&keep)
}

#[test]
fn emptydrops_reproduces_r_on_tier_t() {
    let reference = fixtures().join("reference");
    let out = tmp("default");
    emptydrops(&out, &["--threads", "2"]);
    for f in ["emptydrops.tsv.gz", "ambient.tsv"] {
        assert!(text(&out.join(f)) == text(&reference.join(f)), "{f} differs from R's");
    }
    let cells = text(&reference.join("cells_fdr0.001.txt"));
    let written = Counts::read(&out.join("cells")).unwrap();
    assert_eq!(written.barcodes.iter().map(|b| format!("{b}\n")).collect::<String>(), cells, "the cells at FDR < 0.001");
    assert_eq!(written, input_restricted(&cells), "cells/: the input's counts of the cells");

    let (r, c) = (json(&reference.join("summary.json")), json(&out.join("summary.json")));
    let (rr, cr) = (r.get("result").unwrap(), c.get("result").unwrap());
    for k in ["n_barcodes", "n_features", "n_kept_genes", "n_tested", "n_limited", "n_retained", "n_cells", "knee", "inflection", "knee_17g", "inflection_17g", "total_max", "sum_ambient"] {
        let (a, b) = (cr.get(k).unwrap(), rr.get(k).unwrap());
        match (a.as_f64(), b.as_f64()) {
            (Some(x), Some(y)) => assert_eq!(x.to_bits(), y.to_bits(), "result {k}: {x} vs R {y}"),
            _ => assert_eq!(a.to_text(0), b.to_text(0), "result {k}"),
        }
    }
    assert_eq!(cr.get("metadata").unwrap().get("retain_17g"), rr.get("metadata").unwrap().get("retain_17g"), "retain");
    for k in ["before_sha256", "after_sha256"] {
        assert_eq!(cr.get("rng").unwrap().get(k), rr.get("rng").unwrap().get(k), ".Random.seed {k}");
    }

    // the cut before pipeline 665b78d
    let out01 = tmp("fdr0.01");
    emptydrops(&out01, &["--fdr", "0.01"]);
    let cells01 = text(&reference.join("cells_fdr0.01.txt"));
    assert_eq!(Counts::read(&out01.join("cells")).unwrap(), input_restricted(&cells01), "cells/ at FDR < 0.01");
    assert!(text(&out01.join("emptydrops.tsv.gz")) == text(&out.join("emptydrops.tsv.gz")), "the table depends on --fdr");

    // the manifest, and the validator
    let o = scrust(&["validate", "manifest", "--dir", out.to_str().unwrap()]);
    assert!(o.status.success(), "the manifest: {}", String::from_utf8_lossy(&o.stderr));
    let report = out.with_extension("validate.json");
    let o = scrust(&["validate", "emptydrops", "--reference", reference.to_str().unwrap(), "--candidate", out.to_str().unwrap(), "--json", report.to_str().unwrap()]);
    assert!(o.status.success(), "scrust validate emptydrops: {}", String::from_utf8_lossy(&o.stderr));
    let o = scrust(&["validate", "emptydrops", "--reference", reference.to_str().unwrap(), "--candidate", out01.to_str().unwrap()]);
    assert!(o.status.success(), "scrust validate emptydrops at 0.01: {}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn emptydrops_in_memory_and_threads() {
    let one = tmp("threads1");
    emptydrops(&one, &["--threads", "1"]);
    let many = tmp("threads5");
    emptydrops(&many, &["--threads", "5"]);
    // in memory: the library's result, written as the command writes it
    let mem = tmp("in_memory");
    std::fs::create_dir_all(&mem).unwrap();
    let raw = Counts::read(&fixtures().join("input")).unwrap();
    let c = run(Cow::Owned(raw), &Params::workflow(), 3, &mut NoObserver).unwrap();
    emptydrops::output::write_tables(&c, &mem).unwrap();
    c.cells.write(&mem.join("cells"), &format!("scrust {} emptydrops", env!("CARGO_PKG_VERSION")), 1).unwrap();
    for f in FILES {
        let a = std::fs::read(one.join(f)).unwrap();
        assert!(a == std::fs::read(many.join(f)).unwrap(), "{f} depends on --threads");
        assert!(a == std::fs::read(mem.join(f)).unwrap(), "{f}: the in-memory route differs from the command's");
    }
    let (a, b) = (json(&one.join("summary.json")), json(&many.join("summary.json")));
    assert_eq!(a.get("result"), b.get("result"), "summary.json's result depends on --threads");
    assert_eq!(a.get("result").unwrap().get("files_sha256"), b.get("result").unwrap().get("files_sha256"));
}

#[test]
fn emptydrops_rejects_what_it_does_not_do() {
    let input = fixtures().join("input");
    let out = tmp("refusals");
    for (args, why) in [
        (vec!["--test-ambient"], "an option of emptyDrops it does not take"),
        (vec!["--fdr", "0"], "an FDR cut of 0"),
        (vec!["--fdr", "1.5"], "an FDR cut above 1"),
    ] {
        let mut a = vec!["emptydrops", "--raw", input.to_str().unwrap(), "--out", out.to_str().unwrap()];
        a.extend(args.iter().copied());
        let o = scrust(&a);
        assert_eq!(o.status.code(), Some(2), "{why}: {}", String::from_utf8_lossy(&o.stderr));
    }
    emptydrops(&out, &[]);
    let o = scrust(&["emptydrops", "--raw", input.to_str().unwrap(), "--out", out.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2), "a previous run in --out: {}", String::from_utf8_lossy(&o.stderr));
}
