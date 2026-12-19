//! `scrust-soupx`'s clustering chain (docs/PLAN.md G3, G6; milestone M45) on tier T's committed fixtures, as
//! `cli.rs` uses them (the filtered matrix is its own `--raw`). The clustering is `scrust cluster`, run as a
//! separate program (licence route (a)); it is found next to `scrust-soupx`, where `cargo test --workspace` builds
//! it. Without it (`cargo test -p scrust-soupx` alone) these tests say so and stop.
//!
//! - **clustering on the fly:** without `--clusters`, `clusters/` holds `scrust cluster --counts <counts> --preset
//!   workflow --percent-mt --stats none`'s files, SoupX's files are those of the run given the base labels, and the
//!   labels are the base object's (`labels.tsv`);
//! - **`--cluster`:** `corrected_clusters/` holds `scrust cluster --counts <out>/corrected --preset workflow
//!   --percent-mt`'s files, with and without `--cluster-export`; the manifests check, the nested ones included;
//! - **refusals:** the chain's options without a use, `--cluster-export` without `--cluster`, a missing `--scrust`.
//!
//! The clustering goes through OpenBLAS, so the labels are compared with the base object's only under the
//! fixtures' kernel (Haswell); the routes' comparisons hold under any kernel. Tiers T and P in both profiles run
//! through validation/slurm/m45_cluster.sbatch.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fx() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/soupx/tenx_test")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("scrust_soupx_m45").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// `scrust`, built next to `scrust-soupx` by `cargo test --workspace`.
fn scrust() -> Option<PathBuf> {
    let p = Path::new(env!("CARGO_BIN_EXE_scrust-soupx")).parent()?.join("scrust");
    if p.is_file() {
        Some(p)
    } else {
        eprintln!("no {} (built by cargo test --workspace): the clustering tests stop here", p.display());
        None
    }
}

fn run(bin: &Path, dir: &Path, args: &[&str]) -> Output {
    Command::new(bin).current_dir(dir).args(args).output().unwrap()
}

fn ok(bin: &Path, dir: &Path, args: &[&str]) {
    let o = run(bin, dir, args);
    assert!(o.status.success(), "{} {args:?}: {}", bin.display(), String::from_utf8_lossy(&o.stderr));
}

fn soupx() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_scrust-soupx"))
}

/// Every file under `dir` but the `summary.json` files (timings, command lines), by relative path.
fn files(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut v = Vec::new();
    let mut todo = vec![dir.to_path_buf()];
    while let Some(d) = todo.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                todo.push(p);
            } else if p.file_name().unwrap() != "summary.json" {
                v.push((p.strip_prefix(dir).unwrap().display().to_string(), std::fs::read(&p).unwrap()));
            }
        }
    }
    v.sort();
    v
}

fn same_dirs(a: &Path, b: &Path) {
    let (fa, fb) = (files(a), files(b));
    assert!(!fa.is_empty(), "{}: no files", a.display());
    let names = |f: &[(String, Vec<u8>)]| f.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>();
    assert_eq!(names(&fa), names(&fb), "{} and {}: different files", a.display(), b.display());
    for ((n, x), (_, y)) in fa.iter().zip(&fb) {
        assert!(x == y, "{n} differs between {} and {}", a.display(), b.display());
    }
}

/// Whether OpenBLAS's kernel is the fixtures' (Haswell), from `scrust fingerprint`.
fn fixture_kernel(scrust: &Path) -> bool {
    let o = Command::new(scrust).arg("fingerprint").output().unwrap();
    let t = String::from_utf8_lossy(&o.stdout);
    let core = t.split("\"openblas_corename\"").nth(1).and_then(|r| r.split('"').nth(1)).unwrap_or("").to_string();
    if core != "Haswell" {
        eprintln!("OpenBLAS's kernel is '{core}', not the fixtures' (Haswell): the labels are not compared with the base object's");
    }
    core == "Haswell"
}

const SOUPX_FILES: [&str; 11] = [
    "soup_profile.tsv",
    "markers.tsv",
    "estimates.tsv",
    "posterior.tsv",
    "metadata.tsv",
    "corrected/matrix.mtx.gz",
    "corrected/barcodes.tsv.gz",
    "corrected/features.tsv.gz",
    "corrected_unrounded/matrix.mtx.gz",
    "corrected_unrounded/barcodes.tsv.gz",
    "corrected_unrounded/features.tsv.gz",
];

#[test]
fn clustering_on_the_fly_and_cluster_are_scrust_clusters() {
    let Some(scrust) = scrust() else { return };
    let d = tmp("routes");
    let (c, l) = (fx().join("filtered"), fx().join("labels.tsv"));
    let (c, l) = (c.to_str().unwrap(), l.to_str().unwrap());
    // the routes, each in a working directory of its own with the same relative paths (the export's matrices
    // name their input in their header)
    let at = |r: &str| {
        let p = d.join(r);
        std::fs::create_dir_all(&p).unwrap();
        p
    };
    ok(&soupx(), &at("fly"), &["--counts", c, "--raw", c, "--out", "run", "--cluster", "--threads", "2"]);
    ok(&soupx(), &at("fly_export"), &["--counts", c, "--raw", c, "--out", "run", "--cluster", "--cluster-export", "--threads", "2"]);
    for r in ["two", "two_export"] {
        ok(&soupx(), &at(r), &["--counts", c, "--raw", c, "--clusters", l, "--out", "run", "--threads", "2"]);
    }
    ok(&scrust, &at("two_fly"), &["cluster", "--counts", c, "--preset", "workflow", "--percent-mt", "--stats", "none", "--out", "run/clusters", "--threads", "2"]);
    ok(&scrust, &d.join("two"), &["cluster", "--counts", "run/corrected", "--preset", "workflow", "--percent-mt", "--out", "run/corrected_clusters", "--threads", "2"]);
    ok(&scrust, &d.join("two_export"), &["cluster", "--counts", "run/corrected", "--preset", "workflow", "--percent-mt", "--export", "--out", "run/corrected_clusters", "--threads", "2"]);
    // SoupX's files do not depend on where the labels came from
    for f in SOUPX_FILES {
        for r in ["fly", "fly_export"] {
            assert!(std::fs::read(d.join(r).join("run").join(f)).unwrap() == std::fs::read(d.join("two/run").join(f)).unwrap(), "{r}/{f} differs from the given labels' run");
        }
    }
    same_dirs(&d.join("fly/run/clusters"), &d.join("two_fly/run/clusters"));
    same_dirs(&d.join("fly/run/corrected_clusters"), &d.join("two/run/corrected_clusters"));
    same_dirs(&d.join("fly_export/run/corrected_clusters"), &d.join("two_export/run/corrected_clusters"));
    // the manifests, the nested ones included
    for r in ["fly", "fly_export"] {
        ok(&scrust, &d.join(r), &["validate", "manifest", "--dir", "run"]);
    }
    ok(&scrust, &d.join("two"), &["validate", "manifest", "--dir", "run/corrected_clusters"]);
    let summary = std::fs::read_to_string(d.join("fly/run/summary.json")).unwrap();
    assert!(summary.contains("\"clustered on the fly (clusters/)\""), "the summary names the clusters' source");
    assert!(summary.contains("\"corrected_clusters/summary.json\""), "the manifest lists the nested output");
    // the labels are the base object's
    if fixture_kernel(&scrust) {
        let body = |p: &Path| std::fs::read_to_string(p).unwrap().lines().skip(1).map(str::to_string).collect::<Vec<_>>();
        assert_eq!(body(&d.join("fly/run/clusters/seurat_clusters.tsv")), body(&fx().join("labels.tsv")), "clustering on the fly gives the base labels");
    }
}

#[test]
fn cluster_refusals() {
    let Some(_) = scrust() else { return };
    let d = tmp("refusals");
    let (c, l) = (fx().join("filtered"), fx().join("labels.tsv"));
    let (c, l) = (c.to_str().unwrap(), l.to_str().unwrap());
    let refused = |args: &[&str], says: &str| {
        let o = run(&soupx(), &d, args);
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success() && e.contains(says), "{args:?}: {e}");
    };
    refused(&["--counts", c, "--raw", c, "--clusters", l, "--out", "a", "--cluster-preset", "workflow"], "--cluster-preset: for clustering on the fly");
    refused(&["--counts", c, "--raw", c, "--clusters", l, "--out", "b", "--scrust", "x"], "--scrust: for clustering on the fly");
    refused(&["--counts", c, "--raw", c, "--out", "c", "--cluster-export"], "--cluster-export goes with --cluster");
    refused(&["--counts", c, "--raw", c, "--out", "d", "--scrust", "/nonexistent/scrust"], "no such program");
}
