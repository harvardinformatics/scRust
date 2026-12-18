//! `scrust decontx --own-clusters` (docs/PLAN.md F3, F5; milestone M38) on the committed tier-T fixtures
//! (`tests/fixtures/decontx/`): decontX's own clustering (its UMAP, then DBSCAN) and the decontamination on it
//! equal R's `decontX(z = NULL)` (`reference_own/`, the portable profile) file for file, under the fixtures'
//! kernel (Haswell: DBSCAN runs on the UMAP, whose PCA goes through OpenBLAS); labels with one cluster fall back
//! to it, as decontx.R does; where decontX reaches its kmeans fallback (one label at every eps), the command stops,
//! as R does. On tier P: validation/slurm/m38_tiers.sbatch.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures")
}

fn scrust(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).args(args).output().expect("failed to run the scrust binary")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m38").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.parent().unwrap()).unwrap();
    d
}

/// The run's counts, as m35.rs builds them.
fn counts(run: &str) -> PathBuf {
    if run == "tenx_test" {
        return fixtures().join("decontx/tenx_test/filtered");
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m38_inputs").join(run);
    if !dir.join("matrix.mtx.gz").exists() {
        let input = scio::Counts::read(&fixtures().join("emptydrops/test/input")).unwrap();
        let cells = scio::tenx::read_text(fixtures().join("emptydrops/test/reference/cells_fdr0.001.txt")).unwrap();
        let want: std::collections::HashSet<&str> = cells.lines().collect();
        let keep: Vec<bool> = input.barcodes.iter().map(|b| want.contains(b.as_str())).collect();
        // unique per thread: the tests of this file run in one process, and several build this input at once
        let tmp = dir.with_extension(format!("tmp{}-{:?}", std::process::id(), std::thread::current().id()).replace(['(', ')'], ""));
        input.keep_cells(&keep).write(&tmp, "scrust m38 test", 1).unwrap();
        if std::fs::rename(&tmp, &dir).is_err() {
            // another thread's copy is already in place (the rename is atomic: a directory is complete or absent)
            let _ = std::fs::remove_dir_all(&tmp);
        }
    }
    dir
}

fn args<'a>(c: &'a Path, r: &'a Path, out: &'a Path) -> Vec<&'a str> {
    vec!["decontx", "--counts", c.to_str().unwrap(), "--raw", r.to_str().unwrap(), "--out", out.to_str().unwrap()]
}

/// A labels file giving every cell the same label.
fn one_cluster(run: &str) -> PathBuf {
    let p = tmp(&format!("{run}_one_cluster.tsv"));
    let l = scio::tenx::read_text(fixtures().join(format!("decontx/{run}/labels.tsv"))).unwrap();
    std::fs::write(&p, l.lines().enumerate().map(|(i, x)| if i == 0 { format!("{x}\n") } else { format!("{}\t0\n", x.split('\t').next().unwrap()) }).collect::<String>()).unwrap();
    p
}

#[test]
fn own_clusters_are_r_on_tier_t() {
    let raw = fixtures().join("emptydrops/test/input");
    for r in ["tenx_test", "emptydrops_test"] {
        let reference = fixtures().join(format!("decontx/{r}/reference_own"));
        rcompat::blas::require_fixture_kernel(&reference, "scrust decontx --own-clusters against R's decontX(z = NULL)");
        let c = counts(r);
        let (own, own5, fallback) = (tmp(&format!("{r}_own")), tmp(&format!("{r}_own_t5")), tmp(&format!("{r}_fallback")));
        let mut a = args(&c, &raw, &own);
        a.extend(["--own-clusters", "--threads", "1"]);
        let o = scrust(&a);
        assert!(o.status.success(), "{r} --own-clusters: {}", String::from_utf8_lossy(&o.stderr));
        let mut a = args(&c, &raw, &own5);
        a.extend(["--own-clusters", "--threads", "5"]);
        assert!(scrust(&a).status.success(), "{r} --threads 5");
        let one = one_cluster(r);
        let mut a = args(&c, &raw, &fallback);
        a.extend(["--clusters", one.to_str().unwrap()]);
        let o = scrust(&a);
        assert!(o.status.success(), "{r} one cluster: {}", String::from_utf8_lossy(&o.stderr));
        assert!(String::from_utf8_lossy(&o.stderr).contains("decontX's own clustering instead"), "{r}: the fallback is not reported");
        // R's contamination.tsv has a sixth column, base_cluster (NA here): the first five are the command's
        let five = |p: &Path| scio::tenx::read_text(p).unwrap().lines().map(|l| l.split('\t').take(5).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
        assert!(five(&own.join("contamination.tsv")) == five(&reference.join("contamination.tsv")), "{r}: contamination.tsv differs from R's decontX(z = NULL)");
        // the tables' text (R's gzip headers differ from ours)
        let text = |p: &Path| scio::tenx::read_maybe_gz(p).unwrap();
        for f in ["contamination.tsv", "phi.tsv.gz", "eta.tsv.gz", "loglik.txt", "umap.tsv"] {
            let ours = text(&own.join(f));
            if f != "contamination.tsv" {
                assert!(ours == text(&reference.join(f)), "{r}: {f} differs from R's decontX(z = NULL)");
            }
            assert!(ours == text(&own5.join(f)), "{r}: {f} depends on --threads");
            assert!(ours == text(&fallback.join(f)), "{r}: {f}: the fallback differs from --own-clusters");
        }
        // the summary's facts R records, and the source
        let s = scio::Json::parse(&scio::tenx::read_text(own.join("summary.json")).unwrap()).unwrap();
        let res = s.get("result").unwrap();
        let rs = scio::Json::parse(&scio::tenx::read_text(reference.join("summary.json")).unwrap()).unwrap();
        let rres = rs.get("result").unwrap();
        for k in ["K", "z_given", "iteration"] {
            assert_eq!(res.get(k).map(|v| v.to_text(0)), rres.get(k).map(|v| v.to_text(0)), "{r}: {k}");
        }
        assert_eq!(res.get("decontxcounts").and_then(|v| v.get("x_sha256")).map(|v| v.to_text(0)), rres.get("decontxcounts").and_then(|v| v.get("x_sha256")).map(|v| v.to_text(0)), "{r}: decontXcounts");
        assert_eq!(res.get("inputs").and_then(|i| i.get("cluster_source")).and_then(|v| v.as_str()), Some("decontX's own (--own-clusters)"));
        let fs_ = scio::Json::parse(&scio::tenx::read_text(fallback.join("summary.json")).unwrap()).unwrap();
        assert_eq!(fs_.get("result").and_then(|r| r.get("inputs")).and_then(|i| i.get("cluster_source")).and_then(|v| v.as_str()), Some("decontX's own (fallback: --clusters gave one cluster)"));
        assert!(res.get("own_clusters").and_then(|o| o.get("dbscan")).is_some(), "{r}: the DBSCAN calls are not recorded");
        // the manifest lists umap.tsv; scrust validate decontx passes against R's run
        let m = scio::manifest::Manifest::read(&own).unwrap();
        assert_eq!(m.entry("umap.tsv").map(|e| e.role.as_str()), Some("decontx_umap"));
        let o = scrust(&["validate", "manifest", "--dir", own.to_str().unwrap()]);
        assert!(o.status.success(), "{r}: the manifest: {}", String::from_utf8_lossy(&o.stderr));
    }
}

#[test]
fn kmeans_fallback_stops_as_r_does() {
    let raw = fixtures().join("emptydrops/test/input");
    let reference = fixtures().join("decontx/tenx_test/reference_own");
    rcompat::blas::require_fixture_kernel(&reference, "scrust decontx --own-clusters --dbscan-eps 1e-6");
    let c = counts("tenx_test");
    let out = tmp("kmeans");
    let mut a = args(&c, &raw, &out);
    a.extend(["--own-clusters", "--dbscan-eps", "1e-6"]);
    let o = scrust(&a);
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("argument is not a matrix"), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(!out.join("summary.json").exists(), "wrote an output");
}

#[test]
fn own_clusters_refusals() {
    let raw = fixtures().join("emptydrops/test/input");
    let c = counts("tenx_test");
    let l = fixtures().join("decontx/tenx_test/labels.tsv");
    let out = tmp("refusals");
    for (extra, why) in [(vec!["--own-clusters", "--clusters", l.to_str().unwrap()], "two sources of clusters"), (vec!["--own-clusters", "--dbscan-eps", "-1"], "a negative eps")] {
        let mut a = args(&c, &raw, &out);
        a.extend(extra);
        let o = scrust(&a);
        assert_eq!(o.status.code(), Some(2), "{why}: {}", String::from_utf8_lossy(&o.stderr));
        assert!(!out.join("summary.json").exists(), "{why}: wrote an output");
    }
}
