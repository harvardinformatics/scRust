//! `scrust-soupx` on tier T's committed fixtures (docs/PLAN.md G5, A3; milestone M44; in CI too):
//! - the command's files are the library route's ([`soupx::run::run`], then [`soupx::output::write`]) byte for
//!   byte (A3: the in-process route gives the file route's files), and do not depend on `--threads`;
//! - `scrust-soupx validate` finds a run identical to itself and its corrected counts different from the input;
//! - the refusals.
//! The raw matrix is not committed, so the soup comes from the filtered matrix itself given as `--raw` (its
//! cells with fewer than 100 counts): the runs against R's raw matrices are on the cluster (m44_tiers.sbatch).

use std::path::{Path, PathBuf};
use std::process::Command;

fn fx() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/soupx/tenx_test")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("scrust_soupx").join(name);
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn soupx(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_scrust-soupx")).args(args).output().unwrap()
}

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

fn run_cmd(out: &Path, threads: &str) {
    let f = fx();
    let (c, l) = (f.join("filtered"), f.join("labels.tsv"));
    let o = soupx(&["--counts", c.to_str().unwrap(), "--raw", c.to_str().unwrap(), "--clusters", l.to_str().unwrap(), "--out", out.to_str().unwrap(), "--threads", threads]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn command_is_the_library_route_and_independent_of_threads() {
    let (a, b, lib) = (tmp("t1"), tmp("t3"), tmp("lib"));
    run_cmd(&a, "1");
    run_cmd(&b, "3");
    let fa = files(&a);
    assert!(fa.len() >= 11, "{} files", fa.len());
    assert!(fa == files(&b), "the files depend on --threads");
    // the library route
    let counts = scio::counts::Counts::read(&fx().join("filtered")).unwrap();
    let soup = soupx::profile::SoupProfile::from_counts(&counts, (0.0, 100.0));
    let labels = scio::tenx::read_text(&fx().join("labels.tsv")).unwrap();
    let lab: std::collections::HashMap<&str, &str> = labels.lines().skip(1).map(|l| {
        let mut f = l.split('\t');
        (f.next().unwrap(), f.next().unwrap())
    }).collect();
    let clusters = counts.barcodes.iter().map(|b| lab[b.as_str()].to_string()).collect();
    let res = soupx::run::run(&counts, soup, clusters, &soupx::run::RunParams::workflow()).unwrap();
    std::fs::create_dir_all(&lib).unwrap();
    soupx::output::write(&res, &lib, &format!("scrust-soupx {}", env!("CARGO_PKG_VERSION")), 2).unwrap();
    assert!(fa == files(&lib), "the command's files are not the library route's");
    // summary.json and its manifest
    let s = std::fs::read_to_string(a.join("summary.json")).unwrap();
    assert!(s.contains("\"schema\": \"scrust-files\"") && s.contains("corrected_unrounded_features"), "summary.json's manifest");
    // validate: a run against itself, and its corrected counts against the input
    let o = soupx(&["validate", "--out", a.to_str().unwrap(), "--reference", b.to_str().unwrap()]);
    assert!(o.status.success(), "{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
    let o = soupx(&["validate", "--out", a.to_str().unwrap(), "--saved", fx().join("filtered").to_str().unwrap()]);
    assert!(!o.status.success(), "the corrected counts equal the input's");
}

#[test]
fn refusals() {
    let f = fx();
    let c = f.join("filtered");
    let l = f.join("labels.tsv");
    let out = tmp("refusals");
    let base = ["--counts", c.to_str().unwrap(), "--raw", c.to_str().unwrap(), "--clusters", l.to_str().unwrap(), "--out", out.to_str().unwrap()];
    for (extra, why) in [
        (vec!["--force-accept"], "goes with --rho"),
        (vec!["--rho", "0.1", "--prior-rho", "0.1"], "not with --rho"),
        (vec!["--adjust", "genes"], "clusters or cells"),
        (vec!["--bogus", "1"], "unknown option"),
        (vec!["--contamination-range", "0.1"], "two numbers"),
    ] {
        let mut a: Vec<&str> = base.to_vec();
        a.extend(extra.iter());
        let o = soupx(&a);
        assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains(why), "{extra:?}: {}", String::from_utf8_lossy(&o.stderr));
    }
    // a cell without a cluster
    let short = tmp("short_labels");
    std::fs::create_dir_all(&short).unwrap();
    let text = std::fs::read_to_string(&l).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    std::fs::write(short.join("labels.tsv"), lines[..lines.len() - 1].join("\n") + "\n").unwrap();
    let o = soupx(&["--counts", c.to_str().unwrap(), "--raw", c.to_str().unwrap(), "--clusters", short.join("labels.tsv").to_str().unwrap(), "--out", out.to_str().unwrap()]);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("have no cluster"), "{}", String::from_utf8_lossy(&o.stderr));
}
