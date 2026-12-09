//! `scrust scdblfinder` (docs/PLAN.md D3, D5; milestone M23) on the committed tier-T fixtures, so on
//! every machine and in CI:
//!
//! - **against R:** from the five test objects' RNA counts (`tests/fixtures/doubletfinder/<object>/input`),
//!   the command must give R's direct runs of the fixed workflow's call (the portable profile,
//!   `tests/fixtures/scdblfinder/<object>/reference/`) byte for byte: `cells.tsv`, `table.tsv`,
//!   `selected_features.tsv`, `messages.tsv`, and in `summary.json` the threshold and the digest of the
//!   final `.Random.seed`; and the test references the workflow saved (`saved/`): the doublets, the
//!   singlets in order, and `singlets/` as the input's counts restricted to them. The PCA's products
//!   are OpenBLAS calls, so these tests stop unless the kernel in use is the fixtures' (Haswell);
//! - **in memory:** the library entry point's result, written, gives the command's files byte for
//!   byte (both routes; any kernel, since both sides run under it);
//! - **threads:** the files do not depend on `--threads`;
//! - **the manifest** describes the output.
//!
//! The data-dependent checks (both profiles, the SCT route against R, tier P) run through
//! validation/slurm/m23_tiers.sbatch.

use scdblfinder::run::{run, NoObserver, Params, Route};
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const TIER_T: [&str; 5] = ["soupx_tenx_test", "soupx_emptydrops_test", "decontx_raw_tenx_test", "decontx_raw_emptydrops_test", "cellbender_fromraw_test"];
const FILES: [&str; 7] = ["cells.tsv", "table.tsv", "selected_features.tsv", "messages.tsv", "singlets/matrix.mtx.gz", "singlets/barcodes.tsv.gz", "singlets/features.tsv.gz"];

fn scrust(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).args(args).output().expect("failed to run the scrust binary")
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m23").join(name);
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn scdblfinder(input: &Path, out: &Path, extra: &[&str]) {
    let mut a = vec!["scdblfinder", "--counts", input.to_str().unwrap(), "--out", out.to_str().unwrap()];
    a.extend_from_slice(extra);
    let o = scrust(&a);
    assert!(o.status.success(), "scrust scdblfinder {}: {}", input.display(), String::from_utf8_lossy(&o.stderr));
}

fn summary_line(path: &Path, key: &str) -> Option<String> {
    let s = std::fs::read_to_string(path).unwrap();
    s.lines().find(|l| l.trim_start().starts_with(&format!("\"{key}\""))).map(|l| l.trim().trim_end_matches(',').split_once(':').unwrap().1.trim().to_string())
}

#[test]
fn scdblfinder_reproduces_r_on_tier_t() {
    for obj in TIER_T {
        let reference = fixtures().join("scdblfinder").join(obj).join("reference");
        rcompat::blas::require_fixture_kernel(&reference, "scrust scdblfinder against R's direct run");
        let input = fixtures().join("doubletfinder").join(obj).join("input");
        let out = tmp(obj);
        scdblfinder(&input, &out, &["--threads", "2"]);
        for f in ["cells.tsv", "selected_features.tsv", "messages.tsv"] {
            assert!(std::fs::read(reference.join(f)).unwrap() == std::fs::read(out.join(f)).unwrap(), "{obj}: {f} differs from R's");
        }
        let table = scio::tenx::read_maybe_gz(&reference.join("table.tsv.gz")).unwrap();
        assert!(table == std::fs::read(out.join("table.tsv")).unwrap(), "{obj}: table.tsv differs from R's");
        let (rs, cs) = (reference.join("summary.json"), out.join("summary.json"));
        assert_eq!(summary_line(&cs, "threshold"), summary_line(&rs, "threshold"), "{obj}: threshold");
        assert_eq!(summary_line(&cs, "rng_end_sha256"), summary_line(&rs, "rng_end_workflow_sha256"), "{obj}: the final .Random.seed");
        // the saved test reference: the doublets, the singlets in order, their counts
        let saved = fixtures().join("scdblfinder").join(obj).join("saved");
        let cells = scio::Table::read(&out.join("cells.tsv")).unwrap();
        let called: Vec<&str> = cells.rows.iter().filter(|r| r[1] == "doublet").map(|r| r[0].as_str()).collect();
        let doublets = std::fs::read_to_string(saved.join("doublets.txt")).unwrap();
        let mut want: Vec<&str> = doublets.lines().filter(|l| !l.is_empty()).collect();
        let mut got = called.clone();
        want.sort_unstable();
        got.sort_unstable();
        assert_eq!(got, want, "{obj}: the doublet set");
        let kept = scio::Table::read(&saved.join("cells.tsv")).unwrap();
        let kept: Vec<String> = kept.rows.iter().map(|r| r[0].clone()).collect();
        let counts = scio::Counts::read(&input).unwrap();
        let keep: Vec<bool> = counts.barcodes.iter().map(|b| !called.contains(&b.as_str())).collect();
        let want = counts.keep_cells(&keep);
        assert_eq!(want.barcodes, kept, "{obj}: the singlets, in order");
        let s = scio::Counts::read(&out.join("singlets")).unwrap();
        assert_eq!(s, want, "{obj}: singlets/ is not the input's counts of the singlets, as stored");
        eprintln!("ok {obj}: {} doublets, as R and the saved test reference", called.len());
    }
}

/// The library's result, written, against the command's files; and the files at another
/// `--threads`. Any kernel: every side runs under this process's.
#[test]
fn scdblfinder_in_memory_and_threads() {
    let obj = "cellbender_fromraw_test";
    let input = fixtures().join("doubletfinder").join(obj).join("input");
    for (route, name, extra) in [(Route::Rna, "rna", vec![]), (Route::Sct(cluster::ChainParams::workflow().sct), "sct", vec!["--input-assay", "sct"])] {
        let cmd = tmp(&format!("{obj}_{name}_cmd"));
        let mut a = extra.clone();
        a.extend(["--threads", "3"]);
        scdblfinder(&input, &cmd, &a);
        // in memory: the counts read, the library called, its result written by the library's writers
        let mem = tmp(&format!("{obj}_{name}_mem"));
        std::fs::create_dir_all(&mem).unwrap();
        let counts = scio::Counts::read(&input).unwrap();
        let c = run(Cow::Owned(counts), &Params::scdblfinder(1), &route, 1, &mut NoObserver).unwrap();
        scdblfinder::output::write_tables(&c, &mem).unwrap();
        c.singlets.write(&mem.join("singlets"), &format!("scrust {} scdblfinder", env!("CARGO_PKG_VERSION")), 1).unwrap();
        for f in FILES {
            assert!(std::fs::read(cmd.join(f)).unwrap() == std::fs::read(mem.join(f)).unwrap(), "{name}: {f}: the library's result written differs from the command's");
        }
        // the command at one thread
        let one = tmp(&format!("{obj}_{name}_t1"));
        let mut a = extra.clone();
        a.extend(["--threads", "1"]);
        scdblfinder(&input, &one, &a);
        for f in FILES {
            assert!(std::fs::read(cmd.join(f)).unwrap() == std::fs::read(one.join(f)).unwrap(), "{name}: {f} depends on --threads");
        }
        // the manifest
        let v = scrust(&["validate", "manifest", "--dir", cmd.to_str().unwrap()]);
        assert!(v.status.success(), "{name}: {}", String::from_utf8_lossy(&v.stderr));
        let m = scio::manifest::Manifest::read(&cmd).unwrap();
        assert!(m.check(&cmd, true).unwrap().is_empty());
        assert_eq!(m.command, "scdblfinder");
        for (path, role) in [("cells.tsv", "doublet_calls"), ("table.tsv", "doublet_table"), ("singlets/matrix.mtx.gz", "raw_counts"), ("singlets/barcodes.tsv.gz", "raw_counts_cells")] {
            assert_eq!(m.entry(path).map(|e| e.role.as_str()), Some(role), "{name}: {path}");
        }
    }
}

#[test]
fn scdblfinder_rejects_what_it_does_not_do() {
    let input = fixtures().join("doubletfinder/soupx_tenx_test/input");
    let out = tmp("rejects");
    for (args, msg) in [
        (vec!["--recluster-export"], "--recluster-export goes with --recluster"),
        (vec!["--input-assay", "integrated"], "--input-assay"),
        (vec!["--sct-params", "x.toml"], "--sct-params goes with"),
        (vec!["--xgb-threads", "0"], "--xgb-threads"),
    ] {
        let mut a = vec!["scdblfinder", "--counts", input.to_str().unwrap(), "--out", out.to_str().unwrap()];
        a.extend(args.iter());
        let o = scrust(&a);
        assert!(!o.status.success(), "{args:?} should fail");
        assert!(String::from_utf8_lossy(&o.stderr).contains(msg), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
    }
}
