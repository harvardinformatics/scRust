//! `scrust decontx --umap` (docs/PLAN.md F3, F5; milestone M37) on the committed tier-T fixtures
//! (`tests/fixtures/decontx/`): decontX's UMAP equals R's (`reference/umap.tsv`, the portable profile) line for
//! line, under the fixtures' kernel (Haswell; the PCA goes through OpenBLAS); decontX's other files are those of
//! a run without `--umap`; `--threads` changes nothing; the manifest lists `umap.tsv`; `scrust validate decontx`
//! compares it. Stage by stage and on tier P: crates/decontx/tests/umap_stages.rs and
//! validation/slurm/m37_tiers.sbatch.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures")
}

fn scrust(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).args(args).output().expect("failed to run the scrust binary")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m37").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.parent().unwrap()).unwrap();
    d
}

/// The run's counts, as m35.rs builds them.
fn counts(run: &str) -> PathBuf {
    if run == "tenx_test" {
        return fixtures().join("decontx/tenx_test/filtered");
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m37_inputs").join(run);
    if !dir.join("matrix.mtx.gz").exists() {
        let input = scio::Counts::read(&fixtures().join("emptydrops/test/input")).unwrap();
        let cells = std::fs::read_to_string(fixtures().join("emptydrops/test/reference/cells_fdr0.001.txt")).unwrap();
        let want: std::collections::HashSet<&str> = cells.lines().collect();
        let keep: Vec<bool> = input.barcodes.iter().map(|b| want.contains(b.as_str())).collect();
        let tmp = dir.with_extension(format!("tmp{}", std::process::id()));
        input.keep_cells(&keep).write(&tmp, "scrust m37 test", 1).unwrap();
        let _ = std::fs::rename(&tmp, &dir);
    }
    dir
}

fn run(run: &str, out: &Path, extra: &[&str]) {
    let (c, l, r) = (counts(run), fixtures().join(format!("decontx/{run}/labels.tsv")), fixtures().join("emptydrops/test/input"));
    let mut a = vec!["decontx", "--counts", c.to_str().unwrap(), "--clusters", l.to_str().unwrap(), "--raw", r.to_str().unwrap(), "--out", out.to_str().unwrap()];
    a.extend_from_slice(extra);
    let o = scrust(&a);
    assert!(o.status.success(), "scrust decontx {run} {extra:?}: {}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn umap_is_r_on_tier_t() {
    for r in ["tenx_test", "emptydrops_test"] {
        let reference = fixtures().join(format!("decontx/{r}/reference"));
        rcompat::blas::require_fixture_kernel(&reference, "scrust decontx --umap against R's direct run");
        let (with, with5, without) = (tmp(&format!("{r}_umap")), tmp(&format!("{r}_umap_t5")), tmp(&format!("{r}_plain")));
        run(r, &with, &["--umap", "--threads", "1"]);
        run(r, &with5, &["--umap", "--threads", "5"]);
        run(r, &without, &[]);
        let ours = std::fs::read_to_string(with.join("umap.tsv")).unwrap();
        assert!(ours == std::fs::read_to_string(reference.join("umap.tsv")).unwrap(), "{r}: umap.tsv differs from R's");
        assert!(ours == std::fs::read_to_string(with5.join("umap.tsv")).unwrap(), "{r}: umap.tsv depends on --threads");
        for f in ["contamination.tsv", "phi.tsv.gz", "eta.tsv.gz", "loglik.txt", "decontaminated/matrix.mtx.gz", "decontaminated_unrounded/matrix.mtx.gz"] {
            assert!(std::fs::read(with.join(f)).unwrap() == std::fs::read(without.join(f)).unwrap(), "{r}: {f} depends on --umap");
        }
        let m = scio::manifest::Manifest::read(&with).unwrap();
        assert_eq!(m.entry("umap.tsv").map(|e| e.role.as_str()), Some("decontx_umap"));
        let o = scrust(&["validate", "manifest", "--dir", with.to_str().unwrap()]);
        assert!(o.status.success(), "{r}: the manifest: {}", String::from_utf8_lossy(&o.stderr));
        assert!(!without.join("umap.tsv").exists(), "{r}: umap.tsv without --umap");
    }
}
