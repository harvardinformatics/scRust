//! `scrust decontx`'s clustering chain (docs/PLAN.md F3, F6; milestone M36) on the committed tier-T fixtures
//! (`tests/fixtures/decontx/`, as `m35.rs` uses them):
//!
//! - **`--cluster` in memory:** the decontaminated cells clustered in process give the two-command route's files
//!   (`scrust decontx`, then `scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt
//!   [--export]`), byte for byte apart from the timings and the command line in `summary.json`, with and without
//!   the export; decontX's own files are those of a run without `--cluster`; the manifests check;
//! - **against the saved objects:** the clusters of `decontaminated_clusters/` are the saved decontX objects'
//!   (`tests/fixtures/doubletfinder/decontx_raw_*_test/input/seurat_clusters.tsv` and its levels);
//! - **clustering on the fly** (source (b)): without `--clusters`, `clusters/` holds the base objects' labels
//!   (`labels.tsv`, the labels the workflow hands decontX), and decontX's files are those of the run given them;
//! - **refusals:** the chain's options without a use.
//!
//! The clustering goes through OpenBLAS, so the checks against the saved objects and the base labels stop unless
//! the kernel is the fixtures' (Haswell); the routes' comparisons hold under any kernel. Tier P and both profiles
//! run through validation/slurm/m36_cluster.sbatch.

use scio::Json;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn scrust_in(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scrust")).current_dir(dir).args(args).output().expect("failed to run the scrust binary")
}

fn ok(dir: &Path, args: &[&str]) -> Output {
    let o = scrust_in(dir, args);
    assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
    o
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures")
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m36").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The run's counts directory, as m35.rs builds it.
fn counts(run: &str) -> String {
    if run == "tenx_test" {
        return fixtures().join("decontx/tenx_test/filtered").display().to_string();
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m36_inputs").join(run);
    if !dir.join("matrix.mtx.gz").exists() {
        let input = scio::Counts::read(&fixtures().join("emptydrops/test/input")).unwrap();
        let cells = scio::tenx::read_text(fixtures().join("emptydrops/test/reference/cells_fdr0.001.txt")).unwrap();
        let want: std::collections::HashSet<&str> = cells.lines().collect();
        let keep: Vec<bool> = input.barcodes.iter().map(|b| want.contains(b.as_str())).collect();
        // unique per thread: the tests of this file run in one process, and several build this input at once
        let tmp = dir.with_extension(format!("tmp{}-{:?}", std::process::id(), std::thread::current().id()).replace(['(', ')'], ""));
        input.keep_cells(&keep).write(&tmp, "scrust m36 test", 1).unwrap();
        if std::fs::rename(&tmp, &dir).is_err() {
            // another thread's copy is already in place (the rename is atomic: a directory is complete or absent)
            let _ = std::fs::remove_dir_all(&tmp);
        }
    }
    dir.display().to_string()
}

fn raw() -> String {
    fixtures().join("emptydrops/test/input").display().to_string()
}

fn labels(run: &str) -> String {
    fixtures().join(format!("decontx/{run}/labels.tsv")).display().to_string()
}

fn tree(dir: &Path) -> BTreeMap<String, PathBuf> {
    let mut out = BTreeMap::new();
    let mut todo = vec![dir.to_path_buf()];
    while let Some(d) = todo.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                todo.push(p);
            } else {
                out.insert(p.strip_prefix(dir).unwrap().display().to_string(), p);
            }
        }
    }
    out
}

const VOLATILE: [&str; 17] = [
    "start_time", "elapsed_s", "phases", "peak_rss_kib", "printed_elapsed", "sctransform_s", "pca_s", "neighbors_s", "cluster_s", "silhouette_s", "purity_s", "network_s", "resolutions_s",
    "optimizer_s", "groupsingletons_s", "export_counts_copy_s", "manifest_s",
];

fn settled(j: &Json, path: &str) -> Json {
    match j {
        Json::Object(m) => Json::Object(
            m.iter()
                .filter(|(k, _)| !VOLATILE.contains(&k.as_str()) && format!("{path}.{k}") != ".files.provenance.command_line")
                .map(|(k, v)| (k.clone(), settled(v, &format!("{path}.{k}"))))
                .collect(),
        ),
        Json::List(v) => Json::List(v.iter().map(|x| settled(x, path)).collect()),
        Json::Vector(v) => Json::Vector(v.iter().map(|x| settled(x, path)).collect()),
        other => other.clone(),
    }
}

fn read_json(p: &Path) -> Json {
    Json::parse(&scio::tenx::read_text(p).unwrap()).unwrap()
}

/// The same files under `a` and `b`, byte for byte, but `summary.json` files, compared as JSON without the
/// timings and the command line (or left out: `skip_summary`); `skip_a`: paths or directories (ending in `/`) on
/// `a`'s side only.
fn assert_same_tree(a: &Path, b: &Path, skip_a: &[&str], skip_summary: &[&str]) {
    let keep = |rel: &String| !skip_a.iter().any(|s| rel == s || (s.ends_with('/') && rel.starts_with(s)));
    let ta: BTreeMap<String, PathBuf> = tree(a).into_iter().filter(|(k, _)| keep(k)).collect();
    let tb = tree(b);
    assert_eq!(ta.keys().collect::<Vec<_>>(), tb.keys().collect::<Vec<_>>(), "{} and {} hold different files", a.display(), b.display());
    for (rel, pa) in &ta {
        let pb = &tb[rel];
        if rel.ends_with("summary.json") {
            if !skip_summary.contains(&rel.as_str()) {
                assert_eq!(settled(&read_json(pa), ""), settled(&read_json(pb), ""), "{rel} differs beyond the timings and the command line");
            }
        } else {
            assert!(std::fs::read(pa).unwrap() == std::fs::read(pb).unwrap(), "{rel} differs");
        }
    }
}

/// A labels table (header, then barcode and label) as barcode -> label, in order.
fn label_rows(path: &Path) -> Vec<(String, String)> {
    scio::tenx::read_text(path).unwrap().lines().skip(1).map(|l| {
        let mut f = l.split('\t');
        (f.next().unwrap().to_string(), f.next().unwrap().to_string())
    }).collect()
}

/// decontX's own files: the same under `a` and `b`.
const DECONTX_FILES: [&str; 10] = [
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

fn same_decontx_files(a: &Path, b: &Path) {
    for f in DECONTX_FILES {
        assert!(std::fs::read(a.join(f)).unwrap() == std::fs::read(b.join(f)).unwrap(), "{f} differs between {} and {}", a.display(), b.display());
    }
}

#[test]
fn cluster_in_process_is_the_two_command_route() {
    let run = "tenx_test";
    let (c, l, r) = (counts(run), labels(run), raw());
    for export in [false, true] {
        let d = tmp(if export { "export" } else { "plain" });
        let (one, two) = (d.join("in_process"), d.join("two_commands"));
        std::fs::create_dir_all(&one).unwrap();
        std::fs::create_dir_all(&two).unwrap();
        let given = ["decontx", "--counts", c.as_str(), "--clusters", l.as_str(), "--raw", r.as_str(), "--out", "run", "--threads", "2"];
        let mut a = given.to_vec();
        a.push("--cluster");
        if export {
            a.push("--cluster-export");
        }
        ok(&one, &a);
        ok(&two, &given);
        let mut b = vec!["cluster", "--counts", "run/decontaminated", "--preset", "workflow", "--percent-mt"];
        if export {
            b.push("--export");
        }
        b.extend(["--out", "run/decontaminated_clusters", "--threads", "2"]);
        ok(&two, &b);
        assert_same_tree(&one.join("run/decontaminated_clusters"), &two.join("run/decontaminated_clusters"), &[], &[]);
        assert_same_tree(&one.join("run"), &two.join("run"), &[], &["summary.json"]);
        let s = read_json(&one.join("run/decontaminated_clusters/summary.json"));
        let p = s.get("files").and_then(|f| f.get("provenance")).unwrap();
        let want = format!("scrust cluster --counts run/decontaminated --preset workflow --percent-mt{}", if export { " --export" } else { "" });
        assert_eq!(p.get("command").and_then(|v| v.as_str()), Some(want.as_str()));
        let v = scrust_in(&one, &["validate", "manifest", "--dir", "run"]);
        assert!(v.status.success(), "{}", String::from_utf8_lossy(&v.stderr));
        // the parent's result: a plain run's, with where the clustering is
        let top = read_json(&one.join("run/summary.json"));
        let rc = top.get("result").and_then(|r| r.get("cluster")).expect("result.cluster");
        assert_eq!(rc.get("dir").and_then(|v| v.as_str()), Some("decontaminated_clusters"));
        let without = |j: &Json| -> Json {
            let Some(Json::Object(m)) = j.get("result") else { panic!("no result") };
            Json::Object(m.iter().filter(|(k, _)| k != "cluster").cloned().collect())
        };
        assert_eq!(without(&top), without(&read_json(&two.join("run/summary.json"))), "the result beyond result.cluster");
        let m = scio::manifest::Manifest::read(&one.join("run")).unwrap();
        assert_eq!(m.entry("decontaminated_clusters/summary.json").map(|e| e.role.as_str()), Some(scio::manifest::NESTED_OUTPUT));
        let meta = scio::tenx::read_text(one.join("run/decontaminated_clusters/metadata.tsv")).unwrap();
        let header: Vec<&str> = meta.lines().next().unwrap().split('\t').collect();
        assert_eq!(&header[..4], ["barcode", "nCount_RNA", "nFeature_RNA", "percent.mt"]);
    }
}

#[test]
fn cluster_is_the_saved_objects() {
    for run in ["tenx_test", "emptydrops_test"] {
        let reference = fixtures().join(format!("decontx/{run}/reference"));
        rcompat::blas::require_fixture_kernel(&reference, "scrust decontx --cluster against the saved object");
        let d = tmp(&format!("saved_{run}"));
        let (c, l, r) = (counts(run), labels(run), raw());
        ok(&d, &["decontx", "--counts", &c, "--clusters", &l, "--raw", &r, "--out", "run", "--cluster", "--threads", "3"]);
        let saved = fixtures().join(format!("doubletfinder/decontx_raw_{run}/input"));
        let ours = d.join("run/decontaminated_clusters");
        assert_eq!(label_rows(&ours.join("seurat_clusters.tsv")), label_rows(&saved.join("seurat_clusters.tsv")), "{run}: the clusters are not the saved object's");
        assert_eq!(scio::tenx::read_text(ours.join("seurat_clusters_levels.txt")).unwrap(), scio::tenx::read_text(saved.join("seurat_clusters_levels.txt")).unwrap(), "{run}: the levels");
    }
}

#[test]
fn clustering_on_the_fly_gives_the_base_labels() {
    for run in ["tenx_test", "emptydrops_test"] {
        let reference = fixtures().join(format!("decontx/{run}/reference"));
        rcompat::blas::require_fixture_kernel(&reference, "scrust decontx's clustering on the fly against the base object");
        let d = tmp(&format!("on_the_fly_{run}"));
        let (c, l, r) = (counts(run), labels(run), raw());
        ok(&d, &["decontx", "--counts", &c, "--raw", &r, "--out", "fly", "--threads", "3"]);
        ok(&d, &["decontx", "--counts", &c, "--clusters", &l, "--raw", &r, "--out", "given", "--threads", "3"]);
        assert_eq!(label_rows(&d.join("fly/clusters/seurat_clusters.tsv")), label_rows(Path::new(&l)), "{run}: the labels on the fly are not the base object's");
        same_decontx_files(&d.join("fly"), &d.join("given"));
        let top = read_json(&d.join("fly/summary.json"));
        let inputs = top.get("result").and_then(|r| r.get("inputs")).unwrap();
        assert_eq!(inputs.get("cluster_source").and_then(|v| v.as_str()), Some("clustered on the fly (clusters/)"));
        let p = read_json(&d.join("fly/clusters/summary.json"));
        let cmd = p.get("files").and_then(|f| f.get("provenance")).and_then(|p| p.get("command")).and_then(|v| v.as_str()).unwrap().to_string();
        assert!(cmd.starts_with(&format!("scrust cluster --counts {c} --preset workflow --percent-mt")), "{cmd}");
        let v = scrust_in(&d, &["validate", "manifest", "--dir", "fly"]);
        assert!(v.status.success(), "{}", String::from_utf8_lossy(&v.stderr));
    }
}

#[test]
fn chain_options_need_a_use() {
    let run = "tenx_test";
    let (c, l, r) = (counts(run), labels(run), raw());
    let d = tmp("refusals");
    let refused = |extra: &[&str], needle: &str| {
        let mut a = vec!["decontx", "--counts", c.as_str(), "--clusters", l.as_str(), "--raw", r.as_str(), "--out", "x"];
        a.extend_from_slice(extra);
        let o = scrust_in(&d, &a);
        assert!(!o.status.success(), "{extra:?} succeeded");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains(needle), "{extra:?}: {e}");
    };
    refused(&["--cluster-export"], "--cluster-export goes with --cluster");
    refused(&["--cluster-preset", "workflow"], "--cluster-preset: for clustering on the fly");
    refused(&["--mt-genes", "m.txt"], "--mt-genes: for clustering on the fly");
    assert!(!d.join("x").exists(), "nothing written when refused");
}
