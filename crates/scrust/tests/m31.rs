//! `scrust emptydrops --cluster` and `scrust cluster --log-norm-counts` (docs/PLAN.md E3, E6; milestone M31) on
//! the committed tier-T fixtures (`tests/fixtures/emptydrops/test/input`), so on every machine and in CI:
//!
//! - **in memory:** the called cells clustered in process give the two-command route's files (`scrust
//!   emptydrops`, then `scrust cluster --counts <out>/cells --preset workflow --percent-mt [--log-norm-counts
//!   --metadata <out>/cells_metadata.tsv --export]`), byte for byte apart from the timings and the command line
//!   in `summary.json`, with and without the export; emptyDrops' own files are those of a run without
//!   `--cluster`;
//! - **the export's own parts** (option A): `rna_logcounts.mtx.gz` with its role and scale, marked NOT raw
//!   counts, and `sizeFactor`, `nCount_originalexp`, `nFeature_originalexp`, `Sample` and `Barcode` in
//!   `metadata.tsv`; the manifests check;
//! - **refusals:** the options that go with `--cluster` or `--cluster-export`, and `--log-norm-counts` off the
//!   counts.
//!
//! The values against R's runs and the saved objects (both profiles, tier P) run through
//! validation/slurm/m31_cluster.sbatch; the loaders' tests (validation/slurm/m14_tests.sbatch) check the
//! logcounts and size factors against scuttle's own.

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

fn input() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/emptydrops/test/input").display().to_string()
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m31").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Every file under `dir`, by relative path.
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

/// The members of `summary.json` that record how a run went, not what it computed.
const VOLATILE: [&str; 17] = [
    "start_time", "elapsed_s", "phases", "peak_rss_kib", "printed_elapsed", "sctransform_s", "pca_s", "neighbors_s", "cluster_s", "silhouette_s", "purity_s", "network_s", "resolutions_s",
    "optimizer_s", "groupsingletons_s", "export_counts_copy_s", "manifest_s",
];

/// `j` without the volatile members, and without `files.provenance.command_line`.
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
    Json::parse(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The same files under `a` and `b`, byte for byte, but the `summary.json` files, which must
/// agree as JSON once the timings and the command line are set aside (or are left out, by
/// `skip_summary`). `skip_a`: paths (or directories, ending in `/`) on `a`'s side only, left out.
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

#[test]
fn cluster_in_process_is_the_two_command_route() {
    let input = input();
    for export in [false, true] {
        let d = tmp(if export { "export" } else { "plain" });
        let (one, two) = (d.join("in_process"), d.join("two_commands"));
        std::fs::create_dir_all(&one).unwrap();
        std::fs::create_dir_all(&two).unwrap();
        let mut a = vec!["emptydrops", "--raw", &input, "--out", "run", "--threads", "2", "--cluster"];
        if export {
            a.extend(["--cluster-export", "--sample", "test"]);
        }
        ok(&one, &a);
        ok(&two, &["emptydrops", "--raw", &input, "--out", "run", "--threads", "2"]);
        let mut b = vec!["cluster", "--counts", "run/cells", "--preset", "workflow", "--percent-mt"];
        if export {
            std::fs::copy(one.join("run/cells_metadata.tsv"), two.join("run/cells_metadata.tsv")).unwrap();
            b.extend(["--log-norm-counts", "--metadata", "run/cells_metadata.tsv", "--export"]);
        }
        b.extend(["--out", "run/cells_clusters", "--threads", "2"]);
        ok(&two, &b);
        assert_same_tree(&one.join("run/cells_clusters"), &two.join("run/cells_clusters"), &[], &[]);
        assert_same_tree(&one.join("run"), &two.join("run"), &[], &["summary.json"]);
        let s = read_json(&one.join("run/cells_clusters/summary.json"));
        let p = s.get("files").and_then(|f| f.get("provenance")).unwrap();
        let want = format!("scrust cluster --counts run/cells --preset workflow --percent-mt{}", if export { " --log-norm-counts --export" } else { "" });
        assert_eq!(p.get("command").and_then(|v| v.as_str()), Some(want.as_str()));
        let v = scrust_in(&one, &["validate", "manifest", "--dir", "run"]);
        assert!(v.status.success(), "{}", String::from_utf8_lossy(&v.stderr));
        // the parent's result: a plain run's, with where the clustering is
        let top = read_json(&one.join("run/summary.json"));
        let r = top.get("result").and_then(|r| r.get("cluster")).expect("result.cluster");
        assert_eq!(r.get("dir").and_then(|v| v.as_str()), Some("cells_clusters"));
        let without = |j: &Json| -> Json {
            let Some(Json::Object(m)) = j.get("result") else { panic!("no result") };
            Json::Object(m.iter().filter(|(k, _)| k != "cluster").cloned().collect())
        };
        assert_eq!(without(&top), without(&read_json(&two.join("run/summary.json"))), "the result beyond result.cluster");
        let m = scio::manifest::Manifest::read(&one.join("run")).unwrap();
        assert_eq!(m.entry("cells_clusters/summary.json").map(|e| e.role.as_str()), Some(scio::manifest::NESTED_OUTPUT));
        // percent.mt as the workflow's object holds it, and option A's parts with the export
        let meta = std::fs::read_to_string(one.join("run/cells_clusters/metadata.tsv")).unwrap();
        let header: Vec<&str> = meta.lines().next().unwrap().split('\t').collect();
        assert_eq!(&header[..4], ["barcode", "nCount_RNA", "nFeature_RNA", "percent.mt"]);
        let extra = ["sizeFactor", "nCount_originalexp", "nFeature_originalexp", "Sample", "Barcode"];
        if export {
            assert_eq!(&header[header.len() - 5..], extra);
            let c = scio::manifest::Manifest::read(&one.join("run/cells_clusters")).unwrap();
            let e = c.entry("rna_logcounts.mtx.gz").expect("rna_logcounts.mtx.gz");
            assert_eq!((e.role.as_str(), e.scale.as_str()), ("rna_logcounts", "log_normalized_counts"));
            let text = String::from_utf8(scio::tenx::read_maybe_gz(&one.join("run/cells_clusters/rna_logcounts.mtx.gz")).unwrap()).unwrap();
            assert!(text.lines().take_while(|l| l.starts_with('%')).any(|l| l.contains("NOT raw counts")), "marked NOT raw counts");
            let cells = scio::tenx::read_barcodes(&one.join("run/cells")).unwrap();
            let rows: Vec<Vec<&str>> = meta.lines().skip(1).map(|l| l.split('\t').collect()).collect();
            let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
            assert!(rows.iter().zip(&cells).all(|(r, b)| r[col("Barcode")] == b && r[col("Sample")] == "test" && r[col("nCount_originalexp")] == r[col("nCount_RNA")]));
            // the size factors are centred to mean 1
            let sf: Vec<f64> = rows.iter().map(|r| r[col("sizeFactor")].parse().unwrap()).collect();
            assert!((sf.iter().sum::<f64>() / sf.len() as f64 - 1.0).abs() < 1e-12);
        } else {
            assert!(!extra.iter().any(|x| header.contains(x)), "option A's columns only with --cluster-export");
            assert!(!one.join("run/cells_clusters/rna_logcounts.mtx.gz").exists());
        }
    }
}

#[test]
fn cluster_options_go_with_cluster() {
    let input = input();
    let d = tmp("refusals");
    let refused = |extra: &[&str], needle: &str| {
        let mut a = vec!["emptydrops", "--raw", input.as_str(), "--out", "x"];
        a.extend_from_slice(extra);
        let o = scrust_in(&d, &a);
        assert!(!o.status.success(), "{extra:?} succeeded");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains(needle), "{extra:?}: {e}");
    };
    refused(&["--cluster-export"], "--cluster-export goes with --cluster");
    refused(&["--cluster-preset", "workflow"], "--cluster-preset goes with --cluster");
    refused(&["--sample", "s"], "--sample goes with --cluster");
    refused(&["--mt-genes", "m.txt"], "--mt-genes goes with --cluster");
    refused(&["--cluster", "--sample", "s"], "--sample goes with --cluster-export");
    refused(&["--cluster", "--cluster-export", "--cluster-metadata", "m.tsv"], "--cluster-metadata and --cluster-export");
    assert!(!d.join("x").exists(), "nothing written when refused");
    let o = scrust_in(&d, &["cluster", "--pca", "nowhere", "--log-norm-counts", "--out", "y"]);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--log-norm-counts needs --counts"));
}
