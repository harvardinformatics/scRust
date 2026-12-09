//! `scrust scdblfinder --recluster` (docs/PLAN.md D3, D5; milestone M24) on the committed tier-T
//! fixtures, so on every machine and in CI:
//!
//! - **in memory:** the singlets re-clustered in process give the two-command route's files
//!   (`scrust scdblfinder`, then `scrust cluster --counts <out>/singlets --preset workflow`), byte for
//!   byte apart from the timings and the command line in `summary.json`, with and without the
//!   export, on both routes; scDblFinder's own files are those of a run without `--recluster`;
//! - **the manifest** lists `singlets_clusters/` as a nested output, and the parent's result says
//!   where it is;
//! - **the PCA guard** names scdblfinder.R's context, as R's message does;
//! - **refusals:** the options that go with `--recluster` are refused without it.
//!
//! The checks against the saved objects (both profiles, tier P) run through
//! validation/slurm/m24_recluster.sbatch.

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

fn input(object: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/doubletfinder").join(object).join("input").display().to_string()
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m24").join(name);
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

/// The singlets re-clustered in process are the two-command route's files, with and without the
/// export, on both routes; scDblFinder's own files are a plain run's.
#[test]
fn recluster_in_process_is_the_two_command_route() {
    let input = input("soupx_tenx_test");
    for (route, export) in [("rna", false), ("rna", true), ("sct", false)] {
        let d = tmp(&format!("{route}{}", if export { "_export" } else { "" }));
        let (one, two) = (d.join("in_process"), d.join("two_commands"));
        std::fs::create_dir_all(&one).unwrap();
        std::fs::create_dir_all(&two).unwrap();
        let mut a = vec!["scdblfinder", "--counts", &input, "--input-assay", route, "--out", "run", "--threads", "2", "--recluster"];
        if export {
            a.push("--recluster-export");
        }
        ok(&one, &a);
        ok(&two, &["scdblfinder", "--counts", &input, "--input-assay", route, "--out", "run", "--threads", "2"]);
        let mut b = vec!["cluster", "--counts", "run/singlets", "--preset", "workflow", "--out", "run/singlets_clusters", "--threads", "2"];
        if export {
            b.push("--export");
        }
        ok(&two, &b);
        // singlets_clusters/ against the second command's output: every file, its summary.json included
        assert_same_tree(&one.join("run/singlets_clusters"), &two.join("run/singlets_clusters"), &[], &[]);
        // scDblFinder's own files too; its summary.json records the re-clustering
        assert_same_tree(&one.join("run"), &two.join("run"), &[], &["summary.json"]);
        let s = read_json(&one.join("run/singlets_clusters/summary.json"));
        let p = s.get("files").and_then(|f| f.get("provenance")).unwrap();
        let cl: Vec<&str> = match p.get("command_line") {
            Some(Json::Vector(v) | Json::List(v)) => v.iter().filter_map(|x| x.as_str()).collect(),
            _ => panic!("no command_line"),
        };
        assert_eq!(&cl[..2], ["scrust", "scdblfinder"], "the command line as given");
        let want = format!("scrust cluster --counts run/singlets --preset workflow{}", if export { " --export" } else { "" });
        assert_eq!(p.get("command").and_then(|v| v.as_str()), Some(want.as_str()));
        let v = scrust_in(&one, &["validate", "manifest", "--dir", "run"]);
        assert!(v.status.success(), "{}", String::from_utf8_lossy(&v.stderr));
        // the parent's summary: the result says where the clustering is; everything else is a plain run's,
        // but for what the re-clustering adds
        let top = read_json(&one.join("run/summary.json"));
        let r = top.get("result").and_then(|r| r.get("recluster")).expect("result.recluster");
        assert_eq!(r.get("dir").and_then(|v| v.as_str()), Some("singlets_clusters"));
        assert_eq!(r.get("n_cells").and_then(|v| v.as_f64()), Some(scio::tenx::read_barcodes(&one.join("run/singlets")).unwrap().len() as f64));
        let plain = read_json(&two.join("run/summary.json"));
        let without = |j: &Json| -> Json {
            let Some(Json::Object(m)) = j.get("result") else { panic!("no result") };
            Json::Object(m.iter().filter(|(k, _)| k != "recluster").cloned().collect())
        };
        assert_eq!(without(&top), without(&plain), "the result beyond result.recluster");
        let m = scio::manifest::Manifest::read(&one.join("run")).unwrap();
        assert_eq!(m.entry("singlets_clusters/summary.json").map(|e| (e.role.as_str(), e.scale.as_str(), e.format.as_str())), Some((scio::manifest::NESTED_OUTPUT, "none", "json")));
        assert_eq!(m.entries.iter().filter(|e| e.role == "raw_counts").count(), 1, "the parent's one raw_counts");
    }
}

/// The PCA guard's message names scdblfinder.R's context, as `require_min_cells_for_pca(context =
/// "scdblfinder")` does (here raised by a guard above the singlets' count).
#[test]
fn recluster_guard_names_scdblfinder() {
    let input = input("soupx_tenx_test");
    let d = tmp("guard");
    std::fs::write(d.join("guard.toml"), "preset = \"workflow\"\n[pca]\nguard = 1000\n").unwrap();
    let o = scrust_in(&d, &["scdblfinder", "--counts", &input, "--out", "run", "--threads", "2", "--recluster", "--recluster-params", "guard.toml"]);
    assert!(!o.status.success(), "the guard should stop the run");
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("scdblfinder: [LOW_QUALITY_SAMPLE] only 281 cell(s) remain - too few to compute 1000 principal components"), "{e}");
}

#[test]
fn recluster_options_go_with_recluster() {
    let input = input("soupx_tenx_test");
    let d = tmp("refusals");
    let refused = |extra: &[&str], needle: &str| {
        let mut a = vec!["scdblfinder", "--counts", input.as_str(), "--out", "x"];
        a.extend_from_slice(extra);
        let o = scrust_in(&d, &a);
        assert!(!o.status.success(), "{extra:?} succeeded");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains(needle), "{extra:?}: {e}");
    };
    refused(&["--recluster-export"], "--recluster-export goes with --recluster");
    refused(&["--recluster-preset", "workflow"], "--recluster-preset goes with --recluster");
    refused(&["--recluster-params", "p.toml"], "--recluster-params goes with --recluster");
    refused(&["--recluster-metadata", "m.tsv"], "--recluster-metadata goes with --recluster");
    refused(&["--recluster", "--recluster-preset", "nonsense"], "unknown preset");
    refused(&["--recluster", "--recluster-params", "missing.toml"], "missing.toml");
    assert!(!d.join("x").exists(), "nothing written when refused");
}
