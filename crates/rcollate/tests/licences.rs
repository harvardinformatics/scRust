//! The licence route of Part G (G-1; milestone M42): the GPL-2-only `scrust-soupx` may link only crates
//! whose licence is compatible with the GPL-2. This test reads every workspace crate's Cargo.toml (the
//! workspace has no crate from outside the repository: Cargo.lock lists none), resolves the licence
//! (`license.workspace = true` is the workspace's GPL-3.0-only), and checks the normal dependencies'
//! closure of each crate the GPL-2 binary builds on: `nmath`, `rcollate` and `scio` now, and `soupx`
//! and `scrust-soupx` once they exist. Dev-dependencies do not enter a binary and are not followed.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use scio::toml::{parse, Table, Value};

/// Licence expressions a GPL-2-only program may include.
const GPL2_COMPATIBLE: [&str; 3] = ["GPL-2.0-or-later", "GPL-2.0-only", "MIT"];
/// The crates the GPL-2 binary builds on (those that do not exist yet are skipped).
const ROOTS: [&str; 5] = ["nmath", "rcollate", "scio", "soupx", "scrust-soupx"];

struct Krate {
    licence: String,
    deps: Vec<String>,
}

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn table(path: &Path) -> Table {
    parse(&std::fs::read_to_string(path).unwrap()).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn s(v: Option<&Value>) -> Option<String> {
    match v {
        Some(Value::String(x)) => Some(x.clone()),
        _ => None,
    }
}

fn workspace() -> BTreeMap<String, Krate> {
    let ws = table(&root().join("Cargo.toml"));
    let ws_licence = s(ws.path("workspace.package.license")).expect("workspace licence");
    let members = match ws.path("workspace.members") {
        Some(Value::Array(a)) => a.clone(),
        _ => panic!("workspace members"),
    };
    let mut out = BTreeMap::new();
    for m in members {
        let Value::String(dir) = m else { continue };
        let t = table(&root().join(&dir).join("Cargo.toml"));
        let name = s(t.path("package.name")).unwrap();
        let licence = match t.path("package.license") {
            Some(Value::String(x)) => x.clone(),
            Some(Value::Table(w)) if matches!(w.get("workspace"), Some(Value::Boolean(true))) => ws_licence.clone(),
            other => panic!("{name}: licence {other:?}"),
        };
        let deps = match t.get("dependencies") {
            Some(Value::Table(d)) => d.entries.iter().map(|(k, _)| k.clone()).collect(),
            _ => Vec::new(),
        };
        out.insert(name, Krate { licence, deps });
    }
    out
}

#[test]
fn gpl2_binary_links_only_gpl2_compatible_crates() {
    let ws = workspace();
    assert!(ws.contains_key("rcompat") && ws.contains_key("nmath"), "workspace read");
    let mut bad = Vec::new();
    for r in ROOTS {
        if !ws.contains_key(r) {
            continue;
        }
        let mut seen = BTreeSet::new();
        let mut stack = vec![r.to_string()];
        while let Some(c) = stack.pop() {
            if !seen.insert(c.clone()) {
                continue;
            }
            let k = ws.get(&c).unwrap_or_else(|| panic!("{c} (a dependency of {r}) is not a workspace crate"));
            if !GPL2_COMPATIBLE.contains(&k.licence.as_str()) {
                bad.push(format!("{r} -> {c} ({})", k.licence));
            }
            stack.extend(k.deps.iter().cloned());
        }
    }
    assert!(bad.is_empty(), "crates the GPL-2-only scrust-soupx would link under other licences: {bad:?}");
}

#[test]
fn split_licences_are_as_recorded() {
    // G-1's split (NOTICE): nmath, rcollate and scio GPL-2.0-or-later; rcompat keeps its GPL-3 and AGPL-3
    // modules; everything else is GPL-3.0-only.
    let ws = workspace();
    assert_eq!(ws["nmath"].licence, "GPL-2.0-or-later");
    assert_eq!(ws["rcollate"].licence, "GPL-2.0-or-later");
    assert_eq!(ws["scio"].licence, "GPL-2.0-or-later");
    assert_eq!(ws["rcompat"].licence, "GPL-3.0-only AND AGPL-3.0-only");
}
