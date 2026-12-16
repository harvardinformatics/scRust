//! X5, decontX's own clustering (docs/PLAN.md F5; milestone M38): DBSCAN on R's own UMAP, each call's `eps`
//! and labels, against R's (`z_dbscan.tsv`: dbscan's labels at each `eps`, one column per call, recorded by
//! `validation/R/instrumented_decontx.R --z own`). DBSCAN uses no BLAS, so this holds under any kernel. Tier T
//! from the committed fixtures (`tests/fixtures/decontx/*/reference_own/`); M33's instrumented runs in `data/`
//! (`instrumented-own-portable-c1`, tiers T and P) when present.

use decontx::own::{self, dbscan};
use std::fs;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// R's UMAP (`umap.tsv`, %.17g) as `n x 2` column-major, and the barcodes.
fn umap(dir: &Path) -> (Vec<String>, Vec<f64>) {
    let t = fs::read_to_string(dir.join("umap.tsv")).unwrap();
    let mut b = Vec::new();
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for l in t.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        b.push(f[0].to_string());
        x.push(f[1].parse::<f64>().unwrap());
        y.push(f[2].parse::<f64>().unwrap());
    }
    x.extend(y);
    (b, x)
}

/// `z_dbscan.tsv`: each call's `eps` (as R formats it, %.17g) and labels.
fn dumps(path: &Path) -> (Vec<String>, Vec<(String, Vec<i32>)>) {
    let t = fs::read_to_string(path).unwrap();
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let mut cols: Vec<(String, Vec<i32>)> = head[1..].iter().map(|h| (h.trim_start_matches("eps_").to_string(), Vec::new())).collect();
    let mut b = Vec::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        b.push(f[0].to_string());
        for (c, v) in cols.iter_mut().zip(&f[1..]) {
            c.1.push(v.parse().unwrap());
        }
    }
    (b, cols)
}

fn check(name: &str, umap_dir: &Path, z_dbscan: &Path) {
    let (b, u) = umap(umap_dir);
    let (bd, want) = dumps(z_dbscan);
    assert_eq!(b, bd, "{name}: barcodes");
    let n = b.len();
    let got = own::own_clusters(&u, n, 1.0).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(got.dbscan.len(), want.len(), "{name}: the number of dbscan calls");
    for ((eps, lab), (weps, wlab)) in got.dbscan.iter().zip(&want) {
        assert_eq!(&scio::fmt17(*eps), weps, "{name}: eps");
        let nd = lab.iter().zip(wlab).filter(|(a, b)| a != b).count();
        assert_eq!(nd, 0, "{name}: eps {weps}: {nd} of {n} labels differ");
        // each call on its own as well
        assert_eq!(&dbscan::dbscan(&u, n, 2, *eps), wlab, "{name}: eps {weps}");
    }
    assert_eq!(got.z, want.last().unwrap().1, "{name}: z");
    let k = got.z.iter().collect::<std::collections::HashSet<_>>().len();
    println!("{name}: {} dbscan calls, the last at eps {} with {k} labels ({} noise): R's, bit for bit", want.len(), want.last().unwrap().0, got.z.iter().filter(|&&v| v == 0).count());
}

#[test]
fn dbscan_is_r_on_tier_t_fixtures() {
    for r in ["tenx_test", "emptydrops_test"] {
        let d = root().join(format!("tests/fixtures/decontx/{r}/reference_own"));
        check(r, &d, &d.join("z_dbscan.tsv"));
    }
}

#[test]
fn dbscan_is_r_on_m33_runs() {
    let base = root().join("data/decontx");
    let mut seen = 0;
    for r in ["tenx_test", "emptydrops_test", "tenx_SRR18256555", "emptydrops_10xmousebrain"] {
        let d = base.join(r).join("runs/instrumented-own-portable-c1");
        if !d.join("stages/z_dbscan.tsv").exists() {
            continue;
        }
        check(r, &d, &d.join("stages/z_dbscan.tsv"));
        seen += 1;
    }
    if seen == 0 {
        eprintln!("skipped: no M33 instrumented runs with z = NULL in data/decontx");
    }
}

/// Every cell is noise at a tiny eps, so all nine calls give one label and decontX reaches kmeans, which stops
/// in R; the port stops there too.
#[test]
fn one_label_stops_as_r_does() {
    let d = root().join("tests/fixtures/decontx/tenx_test/reference_own");
    let (b, u) = umap(&d);
    let e = own::own_clusters(&u, b.len(), 1e-6).unwrap_err();
    assert_eq!(e, own::KMEANS_ERROR);
    let e0 = own::own_clusters(&u, b.len(), 0.0).unwrap_err();
    assert_eq!(e0, own::KMEANS_ERROR, "dbscanEps 0: no call, one label");
}
