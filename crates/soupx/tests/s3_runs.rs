//! S3 and the outputs (docs/PLAN.md G5; milestone M44): `adjustCounts` (through the clusters and cell by cell),
//! `alloc`, `expandClusters` and the rounding, and every file of [`soupx::output`], against M41's R runs, bit for
//! bit and byte for byte:
//! - the instrumented runs of tiers T and P (`instrumented-portable-c1/stages/adjustCounts/`): each cluster's
//!   `nUMIs` and `rho`, the cluster level's corrected sums, each cell's soup; and every run's unrounded and rounded
//!   counts and `.Random.seed` after the rounding;
//! - the direct runs (`direct-<profile>-c1/`, both profiles: SoupX uses no BLAS) and tier T's `force` and `cells`
//!   runs: every table byte for byte, the two 10x directories entry for entry (`corrected_unrounded/`, `corrected/`).
//!
//! Inputs as `soupx.R` reads them (see s12_runs.rs). The runs live in data/ (gitignored): each test skips what it
//! cannot find (in CI, all), and SCRUST_S12_RUNS=all requires every run.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use scio::counts::Counts;
use scio::sparse::CscMatrix;
use soupx::estimate::Params;
use soupx::output;
use soupx::profile::{SoupBuilder, SoupProfile};
use soupx::run::{run, Corrected, Rho, RunParams};

const PIPELINE: &str = "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn require_all() -> bool {
    std::env::var("SCRUST_S12_RUNS").map(|v| v == "all").unwrap_or(false)
}

fn datasets() -> Vec<(String, PathBuf, PathBuf)> {
    let text = std::fs::read_to_string(root().join("validation/soupx_datasets.tsv")).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let ix = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let abs = |p: &str| if p.starts_with('/') { PathBuf::from(p) } else { Path::new(PIPELINE).join(p) };
    lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[ix("run")].to_string(), abs(f[ix("filtered")]), abs(f[ix("raw")]))
        })
        .collect()
}

fn num(s: &str) -> f64 {
    match s {
        "NA" | "NaN" => f64::NAN,
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        _ => s.parse().unwrap_or_else(|_| panic!("bad number {s:?}")),
    }
}

/// A Matrix Market file's entries in file order (1-based indices), gzipped or not.
fn mtx_entries(path: &Path) -> Vec<(usize, usize, f64)> {
    let text = scio::tenx::read_text(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.starts_with('%'))
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f[0].parse().unwrap(), f[1].parse().unwrap(), num(f[2]))
        })
        .collect()
}

fn csc_entries(m: &CscMatrix) -> Vec<(usize, usize, f64)> {
    let mut v = Vec::with_capacity(m.x.len());
    for j in 0..m.ncol {
        let (rows, xs) = m.col(j);
        for (&i, &x) in rows.iter().zip(xs) {
            v.push((i as usize + 1, j + 1, x));
        }
    }
    v
}

struct Check {
    run: String,
    n: usize,
    bad: usize,
}

impl Check {
    fn fail(&mut self, what: String) {
        if self.bad < 12 {
            eprintln!("{}: {what}", self.run);
        }
        self.bad += 1;
    }
    fn entries(&mut self, got: &CscMatrix, want: &Path, what: &str) {
        let (g, w) = (csc_entries(got), mtx_entries(want));
        self.n += 1;
        if g.len() != w.len() {
            return self.fail(format!("{what}: {} entries, R has {}", g.len(), w.len()));
        }
        for (k, (a, b)) in g.iter().zip(&w).enumerate() {
            self.n += 1;
            if a.0 != b.0 || a.1 != b.1 || a.2.to_bits() != b.2.to_bits() {
                self.fail(format!("{what}: entry {k}: got {a:?}, R has {b:?}"));
            }
        }
    }
    fn text(&mut self, got: &str, want: &Path, what: &str) {
        self.n += 1;
        let w = scio::tenx::read_text(want).unwrap_or_else(|e| panic!("{}: {e}", want.display()));
        if got != w {
            let line = got.lines().zip(w.lines()).position(|(a, b)| a != b);
            let detail = match line {
                Some(i) => format!("line {}: got {:?}, R has {:?}", i + 1, got.lines().nth(i).unwrap(), w.lines().nth(i).unwrap()),
                None => format!("{} lines, R has {}", got.lines().count(), w.lines().count()),
            };
            self.fail(format!("{what}: {detail}"));
        }
    }
}

fn soup_of(raw: &Path) -> SoupProfile {
    let b: std::cell::RefCell<Option<SoupBuilder>> = std::cell::RefCell::new(None);
    let (_, sorted) = scio::sparse::read_mtx_stream(
        raw,
        &mut |s| {
            *b.borrow_mut() = Some(SoupBuilder::new(s.nrow, s.ncol, (0.0, 100.0)));
            Ok(())
        },
        &mut |i, j, x| b.borrow_mut().as_mut().unwrap().add(i, j, x),
    )
    .unwrap();
    assert!(sorted);
    b.into_inner().unwrap().finish()
}

fn labels(run: &str, toc: &Counts) -> Vec<String> {
    let text = scio::tenx::read_text(&root().join(format!("data/decontx/{run}/export/base/labels.tsv"))).unwrap();
    let lab: HashMap<&str, &str> = text.lines().skip(1).map(|l| {
        let mut f = l.split('\t');
        (f.next().unwrap(), f.next().unwrap())
    }).collect();
    toc.barcodes.iter().map(|b| lab[b.as_str()].to_string()).collect()
}

/// R's digest of `.Random.seed`: SHA-256 of the integers joined by commas.
fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

fn json_str(text: &str, key: &str) -> String {
    let k = format!("\"{key}\": \"");
    let a = text.find(&k).unwrap_or_else(|| panic!("no {key}")) + k.len();
    text[a..a + text[a..].find('"').unwrap()].to_string()
}

/// Every file of the port against an R run's directory.
fn check_files(c: &mut Check, res: &Corrected, d: &Path) {
    for (name, text) in output::tables(res) {
        c.text(&text, &d.join(name), name);
    }
    c.entries(&res.adjusted.unrounded, &d.join("corrected_unrounded/matrix.mtx.gz"), "corrected_unrounded");
    c.entries(&res.corrected, &d.join("corrected/matrix.mtx.gz"), "corrected");
    let sj = std::fs::read_to_string(d.join("summary.json")).unwrap();
    c.n += 1;
    if rng_digest(&res.random_seed) != json_str(&sj, "after_rounding_sha256") {
        c.fail(".Random.seed after the rounding".into());
    }
}

fn check_stages(c: &mut Check, res: &Corrected, d: &Path) {
    let a = &res.adjusted;
    let st = d.join("stages/adjustCounts");
    let meta = scio::tenx::read_text(&st.join("cluster_meta.tsv")).unwrap();
    for (k, l) in meta.lines().skip(1).enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        c.n += 2;
        if a.cluster_umis[k].to_bits() != num(f[1]).to_bits() {
            c.fail(format!("cluster {}: nUMIs {} against {}", f[0], a.cluster_umis[k], f[1]));
        }
        if a.cluster_rho[k].to_bits() != num(f[2]).to_bits() {
            c.fail(format!("cluster {}: rho {:e} against {}", f[0], a.cluster_rho[k], f[2]));
        }
    }
    c.entries(a.cluster_corrected.as_ref().unwrap(), &st.join("cluster_corrected.mtx.gz"), "cluster level corrected");
    c.entries(a.soup_cells.as_ref().unwrap(), &st.join("soup_cells.mtx.gz"), "the cells' soup");
}

fn run_kind(kind: &str, p: RunParams, stages: bool) -> (usize, usize, usize) {
    let (mut runs, mut n, mut bad) = (0, 0, 0);
    for (run_name, filtered, raw) in datasets() {
        let d = root().join(format!("data/soupx/{run_name}/runs/{kind}"));
        if !d.join("summary.json").exists() || !raw.exists() {
            if kind.starts_with("instrumented") || kind.starts_with("direct") {
                assert!(!require_all(), "{run_name}: {} missing", d.display());
            }
            continue;
        }
        let counts = Counts::read(&filtered).unwrap();
        let clusters = labels(&run_name, &counts);
        let res = run(&counts, soup_of(&raw), clusters, &p).unwrap_or_else(|e| panic!("{run_name}: {e}"));
        let mut c = Check { run: format!("{run_name} {kind}"), n: 0, bad: 0 };
        check_files(&mut c, &res, &d);
        if stages {
            check_stages(&mut c, &res, &d);
        }
        eprintln!("{run_name} {kind}: {} checks, {} differ", c.n, c.bad);
        runs += 1;
        n += c.n;
        bad += c.bad;
    }
    (runs, n, bad)
}

fn report(kind: &str, (runs, n, bad): (usize, usize, usize)) {
    eprintln!("S3 {kind}: {runs} runs, {n} checks, {bad} differ");
    assert!(!require_all() || runs > 0, "no {kind} runs");
    assert_eq!(bad, 0, "{bad} of {n} checks differ");
}

#[test]
fn s3_instrumented_runs() {
    report("instrumented", run_kind("instrumented-portable-c1", RunParams::workflow(), true));
}

#[test]
fn s3_direct_runs_both_profiles() {
    for prof in ["portable", "production"] {
        let kind = format!("direct-{prof}-c1");
        report(&kind, run_kind(&kind, RunParams::workflow(), false));
    }
}

#[test]
fn s3_force_and_cells_runs() {
    let force = RunParams { rho: Rho::Auto(Params { contamination_range: (0.6, 0.8), ..Params::default() }), ..RunParams::workflow() };
    let cells = RunParams { adjust_by_clusters: false, ..RunParams::workflow() };
    for prof in ["portable", "production"] {
        report("force", run_kind(&format!("force-{prof}-c1"), force.clone(), false));
        report("cells", run_kind(&format!("cells-{prof}-c1"), cells.clone(), false));
    }
}
