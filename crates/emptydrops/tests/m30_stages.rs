//! R3 and the whole call (docs/PLAN.md E5; milestone M30) against M27's runs of emptyDrops
//! (`data/emptydrops/<object>/runs/`): the instrumented run's dumps (`instrumented-portable-c1/stages/`) and
//! the direct runs' files in both profiles (`direct-{portable,production}-c1/`). Tier T runs by default; tier
//! P's six objects are ignored by default and run through validation/slurm/m30_stages.sbatch. Skips when
//! data/ is absent, as in CI. Every comparison is exact.
//!
//! - R3 teacher-forced (tier T, at 1 and 3 threads): `montecarlo_pval` on R's own runs, sorted `obs.P` and
//!   ambient proportions, with the seeds from `set.seed(12345)`, gives R's counts (`r3_mc_out`), and R's
//!   order puts them back as R's `n.above`.
//! - The whole call, chained from the raw matrix through [`emptydrops::run::run`]: `.Random.seed` after the
//!   seeds and after the call, the order, the runs, `n.above`, the p-values given to BH; and the files:
//!   `emptydrops.tsv.gz` (decompressed) and `ambient.tsv` byte for byte, the cells at 0.001 and 0.01 against
//!   `cells_fdr*.txt`, `cells/` against R's `cells/` (barcodes, feature lines, every stored entry), and the
//!   summary's numbers.

use emptydrops::montecarlo::{montecarlo_pval, seeds};
use emptydrops::output::{ambient_tsv, result_json, rng_digest, table_tsv};
use emptydrops::run::{run, NoObserver, Params};
use rcompat::rng::RRng;
use scio::json::Json;
use scio::npy::Npy;
use scio::Counts;
use std::borrow::Cow;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

const TIER_P: [&str; 6] = ["SRR18256555", "sc109", "10xmousebrain", "sscovelli", "amellifera", "ghirsutum2"];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn runs(obj: &str) -> PathBuf {
    root().join(format!("data/emptydrops/{obj}/runs"))
}

fn npy(dir: &Path, name: &str) -> Npy {
    Npy::read(&dir.join(format!("{name}.npy"))).unwrap_or_else(|e| panic!("{}/{name}.npy: {e:?}", dir.display()))
}

fn i32s(a: &Npy) -> Vec<i32> {
    a.col_i32(0, 0, a.nrow())
}

fn json(path: &Path) -> Json {
    Json::parse(&fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))).unwrap()
}

fn same(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (k, (g, w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan()), "{what}[{k}]: got {g:e}, R {w:e}");
    }
}

fn threads() -> usize {
    std::env::var("SLURM_CPUS_PER_TASK").ok().and_then(|v| v.parse().ok()).unwrap_or(2)
}

/// The first line where two texts differ, for the message.
fn first_diff(a: &str, b: &str) -> String {
    match a.lines().zip(b.lines()).position(|(x, y)| x != y) {
        Some(l) => format!("line {}: {:?} vs R {:?}", l + 1, a.lines().nth(l).unwrap(), b.lines().nth(l).unwrap()),
        None => format!("{} lines vs R {}", a.lines().count(), b.lines().count()),
    }
}

/// R3 on R's own inputs.
fn teacher_forced(obj: &str, nthreads: usize) {
    let st = runs(obj).join("instrumented-portable-c1/stages");
    let mut rng = RRng::new(12345);
    let s = seeds(&mut rng, 10000);
    assert_eq!(rng.random_seed(), i32s(&npy(&st, "r3_rng_after_seeds")), "{obj}: .Random.seed after the seeds");
    let out = montecarlo_pval(
        &i32s(&npy(&st, "r3_run_values")),
        &i32s(&npy(&st, "r3_run_lengths")),
        &npy(&st, "r3_prob_sorted").f64s(),
        &npy(&st, "r1_ambient_prop").f64s(),
        &s,
        nthreads,
    );
    assert_eq!(out, i32s(&npy(&st, "r3_mc_out")), "{obj}: montecarlo_pval's counts at {nthreads} threads");
    let order = i32s(&npy(&st, "r3_order"));
    let mut n_above = vec![0; out.len()];
    for (k, &o) in order.iter().enumerate() {
        n_above[o as usize - 1] = out[k];
    }
    assert_eq!(n_above, i32s(&npy(&st, "r3_n_above")), "{obj}: n.above");
    eprintln!("{obj}: R3 teacher-forced at {nthreads} threads: identical ({} tested)", out.len());
}

/// The whole call from the raw matrix, against the dumps and both direct runs' files.
fn chained(obj: &str, nthreads: usize) {
    let r = runs(obj);
    let ins = r.join("instrumented-portable-c1");
    let st = ins.join("stages");
    let summary = json(&ins.join("summary.json"));
    let raw = PathBuf::from(summary.get("run").unwrap().get("raw").unwrap().as_str().unwrap());
    let t0 = Instant::now();
    let counts = Counts::read(&raw).unwrap_or_else(|e| panic!("{}: {e}", raw.display()));
    let t_read = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let c = run(Cow::Owned(counts), &Params::workflow(), nthreads, &mut NoObserver).unwrap();
    let t_run = t1.elapsed().as_secs_f64();

    // R3 chained, and the stream
    assert_eq!(c.permuted.order.iter().map(|&i| i as i32 + 1).collect::<Vec<_>>(), i32s(&npy(&st, "r3_order")), "{obj}: order");
    assert_eq!(c.permuted.run_values, i32s(&npy(&st, "r3_run_values")), "{obj}: run values");
    assert_eq!(c.permuted.run_lengths, i32s(&npy(&st, "r3_run_lengths")), "{obj}: run lengths");
    assert_eq!(c.permuted.n_above, i32s(&npy(&st, "r3_n_above")), "{obj}: n.above");
    same(&c.pvalue_for_bh, &npy(&st, "r5_pvalue_for_bh").f64s(), &format!("{obj}: p-values given to BH"));
    let after = i32s(&npy(&ins, "rng_after"));
    assert_eq!(c.rng_after, after, "{obj}: .Random.seed after the call");

    let table = table_tsv(&c);
    let ambient = ambient_tsv(&c);
    let at = |cut: f64| -> String { c.barcodes.iter().zip(c.cells_at(cut)).filter(|(_, k)| *k).map(|(b, _)| format!("{b}\n")).collect() };
    let (cells3, cells2) = (at(0.001), at(0.01));
    let result = result_json(&c);
    for profile in ["portable", "production"] {
        let d = r.join(format!("direct-{profile}-c1"));
        if !d.join("summary.json").exists() {
            eprintln!("{obj}: no direct {profile} run: skipped");
            continue;
        }
        let want = String::from_utf8(scio::tenx::read_maybe_gz(&d.join("emptydrops.tsv.gz")).unwrap()).unwrap();
        assert!(table == want, "{obj} ({profile}): emptydrops.tsv.gz differs at {}", first_diff(&table, &want));
        let want = fs::read_to_string(d.join("ambient.tsv")).unwrap();
        assert!(ambient == want, "{obj} ({profile}): ambient.tsv differs at {}", first_diff(&ambient, &want));
        assert_eq!(cells3, fs::read_to_string(d.join("cells_fdr0.001.txt")).unwrap(), "{obj} ({profile}): cells at FDR < 0.001");
        assert_eq!(cells2, fs::read_to_string(d.join("cells_fdr0.01.txt")).unwrap(), "{obj} ({profile}): cells at FDR < 0.01");
        let rc = Counts::read(&d.join("cells")).unwrap();
        assert_eq!(c.cells.barcodes, rc.barcodes, "{obj} ({profile}): cells/ barcodes");
        assert_eq!(c.cells.feature_lines, rc.feature_lines, "{obj} ({profile}): cells/ features");
        assert_eq!(c.cells.matrix, rc.matrix, "{obj} ({profile}): cells/ matrix");
        let rs = json(&d.join("summary.json"));
        let rr = rs.get("result").unwrap();
        for k in ["n_barcodes", "n_features", "n_kept_genes", "n_tested", "n_limited", "n_retained", "n_cells", "knee", "inflection", "knee_17g", "inflection_17g", "total_max", "sum_ambient"] {
            let (a, b) = (result.get(k).unwrap(), rr.get(k).unwrap());
            match (a.as_f64(), b.as_f64()) {
                (Some(x), Some(y)) => assert_eq!(x.to_bits(), y.to_bits(), "{obj} ({profile}): result {k}: {x} vs R {y}"),
                _ => assert_eq!(a.to_text(0), b.to_text(0), "{obj} ({profile}): result {k}"),
            }
        }
        let (rm, cm) = (rr.get("metadata").unwrap(), result.get("metadata").unwrap());
        // tier T's production run, the first M27 made, wrote alpha = Inf as JSON null (JSON has no Inf); the
        // runs after it write the string "Inf"
        if matches!(rm.get("alpha"), Some(Json::Null)) {
            eprintln!("{obj} ({profile}): R's summary has alpha = null, its JSON writer's Inf: not compared");
        } else {
            assert_eq!(rm.get("alpha").unwrap().as_str(), Some("Inf"), "{obj} ({profile}): metadata alpha");
        }
        for k in ["lower", "niters", "retain", "retain_17g"] {
            assert_eq!(cm.get(k).unwrap().as_f64().map(f64::to_bits), rm.get(k).unwrap().as_f64().map(f64::to_bits), "{obj} ({profile}): metadata {k}");
            assert_eq!(cm.get(k).unwrap().as_str(), rm.get(k).unwrap().as_str(), "{obj} ({profile}): metadata {k}");
        }
        let rng = rr.get("rng").unwrap();
        assert_eq!(rng_digest(&c.rng_before), rng.get("before_sha256").unwrap().as_str().unwrap(), "{obj} ({profile}): stream before");
        assert_eq!(rng_digest(&c.rng_after), rng.get("after_sha256").unwrap().as_str().unwrap(), "{obj} ({profile}): stream after");
    }
    eprintln!(
        "{obj}: the whole call identical at {nthreads} threads ({} barcodes, {} tested, {} limited, {} cells; read {t_read:.1} s, run {t_run:.1} s)",
        c.n_barcodes(),
        c.n_tested(),
        c.n_limited(),
        c.n_cells()
    );
}

fn have(obj: &str) -> bool {
    let ok = runs(obj).join("instrumented-portable-c1/stages/r3_mc_out.npy").exists();
    if !ok {
        eprintln!("{obj}: M27's runs absent: skipped");
    }
    ok
}

#[test]
fn m30_tier_t() {
    if have("test") {
        teacher_forced("test", 1);
        teacher_forced("test", 3);
        chained("test", 1);
        chained("test", 4);
    }
}

#[test]
#[ignore = "tier P: raw matrices of up to 142 M entries and the Monte Carlo over them; run through validation/slurm/m30_stages.sbatch"]
fn m30_tier_p() {
    for obj in TIER_P {
        if have(obj) {
            chained(obj, threads());
        }
    }
}
