//! Q7 and Q8 (docs/PLAN.md D5; milestone M23), teacher-forced: `.scDblscore`'s rounds and the final
//! threshold from M18's instrumented runs' own feature matrix (`stages/q6_preds`), with R's
//! `.Random.seed` at the first training call. Every check is BLAS-free, so every run must match
//! whatever the kernel, bitwise:
//!
//! - the starting score (`q6_score_initial`, also the first thresholding's input);
//! - per round: the call of `doubletThresholding(stringency = 0.7, returnType = "call")` for every
//!   row (`q7_threshold<k>`), the excluded rows in R's order (`q6_train<k>_excluded`), whether the
//!   call trained and its rounds, and the score after it (the next thresholding's input);
//! - the final threshold (`q8`), and the table's `include.in.training`, `score` and `class`
//!   (`q8_table.tsv`) as R writes them;
//! - `.Random.seed` after the last training call.
//!
//! Tier T: both routes, both profiles (20 runs); tier P (ignored by default): the RNA route, both
//! profiles (10 runs), through validation/slurm/m23_tier_p.sbatch.

use rcompat::rng::RRng;
use scdblfinder::run::Params;
use scdblfinder::score::score;
use scio::json::Json;
use scio::npy::Npy;
use scio::fmt17;
use std::path::{Path, PathBuf};

const TIER_T: [&str; 5] =
    ["soupx_tenx_test", "soupx_emptydrops_test", "decontx_raw_tenx_test", "decontx_raw_emptydrops_test", "cellbender_fromraw_test"];
const TIER_P: [&str; 5] = ["soupx_tenx_SRR18256555", "soupx_tenx_10xmousebrain", "soupx_emptydrops_4500871lane",
                           "soupx_emptydrops_sscovelli", "cellbender_fromraw_ghirsutum2"];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn npy(dir: &Path, name: &str) -> Npy {
    Npy::read(&dir.join(format!("{name}.npy"))).unwrap_or_else(|e| panic!("{}/{name}.npy: {e:?}", dir.display()))
}

fn ints(a: &Npy) -> Vec<usize> {
    (0..a.nrow()).map(|i| a.get_i32(i, 0) as usize).collect()
}

fn rng_at(stages: &Path, label: &str) -> Vec<i32> {
    let labels = std::fs::read_to_string(stages.join("rng.tsv")).unwrap();
    let row = labels.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[1] == label).unwrap_or_else(|| panic!("rng.tsv: no {label}"))[0].parse::<usize>().unwrap();
    let a = npy(stages, "rng");
    (0..a.ncol()).map(|j| a.get_i32(row, j)).collect()
}

fn same(a: &[f64], b: &[f64], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: length");
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(x.to_bits() == y.to_bits(), "{what}[{k}]: got {x:e}, R {y:e}");
    }
}

fn check_run(run: &Path, jobs: usize) {
    let stages = run.join("stages");
    let what = format!("{} ({jobs} jobs)", run.display());
    let sc: Json = Json::parse(&std::fs::read_to_string(stages.join("stages.json")).unwrap()).unwrap().get("scalars").unwrap().clone();
    let pa = npy(&stages, "q6_preds");
    let (n, m) = (pa.nrow(), pa.ncol());
    let preds = pa.f64s();
    let names: Vec<String> = std::fs::read_to_string(stages.join("q6_preds_columns.txt")).unwrap().lines().map(str::to_string).collect();
    assert_eq!(names.len(), m);
    let col = |name: &str| -> Vec<f64> {
        let j = names.iter().position(|c| c == name).unwrap_or_else(|| panic!("{what}: no column {name}"));
        preds[j * n..(j + 1) * n].to_vec()
    };
    let n_real = sc.get("q1").and_then(|q| q.get("n")).and_then(|v| v.as_f64()).unwrap() as usize;
    let is_real: Vec<bool> = (0..n).map(|i| i < n_real).collect();
    let ratio_name = names.iter().filter(|c| c.starts_with("ratio.k")).last().unwrap().clone();
    let ratio = col(&ratio_name);
    let cxds = col("cxds_score");
    let params = Params::scdblfinder(1).score;
    let mut rng = RRng::from_random_seed(&rng_at(&stages, "xgbtrain1.entry")).unwrap();
    let s = score(&is_real, preds, names.clone(), &ratio, &cxds, &params, &mut rng, jobs).unwrap_or_else(|e| panic!("{what}: {e}"));

    same(&s.initial_score, &npy(&stages, "q6_score_initial").f64s(), &format!("{what}: initial score"));
    assert_eq!(s.rounds.len(), 3);
    for (k0, r) in s.rounds.iter().enumerate() {
        let k = k0 + 1;
        let t = sc.get(&format!("q7_threshold{k}")).unwrap_or_else(|| panic!("{what}: no q7_threshold{k}"));
        let codes: Vec<bool> = match t.get("threshold").unwrap() {
            Json::Vector(v) => v.iter().map(|c| c.as_str().unwrap() == "2").collect(),
            x => panic!("{what}: threshold{k}: {x:?}"),
        };
        assert_eq!(r.call, codes, "{what}: round {k}'s call");
        let input = if k == 1 { s.initial_score.clone() } else { s.rounds[k0 - 1].score.clone() };
        same(&input, &npy(&stages, &format!("q7_threshold{k}_score")).f64s(), &format!("{what}: round {k}'s input score"));
        assert_eq!(r.excluded, ints(&npy(&stages, &format!("q6_train{k}_excluded"))), "{what}: round {k}'s exclusions");
        let tr = sc.get(&format!("q6_train{k}")).unwrap();
        assert_eq!(r.training_rows, tr.get("rows").unwrap().as_f64().unwrap() as usize, "{what}: round {k}'s rows");
        let trained = matches!(tr.get("trained"), Some(Json::Bool(true)));
        assert_eq!(r.trained.is_some(), trained, "{what}: round {k} trained");
        if let Some(t) = &r.trained {
            assert_eq!(t.nrounds, tr.get("nrounds").unwrap().as_f64().unwrap() as usize, "{what}: round {k}'s nrounds");
            assert_eq!(t.best, tr.get("best").unwrap().as_f64().unwrap() as usize, "{what}: round {k}'s best");
            assert_eq!(t.cv_rounds, tr.get("cv_niter").unwrap().as_f64().unwrap() as usize, "{what}: round {k}'s CV rounds");
        }
        same(&r.score, &npy(&stages, &format!("q7_threshold{}_score", k + 1)).f64s(), &format!("{what}: score after round {k}"));
    }
    let th_r = sc.get("q8").and_then(|q| q.get("threshold")).and_then(|v| v.as_str()).unwrap();
    assert_eq!(fmt17(s.threshold), th_r, "{what}: threshold");
    assert_eq!(rng.random_seed(), rng_at(&stages, "xgbtrain3.exit"), "{what}: .Random.seed after the rounds");
    // the table R returned: include.in.training, score, class
    let t = std::fs::read_to_string(stages.join("q8_table.tsv")).unwrap();
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let j = |c: &str| head.iter().position(|h| *h == c).unwrap_or_else(|| panic!("{what}: q8_table has no {c}"));
    let (ji, js, jc) = (j("include.in.training"), j("score"), j("class"));
    let mut rows = 0;
    for (i, l) in lines.enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f[ji], if s.include_in_training[i] { "TRUE" } else { "FALSE" }, "{what}: row {i} include.in.training");
        assert_eq!(f[js], fmt17(s.score[i]), "{what}: row {i} score");
        assert_eq!(f[jc], if s.doublet[i] { "doublet" } else { "singlet" }, "{what}: row {i} class");
        rows += 1;
    }
    assert_eq!(rows, n, "{what}: q8_table rows");
    eprintln!("ok {what}: threshold {th_r}, {} doublets of {n_real}", s.doublet[..n_real].iter().filter(|&&d| d).count());
}

fn runs(objects: &[&str], prefixes: &[&str]) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for obj in objects {
        for pre in prefixes {
            for prof in ["portable", "production"] {
                let r = root().join("data/scdblfinder").join(obj).join("runs").join(format!("{pre}-{prof}-c1"));
                if r.join("stages/q6_preds.npy").exists() {
                    out.push(r);
                }
            }
        }
    }
    out
}

#[test]
fn q78_tier_t() {
    if !root().join("data/scdblfinder").exists() {
        eprintln!("data/scdblfinder absent: skipped");
        return;
    }
    let r = runs(&TIER_T, &["instrumented", "sct_instrumented"]);
    assert_eq!(r.len(), 20, "expected 20 runs (5 objects x 2 routes x 2 profiles)");
    for run in r {
        for jobs in [1, 8] {
            check_run(&run, jobs);
        }
    }
}

/// Tier P, RNA route, both profiles: large, so ignored by default and run on a compute node.
#[test]
#[ignore]
fn q78_tier_p() {
    let r = runs(&TIER_P, &["instrumented"]);
    assert_eq!(r.len(), 10, "expected 10 runs (5 objects x 2 profiles)");
    for run in r {
        for jobs in [1, 8] {
            check_run(&run, jobs);
        }
    }
}
