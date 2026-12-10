//! Q6 (docs/PLAN.md D5; milestone M22): every training call of M18's instrumented runs (tier T: both
//! routes, both profiles; tier P, ignored by default: the RNA route, both profiles), teacher-forced on R's
//! own feature matrix, exclusions and labels (`stages/q6_*`). Q6 uses no BLAS, so every run must match,
//! whatever the kernel. Exact throughout:
//!
//! - the folds drawn from R's stream at `xgbtrain<k>.folds.entry`, and `.Random.seed` after them;
//! - then, from R's folds: every round's margins and gradient pairs (the harness's `gradients.bin`), the
//!   evaluation strings (the harness's `cv_eval.tsv`) and R's parsed values, the evaluation log, the
//!   rounds run, `best`, `nrounds`; every tree of every CV booster and of the final model, and the base
//!   score (R's `q6_train<k>_*_model.json`, as float bits); the predictions against the score R handed to
//!   the next thresholding, bitwise;
//! - a call with no training rows stops before any draw.
//!
//! At 8 threads (xgboost's reductions as R's 8-CPU replays made them, M18's `harness-c8/`): the same
//! against the replays' files.

use rcompat::rng::RRng;
use scdblfinder::xgbtrain::{cv_folds, xgbtrain, XgbParams, XgbTrain};
use scio::json::Json;
use scio::npy::Npy;
use std::path::{Path, PathBuf};
use xgboost::tree::TreeArrays;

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

fn rng_at(stages: &Path, label: &str) -> Option<Vec<i32>> {
    let labels = std::fs::read_to_string(stages.join("rng.tsv")).unwrap();
    let row = labels.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[1] == label)?[0].parse::<usize>().unwrap();
    let a = npy(stages, "rng");
    Some((0..a.ncol()).map(|j| a.get_i32(row, j)).collect())
}

fn same_f64(a: &[f64], b: &[f64], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: length");
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(x.to_bits() == y.to_bits(), "{what}[{k}]: got {x:e}, R {y:e}");
    }
}

fn same_f32(a: &[f32], b: &[f32], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: length");
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(x.to_bits() == y.to_bits(), "{what}[{k}]: got {x:e}, xgboost {y:e}");
    }
}

/// The JSON model's base score and trees, numbers parsed from their text (floats directly as f32).
fn read_model(path: &Path) -> (f32, Vec<TreeArrays>) {
    let t = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let bs = t.split("\"base_score\":\"[").nth(1).unwrap().split(']').next().unwrap().parse::<f32>().unwrap();
    let arrays = |key: &str| -> Vec<Vec<String>> {
        t.split(&format!("\"{key}\":[")).skip(1).map(|s| {
            let body = s.split(']').next().unwrap();
            if body.is_empty() { Vec::new() } else { body.split(',').map(str::to_string).collect() }
        }).collect()
    };
    let f32s = |v: &Vec<String>| v.iter().map(|s| s.parse::<f32>().unwrap()).collect::<Vec<_>>();
    let i32s = |v: &Vec<String>| v.iter().map(|s| s.parse::<i32>().unwrap()).collect::<Vec<_>>();
    let (lc, rc, pa, si, sc, dl, bw, lo, sh) = (arrays("left_children"), arrays("right_children"), arrays("parents"),
        arrays("split_indices"), arrays("split_conditions"), arrays("default_left"), arrays("base_weights"),
        arrays("loss_changes"), arrays("sum_hessian"));
    let nd: Vec<usize> = t.split("\"num_deleted\":\"").skip(1).map(|s| s.split('"').next().unwrap().parse().unwrap()).collect();
    let trees = (0..lc.len()).map(|i| TreeArrays {
        left_children: i32s(&lc[i]),
        right_children: i32s(&rc[i]),
        parents: i32s(&pa[i]),
        split_indices: si[i].iter().map(|s| s.parse::<i64>().unwrap()).collect(),
        split_conditions: f32s(&sc[i]),
        default_left: dl[i].iter().map(|s| s == "1").collect(),
        base_weights: f32s(&bw[i]),
        loss_changes: f32s(&lo[i]),
        sum_hessian: f32s(&sh[i]),
        num_deleted: nd[i],
    }).collect();
    (bs, trees)
}

fn check_model(b: &xgboost::Booster, path: &Path, what: &str) {
    let (bs, trees) = read_model(path);
    assert_eq!(b.base_score.unwrap().to_bits(), bs.to_bits(), "{what}: base_score");
    assert_eq!(b.trees.len(), trees.len(), "{what}: trees");
    for (i, (t, r)) in b.trees.iter().zip(&trees).enumerate() {
        let a = t.arrays();
        let w = format!("{what} tree {i}");
        assert_eq!(a.left_children, r.left_children, "{w}: left_children");
        assert_eq!(a.right_children, r.right_children, "{w}: right_children");
        assert_eq!(a.parents, r.parents, "{w}: parents");
        assert_eq!(a.split_indices, r.split_indices, "{w}: split_indices");
        assert_eq!(a.default_left, r.default_left, "{w}: default_left");
        same_f32(&a.split_conditions, &r.split_conditions, &format!("{w}: split_conditions"));
        same_f32(&a.base_weights, &r.base_weights, &format!("{w}: base_weights"));
        same_f32(&a.loss_changes, &r.loss_changes, &format!("{w}: loss_changes"));
        same_f32(&a.sum_hessian, &r.sum_hessian, &format!("{w}: sum_hessian"));
        assert_eq!(a.num_deleted, r.num_deleted, "{w}: num_deleted");
    }
}

/// The harness's gradient records: (booster, iter, gradient pairs, margins).
fn read_gradients(path: &Path) -> Vec<(i32, i32, Vec<(f32, f32)>, Vec<f32>)> {
    let b = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let (mut out, mut o) = (Vec::new(), 0usize);
    let f = |o: usize| f32::from_le_bytes(b[o..o + 4].try_into().unwrap());
    while o < b.len() {
        let bo = i32::from_le_bytes(b[o..o + 4].try_into().unwrap());
        let it = i32::from_le_bytes(b[o + 4..o + 8].try_into().unwrap());
        let n = i64::from_le_bytes(b[o + 8..o + 16].try_into().unwrap()) as usize;
        o += 16;
        let g: Vec<(f32, f32)> = (0..n).map(|i| (f(o + 8 * i), f(o + 8 * i + 4))).collect();
        o += 8 * n;
        let m: Vec<f32> = (0..n).map(|i| f(o + 4 * i)).collect();
        o += 4 * n;
        out.push((bo, it, g, m));
    }
    out
}

/// Against a harness replay's files (`harness/call<k>` or `harness-c8/call<k>`).
fn check_harness(res: &XgbTrain, dir: &Path, nfold: usize, what: &str) {
    let ev = std::fs::read_to_string(dir.join("cv_eval.tsv")).unwrap();
    let mut rows = ev.lines().skip(1);
    for (it, msgs) in res.eval.iter().enumerate() {
        for (f, m) in msgs.iter().enumerate() {
            let line = rows.next().unwrap_or_else(|| panic!("{what}: harness has fewer rounds"));
            assert_eq!(line, format!("{}\t{}\t{}", it + 1, f + 1, m), "{what}: evaluation string, round {}, fold {}", it + 1, f + 1);
        }
    }
    assert!(rows.next().is_none(), "{what}: harness has more rounds");
    let grads = read_gradients(&dir.join("gradients.bin"));
    let mut mine = Vec::new();
    for it in 0..res.eval.len() {
        for f in 0..nfold {
            mine.push(((f + 1) as i32, it as i32, &res.cv_records[f][it]));
        }
    }
    for (it, r) in res.final_records.iter().enumerate() {
        mine.push(((nfold + 1) as i32, it as i32, r));
    }
    assert_eq!(mine.len(), grads.len(), "{what}: updates");
    for ((b, it, r), (hb, hit, hg, hm)) in mine.iter().zip(&grads) {
        assert_eq!((*b, *it), (*hb, *hit), "{what}: update order");
        let w = format!("{what}: booster {b}, iter {it}");
        same_f32(&r.margins, hm, &format!("{w}: margins"));
        let (g, h): (Vec<f32>, Vec<f32>) = r.gpair.iter().copied().unzip();
        let (hg1, hh1): (Vec<f32>, Vec<f32>) = hg.iter().copied().unzip();
        same_f32(&g, &hg1, &format!("{w}: gradients"));
        same_f32(&h, &hh1, &format!("{w}: hessians"));
    }
    for f in 0..nfold {
        check_model(&res.cv[f], &dir.join(format!("cv{}_model.json", f + 1)), &format!("{what}: harness cv{}", f + 1));
    }
    check_model(&res.final_model, &dir.join("final_model.json"), &format!("{what}: harness final"));
    let hp = npy(dir, "predictions").f64s();
    same_f64(&res.predictions, &hp, &format!("{what}: harness predictions"));
}

/// The training calls of one run, reproducing xgboost's sums at `threads` threads on `jobs` threads of
/// the port's own; returns the number checked.
fn check_run(run: &Path, threads: usize, jobs: usize) -> usize {
    let stages = run.join("stages");
    let sc: Json = Json::parse(&std::fs::read_to_string(stages.join("stages.json")).unwrap()).unwrap().get("scalars").unwrap().clone();
    let pa = npy(&stages, "q6_preds");
    let (n, m) = (pa.nrow(), pa.ncol());
    let preds = pa.f64s();
    let params = XgbParams::scdblfinder(threads);
    let mut done = 0;
    for k in 1..=3 {
        let what = format!("{} call {k} ({threads} threads, {jobs} jobs)", run.display());
        let s = sc.get(&format!("q6_train{k}")).unwrap_or_else(|| panic!("{what}: no scalars"));
        let excluded = ints(&npy(&stages, &format!("q6_train{k}_excluded")));
        let mut drop = vec![false; n];
        for &w in &excluded {
            drop[w] = true;
        }
        let train_rows: Vec<usize> = (0..n).filter(|&i| !drop[i]).collect();
        let labels: Vec<f64> = ints(&npy(&stages, &format!("q6_train{k}_labels"))).into_iter().map(|v| v as f64).collect();
        let trained = matches!(s.get("trained"), Some(Json::Bool(true)));
        if !trained {
            // preds[-integer(0), ]: no rows, an error before any draw
            assert!(excluded.is_empty() && labels.is_empty(), "{what}: untrained call with rows");
            let mut rng = RRng::from_random_seed(&rng_at(&stages, &format!("xgbtrain{k}.entry")).unwrap()).unwrap();
            let before = rng.random_seed();
            let r = xgbtrain(&preds, n, m, &[], &[], &mut rng, &params, None, false, jobs);
            assert!(r.is_err(), "{what}: training on no rows must fail");
            assert_eq!(rng.random_seed(), before, "{what}: no draws");
            assert_eq!(Some(before), rng_at(&stages, &format!("xgbtrain{k}.exit")), "{what}: R drew nothing either");
            done += 1;
            continue;
        }
        assert_eq!(train_rows.len(), labels.len(), "{what}: training rows");
        // the folds, from R's stream
        let folds_r = ints(&npy(&stages, &format!("q6_train{k}_folds")));
        let sizes = ints(&npy(&stages, &format!("q6_train{k}_fold_sizes")));
        let mut folds: Vec<Vec<usize>> = Vec::new();
        let mut off = 0;
        for &z in &sizes {
            folds.push(folds_r[off..off + z].to_vec());
            off += z;
        }
        let mut rng = RRng::from_random_seed(&rng_at(&stages, &format!("xgbtrain{k}.folds.entry")).unwrap()).unwrap();
        let mine = cv_folds(&labels, 5, &mut rng).unwrap();
        assert_eq!(mine, folds, "{what}: folds");
        assert_eq!(Some(rng.random_seed()), rng_at(&stages, &format!("xgbtrain{k}.folds.exit")), "{what}: .Random.seed after the folds");
        // teacher-forced on R's folds
        let res = xgbtrain(&preds, n, m, &train_rows, &labels, &mut rng, &params, Some(&folds), true, jobs).unwrap_or_else(|e| panic!("{what}: {e}"));
        let harness = run.join(if threads == 1 { "harness" } else { "harness-c8" }).join(format!("call{k}"));
        if threads == 1 {
            let num = |key: &str| s.get(key).and_then(|v| v.as_f64()).unwrap_or_else(|| panic!("{what}: {key}")) as usize;
            assert_eq!(res.eval.len(), num("cv_niter"), "{what}: rounds run");
            assert_eq!(res.best, num("best"), "{what}: best");
            assert_eq!(res.nrounds, num("nrounds"), "{what}: nrounds");
            // R's parsed evaluations and log
            let ev = std::fs::read_to_string(stages.join(format!("q6_train{k}_cv_eval.tsv"))).unwrap();
            let mut it = ev.lines().skip(1);
            for (r, msgs) in res.eval.iter().enumerate() {
                for (f, msg) in msgs.iter().enumerate() {
                    let vals: Vec<&str> = msg.split('\t').skip(1).collect();
                    for v in vals {
                        let line = it.next().unwrap();
                        let c: Vec<&str> = line.split('\t').collect();
                        let (name, val) = v.split_once(':').unwrap();
                        assert_eq!((c[0], c[1], c[2]), ((r + 1).to_string().as_str(), (f + 1).to_string().as_str(), name), "{what}: eval row");
                        let rv: f64 = c[3].parse().unwrap();
                        assert_eq!(rcompat::as_numeric(val).to_bits(), rv.to_bits(), "{what}: round {} fold {} {name}", r + 1, f + 1);
                    }
                }
            }
            let lg = std::fs::read_to_string(stages.join(format!("q6_train{k}_cv_log.tsv"))).unwrap();
            let rlog: Vec<Vec<f64>> = lg.lines().skip(1).map(|l| l.split('\t').skip(1).map(|v| v.parse().unwrap()).collect()).collect();
            assert_eq!(rlog.len(), res.log.len(), "{what}: log rows");
            for (i, (a, b)) in res.log.iter().zip(&rlog).enumerate() {
                same_f64(a, b, &format!("{what}: log row {}", i + 1));
            }
            for f in 0..5 {
                check_model(&res.cv[f], &stages.join(format!("q6_train{k}_cv{}_model.json", f + 1)), &format!("{what}: cv{}", f + 1));
            }
            check_model(&res.final_model, &stages.join(format!("q6_train{k}_final_model.json")), &format!("{what}: final"));
            let score = npy(&stages, &format!("q7_threshold{}_score", k + 1)).f64s();
            same_f64(&res.predictions, &score, &format!("{what}: predictions"));
        }
        if harness.exists() {
            check_harness(&res, &harness, 5, &what);
        } else {
            assert!(threads == 1, "{what}: no 8-thread replay");
        }
        done += 1;
    }
    done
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
fn q6_tier_t() {
    if !root().join("data/scdblfinder").exists() {
        eprintln!("data/scdblfinder absent: skipped");
        return;
    }
    // the port's own threads change nothing: on one, and on 8 (the five folds at once, the split search
    // by feature)
    let mut n = 0;
    for run in runs(&TIER_T, &["instrumented", "sct_instrumented"]) {
        for jobs in [1, 8] {
            n += check_run(&run, 1, jobs);
        }
        eprintln!("ok {}", run.display());
    }
    assert_eq!(n, 120, "expected 60 training calls (5 objects x 2 routes x 2 profiles x 3), at 1 and 8 jobs");
}

/// xgboost's reductions at 8 threads, against R's 8-CPU replays (RNA route, tier T).
#[test]
fn q6_tier_t_threads8() {
    if !root().join("data/scdblfinder").exists() {
        eprintln!("data/scdblfinder absent: skipped");
        return;
    }
    let mut n = 0;
    for run in runs(&TIER_T, &["instrumented"]) {
        // 3 jobs: fewer than the folds
        n += check_run(&run, 8, 3);
        eprintln!("ok {}", run.display());
    }
    assert_eq!(n, 30, "expected 30 training calls (5 objects x 2 profiles x 3)");
}

/// Tier P, RNA route, both profiles, at 1 and 8 threads: large, so ignored by default and run on a
/// compute node (validation/slurm/m20_tier_p.sbatch). xgboost's 1 thread on 1 and 8 jobs, its 8 on 8.
#[test]
#[ignore]
fn q6_tier_p() {
    let (mut n1, mut n8) = (0, 0);
    for run in runs(&TIER_P, &["instrumented"]) {
        n1 += check_run(&run, 1, 1);
        n1 += check_run(&run, 1, 8);
        n8 += check_run(&run, 8, 8);
        eprintln!("ok {}", run.display());
    }
    assert_eq!((n1, n8), (60, 30), "expected 30 training calls (5 objects x 2 profiles x 3), at 1 thread (1 and 8 jobs) and 8");
}
