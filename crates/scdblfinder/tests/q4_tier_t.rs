//! Stage Q4 (docs/PLAN.md D5) on the five tier-T objects, teacher-forced from M18's instrumented
//! runs (`data/scdblfinder/<object>/runs/instrumented-<profile>-c1/stages/`): `e` is rebuilt from
//! the input counts, R's selected rows (Q1) and R's artificial doublets (Q2), the generator from
//! R's `.Random.seed` at irlba's entry; then `.defaultProcessing` is compared bitwise with R's
//! normalised values, centre, irlba's `d`, `u`, `v`, `iter` and `mprod`, the PCs, and the
//! `.Random.seed` at irlba's exit.
//!
//! irlba's dense products are OpenBLAS calls, so the comparison uses the run made under the kernel
//! in use (`portable`: Haswell, env.sh's default; `production`: SapphireRapids), and is skipped,
//! with a message, when `data/` holds no such run.

use rcompat::RRng;
use scdblfinder::processing::default_processing;
use scio::{CscMatrix, Json, Npy};
use std::path::{Path, PathBuf};

const OBJECTS: [&str; 5] = ["soupx_tenx_test", "soupx_emptydrops_test", "decontx_raw_tenx_test", "decontx_raw_emptydrops_test", "cellbender_fromraw_test"];

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

/// The instrumented run of `object` made under the OpenBLAS kernel in use, if any.
fn run_dir(object: &str, core: &str) -> Option<PathBuf> {
    ["portable", "production"].iter().map(|p| data().join(format!("scdblfinder/{object}/runs/instrumented-{p}-c1"))).find(|d| rcompat::blas::fixture_kernel(d).as_deref() == Some(core) && d.join("stages/q4_pca.npy").exists())
}

fn npy(p: &Path) -> Npy {
    Npy::read(p).unwrap_or_else(|e| panic!("{}: {e:?}", p.display()))
}

fn i32s(p: &Path) -> Vec<i32> {
    let a = npy(p);
    (0..a.nrow()).map(|r| a.get_i32(r, 0)).collect()
}

/// R's `x[rows, ]` for a `dgCMatrix` with rows in any order: row `rows[k]` becomes row `k`, each
/// column's kept entries sorted by their new row, explicit zeros kept.
fn subset_rows(x: &CscMatrix, rows: &[usize]) -> CscMatrix {
    let mut map = vec![u32::MAX; x.nrow];
    for (k, &r) in rows.iter().enumerate() {
        map[r] = k as u32;
    }
    let mut out = CscMatrix { nrow: rows.len(), ncol: x.ncol, p: vec![0], i: Vec::new(), x: Vec::new() };
    for j in 0..x.ncol {
        let (ri, v) = x.col(j);
        let mut col: Vec<(u32, f64)> = ri.iter().zip(v).filter(|(r, _)| map[**r as usize] != u32::MAX).map(|(r, v)| (map[*r as usize], *v)).collect();
        col.sort_by_key(|e| e.0);
        for (r, v) in col {
            out.i.push(r);
            out.x.push(v);
        }
        out.p.push(out.i.len());
    }
    out
}

/// The row of `rng.npy` labelled `label` in `rng.tsv`.
fn rng_state(stages: &Path, label: &str) -> Vec<i32> {
    let tsv = std::fs::read_to_string(stages.join("rng.tsv")).unwrap();
    let row: usize = tsv.lines().skip(1).find_map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        (f[1] == label).then(|| f[0].parse().unwrap())
    }).unwrap_or_else(|| panic!("rng.tsv: no {label}"));
    let a = npy(&stages.join("rng.npy"));
    (0..a.ncol()).map(|c| a.get_i32(row, c)).collect()
}

/// Number of elements whose bits differ, and the largest absolute difference.
fn differ(ours: &[f64], theirs: &[f64]) -> (usize, f64) {
    assert_eq!(ours.len(), theirs.len(), "lengths differ");
    let n = ours.iter().zip(theirs).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
    let m = ours.iter().zip(theirs).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    (n, m)
}

/// An `n x k` array as column-major doubles.
fn matrix(p: &Path, n: usize, k: usize) -> Vec<f64> {
    let a = npy(p);
    assert_eq!((a.nrow(), a.ncol()), (n, k), "{}: shape", p.display());
    a.block_f64(0, n)
}

fn check_object(object: &str, run: &Path) -> Vec<String> {
    let st = run.join("stages");
    let json = Json::parse(&std::fs::read_to_string(st.join("stages.json")).unwrap()).unwrap();
    let q4 = json.get("scalars").and_then(|s| s.get("q4")).expect("stages.json: scalars.q4");
    let scalar = |k: &str| q4.get(k).and_then(|v| v.as_f64()).unwrap_or_else(|| panic!("q4.{k}"));

    // e = cbind(input[selected rows, ], doublets)
    let counts = scio::Counts::read(&data().join(format!("doubletfinder/{object}/input"))).unwrap();
    let sel: Vec<usize> = i32s(&st.join("q1_selected_rows.npy")).iter().map(|&r| r as usize).collect();
    let real = subset_rows(&counts.matrix, &sel);
    let dp: Vec<usize> = i32s(&st.join("q2_doublets_p.npy")).iter().map(|&v| v as usize).collect();
    let di: Vec<u32> = i32s(&st.join("q2_doublets_i.npy")).iter().map(|&v| v as u32).collect();
    let dx = npy(&st.join("q2_doublets_x.npy")).f64s();
    let dbl = CscMatrix { nrow: sel.len(), ncol: dp.len() - 1, p: dp, i: di, x: dx };
    dbl.validate().unwrap();
    let e = real.cbind(&dbl);
    assert_eq!(e.nnz(), scalar("e_nnz") as usize, "{object}: nnz(e)");

    let mut rng = RRng::from_random_seed(&rng_state(&st, "irlba.entry")).unwrap();
    let r = default_processing(&e, 20, &mut rng, 1).unwrap();
    let (n, f) = (e.ncol, e.nrow);
    assert_eq!(scalar("irlba_work") as usize, 27);
    assert_eq!(q4.get("doNorm"), Some(&Json::Bool(r.do_norm)), "{object}: doNorm");
    assert!(r.norm_warning.is_none());

    let mut bad = Vec::new();
    let mut cmp = |what: &str, ours: &[f64], theirs: &[f64]| {
        let (k, m) = differ(ours, theirs);
        eprintln!("{object}: {what}: {k} of {} differ (max abs {m:e})", ours.len());
        if k > 0 {
            bad.push(format!("{object} {what}: {k} of {} differ, max abs {m:e}", ours.len()));
        }
    };
    cmp("normalised e@x", &r.e.x, &npy(&st.join("q4_e_x.npy")).f64s());
    cmp("centre", &r.center, &npy(&st.join("q4_center.npy")).f64s());
    cmp("irlba d", &r.irlba.d, &npy(&st.join("q4_irlba_d.npy")).f64s());
    cmp("irlba u", &r.irlba.u, &matrix(&st.join("q4_irlba_u.npy"), n, 20));
    cmp("irlba v", &r.irlba.v, &matrix(&st.join("q4_irlba_v.npy"), f, 20));
    cmp("PCs", &r.pca, &matrix(&st.join("q4_pca.npy"), n, 20));
    if r.irlba.iter != scalar("irlba_iter") as usize || r.irlba.mprod != scalar("irlba_mprod") as usize {
        bad.push(format!("{object}: iter/mprod {}/{} vs R's {}/{}", r.irlba.iter, r.irlba.mprod, scalar("irlba_iter"), scalar("irlba_mprod")));
    }
    assert_eq!(r.rng_irlba_entry, rng_state(&st, "irlba.entry"));
    if rng.random_seed() != rng_state(&st, "irlba.exit") {
        bad.push(format!("{object}: .Random.seed after irlba differs"));
    }
    // split products (e has more stored entries than the split threshold) give the same bits
    let mut rng3 = RRng::from_random_seed(&rng_state(&st, "irlba.entry")).unwrap();
    let r3 = default_processing(&e, 20, &mut rng3, 3).unwrap();
    if differ(&r3.pca, &r.pca).0 > 0 || differ(&r3.irlba.v, &r.irlba.v).0 > 0 || r3.irlba.mprod != r.irlba.mprod {
        bad.push(format!("{object}: 3 threads differ from 1"));
    }
    bad
}

#[test]
fn q4_tier_t_is_exact() {
    let core = rcompat::blas::corename();
    let mut bad = Vec::new();
    let mut ran = 0;
    for object in OBJECTS {
        let Some(run) = run_dir(object, &core) else {
            eprintln!("skipped {object}: no instrumented run under OpenBLAS kernel {core} in data/scdblfinder (data/ absent, or another kernel)");
            continue;
        };
        if !data().join(format!("doubletfinder/{object}/input")).exists() {
            eprintln!("skipped {object}: data/doubletfinder/{object}/input absent");
            continue;
        }
        bad.extend(check_object(object, &run));
        ran += 1;
    }
    eprintln!("Q4: {ran} of {} objects checked under kernel {core}", OBJECTS.len());
    assert!(bad.is_empty(), "Q4 differs from R:\n{}", bad.join("\n"));
}
