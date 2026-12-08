//! Q1-Q5 chained (docs/PLAN.md D5; milestones M20, M21; Q4 teacher-forced: q4_tier_t.rs) on tier T (and, ignored by default, tier P) against M18's instrumented runs (both routes, both
//! profiles: Q1-Q3 use no BLAS, so every run must match; Q4, the PCA, only the runs of the OpenBLAS kernel in
//! use, A5b), from `data/scdblfinder/<object>/runs/`:
//! each stage teacher-forced on R's own input to it, and chained from the export. Skips when data/
//! is absent. Every comparison is exact (bitwise for doubles).
//!
//! RNA route (`instrumented-*`): the input is the export of the RNA counts (`data/doubletfinder/<object>/input`).
//! SCT route (`sct_instrumented-*`): the input is the counts R handed scDblFinder (`stages/q0_input`).

use rcompat::poisson::RPois;
use rcompat::rng::RRng;
use scdblfinder::{cxds, doublets, features, knn, processing};
use scio::json::Json;
use scio::npy::Npy;
use scio::sparse::CscMatrix;
use std::path::{Path, PathBuf};

const OBJECTS: [&str; 5] =
    ["soupx_tenx_test", "soupx_emptydrops_test", "decontx_raw_tenx_test", "decontx_raw_emptydrops_test", "cellbender_fromraw_test"];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn npy(dir: &Path, name: &str) -> Npy {
    Npy::read(&dir.join(format!("{name}.npy"))).unwrap_or_else(|e| panic!("{}/{name}.npy: {e:?}", dir.display()))
}

fn i32s(a: &Npy) -> Vec<i32> {
    let (r, c) = (a.nrow(), a.ncol());
    let mut v = Vec::with_capacity(r * c);
    for i in 0..r {
        for j in 0..c {
            v.push(a.get_i32(i, j));
        }
    }
    v
}

fn f64s(a: &Npy) -> Vec<f64> {
    a.f64s()
}

fn usizes(a: &Npy) -> Vec<usize> {
    i32s(a).into_iter().map(|v| v as usize).collect()
}

fn same(a: &[f64], b: &[f64], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}: length");
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(x.to_bits() == y.to_bits(), "{what}[{k}]: got {x:e}, R {y:e}");
    }
}

fn sha_f64(x: &[f64]) -> String {
    let b: Vec<u8> = x.iter().flat_map(|v| v.to_le_bytes()).collect();
    scio::sha256::hex(&b)
}

fn sha_i32(x: impl Iterator<Item = i32>) -> String {
    let b: Vec<u8> = x.flat_map(|v| v.to_le_bytes()).collect();
    scio::sha256::hex(&b)
}

fn rng_at(stages: &Path, label: &str) -> Vec<i32> {
    let labels = std::fs::read_to_string(stages.join("rng.tsv")).unwrap();
    let row = labels
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[1] == label)
        .unwrap_or_else(|| panic!("no checkpoint {label}"))[0]
        .parse::<usize>()
        .unwrap();
    let a = npy(stages, "rng");
    (0..a.ncol()).map(|j| a.get_i32(row, j)).collect()
}

fn scalars(stages: &Path) -> Json {
    let t = std::fs::read_to_string(stages.join("stages.json")).unwrap();
    Json::parse(&t).unwrap().get("scalars").unwrap().clone()
}

fn s_str(j: &Json, stage: &str, key: &str) -> String {
    let v = j.get(stage).and_then(|s| s.get(key)).unwrap_or_else(|| panic!("{stage}.{key}"));
    match v {
        Json::Bool(b) => b.to_string(),
        _ => v.as_str().map(str::to_string).unwrap_or_else(|| format!("{}", v.as_f64().unwrap())),
    }
}

fn runs(obj: &str) -> Vec<(PathBuf, CscMatrix)> {
    let base = root().join("data/scdblfinder").join(obj).join("runs");
    let mut out = Vec::new();
    let Ok(rd) = std::fs::read_dir(&base) else { return out };
    let mut names: Vec<String> = rd.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).collect();
    names.sort();
    for n in names {
        if n.contains(".partial") || !n.ends_with("-c1") {
            continue;
        }
        let stages = base.join(&n).join("stages");
        let input = if n.starts_with("instrumented-") {
            root().join("data/doubletfinder").join(obj).join("input")
        } else if n.starts_with("sct_instrumented-") {
            stages.join("q0_input")
        } else {
            continue;
        };
        if !stages.join("rng.npy").exists() {
            continue;
        }
        let m = scio::counts::Counts::read(&input).unwrap().matrix;
        out.push((stages, m));
    }
    out
}

/// Q5 (M21) against R's dumps: the neighbours, the distances (after the replacement of zeros) and
/// `.evaluateKNN`'s table, from the PCs given (`n x 20`, column-major).
fn check_q5(stages: &Path, pca: &[f64], n: usize, ks: &[usize], is_doublet: &[bool], threads: usize, what: &str) {
    let k = knn::evaluate_knn(pca, n, 20, is_doublet, ks, threads).unwrap();
    let ir = usizes(&npy(stages, "q5_knn_index"));
    assert_eq!(k.index, ir, "{what}: knn index");
    let dr = npy(stages, "q5_knn_distance");
    let mut dcol = vec![0.0; n * k.kmax];
    for j in 0..k.kmax {
        for i in 0..n {
            dcol[i + j * n] = dr.get(i, j);
        }
    }
    same(&k.distance, &dcol, &format!("{what}: knn distance"));
    let t = std::fs::read_to_string(stages.join("q5_table.tsv")).unwrap();
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), n, "{what}: table rows");
    let col = |name: &str| -> Vec<f64> {
        let j = head.iter().position(|h| *h == name).unwrap_or_else(|| panic!("{what}: no column {name}"));
        rows.iter().map(|r| if r[j] == "NaN" || r[j] == "NA" { f64::NAN } else { r[j].parse::<f64>().unwrap() }).collect()
    };
    let same_nan = |a: &[f64], b: &[f64], name: &str| {
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            assert!(x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()), "{what}: {name}[{i}]: got {x:e}, R {y:e}");
        }
    };
    same_nan(&k.weighted, &col("weighted"), "weighted");
    same_nan(&k.distance_to_nearest, &col("distanceToNearest"), "distanceToNearest");
    same_nan(&k.distance_to_nearest_doublet, &col("distanceToNearestDoublet"), "distanceToNearestDoublet");
    same_nan(&k.distance_to_nearest_real, &col("distanceToNearestReal"), "distanceToNearestReal");
    let nc: Vec<f64> = k.nearest_class.iter().map(|&v| v as f64).collect();
    same_nan(&nc, &col("nearestClass"), "nearestClass");
    for (kk, r) in &k.ratios {
        same_nan(r, &col(&format!("ratio.k{kk}")), &format!("ratio.k{kk}"));
    }
}

fn check_run(stages: &Path, counts: &CscMatrix) -> usize {
    let sc = scalars(stages);
    let what = stages.display().to_string();
    // Q1
    features::check_input(counts).unwrap();
    let ks = features::default_knn_ks(counts.ncol);
    let ks_r: Vec<usize> = match sc.get("q1").unwrap().get("ks").unwrap() {
        Json::Vector(v) => v.iter().map(|x| x.as_f64().unwrap() as usize).collect(),
        x => vec![x.as_f64().unwrap() as usize],
    };
    assert_eq!(ks, ks_r, "{what}: ks");
    let sel = features::select_features(counts, features::NFEATURES);
    // R calls selFeatures (and dumps its rows) only with more than nfeatures rows
    let sel_r = if stages.join("q1_selected_rows.npy").exists() {
        usizes(&npy(stages, "q1_selected_rows"))
    } else {
        assert!(counts.nrow <= features::NFEATURES, "{what}: no q1_selected_rows");
        (0..counts.nrow).collect()
    };
    assert_eq!(sel, sel_r, "{what}: selected rows");
    let x = features::subset_rows(counts, &sel);

    // Q2, from R's state at getArtificialDoublets' entry, with rpois' state of a fresh process
    let mut rng = RRng::from_random_seed(&rng_at(stages, "getArtificialDoublets.entry")).unwrap();
    let mut pois = RPois::new();
    let n_ad = doublets::n_artificial(counts.ncol);
    let ad = doublets::get_artificial_doublets(&x, n_ad, &mut rng, &mut pois).unwrap();
    same(&ad.libsizes, &f64s(&npy(stages, "q2_libsizes")), &format!("{what}: q2 libsizes"));
    assert_eq!(ad.parents, usizes(&npy(stages, "q2_parents")), "{what}: parents");
    let pr = npy(stages, "q2_pairs");
    let pairs_r: Vec<(usize, usize)> = (0..pr.nrow()).map(|r| (pr.get_i32(r, 0) as usize, pr.get_i32(r, 1) as usize)).collect();
    assert_eq!(ad.pairs, pairs_r, "{what}: pairs");
    assert_eq!(ad.halved, usizes(&npy(stages, "q2_halved")), "{what}: halved");
    assert_eq!(ad.prepois.nnz().to_string(), s_str(&sc, "q2", "prepois_nnz"), "{what}: prepois nnz");
    assert_eq!(sha_f64(&ad.prepois.x), s_str(&sc, "q2", "prepois_x_sha256"), "{what}: prepois values");
    let d = &ad.counts;
    assert_eq!(sha_i32(d.i.iter().map(|&v| v as i32)), s_str(&sc, "q2", "doublets_i_sha256"), "{what}: doublets i");
    assert_eq!(sha_i32(d.p.iter().map(|&v| v as i32)), s_str(&sc, "q2", "doublets_p_sha256"), "{what}: doublets p");
    assert_eq!(sha_f64(&d.x), s_str(&sc, "q2", "doublets_x_sha256"), "{what}: doublets x");
    assert_eq!(rng.random_seed(), rng_at(stages, "getArtificialDoublets.exit"), "{what}: .Random.seed after Q2");

    // Q3, chained (R's doublets are the same, as just checked)
    let e = cxds::bind_e(&x, d);
    assert_eq!(sha_f64(&e.x), s_str(&sc, "q3", "e_x_sha256"), "{what}: e x");
    assert_eq!(sha_i32(e.i.iter().map(|&v| v as i32)), s_str(&sc, "q3", "e_i_sha256"), "{what}: e i");
    assert_eq!(sha_i32(e.p.iter().map(|&v| v as i32)), s_str(&sc, "q3", "e_p_sha256"), "{what}: e p");
    let which: Vec<usize> = (x.ncol..e.ncol).collect();
    let c = cxds::cxds2(&e, &which);
    assert_eq!(format!("{}", c.bin_thresh), s_str(&sc, "q3", "binThresh"), "{what}: binThresh");
    if stages.join("q3_cxds_hvg.npy").exists() {
        assert_eq!(c.hvg, usizes(&npy(stages, "q3_cxds_hvg")), "{what}: hvg");
    } else {
        // more than half of e stored: the density branch keeps ntop rows, so R makes no hvg
        assert!(c.p_nonzero > 0.5 && c.density_rows.len() == cxds::NTOP, "{what}: no q3_cxds_hvg");
        assert_eq!(s_str(&sc, "q3", "pNonZero_scalar"), "per-row", "{what}: density branch");
        assert_eq!(c.hvg, (0..cxds::NTOP).collect::<Vec<_>>(), "{what}: hvg");
    }
    same(&c.ps, &f64s(&npy(stages, "q3_cxds_ps")), &format!("{what}: ps"));
    let col_major = |a: &Npy| -> Vec<f64> {
        let n = a.nrow();
        let mut v = vec![0.0; n * a.ncol()];
        for j in 0..a.ncol() {
            for i in 0..n {
                v[i + j * n] = a.get(i, j);
            }
        }
        v
    };
    same(&c.obs, &col_major(&npy(stages, "q3_cxds_obs")), &format!("{what}: obs"));
    same(&c.s, &col_major(&npy(stages, "q3_cxds_S")), &format!("{what}: S"));
    same(&c.score, &f64s(&npy(stages, "q3_cxds_score")), &format!("{what}: cxds score"));
    // the sizes, against the training features R built from them (q6_preds: lsizes, nfeatures, nAbove2)
    let sz = cxds::sizes(&e);
    let cols = std::fs::read_to_string(stages.join("q6_preds_columns.txt")).unwrap();
    let cols: Vec<&str> = cols.lines().collect();
    let preds = npy(stages, "q6_preds");
    for (name, v) in [("lsizes", &sz.lsizes), ("nfeatures", &sz.nfeatures), ("nAbove2", &sz.n_above2)] {
        let j = cols.iter().position(|c| *c == name).unwrap_or_else(|| panic!("no column {name}"));
        let r: Vec<f64> = (0..preds.nrow()).map(|i| preds.get(i, j)).collect();
        same(v, &r, &format!("{what}: {name}"));
    }

    // Q5 teacher-forced on R's own PCs: no BLAS, so on every run whatever the kernel
    let n_all = e.ncol;
    let is_doublet: Vec<bool> = (0..n_all).map(|j| j >= x.ncol).collect();
    let pr_r = npy(stages, "q4_pca");
    check_q5(stages, &col_major(&pr_r), n_all, &ks, &is_doublet, 1, &format!("{what} (R's PCs)"));

    // Q4, chained from Q2's RNG state (bpstart draws nothing), under the run's own kernel only
    let summary = Json::parse(&std::fs::read_to_string(stages.join("../summary.json")).unwrap()).unwrap();
    let run_core = summary.get("run").and_then(|r| r.get("fingerprint")).and_then(|f| f.get("openblas_corename"))
        .and_then(|c| c.as_str()).unwrap().to_string();
    if run_core != rcompat::blas::corename() {
        return 1;
    }
    assert_eq!(rng.random_seed(), rng_at(stages, "irlba.entry"), "{what}: .Random.seed at irlba's entry");
    let pr = processing::default_processing(&e, 20, &mut rng, 1).unwrap();
    assert_eq!(format!("{}", pr.do_norm).to_uppercase(), s_str(&sc, "q4", "doNorm").to_uppercase(), "{what}: doNorm");
    assert_eq!(sha_f64(&pr.e.x), s_str(&sc, "q4", "e_x_sha256"), "{what}: e as given to the PCA");
    same(&pr.center, &f64s(&npy(stages, "q4_center")), &format!("{what}: centre"));
    same(&pr.irlba.d, &f64s(&npy(stages, "q4_irlba_d")), &format!("{what}: d"));
    same(&pr.irlba.u, &col_major(&npy(stages, "q4_irlba_u")), &format!("{what}: u"));
    same(&pr.irlba.v, &col_major(&npy(stages, "q4_irlba_v")), &format!("{what}: v"));
    same(&pr.pca, &col_major(&npy(stages, "q4_pca")), &format!("{what}: PCs"));
    assert_eq!(pr.irlba.iter.to_string(), s_str(&sc, "q4", "irlba_iter"), "{what}: iter");
    assert_eq!(pr.irlba.mprod.to_string(), s_str(&sc, "q4", "irlba_mprod"), "{what}: mprod");
    assert_eq!(rng.random_seed(), rng_at(stages, "irlba.exit"), "{what}: .Random.seed after irlba");
    // Q5 chained on the port's own PCs, at 3 threads (the result does not depend on it)
    check_q5(stages, &pr.pca, n_all, &ks, &is_doublet, 3, &format!("{what} (chained)"));
    eprintln!("   Q4, Q5 chained too ({run_core})");
    2
}

#[test]
fn q1_q3_tier_t() {
    if !root().join("data/scdblfinder").exists() {
        eprintln!("data/scdblfinder absent: skipped");
        return;
    }
    let mut n = 0;
    for obj in OBJECTS {
        for (stages, counts) in runs(obj) {
            n += check_run(&stages, &counts);
            eprintln!("ok {}", stages.display());
        }
    }
    assert_eq!(n, 30, "expected 20 runs (5 objects x 2 routes x 2 profiles), Q4 on the 10 of this kernel");
}

/// Tier P (the five objects of D4), RNA route, both profiles: large, so ignored by default and run on
/// a compute node (validation/slurm/m20_tier_p.sbatch: `cargo test --release -- --ignored`). On the
/// light-level objects (sscovelli, ghirsutum2) the doublets are checked by R's digests, as on tier T.
#[test]
#[ignore]
fn q1_q3_tier_p() {
    let objects = ["soupx_tenx_SRR18256555", "soupx_tenx_10xmousebrain", "soupx_emptydrops_4500871lane",
                   "soupx_emptydrops_sscovelli", "cellbender_fromraw_ghirsutum2"];
    let mut n = 0;
    for obj in objects {
        for (stages, counts) in runs(obj) {
            n += check_run(&stages, &counts);
            eprintln!("ok {}", stages.display());
        }
    }
    assert_eq!(n, 15, "expected 10 runs (5 objects x 2 profiles), Q4 on the 5 of this kernel");
}
