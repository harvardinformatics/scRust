//! X4, decontX's UMAP stage by stage (docs/PLAN.md F5; milestone M37), against M33's instrumented runs with `z`
//! given (`data/decontx/<run>/runs/instrumented-portable-c1/stages/`, the portable profile): each stage from R's
//! own input (teacher-forced), bit for bit. The stages through BLAS (the PCA) run only under the dumps' kernel
//! (Haswell). The data are not committed; without them the test is skipped. `SCRUST_UMAP_RUNS` (`all`, or run
//! names) widens it beyond tier T.

use decontx::umap::{graph, nn, pca, sgd, spectral, topgenes};
use rcompat::rng::RRng;
use scio::{Counts, Json};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Npy {
    descr: String,
    fortran: bool,
    shape: Vec<usize>,
    data: Vec<u8>,
}

fn npy(path: &Path) -> Npy {
    let b = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let (hlen, start) = if b[6] == 1 { (u16::from_le_bytes([b[8], b[9]]) as usize, 10) } else { (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12) };
    let h = std::str::from_utf8(&b[start..start + hlen]).unwrap();
    let field = |k: &str| {
        let i = h.find(k).unwrap() + k.len();
        h[i..].trim_start().to_string()
    };
    let d = field("'descr':");
    let descr = d[1..].split('\'').next().unwrap().to_string();
    let fortran = field("'fortran_order':").starts_with("True");
    let s = field("'shape':");
    let shape = s[1..s.find(')').unwrap()].split(',').filter_map(|t| t.trim().parse().ok()).collect();
    Npy { descr, fortran, shape, data: b[start + hlen..].to_vec() }
}

fn i32s(n: &Npy) -> Vec<i32> {
    assert_eq!(n.descr, "<i4");
    n.data.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())).collect()
}

/// Neighbour indices: integers from FNN, doubles from Annoy (`item + 1` in R).
fn indices(n: &Npy) -> Vec<i32> {
    if n.descr == "<f8" {
        f64s(n).iter().map(|&v| v as i32).collect()
    } else {
        i32s(n)
    }
}

fn f64s(n: &Npy) -> Vec<f64> {
    assert_eq!(n.descr, "<f8");
    n.data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
}

fn assert_bits(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    let nd = got.iter().zip(want).filter(|(g, w)| g.to_bits() != w.to_bits()).count();
    if let Some(i) = got.iter().zip(want).position(|(g, w)| g.to_bits() != w.to_bits()) {
        let maxd = got.iter().zip(want).map(|(g, w)| (g - w).abs()).fold(0.0, f64::max);
        panic!("{what}: {nd} of {} differ, first [{i}]: got {:e}, want {:e}; max |diff| {maxd:e}", got.len(), got[i], want[i]);
    }
}

/// The cells and the counts, as decontx.R builds them (the filtered matrix's columns with a base label).
fn cells(run: &Path) -> Counts {
    let info = Json::parse(&scio::tenx::read_text(run.join("summary.json")).unwrap()).unwrap();
    let filtered = Counts::read(Path::new(info.get("run").unwrap().get("filtered").unwrap().as_str().unwrap())).unwrap();
    let t = scio::tenx::read_text(run.parent().unwrap().parent().unwrap().join("export/base/labels.tsv")).unwrap();
    let base: HashMap<&str, &str> = t.lines().skip(1).map(|l| l.split_once('\t').unwrap()).collect();
    let keep: Vec<bool> = filtered.barcodes.iter().map(|b| base.contains_key(b.as_str())).collect();
    filtered.keep_cells(&keep)
}

fn check_run(run: &Path) {
    let name = run.parent().unwrap().parent().unwrap().file_name().unwrap().to_string_lossy().to_string();
    let st = run.join("stages");
    let c = cells(run);
    // logNormCounts
    let sf = scdblfinder::processing::library_size_factors(&c.matrix);
    let lc = scdblfinder::processing::normalize_counts(&c.matrix, &sf).unwrap();
    // U0
    let t0 = std::time::Instant::now();
    let rv = topgenes::delayed_row_vars(&lc);
    assert_bits(&rv, &f64s(&npy(&st.join("u0_rowvars.npy"))), &format!("{name}: rowVars"));
    let top = topgenes::top_rows(&rv, 5000);
    let want: Vec<i32> = i32s(&npy(&st.join("u0_top.npy")));
    assert_eq!(top.iter().map(|&r| r as i32 + 1).collect::<Vec<_>>(), want, "{name}: the top genes");
    eprintln!("{name}: U0 holds ({} genes, {} cells, {:.1} s)", lc.nrow, lc.ncol, t0.elapsed().as_secs_f64());
    // U2, teacher-forced on R's PCA scores (no BLAS)
    let rp = npy(&st.join("u1_pca.npy"));
    let (pn, pd) = (rp.shape[0], rp.shape[1]);
    let rscores = f64s(&rp);
    let t2 = std::time::Instant::now();
    let got = nn::find_nn(&rscores, pn, pd, 15, 4).unwrap();
    let want_idx = indices(&npy(&st.join("u2_nn_idx.npy")));
    let nd = got.idx.iter().zip(&want_idx).filter(|(a, b)| a != b).count();
    assert_eq!(nd, 0, "{name}: {nd} neighbour indices differ ({})", got.method);
    assert_bits(&got.dist, &f64s(&npy(&st.join("u2_nn_dist.npy"))), &format!("{name}: neighbour distances ({})", got.method));
    eprintln!("{name}: U2 holds ({}, {:.1} s)", got.method, t2.elapsed().as_secs_f64());
    // U3, teacher-forced on R's neighbours; the pruning and the epochs per sample
    let ridx = indices(&npy(&st.join("u2_nn_idx.npy")));
    let rdist = f64s(&npy(&st.join("u2_nn_dist.npy")));
    let (v, _) = graph::fuzzy_simplicial_set(&ridx, &rdist, pn, 15);
    let text = String::from_utf8(scio::tenx::read_maybe_gz(&st.join("u3_fgraph.mtx.gz")).unwrap()).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('%'));
    let dims: Vec<usize> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    assert_eq!((dims[0], dims[1], dims[2]), (v.nrow, v.ncol, v.nnz()), "{name}: the fuzzy graph's size");
    let mut k = 0;
    for j in 0..v.ncol {
        for t in v.p[j]..v.p[j + 1] {
            let f: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let (r, c, x): (usize, usize, f64) = (f[0].parse().unwrap(), f[1].parse().unwrap(), f[2].parse().unwrap());
            assert!(r == v.i[t] as usize + 1 && c == j + 1 && x.to_bits() == v.x[t].to_bits(), "{name}: fuzzy graph entry {k}: R ({r}, {c}, {x:e}), ours ({}, {}, {:e})", v.i[t] + 1, j + 1, v.x[t]);
            k += 1;
        }
    }
    let n_epochs = if pn <= 10000 { 500.0 } else { 200.0 };
    let pruned = graph::prune(&v, n_epochs);
    assert_bits(&graph::epochs_per_sample(&pruned.x, n_epochs), &f64s(&npy(&st.join("u5_epochs_per_sample.npy"))), &format!("{name}: epochs per sample"));
    eprintln!("{name}: U3 holds ({} edges, {} after pruning, {} component(s))", v.nnz(), pruned.nnz(), graph::n_components(&v));
    // U4, teacher-forced: R's fuzzy graph and stream before the initialisation (the PCA scores for "spca")
    let mut rng = RRng::from_random_seed(&i32s(&npy(&st.join("u4_rng_before_init.npy")))).unwrap();
    let t4 = std::time::Instant::now();
    let ini = spectral::init(&v, &rscores, &mut rng).unwrap();
    let want = f64s(&npy(&st.join("u4_spectral.npy")));
    if let Some(e) = &ini.eigs {
        eprintln!("{name}: eigs_sym: values {:?}, {} iterations, {} products, {} ties", e.values, e.niter, e.nops, e.ties);
    }
    assert_bits(&ini.coords, &want, &format!("{name}: the initial coordinates ({})", ini.method));
    assert_eq!(rng.random_seed(), i32s(&npy(&st.join("u6_rng_before_sgd.npy"))), "{name}: the stream after the initialisation");
    eprintln!("{name}: U4 holds ({}, {:.1} s)", ini.method, t4.elapsed().as_secs_f64());
    // U6, teacher-forced: R's initial coordinates, R's pruned graph and epochs, R's stream before the SGD
    let ab = Json::parse(&scio::tenx::read_text(st.join("u5_ab.json")).unwrap()).unwrap();
    let a: f64 = ab.get("a").unwrap().as_str().unwrap().parse().unwrap();
    let b: f64 = ab.get("b").unwrap().as_str().unwrap().parse().unwrap();
    let init = f64s(&npy(&st.join("u4_init.npy")));
    let tail: Vec<u32> = (0..pruned.ncol).flat_map(|j| std::iter::repeat_n(j as u32, pruned.p[j + 1] - pruned.p[j])).collect();
    let eps = graph::epochs_per_sample(&pruned.x, n_epochs);
    let mut rng = RRng::from_random_seed(&i32s(&npy(&st.join("u6_rng_before_sgd.npy")))).unwrap();
    let t6 = std::time::Instant::now();
    let out = sgd::optimize_layout(&init, pn, &sgd::Graph { head: &pruned.i, tail: &tail, epochs_per_sample: &eps }, n_epochs as u32, a, b, &mut rng);
    assert_bits(&out, &f64s(&npy(&st.join("u6_sgd.npy"))), &format!("{name}: the SGD's coordinates"));
    eprintln!("{name}: U6 holds ({} epochs, {:.1} s)", n_epochs, t6.elapsed().as_secs_f64());
    assert_eq!((a, b), decontx::umap::AB, "{name}: a and b");
    // end to end, against the run's umap.tsv (each stage from the one before), under the dumps' kernel only
    if rcompat::blas::corename() == "Haswell" {
        let te = std::time::Instant::now();
        let u = decontx::umap::umap(&c.matrix, 5000, 12345, 4).unwrap();
        let text = scio::tenx::read_text(run.join("umap.tsv")).unwrap();
        let rows: Vec<Vec<f64>> = text.lines().skip(1).map(|l| l.split('\t').skip(1).map(|t| t.parse().unwrap()).collect()).collect();
        let want: Vec<f64> = (0..2).flat_map(|k| rows.iter().map(move |r| r[k])).collect();
        assert_bits(&u.coords, &want, &format!("{name}: umap.tsv end to end"));
        eprintln!("{name}: X4 end to end holds ({}, {}, {} epochs, {:.1} s)", u.nn_method, u.init_method, u.n_epochs, te.elapsed().as_secs_f64());
    }
    // U1, under the dumps' kernel only
    if rcompat::blas::corename() != "Haswell" {
        eprintln!("{name}: U1 skipped (kernel {})", rcompat::blas::corename());
        return;
    }
    let x = topgenes::dense_cells_by_rows(&lc, &top);
    let (m, n) = (lc.ncol, top.len());
    let ndim = 50.min(m).min(n);
    let mut rng = RRng::from_random_seed(&i32s(&npy(&st.join("u1_rng_before_pca.npy")))).unwrap();
    assert_eq!(rng.random_seed(), RRng::new(12345).random_seed(), "{name}: the stream before the PCA is set.seed(12345)'s");
    let t1 = std::time::Instant::now();
    let scores = pca::pca_init(&x, m, n, ndim, &mut rng, 4).unwrap();
    let want = npy(&st.join("u1_pca.npy"));
    assert!(want.fortran || want.shape.len() == 1);
    assert_bits(&scores, &f64s(&want), &format!("{name}: the PCA scores"));
    eprintln!("{name}: U1 holds ({:.1} s)", t1.elapsed().as_secs_f64());
}

#[test]
fn umap_stages_on_m33_runs() {
    let base = root().join("data/decontx");
    if !base.exists() {
        eprintln!("data/decontx absent: skipped");
        return;
    }
    let only = std::env::var("SCRUST_UMAP_RUNS").ok();
    let mut runs = Vec::new();
    for e in fs::read_dir(&base).unwrap().filter_map(|e| e.ok()) {
        let n = e.file_name().to_string_lossy().to_string();
        let wanted = match &only {
            Some(s) if s == "all" => true,
            Some(s) => s.split(',').any(|r| r == n),
            None => n.ends_with("_test"),
        };
        let p = e.path().join("runs/instrumented-portable-c1");
        if wanted && p.join("stages/u0_rowvars.npy").exists() {
            runs.push(p);
        }
    }
    runs.sort();
    for r in &runs {
        check_run(r);
    }
}
