//! X1 to X3 on R's own runs (docs/PLAN.md F5; milestone M35): the `decontx` crate against M33's twelve
//! instrumented runs (`data/decontx/<run>/runs/instrumented{,-own}-portable-c1/`, tiers T and P;
//! docs/validation/decontx.md). Each run's inputs are the ones R read (the paths in its `summary.json`), with
//! the base object's labels (`export/base/labels.tsv`) on the runs with `z` given and R's own labels
//! (`stages/x1_labels.npy`, DBSCAN's) on the `-own` runs, whose EM is the same code; and M35's eight runs without a
//! background (`instrumented-nobg-portable-c1/`: `background = NULL`, so `eta` is estimated each iteration, recorded
//! in `x2_eta_<k>.npy` and `x2_eta_sha256.txt`). For each run:
//!
//! - **X1:** the background profile (`x1_eta_tilda.npy`), the renumbered labels (`x1_labels.npy`), `theta`
//!   from `rbeta` (`x1_theta0.npy`) and R's stream after it, `decontXInitialize`'s `phi` and `eta`, and the
//!   first log-likelihood (`llRound`);
//! - **X2, teacher-forced:** `decontXEM` from R's `phi`, `theta` and `delta` of iterations 0 to 2 (the dumps
//!   hold `phi` after iterations 1, 2 and 3) gives R's next `phi`, `theta`, contamination and `delta`;
//! - **X2, end to end:** the library's run, every iteration: `theta`, the contamination, `delta`, the
//!   divergence, the SHA-256 of `phi` (`x2_phi_sha256.txt`), `phi` after the last; the number of iterations;
//!   every log-likelihood;
//! - **X3:** `decontXcounts` (the SHA-256 of its values, `x3_native.json`), and the run's files against R's:
//!   `contamination.tsv` (its first five columns; R's sixth is the base label), `phi.tsv.gz`, `eta.tsv.gz`,
//!   `loglik.txt`, `decontaminated_unrounded/` and `decontaminated/` (barcodes, features, every entry's text).
//!
//! The data are not committed; without them the test is skipped, as in CI. Run it in release through
//! validation/slurm/m35_cargo_tests.sbatch (tier P reads raw matrices of up to 142 million entries).

use decontx::em::{self, Profile};
use decontx::output;
use decontx::run::{Labels, Observer, Params};
use rcompat::rng::RRng;
use scio::{Counts, Json};
use std::borrow::Cow;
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
    assert_eq!(&b[..6], b"\x93NUMPY", "{}", path.display());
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

fn f64s(n: &Npy) -> Vec<f64> {
    assert_eq!(n.descr, "<f8");
    n.data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
}

/// A G x K (or n x iterations) matrix dump, column-major.
fn matrix(path: &Path) -> (Vec<f64>, usize, usize) {
    let n = npy(path);
    let (r, c) = match n.shape.len() {
        1 => (n.shape[0], 1),
        _ => (n.shape[0], n.shape[1]),
    };
    assert!(n.fortran || c == 1, "{}: not column-major", path.display());
    (f64s(&n), r, c)
}

fn assert_bits(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    if let Some(i) = got.iter().zip(want).position(|(g, w)| g.to_bits() != w.to_bits()) {
        panic!("{what}[{i}]: got {:e}, want {:e}", got[i], want[i]);
    }
}

fn json(p: &Path) -> Json {
    Json::parse(&fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))).unwrap()
}

fn text(p: &Path) -> String {
    String::from_utf8(scio::tenx::read_maybe_gz(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))).unwrap()
}

/// What each iteration gave, as the loop saw it.
#[derive(Default)]
struct Record {
    theta: Vec<Vec<f64>>,
    contamination: Vec<Vec<f64>>,
    delta: Vec<Vec<f64>>,
    divergence: Vec<f64>,
    phi_sha: Vec<String>,
    eta_sha: Vec<String>,
}

impl Observer for Record {
    fn iteration(&mut self, _iter: usize, step: &em::Step, divergence: f64) {
        self.theta.push(step.theta.clone());
        self.contamination.push(step.contamination.clone());
        self.delta.push(step.delta.clone());
        self.divergence.push(divergence);
        self.phi_sha.push(output::doubles_sha256(&step.phi.x));
        self.eta_sha.push(output::doubles_sha256(&step.eta.x));
    }
}

/// The cells and their labels as decontx.R builds them: the filtered matrix's columns that have a base label.
fn inputs(run: &Path, own: bool, filtered: &Counts) -> (Counts, Vec<String>) {
    if own {
        let z = i32s(&npy(&run.join("stages/x1_labels.npy")));
        return (filtered.clone(), z.iter().map(|v| v.to_string()).collect());
    }
    let t = fs::read_to_string(run.parent().unwrap().parent().unwrap().join("export/base/labels.tsv")).unwrap();
    let base: HashMap<&str, &str> = t.lines().skip(1).map(|l| l.split_once('\t').unwrap()).collect();
    let keep: Vec<bool> = filtered.barcodes.iter().map(|b| base.contains_key(b.as_str())).collect();
    let cells = filtered.clone().keep_cells(&keep);
    let labels = cells.barcodes.iter().map(|b| base[b.as_str()].to_string()).collect();
    (cells, labels)
}

/// The run's files against R's (`reference`), as text.
fn compare_files(dir: &Path, reference: &Path, name: &str) {
    let first5 = |t: &str| t.lines().map(|l| l.split('\t').take(5).collect::<Vec<_>>().join("\t")).collect::<Vec<_>>();
    assert!(first5(&text(&dir.join(output::CONTAMINATION))) == first5(&text(&reference.join(output::CONTAMINATION))), "{name}: contamination.tsv");
    for f in [output::PHI, output::ETA, output::LOGLIK] {
        assert!(text(&dir.join(f)) == text(&reference.join(f)), "{name}: {f}");
    }
    for d in [output::UNROUNDED, output::DECONTAMINATED] {
        for f in ["barcodes.tsv.gz", "features.tsv.gz"] {
            assert!(text(&dir.join(d).join(f)) == text(&reference.join(d).join(f)), "{name}: {d}/{f}");
        }
        let body = |p: &Path| {
            let t = text(&p.join("matrix.mtx.gz"));
            let mut l = t.lines();
            let banner = l.next().unwrap().to_string();
            (banner, l.filter(|x| !x.starts_with('%')).map(str::to_string).collect::<Vec<_>>())
        };
        let (a, b) = (body(&dir.join(d)), body(&reference.join(d)));
        assert_eq!(a.0, b.0, "{name}: {d}: the banner");
        assert!(a.1 == b.1, "{name}: {d}/matrix.mtx.gz: the size line and entries");
    }
}

fn check_run(run: &Path) -> (usize, usize) {
    let own = run.file_name().unwrap().to_string_lossy().contains("-own-");
    let nobg = run.file_name().unwrap().to_string_lossy().contains("-nobg-");
    let name = format!("{}/{}", run.parent().unwrap().parent().unwrap().file_name().unwrap().to_string_lossy(), run.file_name().unwrap().to_string_lossy());
    let st = run.join("stages");
    let info = json(&run.join("summary.json"));
    let ri = info.get("run").unwrap();
    let filtered = Counts::read(Path::new(ri.get("filtered").unwrap().as_str().unwrap())).unwrap();
    let raw = Counts::read(Path::new(ri.get("raw").unwrap().as_str().unwrap())).unwrap();
    let (cells, labels) = inputs(run, own, &filtered);
    drop(filtered);
    let n = cells.n_cells();

    // X1 (the library's steps, one by one)
    let set: std::collections::HashSet<&str> = cells.barcodes.iter().map(|b| b.as_str()).collect();
    let cols: Vec<usize> = (0..raw.n_cells()).filter(|&j| !set.contains(raw.barcodes[j].as_str())).collect();
    let (tilda, profile) = em::background_profile(&raw.matrix, &cols);
    if !nobg {
        assert_bits(&tilda, &f64s(&npy(&st.join("x1_eta_tilda.npy"))), &format!("{name}: eta_tilda"));
    }
    let (z, k) = decontx::run::renumber(&labels).unwrap();
    let rz: Vec<i32> = z.iter().map(|&v| v as i32 + 1).collect();
    assert_eq!(rz, i32s(&npy(&st.join("x1_labels.npy"))), "{name}: the renumbered labels");
    let mut rng = RRng::new(12345);
    assert_eq!(rng.random_seed(), i32s(&npy(&st.join("x1_rng_before_rbeta.npy"))), "{name}: .Random.seed before rbeta");
    let theta0 = rcompat::beta::RBeta::new().rbeta(&mut rng, n, &[10.0], &[10.0]);
    assert_bits(&theta0, &f64s(&npy(&st.join("x1_theta0.npy"))), &format!("{name}: theta0"));
    assert_eq!(rng.random_seed(), i32s(&npy(&st.join("x1_rng_after_rbeta.npy"))), "{name}: .Random.seed after rbeta");
    let (phi0, eta0) = em::initialize(&cells.matrix, &theta0, &z, k);
    assert_bits(&phi0.x, &matrix(&st.join("x1_phi0.npy")).0, &format!("{name}: phi0"));
    assert_bits(&eta0.x, &matrix(&st.join("x1_eta0.npy")).0, &format!("{name}: eta0"));
    let eta = if nobg { eta0.clone() } else { Profile::repeated(&profile, k) };
    let ll_text = fs::read_to_string(st.join("x2_loglik.tsv")).unwrap();
    let ll_r: Vec<f64> = ll_text.lines().skip(1).map(|l| l.split('\t').nth(1).unwrap().parse().unwrap()).collect();
    assert_bits(&[em::loglik(&cells.matrix, &theta0, &eta, &phi0, &z)], &ll_r[..1], &format!("{name}: llRound"));

    // X2, teacher-forced on R's iterates 0..=2
    let (theta_r, _, iters) = matrix(&st.join("x2_theta.npy"));
    let (cont_r, _, _) = matrix(&st.join("x2_contamination.npy"));
    let delta_r = f64s(&npy(&st.join("x2_delta.npy")));
    let colsums = em::col_sums(&cells.matrix);
    let members = em::members(&z, k);
    let groups = em::groups(&cells.matrix, &members, 3);
    let col = |v: &[f64], it: usize| v[it * n..(it + 1) * n].to_vec();
    for it in 0..iters.min(3) {
        let (phi_in, theta_in, delta_in, eta_in) = if it == 0 {
            (phi0.clone(), theta0.clone(), vec![10.0, 10.0], eta.clone())
        } else {
            let p = matrix(&st.join(format!("x2_phi_{it}.npy"))).0;
            let e = if nobg { Profile { nrow: phi0.nrow, k, x: matrix(&st.join(format!("x2_eta_{it}.npy"))).0 } } else { eta.clone() };
            (Profile { nrow: phi0.nrow, k, x: p }, col(&theta_r, it - 1), delta_r[2 * (it - 1)..2 * it].to_vec(), e)
        };
        let mut unused = RRng::new(0);
        let s = em::em_step(&cells.matrix, &colsums, &theta_in, nobg, &eta_in, &phi_in, &members, &groups, true, &delta_in, &mut unused).unwrap();
        let what = format!("{name}: teacher-forced iteration {}", it + 1);
        assert_bits(&s.theta, &col(&theta_r, it), &format!("{what}: theta"));
        assert_bits(&s.contamination, &col(&cont_r, it), &format!("{what}: contamination"));
        assert_bits(&s.delta, &delta_r[2 * it..2 * it + 2], &format!("{what}: delta"));
        let want = st.join(format!("x2_phi_{}.npy", it + 1));
        if want.exists() {
            assert_bits(&s.phi.x, &matrix(&want).0, &format!("{what}: phi"));
        }
        let want = st.join(format!("x2_eta_{}.npy", it + 1));
        if nobg && want.exists() {
            assert_bits(&s.eta.x, &matrix(&want).0, &format!("{what}: eta"));
        }
    }

    // X2 end to end, and X3
    let mut rec = Record::default();
    let d = decontx::run::run(Cow::Owned(cells), if nobg { None } else { Some(&raw) }, Labels::Given(labels), &Params::workflow(), 4, &mut rec).unwrap();
    drop(raw);
    assert_eq!(d.iteration, iters, "{name}: iterations");
    assert_bits(&d.theta0, &theta0, &format!("{name}: the run's theta0"));
    assert_eq!(d.rng_after_em, i32s(&npy(&st.join("x1_rng_after_rbeta.npy"))), "{name}: no fit_dirichlet restart drew");
    for it in 0..iters {
        let what = format!("{name}: iteration {}", it + 1);
        assert_bits(&rec.theta[it], &col(&theta_r, it), &format!("{what}: theta"));
        assert_bits(&rec.contamination[it], &col(&cont_r, it), &format!("{what}: contamination"));
        assert_bits(&rec.delta[it], &delta_r[2 * it..2 * it + 2], &format!("{what}: delta"));
    }
    assert_bits(&rec.divergence, &f64s(&npy(&st.join("x2_divergence.npy"))), &format!("{name}: divergence"));
    let sha_r: Vec<String> = fs::read_to_string(st.join("x2_phi_sha256.txt")).unwrap().lines().map(str::to_string).collect();
    assert_eq!(rec.phi_sha, sha_r, "{name}: phi's SHA-256 per iteration");
    if nobg {
        let sha_r: Vec<String> = fs::read_to_string(st.join("x2_eta_sha256.txt")).unwrap().lines().map(str::to_string).collect();
        assert_eq!(rec.eta_sha, sha_r, "{name}: eta's SHA-256 per iteration");
        assert_bits(&d.eta.x, &matrix(&st.join(format!("x2_eta_{iters}.npy"))).0, &format!("{name}: the last eta"));
        assert!(d.background.is_none(), "{name}: a background without --raw");
    }
    assert_bits(&d.phi.x, &matrix(&st.join(format!("x2_phi_{iters}.npy"))).0, &format!("{name}: the last phi"));
    assert_bits(&d.loglik, &ll_r[1..], &format!("{name}: the log-likelihoods"));
    let native = json(&st.join("x3_native.json"));
    assert_eq!(output::doubles_sha256(&d.unrounded.matrix.x), native.get("x_sha256").unwrap().as_str().unwrap(), "{name}: decontXcounts");

    // the files, against the instrumented run's and the direct runs' (both kernels)
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("x123").join(name.replace('/', "_"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    output::write(&d, &dir, 2).unwrap();
    let mut against = vec![run.to_path_buf()];
    let direct = if own {
        ["own-portable-c1", "own-production-c1"]
    } else if nobg {
        ["direct-nobg-portable-c1", "direct-nobg-production-c1"]
    } else {
        ["direct-portable-c1", "direct-production-c1"]
    };
    for m in direct {
        let p = run.parent().unwrap().join(m);
        if p.join("summary.json").exists() {
            against.push(p);
        }
    }
    for r in &against {
        compare_files(&dir, r, &format!("{name} against {}", r.file_name().unwrap().to_string_lossy()));
    }
    let _ = fs::remove_dir_all(&dir);
    eprintln!("{name}: X1-X3 hold ({n} cells, K {k}, {iters} iterations, {} dropped; files identical to {} R runs)", d.n_dropped(), against.len());
    (iters, against.len())
}

#[test]
fn x123_on_m33_runs() {
    let base = root().join("data/decontx");
    if !base.exists() {
        eprintln!("data/decontx absent: skipped");
        return;
    }
    let only = std::env::var("SCRUST_X123_RUNS").ok();
    let mut runs: Vec<PathBuf> = Vec::new();
    for e in fs::read_dir(&base).unwrap().filter_map(|e| e.ok()) {
        for mode in ["instrumented-portable-c1", "instrumented-own-portable-c1", "instrumented-nobg-portable-c1"] {
            let p = e.path().join("runs").join(mode);
            let tier_t = e.file_name().to_string_lossy().ends_with("_test");
            let wanted = match &only {
                Some(s) if s == "all" => true,
                Some(s) => s.split(',').any(|r| r == e.file_name().to_string_lossy()),
                None => tier_t,
            };
            if wanted && p.join("stages/x2_theta.npy").exists() {
                runs.push(p);
            }
        }
    }
    runs.sort();
    if runs.is_empty() {
        eprintln!("no instrumented runs: skipped");
        return;
    }
    let (mut iters, mut refs) = (0, 0);
    for r in &runs {
        let (i, f) = check_run(r);
        iters += i;
        refs += f;
    }
    eprintln!("X1-X3 on {} runs: {iters} EM iterations, files against {refs} R runs", runs.len());
}
