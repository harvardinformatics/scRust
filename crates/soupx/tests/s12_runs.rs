//! S1-S2 (docs/PLAN.md G5; milestone M43): the soup profile, `quickMarkers`, the marker filter,
//! `estimateNonExpressingCells`, the estimates, the posterior and `rho`, against M41's R runs, bit for bit:
//! - the instrumented runs of tiers T and P (`data/soupx/<run>/runs/instrumented-portable-c1/`: every
//!   stage, `validation/R/instrumented_soupx.R`);
//! - tier T's `force` runs (`force-production-c1/`: `contaminationRange = c(0.6, 0.8)`, so the first
//!   `autoEstCont` stops and the workflow's fallback sets `rho` with `forceAccept = TRUE`).
//!
//! Inputs as `soupx.R` reads them: the filtered and raw matrices (paths from validation/soupx_datasets.tsv),
//! the soup profile streamed from the raw matrix, and the base object's labels (M33's export,
//! `data/decontx/<run>/export/base/labels.tsv`). The runs live in data/ (gitignored): each test skips what
//! it cannot find (in CI, all), and SCRUST_S12_RUNS=all requires every run.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use rcollate::Collator;
use scio::counts::Counts;
use scio::npy::Npy;
use soupx::estimate::{estimate_contamination, Contamination, Params};
use soupx::profile::{SoupBuilder, SoupProfile};

const PIPELINE: &str = "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn require_all() -> bool {
    std::env::var("SCRUST_S12_RUNS").map(|v| v == "all").unwrap_or(false)
}

/// (run, filtered, raw) of validation/soupx_datasets.tsv.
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

/// A %.17g number written by the reference scripts: the exact double.
fn num(s: &str) -> f64 {
    match s {
        "NA" | "NaN" => f64::NAN,
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        _ => s.parse().unwrap_or_else(|_| panic!("bad number {s:?}")),
    }
}

fn tsv(path: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    let text = scio::tenx::read_text(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head = lines.next().unwrap().split('\t').map(str::to_string).collect();
    (head, lines.map(|l| l.split('\t').map(str::to_string).collect()).collect())
}

struct Check {
    run: String,
    n: usize,
    bad: usize,
}

impl Check {
    fn num(&mut self, got: f64, want: f64, what: &dyn Fn() -> String) {
        self.n += 1;
        if !(got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan())) {
            if self.bad < 15 {
                eprintln!("{}: {}: got {got:e} ({:016x}), want {want:e} ({:016x})", self.run, what(), got.to_bits(), want.to_bits());
            }
            self.bad += 1;
        }
    }
    fn eq<T: PartialEq + std::fmt::Debug>(&mut self, got: T, want: T, what: &str) {
        self.n += 1;
        if got != want {
            if self.bad < 15 {
                let (g, w) = (format!("{got:?}"), format!("{want:?}"));
                eprintln!("{}: {what}: got {}, want {}", self.run, &g[..g.len().min(400)], &w[..w.len().min(400)]);
            }
            self.bad += 1;
        }
    }
    fn npy(&mut self, got: &[f64], dir: &Path, file: &str) {
        let n = Npy::read(&dir.join(file)).unwrap_or_else(|e| panic!("{}: {e:?}", dir.join(file).display()));
        let want: Vec<f64> = (0..n.ncol()).flat_map(|j| (0..n.nrow()).map(move |i| (i, j))).map(|(i, j)| n.get(i, j)).collect();
        self.eq(got.len(), want.len(), &format!("{file}: length"));
        for (i, (&g, &w)) in got.iter().zip(&want).enumerate() {
            self.num(g, w, &|| format!("{file}[{i}]"));
        }
    }
}

/// The inputs as soupx.R has them.
struct Inputs {
    toc: Counts,
    rownames: Vec<String>,
    clusters: Vec<String>,
    soup: SoupProfile,
}

/// Read10X's row names: the features' symbols made unique.
fn rownames(toc: &Counts) -> Vec<String> {
    let symbols: Vec<String> = toc.feature_lines.iter().map(|l| l.split('\t').nth(1).unwrap().to_string()).collect();
    scio::features::make_unique(&symbols)
}

/// Each cell's cluster from a labels file (barcode, label).
fn labels(run: &str, toc: &Counts, path: &Path) -> Vec<String> {
    let (_, rows) = tsv(path);
    let lab: HashMap<String, String> = rows.into_iter().map(|r| (r[0].clone(), r[1].clone())).collect();
    toc.barcodes.iter().map(|b| lab.get(b).unwrap_or_else(|| panic!("{run}: no label for {b}")).clone()).collect()
}

fn inputs(run: &str, filtered: &Path, raw: &Path) -> Inputs {
    let toc = Counts::read(filtered).unwrap();
    let rownames = rownames(&toc);
    // the soup profile, streamed
    let raw_lines = scio::tenx::read_text(&raw.join("features.tsv.gz")).unwrap();
    let raw_lines: Vec<&str> = raw_lines.lines().collect();
    assert_eq!(raw_lines.len(), toc.feature_lines.len(), "{run}: the raw and filtered matrices' features");
    let builder: std::cell::RefCell<Option<SoupBuilder>> = std::cell::RefCell::new(None);
    let (_, sorted) = scio::sparse::read_mtx_stream(
        raw,
        &mut |s| {
            *builder.borrow_mut() = Some(SoupBuilder::new(s.nrow, s.ncol, (0.0, 100.0)));
            Ok(())
        },
        &mut |i, j, x| builder.borrow_mut().as_mut().unwrap().add(i, j, x),
    )
    .unwrap();
    assert!(sorted, "{run}: the raw matrix is not sorted by column");
    let soup = builder.into_inner().unwrap().finish();
    // the base object's labels, by barcode
    let clusters = labels(run, &toc, &root().join(format!("data/decontx/{run}/export/base/labels.tsv")));
    Inputs { toc, rownames, clusters, soup }
}

fn check_outputs(c: &mut Check, d: &Path, inp: &Inputs, res: &Contamination) {
    let fit = &res.fit;
    // soup_profile.tsv
    let (_, rows) = tsv(&d.join("soup_profile.tsv"));
    c.eq(rows.len(), inp.soup.est.len(), "soup_profile rows");
    for (i, r) in rows.iter().enumerate() {
        c.num(inp.soup.est[i], num(&r[2]), &|| format!("soup est[{i}]"));
        c.num(inp.soup.counts[i], num(&r[3]), &|| format!("soup counts[{i}]"));
    }
    // markers.tsv: fit$markersUsed
    let (head, rows) = tsv(&d.join("markers.tsv"));
    c.eq(rows.len(), fit.markers.len(), "markers.tsv rows");
    let ix = |n: &str| head.iter().position(|h| h == n).unwrap();
    for (m, r) in fit.markers.iter().zip(&rows) {
        c.eq(&m.gene, &r[ix("gene")], "markers gene");
        c.eq(&m.cluster, &r[ix("cluster")], "markers cluster");
        c.eq(&m.second_best_cluster_name, &r[ix("secondBestClusterName")], "markers secondBestClusterName");
        for (got, col) in [
            (m.gene_frequency, "geneFrequency"),
            (m.gene_frequency_outside_cluster, "geneFrequencyOutsideCluster"),
            (m.gene_frequency_second_best, "geneFrequencySecondBest"),
            (m.gene_frequency_global, "geneFrequencyGlobal"),
            (m.tfidf, "tfidf"),
            (m.idf, "idf"),
            (m.qval, "qval"),
        ] {
            c.num(got, num(&r[ix(col)]), &|| format!("markers {} {col}", m.gene));
        }
    }
    // estimates.tsv: fit$dd
    let (head, rows) = tsv(&d.join("estimates.tsv"));
    c.eq(rows.len(), fit.dd.len(), "estimates rows");
    let ix = |n: &str| head.iter().position(|h| h == n).unwrap();
    let opt = |v: Option<usize>| v.map(|i| (i + 1) as f64).unwrap_or(f64::NAN);
    for (k, (e, r)) in fit.dd.iter().zip(&rows).enumerate() {
        c.eq(&e.gene, &r[ix("gene")], "dd gene");
        c.eq(e.pass_non_exp, r[ix("passNonExp")] == "TRUE", "dd passNonExp");
        c.eq(e.use_est, r[ix("useEst")] == "TRUE", "dd useEst");
        for (got, col) in [
            (e.rho_est, "rhoEst"),
            (e.rho_idx, "rhoIdx"),
            (e.obs_cnt, "obsCnt"),
            (e.exp_cnt, "expCnt"),
            (e.is_expressed_fdr, "isExpressedFDR"),
            (opt(e.gene_idx), "geneIdx"),
            (e.tfidf, "tfidf"),
            (opt(e.soup_idx), "soupIdx"),
            (e.soup_exp, "soupExp"),
            (e.rho_high, "rhoHigh"),
            (e.rho_low, "rhoLow"),
        ] {
            c.num(got, num(&r[ix(col)]), &|| format!("dd[{k}] {col}"));
        }
    }
    // posterior.tsv
    let (_, rows) = tsv(&d.join("posterior.tsv"));
    c.eq(rows.len(), fit.rho_probes.len(), "posterior rows");
    for (i, r) in rows.iter().enumerate() {
        c.num(fit.rho_probes[i], num(&r[0]), &|| format!("rho probe[{i}]"));
        c.num(fit.posterior[i], num(&r[1]), &|| format!("posterior[{i}]"));
        c.num(fit.prior[i], num(&r[2]), &|| format!("prior[{i}]"));
    }
    // metadata.tsv: nUMIs, clusters, rho
    let (_, rows) = tsv(&d.join("metadata.tsv"));
    for (j, r) in rows.iter().enumerate() {
        c.eq(&r[0], &inp.toc.barcodes[j], "metadata barcode");
        c.num(fit.n_umis[j], num(&r[1]), &|| format!("nUMIs[{j}]"));
        c.eq(&r[2], &inp.clusters[j], "metadata clusters");
        c.num(res.rho, num(&r[3]), &|| format!("rho[{j}]"));
    }
    // summary.json: the messages, warnings, rhoFWHM and the fallback
    let sj = scio::tenx::read_text(&d.join("summary.json")).unwrap();
    let list = |key: &str| -> Vec<String> {
        let k = format!("\"{key}\": [");
        let a = sj.find(&k).unwrap_or_else(|| panic!("no {key}")) + k.len();
        let body = &sj[a..a + sj[a..].find(']').unwrap()];
        body.split("\",").map(|s| s.trim().trim_matches('"').replace("\\n", "\n").replace("\\\"", "\"")).filter(|s| !s.is_empty()).collect()
    };
    c.eq(res.log.messages.clone(), list("aec_messages"), "messages");
    c.eq(res.log.warnings.clone(), list("aec_warnings"), "warnings");
    let fwhm = list("rho_fwhm");
    c.num(fit.rho_fwhm.0, num(&fwhm[0]), &|| "rhoFWHM[0]".into());
    c.num(fit.rho_fwhm.1, num(&fwhm[1]), &|| "rhoFWHM[1]".into());
    c.eq(res.first_error.is_some(), sj.contains("\"force_accept_used\": true"), "force_accept_used");
}

fn check_stages(c: &mut Check, d: &Path, inp: &Inputs, res: &Contamination) {
    let fit = &res.fit;
    let st = d.join("stages");
    // quickMarkers
    let q = &fit.quick;
    let qd = st.join("quickMarkers");
    let lines = |f: &str| -> Vec<String> { std::fs::read_to_string(qd.join(f)).unwrap().lines().map(str::to_string).collect() };
    c.eq(q.genes.clone(), lines("genes.txt"), "quickMarkers genes (factor levels)");
    c.eq(q.clusters.clone(), lines("clusters.txt"), "quickMarkers clusters");
    c.npy(&q.cl_counts, &qd, "cl_counts.npy");
    c.npy(&q.n_obs, &qd, "n_obs.npy");
    c.npy(&q.tf, &qd, "tf.npy");
    c.npy(&q.ntf, &qd, "ntf.npy");
    c.npy(&q.idf, &qd, "idf.npy");
    c.npy(&q.score, &qd, "score.npy");
    c.npy(&q.qvals, &qd, "qvals.npy");
    c.npy(&q.snd_best, &qd, "snd_best.npy");
    let (head, rows) = tsv(&qd.join("snd_best_name.tsv.gz"));
    let g = q.genes.len();
    c.eq(head, q.clusters.clone(), "snd_best_name header");
    for (i, r) in rows.iter().enumerate() {
        for (e, name) in r.iter().enumerate() {
            c.eq(&q.snd_best_name[e * g + i], name, "snd_best_name");
        }
    }
    let (_, rows) = tsv(&qd.join("out.tsv.gz"));
    c.eq(rows.len(), q.table.len(), "quickMarkers table rows");
    for (m, r) in q.table.iter().zip(&rows) {
        c.eq((&m.gene, &m.cluster), (&r[0], &r[1]), "quickMarkers table gene, cluster");
        c.num(m.tfidf, num(&r[7]), &|| format!("quickMarkers table {} tfidf", m.gene));
        c.num(m.qval, num(&r[9]), &|| format!("quickMarkers table {} qval", m.gene));
    }
    // autoEstCont
    let ad = st.join("autoEstCont");
    let soup_min = num(std::fs::read_to_string(ad.join("soup_min.txt")).unwrap().trim());
    c.num(fit.soup_min, soup_min, &|| "soupMin".into());
    let targets: Vec<String> = std::fs::read_to_string(ad.join("targets.txt")).unwrap().lines().map(str::to_string).collect();
    c.eq(fit.targets.clone(), targets, "targets");
    let b2f = |v: &[bool]| -> Vec<f64> { v.iter().map(|&b| b as i32 as f64).collect() };
    c.npy(&b2f(&fit.ute), &ad, "ute.npy");
    c.npy(&fit.exp_cnts, &ad, "exp_cnts.npy");
    c.npy(&fit.obs_cnts, &ad, "obs_cnts.npy");
    c.npy(&fit.pp, &ad, "pp.npy");
    c.npy(&fit.qq, &ad, "qq.npy");
    let rhos: Vec<f64> = fit.obs_cnts.iter().zip(&fit.exp_cnts).map(|(o, e)| o / e).collect();
    c.npy(&rhos, &ad, "rhos.npy");
    let nt = fit.targets.len();
    let kk = fit.clusters.len();
    let mut rho_idx = vec![0.0; nt * kk];
    for (i, e) in fit.dd.iter().enumerate() {
        rho_idx[i] = e.rho_idx;
    }
    c.npy(&rho_idx, &ad, "rho_idx.npy");
    c.npy(&fit.posterior, &ad, "posterior.npy");
    c.npy(&fit.prior, &ad, "prior.npy");
    let window: Vec<usize> = std::fs::read_to_string(ad.join("window.txt")).unwrap().lines().map(|l| l.parse::<usize>().unwrap() - 1).collect();
    c.eq(fit.window.clone(), window, "window");
    // estimateNonExpressingCells
    let ne = &fit.non_expressing;
    let nd = st.join("nonExpressing");
    c.npy(&ne.cnts, &nd, "cnts.npy");
    c.npy(&ne.exp, &nd, "exp.npy");
    c.npy(&ne.p_ppois, &nd, "p_ppois.npy");
    c.npy(&ne.p_bh, &nd, "p_bh.npy");
    c.npy(&ne.clust_min, &nd, "clust_min.npy");
    let ncell = inp.toc.n_cells();
    let mut flags = vec![0.0; ncell * nt];
    for j in 0..ncell {
        for t in 0..nt {
            flags[t * ncell + j] = ne.flags[t * kk + fit.cell_cluster[j]] as i32 as f64;
        }
    }
    c.npy(&flags, &nd, "flags.npy");
    let clusters: Vec<String> = std::fs::read_to_string(nd.join("clusters.txt")).unwrap().lines().map(str::to_string).collect();
    c.eq(fit.clusters.clone(), clusters, "nonExpressing clusters");
}

fn run_all(kind: &str, stages: bool) {
    let coll = Collator::for_locale("en_US.UTF-8").unwrap();
    let (mut n, mut bad, mut runs) = (0, 0, 0);
    for (run, filtered, raw) in datasets() {
        let d = root().join(format!("data/soupx/{run}/runs/{kind}"));
        if !d.join("summary.json").exists() || !raw.exists() {
            if kind.starts_with("instrumented") {
                assert!(!require_all(), "{run}: {} missing", d.display());
            }
            continue;
        }
        let params = if kind.starts_with("force") {
            Params { contamination_range: (0.6, 0.8), ..Params::default() }
        } else {
            Params::default()
        };
        let inp = inputs(&run, &filtered, &raw);
        let res = estimate_contamination(&inp.toc.matrix, &inp.rownames, &inp.clusters, &inp.soup, &params, &coll)
            .unwrap_or_else(|e| panic!("{run}: {e}"));
        let mut c = Check { run: format!("{run} {kind}"), n: 0, bad: 0 };
        check_outputs(&mut c, &d, &inp, &res);
        if stages {
            check_stages(&mut c, &d, &inp, &res);
        }
        eprintln!("{run} {kind}: {} checks, {} differ; rho {}", c.n, c.bad, res.rho);
        n += c.n;
        bad += c.bad;
        runs += 1;
    }
    eprintln!("S1-S2 {kind}: {runs} runs, {n} checks, {bad} differ");
    assert!(!require_all() || runs > 0, "no {kind} runs");
    assert_eq!(bad, 0, "{bad} of {n} checks differ");
}

#[test]
fn s12_instrumented_runs() {
    run_all("instrumented-portable-c1", true);
}

#[test]
fn s12_force_accept_runs() {
    run_all("force-production-c1", false);
}

/// Tier T from the committed fixtures (tests/fixtures/soupx/<run>/, in CI too): the filtered counts, the base
/// labels and R's soup profile (the raw matrix is not committed: the streamed profile is checked above), then
/// every output against R's direct run and its forceAccept run (production profile; SoupX uses no BLAS, so
/// the files are those of both kernels, M41).
#[test]
fn s12_tier_t_fixtures() {
    let coll = Collator::for_locale("en_US.UTF-8").unwrap();
    for run in ["tenx_test", "emptydrops_test"] {
        let fx = root().join(format!("tests/fixtures/soupx/{run}"));
        let toc = Counts::read(&fx.join("filtered")).unwrap();
        let rownames = rownames(&toc);
        let clusters = labels(run, &toc, &fx.join("labels.tsv"));
        let (_, rows) = tsv(&fx.join("reference/soup_profile.tsv"));
        let est: Vec<f64> = rows.iter().map(|r| num(&r[2])).collect();
        let counts: Vec<f64> = rows.iter().map(|r| num(&r[3])).collect();
        let soup = SoupProfile { est, counts, droplets: 0, total: f64::NAN, raw_droplets: 0 };
        let inp = Inputs { toc, rownames, clusters, soup };
        for (kind, params) in [
            ("reference", Params::default()),
            ("reference_force", Params { contamination_range: (0.6, 0.8), ..Params::default() }),
        ] {
            let res = estimate_contamination(&inp.toc.matrix, &inp.rownames, &inp.clusters, &inp.soup, &params, &coll).unwrap();
            let mut c = Check { run: format!("{run} {kind}"), n: 0, bad: 0 };
            check_outputs(&mut c, &fx.join(kind), &inp, &res);
            eprintln!("{run} {kind}: {} checks, {} differ", c.n, c.bad);
            assert_eq!(c.bad, 0, "{run} {kind}: {} of {} checks differ", c.bad, c.n);
        }
    }
}
