//! `scrust decontx`: decontX 1.8.0's `decontX` as the workflow's `decontx.R` calls it (docs/PLAN.md F1, F3;
//! milestone M35): the cells' clusters given, the raw matrix's other barcodes as the background, every default,
//! then the script's `drop0(round())` and the cells left with no counts, every stage computed by Rust through
//! the library entry point [`decontx::run::run`]. The command reads the counts, the background and the labels,
//! calls it and writes its result: a thin read-call-write layer (A3).

use crate::cli::{self, Args, Phases};
use decontx::output::{self, result_json, rng_digest, CONTAMINATION, DECONTAMINATED, ETA, LOGLIK, PHI, UNROUNDED};
use decontx::run::{run, Decontaminated, Labels, Observer, Params};
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::{Counts, Json};
use std::borrow::Cow;
use std::collections::HashMap;
use std::path::Path;

/// The switches (options without a value).
const SWITCHES: [&str; 1] = ["no-estimate-delta"];

/// Options of the plan's command (docs/PLAN.md F3) that later milestones add.
const LATER: [(&str, &str); 9] = [
    ("own-clusters", "decontX's own clustering comes in milestone M38"),
    ("umap", "decontX's UMAP comes in milestone M37"),
    ("cluster", "clustering the decontaminated cells comes in milestone M36"),
    ("cluster-preset", "clustering the decontaminated cells comes in milestone M36"),
    ("cluster-params", "clustering the decontaminated cells comes in milestone M36"),
    ("cluster-export", "clustering the decontaminated cells comes in milestone M36"),
    ("sample", "clustering the decontaminated cells comes in milestone M36"),
    ("mt-genes", "clustering the decontaminated cells comes in milestone M36"),
    ("batch", "batches are not part of Step 5 (docs/PLAN.md F6)"),
];

pub const USAGE: &str = "\
Usage: scrust decontx --counts <10x dir> --clusters <tsv> [--raw <10x raw dir>] --out <dir>
                      [--max-iter 500] [--delta 10,10] [--no-estimate-delta] [--convergence 0.001]
                      [--iter-loglik 10] [--var-genes 5000] [--dbscan-eps 1] [--seed 12345]
                      [--threads N]

decontX 1.8.0's decontX as the workflow's decontx.R calls it (docs/PLAN.md F1), with
MCMCprecision 0.4.2: decontX(x = counts, z = clusters, background = raw, seed = 12345) with
every other default, then the script's drop0(round()) and the cells left with no counts. Every
stage is computed by Rust: the background profile, the labels renumbered by first appearance,
theta's start (rbeta from R's stream after set.seed(seed)), decontXInitialize, the EM
(decontXEM, MCMCprecision's fit_dirichlet, decontXLogLik) until max |change in theta| < 0.001,
calculateNativeMatrix and the rounding. No BLAS is involved, so the results are R's bit for bit
on any machine.

  --counts <dir>     the cells' counts: a 10x directory (matrix.mtx(.gz), barcodes.tsv(.gz),
                     features.tsv(.gz)): Cell Ranger's filtered_feature_bc_matrix/ or scrust
                     emptydrops' cells/
  --clusters <tsv>   the cells' cluster labels: a header line, then barcode and label (the first
                     two columns), e.g. scrust cluster's seurat_clusters.tsv. As decontx.R does,
                     the cells are the counts' barcodes that have a label, in the counts' order;
                     only the partition matters (decontX renumbers the labels 1..K by first
                     appearance). At least two clusters (decontX stops otherwise; its own
                     clustering, the workflow's fallback, comes in milestone M38)
  --raw <dir>        Cell Ranger's raw_feature_bc_matrix/: its barcodes other than the cells'
                     are the background, whose row sums make the contamination profile eta (the
                     workflow always passes it). Its feature lines must be the counts'. Without
                     it, decontX estimates eta from the other clusters (estimate_eta)
  --out <dir>        output directory (must not hold a previous run)
  --max-iter N       maxIter (default 500)
  --delta A,B        delta, theta's beta prior: the start rbeta(n, A, B) and, with
                     --no-estimate-delta, the fixed prior (default 10,10)
  --no-estimate-delta  estimateDelta = FALSE (default: TRUE, fit_dirichlet each iteration)
  --convergence X    the EM stops when max |change in theta| < X (default 0.001)
  --iter-loglik N    the log-likelihood every N iterations, and at convergence (default 10)
  --var-genes N      varGenes (default 5000) and --dbscan-eps X (default 1): decontX's UMAP and
  --dbscan-eps X     own clustering's; recorded, unused until milestones M37 and M38
  --seed N           decontX's seed: with_seed(N) around the call (default 12345)
  --threads N        threads for the EM's E-step (split by clusters) and the decontaminated
                     counts (default: SLURM_CPUS_PER_TASK, else 1); the results do not depend on it

Outputs: contamination.tsv (one row per cell: barcode, contamination, decontX_clusters (the
renumbered labels), theta, dropped: TRUE when the rounding left the cell with no counts),
phi.tsv.gz and eta.tsv.gz (genes x K: id, symbol, then one column per cluster; eta's columns
are equal with a background), loglik.txt (the log-likelihoods, one per line), summary.json
(\"result\": the cells, K, the iterations, delta, the log-likelihoods, the background's barcodes
and total, the counts' facts, the dropped cells, the digests of R's .Random.seed; \"run\":
parameters, versions, timings and peak memory per phase; \"files\": the manifest), and two 10x
directories, each with the input's feature lines:
  decontaminated_unrounded/  decontX's decontXcounts as decontX returns them: every cell, the
                             input's stored entries, unrounded (MTX field real, values %.17g).
                             Decontaminated counts on the raw count scale, NOT integers
  decontaminated/            the workflow's drop0(round(decontXcounts)) without the cells left
                             with no counts: integers on the raw count scale, what the workflow's
                             saved object holds as its RNA counts, and what the doublet callers
                             read on this arm
The doubles are written as %.17g, as R's reference script writes them, so runs compare file to
file.
";

/// The phases of the run, on the command's clock.
struct Marks<'a> {
    phases: &'a mut Phases,
}

impl Observer for Marks<'_> {
    fn phase(&mut self, name: &str) {
        self.phases.mark(name);
    }
}

fn params_json(p: &Params) -> Json {
    Json::obj(vec![
        ("maxIter", Json::Int(p.max_iter as i64)),
        ("delta", Json::nums(&p.delta)),
        ("estimateDelta", Json::Bool(p.estimate_delta)),
        ("convergence", Json::Num(p.convergence)),
        ("iterLogLik", Json::Int(p.iter_loglik as i64)),
        ("varGenes", Json::Int(p.var_genes as i64)),
        ("dbscanEps", Json::Num(p.dbscan_eps)),
        ("seed", Json::Int(p.seed as i64)),
        ("batch", Json::Null),
        ("bgBatch", Json::Null),
    ])
}

/// A labels file: a header line, then barcode and label (the first two tab-separated columns).
pub fn read_labels(path: &Path) -> Result<HashMap<String, String>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut map = HashMap::new();
    for (n, line) in text.lines().enumerate().skip(1) {
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let mut f = line.split('\t');
        let (Some(b), Some(l)) = (f.next(), f.next()) else {
            return Err(format!("{}: line {}: not barcode<TAB>label", path.display(), n + 1));
        };
        if map.insert(b.to_string(), l.to_string()).is_some() {
            return Err(format!("{}: barcode {b} listed twice", path.display()));
        }
    }
    Ok(map)
}

/// The script's cells and labels: `intersect(colnames(filtered), names(base_clusters))`, in the counts'
/// order. Returns the cells, their labels and how many of the counts' cells had none.
pub fn cells_with_labels(counts: Counts, labels: &HashMap<String, String>) -> Result<(Counts, Vec<String>, usize), String> {
    let keep: Vec<bool> = counts.barcodes.iter().map(|b| labels.contains_key(b)).collect();
    let n_without = keep.iter().filter(|&&k| !k).count();
    if n_without == counts.n_cells() {
        return Err("no barcodes shared between the counts and --clusters".into());
    }
    let cells = if n_without == 0 { counts } else { counts.keep_cells(&keep) };
    let z = cells.barcodes.iter().map(|b| labels[b].clone()).collect();
    Ok((cells, z, n_without))
}

/// The files of a run, written into `out`; returns the tables' digests and what the two 10x directories hold.
/// Used by the command and by the in-memory test, so both routes write the same bytes.
pub fn write_outputs(d: &Decontaminated, out: &Path, threads: usize) -> Result<(Vec<(&'static str, String)>, output::Written), String> {
    output::write(d, out, threads).map_err(|e| format!("{}: {e}", out.display()))
}

fn parse_delta(s: &str) -> Result<[f64; 2], String> {
    let v: Vec<f64> = s.split(',').map(|t| t.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| "--delta: two numbers, A,B".to_string())?;
    match v.as_slice() {
        [a, b] if *a >= 0.0 && *b >= 0.0 && a.is_finite() && b.is_finite() => Ok([*a, *b]),
        _ => Err("--delta: two finite numbers >= 0, A,B".into()),
    }
}

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse_with_flags(argv, &SWITCHES)?;
    for (o, why) in LATER {
        if argv.iter().any(|a| a == &format!("--{o}")) {
            return Err(format!("--{o}: {why}"));
        }
    }
    args.only(&["counts", "clusters", "raw", "out", "max-iter", "delta", "no-estimate-delta", "convergence", "iter-loglik", "var-genes", "dbscan-eps", "seed", "threads"])?;
    let mut phases = Phases::new();
    let start_time = cli::utc_now();
    let counts_dir = args.path("counts")?;
    let clusters_path = args.get("clusters").map(Path::new).ok_or("--clusters is required: clustering on the fly comes in milestone M36, decontX's own clustering in M38")?;
    let raw_dir = args.get("raw").map(std::path::PathBuf::from);
    let out = args.path("out")?;
    let threads = cli::threads(&args)?;
    let mut params = Params::workflow();
    params.max_iter = args.number("max-iter", params.max_iter)?;
    if let Some(d) = args.get("delta") {
        params.delta = parse_delta(d)?;
    }
    params.estimate_delta = !args.flag("no-estimate-delta");
    params.convergence = args.number("convergence", params.convergence)?;
    params.iter_loglik = args.number("iter-loglik", params.iter_loglik)?;
    params.var_genes = args.number("var-genes", params.var_genes)?;
    params.dbscan_eps = args.number("dbscan-eps", params.dbscan_eps)?;
    params.seed = args.number("seed", params.seed)?;
    if params.max_iter == 0 {
        return Err("--max-iter: at least 1".into());
    }
    if params.iter_loglik == 0 {
        return Err("--iter-loglik: at least 1".into());
    }
    if !params.convergence.is_finite() {
        return Err("--convergence: a finite number".into());
    }
    if params.var_genes < 2 {
        return Err("--var-genes: an integer larger than 1".into());
    }
    if !(params.dbscan_eps >= 0.0) {
        return Err("--dbscan-eps: non-negative".into());
    }
    for f in [CONTAMINATION, PHI, ETA, LOGLIK, "summary.json", UNROUNDED, DECONTAMINATED] {
        if out.join(f).exists() {
            return Err(format!("{}: holds a previous run; choose another --out", out.display()));
        }
    }

    let labels = read_labels(clusters_path)?;
    let counts = Counts::read(&counts_dir).map_err(|e| e.to_string())?;
    let n_counts = counts.n_cells();
    let (cells, z, n_without) = cells_with_labels(counts, &labels)?;
    drop(labels);
    let raw = match &raw_dir {
        Some(d) => Some(Counts::read(d).map_err(|e| e.to_string())?),
        None => None,
    };
    phases.mark("load");
    let d = run(Cow::Owned(cells), raw.as_ref(), Labels::Given(z), &params, threads, &mut Marks { phases: &mut phases }).map_err(|e| e.to_string())?;
    drop(raw);
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let (digests, written) = write_outputs(&d, &out, threads)?;
    phases.mark("write");

    let mut result = result_json(&d, written.unrounded.field, written.decontaminated.field);
    if let Json::Object(items) = &mut result {
        items.push(("inputs".into(), Json::obj(vec![("counts_cells", Json::Int(n_counts as i64)), ("cells_without_label", Json::Int(n_without as i64)), ("cluster_source", Json::Str("given (--clusters)".into()))])));
        items.push(("files_sha256".into(), Json::obj(digests.iter().map(|(n, s)| (*n, Json::Str(s.clone()))).collect())));
    }
    let fingerprint = Json::parse(&crate::fingerprint::json()).unwrap_or(Json::Null);
    let parameters = Json::obj(vec![("decontx", params_json(&params))]);
    let dir_json = |name: &str, w: &scio::tenx::Written| {
        Json::obj(vec![("dir", Json::Str(name.into())), ("features", Json::Int(w.nrow as i64)), ("cells", Json::Int(w.ncol as i64)), ("entries", Json::Int(w.nnz as i64)), ("field", Json::Str(w.field.into()))])
    };
    let run_info = Json::obj(vec![
        ("kind", Json::Str("scrust decontx".into())),
        ("scrust_version", Json::Str(env!("CARGO_PKG_VERSION").into())),
        ("reproduces", Json::strs(&[decontx::REFERENCE])),
        ("counts", Json::Str(counts_dir.display().to_string())),
        ("clusters", Json::Str(clusters_path.display().to_string())),
        ("raw", raw_dir.as_ref().map(|p| Json::Str(p.display().to_string())).unwrap_or(Json::Null)),
        ("outdir", Json::Str(out.display().to_string())),
        ("parameters", parameters.clone()),
        ("threads", Json::Int(threads as i64)),
        ("decontaminated_unrounded", dir_json(UNROUNDED, &written.unrounded)),
        ("decontaminated", dir_json(DECONTAMINATED, &written.decontaminated)),
        ("start_time", Json::Str(start_time)),
        ("slurm_job_id", cli::env_json("SLURM_JOB_ID")),
        ("elapsed_s", Json::Num(phases.elapsed())),
        ("phases", phases.to_json()),
        ("peak_rss_kib", cli::peak_rss_kib().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null)),
        ("fingerprint", fingerprint),
    ]);

    // the manifest (C3f)
    let digest_dir = |option: &str, dir: &Path| -> Result<ProvInput, String> {
        let files = scio::tenx::input_files(dir).map_err(|e| e.to_string())?;
        ProvInput::digest(option, dir, &files.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())
    };
    let mut inputs = vec![digest_dir("counts", &counts_dir)?];
    inputs.push(ProvInput::digest("clusters", clusters_path.parent().unwrap_or(Path::new("")), &[clusters_path]).map_err(|e| e.to_string())?);
    if let Some(r) = &raw_dir {
        inputs.push(digest_dir("raw", r)?);
    }
    let mut m = Manifest::new(
        "decontx",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line: cli::command_line("decontx", argv),
            command: scio::manifest::canonical_command("decontx", argv, &["out", "threads"], &SWITCHES),
            inputs,
            reproduces: vec![decontx::REFERENCE.to_string()],
            parameters,
            seeds: Json::obj(vec![("decontX's seed (with_seed)", Json::Int(params.seed as i64))]),
        },
    );
    m.push(Manifest::summary_entry());
    m.push(
        Entry::new(CONTAMINATION, "decontx_contamination", "none", "tsv", "one row per cell, in input order: barcode, contamination (decontX's estimate), decontX_clusters (the labels renumbered 1..K by first appearance), theta (the native proportion), dropped (TRUE when the workflow's rounding left the cell with no counts)")
            .header(true)
            .rows(Ids::named("cells", CONTAMINATION, "barcode")),
    );
    for (f, role, what) in [(PHI, "decontx_phi", "phi, the native expression profile of each cluster"), (ETA, "decontx_eta", "eta, the contamination profile of each cluster (the background's, in every column, with --raw)")] {
        m.push(Entry::new(f, role, "none", "tsv", &format!("{what}: genes x K, id, symbol, then one column per cluster (decontX_clusters)")).header(true));
    }
    m.push(Entry::new(LOGLIK, "decontx_loglik", "none", "text", "the log-likelihoods decontX records (every iterLogLik iterations and at convergence), one per line"));
    let push_dir = |m: &mut Manifest, dir: &str, w: &scio::tenx::Written, roles: [&str; 3], what: &str| {
        let (mf, bf, ff) = (format!("{dir}/matrix.mtx.gz"), format!("{dir}/barcodes.tsv.gz"), format!("{dir}/features.tsv.gz"));
        let digest = |name: &str, e: Entry| -> Entry {
            let mut e = e;
            if let Some(f) = w.files.iter().find(|f| f.name == name) {
                e.bytes = Some(f.bytes);
                e.sha256 = Some(f.sha256.clone());
            }
            e
        };
        m.push(digest("matrix.mtx.gz", Entry::new(&mf, roles[0], "raw_counts", "matrix_market", what).shape(&[w.nrow, w.ncol]).nnz(w.nnz).rows(Ids::numbered("features", &ff, 2)).columns(Ids::numbered("cells", &bf, 1))));
        m.push(digest("barcodes.tsv.gz", Entry::new(&bf, roles[1], "none", "tsv", "the cells' barcodes, one per line, in input order").header(false)));
        m.push(digest("features.tsv.gz", Entry::new(&ff, roles[2], "none", "tsv", "the input's feature lines: id, name, type").header(false)));
    };
    push_dir(&mut m, UNROUNDED, &written.unrounded, ["decontaminated_unrounded", "decontaminated_unrounded_cells", "decontaminated_unrounded_features"], "decontX's decontXcounts, unrounded: every cell, the input's stored entries times their native probability (decontaminated counts on the raw count scale, not integers; MTX field real)");
    push_dir(&mut m, DECONTAMINATED, &written.decontaminated, ["raw_counts", "raw_counts_cells", "raw_counts_features"], "the decontaminated counts as the workflow keeps them: drop0(round(decontXcounts)) without the cells left with no counts (integers on the raw count scale; the saved object's RNA counts)");
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    let files = cli::finish_manifest(&out, &mut m, threads)?;
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", files)]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    eprintln!(
        "scrust decontx: {} cells ({} without a label left out), K {}, {} iterations{}, delta {}, {} dropped by the rounding; .Random.seed after rbeta {}; {:.1} s, {} threads, peak RSS {:.2} GiB",
        d.n_cells(),
        n_without,
        d.k,
        d.iteration,
        if d.converged { "" } else { " (not converged)" },
        d.delta.iter().map(|&v| scio::fmt17(v)).collect::<Vec<_>>().join(","),
        d.n_dropped(),
        &rng_digest(&d.rng_after_rbeta)[..12],
        phases.elapsed(),
        threads,
        cli::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
