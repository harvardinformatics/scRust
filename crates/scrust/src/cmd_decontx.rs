//! `scrust decontx`: decontX 1.8.0's `decontX` as the workflow's `decontx.R` calls it (docs/PLAN.md F1, F3;
//! milestone M35): the cells' clusters given, the raw matrix's other barcodes as the background, every default,
//! then the script's `drop0(round())` and the cells left with no counts, every stage computed by Rust through
//! the library entry point [`decontx::run::run`]. The command reads the counts, the background and the labels,
//! calls it and writes its result: a thin read-call-write layer (A3).
//!
//! Milestone M36 adds the clustering chain (C3h), twice, as in `scrust doubletfinder` and `scrust emptydrops`:
//!
//! - **clustering on the fly** (source (b), decision F-1): given no `--clusters`, the cells are clustered first
//!   with the workflow's preset and `percent.mt`, as `tenx2seuratrds.R` and `emptydrops.R` clustered the base
//!   objects whose labels the workflow hands decontX, and the labels go to decontX in memory. The clustering is
//!   written to `clusters/` (labels only: the scores are not computed unless a parameter file asks for them);
//! - **`--cluster`:** after the call, the decontaminated, rounded cells go from memory to the chain, as
//!   `decontx.R` clusters them before saving (`CreateSeuratObject`, `percent.mt`, SCTransform,
//!   `require_min_cells_for_pca(context = "decontx")`, RunPCA, FindNeighbors, FindClusters,
//!   `add_silhouette_to_metadata`), and `decontaminated_clusters/` gets what `scrust cluster --counts
//!   <out>/decontaminated --preset workflow --percent-mt` writes ([`crate::recluster`]).
//!
//! Both are nested outputs. At each hand-off the step before is freed and the allocator settled, so the peak is
//! the largest step's: clustering on the fly gives the chain the counts to own (it frees them stage by stage, as
//! `scrust cluster` does) and reads them again for decontX.

use crate::cli::{self, Args, Phases};
use crate::cmd_cluster::{self, Record, Settings};
use crate::recluster::{chain_params_of, equivalent_command_with, nested_entry, nested_result, Recluster};
use cluster::chain::{self, Clustered, Options};
use cluster::chain_output::Writer;
use decontx::output::{self, result_json, rng_digest, CONTAMINATION, DECONTAMINATED, ETA, LOGLIK, PHI, UMAP, UNROUNDED};
use decontx::run::{run_with_sums, BackgroundSums, Decontaminated, Labels, Observer, Params};
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::{Counts, Json};
use std::borrow::Cow;
use std::collections::HashMap;
use std::path::Path;

/// The switches (options without a value).
const SWITCHES: [&str; 5] = ["no-estimate-delta", "cluster", "cluster-export", "umap", "own-clusters"];

/// Clustering on the fly's directory (C3h).
pub const CLUSTERS: &str = "clusters";

/// The decontaminated cells' clustering (`--cluster`).
pub const DECONTAMINATED_CLUSTERS: &str = "decontaminated_clusters";

/// Options of the plan's command (docs/PLAN.md F3) that later milestones add.
const LATER: [(&str, &str); 1] = [("batch", "batches are not part of Step 5 (docs/PLAN.md F6)")];

pub const USAGE: &str = "\
Usage: scrust decontx --counts <10x dir> [--clusters <tsv> | --own-clusters] [--raw <10x raw dir>] --out <dir>
                      [--max-iter 500] [--delta 10,10] [--no-estimate-delta] [--convergence 0.001]
                      [--iter-loglik 10] [--var-genes 5000] [--dbscan-eps 1] [--seed 12345] [--umap]
                      [--cluster [--cluster-export]] [--cluster-preset workflow]
                      [--cluster-params <file.toml>] [--cluster-metadata <tsv>] [--mt-genes <file>]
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
                     appearance). Without it (or --own-clusters), the cells are clustered on the
                     fly (below)
  --own-clusters     decontX's own clustering (milestone M38), as decontX(z = NULL) does: its UMAP
                     (as --umap; umap.tsv is written), then dbscan::dbscan(umap, eps) with eps cut by
                     a quarter while one label results (at most nine calls, minPts 5, the noise label
                     0 counted as a cluster). If every call gives one label, decontX falls back to
                     stats::kmeans(t(logcounts), 2), which stops in R on the sparse counts
                     (\"argument is not a matrix\"); the command stops there too. It is also
                     the workflow's fallback when --clusters or clustering on the fly gives fewer
                     than two clusters. DBSCAN runs on the UMAP, so its clusters are R's under R's
                     kernel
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
  --umap             also decontX's UMAP (milestone M37), which decontX always computes but which
                     nothing uses when the clusters are given (decision F-3): logNormCounts, the
                     varGenes genes of largest rowVars, uwot's umap (PCA to 50 dimensions with
                     irlba, 15 neighbours by FNN's kd-tree below 4,096 cells or Annoy, the fuzzy
                     graph, the spectral initialisation with RSpectra, the float SGD), inside
                     with_seed(seed). The PCA goes through OpenBLAS: the layout is R's under
                     R's kernel, and may differ under another, as R's own does
  --var-genes N      varGenes: the UMAP's genes (default 5000)
  --dbscan-eps X     dbscanEps (default 1): DBSCAN's first eps in decontX's own clustering
  --seed N           decontX's seed: with_seed(N) around the call (default 12345)
  --threads N        threads for the EM's E-step (split by clusters), the decontaminated counts
                     and the clustering chain (default: SLURM_CPUS_PER_TASK, else 1); the
                     results do not depend on it
decontX needs at least two clusters. As decontx.R does, labels with fewer than two (given or
clustered on the fly) fall back to decontX's own clustering, which the summary records.

The clustering chain (docs/PLAN.md C3h; milestone M36), as scrust cluster runs it:
  clustering on the fly (without --clusters): the cells are clustered first, as the workflow's
     tenx2seuratrds.R and emptydrops.R clustered the base objects whose labels decontx.R hands
     decontX (scrust cluster --counts <counts> --preset workflow --percent-mt), and decontX
     takes the labels from memory. clusters/ holds them as scrust cluster writes its labels
     (seurat_clusters.tsv, seurat_clusters_levels.txt, metadata.tsv), without the silhouette
     and purity unless a --cluster-params file sets stats
  --cluster          after the call, the decontaminated cells go from memory to the chain, as
                     decontx.R clusters them before saving (CreateSeuratObject, percent.mt,
                     SCTransform, require_min_cells_for_pca(context = \"decontx\"), RunPCA,
                     FindNeighbors, FindClusters, add_silhouette_to_metadata; RunUMAP changes
                     nothing downstream and is left out). decontaminated_clusters/ holds what
                     scrust cluster --counts <out>/decontaminated --preset workflow --percent-mt
                     writes, byte for byte, apart from the timings and the command line in its
                     summary.json. The workflow's nclusters.txt and cluster_ids.txt are its levels
  --cluster-export   with --cluster: also the export, as scrust cluster --export writes it
  --cluster-preset <name>   workflow (default) or seurat, for both
  --cluster-params <file>   a parameter file, as scrust cluster --params reads it, for both
  --cluster-metadata <tsv>  scrust cluster's --metadata (by barcode), for columns of
                            vars.to.regress, for both
  --mt-genes <file>         percent.mt's features by id, as scrust cluster --mt-genes (default:
                            the workflow's pattern, \"(?i)^mt-\" on Seurat's row names), for both

Outputs: contamination.tsv (one row per cell: barcode, contamination, decontX_clusters (the
renumbered labels), theta, dropped: TRUE when the rounding left the cell with no counts),
phi.tsv.gz and eta.tsv.gz (genes x K: id, symbol, then one column per cluster; eta's columns
are equal with a background), loglik.txt (the log-likelihoods, one per line), with --umap or decontX's own clustering
umap.tsv (barcode, DecontX_UMAP_1, DecontX_UMAP_2), summary.json
(\"result\": the cells, K, the source of the clusters (with decontX's own: each DBSCAN call),
the iterations, delta, the log-likelihoods, the background's barcodes
and total, the counts' facts, the dropped cells, the digests of R's .Random.seed, and what
clusters/ and decontaminated_clusters/ hold; \"run\": parameters, versions, timings and peak
memory per phase; \"files\": the manifest, which lists the nested outputs by their own
summary.json), and two 10x directories, each with the input's feature lines:
  decontaminated_unrounded/  decontX's decontXcounts as decontX returns them: every cell, the
                             input's stored entries, unrounded (MTX field real, values %.17g).
                             Decontaminated counts on the raw count scale, NOT integers
  decontaminated/            the workflow's drop0(round(decontXcounts)) without the cells left
                             with no counts: integers on the raw count scale, what the workflow's
                             saved object holds as its RNA counts, and what the doublet callers
                             read on this arm
With clustering on the fly, clusters/; with --cluster, decontaminated_clusters/ (nested scrust
cluster outputs). The doubles are written as %.17g, as R's reference script writes them, so runs
compare file to file.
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
/// The background's sums ([`BackgroundSums`]), gathered while the raw matrix is read, which is not held: the
/// matrix's text arrives as a stream, its entries are added as they come. When the file's entries are not in
/// column-major order with increasing rows (Cell Ranger's are), their stored order is not the file's, and the
/// matrix is read whole and added in stored order instead.
fn background_sums(dir: &Path, cells: &[String]) -> std::io::Result<BackgroundSums> {
    let barcodes = scio::tenx::read_barcodes(dir)?;
    let features = scio::tenx::read_lines(&scio::tenx::find(dir, "features.tsv")?)?;
    let mut sums = BackgroundSums::new(cells, &barcodes, features);
    let (nrow, ncol) = (sums.rowsum.len(), barcodes.len());
    let mut check = |s: &scio::sparse::MtxShape| {
        if (s.nrow, s.ncol) == (nrow, ncol) {
            Ok(())
        } else {
            Err(std::io::Error::new(std::io::ErrorKind::InvalidData, format!("{}: the matrix is {} x {}, with {nrow} features and {ncol} barcodes", dir.display(), s.nrow, s.ncol)))
        }
    };
    let (_, sorted) = scio::sparse::read_mtx_stream(dir, &mut check, &mut |r, c, x| sums.add(r, c, x))?;
    if sorted {
        return Ok(sums);
    }
    Ok(BackgroundSums::from_counts(&Counts::read(dir)?, cells))
}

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


/// The clustering chain's phases on the command's clock, under a prefix.
struct ChainMarks<'a> {
    phases: &'a mut Phases,
    prefix: &'static str,
}

impl cluster::chain::Observer for ChainMarks<'_> {
    fn phase(&mut self, name: &str) {
        self.phases.mark(&format!("{}{name}", self.prefix));
    }
}

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse_with_flags(argv, &SWITCHES)?;
    for (o, why) in LATER {
        if argv.iter().any(|a| a == &format!("--{o}")) {
            return Err(format!("--{o}: {why}"));
        }
    }
    args.only(&[
        "counts", "clusters", "own-clusters", "raw", "out", "max-iter", "delta", "no-estimate-delta", "convergence", "iter-loglik", "var-genes", "dbscan-eps", "seed", "threads",
        "cluster", "cluster-preset", "cluster-params", "cluster-export", "cluster-metadata", "mt-genes", "umap",
    ])?;
    let mut phases = Phases::new();
    let start_time = cli::utc_now();
    let counts_dir = args.path("counts")?;
    let clusters_path = args.get("clusters").map(Path::new);
    let own_asked = args.flag("own-clusters");
    if own_asked && clusters_path.is_some() {
        return Err("--clusters and --own-clusters: one source of clusters".into());
    }
    let on_the_fly = clusters_path.is_none() && !own_asked;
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
    params.umap = args.flag("umap");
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
    // the chain's options: for clustering on the fly (without --clusters) and for --cluster
    if args.flag("cluster-export") && !args.flag("cluster") {
        return Err("--cluster-export goes with --cluster".into());
    }
    if !on_the_fly && !args.flag("cluster") {
        if let Some(o) = ["cluster-preset", "cluster-params", "cluster-metadata", "mt-genes"].into_iter().find(|o| args.get(o).is_some()) {
            return Err(format!("--{o}: for clustering on the fly (without --clusters) or --cluster"));
        }
    }
    let mt_genes = args.get("mt-genes").map(str::to_string);
    // clustering on the fly: the labels only (stats none), unless the parameter file sets stats
    let hook = if on_the_fly {
        let file_sets_stats = match args.get("cluster-params") {
            Some(f) => std::fs::read_to_string(f).map_err(|e| format!("--cluster-params {f}: {e}"))?.lines().any(|l| l.trim_start().starts_with("stats")),
            None => false,
        };
        let stats = if file_sets_stats { None } else { Some("none".to_string()) };
        let (mut p, preset, file) = chain_params_of(&args, "cluster", stats.as_deref())?;
        p.percent_mt = true;
        p.mt_genes = mt_genes.clone();
        Some((p, preset, file, stats))
    } else {
        None
    };
    let mut re = if args.flag("cluster") { Recluster::from_args_as(&args, "cluster", DECONTAMINATED_CLUSTERS)? } else { None };
    if let Some(r) = &mut re {
        // decontx.R computes percent.mt on the object (C3j): --percent-mt, with --mt-genes' ids
        r.params.percent_mt = true;
        r.more.push("--percent-mt".into());
        if let Some(f) = &mt_genes {
            r.params.mt_genes = Some(f.clone());
            r.more.extend(["--mt-genes".into(), f.clone()]);
        }
    }
    for f in [CONTAMINATION, PHI, ETA, LOGLIK, UMAP, "summary.json", UNROUNDED, DECONTAMINATED, CLUSTERS, DECONTAMINATED_CLUSTERS] {
        if out.join(f).exists() {
            return Err(format!("{}: holds a previous run; choose another --out", out.display()));
        }
    }
    let counts_digest = || -> Result<ProvInput, String> {
        let files = scio::tenx::input_files(&counts_dir).map_err(|e| e.to_string())?;
        ProvInput::digest("counts", &counts_dir, &files.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())
    };

    // the cells and their labels: given, or computed on the fly
    let counts = Counts::read(&counts_dir).map_err(|e| e.to_string())?;
    let n_counts = counts.n_cells();
    phases.mark("load");
    let mut hook_done: Option<(Json, usize)> = None;
    let (cells, z, n_without) = match clusters_path {
        None if own_asked => (counts, Vec::new(), 0),
        Some(cp) => {
            let labels = read_labels(cp)?;
            cells_with_labels(counts, &labels)?
        }
        None => {
            let (hp, preset, file, stats) = hook.as_ref().expect("clustering on the fly's parameters");
            let (cov, more) = cmd_cluster::read_covariates(hp, args.get("cluster-metadata"), &counts.barcodes).map_err(|e| format!("clustering on the fly: {e}"))?;
            // the chain owns the counts and frees each stage once the next has what it needs, so its peak is
            // scrust cluster's; decontX reads them again afterwards
            let mut marks = ChainMarks { phases: &mut phases, prefix: "clustering: " };
            let clustered = chain::cluster_counts_with(Cow::Owned(counts), hp, &cov, threads, Options::default(), &mut marks).map_err(|e| format!("clustering on the fly: {e}"))?;
            for n in &clustered.notes {
                eprintln!("scrust decontx: clustering on the fly: {n}");
            }
            let z = clustered.labels().label_strings();
            // clusters/: the labels computed, as a nested scrust cluster output
            let dir = out.join(CLUSTERS);
            std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
            let s = Settings { params: hp.clone(), threads, keep: false, export: false, dumps: None, purity_lists: false, annoy: false, log_norm: false };
            let mut provenance_inputs = vec![counts_digest()?];
            provenance_inputs.extend(more);
            let mut extra = vec!["--percent-mt".to_string()];
            if let Some(f) = &mt_genes {
                extra.extend(["--mt-genes".into(), f.clone()]);
            }
            let rec = Record {
                command_line: cli::command_line("decontx", argv),
                command: equivalent_command_with(&counts_dir, hp, preset, file.as_deref(), stats.as_deref(), args.get("cluster-metadata"), false, &extra),
                start_time: start_time.clone(),
                inputs: vec![("counts", Json::Str(counts_dir.display().to_string()))],
                provenance_inputs,
                counts_entries: Vec::new(),
                export_s: 0.0,
                metadata: args.get("cluster-metadata").map(str::to_string),
                stats_note: Vec::new(),
                notes: clustered.notes.clone(),
                size_factors: None,
            };
            let mut w = Writer::new(&dir, clustered.cells.clone(), threads);
            w.write_stages = false;
            w.write_clustered(&clustered).map_err(|e| e.to_string())?;
            let mut p = Phases::new();
            p.mark("load");
            let Clustered { chain: ch, .. } = clustered;
            let d = cmd_cluster::finish_run(&dir, "counts", &s, rec, w, ch, p)?;
            hook_done = Some((nested_result(CLUSTERS, &d.chain), d.chain.clusters.seurat_clusters.levels.len()));
            drop(d);
            phases.mark("clustering: write");
            // the hand-off to decontX: the clustering's memory goes back to the system (scio::memory)
            scio::memory::settle();
            phases.mark("clustering: settle");
            let counts = Counts::read(&counts_dir).map_err(|e| e.to_string())?;
            phases.mark("load again");
            (counts, z, 0)
        }
    };
    let raw = match &raw_dir {
        Some(d) => Some(background_sums(d, &cells.barcodes).map_err(|e| e.to_string())?),
        None => None,
    };
    phases.mark("load background");
    // decontx.R: z_use <- if (nlevels(z) >= 2) z else NULL, decontX's own clustering
    let distinct = z.iter().collect::<std::collections::HashSet<_>>().len();
    let fallback = !own_asked && distinct < 2;
    if fallback {
        eprintln!("scrust decontx: the {} labels have {distinct} cluster(s); decontX's own clustering instead, as decontx.R passes z = NULL", if on_the_fly { "clustered" } else { "given" });
    }
    let labels = if own_asked || fallback { Labels::Own } else { Labels::Given(z) };
    let d = run_with_sums(Cow::Owned(cells), raw, labels, &params, threads, &mut Marks { phases: &mut phases }).map_err(|e| e.to_string())?;
    let has_umap = d.umap.is_some();
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let (digests, written) = write_outputs(&d, &out, threads)?;
    phases.mark("write");

    let mut result = result_json(&d, written.unrounded.field, written.decontaminated.field);
    if let Json::Object(items) = &mut result {
        let source = match (own_asked, fallback, on_the_fly) {
            (true, _, _) => "decontX's own (--own-clusters)",
            (false, true, true) => "decontX's own (fallback: clustering on the fly gave one cluster)",
            (false, true, false) => "decontX's own (fallback: --clusters gave one cluster)",
            (false, false, true) => "clustered on the fly (clusters/)",
            (false, false, false) => "given (--clusters)",
        };
        items.push(("inputs".into(), Json::obj(vec![("counts_cells", Json::Int(n_counts as i64)), ("cells_without_label", Json::Int(n_without as i64)), ("cluster_source", Json::Str(source.into()))])));
        items.push(("files_sha256".into(), Json::obj(digests.iter().map(|(n, s)| (*n, Json::Str(s.clone()))).collect())));
        if let Some(u) = &d.umap {
            items.push((
                "umap".into(),
                Json::obj(vec![
                    ("genes", Json::Int(u.top.len() as i64)),
                    ("nn_method", Json::Str(u.nn_method.into())),
                    ("init", Json::Str(u.init_method.into())),
                    ("n_epochs", Json::Int(u.n_epochs as i64)),
                    ("edges", Json::Int(u.edges as i64)),
                    ("openblas_corename", Json::Str(rcompat::blas::corename())),
                ]),
            ));
        }
    }
    let own_note = d.own.as_ref().map(|o| format!(" (decontX's own: DBSCAN at eps {})", scio::fmt17(o.dbscan.last().map(|c| c.0).unwrap_or(f64::NAN))));
    let summary_line = format!(
        "{} cells ({} without a label left out), K {}{}, {} iterations{}, delta {}, {} dropped by the rounding; .Random.seed after rbeta {}",
        d.n_cells(),
        n_without,
        d.k,
        own_note.unwrap_or_default(),
        d.iteration,
        if d.converged { "" } else { " (not converged)" },
        d.delta.iter().map(|&v| scio::fmt17(v)).collect::<Vec<_>>().join(","),
        d.n_dropped(),
        &rng_digest(&d.rng_after_rbeta)[..12]
    );

    // decontaminated_clusters/: the decontaminated cells, handed over in memory, through the chain's entry point,
    // written as scrust cluster --counts <out>/decontaminated writes them (decontx.R's steps after the call); the
    // rest of decontX's result is freed first, so the peak is the larger of the two steps'
    let mut d = d;
    let decontaminated = std::mem::replace(&mut d.decontaminated, Counts { matrix: scio::CscMatrix::zeros(0, 0), barcodes: Vec::new(), feature_lines: Vec::new() });
    drop(d);
    let re_done = match &re {
        Some(r) => {
            scio::memory::settle();
            phases.mark("cluster: settle");
            Some(r.run(decontaminated, &written.decontaminated, &out, DECONTAMINATED, cli::command_line("decontx", argv), "decontx", threads, &mut phases)?)
        }
        None => {
            drop(decontaminated);
            None
        }
    };

    let fingerprint = Json::parse(&crate::fingerprint::json()).unwrap_or(Json::Null);
    let mut reproduces = vec![decontx::REFERENCE];
    if hook.is_some() || re.is_some() {
        reproduces.extend([sctransform::REFERENCE, pca::REFERENCE, neighbors::REFERENCE, cluster::REFERENCE]);
    }
    let mut parameters = vec![("decontx", params_json(&params))];
    if let Some((hp, preset, file, stats)) = &hook {
        let mut items = vec![
            ("preset", Json::Str(preset.clone())),
            ("params_file", file.clone().map(Json::Str).unwrap_or(Json::Null)),
            ("stats", stats.clone().map(Json::Str).unwrap_or(Json::Null)),
            ("parameters", cmd_cluster::params_json(hp)),
        ];
        if let Some(m) = args.get("cluster-metadata") {
            items.push(("metadata", Json::Str(m.into())));
        }
        parameters.push(("clustering", Json::obj(items)));
    }
    if let Some(r) = &re {
        let mut c = r.parameters_json();
        if let Json::Object(items) = &mut c {
            items.push(("mt_genes".into(), mt_genes.clone().map(Json::Str).unwrap_or(Json::Null)));
        }
        parameters.push(("cluster", c));
    }
    let parameters = Json::obj(parameters);
    let dir_json = |name: &str, w: &scio::tenx::Written| {
        Json::obj(vec![("dir", Json::Str(name.into())), ("features", Json::Int(w.nrow as i64)), ("cells", Json::Int(w.ncol as i64)), ("entries", Json::Int(w.nnz as i64)), ("field", Json::Str(w.field.into()))])
    };
    let run_info = Json::obj(vec![
        ("kind", Json::Str("scrust decontx".into())),
        ("scrust_version", Json::Str(env!("CARGO_PKG_VERSION").into())),
        ("reproduces", Json::strs(&reproduces)),
        ("counts", Json::Str(counts_dir.display().to_string())),
        ("clusters", clusters_path.map(|p| Json::Str(p.display().to_string())).unwrap_or(Json::Null)),
        ("raw", raw_dir.as_ref().map(|p| Json::Str(p.display().to_string())).unwrap_or(Json::Null)),
        ("outdir", Json::Str(out.display().to_string())),
        ("parameters", parameters.clone()),
        ("threads", Json::Int(threads as i64)),
        ("decontaminated_unrounded", dir_json(UNROUNDED, &written.unrounded)),
        ("decontaminated", dir_json(DECONTAMINATED, &written.decontaminated)),
        ("clustering", if on_the_fly { Json::obj(vec![("dir", Json::Str(CLUSTERS.into())), ("on_the_fly", Json::Bool(true))]) } else { Json::Null }),
        ("cluster", re.as_ref().map(|r| r.run_json_of()).unwrap_or(Json::Null)),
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
    let mut inputs = vec![counts_digest()?];
    if let Some(cp) = clusters_path {
        inputs.push(ProvInput::digest("clusters", cp.parent().unwrap_or(Path::new("")), &[cp]).map_err(|e| e.to_string())?);
    }
    if let Some(r) = &raw_dir {
        inputs.push(digest_dir("raw", r)?);
    }
    for (option, file) in [("cluster-params", args.get("cluster-params")), ("cluster-metadata", args.get("cluster-metadata")), ("mt-genes", args.get("mt-genes"))] {
        if let Some(f) = file {
            let p = Path::new(f);
            inputs.push(ProvInput::digest(option, p.parent().unwrap_or(Path::new("")), &[p]).map_err(|e| e.to_string())?);
        }
    }
    let mut seeds = vec![("decontX's seed (with_seed)", Json::Int(params.seed as i64))];
    if let Some((hp, ..)) = &hook {
        seeds.push(("clustering on the fly", cmd_cluster::seeds_json(hp)));
    }
    if let Some(r) = &re {
        seeds.push(("clustering the decontaminated cells", cmd_cluster::seeds_json(&r.params)));
    }
    let mut m = Manifest::new(
        "decontx",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line: cli::command_line("decontx", argv),
            command: scio::manifest::canonical_command("decontx", argv, &["out", "threads"], &SWITCHES),
            inputs,
            reproduces: reproduces.iter().map(|s| s.to_string()).collect(),
            parameters,
            seeds: Json::obj(seeds),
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
    if has_umap {
        m.push(
            Entry::new(UMAP, "decontx_umap", "none", "tsv", "decontX's UMAP (reducedDim decontX_UMAP), one row per cell: barcode, DecontX_UMAP_1, DecontX_UMAP_2")
                .header(true)
                .rows(Ids::named("cells", UMAP, "barcode")),
        );
    }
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
    if hook.is_some() {
        m.push(nested_entry(CLUSTERS, "clustering on the fly: the cells' clustering, whose labels decontX used (seurat_clusters.tsv, seurat_clusters_levels.txt), as scrust cluster --counts <counts> --percent-mt writes its labels and metadata.tsv; a nested scrust output, whose own manifest (this file) lists its files"));
    }
    if re.is_some() {
        m.push(nested_entry(DECONTAMINATED_CLUSTERS, "the decontaminated cells clustered, as decontx.R does before saving: what scrust cluster --counts decontaminated/ --preset workflow --percent-mt writes; a nested scrust output, whose own manifest (this file) lists its files"));
    }
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    let files = cli::finish_manifest(&out, &mut m, threads)?;
    if let Json::Object(items) = &mut result {
        if let Some((r, _)) = &hook_done {
            items.push(("clustering".into(), r.clone()));
        }
        if let Some(dd) = &re_done {
            items.push(("cluster".into(), nested_result(DECONTAMINATED_CLUSTERS, &dd.chain)));
        }
    }
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", files)]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    eprintln!(
        "scrust decontx: {summary_line};{}{} {:.1} s, {} threads, peak RSS {:.2} GiB",
        hook_done.as_ref().map(|(_, n)| format!(" {CLUSTERS}/: {n} clusters (on the fly);")).unwrap_or_default(),
        re_done.as_ref().map(|dd| format!(" {DECONTAMINATED_CLUSTERS}/: {} clusters;", dd.chain.clusters.seurat_clusters.levels.len())).unwrap_or_default(),
        phases.elapsed(),
        threads,
        cli::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
