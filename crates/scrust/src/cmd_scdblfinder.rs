//! `scrust scdblfinder`: scDblFinder 1.24.10 as the workflow's `scdblfinder.R` calls it (docs/PLAN.md
//! D1, D3; milestone M23): `set.seed(12345)`, then `scDblFinder(sce, BPPARAM = SerialParam())`, every
//! stage computed by Rust, through the library entry point [`scdblfinder::run::run`]. The command
//! reads the counts, calls it and writes its result: a thin read-call-write layer (A3).
//!
//! With `--recluster` (milestone M24), the singlets then go from memory to the clustering chain,
//! as `scdblfinder.R` re-clusters them before saving, and `singlets_clusters/` gets what
//! `scrust cluster --counts <out>/singlets` writes ([`crate::recluster`], shared with
//! `scrust doubletfinder`).

use crate::cli::{self, Args, Phases};
use crate::recluster::{nested_entry, nested_result, Recluster, SINGLETS_CLUSTERS};
use scdblfinder::output;
use scdblfinder::run::{run, Called, Observer, Params, Route};
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::Json;
use std::borrow::Cow;
use std::path::Path;

/// The singlets' directory.
pub const SINGLETS: &str = "singlets";

pub const USAGE: &str = "\
Usage: scrust scdblfinder --counts <10x dir> --out <dir> [--input-assay rna|sct] [--sct-params <file.toml>]
                          [--params <file.toml>] [--seed 12345] [--xgb-threads 1] [--threads N]
                          [--recluster [--recluster-preset workflow] [--recluster-params <file.toml>]
                                       [--recluster-export] [--recluster-metadata <tsv>]]

scDblFinder 1.24.10 as the workflow's scdblfinder.R calls it (docs/PLAN.md D1): set.seed(12345),
then scDblFinder(sce, BPPARAM = SerialParam()) on the single-sample, cluster-free path, with the
path of xgboost 3.2.0.1 it reaches, every stage computed by Rust: the input checks, the
features, the artificial doublets and their Poisson resampling from R's random-number stream,
cxds2, the normalisation and the PCA (irlba, implicit centring), Annoy's neighbours and the kNN
features, the three rounds of xgboost's cross-validated training, the thresholds and the calls.
The PCA's products are the OpenBLAS calls R makes, so the results are R's bit for bit under the
OpenBLAS kernel R ran with (OPENBLAS_CORETYPE; see env.sh).

  --counts <dir>          10x Matrix Market directory: matrix.mtx(.gz), barcodes.tsv(.gz),
                          features.tsv(.gz): the RNA counts, stored zeros kept. The features'
                          second field names the rows (selected_features.tsv)
  --out <dir>             output directory (must not hold a previous run)
  --input-assay <assay>   rna (default): scDblFinder on the counts given, the fixed workflow's
                          call (as.SingleCellExperiment(seurat, assay = \"RNA\")); sct: on
                          SCTransform's corrected counts made from them in this process, the
                          workflow's call before its fix (the SCT assay was the default), for
                          the interim check against the outputs saved then. The corrected
                          counts are never written as count data; singlets/ holds the RNA
                          counts on both routes
  --sct-params <file>     with --input-assay sct: SCTransform's parameters, as scrust cluster
                          --params reads its [sctransform] section (default: the workflow's,
                          seed.use 12345; vars.to.regress is not supported here)
  --params <file>         scDblFinder's arguments, by R's names, in a [scdblfinder] section:
                          nfeatures (1352), dims (20), includePCs (19), k (none: the default
                          ks), artificialDoublets (none), dbr (none), dbr.sd (none),
                          dbr.per1k (0.008), iter (3), unident.th (0.2),
                          removeUnidentifiable (true), nrounds (0.25), max_depth (4)
  --seed N                set.seed(N) before the call (default 12345, the workflow's)
  --xgb-threads N         the thread count whose sums xgboost's port reproduces: xgboost's
                          node statistics are summed per thread, so its trees depend on it
                          (default 1, as every production job ran)
  --threads N             threads for the port's own work, xgboost's training included (the
                          five CV folds at once, the split search by feature, the rows; default:
                          SLURM_CPUS_PER_TASK, else 1); the results do not depend on it

Re-clustering the singlets (--recluster; M24): after the calls, the singlets are clustered in
this process, from memory, as the workflow's scdblfinder.R re-clusters them before saving
(SCTransform, require_min_cells_for_pca(context = \"scdblfinder\"), RunPCA, FindNeighbors,
FindClusters, add_silhouette_to_metadata; RunUMAP changes nothing downstream and is left out).
singlets_clusters/ holds what scrust cluster --counts <out>/singlets writes, byte for byte, apart
from the timings and the command line in its summary.json. The workflow's nclusters.txt and
cluster_ids.txt are its levels (seurat_clusters_levels.txt).
  --recluster-preset <name>   workflow (default) or seurat
  --recluster-params <file>   a parameter file, as scrust cluster --params reads it
  --recluster-export          also the export, as scrust cluster --export writes it (counts/: a
                              copy of singlets/; sct/: SCTransform's normalised data; README.txt)
  --recluster-metadata <tsv>  scrust cluster's --metadata for the singlets (by barcode), as
                              percent.mt or other columns for vars.to.regress

Outputs: cells.tsv (barcode, scDblFinder.class, .score, .weighted and .cxds_score per cell, the
columns the call adds), table.tsv (returnType = \"table\"'s table, the artificial doublets
included), selected_features.tsv (rowData's scDblFinder.selected), messages.tsv (the call's
messages and warnings, as the workflow's log holds them), summary.json (\"result\": the numbers
R's reference script records, each round's exclusions, training rows and rounds, the threshold,
the calls and the files' digests; \"run\": parameters, versions, timings and peak memory per
phase; \"files\": the manifest), and singlets/: the RNA counts without the cells called doublets,
as a new 10x directory (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz), every kept column
exactly as stored, in input order. With --recluster, singlets_clusters/ (a nested scrust
cluster output, listed in the manifest by its own summary.json). The doubles are written as
%.17g, as R's reference script writes them, so runs compare file to file.
";

/// The switches (options without a value).
const SWITCHES: [&str; 2] = ["recluster", "recluster-export"];

/// The phases of the run, on the command's clock.
struct Marks<'a> {
    phases: &'a mut Phases,
}

impl Observer for Marks<'_> {
    fn phase(&mut self, name: &str) {
        self.phases.mark(name);
    }
}

/// scDblFinder's arguments from a `[scdblfinder]` section, by R's names.
pub fn params_from_toml(text: &str, p: &mut Params) -> Result<(), String> {
    let t = scio::toml::parse(text).map_err(|e| format!("--params: {e}"))?;
    let Some(sec) = t.get("scdblfinder").and_then(|v| v.as_table()) else {
        return Err("--params: no [scdblfinder] section".into());
    };
    let num = |k: &str| -> Result<f64, String> { sec.get(k).and_then(|v| v.as_f64()).ok_or(format!("--params: {k} must be a number")) };
    let count = |k: &str| -> Result<usize, String> {
        let v = num(k)?;
        if v < 0.0 || v.fract() != 0.0 {
            return Err(format!("--params: {k} must be a whole number"));
        }
        Ok(v as usize)
    };
    for k in sec.keys().map(str::to_string).collect::<Vec<_>>() {
        match k.as_str() {
            "nfeatures" => p.nfeatures = count(&k)?,
            "dims" => p.dims = count(&k)?,
            "includePCs" => p.include_pcs = count(&k)?,
            "k" => {
                let a = sec.get("k").and_then(|v| v.as_array()).ok_or("--params: k must be an array of whole numbers")?;
                p.k = Some(a.iter().map(|v| v.as_f64().filter(|x| *x >= 1.0 && x.fract() == 0.0).map(|x| x as usize).ok_or("--params: k must be an array of whole numbers")).collect::<Result<_, _>>()?);
            }
            "artificialDoublets" => p.artificial_doublets = Some(num(&k)?),
            "dbr" => p.score.dbr = Some(num(&k)?),
            "dbr.sd" => p.score.dbr_sd = Some(num(&k)?),
            "dbr.per1k" => p.score.dbr_per1k = num(&k)?,
            "iter" => p.score.iter = count(&k)?,
            "unident.th" => p.score.unident_th = num(&k)?,
            "removeUnidentifiable" => p.score.remove_unidentifiable = sec.get(&k).and_then(|v| v.as_bool()).ok_or("--params: removeUnidentifiable must be true or false")?,
            "nrounds" => p.score.xgb.nrounds = num(&k)?,
            "max_depth" => p.score.xgb.booster.max_depth = count(&k)? as i32,
            other => return Err(format!("--params: unknown argument '{other}'")),
        }
    }
    if p.dims < 2 {
        return Err("--params: dims must be at least 2".into());
    }
    Ok(())
}

fn params_json(p: &Params) -> Json {
    let opt = |v: Option<f64>| v.map(Json::Num).unwrap_or(Json::Null);
    Json::obj(vec![
        ("seed", Json::Int(p.seed as i64)),
        ("nfeatures", Json::Int(p.nfeatures as i64)),
        ("dims", Json::Int(p.dims as i64)),
        ("includePCs", Json::Int(p.include_pcs as i64)),
        ("k", p.k.as_ref().map(|k| Json::Vector(k.iter().map(|&v| Json::Int(v as i64)).collect())).unwrap_or(Json::Null)),
        ("artificialDoublets", opt(p.artificial_doublets)),
        ("dbr", opt(p.score.dbr)),
        ("dbr.sd", opt(p.score.dbr_sd)),
        ("dbr.per1k", Json::Num(p.score.dbr_per1k)),
        ("iter", Json::Int(p.score.iter as i64)),
        ("unident.th", Json::Num(p.score.unident_th)),
        ("removeUnidentifiable", Json::Bool(p.score.remove_unidentifiable)),
        ("nrounds", Json::Num(p.score.xgb.nrounds)),
        ("max_depth", Json::Int(p.score.xgb.booster.max_depth as i64)),
        ("xgb_threads", Json::Int(p.score.xgb.booster.threads as i64)),
    ])
}

/// The files of a run, written into `out` (the tables and `singlets/`), and its manifest's entries;
/// returns the tables' digests and what `singlets/` holds. Used by the command and by the in-memory
/// test, so both routes write the same bytes.
pub fn write_outputs(c: &Called, out: &Path, threads: usize) -> Result<(Vec<(&'static str, String)>, scio::tenx::Written), String> {
    let digests = output::write_tables(c, out).map_err(|e| format!("{}: {e}", out.display()))?;
    let software = format!("scrust {} scdblfinder", env!("CARGO_PKG_VERSION"));
    let written = c.singlets.write(&out.join(SINGLETS), &software, threads).map_err(|e| format!("{}: {e}", out.join(SINGLETS).display()))?;
    Ok((digests, written))
}

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse_with_flags(argv, &SWITCHES)?;
    args.only(&["counts", "out", "input-assay", "sct-params", "params", "seed", "xgb-threads", "threads", "recluster", "recluster-preset", "recluster-params", "recluster-export", "recluster-metadata"])?;
    let re = Recluster::from_args(&args)?;
    let mut phases = Phases::new();
    let start_time = cli::utc_now();
    let counts_dir = args.path("counts")?;
    let out = args.path("out")?;
    let threads = cli::threads(&args)?;
    let xgb_threads: usize = args.number("xgb-threads", 1)?;
    if xgb_threads == 0 {
        return Err("--xgb-threads: at least 1".into());
    }
    let mut params = Params::scdblfinder(xgb_threads);
    params.seed = args.number("seed", 12345)?;
    if let Some(f) = args.get("params") {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
        params_from_toml(&text, &mut params)?;
    }
    let route = match args.get("input-assay").unwrap_or("rna") {
        "rna" => {
            if args.get("sct-params").is_some() {
                return Err("--sct-params goes with --input-assay sct".into());
            }
            Route::Rna
        }
        "sct" => {
            let cp = match args.get("sct-params") {
                None => cluster::ChainParams::workflow(),
                Some(f) => {
                    let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
                    let preset = if text.contains("preset") { None } else { Some("workflow") };
                    cluster::chain_params::build_in(preset, Some(&text), Path::new(f).parent(), &[]).map_err(|e| e.replace("--params", "--sct-params"))?
                }
            };
            if cp.needs_covariates() {
                return Err("--sct-params: vars.to.regress and percent.mt are not supported on the SCT route".into());
            }
            Route::Sct(cp.sct)
        }
        other => return Err(format!("--input-assay: rna or sct, not '{other}'")),
    };
    for f in [output::CELLS, output::TABLE, "summary.json", SINGLETS, SINGLETS_CLUSTERS] {
        if out.join(f).exists() {
            return Err(format!("{}: holds a previous run; choose another --out", out.display()));
        }
    }

    let counts = scio::Counts::read(&counts_dir).map_err(|e| e.to_string())?;
    phases.mark("load");
    let called = run(Cow::Owned(counts), &params, &route, threads, &mut Marks { phases: &mut phases }).map_err(|e| e.to_string())?;
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let (digests, written) = write_outputs(&called, &out, threads)?;
    phases.mark("write");

    let mut result = output::result_json(&called, &digests);
    let rounds: Vec<String> = called.scored.rounds.iter().map(|r| r.excluded.len().to_string()).collect();
    let (route_name, n_real, n_artificial, threshold, n_doublets) = (called.route, called.table.n_real, called.n_artificial, called.scored.threshold, called.n_doublets());
    // singlets_clusters/: the singlets, handed over in memory, through the chain's entry point, written as
    // scrust cluster --counts <out>/singlets writes them (scdblfinder.R's steps after the calls); the
    // rest of the call's result is freed first, so the peak is the larger of the two steps'
    let re_done = match &re {
        Some(r) => {
            let singlets = called.singlets;
            Some(r.run(singlets, &written, &out, SINGLETS, cli::command_line("scdblfinder", argv), "scdblfinder", threads, &mut phases)?)
        }
        None => {
            drop(called);
            None
        }
    };
    let fingerprint = Json::parse(&crate::fingerprint::json()).unwrap_or(Json::Null);
    let mut reproduces = vec![scdblfinder::REFERENCE];
    if matches!(route, Route::Sct(_)) || re.is_some() {
        reproduces.push(sctransform::REFERENCE);
    }
    if re.is_some() {
        reproduces.extend([pca::REFERENCE, neighbors::REFERENCE, cluster::REFERENCE]);
    }
    let mut parameters = vec![
        ("input_assay", Json::Str(route_name.into())),
        ("scdblfinder", params_json(&params)),
        ("params_file", args.get("params").map(|s| Json::Str(s.into())).unwrap_or(Json::Null)),
        ("sct_params_file", args.get("sct-params").map(|s| Json::Str(s.into())).unwrap_or(Json::Null)),
    ];
    if let Some(r) = &re {
        parameters.push(("recluster", r.parameters_json()));
    }
    let parameters = Json::obj(parameters);
    let mut run_items = vec![
        ("kind", Json::Str("scrust scdblfinder".into())),
        ("scrust_version", Json::Str(env!("CARGO_PKG_VERSION").into())),
        ("reproduces", Json::strs(&reproduces)),
        ("counts", Json::Str(counts_dir.display().to_string())),
        ("outdir", Json::Str(out.display().to_string())),
        ("parameters", parameters.clone()),
        ("threads", Json::Int(threads as i64)),
        (
            "singlets",
            Json::obj(vec![
                ("dir", Json::Str(SINGLETS.into())),
                ("features", Json::Int(written.nrow as i64)),
                ("cells", Json::Int(written.ncol as i64)),
                ("entries", Json::Int(written.nnz as i64)),
                ("field", Json::Str(written.field.into())),
            ]),
        ),
    ];
    if re.is_some() {
        run_items.push(("recluster", Recluster::run_json()));
    }
    run_items.extend([
        ("start_time", Json::Str(start_time)),
        ("slurm_job_id", cli::env_json("SLURM_JOB_ID")),
        ("elapsed_s", Json::Num(phases.elapsed())),
        ("phases", phases.to_json()),
        ("peak_rss_kib", cli::peak_rss_kib().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null)),
        ("fingerprint", fingerprint),
    ]);
    let run_info = Json::obj(run_items);

    // the manifest (C3f, M13)
    let mut inputs = vec![ProvInput::digest("counts", &counts_dir, &scio::tenx::input_files(&counts_dir).map_err(|e| e.to_string())?.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())?];
    for (option, file) in [("params", args.get("params")), ("sct-params", args.get("sct-params"))] {
        if let Some(f) = file {
            let p = Path::new(f);
            inputs.push(ProvInput::digest(option, p.parent().unwrap_or(Path::new("")), &[p]).map_err(|e| e.to_string())?);
        }
    }
    if let Some(r) = &re {
        inputs.extend(r.inputs()?);
    }
    let mut seeds = vec![("set.seed before scDblFinder", Json::Int(params.seed as i64)), ("xgboost seed (every booster)", Json::Int(0))];
    if let Route::Sct(p) = &route {
        seeds.push(("SCTransform seed.use", p.seed_use.map(|s| Json::Int(s as i64)).unwrap_or(Json::Null)));
    }
    if let Some(r) = &re {
        seeds.push(("re-clustering the singlets", crate::cmd_cluster::seeds_json(&r.params)));
    }
    let mut m = Manifest::new(
        "scdblfinder",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line: cli::command_line("scdblfinder", argv),
            command: scio::manifest::canonical_command("scdblfinder", argv, &["out", "threads"], &SWITCHES),
            inputs,
            reproduces: reproduces.iter().map(|s| s.to_string()).collect(),
            parameters,
            seeds: Json::obj(seeds),
        },
    );
    m.push(Manifest::summary_entry());
    let cells = |f: &str| Ids::named("cells", f, "barcode");
    m.push(Entry::new(output::CELLS, "doublet_calls", "none", "tsv", "every input cell: barcode, scDblFinder.class (singlet or doublet), scDblFinder.score, scDblFinder.weighted, scDblFinder.cxds_score, as scDblFinder adds them").header(true).rows(cells(output::CELLS)));
    m.push(Entry::new(output::TABLE, "doublet_table", "none", "tsv", "scDblFinder's table (returnType = \"table\"): the real cells (by barcode), then the artificial doublets (rDbl.1, ...), with the kNN features, the sizes, cxds_score, include.in.training, score and class").header(true));
    m.push(Entry::new(output::SELECTED, "doublet_selected_features", "none", "tsv", "each row of the counts scDblFinder was given (by name), and whether its features selection kept it (rowData's scDblFinder.selected)").header(true));
    m.push(Entry::new(output::MESSAGES, "messages", "none", "tsv", "the call's messages and warnings, in order: message or warning, a tab, the text").header(false));
    let (mf, bf, ff) = (format!("{SINGLETS}/matrix.mtx.gz"), format!("{SINGLETS}/barcodes.tsv.gz"), format!("{SINGLETS}/features.tsv.gz"));
    let digest = |name: &str, e: Entry| -> Entry {
        let mut e = e;
        if let Some(f) = written.files.iter().find(|f| f.name == name) {
            e.bytes = Some(f.bytes);
            e.sha256 = Some(f.sha256.clone());
        }
        e
    };
    m.push(digest("matrix.mtx.gz", Entry::new(&mf, "raw_counts", "raw_counts", "matrix_market", "the singlets' counts: the input RNA counts without the cells called doublets, every kept column exactly as stored (a new 10x directory, Cell Ranger's layout)").shape(&[written.nrow, written.ncol]).nnz(written.nnz).rows(Ids::numbered("features", &ff, 2)).columns(Ids::numbered("cells", &bf, 1))));
    m.push(digest("barcodes.tsv.gz", Entry::new(&bf, "raw_counts_cells", "none", "tsv", "the singlets' barcodes, one per line, in input order").header(false)));
    m.push(digest("features.tsv.gz", Entry::new(&ff, "raw_counts_features", "none", "tsv", "the input's feature lines: id, name, type").header(false)));
    if re.is_some() {
        m.push(nested_entry(SINGLETS_CLUSTERS, "the singlets re-clustered, as scdblfinder.R does before saving: what scrust cluster --counts singlets/ writes; a nested scrust output, whose own manifest (this file) lists its files"));
    }
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    let files = cli::finish_manifest(&out, &mut m, threads)?;
    if let (Json::Object(items), Some(d)) = (&mut result, &re_done) {
        items.push(("recluster".into(), nested_result(SINGLETS_CLUSTERS, &d.chain)));
    }
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", files)]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    eprintln!(
        "scrust scdblfinder: {} route, {} cells, {} artificial doublets; excluded per round {}; threshold {}; {} doublets; {}/: {} singlets, {} entries;{} {:.1} s, {} threads, peak RSS {:.2} GiB",
        route_name,
        n_real,
        n_artificial,
        rounds.join(", "),
        scio::fmt17(threshold),
        n_doublets,
        SINGLETS,
        written.ncol,
        written.nnz,
        re_done.as_ref().map(|d| format!(" {SINGLETS_CLUSTERS}/: {} clusters;", d.chain.clusters.seurat_clusters.levels.len())).unwrap_or_default(),
        phases.elapsed(),
        threads,
        cli::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
