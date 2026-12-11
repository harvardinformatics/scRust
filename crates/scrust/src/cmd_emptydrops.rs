//! `scrust emptydrops`: DropletUtils 1.30.0's `emptyDrops` as the workflow's `emptydrops.R` calls it
//! (docs/PLAN.md E1, E3; milestone M30): `set.seed(12345)`, `emptyDrops(counts(raw))` with every default,
//! and the cells at `FDR < 0.001`, every stage computed by Rust through the library entry point
//! [`emptydrops::run::run`]. The command reads the raw counts, calls it and writes its result: a thin
//! read-call-write layer (A3).
//!
//! With `--cluster` (milestone M31), the called cells then go from memory to the clustering chain, as
//! `emptydrops.R` clusters them before saving, and `cells_clusters/` gets what `scrust cluster --counts
//! <out>/cells --preset workflow --percent-mt` writes ([`crate::recluster`], shared with
//! `scrust doubletfinder --recluster` and `scrust scdblfinder --recluster`). With `--cluster-export`, the
//! saved object's own parts (option A, docs/PLAN.md E3) go with the export: scuttle's `logcounts` and
//! `sizeFactor` (`scrust cluster --log-norm-counts`) and the metadata columns `as.Seurat` and the script
//! add (`cells_metadata.tsv`, given as `--metadata`).

use crate::cli::{self, Args, Phases};
use crate::recluster::{nested_entry, nested_result, Recluster};
use emptydrops::output::{self, result_json, rng_digest, AMBIENT, TABLE};
use emptydrops::run::{run, Called, Observer, Params};
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::Json;
use std::borrow::Cow;
use std::path::Path;

/// The called cells' directory.
pub const CELLS: &str = "cells";

/// The called cells' clustering (`--cluster`).
pub const CELLS_CLUSTERS: &str = "cells_clusters";

/// The metadata columns of the saved object besides the clustering's (`--cluster-export`).
pub const CELLS_METADATA: &str = "cells_metadata.tsv";

/// The switches (options without a value).
const SWITCHES: [&str; 2] = ["cluster", "cluster-export"];

pub const USAGE: &str = "\
Usage: scrust emptydrops --raw <10x raw dir> --out <dir> [--lower 100] [--niters 10000] [--fdr 0.001]
                         [--seed 12345] [--threads N]
                         [--cluster [--cluster-preset workflow] [--cluster-params <file.toml>]
                                    [--cluster-export] [--cluster-metadata <tsv>]
                                    [--sample <id>] [--mt-genes <file>]]

DropletUtils 1.30.0's emptyDrops as the workflow's emptydrops.R calls it (docs/PLAN.md E1), with
edgeR 4.8.2, dqrng 0.3.2 and BH 1.90.0-1: set.seed(12345), then emptyDrops(counts(raw)) with every
default, then the cells at FDR < 0.001. Every stage is computed by Rust: the totals, the ambient
profile and edgeR's Good-Turing proportions, the multinomial log-probabilities, the Monte Carlo
p-values (dqrng's seeds from R's stream, pcg32, Boost's alias table), barcodeRanks' knee (retain),
Benjamini-Hochberg and the call. No BLAS is involved, so the results are R's bit for bit on any
machine.

  --raw <dir>      Cell Ranger's raw_feature_bc_matrix/ (matrix.mtx(.gz), barcodes.tsv(.gz),
                   features.tsv(.gz)): every barcode, every feature
  --out <dir>      output directory (must not hold a previous run)
  --lower N        emptyDrops' lower: the barcodes with at most this many counts make the ambient
                   profile and are not tested (default 100)
  --niters N       the Monte Carlo's iterations (default 10000)
  --fdr X          the cells are the barcodes with FDR < X (default 0.001, the workflow's cut since
                   pipeline 665b78d; it was 0.01 before). The table does not depend on it
  --seed N         set.seed(N) before the call (default 12345, the workflow's)
  --threads N      threads for the Monte Carlo's iterations (default: SLURM_CPUS_PER_TASK, else 1);
                   the results do not depend on it

emptyDrops' other arguments (retain, test.ambient, ignore, alpha, by.rank, known.empty,
barcode.args) stay at their defaults, as the workflow calls it.

Clustering the called cells (--cluster; M31): after the call, the cells go from memory to the
clustering chain, as the workflow's emptydrops.R clusters them before saving (logNormCounts,
as.Seurat, percent.mt, then SCTransform, require_min_cells_for_pca(context = \"emptydrops\"),
RunPCA, FindNeighbors, FindClusters, add_silhouette_to_metadata; RunUMAP changes nothing
downstream and is left out). cells_clusters/ holds what scrust cluster --counts <out>/cells
--preset workflow --percent-mt writes, byte for byte, apart from the timings and the command line
in its summary.json. The workflow's nclusters.txt and cluster_ids.txt are its levels.
  --cluster-preset <name>   workflow (default) or seurat
  --cluster-params <file>   a parameter file, as scrust cluster --params reads it
  --cluster-metadata <tsv>  scrust cluster's --metadata for the cells (by barcode), for columns of
                            vars.to.regress
  --mt-genes <file>         percent.mt's features by id, as scrust cluster --mt-genes (default: the
                            workflow's pattern, \"(?i)^mt-\" on Seurat's row names)
  --cluster-export          also the export, as scrust cluster --export --log-norm-counts writes it,
                            with the saved object's own parts (docs/PLAN.md E3, option A):
                            rna_logcounts.mtx.gz (scuttle's logNormCounts(), the object's RNA
                            data layer; NOT raw counts) and sizeFactor in metadata.tsv, and the
                            columns of cells_metadata.tsv (written here, given as --metadata):
                            nCount_originalexp, nFeature_originalexp, Sample (with --sample) and
                            Barcode
  --sample <id>             the Sample column (the workflow's sample id), with --cluster-export

Outputs: emptydrops.tsv.gz (emptyDrops' DataFrame, one row per barcode in input order: barcode,
Total, LogProb, PValue, Limited, FDR; NA for the barcodes not tested), ambient.tsv (the metadata's
ambient proportions, one row per kept gene: its row in the input, id, symbol, name as
emptydrops.R gives it (make.unique), proportion), summary.json (\"result\": the counts of barcodes,
tested, limited and retained droplets and cells, the metadata (lower, niters, alpha, retain), the
knee and the inflection, the digests of R's .Random.seed before and after the call; \"run\":
parameters, versions, timings and peak memory per phase; \"files\": the manifest), and cells/: the
called cells' counts as a new 10x directory (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz),
every kept column exactly as stored, in input order, with the input's feature lines: the
workflow's <sample>_emptydrops_filtered_matrix/, which SoupX and decontX read. With --cluster,
cells_clusters/ (a nested scrust cluster output, listed in the manifest by its own summary.json),
and with --cluster-export also cells_metadata.tsv. The doubles are written as %.17g, as R's
reference script writes them, so runs compare file to file.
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
        ("seed", Json::Int(p.seed as i64)),
        ("lower", Json::Num(p.lower)),
        ("niters", Json::Int(p.niters as i64)),
        ("fdr", Json::Num(p.fdr)),
        ("retain", Json::Null),
        ("barcode.args", Json::obj(vec![])),
        ("round", Json::Bool(true)),
        ("test.ambient", Json::Bool(false)),
        ("ignore", Json::Null),
        ("alpha", Json::Str("Inf".into())),
        ("by.rank", Json::Null),
        ("known.empty", Json::Null),
    ])
}

/// The files of a run, written into `out` (the tables and `cells/`); returns the tables' digests and what
/// `cells/` holds. Used by the command and by the in-memory test, so both routes write the same bytes.
pub fn write_outputs(c: &Called, out: &Path, threads: usize) -> Result<(Vec<(&'static str, String)>, scio::tenx::Written), String> {
    let digests = output::write_tables(c, out).map_err(|e| format!("{}: {e}", out.display()))?;
    let software = format!("scrust {} emptydrops", env!("CARGO_PKG_VERSION"));
    let written = c.cells.write(&out.join(CELLS), &software, threads).map_err(|e| format!("{}: {e}", out.join(CELLS).display()))?;
    Ok((digests, written))
}

/// `cells_metadata.tsv`: the saved object's metadata columns that the clustering does not make, as
/// `as.Seurat(counts = "counts", data = "logcounts")` and `emptydrops.R` add them: `nCount_originalexp` and
/// `nFeature_originalexp` (Seurat's, from the counts: the column sums and the nonzero entries), `Sample`
/// (with `--sample`) and `Barcode` (the colData column `read10xCounts` makes).
fn write_cells_metadata(cells: &scio::Counts, sample: Option<&str>, path: &Path) -> Result<(), String> {
    let rna = cluster::metadata::RnaMetadata::of(&cells.matrix);
    let (counts, features) = rna.texts();
    let mut text = String::from("barcode\tnCount_originalexp\tnFeature_originalexp");
    if sample.is_some() {
        text.push_str("\tSample");
    }
    text.push_str("\tBarcode\n");
    for (j, b) in cells.barcodes.iter().enumerate() {
        text.push_str(&format!("{b}\t{}\t{}", counts[j], features[j]));
        if let Some(s) = sample {
            text.push('\t');
            text.push_str(s);
        }
        text.push_str(&format!("\t{b}\n"));
    }
    if let Some(s) = sample {
        if s.is_empty() || s.contains(['\t', '\n', '\r']) {
            return Err("--sample: a non-empty id without tabs or newlines".into());
        }
    }
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse_with_flags(argv, &SWITCHES)?;
    args.only(&["raw", "out", "lower", "niters", "fdr", "seed", "threads", "cluster", "cluster-preset", "cluster-params", "cluster-export", "cluster-metadata", "sample", "mt-genes"])?;
    let mut re = Recluster::from_args_as(&args, "cluster", CELLS_CLUSTERS)?;
    for o in ["sample", "mt-genes"] {
        if args.get(o).is_some() && re.is_none() {
            return Err(format!("--{o} goes with --cluster"));
        }
    }
    if let Some(r) = &mut re {
        // emptydrops.R computes percent.mt on every object (C3j): --percent-mt, with --mt-genes' ids
        r.params.percent_mt = true;
        r.more.push("--percent-mt".into());
        if let Some(f) = args.get("mt-genes") {
            r.params.mt_genes = Some(f.to_string());
            r.more.extend(["--mt-genes".into(), f.to_string()]);
        }
        if args.get("sample").is_some() && !r.export {
            return Err("--sample goes with --cluster-export: it is the export's Sample column".into());
        }
        if r.export {
            if r.metadata.is_some() {
                return Err("--cluster-metadata and --cluster-export: the export's metadata is cells_metadata.tsv; put the regressed columns there instead".into());
            }
            r.log_norm = true;
            r.more.push("--log-norm-counts".into());
        }
    }
    let mut phases = Phases::new();
    let start_time = cli::utc_now();
    let raw_dir = args.path("raw")?;
    let out = args.path("out")?;
    let threads = cli::threads(&args)?;
    let mut params = Params::workflow();
    params.lower = args.number("lower", params.lower)?;
    params.niters = args.number("niters", params.niters)?;
    params.fdr = args.number("fdr", params.fdr)?;
    params.seed = args.number("seed", params.seed)?;
    if !params.lower.is_finite() {
        return Err("--lower: a finite number".into());
    }
    if !(params.fdr > 0.0 && params.fdr <= 1.0) {
        return Err("--fdr: a number in (0, 1]".into());
    }
    if params.niters > i32::MAX as usize {
        return Err("--niters: at most 2147483647".into());
    }
    for f in [TABLE, AMBIENT, "summary.json", CELLS, CELLS_CLUSTERS, CELLS_METADATA] {
        if out.join(f).exists() {
            return Err(format!("{}: holds a previous run; choose another --out", out.display()));
        }
    }

    let raw = scio::Counts::read(&raw_dir).map_err(|e| e.to_string())?;
    phases.mark("load");
    let called = run(Cow::Owned(raw), &params, threads, &mut Marks { phases: &mut phases }).map_err(|e| e.to_string())?;
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let (digests, written) = write_outputs(&called, &out, threads)?;
    phases.mark("write");
    let mut result = result_json(&called);
    if let Json::Object(items) = &mut result {
        items.push(("files_sha256".into(), Json::obj(digests.iter().map(|(n, d)| (*n, Json::Str(d.clone()))).collect())));
    }
    let (n_barcodes, n_tested, n_limited, n_cells, knee) = (called.n_barcodes(), called.n_tested(), called.n_limited(), called.n_cells(), called.retain);
    let rng_after = rng_digest(&called.rng_after);
    // cells_clusters/: the cells, handed over in memory, through the chain's entry point, written as
    // scrust cluster --counts <out>/cells writes them (emptydrops.R's steps after the call); the rest of
    // the call's result is freed first, so the peak is the larger of the two steps'
    let mut called = called;
    let cells = std::mem::replace(&mut called.cells, scio::Counts { matrix: scio::CscMatrix::zeros(0, 0), barcodes: Vec::new(), feature_lines: Vec::new() });
    drop(called);
    let re_done = match &mut re {
        Some(r) => {
            if r.export {
                let path = out.join(CELLS_METADATA);
                write_cells_metadata(&cells, args.get("sample"), &path)?;
                r.metadata = Some(path.display().to_string());
            }
            // the allocator settled at the hand-off (M15's scio::memory::settle): glibc raised its mmap
            // threshold as the call's large blocks were freed, and the chain's medium blocks would otherwise
            // stay resident on the heap, above the larger of the two steps' peaks
            scio::memory::settle();
            phases.mark("cluster: settle");
            Some(r.run(cells, &written, &out, CELLS, cli::command_line("emptydrops", argv), "emptydrops", threads, &mut phases)?)
        }
        None => {
            drop(cells);
            None
        }
    };

    let fingerprint = Json::parse(&crate::fingerprint::json()).unwrap_or(Json::Null);
    let mut reproduces = vec![emptydrops::REFERENCE];
    if re.is_some() {
        reproduces.extend([sctransform::REFERENCE, pca::REFERENCE, neighbors::REFERENCE, cluster::REFERENCE]);
    }
    let mut parameters = vec![("emptydrops", params_json(&params))];
    if let Some(r) = &re {
        let mut c = r.parameters_json();
        if let Json::Object(items) = &mut c {
            items.push(("sample".into(), args.get("sample").map(|v| Json::Str(v.into())).unwrap_or(Json::Null)));
            items.push(("mt_genes".into(), args.get("mt-genes").map(|v| Json::Str(v.into())).unwrap_or(Json::Null)));
        }
        parameters.push(("cluster", c));
    }
    let parameters = Json::obj(parameters);
    let run_info = Json::obj(vec![
        ("kind", Json::Str("scrust emptydrops".into())),
        ("scrust_version", Json::Str(env!("CARGO_PKG_VERSION").into())),
        ("reproduces", Json::strs(&reproduces)),
        ("raw", Json::Str(raw_dir.display().to_string())),
        ("outdir", Json::Str(out.display().to_string())),
        ("parameters", parameters.clone()),
        ("threads", Json::Int(threads as i64)),
        (
            "cells",
            Json::obj(vec![
                ("dir", Json::Str(CELLS.into())),
                ("features", Json::Int(written.nrow as i64)),
                ("cells", Json::Int(written.ncol as i64)),
                ("entries", Json::Int(written.nnz as i64)),
                ("field", Json::Str(written.field.into())),
            ]),
        ),
        ("cluster", re.as_ref().map(|r| r.run_json_of()).unwrap_or(Json::Null)),
        ("start_time", Json::Str(start_time)),
        ("slurm_job_id", cli::env_json("SLURM_JOB_ID")),
        ("elapsed_s", Json::Num(phases.elapsed())),
        ("phases", phases.to_json()),
        ("peak_rss_kib", cli::peak_rss_kib().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null)),
        ("fingerprint", fingerprint),
    ]);

    // the manifest (C3f, M13)
    let mut inputs = vec![ProvInput::digest("raw", &raw_dir, &scio::tenx::input_files(&raw_dir).map_err(|e| e.to_string())?.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())?];
    let mut seeds = vec![("set.seed before emptyDrops", Json::Int(params.seed as i64))];
    if let Some(r) = &re {
        // cells_metadata.tsv is this output's own file, not an input
        let own = Recluster { metadata: None, params: r.params.clone(), preset: r.preset.clone(), file: r.file.clone(), export: r.export, flag: r.flag, dir: r.dir, log_norm: r.log_norm, more: Vec::new() };
        inputs.extend(own.inputs()?);
        if let Some(f) = args.get("mt-genes") {
            let p = Path::new(f);
            inputs.push(ProvInput::digest("mt-genes", p.parent().unwrap_or(Path::new("")), &[p]).map_err(|e| e.to_string())?);
        }
        seeds.push(("clustering the cells", crate::cmd_cluster::seeds_json(&r.params)));
    }
    let mut m = Manifest::new(
        "emptydrops",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line: cli::command_line("emptydrops", argv),
            command: scio::manifest::canonical_command("emptydrops", argv, &["out", "threads"], &SWITCHES),
            inputs,
            reproduces: reproduces.iter().map(|s| s.to_string()).collect(),
            parameters,
            seeds: Json::obj(seeds),
        },
    );
    m.push(Manifest::summary_entry());
    m.push(
        Entry::new(TABLE, "droplet_table", "none", "tsv", "emptyDrops' DataFrame, one row per barcode in input order: barcode, Total, LogProb, PValue, Limited, FDR (NA for the barcodes not tested)")
            .header(true)
            .rows(Ids::named("cells", TABLE, "barcode")),
    );
    m.push(
        Entry::new(AMBIENT, "ambient_profile", "none", "tsv", "the metadata's ambient proportions (Good-Turing), one row per kept gene: index (its row in the input, 1-based), id, symbol, name (make.unique of the symbols), proportion")
            .header(true)
            .rows(Ids::named("features", AMBIENT, "name")),
    );
    let (mf, bf, ff) = (format!("{CELLS}/matrix.mtx.gz"), format!("{CELLS}/barcodes.tsv.gz"), format!("{CELLS}/features.tsv.gz"));
    let digest = |name: &str, e: Entry| -> Entry {
        let mut e = e;
        if let Some(f) = written.files.iter().find(|f| f.name == name) {
            e.bytes = Some(f.bytes);
            e.sha256 = Some(f.sha256.clone());
        }
        e
    };
    m.push(digest("matrix.mtx.gz", Entry::new(&mf, "raw_counts", "raw_counts", "matrix_market", "the called cells' counts: the raw counts of the barcodes with FDR below the cut, every column exactly as stored (a new 10x directory, Cell Ranger's layout; the workflow's <sample>_emptydrops_filtered_matrix/)").shape(&[written.nrow, written.ncol]).nnz(written.nnz).rows(Ids::numbered("features", &ff, 2)).columns(Ids::numbered("cells", &bf, 1))));
    m.push(digest("barcodes.tsv.gz", Entry::new(&bf, "raw_counts_cells", "none", "tsv", "the called cells' barcodes, one per line, in input order").header(false)));
    m.push(digest("features.tsv.gz", Entry::new(&ff, "raw_counts_features", "none", "tsv", "the input's feature lines: id, name, type").header(false)));
    if re.as_ref().is_some_and(|r| r.export) {
        m.push(
            Entry::new(CELLS_METADATA, "cell_annotations", "none", "tsv", "the saved object's metadata columns besides the clustering's, one row per called cell: barcode, nCount_originalexp and nFeature_originalexp (as.Seurat's, from the counts), Sample (--sample), Barcode; given to the clustering as --metadata, so cells_clusters/metadata.tsv carries them")
                .header(true)
                .rows(Ids::named("cells", CELLS_METADATA, "barcode")),
        );
    }
    if re.is_some() {
        m.push(nested_entry(CELLS_CLUSTERS, "the called cells clustered, as emptydrops.R does before saving: what scrust cluster --counts cells/ --preset workflow --percent-mt writes; a nested scrust output, whose own manifest (this file) lists its files"));
    }
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    let files = cli::finish_manifest(&out, &mut m, threads)?;
    if let (Json::Object(items), Some(d)) = (&mut result, &re_done) {
        items.push(("cluster".into(), nested_result(CELLS_CLUSTERS, &d.chain)));
    }
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", files)]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    eprintln!(
        "scrust emptydrops: {} barcodes, {} tested, {} limited; knee {}; {} cells at FDR < {}; .Random.seed after {}; {}/: {} entries;{} {:.1} s, {} threads, peak RSS {:.2} GiB",
        n_barcodes,
        n_tested,
        n_limited,
        knee.map(scio::fmt17).unwrap_or_else(|| "none".into()),
        n_cells,
        params.fdr,
        &rng_after[..12],
        CELLS,
        written.nnz,
        re_done.as_ref().map(|d| format!(" {CELLS_CLUSTERS}/: {} clusters;", d.chain.clusters.seurat_clusters.levels.len())).unwrap_or_default(),
        phases.elapsed(),
        threads,
        cli::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
