//! `scrust emptydrops`: DropletUtils 1.30.0's `emptyDrops` as the workflow's `emptydrops.R` calls it
//! (docs/PLAN.md E1, E3; milestone M30): `set.seed(12345)`, `emptyDrops(counts(raw))` with every default,
//! and the cells at `FDR < 0.001`, every stage computed by Rust through the library entry point
//! [`emptydrops::run::run`]. The command reads the raw counts, calls it and writes its result: a thin
//! read-call-write layer (A3).

use crate::cli::{self, Args, Phases};
use emptydrops::output::{self, result_json, rng_digest, AMBIENT, TABLE};
use emptydrops::run::{run, Called, Observer, Params};
use scio::manifest::{Entry, Ids, Input as ProvInput, Manifest, Provenance};
use scio::Json;
use std::borrow::Cow;
use std::path::Path;

/// The called cells' directory.
pub const CELLS: &str = "cells";

pub const USAGE: &str = "\
Usage: scrust emptydrops --raw <10x raw dir> --out <dir> [--lower 100] [--niters 10000] [--fdr 0.001]
                         [--seed 12345] [--threads N]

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

Outputs: emptydrops.tsv.gz (emptyDrops' DataFrame, one row per barcode in input order: barcode,
Total, LogProb, PValue, Limited, FDR; NA for the barcodes not tested), ambient.tsv (the metadata's
ambient proportions, one row per kept gene: its row in the input, id, symbol, name as
emptydrops.R gives it (make.unique), proportion), summary.json (\"result\": the counts of barcodes,
tested, limited and retained droplets and cells, the metadata (lower, niters, alpha, retain), the
knee and the inflection, the digests of R's .Random.seed before and after the call; \"run\":
parameters, versions, timings and peak memory per phase; \"files\": the manifest), and cells/: the
called cells' counts as a new 10x directory (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz),
every kept column exactly as stored, in input order, with the input's feature lines: the
workflow's <sample>_emptydrops_filtered_matrix/, which SoupX and decontX read. The doubles are
written as %.17g, as R's reference script writes them, so runs compare file to file.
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

pub fn main(argv: &[String]) -> Result<(), String> {
    let args = Args::parse(argv)?;
    args.only(&["raw", "out", "lower", "niters", "fdr", "seed", "threads"])?;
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
    for f in [TABLE, AMBIENT, "summary.json", CELLS] {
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
    drop(called);

    let fingerprint = Json::parse(&crate::fingerprint::json()).unwrap_or(Json::Null);
    let reproduces = vec![emptydrops::REFERENCE];
    let parameters = Json::obj(vec![("emptydrops", params_json(&params))]);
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
        ("start_time", Json::Str(start_time)),
        ("slurm_job_id", cli::env_json("SLURM_JOB_ID")),
        ("elapsed_s", Json::Num(phases.elapsed())),
        ("phases", phases.to_json()),
        ("peak_rss_kib", cli::peak_rss_kib().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null)),
        ("fingerprint", fingerprint),
    ]);

    // the manifest (C3f, M13)
    let inputs = vec![ProvInput::digest("raw", &raw_dir, &scio::tenx::input_files(&raw_dir).map_err(|e| e.to_string())?.iter().map(|p| p.as_path()).collect::<Vec<_>>()).map_err(|e| e.to_string())?];
    let seeds = vec![("set.seed before emptyDrops", Json::Int(params.seed as i64))];
    let mut m = Manifest::new(
        "emptydrops",
        Provenance {
            scrust_version: env!("CARGO_PKG_VERSION").into(),
            command_line: cli::command_line("emptydrops", argv),
            command: scio::manifest::canonical_command("emptydrops", argv, &["out", "threads"], &[]),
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
    m.fill_shapes(&out).map_err(|e| e.to_string())?;
    let files = cli::finish_manifest(&out, &mut m, threads)?;
    let summary = Json::obj(vec![("result", result), ("run", run_info), ("files", files)]);
    std::fs::write(out.join("summary.json"), scio::json::to_file_text(&summary)).map_err(|e| e.to_string())?;
    eprintln!(
        "scrust emptydrops: {} barcodes, {} tested, {} limited; knee {}; {} cells at FDR < {}; .Random.seed after {}; {}/: {} entries; {:.1} s, {} threads, peak RSS {:.2} GiB",
        n_barcodes,
        n_tested,
        n_limited,
        knee.map(scio::fmt17).unwrap_or_else(|| "none".into()),
        n_cells,
        params.fdr,
        &rng_after[..12],
        CELLS,
        written.nnz,
        phases.elapsed(),
        threads,
        cli::peak_rss_kib().unwrap_or(0) as f64 / 1048576.0
    );
    Ok(())
}
