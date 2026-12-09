//! Re-clustering the singlets in process (`--recluster`), shared by `scrust doubletfinder` (M15) and
//! `scrust scdblfinder` (M24): the workflow's `doubletfinder.R` and `scdblfinder.R` both re-cluster
//! the singlets before saving them, through the same calls (`SCTransform`,
//! `require_min_cells_for_pca(context = <step>)`, `RunPCA`, `FindNeighbors(dims = 1:30)`,
//! `FindClusters`, `add_silhouette_to_metadata`). After the calls, the singlets go from memory to the
//! clustering chain's entry point, and `singlets_clusters/` gets what
//! `scrust cluster --counts <out>/singlets` writes, through the same code, as a nested output
//! (docs/output_manifest.md): a `scrust cluster` output with its own `summary.json` and manifest,
//! which the parent's manifest lists by that `summary.json`, with the role `nested_output`.

use crate::cli::{Args, Phases};
use crate::cmd_cluster::{self, Done, Record, Settings};
use cluster::chain_params::{self, ChainParams};
use scio::manifest::{Entry, Input as ProvInput, InputFile};
use scio::Json;
use std::path::Path;

/// The singlets' re-clustering's directory.
pub const SINGLETS_CLUSTERS: &str = "singlets_clusters";

/// The options that go with `--recluster`.
pub const OPTIONS: [&str; 4] = ["recluster-preset", "recluster-params", "recluster-export", "recluster-metadata"];

/// The clustering's parameters from `--<prefix>-preset` (default: the file's `preset`, else
/// `workflow`) and `--<prefix>-params`, with `stats` (a `--stats` value) applied last; a relative
/// `mt_genes` in the file is read from its directory (M15b). Returns the parameters, the preset
/// applied and the file.
pub fn chain_params_of(args: &Args, prefix: &str, stats: Option<&str>) -> Result<(ChainParams, String, Option<String>), String> {
    let file = args.get(&format!("{prefix}-params")).map(str::to_string);
    let toml = match &file {
        Some(p) => Some(std::fs::read_to_string(p).map_err(|e| format!("--{prefix}-params {p}: {e}"))?),
        None => None,
    };
    let file_preset = match &toml {
        Some(t) => chain_params::read_toml(t).map_err(|e| format!("--{prefix}-params: {e}"))?.0,
        None => None,
    };
    let preset = args.get(&format!("{prefix}-preset")).map(str::to_string).or(file_preset).unwrap_or_else(|| "workflow".into());
    let flags: Vec<(String, String)> = stats.map(|s| vec![("stats".to_string(), s.to_string())]).unwrap_or_default();
    let dir = file.as_deref().map(|f| Path::new(f).parent().unwrap_or(Path::new("")).to_path_buf());
    let p = chain_params::build_in(Some(&preset), toml.as_deref(), dir.as_deref(), &flags).map_err(|e| format!("--{prefix}-preset/--{prefix}-params: {e}"))?;
    Ok((p, preset, file))
}

/// The `scrust cluster` command whose values a nested clustering reproduces (its manifest's
/// `provenance.command`): `--counts <dir> --preset <p> [--params <file>] [--stats <s>]
/// [--metadata <tsv>] [--export]`; `--metadata` stays only when its columns are regressed (M15b),
/// as in `scrust cluster`'s own command.
pub fn equivalent_command(counts: &Path, cp: &ChainParams, preset: &str, params: Option<&str>, stats: Option<&str>, metadata: Option<&str>, export: bool) -> String {
    let mut a: Vec<String> = vec!["--counts".into(), counts.display().to_string(), "--preset".into(), preset.into()];
    if let Some(p) = params {
        a.extend(["--params".into(), p.into()]);
    }
    if let Some(s) = stats {
        a.extend(["--stats".into(), s.into()]);
    }
    if let Some(m) = metadata {
        a.extend(["--metadata".into(), m.into()]);
    }
    if export {
        a.push("--export".into());
    }
    let mut switches: Vec<&str> = chain_params::PARAM_SWITCHES.to_vec();
    switches.extend(["keep-stages", "export"]);
    scio::manifest::canonical_command("cluster", &a, &cmd_cluster::output_only(cp), &switches)
}

/// The entry in the parent's manifest for a nested output's own `summary.json`.
pub fn nested_entry(dir: &str, what: &str) -> Entry {
    Entry::new(&format!("{dir}/summary.json"), scio::manifest::NESTED_OUTPUT, "none", "json", what)
}

/// What the parent's `result` says of a nested clustering: where it is, its cells, clusters and
/// levels. The clustering's numbers are in the nested output's own `summary.json`.
pub fn nested_result(dir: &str, c: &cluster::chain::Chain) -> Json {
    let levels = &c.clusters.seurat_clusters.levels;
    Json::obj(vec![
        ("dir", Json::Str(dir.into())),
        ("n_cells", Json::Int(c.n_cells as i64)),
        ("n_clusters", Json::Int(levels.len() as i64)),
        ("seurat_clusters_levels", Json::strs(levels)),
    ])
}

/// What `--recluster` and its options ask for.
pub struct Recluster {
    pub params: ChainParams,
    pub preset: String,
    pub file: Option<String>,
    pub export: bool,
    pub metadata: Option<String>,
}

impl Recluster {
    /// From the command's arguments: `None` without `--recluster`, whose options are then refused.
    pub fn from_args(args: &Args) -> Result<Option<Recluster>, String> {
        if !args.flag("recluster") {
            if let Some(o) = OPTIONS.into_iter().find(|o| args.get(o).is_some() || args.flag(o)) {
                return Err(format!("--{o} goes with --recluster"));
            }
            return Ok(None);
        }
        let (params, preset, file) = chain_params_of(args, "recluster", None)?;
        Ok(Some(Recluster { params, preset, file, export: args.flag("recluster-export"), metadata: args.get("recluster-metadata").map(str::to_string) }))
    }

    /// `run.parameters.recluster` in the parent's `summary.json`.
    pub fn parameters_json(&self) -> Json {
        let mut items = vec![
            ("preset", Json::Str(self.preset.clone())),
            ("params_file", self.file.clone().map(Json::Str).unwrap_or(Json::Null)),
            ("export", Json::Bool(self.export)),
            ("parameters", cmd_cluster::params_json(&self.params)),
        ];
        if let Some(m) = &self.metadata {
            items.push(("metadata", Json::Str(m.clone())));
        }
        Json::obj(items)
    }

    /// The parent's `run.recluster`: where it is, and that the singlets came from memory.
    pub fn run_json() -> Json {
        Json::obj(vec![("dir", Json::Str(SINGLETS_CLUSTERS.into())), ("singlets_from", Json::Str("memory".into()))])
    }

    /// The re-clustering's provenance inputs for the parent's manifest (`recluster-params`,
    /// `recluster-metadata`).
    pub fn inputs(&self) -> Result<Vec<ProvInput>, String> {
        let mut v = Vec::new();
        for (option, file) in [("recluster-params", &self.file), ("recluster-metadata", &self.metadata)] {
            if let Some(f) = file {
                let p = Path::new(f);
                v.push(ProvInput::digest(option, p.parent().unwrap_or(Path::new("")), &[p]).map_err(|e| e.to_string())?);
            }
        }
        Ok(v)
    }

    /// Clusters the singlets, taken from memory, into `<out>/singlets_clusters/`, as
    /// `scrust cluster --counts <out>/singlets` writes it. `written` is what `singlets/` holds (its
    /// files' digests, made as they were written: `singlets/` is not read back, unless the export
    /// copies it), in `<out>/<singlets_dir>`; `guard` names the PCA guard's context, as the workflow's step calls it. The
    /// re-clustering's phases are added to `phases`, on its clock, as `recluster: <phase>`.
    pub fn run(&self, singlets: scio::Counts, written: &scio::tenx::Written, out: &Path, singlets_dir: &str, command_line: Vec<String>, guard: &'static str, threads: usize, phases: &mut Phases) -> Result<Done, String> {
        let sdir = out.join(singlets_dir);
        let rdir = out.join(SINGLETS_CLUSTERS);
        let (input, entries, export_s) = if self.export {
            // the export's counts/ is singlets/ copied byte for byte, with its checksums
            cmd_cluster::counts_input(&sdir, &rdir, true)?
        } else {
            let files = written.files.iter().map(|f| InputFile { name: f.name.clone(), bytes: f.bytes, sha256: f.sha256.clone() }).collect();
            (ProvInput { option: "counts".into(), path: sdir.display().to_string(), files }, Vec::new(), 0.0)
        };
        let s = Settings { params: self.params.clone(), threads, keep: false, export: self.export, dumps: None, purity_lists: false, annoy: false };
        // percent.mt's ids and --recluster-metadata's regressed columns, for the singlets (M15b)
        let (cov, more) = cmd_cluster::read_covariates(&self.params, self.metadata.as_deref(), &singlets.barcodes).map_err(|e| format!("re-clustering the singlets: {e}"))?;
        let mut provenance_inputs = vec![input];
        provenance_inputs.extend(more);
        let rec = Record {
            command_line,
            command: equivalent_command(&sdir, &self.params, &self.preset, self.file.as_deref(), None, self.metadata.as_deref(), self.export),
            start_time: crate::cli::utc_now(),
            inputs: vec![("counts", Json::Str(sdir.display().to_string()))],
            provenance_inputs,
            counts_entries: entries,
            export_s,
            metadata: self.metadata.clone(),
            stats_note: Vec::new(),
            notes: Vec::new(),
        };
        let mut p = Phases::new();
        p.mark("load");
        let d = cmd_cluster::run_counts(singlets, &rdir, &s, rec, p, Some(guard), &cov).map_err(|e| format!("re-clustering the singlets: {e}"))?;
        // the re-clustering's own phases, on this command's clock
        let offset = d.started.saturating_duration_since(phases.started()).as_secs_f64();
        for (name, t, rss) in &d.phases {
            phases.marks.push((format!("recluster: {name}"), t + offset, *rss));
        }
        phases.mark("recluster");
        Ok(d)
    }
}
