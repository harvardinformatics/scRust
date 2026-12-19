//! The clustering chain (PLAN C3h) for `scrust-soupx` (M45), in its two places (G3), through `scrust cluster` run
//! as a separate program. SoupX is GPL-2-only and the clustering crates are GPL-3 (sctransform, glmGamPoi, irlba,
//! bluster, BiocNeighbors), so under licence route (a) (decision G-1) the two programs communicate through files,
//! an aggregate, and A3's in-memory hand-off bends here:
//!
//! - **clustering on the fly** (without `--clusters`): the cells are first clustered as the workflow's
//!   `tenx2seuratrds.R` and `emptydrops.R` clustered the base objects whose labels `soupx.R` takes:
//!   `scrust cluster --counts <counts> --preset workflow --percent-mt --stats none --out <out>/clusters`.
//!   SoupX then reads the labels from `clusters/seurat_clusters.tsv`. The scores are not computed unless a
//!   `--cluster-params` file sets `stats`.
//! - **`--cluster`**: the corrected cells are clustered as `soupx.R` clusters them before saving:
//!   `scrust cluster --counts <out>/corrected --preset workflow --percent-mt [--export] --out <out>/corrected_clusters`.
//!
//! Both directories are nested outputs (docs/output_manifest.md): `scrust cluster` outputs with their own
//! `summary.json` and manifest, which the parent's manifest lists by that `summary.json`.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use scio::manifest::Input as ProvInput;
use scio::Json;

use crate::args::Args;

/// Clustering on the fly's directory.
pub const CLUSTERS: &str = "clusters";
/// `--cluster`'s directory (decision G-3).
pub const CORRECTED_CLUSTERS: &str = "corrected_clusters";

/// The chain's options, for clustering on the fly and for `--cluster`.
pub const OPTIONS: [&str; 4] = ["cluster-preset", "cluster-params", "cluster-metadata", "mt-genes"];

/// `scrust`, the program that clusters, and what the summary records of it.
pub struct Scrust {
    pub path: PathBuf,
    pub version: String,
    pub sha256: String,
}

impl Scrust {
    /// `--scrust <path>`; else `scrust` next to this program; else the first `scrust` on `PATH`.
    pub fn find(given: Option<&str>) -> Result<Scrust, String> {
        let path = match given {
            Some(p) => {
                let p = PathBuf::from(p);
                if !p.is_file() {
                    return Err(format!("--scrust {}: no such program", p.display()));
                }
                p
            }
            None => {
                let sibling = std::env::current_exe().ok().and_then(|e| e.parent().map(|d| d.join("scrust"))).filter(|p| p.is_file());
                let on_path = || std::env::var_os("PATH").and_then(|v| std::env::split_paths(&v).map(|d| d.join("scrust")).find(|p| p.is_file()));
                sibling.or_else(on_path).ok_or_else(|| {
                    "clustering runs scrust cluster, a separate program: no scrust next to scrust-soupx or on PATH; give --scrust <path>, or --clusters".to_string()
                })?
            }
        };
        let out = Command::new(&path).arg("--version").stdin(Stdio::null()).output().map_err(|e| format!("{} --version: {e}", path.display()))?;
        if !out.status.success() {
            return Err(format!("{} --version: {}", path.display(), out.status));
        }
        let version = String::from_utf8_lossy(&out.stdout).trim().to_string();
        let (_, sha256) = scio::sha256::file(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Scrust { path, version, sha256 })
    }

    pub fn json(&self) -> Json {
        Json::obj(vec![
            ("path", Json::Str(self.path.display().to_string())),
            ("version", Json::Str(self.version.clone())),
            ("sha256", Json::Str(self.sha256.clone())),
        ])
    }
}

/// What the chain's options ask for.
pub struct Chain {
    pub preset: Option<String>,
    pub params: Option<String>,
    pub metadata: Option<String>,
    pub mt_genes: Option<String>,
    /// `--cluster-export` (with `--cluster` only).
    pub export: bool,
    /// Whether the parameter file names a preset or sets `stats` (read as `decontx` reads it: a line that starts so).
    file_preset: bool,
    file_stats: bool,
}

impl Chain {
    /// The options from the arguments. They are refused unless a clustering is asked for (clustering on the fly,
    /// without `--clusters`, or `--cluster`); `--cluster-export` only with `--cluster`.
    pub fn from_args(args: &Args, on_the_fly: bool, cluster: bool) -> Result<Chain, String> {
        if !on_the_fly && !cluster {
            if let Some(o) = OPTIONS.iter().chain(["scrust"].iter()).find(|o| args.get(o).is_some()) {
                return Err(format!("--{o}: for clustering on the fly (without --clusters) or --cluster"));
            }
        }
        if !cluster && args.flag("cluster-export") {
            return Err("--cluster-export goes with --cluster".into());
        }
        let params = args.get("cluster-params").map(str::to_string);
        let (file_preset, file_stats) = match &params {
            Some(f) => {
                let t = std::fs::read_to_string(f).map_err(|e| format!("--cluster-params {f}: {e}"))?;
                let starts = |w: &str| t.lines().any(|l| l.trim_start().starts_with(w));
                (starts("preset"), starts("stats") || starts("[stats]"))
            }
            None => (false, false),
        };
        Ok(Chain {
            preset: args.get("cluster-preset").map(str::to_string),
            params,
            metadata: args.get("cluster-metadata").map(str::to_string),
            mt_genes: args.get("mt-genes").map(str::to_string),
            export: args.flag("cluster-export"),
            file_preset,
            file_stats,
        })
    }

    /// `scrust cluster`'s arguments: `--counts <counts> --out <out> --preset <p> [--params <f>] --percent-mt
    /// [--mt-genes <f>] [--metadata <tsv>] [--stats none] [--export] --threads <n>`. The preset is `--cluster-preset`,
    /// else the parameter file's, else `workflow`; `--stats none` on the fly unless the file sets `stats`.
    pub fn arguments(&self, counts: &Path, out: &Path, on_the_fly: bool, threads: usize) -> Vec<String> {
        let mut a: Vec<String> = vec!["cluster".into(), "--counts".into(), counts.display().to_string(), "--out".into(), out.display().to_string()];
        match (&self.preset, self.file_preset) {
            (Some(p), _) => a.extend(["--preset".into(), p.clone()]),
            (None, true) => {}
            (None, false) => a.extend(["--preset".into(), "workflow".into()]),
        }
        if let Some(f) = &self.params {
            a.extend(["--params".into(), f.clone()]);
        }
        // soupx.R, tenx2seuratrds.R and emptydrops.R compute percent.mt on the object (C3j)
        a.push("--percent-mt".into());
        if let Some(f) = &self.mt_genes {
            a.extend(["--mt-genes".into(), f.clone()]);
        }
        if let Some(m) = &self.metadata {
            a.extend(["--metadata".into(), m.clone()]);
        }
        if on_the_fly && !self.file_stats {
            a.extend(["--stats".into(), "none".into()]);
        }
        if !on_the_fly && self.export {
            a.push("--export".into());
        }
        a.extend(["--threads".into(), threads.to_string()]);
        a
    }

    /// The files the chain's options name, for the parent's provenance.
    pub fn inputs(&self) -> Result<Vec<ProvInput>, String> {
        let mut v = Vec::new();
        for (option, file) in [("cluster-params", &self.params), ("cluster-metadata", &self.metadata), ("mt-genes", &self.mt_genes)] {
            if let Some(f) = file {
                let p = Path::new(f);
                v.push(ProvInput::digest(option, p.parent().unwrap_or(Path::new("")), &[p]).map_err(|e| format!("--{option} {f}: {e}"))?);
            }
        }
        Ok(v)
    }

    /// `run.parameters.cluster` in the summary.
    pub fn parameters_json(&self) -> Json {
        let s = |v: &Option<String>| v.clone().map(Json::Str).unwrap_or(Json::Null);
        Json::obj(vec![
            ("preset", s(&self.preset)),
            ("params_file", s(&self.params)),
            ("metadata", s(&self.metadata)),
            ("mt_genes", s(&self.mt_genes)),
            ("export", Json::Bool(self.export)),
        ])
    }
}

/// Runs `scrust <arguments>`, its messages passed through, and fails with what `scrust` said last.
pub fn run(scrust: &Scrust, arguments: &[String], what: &str) -> Result<(), String> {
    let out = Command::new(&scrust.path).args(arguments).stdin(Stdio::null()).stdout(Stdio::inherit()).stderr(Stdio::piped()).output().map_err(|e| format!("{what}: {}: {e}", scrust.path.display()))?;
    let err = String::from_utf8_lossy(&out.stderr);
    eprint!("{err}");
    if !out.status.success() {
        let last = err.lines().rev().find(|l| !l.trim().is_empty()).unwrap_or("").trim();
        return Err(format!("{what}: scrust cluster stopped ({}): {last}", out.status));
    }
    Ok(())
}

/// What the parent's `result` says of a nested clustering: where it is, its cells, clusters and levels (read from
/// the files `scrust cluster` wrote). The clustering's numbers are in the nested output's own `summary.json`.
pub fn nested_result(out: &Path, dir: &str) -> Result<Json, String> {
    let d = out.join(dir);
    let levels = std::fs::read_to_string(d.join("seurat_clusters_levels.txt")).map_err(|e| format!("{dir}/seurat_clusters_levels.txt: {e}"))?;
    let levels: Vec<String> = levels.lines().map(str::to_string).collect();
    let labels = std::fs::read_to_string(d.join("seurat_clusters.tsv")).map_err(|e| format!("{dir}/seurat_clusters.tsv: {e}"))?;
    let n_cells = labels.lines().skip(1).filter(|l| !l.is_empty()).count();
    Ok(Json::obj(vec![
        ("dir", Json::Str(dir.into())),
        ("n_cells", Json::Int(n_cells as i64)),
        ("n_clusters", Json::Int(levels.len() as i64)),
        ("seurat_clusters_levels", Json::strs(&levels)),
    ]))
}
