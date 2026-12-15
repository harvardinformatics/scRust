//! `scrust`, the single command-line entry point to scRust's tools (docs/PLAN.md A1).
//!
//! Each tool is a library crate under `crates/` plus a subcommand here, so the repository ships
//! as one binary: `doubletfinder` (milestone M6: the whole tool; M3: on R's own embeddings), `knn` (the shared
//! neighbour stage on its own), `sctransform` (SCTransform v2, milestone M4), `pca` (RunPCA,
//! milestone M5), `neighbors` (FindNeighbors: Annoy and the SNN graph, milestone M9), `cluster`
//! (the clustering chain, milestones M10 to M13, through the `cluster` crate's library entry
//! point since M15, which `doubletfinder` also calls), `scdblfinder` (scDblFinder with the path of
//! xgboost it reaches, milestones M18-M23), `emptydrops` (emptyDrops and the workflow's cut, milestone
//! M30), `decontx` (decontX's decontamination with the clusters given, milestone M35), `validate` (Rust
//! against R, plan A4) and `fingerprint` (the environment fingerprint of plan
//! A5b, which the R reference runs record too).

mod cli;
mod cmd_cluster;
mod cmd_decontx;
mod cmd_doubletfinder;
mod cmd_emptydrops;
mod cmd_knn;
mod cmd_neighbors;
mod cmd_pca;
mod cmd_scdblfinder;
mod cmd_sctransform;
mod cmd_validate;
mod fingerprint;
mod recluster;
mod validate_decontx;
mod validate_emptydrops;
mod validate_scdblfinder;

use std::process::ExitCode;

const USAGE: &str = "\
Usage: scrust <COMMAND> [ARGS]...

Commands:
  doubletfinder  Doublet detection reproducing DoubletFinder 2.0.6, from the counts and the
                 cluster labels, or clustering its own input in process (milestone M6; M15:
                 clustering on the fly and --recluster, the singlets' re-clustering;
                 --from-stages: on an instrumented R run's embeddings, M3)
  knn            Exact nearest neighbours as DoubletFinder ranks them
  sctransform    SCTransform v2 as Seurat 5.5.1 runs it (sctransform 0.4.3, glmGamPoi 1.22.0):
                 Pearson residuals, variable features and scale.data (milestone M4)
  pca            RunPCA as Seurat 5.5.1 runs it (irlba 2.4.1) on an SCTransform output
                 (milestone M5)
  neighbors      FindNeighbors as Seurat 5.5.1 runs it (RcppAnnoy 0.0.23's Annoy, the SNN
                 graph) on cell embeddings (milestone M9)
  cluster        The workflow's clustering chain as Seurat 5.5.1 runs it, from the counts
                 (SCTransform, RunPCA, FindNeighbors, FindClusters, silhouette and purity;
                 --export: the normalised data) or from any stage's output (milestones M10-M13)
  scdblfinder    Doublet detection reproducing scDblFinder 1.24.10 (with xgboost 3.2.0.1) as the
                 workflow calls it, from the counts: the RNA route, or the SCT route of the call
                 before the workflow's fix (milestone M23)
  emptydrops     Cell calling reproducing DropletUtils 1.30.0's emptyDrops as the workflow calls
                 it, from the raw counts: the table, the ambient profile, the knee and the
                 called cells' counts (milestone M30)
  decontx        Ambient RNA removal reproducing decontX 1.8.0 as the workflow calls it, from
                 the cells' counts, their clusters and the raw matrix: the contamination, the
                 decontaminated counts, unrounded and as the workflow rounds them (milestone M35)
  validate       Compare a Rust run with an R reference run
                 (validate doubletfinder|scdblfinder|emptydrops|decontx|sctransform|pca|neighbors|cluster)
  fingerprint    Print the environment fingerprint as JSON: node, CPU, OpenBLAS kernel
                 and threads, glibc (docs/PLAN.md A5b)

Run 'scrust <COMMAND> --help' for a command's options.

Options:
  -h, --help     Print help
  -V, --version  Print version
";

fn main() -> ExitCode {
    // R's reference runs use one OpenBLAS thread; the ports' products must too (rcompat::blas)
    rcompat::blas::pin_single_thread();
    let Some(command) = std::env::args_os().nth(1) else {
        eprint!("{USAGE}");
        return ExitCode::from(2);
    };
    match command.to_str() {
        Some("-V" | "--version") => {
            println!("scrust {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        Some("-h" | "--help" | "help") => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        Some("fingerprint") => {
            print!("{}", fingerprint::json());
            ExitCode::SUCCESS
        }
        Some(cmd @ ("cluster" | "decontx" | "doubletfinder" | "emptydrops" | "knn" | "neighbors" | "pca" | "scdblfinder" | "sctransform" | "validate")) => {
            let rest: Vec<String> = std::env::args().skip(2).collect();
            let usage = match cmd {
                "cluster" => cmd_cluster::USAGE,
                "decontx" => cmd_decontx::USAGE,
                "doubletfinder" => cmd_doubletfinder::USAGE,
                "emptydrops" => cmd_emptydrops::USAGE,
                "knn" => cmd_knn::USAGE,
                "neighbors" => cmd_neighbors::USAGE,
                "pca" => cmd_pca::USAGE,
                "scdblfinder" => cmd_scdblfinder::USAGE,
                "sctransform" => cmd_sctransform::USAGE,
                _ => cmd_validate::USAGE,
            };
            if rest.iter().any(|a| a == "-h" || a == "--help") {
                print!("{usage}");
                return ExitCode::SUCCESS;
            }
            let result = match cmd {
                "cluster" => cmd_cluster::main(&rest).map(|_| true),
                "decontx" => cmd_decontx::main(&rest).map(|_| true),
                "doubletfinder" => cmd_doubletfinder::main(&rest).map(|_| true),
                "emptydrops" => cmd_emptydrops::main(&rest).map(|_| true),
                "knn" => cmd_knn::main(&rest).map(|_| true),
                "neighbors" => cmd_neighbors::main(&rest).map(|_| true),
                "pca" => cmd_pca::main(&rest).map(|_| true),
                "scdblfinder" => cmd_scdblfinder::main(&rest).map(|_| true),
                "sctransform" => cmd_sctransform::main(&rest).map(|_| true),
                _ => cmd_validate::main(&rest),
            };
            match result {
                Ok(true) => ExitCode::SUCCESS,
                Ok(false) => ExitCode::FAILURE,
                Err(e) => {
                    eprintln!("scrust {cmd}: {e}\n\n{usage}");
                    ExitCode::from(2)
                }
            }
        }
        _ => {
            eprint!(
                "scrust: unrecognized command '{}'\n\n{USAGE}",
                command.to_string_lossy()
            );
            ExitCode::from(2)
        }
    }
}
