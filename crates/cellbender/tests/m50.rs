//! M50 on tier T (docs/PLAN.md H5, the "Estimator" row): from CellBender's own posterior, the port's noise
//! targets equal the instrumented run's, and its two count `.h5` files, its posterior file, metrics and
//! cell barcodes equal CellBender's, value for value (types, chunks, filters and attributes included); the
//! count data out (`denoised/`) equals the filtered file's counts. Needs the test data (in the workflow's
//! checkout) and M48's runs (`data/`); skips without them, as on CI. The other tiers:
//! `validation/slurm/m50_check.sbatch`.

use std::path::PathBuf;

use cellbender::validate::{self, RunFiles};

#[test]
fn tier_t_outputs_equal_cellbender() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let raw = PathBuf::from("/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/testdata/raw_feature_bc_matrix.h5");
    let run = root.join("data/cellbender/m48/runs/test/inst");
    if !raw.exists() || !run.join("dump").exists() {
        eprintln!("skipped: needs {} and {}", raw.display(), run.display());
        return;
    }
    let f = |s: &str| run.join(format!("cellbender_test{s}"));
    let (posterior, full, filtered, metrics, cell_barcodes) = (f("_posterior.h5"), f(".h5"), f("_filtered.h5"), f("_metrics.csv"), f("_cell_barcodes.csv"));
    let files = RunFiles { posterior: &posterior, full: &full, filtered: &filtered, metrics: &metrics, cell_barcodes: &cell_barcodes };
    let work = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("m50_tier_t");
    let checks = validate::check_outputs(&raw, &files, Some(&run.join("dump")), None, &work).unwrap();
    let bad: Vec<String> = checks.iter().filter(|c| c.n_differ > 0).map(|c| c.tsv("test")).collect();
    assert!(checks.len() > 90, "only {} checks", checks.len());
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
