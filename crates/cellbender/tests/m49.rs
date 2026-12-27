//! M49 on tier T (docs/PLAN.md H5): the port's dataset, priors, trimming, `chi_ambient`, numpy's stream
//! through 150 epochs and the initial weights equal CellBender's instrumented run on the workflow's test
//! data, value for value. Needs the test data (in the workflow's checkout) and M48's dumps (`data/`); skips
//! without them, as on CI. The other tiers: `validation/slurm/m49_check.sbatch`.

use std::path::PathBuf;

use cellbender::validate;

#[test]
fn tier_t_equals_cellbender() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let raw = PathBuf::from("/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/testdata/raw_feature_bc_matrix.h5");
    let run = root.join("data/cellbender/m48/runs/test");
    let dump = run.join("inst/dump");
    if !raw.exists() || !dump.exists() {
        eprintln!("skipped: needs {} and {}", raw.display(), dump.display());
        return;
    }
    let ds = validate::dataset_from_h5(&raw).unwrap();
    let mut checks = validate::check_dataset(&ds, &dump).unwrap();
    checks.extend(validate::check_stream(&ds, &dump, 150).unwrap());
    checks.extend(validate::check_weights(ds.analyzed_gene_inds.len(), &dump, true).unwrap());
    checks.extend(validate::check_output_h5(&ds, &run.join("prod/cellbender_test.h5")).unwrap());
    let bad: Vec<String> = checks.iter().filter(|c| c.n_differ > 0).map(|c| c.tsv("test")).collect();
    assert!(checks.len() > 300, "only {} checks", checks.len());
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
