# Milestone M48 (docs/PLAN.md Part H4): CellBender's tier T and tier P, sourced by the m48_*.sbatch scripts.
# INPUTS are the --input paths of the workflow's own runs (their logs); LRS the learning rate of the run the workflow
# kept (its adaptive status: chickenamygdala's re-run was kept; SRR18256555's re-run was not, so its initial run was).
counts=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/data/count_outputs
pipe=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
IMG=$pipe/.snakemake/singularity/b4dd971feee1dd46881b72739f4f4937.simg
SAMPLES=(test nvectensis sc109 SRR18256555 chickenamygdala obOLsample1 ghirsutum2 eberryi sscovelli)
INPUTS=("$pipe/testdata/raw_feature_bc_matrix.h5"
        "$counts/nematostella_vectensis/raw_feature_bc_matrix.h5"
        "$counts/osativa_sc109/raw_feature_bc_matrix.h5"
        "$counts/SRR18256555/raw_feature_bc_matrix.h5"
        "$counts/chicken_amygdala/raw_feature_bc_matrix.h5"
        "$counts/ob_OL_sample1/raw_feature_bc_matrix.h5"
        "$counts/gossypium_hirsutum_2/raw_feature_bc_matrix.h5"
        "$counts/euprymna_berryi/raw_feature_bc_matrix.h5"
        "$counts/syngnathus_scovelli/raw_feature_bc_matrix.h5")
LRS=(0.0001 0.0001 0.0001 0.0001 5e-05 0.0001 0.0001 0.0001 0.0001)
