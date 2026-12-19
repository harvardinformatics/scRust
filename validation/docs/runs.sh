# The user guide's runs (docs/guide/; milestone M14b): every scrust command line the guide shows,
# run as written, in one working directory holding the tier-T inputs (validation/slurm/m14b_runs.sbatch
# makes it and puts this branch's binary on PATH as `scrust`):
#   input/          a 10x directory: soupx_tenx_test's counts (data/doubletfinder/soupx_tenx_test/input)
#   mt_genes.txt    a list of feature ids for percent.mt (tier T has no mt- genes: M15b's stand-in list)
#   metadata.tsv    a per-cell table with a barcode column and a numeric column, score (M15b's)
#   hook.toml, re.toml   parameter files for scrust doubletfinder's two clusterings
#   raw/            a raw 10x directory, every barcode: the workflow's test raw matrix (tier T of Part E,
#                   tests/fixtures/emptydrops/test/input), for scrust emptydrops (M32)
#   filtered/       the workflow's test filtered matrix (tests/fixtures/decontx/tenx_test/filtered: 300 cells, raw/'s
#                   features), for scrust decontx (M39) and scrust-soupx (M46)
# scrust-soupx (M46), SoupX's GPL-2-only program, is on PATH beside scrust, and runs it for its clustering.
# validation/python/check_docs.py checks that every `scrust ...` line in the guide's bash blocks is
# one of these lines, and checks the guide's files, columns and options against what they wrote.
# One command per line (no continuation lines), so that the check can match them.
set -euo pipefail

# The clustering chain from the counts (docs/guide/cluster.md)
scrust cluster --counts input --preset workflow --out cl --threads 4
scrust cluster --counts input --preset workflow --export --percent-mt --out export --threads 4
scrust cluster --counts input --preset workflow --vars-to-regress percent.mt,score --mt-genes mt_genes.txt --metadata metadata.tsv --keep-stages --out cl_regress --threads 4

# The staged chain (sctransform.md, pca.md, neighbors.md, cluster.md)
scrust sctransform --counts input --seed 12345 --percent-mt --out sct --threads 4
scrust pca --sct sct --npcs 50 --seed 12345 --out pca --threads 4
scrust neighbors --pca pca --dims 1:30 --annoy yes --out nn --threads 4
scrust cluster --sct sct --preset workflow --out cl_sct --threads 4
scrust cluster --pca pca --preset workflow --out cl_pca --threads 4
scrust cluster --snn nn --pca pca --preset workflow --out cl_snn --threads 4
scrust cluster --snn nn --preset workflow --stats none --out cl_snn_only --threads 4
scrust cluster --snn nn --preset workflow --resolution 0.4,0.8 --stats none --out cl_res --threads 4
scrust cluster --counts input --preset workflow --annoy yes --dump-stages light --out cl_dump --threads 4
scrust sctransform --counts input --seed 12345 --corrected-counts --vars-to-regress percent.mt,score --mt-genes mt_genes.txt --metadata metadata.tsv --out sct_cc --threads 4

# DoubletFinder (doubletfinder.md, chaining.md)
scrust doubletfinder --counts input --clusters cl/seurat_clusters.tsv --out df --threads 4
scrust doubletfinder --counts input --out df_fly --cluster-params hook.toml --cluster-metadata metadata.tsv --cluster-stats silhouette,purity --recluster --recluster-export --recluster-params re.toml --recluster-metadata metadata.tsv --dump-stages light --threads 4
scrust cluster --counts df/singlets --preset workflow --out df_singlets_cl --threads 4
# the in-process route against the commands (chaining.md): clusters/ and singlets_clusters/
scrust cluster --counts input --preset workflow --params hook.toml --metadata metadata.tsv --stats silhouette,purity --out df_fly_hook --threads 4
scrust cluster --counts df_fly/singlets --preset workflow --params re.toml --metadata metadata.tsv --export --out df_fly_recl --threads 4

# scDblFinder (scdblfinder.md, chaining.md): the RNA route, the SCT route, and the whole rule in one process
scrust scdblfinder --counts input --out sdf --threads 4
scrust scdblfinder --counts input --input-assay sct --out sdf_sct --threads 4
scrust scdblfinder --counts input --out sdf_recl --recluster --recluster-export --threads 4
# the in-process route against the commands (chaining.md): singlets_clusters/
scrust cluster --counts sdf_recl/singlets --preset workflow --export --out sdf_recl_cl --threads 4

# emptyDrops (emptydrops.md, chaining.md): the call, another FDR cut, and the whole rule in one process with the
# saved object's own parts
scrust emptydrops --raw raw --out ed --threads 4
scrust emptydrops --raw raw --fdr 0.01 --out ed_fdr01 --threads 4
scrust emptydrops --raw raw --out ed_cl --cluster --cluster-export --sample test --threads 4
# the in-process route against the commands (chaining.md): cells_clusters/
scrust cluster --counts ed_cl/cells --preset workflow --percent-mt --log-norm-counts --metadata ed_cl/cells_metadata.tsv --export --out ed_cells_cl --threads 4

# decontX (decontx.md, chaining.md): clustering on the fly, the same labels given, without a background, decontX's
# UMAP and own clustering, the whole rule in one process, and the emptyDrops arm (decontX on ed's cells/)
scrust decontx --counts filtered --raw raw --out dx --threads 4
scrust decontx --counts filtered --clusters dx/clusters/seurat_clusters.tsv --raw raw --out dx_given --threads 4
scrust decontx --counts filtered --clusters dx/clusters/seurat_clusters.tsv --out dx_nobg --threads 4
scrust decontx --counts filtered --raw raw --umap --out dx_umap --threads 4
scrust decontx --counts filtered --raw raw --own-clusters --out dx_own --threads 4
scrust decontx --counts filtered --raw raw --out dx_cl --cluster --cluster-export --threads 4
scrust decontx --counts ed/cells --raw raw --out dx_ed --threads 4
# the in-process route against the commands (chaining.md): decontaminated_clusters/
scrust cluster --counts dx_cl/decontaminated --preset workflow --percent-mt --export --out dx_decon_cl --threads 4

# SoupX (soupx.md, chaining.md): clustering on the fly, the same labels given, a fraction given by hand, the correction
# cell by cell, the whole rule in one command, and the emptyDrops arm (SoupX on ed's cells/)
scrust-soupx --counts filtered --raw raw --out sx --threads 4
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --out sx_given --threads 4
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --rho 0.1 --out sx_rho --threads 4
scrust-soupx --counts filtered --clusters sx/clusters/seurat_clusters.tsv --raw raw --adjust cells --out sx_cells --threads 4
scrust-soupx --counts filtered --raw raw --out sx_cl --cluster --cluster-export --threads 4
scrust-soupx --counts ed/cells --raw raw --out sx_ed --threads 4
# the two-command route against --cluster (chaining.md): corrected_clusters/
scrust cluster --counts sx_cl/corrected --preset workflow --percent-mt --export --out sx_corr_cl --threads 4

# knn (knn.md), on the final run's embeddings of df_fly's stage dumps: 300 real cells
scrust knn --from-stages df_fly/stages --context final --queries 300 --neighbours 20 --output count --out knn_count.npy

# validate manifest (validate.md), on every output
scrust validate manifest --dir cl
for d in cl export cl_regress sct pca nn cl_sct cl_pca cl_snn cl_snn_only cl_res cl_dump sct_cc df df_fly df_fly/clusters df_fly/singlets_clusters df_singlets_cl df_fly_hook df_fly_recl sdf sdf_sct sdf_recl sdf_recl/singlets_clusters sdf_recl_cl ed ed_fdr01 ed_cl ed_cl/cells_clusters ed_cells_cl dx dx/clusters dx_given dx_nobg dx_umap dx_own dx_cl dx_cl/clusters dx_cl/decontaminated_clusters dx_ed dx_ed/clusters dx_decon_cl sx sx/clusters sx_given sx_rho sx_cells sx_cl sx_cl/clusters sx_cl/corrected_clusters sx_ed sx_ed/clusters sx_corr_cl; do scrust validate manifest --dir "$d"; done
