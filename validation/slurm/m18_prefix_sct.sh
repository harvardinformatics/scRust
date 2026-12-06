#!/bin/bash
# Milestone M18: the five tier-T scDblFinder test references as the workflow saved them before its fix
# (SCT route), from the pipeline repo's git history (commit ea053fa, "Accept empty-set scDblFinder rounds and
# refresh the test references"; the fix, 9605c63, replaced them). Read-only on the pipeline repo
# (git --no-optional-locks cat-file); reads no .rds. From the repository's top directory:
#   bash validation/slurm/m18_prefix_sct.sh
# Output: data/scdblfinder/prefix_sct/seurat_scdblfinder_<object>.rds and blobs.tsv (object, commit, path,
# git blob id, bytes, sha256). Existing files are never overwritten.
set -euo pipefail
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
COMMIT=ea053fa
out=data/scdblfinder/prefix_sct
mkdir -p "$out"
[ -e "$out/blobs.tsv" ] || printf 'object\tcommit\tpath\tblob\tbytes\tsha256\n' > "$out/blobs.tsv"
for obj in $(awk -F'\t' 'NR > 1 && $2 == "T" { print $1 }' validation/scdblfinder_datasets.tsv); do
    path=tests/reference_outputs/testdata/results/scdblfinder/seurat_scdblfinder_$obj.rds
    f=$out/seurat_scdblfinder_$obj.rds
    [ -e "$f" ] && { echo "$f exists; not overwriting" >&2; continue; }
    blob=$(git -C "$PIPE" --no-optional-locks rev-parse "$COMMIT:$path")
    git -C "$PIPE" --no-optional-locks cat-file blob "$blob" > "$f.partial"
    [ "$(git hash-object "$f.partial")" = "$blob" ] || { echo "$f: blob id mismatch" >&2; exit 1; }
    mv "$f.partial" "$f"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$obj" "$(git -C "$PIPE" --no-optional-locks rev-parse "$COMMIT")" "$path" "$blob" \
        "$(stat -c %s "$f")" "$(sha256sum "$f" | cut -d' ' -f1)" >> "$out/blobs.tsv"
done
cat "$out/blobs.tsv"
