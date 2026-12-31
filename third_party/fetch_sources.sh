#!/usr/bin/env bash
# Download the exact upstream sources that scRust ports from (docs/PLAN.md A1 and B6, milestone
# M1b) into third_party/src/ (gitignored), check each tarball against the sha256 recorded in
# third_party/SHA256SUMS, and unpack each one into its own directory:
#   third_party/src/tarballs/<file>           the tarball as downloaded
#   third_party/src/<name>-<version>/         its contents, without the top-level directory
#
# These are reading references for the ports. Nothing in them is built, sourced or run.
#
# Usage, from any directory:
#   third_party/fetch_sources.sh            download what is missing and verify everything
#   third_party/fetch_sources.sh --record   also record the sha256 of sources that have none yet
#
# --record never replaces a recorded sha256. If an upstream file really changed, delete its line
# from SHA256SUMS on purpose, then record it again. The checksums can also be checked directly:
#   (cd third_party/src/tarballs && sha256sum -c ../../SHA256SUMS)
set -euo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
src="$here/src"
tarballs="$src/tarballs"
sums="$here/SHA256SUMS"

record=0
case "${1:-}" in
    "") ;;
    --record) record=1 ;;
    -h|--help) sed -n '2,19p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "fetch_sources.sh: unknown argument: $1" >&2; exit 2 ;;
esac

CRAN=https://cran.r-project.org
BIOC=https://bioconductor.org/packages/3.22/bioc

# name, version, tarball, where to get it. "cran" and "bioc" try the current package index first
# and then the archive, where CRAN and Bioconductor move a version once a newer one is released;
# the sha256 makes sure every URL yields the same bytes. The versions are those of the production
# R env (envs/r-reference/README.md), except where a package's compiled code includes another
# package's headers: then it is the version the binary was built against (milestone M4:
# glmGamPoi 1.22.0 and sctransform 0.4.3 were built with RcppArmadillo 15.2.3-1 and Rcpp 1.1.1,
# per their conda recipes' host requirements; the env has RcppArmadillo 15.6.2-1 installed).
# OpenBLAS (M5) is the library both envs load (libopenblasp-r0.3.34.so, conda-forge build
# pthreads_hf13c14d_2); its sha256 is the one in that build's recipe (info/recipe/recipe.yaml).
# Step 2, the clustering crate (milestone M8): RcppAnnoy 0.0.23 (Annoy 1.17.3) and RcppEigen
# 0.3.4.0.2 (Eigen 3.4.0), the versions Seurat 5.5.1's conda build was compiled against; bluster
# 1.20.0 (approxSilhouette, neighborPurity), BiocNeighbors 2.4.0 and assorthead 1.4.0 (knncolle's
# headers, which BiocNeighbors and bluster were compiled against). Milestone M14 (the loaders):
# SingleCellExperiment 1.32.0, whose classes the R loader builds (altExps, reducedDims, colPairs).
# Step 3, scDblFinder (planning, docs/PLAN.md Part D): scDblFinder 1.24.10 and xgboost 3.2.0.1 (the R
# package, which bundles xgboost's C++), and the packages on its code path: scuttle 1.20.0
# (normalizeCounts), scater 1.38.1 (calculatePCA), BiocSingular 1.26.1 (runPCA through irlba) and
# scran 1.38.1 (findMarkers, on scDblFinder's cluster paths only). Milestone M18: BiocParallel 1.44.0
# (SerialParam, bpstart; no random draws on the single-sample path, D2). Step 4, emptyDrops (planning,
# docs/PLAN.md Part E): DropletUtils 1.30.0 (read10xCounts, emptyDrops, barcodeRanks and their C++), and
# what its code path reaches: dqrng 0.3.2 (the Monte Carlo's generator), edgeR 4.8.2
# (goodTuringProportions), beachmat 2.26.0 (the C++ matrix readers) and BH 1.90.0-1 (Boost's
# discrete_distribution, uniform_int and uniform_01); DropletUtils' conda build was compiled against
# these dqrng and BH versions (its recipe's host requirements).
# Step 5, decontX (planning, docs/PLAN.md Part F): decontX 1.8.0 (decontX, its C++ EM) and what its code
# path reaches: MCMCprecision 0.4.2 (fit_dirichlet), withr 3.0.3 (with_seed), and for decontX's UMAP and
# own clustering uwot 0.2.5, RSpectra 0.16-2 (the spectral initialisation), FNN 1.1.4.1 (exact neighbours)
# and dbscan 1.2.7; the versions installed in the production env (uwot, RSpectra, FNN and dbscan compile
# their own code, so the installed version is the one that runs).
# Step 6, SoupX (planning, docs/PLAN.md Part G): SoupX 1.6.2, the version installed in the production env. It
# is GPL-2-only (A6): a reading reference here, like every other source, and never copied into a GPL-3 crate.
# Step 7, CellBender (docs/PLAN.md Part H; M49): CellBender 0.3.2 (BSD-3-Clause), and the numerics of the
# versions in its image that the port reproduces: numpy 1.21.6 (sorts, AVX512F exp/log, reductions,
# histogram, linspace, arange), scipy 1.7.3 (gaussian_kde) and pytorch 1.13.1 (the CPU generator, uniform_,
# nn.Linear's initialisation); all BSD-3-Clause, GitHub archives of their tags. M50: pandas 1.3.5 (Series.diff,
# nsmallest, as CellBender's knapsack estimator uses them) and PyTables 3.7.0 (its chunk shapes and attributes,
# as CellBender writes its .h5 files), the versions in that image; BSD-3-Clause, GitHub archives of their tags.
# M51: pyro 1.8.6 (Apache-2.0; TraceEnum_ELBO's Dice estimator, ClippedAdam, the PyroLRScheduler wrapper and the
# constraint transforms, as CellBender's training uses them), the version in that image, the GitHub archive of its tag.
SOURCES='
R              4.5.3       R-4.5.3.tar.gz                  https://cran.r-project.org/src/base/R-4/R-4.5.3.tar.gz
sctransform    0.4.3       sctransform_0.4.3.tar.gz        cran
glmGamPoi      1.22.0      glmGamPoi_1.22.0.tar.gz         bioc
matrixStats    1.5.0       matrixStats_1.5.0.tar.gz        cran
Seurat         5.5.1       Seurat_5.5.1.tar.gz             cran
SeuratObject   5.4.0       SeuratObject_5.4.0.tar.gz       cran
irlba          2.4.1       irlba_2.4.1.tar.gz              cran
KernSmooth     2.23-27     KernSmooth_2.23-27.tar.gz       cran
fields         17.3        fields_17.3.tar.gz              cran
DoubletFinder  1b244d8f0d54b4b1cb4365639931bbb16f01e1cd  DoubletFinder-1b244d8f0d54b4b1cb4365639931bbb16f01e1cd.tar.gz  https://github.com/chris-mcginnis-ucsf/DoubletFinder/archive/1b244d8f0d54b4b1cb4365639931bbb16f01e1cd.tar.gz
Matrix         1.7-6       Matrix_1.7-6.tar.gz             cran
RcppArmadillo  15.2.3-1    RcppArmadillo_15.2.3-1.tar.gz   cran
Rcpp           1.1.1       Rcpp_1.1.1.tar.gz               cran
future         1.82.0      future_1.82.0.tar.gz            cran
future.apply   1.21.0      future.apply_1.21.0.tar.gz      cran
parallelly     1.50.0      parallelly_1.50.0.tar.gz        cran
MatrixGenerics 1.22.0      MatrixGenerics_1.22.0.tar.gz    bioc
DelayedMatrixStats 1.32.0  DelayedMatrixStats_1.32.0.tar.gz  bioc
OpenBLAS       0.3.34      OpenBLAS-0.3.34.tar.gz          https://github.com/OpenMathLib/OpenBLAS/archive/v0.3.34.tar.gz
RcppAnnoy      0.0.23      RcppAnnoy_0.0.23.tar.gz         cran
RcppEigen      0.3.4.0.2   RcppEigen_0.3.4.0.2.tar.gz      cran
bluster        1.20.0      bluster_1.20.0.tar.gz           bioc
BiocNeighbors  2.4.0       BiocNeighbors_2.4.0.tar.gz      bioc
assorthead     1.4.0       assorthead_1.4.0.tar.gz         bioc
SingleCellExperiment 1.32.0  SingleCellExperiment_1.32.0.tar.gz  bioc
scDblFinder    1.24.10     scDblFinder_1.24.10.tar.gz      bioc
xgboost        3.2.0.1     xgboost_3.2.0.1.tar.gz          cran
scuttle        1.20.0      scuttle_1.20.0.tar.gz           bioc
scater         1.38.1      scater_1.38.1.tar.gz            bioc
scran          1.38.1      scran_1.38.1.tar.gz             bioc
BiocSingular   1.26.1      BiocSingular_1.26.1.tar.gz      bioc
BiocParallel   1.44.0      BiocParallel_1.44.0.tar.gz      bioc
DropletUtils   1.30.0      DropletUtils_1.30.0.tar.gz      bioc
dqrng          0.3.2       dqrng_0.3.2.tar.gz              cran
edgeR          4.8.2       edgeR_4.8.2.tar.gz              bioc
beachmat       2.26.0      beachmat_2.26.0.tar.gz          bioc
BH             1.90.0-1    BH_1.90.0-1.tar.gz              cran
decontX        1.8.0       decontX_1.8.0.tar.gz            bioc
MCMCprecision  0.4.2       MCMCprecision_0.4.2.tar.gz      cran
uwot           0.2.5       uwot_0.2.5.tar.gz               cran
dbscan         1.2.7       dbscan_1.2.7.tar.gz             cran
RSpectra       0.16-2      RSpectra_0.16-2.tar.gz          cran
FNN            1.1.4.1     FNN_1.1.4.1.tar.gz              cran
withr          3.0.3       withr_3.0.3.tar.gz              cran
DelayedArray   0.36.1      DelayedArray_0.36.1.tar.gz      bioc
SparseArray    1.10.10     SparseArray_1.10.10.tar.gz      bioc
S4Arrays       1.10.1      S4Arrays_1.10.1.tar.gz          bioc
SoupX          1.6.2       SoupX_1.6.2.tar.gz              cran
CellBender     0.3.2       CellBender-0.3.2.tar.gz         https://github.com/broadinstitute/CellBender/archive/v0.3.2.tar.gz
numpy          1.21.6      numpy-1.21.6.tar.gz             https://github.com/numpy/numpy/archive/v1.21.6.tar.gz
scipy          1.7.3       scipy-1.7.3.tar.gz              https://github.com/scipy/scipy/archive/v1.7.3.tar.gz
pytorch        1.13.1      pytorch-1.13.1.tar.gz           https://github.com/pytorch/pytorch/archive/v1.13.1.tar.gz
pandas         1.3.5       pandas-1.3.5.tar.gz             https://github.com/pandas-dev/pandas/archive/v1.3.5.tar.gz
PyTables       3.7.0       PyTables-3.7.0.tar.gz           https://github.com/PyTables/PyTables/archive/v3.7.0.tar.gz
pyro           1.8.6       pyro-1.8.6.tar.gz               https://github.com/pyro-ppl/pyro/archive/1.8.6.tar.gz
'

die() { echo "fetch_sources.sh: $*" >&2; exit 1; }

urls_for() {  # name file where
    case "$3" in
        cran) echo "$CRAN/src/contrib/$2 $CRAN/src/contrib/Archive/$1/$2" ;;
        bioc) echo "$BIOC/src/contrib/$2 $BIOC/src/contrib/Archive/$1/$2" ;;
        https://*) echo "$3" ;;
        *) die "bad source location for $1: $3" ;;
    esac
}

recorded_sha() {  # file -> recorded sha256, or nothing
    [ -f "$sums" ] || return 0
    awk -v f="$1" '$2 == f || $2 == "*" f { print $1; exit }' "$sums"
}

download() {  # name file where dest
    local url
    for url in $(urls_for "$1" "$2" "$3"); do
        echo "  trying $url"
        if curl -fsL --proto '=https' --tlsv1.2 --retry 3 --connect-timeout 30 -o "$4" "$url" < /dev/null; then
            return 0
        fi
        echo "  not available there"
    done
    rm -f "$4"
    die "could not download $2"
}

# Unpack a tarball into a new, empty directory, dropping its single top-level directory. Refuse
# member names that are absolute, contain "..", or lie outside that top-level directory.
unpack() {  # tarball dest
    local top tmp
    top=$(tar -tzf "$1" | awk 'NR == 1')
    top=${top%%/*}
    [ -n "$top" ] && [ "$top" != . ] && [ "$top" != .. ] || die "$1: no top-level directory"
    if tar -tzf "$1" | awk -v top="$top" '
            $0 ~ /^\// || $0 ~ /(^|\/)\.\.(\/|$)/ { bad = 1 }
            $0 != top && $0 != top "/" && index($0, top "/") != 1 { bad = 1 }
            END { exit !bad }'; then
        die "$1: unsafe or unexpected member names; not unpacking"
    fi
    tmp="$2.unpacking"
    rm -rf "$tmp"
    mkdir "$tmp"
    tar -xzf "$1" -C "$tmp" --strip-components=1 --no-same-owner --no-same-permissions
    rm -rf "$2"
    mv "$tmp" "$2"
}

mkdir -p "$tarballs"
new_sums=()
status=0

while read -r name version file where; do
    [ -n "$name" ] || continue
    echo "$name $version"
    tarball="$tarballs/$file"
    want=$(recorded_sha "$file")

    if [ -f "$tarball" ] && [ -n "$want" ] && [ "$(sha256sum < "$tarball" | cut -d' ' -f1)" = "$want" ]; then
        echo "  present: $file"
    else
        download "$name" "$file" "$where" "$tarball.part"
        got=$(sha256sum < "$tarball.part" | cut -d' ' -f1)
        if [ -n "$want" ] && [ "$got" != "$want" ]; then
            rm -f "$tarball.part"
            echo "  sha256 MISMATCH for $file: recorded $want, downloaded $got" >&2
            status=1
            continue
        fi
        if [ -z "$want" ]; then
            if [ "$record" -eq 1 ]; then
                echo "  recording sha256 $got"
                new_sums+=("$got  $file")
            else
                rm -f "$tarball.part"
                echo "  no sha256 recorded for $file in SHA256SUMS; rerun with --record" >&2
                status=1
                continue
            fi
        fi
        mv "$tarball.part" "$tarball"
        echo "  downloaded: $file ($(stat -c %s "$tarball") bytes)"
    fi
    sha=$(sha256sum < "$tarball" | cut -d' ' -f1)

    # A GitHub archive records its commit in the tar's pax global header ("52 comment=<sha>").
    if [ "$name" = DoubletFinder ]; then
        # (pipefail off: gzip may die of SIGPIPE once head has its 1024 bytes)
        commit=$(set +o pipefail
                 gzip -dc "$tarball" | head -c 1024 | tail -c 512 | tr -d '\0' | sed -n 's/^52 comment=//p')
        [ "$commit" = "$version" ] || die "$file: archive is of commit '$commit', not $version"
        echo "  commit verified: $commit"
    fi

    dest="$src/$name-$version"
    stamp="$src/.$name-$version.sha256"
    if [ -d "$dest" ] && [ -f "$stamp" ] && [ "$(cat "$stamp")" = "$sha" ]; then
        echo "  unpacked: ${dest#"$here"/}"
    else
        unpack "$tarball" "$dest"
        echo "$sha" > "$stamp"
        echo "  unpacked into ${dest#"$here"/}"
    fi
done <<< "$SOURCES"

if [ "${#new_sums[@]}" -gt 0 ]; then
    printf '%s\n' "${new_sums[@]}" >> "$sums"
    # Keep SHA256SUMS in the order of the source list above.
    order=$(awk 'NF { print $3 }' <<< "$SOURCES")
    awk 'NR == FNR { rank[$1] = NR; next } { print rank[$2] "\t" $0 }' <(echo "$order") "$sums" \
        | sort -n -k1,1 | cut -f2- > "$sums.tmp"
    mv "$sums.tmp" "$sums"
    echo "recorded ${#new_sums[@]} new sha256 in ${sums#"$here"/}"
fi

[ "$status" -eq 0 ] || die "some sources failed; see above"
echo "all sources present and verified in ${src#"$here"/}/"
