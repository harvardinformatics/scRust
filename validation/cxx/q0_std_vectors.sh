#!/bin/bash
# Builds and runs validation/cxx/q0_std_vectors.cc (milestone M19, Q0) with the R env's g++ and libstdc++, twice:
# with _GLIBCXX_USE_OLD_GENERATE_CANONICAL (the pre-P0952 std::generate_canonical, as GCC 14.3 compiled the
# installed xgboost: the reference vectors) and without it (GCC 16's own, only for cxx_canonical_new.tsv).
# Seconds of CPU; a login node is enough. From the repository's top directory:
#   bash validation/cxx/q0_std_vectors.sh tests/fixtures/rcompat
# Then validation/R/q0_vectors.R parses cxx_fixed17.tsv's strings with as.numeric() (fixed17_parse.tsv).
set -euo pipefail
out=${1:?usage: q0_std_vectors.sh <out dir>}
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
CXX=$R_ENV/bin/x86_64-conda-linux-gnu-g++
build=data/scdblfinder/q0/cxx
mkdir -p "$build" "$out"
"$CXX" --version | head -n 1
"$CXX" -std=c++17 -O2 -D_GLIBCXX_USE_OLD_GENERATE_CANONICAL -o "$build/q0_std_vectors_old" validation/cxx/q0_std_vectors.cc \
    -Wl,-rpath,"$R_ENV/lib"
"$CXX" -std=c++17 -O2 -o "$build/q0_std_vectors_new" validation/cxx/q0_std_vectors.cc -Wl,-rpath,"$R_ENV/lib"
"$build/q0_std_vectors_old" "$out"
"$build/q0_std_vectors_new" "$build" new
# how many generate_canonical values, and bernoulli(0.75) decisions, the two definitions make differently
paste <(grep -v '^#' "$out/cxx_canonical.tsv" | cut -f2 | tr ',' '\n') \
      <(grep -v '^#' "$build/cxx_canonical_new.tsv" | cut -f2 | tr ',' '\n') |
    awk -F'\t' '{ n++; if ($1 != $2) d++ } END { printf "generate_canonical: %d of %d values differ between pre-P0952 and P0952\n", d, n }'
