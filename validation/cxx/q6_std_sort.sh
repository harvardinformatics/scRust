#!/bin/bash
# Builds and runs validation/cxx/q6_std_sort.cc (milestone M22, Q6) with the R env's g++ and libstdc++
# (std::sort's definition is the same in GCC 14.3, which compiled the installed xgboost). Seconds of CPU; a
# login node is enough. From the repository's top directory:
#   bash validation/cxx/q6_std_sort.sh tests/fixtures/rcompat
set -euo pipefail
out=${1:?usage: q6_std_sort.sh <out dir>}
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
CXX=$R_ENV/bin/x86_64-conda-linux-gnu-g++
build=data/scdblfinder/q6/cxx
mkdir -p "$build" "$out"
"$CXX" --version | head -n 1
"$CXX" -std=c++17 -O2 -o "$build/q6_std_sort" validation/cxx/q6_std_sort.cc -Wl,-rpath,"$R_ENV/lib"
"$build/q6_std_sort" "$out"
