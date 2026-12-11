#!/bin/bash
# Builds and runs validation/cxx/r0_boost_vectors.cc (milestone M28, R0) as R CMD INSTALL compiled DropletUtils
# 1.30.0's montecarlo_pval.cpp: the production R env's $(CXX) with $(CPPFLAGS) $(CXXFLAGS) $(CXXPICFLAGS) from
# $R_HOME/etc/Makeconf, and the installed Rcpp, BH 1.90.0-1 and dqrng 0.3.2 headers (checked identical to the
# tarballs in third_party/src). Linked against libR only because Rcpp.h, which dqrng's convert_seed.h includes,
# refers to R's symbols; the program never starts R. Seconds of CPU; a login node is enough. From the
# repository's top directory:
#   bash validation/cxx/r0_boost_vectors.sh tests/fixtures/rcompat
set -euo pipefail
out=${1:?usage: r0_boost_vectors.sh <out dir>}
root=$(pwd)
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
export R_HOME=$R_ENV/lib/R
export PATH=$R_ENV/bin:$PATH
lib=$R_HOME/library
B=data/emptydrops/r0/cxx
mkdir -p "$B" "$out"
log=$B/build.log
{
    echo "== $(date -Is) host=$(hostname)"
    echo "compiler: $(x86_64-conda-linux-gnu-c++ --version | head -n 1)"
    for p in Rcpp BH dqrng DropletUtils; do echo "$p $(sed -n 's/^Version: //p' "$lib/$p/DESCRIPTION")"; done
} > "$log"
diff -r "$lib/dqrng/include" "$root/third_party/src/dqrng-0.3.2/inst/include" >> "$log"
diff -r "$lib/BH/include/boost/random" "$root/third_party/src/BH-1.90.0-1/inst/include/boost/random" >> "$log"
echo "installed dqrng and BH random headers identical to third_party/src" >> "$log"

var() {
    "$R_HOME/bin/R" CMD make -s -f "$R_HOME/etc/Makeconf" -f - print <<EOF
print:
	@echo \$($1)
EOF
}
cxx=$(var CXX); cppflags=$(var CPPFLAGS); cxxflags=$(var CXXFLAGS); pic=$(var CXXPICFLAGS); ldflags=$(var LDFLAGS)
inc=(-I"$R_HOME/include" -I"$lib/Rcpp/include" -I"$lib/BH/include" -I"$lib/dqrng/include")
cmd=($cxx $cppflags "${inc[@]}" $cxxflags $pic -c validation/cxx/r0_boost_vectors.cc -o "$B/r0_boost_vectors.o")
echo "${cmd[*]}" >> "$log"
"${cmd[@]}" >> "$log" 2>&1
link=($cxx -o "$B/r0_boost_vectors" "$B/r0_boost_vectors.o" $ldflags -L"$R_HOME/lib" -lR -Wl,-rpath,"$R_HOME/lib")
echo "${link[*]}" >> "$log"
"${link[@]}" >> "$log" 2>&1
sha256sum "$B/r0_boost_vectors" validation/cxx/r0_boost_vectors.cc >> "$log"
"$B/r0_boost_vectors" "$out" | tee -a "$log"
