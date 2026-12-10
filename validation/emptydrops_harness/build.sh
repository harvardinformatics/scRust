#!/bin/bash
# Builds the emptyDrops Monte Carlo harness (docs/PLAN.md E4; milestone M27) with the production R env's
# compiler and flags, as R CMD INSTALL compiles DropletUtils' src/montecarlo_pval.cpp: $(CXX) (C++17, the
# package's SystemRequirements) with $(CPPFLAGS) $(CXXFLAGS) $(CXXPICFLAGS) from $R_HOME/etc/Makeconf, and the
# include paths of its LinkingTo packages as installed in the env (Rcpp, BH 1.90.0-1, dqrng 0.3.2; the same
# files as the tarballs in third_party/src, checked below). Linked against libR only because Rcpp.h, which
# dqrng's convert_seed.h includes, refers to R's symbols; the harness never starts R. Run it through
# validation/slurm/m27_harness.sbatch, never on a login node.
#
#   validation/emptydrops_harness/build.sh <build dir>
set -euo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(cd -- "$here/../.." && pwd)
B=$1
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
export R_HOME=$R_ENV/lib/R
export PATH=$R_ENV/bin:$PATH
lib=$R_HOME/library
mkdir -p "$B"
log=$B/build.log
{
    echo "== $(date -Is) host=$(hostname)"
    echo "compiler: $(x86_64-conda-linux-gnu-c++ --version | head -n 1)"
    for p in Rcpp BH dqrng DropletUtils; do echo "$p $(sed -n 's/^Version: //p' "$lib/$p/DESCRIPTION")"; done
} > "$log"

# the installed headers are the fetched tarballs' (the build's host requirements, Part E)
diff -r "$lib/dqrng/include" "$root/third_party/src/dqrng-0.3.2/inst/include" >> "$log"
diff -r "$lib/BH/include/boost/random" "$root/third_party/src/BH-1.90.0-1/inst/include/boost/random" >> "$log"
diff "$lib/BH/include/boost/random/discrete_distribution.hpp" \
     "$root/third_party/src/BH-1.90.0-1/inst/include/boost/random/discrete_distribution.hpp" >> "$log"
echo "installed dqrng and BH random headers identical to third_party/src" >> "$log"

var() {
    "$R_HOME/bin/R" CMD make -s -f "$R_HOME/etc/Makeconf" -f - print <<EOF
print:
	@echo \$($1)
EOF
}
cxx=$(var CXX); cppflags=$(var CPPFLAGS); cxxflags=$(var CXXFLAGS); pic=$(var CXXPICFLAGS); ldflags=$(var LDFLAGS)
inc=(-I"$R_HOME/include" -I"$lib/Rcpp/include" -I"$lib/BH/include" -I"$lib/dqrng/include")
cmd=($cxx $cppflags "${inc[@]}" $cxxflags $pic -c "$here/harness.cc" -o "$B/harness.o")
echo "${cmd[*]}" >> "$log"
"${cmd[@]}" >> "$log" 2>&1
link=($cxx -o "$B/emptydrops_harness" "$B/harness.o" $ldflags -L"$R_HOME/lib" -lR -Wl,-rpath,"$R_HOME/lib")
echo "${link[*]}" >> "$log"
"${link[@]}" >> "$log" 2>&1
sha256sum "$B/emptydrops_harness" "$here/harness.cc" >> "$log"
echo "built $B/emptydrops_harness"
