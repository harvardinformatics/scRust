#!/bin/bash
# Builds the xgboost harness (docs/PLAN.md D3; milestone M18) from the R package's own sources,
# xgboost 3.2.0.1 (third_party/src/xgboost-3.2.0.1, fetched by third_party/fetch_sources.sh), with
# the production R env's compiler and flags. Run it through validation/slurm/m18_xgb_harness.sbatch
# (mode build), never on a login node.
#
#   validation/xgb_harness/build.sh <build dir>
#
# How (so the objects are compiled exactly as R CMD INSTALL compiles the package):
#   1. copies the package source into <build dir>/pkg and runs its own ./configure with the R env
#      on PATH, which writes src/Makevars (the defines, OpenMP and the object list);
#   2. makes the package's objects with R CMD make -f Makevars -f $R_HOME/etc/Makeconf (R CMD sets
#      R_SHARE_DIR, R_INCLUDE_DIR and the rest as for an install), passing the
#      C++17 variables R CMD INSTALL passes for CXX_STD = CXX17 (CXX = $(CXX17) $(CXX17STD),
#      CXXFLAGS = $(CXX17FLAGS), CXXPICFLAGS = $(CXX17PICFLAGS)); every compile line is logged in
#      <build dir>/build.log;
#   3. leaves out the R glue (xgboost_R.o, init.o) and replaces xgboost_custom.o with
#      harness_custom.o (the same definitions without R);
#   4. inserts one call into Learner::UpdateOneIter (src/src/learner.cc), after the gradient is
#      computed: the observer that dumps the gradients and margins, null unless the harness sets
#      it. It reads only; the inserted text is in build.log;
#   5. compiles harness.cc with the same flags and links <build dir>/xgb_harness.
set -euo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(cd -- "$here/../.." && pwd)
B=$1
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
export R_HOME=$R_ENV/lib/R
export PATH=$R_ENV/bin:$PATH
src=$root/third_party/src/xgboost-3.2.0.1
[ -f "$src/DESCRIPTION" ] || { echo "no xgboost source; run third_party/fetch_sources.sh" >&2; exit 2; }
grep -q '^Version: 3.2.0.1$' "$src/DESCRIPTION" || { echo "unexpected xgboost version" >&2; exit 2; }

rm -rf "$B"
mkdir -p "$B"
log=$B/build.log
cp -r "$src" "$B/pkg"
cd "$B/pkg"
{
    echo "== $(date -Is) host=$(hostname)"
    echo "compiler: $(x86_64-conda-linux-gnu-c++ --version | head -n 1)"
    echo "R_HOME=$R_HOME"
    echo "== configure"
} > "$log"
./configure >> "$log" 2>&1
echo "== src/Makevars" >> "$log"
cat src/Makevars >> "$log"

# 4. the gradient observer
python3 -I - src/src/learner.cc >> "$log" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
decl = ('extern "C" void (*xgboost_harness_gradient_hook)(int, const void *, std::size_t, '
        'const float *, std::size_t);\n')
anchor_inc = '#include "xgboost/learner.h"\n'
call_anchor = '    TrainingObserver::Instance().Observe(gpair_.Grad()->Data(), "Gradients");\n'
call = ('    if (xgboost_harness_gradient_hook) {  // scRust xgboost harness: read-only observer\n'
        '      auto const &hg = gpair_.Grad()->Data()->ConstHostVector();\n'
        '      auto const &hp = predt->predictions.ConstHostVector();\n'
        '      xgboost_harness_gradient_hook(iter, hg.data(), hg.size(), hp.data(), hp.size());\n'
        '    }\n')
assert s.count(anchor_inc) == 1 and s.count(call_anchor) == 1, "learner.cc anchors not found"
s = s.replace(anchor_inc, anchor_inc + decl, 1).replace(call_anchor, call_anchor + call, 1)
open(p, "w").write(s)
print("== learner.cc: inserted after", repr(anchor_inc), ":", decl, "and after", repr(call_anchor), ":\n" + call)
EOF

cd src
cp "$here/harness_custom.cc" harness_custom.cc
cp "$here/harness.cc" harness.cc
objects=$(python3 -I - Makevars <<'EOF'
import re, sys
s = open(sys.argv[1]).read().replace("\\\n", " ")
m = re.search(r"^OBJECTS\s*=(.*)$", s, re.M)
objs = [o.replace("$(PKGROOT)", ".") for o in m.group(1).split()]
objs = [o for o in objs if o not in ("./xgboost_R.o", "./init.o", "./xgboost_custom.o")]
print(" ".join(objs))
EOF
)
mk=("$R_HOME/bin/R" CMD make -f Makevars -f "$R_HOME/etc/Makeconf"
    "CXX=\$(CXX17) \$(CXX17STD)" "CXXFLAGS=\$(CXX17FLAGS)" "CXXPICFLAGS=\$(CXX17PICFLAGS)")
echo "== make (objects)" >> "$log"
"${mk[@]}" -j"${SLURM_CPUS_PER_TASK:-1}" $objects harness_custom.o harness.o >> "$log" 2>&1
echo "== link" >> "$log"
cxx=$("$R_HOME/bin/R" CMD make -s -f "$R_HOME/etc/Makeconf" -f - print <<'EOF'
print:
	@echo $(CXX17) $(CXX17STD)
EOF
)
ldflags=$("$R_HOME/bin/R" CMD make -s -f "$R_HOME/etc/Makeconf" -f - print <<'EOF'
print:
	@echo $(LDFLAGS)
EOF
)
echo "$cxx -o $B/xgb_harness harness.o harness_custom.o <objects> -fopenmp -pthread $ldflags" >> "$log"
$cxx -o "$B/xgb_harness" harness.o harness_custom.o $objects -fopenmp -pthread $ldflags >> "$log" 2>&1
echo "== done: $B/xgb_harness" >> "$log"
sha256sum "$B/xgb_harness" >> "$log"
echo "built $B/xgb_harness"
