#!/bin/sh
# Compiles REEF3D::CORAL and its unit tests against LLVM's libc++, the C++ library of macOS (no linking, no run), from
# Regression/unit:  sh coral_libcxx_check.sh
# libc++ lacks parts of the standard that libstdc++ (g++ on Linux) has, e.g. the special functions std::cyl_bessel_j and
# std::fabs of a complex value; this finds them on Linux before a build on macOS does. On Linux it needs clang and
# libc++ (Ubuntu: apt install clang libc++-dev libc++abi-dev); on macOS it uses Apple's clang++.
# src/coral/reef3d/ needs mpi.h: from MPI_INC or mpicxx --showme:compile, otherwise left out (said so).
# Architect: Hans Bihs
CXX=${CXX:-clang++}
JOBS=${JOBS:-4}
STD=""
[ "$(uname -s)" = "Darwin" ] || STD="-stdlib=libc++"
FLAGS="$STD -std=c++20 -fsyntax-only -w -DEIGEN_NO_DEBUG -DEIGEN_MPL2_ONLY -I../../ThirdParty/eigen-5.0.0 -I../../src"
if ! printf '#include<vector>\nint main(){}\n' | $CXX $FLAGS -x c++ - 2>/dev/null; then
    echo "coral_libcxx_check: $CXX $STD does not compile (clang and libc++ installed?)"; exit 2
fi
MPIF=""
if [ -n "$MPI_INC" ]; then MPIF="-I$MPI_INC"
elif command -v mpicxx >/dev/null 2>&1; then MPIF=$(mpicxx --showme:compile 2>/dev/null); fi
SKIP="-path ../../src/coral/reef3d"
if [ -n "$MPIF" ] || printf '#include<mpi.h>\n' | $CXX $FLAGS -x c++ - 2>/dev/null; then SKIP="-path /none"; fi
LOG=$(mktemp)
trap 'rm -f "$LOG"' EXIT
{ find ../../src/coral -name '*.cpp' -not $SKIP/'*'; ls coral_*.cpp; } |
    xargs -P "$JOBS" -I{} sh -c "$CXX $FLAGS $MPIF {} > /dev/null 2>&1 || { echo FAIL {}; $CXX $FLAGS $MPIF {} 2>&1 | grep 'error:' | head -5; }" > "$LOG"
n=$( { find ../../src/coral -name '*.cpp' -not $SKIP/'*'; ls coral_*.cpp; } | wc -l | tr -d ' ')
nf=$(grep -c '^FAIL' "$LOG")
cat "$LOG"
[ "$SKIP" = "-path /none" ] || echo "src/coral/reef3d/ left out: no mpi.h (set MPI_INC)"
echo "libc++: $n files, $nf failed"
[ "$nf" = 0 ]
