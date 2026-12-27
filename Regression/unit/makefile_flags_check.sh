#!/usr/bin/env bash
# The stamp of the compiler flags in the Makefile (build/<config>/flags.txt): other flags recompile the precompiled header
# and every object, the same flags nothing. A small tree of seven sources with the Makefile and src/reef3d_pch.h of this
# repository in a temporary folder; needs mpicxx and a compiler with OpenMP (else the OMP steps are skipped).
#   Regression/unit/makefile_flags_check.sh          (about half a minute; exit code = failed checks)
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
cd "$tmp" || exit 1
mkdir -p src/coral/app ThirdParty
cp "$root/Makefile" . && cp "$root/src/reef3d_pch.h" src/ && ln -s "$root/ThirdParty/eigen-5.0.0" ThirdParty/eigen-5.0.0
echo 'int f(); int g(); int main(){return f()+g();}' > src/driver.cpp
echo 'int g(){return 0;}' > src/driver_log.cpp
echo 'int f(){return 0;}' > src/a.cpp
echo 'int main(){return 0;}' > src/coral/app/coral_main.cpp
for f in dem_core dem_core_detect dem_shape; do echo "int $f(){return 0;}" > src/$f.cpp; done      # in the list of CORAL too
git init -q . && git add -A > /dev/null 2>&1 && git -c user.name=t -c user.email=t@localhost commit -qm t

fail=0
# step <text> <compiler calls expected> <make arguments>
step()
{
    local text=$1 want=$2 e n; shift 2
    sleep 1            # make 3.81 (macOS) compares times to the second
    make "$@" > log 2>&1; e=$?
    n=$(grep -c -E ' -c ' log)
    if [ $e -eq 0 ] && [ "$n" -eq "$want" ]; then echo "  PASS  $text ($n compiled)"
    else echo "  FAIL  $text: exit $e, $n compiled instead of $want; $(grep -m1 -i error log)"; fail=$((fail+1)); fi
}

omp=$(make info 2>/dev/null | sed -n 's|.*PCH / LTO / OMP: .* / .* / ||p')
step "first build" 7 OMP=0
step "the same flags" 0 OMP=0
if [ "$omp" = 1 ]; then
    step "OpenMP on, as after libomp was installed: the header and every object" 7
    sleep 1; touch src/a.cpp
    step "one source changed: accepted by the header" 1
    step "the same flags" 0
    step "OpenMP off again" 7 OMP=0
fi
step "LTO=thin is the default: a variable with an n in it" 0 OMP=0 LTO=thin
step "LTO=0" 7 OMP=0 LTO=0
make -n OMP=0 > /dev/null 2>&1; make info > /dev/null 2>&1
step "make -n and make info with other flags leave the stamp" 0 OMP=0 LTO=0
step "the coral configuration" 4 coral OMP=0
step "the same flags" 0 coral OMP=0
[ "$omp" = 1 ] && step "OpenMP on in the coral configuration" 4 coral
[ $fail -eq 0 ] && echo "all passed" || echo "FAILED: $fail"
exit $fail
