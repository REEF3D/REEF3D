#!/usr/bin/env python3
# The evolution of the learnt goal of the fish brain (tools/fish_learning/fish_evolve.cpp, X 213), compiled and run here, no
# REEF3D run needed (about a minute).
#   * 40 generations of a school of 48 fish from random genes: the school finds the source of a scent far more often than the first one
#   * the same seed gives the same genes, bitwise (on any number of threads)
#   * the brain delivered with the tool (brains/scent_home.dat) and the designed one find it on 60 worlds that it never saw,
#     a fish without a nose seldom does (by chance, casting between the banks)
#   python3 fish_learning_check.py        exit 1 on a failure
# Architect: Hans Bihs
import os, re, subprocess, sys, tempfile

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, "..", "..")
tool = os.path.join(root, "tools", "fish_learning")
tmp = tempfile.mkdtemp()
exe = os.path.join(tmp, "fish_evolve")
cmd = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-I" + os.path.join(root, "src"), "-I" + os.path.join(root, "ThirdParty", "eigen-5.0.0"),
       "-DEIGEN_MPL2_ONLY", os.path.join(tool, "fish_evolve.cpp"), "-o", exe]
if subprocess.run(cmd[:1] + ["-fopenmp"] + cmd[1:], stderr=subprocess.DEVNULL).returncode != 0:
    subprocess.run(cmd, check=True)            # (Apple clang without OpenMP: one thread)
nfail = npass = 0


def check(ok, what):
    global nfail, npass
    print(("  ok    " if ok else "  FAIL  ") + what)
    if ok:
        npass += 1
    else:
        nfail += 1


def run(*a, threads=None):
    env = dict(os.environ)
    if threads:
        env["OMP_NUM_THREADS"] = str(threads)
    return subprocess.run([exe] + list(a), capture_output=True, text=True, check=True, env=env).stdout


log, w = os.path.join(tmp, "e.csv"), os.path.join(tmp, "w.dat")
run("evolve", "--gen", "40", "--pop", "48", "--worlds", "4", "--seed", "3", "--out", w, "--log", log)
R = [[float(x) for x in r.split(",")] for r in open(log).read().split("\n")[1:] if r]
a0, a1 = R[0][3], sum(r[3] for r in R[-5:]) / 5
check(a1 > 0.4 and a1 > 3.0 * a0, "evolution: %.0f %% of the first school reach the source, %.0f %% of the last five" % (100 * a0, 100 * a1))
g = [open(w).read()]
for n, t in ((1, 1), (2, 3)):
    f = os.path.join(tmp, "w%d.dat" % n)
    run("evolve", "--gen", "3", "--pop", "48", "--worlds", "2", "--seed", "3", "--out", f, threads=t)
    g.append(open(f).read())
check(g[1] == g[2], "the same seed on 1 and 3 threads: the same genes, bitwise")


def arrived(*a):
    return float(re.search(r"arrived ([0-9.]+)", run("test", "--worlds", "60", *a)).group(1))


b = os.path.join(tool, "brains", "scent_home.dat")
x = [arrived("--brain", q) for q in (b, "rules", "none")]
check(x[0] > 0.9 and x[1] > 0.9 and x[2] < 0.3, "60 new worlds: the evolved goal arrives in %.0f %%, the designed one in %.0f %%, without a nose %.0f %%" % tuple(100 * q for q in x))
print("%d passed, %d failed" % (npass, nfail))
sys.exit(1 if nfail else 0)
