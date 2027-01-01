#!/usr/bin/env python3
# Architect: Hans Bihs
#
# The kernel text of REEFMG on a device (src/reefmg_device_kernels.h) with the entry points of src/reefmg_device_metal.cpp, as the
# Metal compiler gets it, checked on any machine: compiled as C++ with the words of the Metal Shading Language mapped to C++, a
# double in the single precision arithmetic an error; every kernel of the list ps_names has an entry point, in the order of the
# enum, and no entry point uses a buffer index twice. This is not the Metal compiler: it catches a text that does not survive the
# stringification, a wrong name or argument, a double literal.
#
#   python3 Regression/unit/reefmg_device_msl_check.py --reef3d <repository root> [--cxx g++] [--keep file]
import argparse, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--reef3d", required=True)
ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
ap.add_argument("--keep", default=None, help="write the text of the check to this file")
a = ap.parse_args()
src = os.path.join(a.reef3d, "src")
me = "reefmg_device_msl_check"

metal = open(os.path.join(src, "reefmg_device_metal.cpp")).read()
parts = dict(re.findall(r'(rmg_metal_\w+) = R"MSL\((.*?)\)MSL"', metal, re.S))
if "rmg_metal_prelude" not in parts or len(parts) < 4:
    sys.exit(me + ": the texts of reefmg_device_metal.cpp not found")

names = re.findall(r'"(\w+)"', re.search(r"ps_names\[PS_N\]=\{(.*?)\};", metal, re.S).group(1))
enum = re.sub(r"//[^\n]*", "", re.search(r"enum \{(PS_SMOOTH=0.*?)\};", metal, re.S).group(1))
enum = [e.split("=")[0].strip() for e in enum.split(",")]
enum = [e for e in enum if e and e not in ("PS_N1", "PS_N2", "PS_N")]
if [e[3:].lower() for e in enum] != [n[2:] for n in names]:
    sys.exit(me + ": FAILED, ps_names and the enum of the kernels differ:\n%s\n%s" % (enum, names))

entries = "".join(t for n, t in parts.items() if n != "rmg_metal_prelude")
found = {}
for m in re.finditer(r"kernel void (\w+)\((.*?)\)\s*\{", entries, re.S):
    ix = re.findall(r"\[\[buffer\((\d+)\)\]\]", m.group(2))
    if len(ix) != len(set(ix)):
        sys.exit(me + ": FAILED, a buffer index twice in " + m.group(1))
    found[m.group(1)] = ix
miss = [n for n in names if n not in found]
if miss:
    sys.exit(me + ": FAILED, no entry point for " + ", ".join(miss))

emu = r'''
#include <cmath>
typedef unsigned char uchar;
typedef unsigned int uint;
struct half {float v; half(){} explicit half(float x):v(x){} operator float() const {return v;}};
struct uint2 {uint x,y;}; struct uint3 {uint x,y,z;}; struct int2 {int x,y;};
namespace mem_flags { enum {mem_device,mem_threadgroup}; }
inline void threadgroup_barrier(int){}
using std::sqrt; using std::fma;
#define constant const
#define device
#define threadgroup
#define kernel
'''
with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "dump.cpp")
    open(d, "w").write('#include "reefmg_device_kernels.h"\n#include <cstdio>\n'
                       'int main(){fputs(rmg_kern::rmg_kernel_source,stdout);return 0;}\n')
    exe = os.path.join(tmp, "dump")
    r = subprocess.run([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        open(d, "w").write('#include "reefmg_device_kernels.h"\n#include <cstdio>\nint main(){fputs(rmg_kernel_source,stdout);return 0;}\n')
        subprocess.check_call([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe])
    text = subprocess.check_output([exe]).decode()
    full = emu + parts["rmg_metal_prelude"] + "\n" + text + "\n" + re.sub(r"\[\[[^\]]*\]\]", "", entries)
    t = os.path.join(tmp, "msl_as_cpp.cpp")
    open(t, "w").write(full)
    if a.keep:
        open(a.keep, "w").write(full)
    r = subprocess.run([a.cxx, "-std=c++17", "-fsyntax-only", "-Wall", "-Wdouble-promotion", "-Wfloat-conversion",
                        "-Werror=double-promotion", "-Werror=float-conversion", "-Wno-unused", "-Wno-vla", t],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(r.stdout.decode()[:6000])
        sys.exit(me + ": FAILED")
    bad = [w for w in ("double", "std::", "nullptr", "static", "long") if re.search(r"\b" + re.escape(w) + r"\b", text)]
    if bad:
        sys.exit(me + ": FAILED, words outside the common subset in the kernel text: " + ", ".join(bad))
print(me + ": %d kernels, %d characters of kernel text: compiles as single precision C++" % (len(names), len(text)))
