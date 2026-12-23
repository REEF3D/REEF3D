#!/usr/bin/env python3
# Architect: Hans Bihs
#
# The kernel text of REEF3D::SEASTATE on a device as the Metal compiler gets it (src/seastate_device_metal.cpp: prelude +
# sdk_kernel_source of src/seastate_device_kernels.h + the entry points), checked on any machine: the text is compiled
# as C++ with the words of the Metal Shading Language mapped to C++ (kernel, constant, device, threadgroup, uint2, the
# barriers, the sums over a SIMD group), and the buffers of every entry point are checked (an index twice, an index
# above 30). This is not the Metal compiler: it catches a text that does not survive the stringification, a call with
# the wrong arguments, a name the prelude does not define and a buffer index used twice.
#
#   python3 Regression/unit/seastate_device_msl_check.py --reef3d <repository root> [--cxx g++] [--keep file]
import argparse, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--reef3d", required=True)
ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
ap.add_argument("--keep", default=None, help="write the text of the check to this file")
a = ap.parse_args()
src = os.path.join(a.reef3d, "src")

metal = open(os.path.join(src, "seastate_device_metal.cpp")).read()
m1 = re.search(r'sdk_prelude = R"MSL\((.*?)\)MSL"', metal, re.S)
m2 = re.search(r'sdk_entries = R"MSL\((.*?)\)MSL"', metal, re.S)
if not m1 or not m2:
    sys.exit("seastate_device_msl_check: the prelude or the entries of seastate_device_metal.cpp not found")
prelude, entries = m1.group(1), m2.group(1)
names = re.search(r'ps_names\[PS_N\] = \{(.*?)\};', metal, re.S)
names = re.findall(r'"(k_\w+)"', names.group(1)) if names else []

dump = r'''
#include "seastate_device_kernels.h"
#include <cstdio>
int main()
{
    fputs(sdk_kernel_source,stdout);
    return 0;
}
'''
emu = r'''
#include <cmath>
#include <algorithm>
typedef unsigned int uint;
struct uint2 {uint x, y;};
struct uint3 {uint x, y, z;};
using std::sqrt; using std::exp; using std::tanh; using std::pow; using std::sinh; using std::sin; using std::log;
using std::cos; using std::atan2; using std::fabs; using std::floor;
inline float max(float a, float b){return a>b ? a : b;}
inline float min(float a, float b){return a<b ? a : b;}
inline float clamp(float x, float a, float b){return x<a ? a : (x>b ? b : x);}
inline float simd_sum(float x){return x;}
inline float simd_max(float x){return x;}
struct mem_flags {enum {mem_none, mem_device, mem_threadgroup};};
inline void threadgroup_barrier(int){}
inline void simdgroup_barrier(int){}
#define constant const
#define device
#define threadgroup
#define kernel
'''
with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "dump.cpp")
    open(d, "w").write(dump)
    exe = os.path.join(tmp, "dump")
    subprocess.check_call([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe])
    text = subprocess.check_output([exe]).decode()
    # the attributes of the arguments ([[buffer(n)]], [[threadgroup(0)]], ...) are not C++
    full = emu + prelude + "\n" + text + "\n" + re.sub(r"\[\[[^\]]*\]\]", "", entries)
    t = os.path.join(tmp, "msl_as_cpp.cpp")
    open(t, "w").write(full)
    if a.keep:
        open(a.keep, "w").write(full)
    r = subprocess.run([a.cxx, "-std=c++17", "-fsyntax-only", "-Wall", "-Wno-attributes", "-Wno-unused", "-Wno-parentheses",
                        "-Wno-maybe-uninitialized", "-Wno-sign-compare", t], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = r.stdout.decode()
    if r.returncode != 0:
        print(out)
        sys.exit("seastate_device_msl_check: FAILED")

bad = []
found = []
for m in re.finditer(r'kernel void (k_\w+)\((.*?)\)\s*\{', entries, re.S):
    name, args = m.group(1), m.group(2)
    found.append(name)
    idx = [int(x) for x in re.findall(r'\[\[buffer\((\d+)\)\]\]', args)]
    dup = sorted(set(i for i in idx if idx.count(i) > 1))
    if dup:
        bad.append("%s: buffer index %s twice" % (name, ", ".join(map(str, dup))))
    if idx and max(idx) > 30:
        bad.append("%s: buffer index %d above 30" % (name, max(idx)))
for n in names:
    if n not in found:
        bad.append("%s: in ps_names, no entry point" % n)
for n in found:
    if names and n not in names:
        bad.append("%s: an entry point without a pipeline (ps_names)" % n)
if re.search(r"\bdouble\b|std::|\bstatic\b", text):
    bad.append("words outside the common subset in the kernel text (double, std::, static)")
if bad:
    sys.exit("seastate_device_msl_check: FAILED\n  " + "\n  ".join(bad))
print("seastate_device_msl_check: %d entry points, %d characters of kernel text: compile as C++, the buffers of every entry "
      "point distinct" % (len(found), len(text)))
