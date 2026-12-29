#!/usr/bin/env python3
# Architect: Hans Bihs
#
# The kernel text of REEF3D::SFLOW on a device as the Metal compiler gets it (src/sflow_device_metal.cpp: prelude +
# sfl_kernel_source + sfl_si_kernel_source + sfl_tu_kernel_source + the entry points), checked on any machine: the text is compiled as C++ with
# the words of the Metal Shading Language mapped to C++. For every kernel the entry point must exist, use no buffer index
# twice and none above 30, and hand the buffers to the kernel in the order of the reference device (SFL_LAUNCH: f[n], b[n]
# is buffer n+1). This is not the Metal compiler: it catches a text that does not survive the stringification, a call with
# the wrong arguments, a name the prelude does not define and a buffer that is bound in another place.
#
#   python3 Regression/unit/sflow_device_msl_check.py --reef3d <repository root> [--cxx g++] [--keep file]
import argparse, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--reef3d", required=True)
ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
ap.add_argument("--keep", default=None, help="write the text of the check to this file")
a = ap.parse_args()
src = os.path.join(a.reef3d, "src")

metal = open(os.path.join(src, "sflow_device_metal.cpp")).read()
part = {}
for w in ("sfl_metal_prelude", "sfl_metal_entries", "sfl_metal_si_entries", "sfl_metal_tu_entries"):
    m = re.search(w + r' = R"MSL\((.*?)\)MSL"', metal, re.S)
    if not m:
        sys.exit("sflow_device_msl_check: %s of sflow_device_metal.cpp not found" % w)
    part[w] = m.group(1)
entries = part["sfl_metal_entries"] + "\n" + part["sfl_metal_si_entries"] + "\n" + part["sfl_metal_tu_entries"]

dump = r'''
#include "sflow_device_si_kernels.h"
#include "sflow_device_turb_kernels.h"
#include <cstdio>
int main()
{
    fputs(sfl_kernel_source,stdout);
    fputs("\n",stdout);
    fputs(sfl_si_kernel_source,stdout);
    fputs("\n",stdout);
    fputs(sfl_tu_kernel_source,stdout);
    fputs("\n@@\n",stdout);
    for(int k=0;k<SIK_N;++k)
    puts(sfl_kernel_names[k]);
    return 0;
}
'''
emu = r'''
#include <cmath>
typedef unsigned int uint;
typedef unsigned char uchar;
struct uint2 {uint x, y;};
using std::sqrt; using std::exp; using std::log; using std::pow;
struct mem_flags {enum {mem_none, mem_device, mem_threadgroup};};
inline void threadgroup_barrier(int){}
#define constant const
#define device
#define kernel
'''
with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "dump.cpp")
    open(d, "w").write(dump)
    exe = os.path.join(tmp, "dump")
    subprocess.check_call([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe])
    text, names = subprocess.check_output([exe]).decode().split("\n@@\n")
    names = names.split()
    full = emu + part["sfl_metal_prelude"] + "\n" + text + "\n" + re.sub(r"\[\[[^\]]*\]\]", "", entries)
    t = os.path.join(tmp, "msl_as_cpp.cpp")
    open(t, "w").write(full)
    if a.keep:
        open(a.keep, "w").write(full)
    r = subprocess.run([a.cxx, "-std=c++17", "-fsyntax-only", "-w", t], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(r.stdout.decode())
        sys.exit("sflow_device_msl_check: FAILED")

# the calls of the reference device: kernel function -> the buffers in the order of its arguments
def split(s):
    out, depth, cur = [], 0, ""
    for c in s:
        if c == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
            continue
        depth += c in "([" 
        depth -= c in ")]"
        cur += c
    return out + [cur.strip()]

def calls(s):
    for m in re.finditer(r"\b(sf[lx]_\w+|sis_\w+|nhx_\w+|shx_\w+|stu_\w+)\(\s*P\s*,", s):
        n, depth = m.end(), 1
        while depth:
            depth += s[n] == "("
            depth -= s[n] == ")"
            n += 1
        yield m.group(1), split(s[m.end():n - 1])

ref = {}
for h in ("sflow_device_kernels.h", "sflow_device_si_kernels.h", "sflow_device_turb_kernels.h"):
    s = open(os.path.join(src, h)).read().replace("\\\n", "\n")
    for f, args in calls(s):
        b = [re.fullmatch(r"[fb]\[(\d+)\]", x) for x in args]
        b = [int(x.group(1)) + 1 for x in b if x]
        if b:
            ref.setdefault(f, []).append(b)

bad, found, order = [], [], 0
for m in re.finditer(r"kernel void (k_\w+)\((.*?)\)\s*\n\{(.*?)\n\}", entries, re.S):
    name, args, body = m.groups()
    found.append(name)
    buf = {v: int(n) for v, n in re.findall(r"(\w+)\s*\[\[buffer\((\d+)\)\]\]", args)}
    idx = sorted(buf.values())
    if len(set(idx)) != len(idx):
        bad.append("%s: a buffer index twice" % name)
    if idx and idx[-1] > 30:
        bad.append("%s: buffer index %d above 30" % (name, idx[-1]))
    for f, cargs in calls(body):
        b = [buf[x] for x in cargs if x in buf]
        if f in ref:
            order += 1
            if b not in ref[f]:
                bad.append("%s: %s gets the buffers %s, on the reference device %s" % (name, f, b, ref[f][0]))
for n in names:
    if n not in found:
        bad.append("%s: in sfl_kernel_names, no entry point" % n)
for n in found:
    if n not in names:
        bad.append("%s: an entry point without a pipeline (sfl_kernel_names)" % n)
if re.search(r"\bdouble\b|std::|\bstatic\b", text):
    bad.append("words outside the common subset in the kernel text (double, std::, static)")
if bad:
    sys.exit("sflow_device_msl_check: FAILED\n  " + "\n  ".join(bad))
print("sflow_device_msl_check: %d entry points, %d characters of kernel text: compile as C++, the buffers of %d of them "
      "in the order of the reference device" % (len(found), len(text), order))
