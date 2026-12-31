#!/usr/bin/env python3
# Architect: Hans Bihs
#
# The kernel text of REEF3D::FNPF on a device (src/fnpf_device_kernels.h) as the Metal compiler gets it
# (src/fnpf_device_metal.cpp: prelude + fnk_kernel_source + one entry per kernel), checked on any machine:
# the text is compiled as C++ with the words of the Metal Shading Language mapped to C++ (constant, device,
# kernel, uchar, precise::sin, cos and exp, the [[buffer(n)]] attributes) and the warnings for a double sneaking into
# the single precision arithmetic turned into errors. This is not the Metal compiler: it catches a text
# that does not survive the stringification, a name the prelude does not define, a double literal and a name
# that is a type or keyword of the Metal Shading Language (a parameter called half).
#
#   python3 Regression/unit/fnpf_device_msl_check.py --reef3d <repository root> [--cxx g++] [--keep file]
import argparse, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--reef3d", required=True)
ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
ap.add_argument("--keep", default=None, help="write the text of the check to this file")
a = ap.parse_args()
src = os.path.join(a.reef3d, "src")

metal = open(os.path.join(src, "fnpf_device_metal.cpp")).read()
m = re.search(r'fnk_metal_prelude = R"MSL\((.*?)\)MSL"', metal, re.S)
if not m:
    sys.exit("fnpf_device_msl_check: the prelude of fnpf_device_metal.cpp not found")
prelude = m.group(1)

dump = r'''
#include "fnpf_device_kernels.h"
#include <cstdio>
int main()
{
    fputs(fnk_kernel_source,stdout);
    fputs("\n@@\n",stdout);
#define FNK_NAME(name,kind) puts(#name);
    FNK_KERNELS(FNK_NAME)
    return 0;
}
'''
with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "dump.cpp")
    open(d, "w").write(dump)
    exe = os.path.join(tmp, "dump")
    subprocess.check_call([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe])
    text, names = subprocess.check_output([exe]).decode().split("\n@@\n")
    names = names.split()

    emu = r'''
#include <cmath>
typedef unsigned char uchar;
typedef unsigned int uint;
namespace precise { inline float sin(float x){return std::sin(x);} inline float cos(float x){return std::cos(x);}
                    inline float exp(float x){return std::exp(x);} }
using std::sqrt; using std::exp; using std::log; using std::fma;
#define constant const
#define device
#define kernel
'''
    entries = ""
    for n in names:
        entries += ("kernel void k_%s(constant fnk_par &P, device float *F, device uchar *B, device int *I, uint g)\n"
                    "{\n    fnk_%s(P,int(g),F,B,I);\n}\n" % (n, n))
    full = emu + prelude + "\n" + text + "\n" + entries
    t = os.path.join(tmp, "msl_as_cpp.cpp")
    open(t, "w").write(full)
    if a.keep:
        open(a.keep, "w").write(full)
    r = subprocess.run([a.cxx, "-std=c++17", "-fsyntax-only", "-Wall", "-Wdouble-promotion", "-Wfloat-conversion",
                        "-Werror=double-promotion", "-Werror=float-conversion", "-Wno-unused", t],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = r.stdout.decode()
    if r.returncode != 0:
        print(out)
        sys.exit("fnpf_device_msl_check: FAILED")
    # names that are types or keywords of the Metal Shading Language and cannot name a variable or member
    reserved = ("half uint ushort uchar char short size_t ptrdiff_t kernel vertex fragment constant thread_local "
                "inout sampler visible patch mesh object float2 float3 float4 int2 int3 int4 half2 half3 half4 uint2 uint3 "
                "uint4 atomic_int atomic_uint register goto union typename template class namespace new delete this operator "
                "private public protected virtual friend try catch throw ulong llong ullong").split()
    used = sorted(set(re.findall(r"[A-Za-z_]\w*", text)) & set(reserved))
    if used:
        sys.exit("fnpf_device_msl_check: FAILED, names reserved in the Metal Shading Language in the kernel text: " + ", ".join(used))
    bad = [w for w in ("double", "std::", "nullptr", "static ", "long ") if re.search(r"\b" + re.escape(w.strip()) + r"\b", text)]
    if bad:
        sys.exit("fnpf_device_msl_check: FAILED, words outside the common subset in the kernel text: " + ", ".join(bad))
    print("fnpf_device_msl_check: %d kernels (%s), %d characters of kernel text: compiles as single precision C++"
          % (len(names), ", ".join(names), len(text)))
