#!/usr/bin/env python3
# Architect: Hans Bihs
#
# The kernel text of REEF3D::NHFLOW on a device as the Metal compiler gets it (src/nhflow_device_metal.cpp: prelude +
# nhf_kernel_source, _turb, _edge, _si, _tr, _mb + the entry points k_ and kb_ of every kernel), checked on any machine:
# the text is compiled as C++ in single precision with the words of the Metal Shading Language mapped to C++. With
# clang++ the address spaces (device, constant) are checked too. This is not the Metal compiler: it catches a text that
# does not survive the stringification (a preprocessor line between the kernels is not in it), a name the prelude does not
# define, a double, a pointer handed on in the wrong address space.
#
#   python3 Regression/unit/nhflow_device_msl_check.py --reef3d <repository root> [--cxx clang++] [--keep file]
import argparse, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--reef3d", required=True)
ap.add_argument("--cxx", default=os.environ.get("CXX") or shutil.which("clang++") or "g++")
ap.add_argument("--keep", default=None, help="write the text of the check to this file")
a = ap.parse_args()
src = os.path.join(a.reef3d, "src")

metal = open(os.path.join(src, "nhflow_device_metal.cpp")).read()


def cut(pattern, what):
    m = re.search(pattern, metal, re.S)
    if not m:
        sys.exit("nhflow_device_msl_check: %s of nhflow_device_metal.cpp not found" % what)
    return m.group(1)


prelude = cut(r'nhf_metal_prelude = R"MSL\((.*?)\)MSL"', "nhf_metal_prelude")
entry = cut(r'(std::string nhf_metal_entry\(const char \*name\)\s*\{.*?\n    \})', "nhf_metal_entry")
batch = cut(r'(std::string nhf_metal_entry_batch\(const char \*name\)\s*\{.*?\n    \})', "nhf_metal_entry_batch")
sources = re.findall(r"src\+=(nhf_kernel_source\w*);", metal)      # in the order of the library
if not sources:
    sys.exit("nhflow_device_msl_check: the kernel sources of nhflow_device_metal.cpp not found")

dump = '#include "nhflow_device_kernels.h"\n#include <cstdio>\n#include <string>\n' + entry + "\n" + batch + '''
const char *names[NHK_N] = {
#define NHF_NAME(name,kind) #name,
NHF_KERNELS(NHF_NAME)
#undef NHF_NAME
};
int main()
{
''' + "".join('    fputs(%s,stdout);\n    fputs("\\n",stdout);\n' % s for s in sources) + '''
    fputs("\\n@@\\n",stdout);
    for(int k=0;k<NHK_N;++k)
    {
    fputs(nhf_metal_entry(names[k]).c_str(),stdout);
    fputs(nhf_metal_entry_batch(names[k]).c_str(),stdout);
    }
    return 0;
}
'''

F1 = "sqrt exp log cos sin tanh acos fabs floor ceil tan atan sinh cosh rint round trunc sign".split()
emu = '''
typedef unsigned int uint;
typedef unsigned char uchar;
namespace metal
{
''' + "".join("float %s(float);\n" % f for f in F1) + '''
float pow(float,float); float copysign(float,float); float fmin(float,float); float fmax(float,float);
float abs(float); int abs(int); float min(float,float); float max(float,float); int min(int,int); int max(int,int);
bool isfinite(float); bool isnan(float);
namespace precise
{
''' + "".join("float %s(float);\n" % f for f in F1) + '''
float pow(float,float);
}
}
#define kernel
#define thread
#ifdef __clang__
#define device __attribute__((address_space(1)))
#define constant const __attribute__((address_space(2)))
#else
#define device
#define constant const
#endif
#define double double_is_not_in_metal
typedef float half;
using namespace metal;
'''

with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "dump.cpp")
    open(d, "w").write(dump)
    exe = os.path.join(tmp, "dump")
    subprocess.check_call([a.cxx, "-std=c++17", "-w", "-I", src, d, "-o", exe])
    text, entries = subprocess.check_output([exe], text=True).split("\n@@\n")

    n = 0
    bad = []
    for m in re.finditer(r"kernel void (\w+)\((.*?)\)\s*\{", entries, re.S):
        n += 1
        ix = [int(x) for x in re.findall(r"\[\[buffer\((\d+)\)\]\]", m.group(2))]
        if len(set(ix)) != len(ix) or not ix or max(ix) > 30:
            bad.append("%s: buffers %s" % (m.group(1), ix))

    code = prelude + "\n" + text + "\n" + re.sub(r"\[\[[^]]*\]\]", "", entries)
    # MSL copies a struct out of any address space, C++ needs the constructors
    for s in sorted(set(re.findall(r"struct (\w+)\s*\{", code))):
        code = re.sub(r"struct %s\s*\{" % s,
                      "struct %s {\n#ifdef __clang__\n%s()=default; %s(const %s&)=default; %s(constant %s &o); "
                      "%s(const device %s &o);\n#endif\n" % ((s,) * 8), code, count=1)
    c = os.path.join(tmp, "msl.cpp")
    open(c, "w").write(emu + code)
    if a.keep:
        open(a.keep, "w").write(emu + code)

    r = subprocess.run([a.cxx, "-std=c++14", "-fsyntax-only", "-w", c], capture_output=True, text=True)
    if r.returncode:
        err = [l for l in r.stderr.splitlines() if "error" in l]
        bad += err[:20] + (["... %d errors" % len(err)] if len(err) > 20 else [])

for b in bad:
    print("FAIL " + b)
print("nhflow_device_msl_check: %d entries of %d kernels, %s: %s" % (n, n // 2, os.path.basename(a.cxx), "FAIL" if bad else "ok"))
sys.exit(1 if bad else 0)
