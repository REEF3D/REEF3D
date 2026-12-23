#!/usr/bin/env python3
# The smell and the hearing of the fish in the Python tools, no REEF3D run needed.
#   * the Python form of the brain (tools/fish_brain/brain_server.py, "rules") against the C++ brain of REEF3D
#     (brain_test --dump, compiled here): the same decisions from the same senses for a fish that smells and hears
#   * fish_agents.py with a scent: 12 fish follow a plume upstream to its source, none without a nose
#   * fish_agents3d.py with a pile driver: a school beside it flees from the infrasound and not from a weak one; the exposure adds up
#   python3 fish_senses_check.py        exit 1 on a failure
# Architect: Hans Bihs
import json, math, os, subprocess, sys, tempfile

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "fish_agents"))
import numpy as np                 # noqa: E402
import fish_agents as fa           # noqa: E402
import fish_agents3d as f3         # noqa: E402

nfail = npass = 0


def check(ok, what):
    global nfail, npass
    print(("  ok    " if ok else "  FAIL  ") + what)
    if ok:
        npass += 1
    else:
        nfail += 1


# 1. the two forms of the brain
tmp = tempfile.mkdtemp()
exe, dump = os.path.join(tmp, "brain_test"), os.path.join(tmp, "dump.jsonl")
subprocess.run([os.environ.get("CXX", "c++"), "-O2", "-std=c++17", "-I" + os.path.join(here, "..", "..", "src"),
                "-I" + os.path.join(here, "..", "..", "ThirdParty", "eigen-5.0.0"), "-DEIGEN_MPL2_ONLY",
                os.path.join(here, "brain_test.cpp"), "-o", exe], check=True)
subprocess.run([exe, "--dump", dump], check=True)
pr = st = None
n, worst, modes, wrong = 0, 0.0, {}, 0
for line in open(dump):
    m = json.loads(line)
    if "hello" in m:
        pr, st = m, {"side": 0.0, "refr": -1.0}
        continue
    d, o = fa.bs.rules(m, st, pr), m["own"]
    worst = max(worst, abs(d["f"] - o["f"]), abs(d["a"] - o["a"]), abs(d["b"] - o["b"]))
    wrong += d["mode"] != o["mode"]
    modes[o["mode"]] = modes.get(o["mode"], 0) + 1
    n += 1
check(worst < 1e-9 and wrong == 0 and all(k in modes for k in (7, 8, 9)),
      "the brain in Python and in C++: %d decisions, largest difference %.1e, modes %s" % (n, worst, dict(sorted(modes.items()))))

# 2. the agents up a plume
fish = [{"x": 12.0 + 0.3 * k, "z": 4.0 + 0.4 * k, "h": 30.0 * k} for k in range(12)]
case = {"T": 90.0, "dt": 0.02, "out_dt": 1.0, "body": {"r_fish": 0.0}, "brain": {"U_des": 0.5, "b_max": 1.0, "D": 1.5},
        "flow": {"type": "uniform", "u": [0.2, 0.0]}, "box": [0, 20, 0, 12], "walls": [0, 0, 1, 1], "fish": fish,
        "scent": {"c_th": 0.02, "plume": [2.0, 6.0, 1.0, 0.2, 0.005]}, "goal_line": [2.5, 5.0, 2.5, 7.0]}
a, _ = fa.run(case)
b, _ = fa.run(dict(case, scent=dict(case["scent"], c_th=1.0e9)))
na, nb = (sum(f.t_goal is not None for f in q) for q in (a, b))
check(na >= 11 and nb <= 2, "the agents: %d of 12 swim up the plume to its source, %d of 12 without smelling it" % (na, nb))

# 3. a school beside a pile driver
sc = {"T": 120.0, "dt": 0.02, "out_dt": 1.0, "seed": 1, "body": {"L": 0.6, "f0": 1.5, "s": 0.6, "r_fish": 0.1},
      "brain": {"U_des": 0.3, "b_max": 1.0, "D": 1.5, "s0": 0.6}, "box": [-20, 20, -20, 20, -10, 0], "walls": [0, 0, 0, 0],
      "fish": {"n": 12, "school": {"c": [0, 0], "r": [2, 5], "z": [-6, -2], "U": 0.3}},
      "sound": {"pile": [-30, 0, -5], "t0": 60, "dt": 1.5, "n": 20, "r1": 10, "SEL1": 177, "peak1": 200, "a_lo1": 0.1, "a_hi1": 50}}
f1, r1 = f3.run(sc)
f2, r2 = f3.run(dict(sc, sound=dict(sc["sound"], a_lo1=0.001)))
m1, m2 = f3.sound_metrics(f1, sc["sound"]), f3.sound_metrics(f2, sc["sound"])


def mean_x(rows, t0, t1):
    R = np.array(rows)
    return float(R[(R[:, 0] > t0) & (R[:, 0] < t1), 2].mean())


dx = mean_x(r1, 80, 95) - mean_x(r2, 80, 95)
want = 177.0 - 15.0 * math.log10(30.4 / 10.0) + 10.0 * math.log10(20)
check(m1["fled"] == 1.0 and m2["fled"] == 0.0 and dx > 2.0, "a pile driver at 30 m: the school flees from its infrasound (%.1f m away), not from a weak one" % dx)
check(abs(m2["SELcum_mean"] - want) < 0.5, "the exposure of 20 blows: %.1f dB re 1 uPa2 s (%.1f)" % (m2["SELcum_mean"], want))

print("%d passed, %d failed" % (npass, nfail))
sys.exit(1 if nfail else 0)
