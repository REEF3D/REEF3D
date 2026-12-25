#!/usr/bin/env python3
# The net of a cage that moves, for the agent fish (tools/fish_agents/moving_net.py, "net_series" of fish_agents3d.py), no
# REEF3D run needed.
#   * a cage at rest: its volume and cuts exact; the distance to a crumpled net against points spread over it; the direction
#     to the inside is its gradient; points outside are held inside
#   * the rays against the walls of a cage
#   * a rigid net_series against the cylinder of "nets": the same school within the spread of a school
#   * a cage that closes to a fifth of its water and is swept 5 m downstream: no fish is left outside, the net moves them, the
#     depth band and the stations go with it; a fish is never nearer to the net than it is held
#   * cage_shape.py: a coral_results.dat written here comes back as the same nodes, the hold put in
#   python3 fish_cage_check.py        exit 1 on a failure
# Architect: Hans Bihs
import math, os, sys, tempfile

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "fish_agents"))
import numpy as np                 # noqa: E402
import moving_net as mn            # noqa: E402
import cage_shape as cs            # noqa: E402
import fish_agents3d as f3         # noqa: E402

nfail = npass = 0


def check(ok, what):
    global nfail, npass
    print(("  ok    " if ok else "  FAIL  ") + what)
    if ok:
        npass += 1
    else:
        nfail += 1


C, R, ZT, H = (10.0, 8.0), 4.0, 9.0, 5.0
rest = mn.rigid(C, R, ZT, H)
net = mn.MovingNet(rest)
A = 12.0 * R * R * math.sin(math.pi / 12.0)
S = net.sections([4.5, 6.3, 8.9])
check(abs(net.volume() / (A * H) - 1) < 1e-12 and np.abs(S[:, 0] / A - 1).max() < 1e-12 and np.abs(S[:, 1:] - C).max() < 1e-9,
      "a cage at rest: volume %.2f m3 and three cuts exact" % net.volume())
rng = np.random.default_rng(3)
X = rest["X"][0] + rng.normal(0.0, 0.2, rest["X"][0].shape)
crumpled = mn.MovingNet(dict(rest, X=X[None]))
P = rng.random((150, 3)) * [10, 10, 6] + [5, 3, 3.5]
d, n = crumpled.distance(P)
w = rng.dirichlet([1, 1, 1], 1500)
Q = np.einsum("kj,mjc->mkc", w, X[rest["tri"]]).reshape(-1, 3)
b = np.array([np.linalg.norm(Q - p, axis=1).min() for p in P])
check((np.abs(d) - b).max() < 1e-9 and (b - np.abs(d)).max() < 0.05, "a crumpled net: the distance never above, at most %.3f m below that to points on it" % (b - np.abs(d)).max())
g = (crumpled.distance(P + 1e-5 * n)[0] - d) / 1e-5
check(np.abs(np.median(g) - 1) < 1e-4 and (np.abs(g - 1) < 1e-2).mean() > 0.95, "the direction to the inside is its gradient")
H_, moved = net.hold(np.array([[15.0, 8, 6], [10, 8, 3.0], [13.9, 8, 4.02], [10, 8, 7]]), 0.1)
check(net.distance(H_)[0].min() > 0.0999 and list(moved) == [True, True, True, False], "points outside are held 0.1 m inside, one inside is left")
r = net.rays([10.0, 8.0, 7.0], np.array([[1.0, 0, 0], [0, -1, 0], [math.cos(math.pi / 24), math.sin(math.pi / 24), 0]]))
check(np.abs(r - [R, R, R * math.cos(math.pi / 24)]).max() < 1e-9, "rays to a corner and to the middle of a side")


def case(T, **kw):
    c = {"T": T, "dt": 0.02, "out_dt": 1.0, "seed": 5,
         "body": {"L": 0.6, "f0": 1.6, "s": 0.55, "n_up": 3.0, "n_down": 4.3, "tau_coast": 9.0, "C_brake": 3.5, "r_fish": 0.1, "at_rest": 1, "C_glide": 0.13},
         "brain": {"U_des": 0.25, "b_max": 1.0, "D": 1.5, "s0": 0.55, "n_u": 3.0, "n_d": 4.3, "s_sd": 0.1, "tau_c": 9.0},
         "flow": {"type": "uniform", "u": [0.5, 0, 0], "ramp": [[0, 0.1], [30, 0.1], [50, 1.0], [T, 1.0]]},
         "box": [0, 25, 0, 16, 0, 9], "walls": [0, 0, 1, 1], "physiology": {"W": 2500, "T": 12},
         "stages": {"U_pref": [0.3, 0.06], "h": 0.1, "lead": 1.0, "burst_glide": 1, "net_escape": 1},
         "fish": {"n": 16, "school": {"c": list(C), "r": [1.0, 3.0], "z": [5.0, 8.0], "U": 0.25, "dir": 1, "d_sep": 0.5, "d_ali": 1.5,
                                      "d_coh": 2.0, "lead": 1.0, "leash": 1.8}}}
    c.update(kw)
    return c


cyl = [C[0], C[1], R, ZT - H, ZT]
_, ra = f3.run(case(90.0, nets=[cyl]))
cb = case(90.0, net_series={"rigid": cyl})
_, rb = f3.run(cb)
ra, rb = np.array(ra), np.array(rb)
da, db = (np.abs([q[q[:, 0] > 60][:, 4].mean(), q[q[:, 0] > 60][:, 6].mean()]) for q in (ra, rb))
check(abs(da[0] - db[0]) < 0.3 and abs(da[1] - db[1]) < 0.02, "a rigid net_series against the cylinder: depth %.2f and %.2f m, speed %.3f and %.3f m/s" % (da[0], db[0], da[1], db[1]))

s = np.array([0.0, 1.0])
X0 = rest["X"][0]
low = (ZT - X0[:, 2]) / H
X1 = X0.copy(); X1[:, 2] = ZT - 0.2 * (ZT - X0[:, 2]); X1[:, 0] += 5.0 * low
closing = dict(rest, t=np.array([0.0, 30.0, 70.0]), X=np.stack([X0, X0, X1]))
import json                         # noqa: E402
tmp = tempfile.mkdtemp()
np.savez(os.path.join(tmp, "c.npz"), **closing)
cc = case(100.0, net_series={"file": os.path.join(tmp, "c.npz")})
fish, rc = f3.run(cc)
rc, log = np.array(rc), cc["cage_log"]
m = mn.MovingNet(closing); dm = 9.0
for t in np.unique(rc[:, 0]):
    m.set_time(t); dm = min(dm, m.distance(rc[rc[:, 0] == t][:, 2:5])[0].min())
check(abs(log[-1]["volume"] / log[0]["volume"] - 0.2) < 1e-3 and dm > 0.09, "a cage that closes to %.2f of its water: all fish inside, the nearest %.3f m from the net" % (log[-1]["volume"] / log[0]["volume"], dm))
end = rc[rc[:, 0] == rc[-1, 0]]
check(end[:, 4].min() > ZT - 1.0 and sum(f.net_n for f in fish) > 0, "the fish come up with it (the deepest %.2f m below the surface); it touched them %d times" % (ZT - end[:, 4].min(), sum(f.net_n for f in fish)))

k = cs.nodes(24, 6, 4)
f = os.path.join(tmp, "coral_results.dat")
with open(f, "w") as o:
    o.write("# REEF3D::CORAL\n# t pen_Fx " + " ".join("k%d_%s" % (i, c) for i in range(k) for c in "xyz") + "\n")
    for t, X in zip((0.0, 10.0, 20.0), (X0, X0, X1)):
        o.write(" ".join("%.10e" % v for v in [t, 1.0] + list((X - [0, 0, 9.0]).ravel())) + "\n")
q = cs.series(f, 24, 6, 4, (0, 0, 9.0), (10.0, 100.0))
check(len(cs.markers("pen", 24, 6, 4)) == k and list(q["t"]) == [0, 10, 110, 120] and np.abs(q["X"][[0, 1, 2, 3]] - np.stack([X0, X0, X0, X1])).max() < 1e-8
      and abs(mn.MovingNet(q).volume() - net.volume()) < 1e-6, "cage_shape.py: the nodes of coral_results.dat, with a hold of 100 s put in")

print("%d passed, %d failed" % (npass, nfail))
sys.exit(1 if nfail else 0)
