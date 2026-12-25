#!/usr/bin/env python3
# The shape of a net pen of REEF3D::CORAL over time for the agent fish ("net_series" of fish_agents3d.py, moving_net.py).
#
#   python3 cage_shape.py markers <net> <nc> <nz> <nr>
#        the lines of coral.txt that give the position of every node of the net 'circular ... cone <h> <nr> n <nc> <nz>' as
#        columns of coral_results.dat: node_weight markers without mass (k<i>)
#   python3 cage_shape.py series <coral_results.dat> <nc> <nz> <nr> <out.npz> [--origin x y z] [--hold t dt]
#        the nodes over time [m] in the frame of the fluid (origin: that of fluid_coupling) and the triangles of the net and
#        of its lid; hold: the run stood still at the time t, all after it comes dt later (a long steady hold that was computed
#        only until it was steady)
#
# Architect: Hans Bihs
import argparse, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import moving_net as mn                                            # noqa: E402


def nodes(nc, nz, nr):
    return nc * (nz + 1 + max(0, nr - 1)) + (1 if nr > 0 else 0)


def markers(net, nc, nz, nr):
    return ["node_weight k%d at %s:%d mass 0 volume 0 CdA 0" % (i, net, i) for i in range(nodes(nc, nz, nr))]


def series(path, nc, nz, nr, origin=(0.0, 0.0, 0.0), hold=None):
    with open(path) as f:
        head = next(l for l in f if l.startswith("# t ")).split()[1:]
    D = np.loadtxt(path, comments="#")
    col = {n: i for i, n in enumerate(head)}
    X = np.stack([D[:, [col["k%d_%s" % (i, c)] for c in "xyz"]] for i in range(nodes(nc, nz, nr))], axis=1) + np.array(origin)
    t = D[:, 0].copy()
    if hold is not None:
        k = int(np.searchsorted(t, hold[0]))
        t = np.concatenate([t[:k + 1], t[k:] + hold[1]])
        X = np.concatenate([X[:k + 1], X[k:]])
    tri, lid = mn.ring_mesh(nc, nz, nr)
    return {"t": t, "X": X, "tri": tri, "lid": lid}


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="what", required=True)
    m = sp.add_parser("markers"); m.add_argument("net")
    s = sp.add_parser("series"); s.add_argument("results")
    for q in (m, s):
        for a in ("nc", "nz", "nr"):
            q.add_argument(a, type=int)
    s.add_argument("out"); s.add_argument("--origin", type=float, nargs=3, default=[0.0, 0.0, 0.0])
    s.add_argument("--hold", type=float, nargs=2, default=None)
    a = ap.parse_args()
    if a.what == "markers":
        print("\n".join(markers(a.net, a.nc, a.nz, a.nr)))
        return
    d = series(a.results, a.nc, a.nz, a.nr, a.origin, a.hold)
    np.savez_compressed(a.out, **d)
    net = mn.MovingNet(d)
    V = []
    for t in d["t"][:: max(1, len(d["t"]) // 60)]:
        net.set_time(t); V.append(net.volume())
    print("%d outputs, %.0f to %.0f s: the cage holds %.0f m3 at the start, %.0f at least" % (len(d["t"]), d["t"][0], d["t"][-1], V[0], min(V)))


if __name__ == "__main__":
    main()
