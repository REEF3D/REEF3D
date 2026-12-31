#!/usr/bin/env python3
# The oxygen the salmon of a sea cage breathe in a steady current, and the slowest current that is enough for them.
#
# The water that passes a cage loses what the fish take. In units of the oxygen over its saturation, what the water loses
# on its way through one cage is of the order of
#     P = rho MO2 D/(U c_sat),
# rho the fish [kg/m3 of the cage], MO2 their uptake, D the diameter, U the current outside the farm, c_sat the oxygen of
# saturated water. As the oxygen is carried passively, its deficit is P times a field g that depends on the flow alone:
#     O2 = S_in - P g,     S_in the oxygen of the water that comes in.
# g is from REEF3D (validation 65): cages of 50 m, 20 m deep and a cone of 8 m, nets of solidity 0.20, in line with the
# current 100 m apart (a farm of 2 x 5), 60 m of water. G holds, by row from upstream, the mean over the cage and the
# midpoints of its tenths by volume, from the best water; BEST the share of the mean deficit that is left for circling fish
# that make the most of the better water, up to twice the mean density anywhere (they take their uptake with them, so
# they gain little).
# The uptake (Morin et al. 2026) and the limits by temperature (Remen et al. 2016) are in physiology.py.
#
#   python3 cage_oxygen.py --W 4000 --T 14 --S_in 0.9 --rho 15 --U 0.05 [--D 50] [--row 1] [--Us 0.7] [--S 33] [--mo2 MO2]
#
# What it leaves out: the slack of the tide (a steady current must last a few times the passage of the farm), layers of
# different density, feeding (a meal raises the uptake), the mixing by the fish. Below the limiting oxygen (LOS) the fish
# take less than MO2, so the oxygen falls less than this says.
# Architect: Hans Bihs
import argparse, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import physiology as ph   # noqa: E402

# the mean of g over the cage, and the midpoints of its tenths (0.1 m/s, 4 m cells; within 3 % at 0.03 m/s)
G = [
    (0.509, [0.023, 0.082, 0.151, 0.241, 0.330, 0.456, 0.619, 0.820, 1.027, 1.328]),
    (1.771, [0.592, 0.921, 1.164, 1.372, 1.557, 1.787, 2.062, 2.343, 2.697, 3.185]),
    (3.174, [1.397, 1.873, 2.258, 2.577, 2.945, 3.286, 3.633, 3.990, 4.500, 5.272]),
    (3.932, [2.153, 2.749, 3.049, 3.369, 3.695, 4.038, 4.367, 4.770, 5.232, 5.926]),
    (3.873, [2.457, 2.877, 3.199, 3.465, 3.734, 4.012, 4.277, 4.541, 4.863, 5.294])]
BEST = 0.87


def severity(rho, mo2, D, U, c_sat):
    """P: rho [kg/m3], mo2 [mg/kg/h], D [m], U [m/s], c_sat [mg/l]"""
    return rho * mo2 / 3600.0 * D / U / (1000.0 * c_sat)


def oxygen(S_in, P, row=1):
    """the oxygen over its saturation: (the mean of the cage, that at fish that make the most of it, the tenths of the cage
    from the worst water)"""
    r = min(int(row), len(G)) - 1
    f = lambda g: np.maximum(S_in - P * np.asarray(g), 0.0)
    return float(f(G[r][0])), float(f(G[r][0] * BEST)), f(G[r][1][::-1])


def u_min(limit, S_in, rho, mo2, D, c_sat, row=1, share=None):
    """the slowest current [m/s] at which the mean oxygen of the cage (share None), or that of all but the worst "share" of the
    cage, is not below "limit"; inf if the water comes in below it"""
    r = min(int(row), len(G)) - 1
    g = G[r][0] if share is None else float(np.interp(1.0 - share, np.arange(0.05, 1.0, 0.1), G[r][1]))
    return float("inf") if S_in <= limit else severity(rho, mo2, D, 1.0, c_sat) * g / (S_in - limit)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k, v in dict(W=4000.0, T=14.0, S_in=0.9, rho=15.0, U=0.05, D=50.0, Us=0.7, S=33.0).items():
        ap.add_argument("--" + k, type=float, default=v)
    ap.add_argument("--row", type=int, default=0); ap.add_argument("--mo2", type=float, default=None)
    a = ap.parse_args()
    mo2 = a.mo2 if a.mo2 else float(ph.mo2_cage(a.W, a.T, a.Us)); c = float(ph.o2_sat(a.T, a.S)); los, feed = ph.o2_limits(a.T)
    P = severity(a.rho, mo2, a.D, a.U, c)
    print("%.1f kg at %.1f C, %.1f body lengths/s: MO2 %.0f mg/kg/h; saturated water %.2f mg/l" % (a.W / 1000, a.T, a.Us, mo2, c))
    print("%.0f kg/m3 in a cage of %.0f m, %.0f cm/s: P = %.3f; feed intake falls below %.0f %%, the limiting oxygen %.0f %%"
          % (a.rho, a.D, 100 * a.U, P, 100 * feed, 100 * los))
    print("row  cage  best for the fish  worst tenth | slowest current [cm/s]: full feeding   nine tenths of the cage over the limiting oxygen")
    for r in ([a.row] if a.row else range(1, len(G) + 1)):
        m, f, q = oxygen(a.S_in, P, r)
        print(" %d   %3.0f %%       %3.0f %%          %3.0f %%      |                         %5.1f           %5.1f" % (
            r, 100 * m, 100 * f, 100 * q[0], 100 * u_min(feed, a.S_in, a.rho, mo2, a.D, c, r), 100 * u_min(los, a.S_in, a.rho, mo2, a.D, c, r, 0.1)))
