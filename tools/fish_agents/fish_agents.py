#!/usr/bin/env python3
# Agent fish: many fish, each driven by the brain of REEF3D (the rule brain of 6DOF_brain.cpp in its Python form,
# tools/fish_brain/brain_server.py), with a cheap body instead of a resolved one, in a flow computed by REEF3D.
#
#   python3 fish_agents.py case.json [--out tracks.csv] [--summary summary.json]
#
# The body (2D, in the x-z plane of a 2D REEF3D run): a point with a heading (body_step). Its gait (frequency f,
# amplitude factor a, curvature bias b) follows the targets of the brain with the critically damped dynamics of
# the gait control (X 199). The speed through the water U = s U_g along the heading, U_g follows f a L: rising
# with tau_up (thrust), falling with tau_down when the gait slows, with tau_coast when the tail is still
# (a < 0.5); with the tail still and the body bent (|b| > 0.5) it brakes with a quadratic drag,
# dU/dt = -C_brake U^2. The heading turns with k b U/L (k_brake with the tail still). The fish moves with U
# along its heading plus the velocity of the flow at its position. The constants come from the resolved runs
# of the 2D swimmer of REEF3D (L = 1 m, 1 Hz): k 1.3 (validation 08), tau_coast 11 s (validation 13), C_brake
# 3.5 1/m (the bent body, b = 2.5, validation 16; calibrate.py --brake), s 0.49, tau_up = tau_down 0.58 s and
# k_brake 1.77 fitted to its station run with the brain of patch 0020 (validation 17, calibrate.py). The brain's
# own model of the speed (X 201 tau_u tau_d, X 202 n_u n_d) and how well it knows its stride (X 203 s_sd) are set
# apart from the body in "brain". With "n_up" > 0
# the speed of the body follows the gait over n_up, n_down tail beats instead of tau_up, tau_down.
#
# Sheltering (experimental, "shelter"): the target walks within R of the station towards less effort (the mean
# tail-beat frequency) or less current (the estimate of the brain), a biased random walk (shelter()). In the
# cylinder wake of validation 18 it costs more effort than it saves.
#
# The flow: uniform, or the velocity of a 2D REEF3D run (REEF3D_CFD_VTU), one output or a series looped in time,
# bilinear on the grid of the run.
# The senses: the track (the brain estimates the current from it), the target, 7 vision rays to the walls of
# the box (the sides flagged in walls; an inflow or outflow is not seen), the solid cylinders and the other
# fish (circles of radius r_fish, seen within D_fish of the head, 0: not seen); no lateral line. Two fish
# closer than 2 r_fish are pushed apart (the bodies do not overlap).
# A fish that would enter a solid or leave the box is held at its edge.
#
# case.json:
#   {"T": 30, "dt": 0.01, "out_dt": 0.1, "seed": 1,
#    "body": {"L": 1.0, "f0": 1.0, "s": 0.49, "k": 1.3, "k_brake": 1.77, "tau_up": 0.58, "tau_down": 0.58,
#             "tau_coast": 11.0, "C_brake": 3.5, "r_fish": 0.15, "D_fish": 0.0},
#    "brain": {"U_des": 0.5, "b_max": 1.0, "D": 1.5, "s0": 0.5, "k_turn": 1.3, "tau_u": 0.8, "tau_d": 0.8,
#              "n_u": 0.0, "n_d": 0.0, "s_sd": 0.0, "tau_c": 0.0, "C_d": 0.0},   (C_d: X 209, the drag law of the glide)
#    "flow": {"type": "uniform", "u": [0.2, 0.0]}  or  {"type": "reef3d", "run": "<dir>", "t0": 20, "t1": 40},
#          with "depth": z a horizontal plane of a 3D run: the fish swim in it at the height z, x and z here are its x and y
#    "vertical": {"w": 0.1, "drop": 0.1, "gap": 0.25, "z": [0.3, 1.2]} (optional, with a "reef3d" flow of a 3D run): the fish
#              search in the depth too (VERT, search_depth): with the scent in the nose they swing up and down and turn
#              back where it has fallen by "drop" from the best of the swing, without it they sweep from the bed to the
#              surface; w: their vertical speed over the ground, at most "w_max" (0.3) through the water, gap: their
#              distance from the bed and the surface, z: the heights they start from, "hold": 1: they keep these (the
#              depth held, as with "depth" but in the whole 3D flow). After Doving, Westerberg & Johnsen (1985, Can. J.
#              Fish. Aquat. Sci. 42): salmon tracked in a layered fjord made small vertical movements with sudden large
#              ones, without their sense of smell large continuous ones
#    "scent": {"c_th": 0.05} (with the scent C of a "reef3d" flow, C 10 and scent_sources.dat, or "plume": [x, z, c0,
#              s0, D]: a steady plume along the uniform current from (x, z), c0 at its middle there, its variance s0^2 + 2 D t):
#              the fish have a nose (X 212): two nostrils 0.06 L to both sides ahead of the snout; "target" is then optional
#    "contact": 1 (default with "scent"): a fish that a wall holds is turned along it (along_wall)
#    "goal_line": [x0, z0, x1, z1] (optional): the time each fish first crosses it (the entrance of a fishway), summarise()
#    "box": [0, 8, 0, 6], "walls": [0, 0, 1, 1], "cylinders": [[4.0, 3.0, 0.4]],
#    "blocks": [[x0, x1, z0, z1], ...] (optional): solid blocks (walls, piers), seen and not swum through; with "vertical"
#              [x0, x1, z0, z1, h0, h1]: from the height h0 to h1
#    "shelter": {"R": 1.5, "step": 0.3, "every": 10, "measure": 5, "v": 0.05, "gain": 0, "forget": 0,
#                "metric": "effort" | "current"},   (optional)
#    "fish": [{"x": 1.6, "z": 3.0, "h": 0.0, "target": [3.5, 3.0]}, ...]
#         or {"n": 50, "region": [x0, x1, z0, z1], "h": [h0, h1], "target": [x, z] | "start", "spread": 0.5}}
# Output: the tracks (t id x z heading_deg U f a b mode target_x target_z, with "vertical" height) every out_dt; the summary per fish.
# 3D (a sea cage): fish_agents3d.py.
#
# A body fitted to resolved runs (plan 2, E: tools/fish_body/fit_body.py): "body_file": "body.json" (its constants;
# the model of body2d.py: the stride with the frequency and the bend, the turn rate with the bend, the glide by a
# drag law, the slip across the axis; tools/fish_body/bodies/ has the 2D swimmer at L/50), and "body": {"probes": kappa} for a lateral line with a probe at the head that gives the brain its speed
# through the water (B1, patch 0039). "targets": [[t, x, z], ...] moves the target of every fish (linear, as X 192).
#
# Architect: Hans Bihs
import argparse, json, math, os, random, re, sys, glob
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fish_brain"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fish_body"))
import brain_server as bs                                          # noqa: E402
import body2d as bd                                                # noqa: E402

ANG = [0.0, 0.4363, -0.4363, 0.8727, -0.8727, 1.309, -1.309]       # the rays of the brain (sixdof_brain::rays)


# ---------------------------------------------------------------------------------------------------------------
# the flow
class UniformFlow:
    def __init__(self, u):
        self.u = np.array(u, float)

    def __call__(self, t, x, z):
        return np.full_like(x, self.u[0]), np.full_like(x, self.u[1])


def _appended(raw):
    head, data = raw.split(b'<AppendedData encoding="raw">', 1)
    return head.decode("latin-1"), data[data.index(b"_") + 1:]


def _block(data, off, dtype):
    n = int(np.frombuffer(data[off:off + 4], dtype="<u4")[0])
    return np.frombuffer(data[off + 4:off + 4 + n], dtype=dtype)


def read_vtu(path, scalar=None):
    """time, points, velocity (and a scalar, e.g. the concentration "C") of one piece of a REEF3D CFD output (binary
    appended VTU)"""
    head, data = _appended(open(path, "rb").read())
    t = float(re.search(r'Name="TimeValue"[^>]*>\s*([-0-9.eE+]+)', head).group(1))
    off_v = int(re.search(r'Name="velocity" NumberOfComponents="3" format="appended" offset="(\d+)"', head).group(1))
    off_p = int(re.search(r'<Points>\s*<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="(\d+)"', head).group(1))
    out = (t, _block(data, off_p, "<f4").reshape(-1, 3), _block(data, off_v, "<f4").reshape(-1, 3))
    if scalar is None:
        return out
    m = re.search(r'Name="%s" format="appended" offset="(\d+)"' % scalar, head)
    if m is None:
        raise SystemExit("no field %s in %s" % (scalar, path))
    return out + (_block(data, int(m.group(1)), "<f4"),)


class Reef3dFlow:
    """the x-z velocity of a 2D REEF3D run on its grid, outputs between t0 and t1, looped in time; with depth: the x-y
    velocity (and the scent) of a 3D run in the plane z = depth, for fish that hold their depth"""

    def __init__(self, run, t0=None, t1=None, scent=False, depth=None):
        files = sorted(glob.glob(os.path.join(run, "REEF3D_CFD_VTU", "REEF3D-CFD-*.vtu")))
        byk = {}
        for f in files:
            k = int(re.search(r"REEF3D-CFD-(\d+)-\d+\.vtu$", f).group(1))
            byk.setdefault(k, []).append(f)
        self.t, self.U, self.W, self.C = [], [], [], []
        for k in sorted(byk):
            P, V, Q, tk = [], [], [], 0.0
            for f in byk[k]:
                if scent:
                    tk, p, v, q = read_vtu(f, "C")
                    Q.append(q)
                else:
                    tk, p, v = read_vtu(f)
                P.append(p); V.append(v)
            if (t0 is not None and tk < t0 - 1e-9) or (t1 is not None and tk > t1 + 1e-9):
                continue
            P = np.vstack(P); V = np.vstack(V)
            if depth is not None:                                  # between the layers of points below and above
                za = np.unique(np.round(P[:, 2], 5)); k0 = int(np.clip(np.searchsorted(za, depth) - 1, 0, len(za) - 2))
                w = float(np.clip((depth - za[k0]) / (za[k0 + 1] - za[k0]), 0, 1)); lay = []
                Q = [np.concatenate(Q)] if scent else [np.zeros(len(P))]
                for kk in (k0, k0 + 1):
                    m = np.abs(P[:, 2] - za[kk]) < 2e-5
                    o = np.lexsort((np.round(P[m, 0], 5), np.round(P[m, 1], 5)))
                    q = np.column_stack((P[m], V[m], Q[0][m]))[o]
                    keep = np.r_[True, np.abs(np.diff(q[:, :2], axis=0)).max(1) > 2e-5]    # (points on two ranks)
                    lay.append(q[keep])
                q = (1 - w) * lay[0] + w * lay[1]
                P = np.column_stack((q[:, 0], np.zeros(len(q)), q[:, 1])); V = np.column_stack((q[:, 3], q[:, 5], q[:, 4]))
                Q = [q[:, 6]]
            m = np.abs(P[:, 1] - P[:, 1].min()) < 1e-9
            P, V = P[m], V[m]
            xs = np.unique(np.round(P[:, 0], 7)); zs = np.unique(np.round(P[:, 2], 7))
            ix = np.searchsorted(xs, np.round(P[:, 0], 7)); iz = np.searchsorted(zs, np.round(P[:, 2], 7))
            U = np.zeros((len(zs), len(xs))); W = np.zeros_like(U)
            U[iz, ix] = V[:, 0]; W[iz, ix] = V[:, 2]
            self.xs, self.zs = xs, zs
            self.t.append(tk); self.U.append(U); self.W.append(W)
            if scent:
                C = np.zeros_like(U)
                C[iz, ix] = np.concatenate(Q)[m]
                self.C.append(C)
        if not self.t:
            raise SystemExit("no REEF3D output between t0 and t1 in " + run)
        self.t = np.array(self.t)
        self.period = (self.t[-1] - self.t[0]) + (self.t[1] - self.t[0] if len(self.t) > 1 else 1.0)

    def _interp(self, F, x, z):
        xs, zs = self.xs, self.zs
        i = np.clip(np.searchsorted(xs, x) - 1, 0, len(xs) - 2)
        j = np.clip(np.searchsorted(zs, z) - 1, 0, len(zs) - 2)
        tx = np.clip((x - xs[i]) / (xs[i + 1] - xs[i]), 0, 1); tz = np.clip((z - zs[j]) / (zs[j + 1] - zs[j]), 0, 1)
        return (F[j, i] * (1 - tx) * (1 - tz) + F[j, i + 1] * tx * (1 - tz) + F[j + 1, i] * (1 - tx) * tz + F[j + 1, i + 1] * tx * tz)

    def _bracket(self, t):
        tl = self.t[0] + (t % self.period)
        k = int(np.clip(np.searchsorted(self.t, tl) - 1, 0, len(self.t) - 1))
        k1 = (k + 1) % len(self.t)
        dtk = (self.t[k1] - self.t[k]) if k1 > k else (self.t[1] - self.t[0])
        return k, k1, np.clip((tl - self.t[k]) / dtk, 0, 1)

    def scent(self, t, x, z):
        if len(self.t) == 1:
            return self._interp(self.C[0], x, z)
        k, k1, w = self._bracket(t)
        return (1 - w) * self._interp(self.C[k], x, z) + w * self._interp(self.C[k1], x, z)

    def __call__(self, t, x, z):
        if len(self.t) == 1:
            return self._interp(self.U[0], x, z), self._interp(self.W[0], x, z)
        k, k1, w = self._bracket(t)
        u = (1 - w) * self._interp(self.U[k], x, z) + w * self._interp(self.U[k1], x, z)
        v = (1 - w) * self._interp(self.W[k], x, z) + w * self._interp(self.W[k1], x, z)
        return u, v


class Reef3dVolume(Reef3dFlow):
    """the whole flow (and scent) of a 3D REEF3D run, outputs between t0 and t1, looped in time, trilinear; x, z: its x and
    y, h: the height of each fish"""

    def __init__(self, run, t0=None, t1=None, scent=False):
        byk = {}
        for f in sorted(glob.glob(os.path.join(run, "REEF3D_CFD_VTU", "REEF3D-CFD-*.vtu"))):
            byk.setdefault(int(re.search(r"REEF3D-CFD-(\d+)-\d+\.vtu$", f).group(1)), []).append(f)
        self.t, self.G = [], []
        for k in sorted(byk):
            P, V, tk = [], [], 0.0
            for f in byk[k]:
                q = read_vtu(f, "C") if scent else read_vtu(f) + (None,)
                tk = q[0]
                if (t0 is not None and tk < t0 - 1e-9) or (t1 is not None and tk > t1 + 1e-9):
                    break
                P.append(q[1]); V.append(np.column_stack((q[2], q[3] if scent else np.zeros(len(q[1])))))
            if not P:
                continue
            P, V = np.vstack(P), np.vstack(V)
            ax = [np.unique(np.round(P[:, d], 5)) for d in range(3)]
            i = [np.searchsorted(ax[d], np.round(P[:, d], 5)) for d in range(3)]
            G = np.zeros((len(ax[2]), len(ax[1]), len(ax[0]), 4), np.float32)
            G[i[2], i[1], i[0]] = V
            self.ax = ax; self.t.append(tk); self.G.append(G)
        if not self.t:
            raise SystemExit("no REEF3D output between t0 and t1 in " + run)
        self.t = np.array(self.t)
        self.period = (self.t[-1] - self.t[0]) + (self.t[1] - self.t[0] if len(self.t) > 1 else 1.0)

    def at(self, t, x, z, h):
        """[u, v, w, C] at the points"""
        q = []
        for a, c in zip(self.ax, (x, z, h)):
            i = np.clip(np.searchsorted(a, c) - 1, 0, len(a) - 2)
            q.append((i, np.clip((c - a[i]) / (a[i + 1] - a[i]), 0, 1)))
        (i, tx), (j, ty), (k, tz) = q
        n, n1, w = self._bracket(t) if len(self.t) > 1 else (0, 0, 0.0)
        out = np.zeros((len(i), 4))
        for m, wm in ((n, 1.0 - w), (n1, w)):
            for dk, wk in ((0, 1 - tz), (1, tz)):
                for dj, wj in ((0, 1 - ty), (1, ty)):
                    for di, wi in ((0, 1 - tx), (1, tx)):
                        out += self.G[m][k + dk, j + dj, i + di] * (wm * wk * wj * wi)[:, None]
        return out


class Plume:
    """a steady plume along a uniform current from (x, z): c0 at its middle there, its variance s0^2 + 2 D t"""

    def __init__(self, p, u):
        self.x, self.z, self.c0, self.s0, self.D = p
        self.U = math.hypot(*u); self.e = (u[0] / self.U, u[1] / self.U)

    def __call__(self, t, x, z):
        a = (x - self.x) * self.e[0] + (z - self.z) * self.e[1]
        n = -(x - self.x) * self.e[1] + (z - self.z) * self.e[0]
        s2 = self.s0 ** 2 + 2.0 * self.D * np.maximum(a, 0.0) / self.U
        return np.where(a > 0.0, self.c0 * self.s0 / np.sqrt(s2) * np.exp(-0.5 * n * n / s2), 0.0)


# ---------------------------------------------------------------------------------------------------------------
# geometry: rays to the box, to the cylinders and to the other fish
def ray_blocks(px, pz, dx, dz, blocks):
    """the distance along (dx, dz) from (px, pz) to the first solid block (x0, x1, z0, z1)"""
    best = math.inf
    for x0, x1, z0, z1 in blocks:
        ta, tb = -math.inf, math.inf
        for lo, hi, p, d in ((x0, x1, px, dx), (z0, z1, pz, dz)):
            if abs(d) < 1e-12:
                if not lo <= p <= hi:
                    ta = math.inf
            else:
                a, b = (lo - p) / d, (hi - p) / d
                ta, tb = max(ta, min(a, b)), min(tb, max(a, b))
        if ta <= tb and tb > 0.0:
            best = min(best, max(ta, 0.0))
    return best


def out_of_blocks(x, z, blocks, gap=0.05):
    """a point inside a block (with a gap round it) goes to its nearest side"""
    for x0, x1, z0, z1 in blocks:
        d = (x - (x0 - gap), (x1 + gap) - x, z - (z0 - gap), (z1 + gap) - z)
        if min(d) > 0.0:
            q = d.index(min(d))
            x, z = ((x0 - gap, z), (x1 + gap, z), (x, z0 - gap), (x, z1 + gap))[q]
    return x, z


def ray_lengths(px, pz, dx, dz, box, circles, walls=(1, 1, 1, 1)):
    """the distance along (dx, dz) from (px, pz) to the box walls that are seen (walls: x0, x1, z0, z1; an
    inflow or outflow boundary is not seen) and to the first circle (cx, cz, r) hit"""
    best = math.inf
    for lo, hi, p, d, seen in ((box[0], box[1], px, dx, walls[:2]), (box[2], box[3], pz, dz, walls[2:])):
        if abs(d) > 1e-12:
            for wall, sn in zip((lo, hi), seen):
                if not sn:
                    continue
                tt = (wall - p) / d
                if tt > 0:
                    x, z = px + tt * dx, pz + tt * dz
                    if box[0] - 1e-9 <= x <= box[1] + 1e-9 and box[2] - 1e-9 <= z <= box[3] + 1e-9:
                        best = min(best, tt)
    if len(circles):
        ox, oz = px - circles[:, 0], pz - circles[:, 1]
        bq = ox * dx + oz * dz
        cq = ox * ox + oz * oz - circles[:, 2] ** 2
        disc = bq * bq - cq
        ok = disc >= 0
        if ok.any():
            tt = -bq[ok] - np.sqrt(disc[ok])
            tt = tt[tt > 0]
            if len(tt):
                best = min(best, float(tt.min()))
    return best


# ---------------------------------------------------------------------------------------------------------------
# the body
BODY = {"L": 1.0, "f0": 1.0, "s": 0.49, "k": 1.3, "k_brake": 1.77, "tau_up": 0.58, "tau_down": 0.58,
        "tau_coast": 11.0, "C_brake": 3.5, "r_fish": 0.15, "D_fish": 0.0}


def body_step(Ug, fg, ag, bg, t, dt, body):
    """the speed of the gait U_g after dt (the speed through the water is s U_g) and the turn rate k of the bias"""
    target = fg * ag * body["L"] * min(1.0, t / 1.0)              # the ramp of the gait (1 s)
    if ag < 0.5 and abs(bg) > 0.5:
        # braking: the bent body slows with a quadratic drag, dU/dt = -C_brake U^2 (2D CFD, b = 2.5: from
        # 0.53 m/s to 0.12 m/s in 2 s and 0.09 m/s in 3 s)
        return Ug - dt * body["C_brake"] * body["s"] * Ug * Ug, body["k_brake"]
    if ag < 0.5:
        tau = body["tau_coast"]
    elif body.get("n_up", 0.0) > 0.0:
        # the speed follows the gait over n tail beats (the 2D swimmer: 0.8 up, 0.65 down, validation 23)
        tau = (body["n_up"] if target >= Ug else body.get("n_down", body["n_up"])) / max(fg, 0.1 * body["f0"])
    else:
        tau = body["tau_up"] if target >= Ug else body["tau_down"]
    return Ug + dt / tau * (target - Ug), (body["k_brake"] if ag < 0.5 else body["k"])


# ---------------------------------------------------------------------------------------------------------------
class Fish:
    def __init__(self, i, x, z, h, target, body, brain, t_start):
        self.i, self.x, self.z, self.h = i, x, z, h
        self.target = target
        self.g = {"f": [body["f0"], 0.0, body["f0"], 0.25], "a": [1.0, 0.0, 1.0, 0.25], "b": [0.0, 0.0, 0.0, 0.25]}
        self.Ug = 0.0                         # the speed of the gait (starts from rest)
        self.second = None
        self.next = t_start
        self.st = {"side": 0.0, "refr": -1.0}   # the state of the brain (as brain_server.py starts it)
        self.pr = {"hello": 1, "body": i, "L": body["L"], "f0": body["f0"], "rho": 1000.0, "U_des": brain["U_des"],
                   "b_max": brain["b_max"], "D": brain["D"], "th_esc": 0.0, "t_start": t_start, "twoD": 1,
                   "s0": brain.get("s0", 0.0), "k_turn": brain.get("k_turn", 0.0),
                   "tau_u": brain.get("tau_u", 0.0), "tau_d": brain.get("tau_d", 0.0),
                   "n_u": brain.get("n_u", 0.0), "n_d": brain.get("n_d", 0.0), "s_sd": brain.get("s_sd", 0.0),
                   "tau_c": brain.get("tau_c", 0.0), "C_d": brain.get("C_d", 0.0)}
        self.acc_U = 0.0; self.acc_n = 0; self.acc_W = 0.0
        self.mode = -1
        # sheltering: the offset of the target from the station, its direction, the effort (mean tail-beat
        # frequency) at the best offset so far, the effort summed since the last move
        self.off = [0.0, 0.0]; self.goal = [0.0, 0.0]; self.best = [0.0, 0.0]; self.Ebest = math.inf; self.dir = None
        self.acc_f = 0.0; self.acc_nf = 0; self.sh_next = None
        self.nose = [0.0, 0.0, 0]             # the scent at the nostrils since the last decision (sums, samples)
        self.t_goal = None                    # the time it crossed the goal line
        self.effort = 0.0                     # the integral of (f a)^3
        self.y, self.vd, self.cbest = 0.0, 1.0, 0.0     # "vertical": the height, the vertical direction, the best scent of the swing

    def aim(self):
        return (self.target[0] + self.off[0], self.target[1] + self.off[1])


VERT = {"w": 0.1, "w_max": 0.3, "drop": 0.1, "gap": 0.25, "z": None, "hold": 0}


def search_depth(f, vt, c, cth, h0, h1):
    """the vertical direction of a fish at a decision (f.vd: 1 up, -1 down), c the scent at its nose: with the scent
    (c > cth) it goes on while that grows and turns back where it has fallen by "drop" from the best of this swing;
    without it, it sweeps between the bed and the surface (h0, h1: the heights it can reach)"""
    if c > cth:
        f.cbest = max(f.cbest, c)
        if c < (1.0 - vt["drop"]) * f.cbest:
            f.vd, f.cbest = -f.vd, c
    else:
        f.cbest = 0.0
    if f.y >= h1 - 1e-6 and f.vd > 0 or f.y <= h0 + 1e-6 and f.vd < 0:
        f.vd, f.cbest = -f.vd, c


def along_wall(f, ax, az, dt, rate=2.0):
    """a fish that a wall holds (ax, az: away from it) and that heads into it is turned along it, the shorter way round:
    without this it pushed against a bank with its head for minutes"""
    d = math.hypot(ax, az)
    s = (math.cos(f.h) * ax + math.sin(f.h) * az) / d                  # the sine of the angle into the wall (< 0)
    if s < 0.0:
        side = 1.0 if math.cos(f.h) * az - math.sin(f.h) * ax >= 0.0 else -1.0
        f.h += side * min(rate * dt, math.asin(min(1.0, -s)))


def shelter(f, sh, t, rnd):
    """the target walks within sh["R"] of the station towards less effort: a biased random walk on the mean
    tail-beat frequency, measured over the last sh["measure"] s of each sh["every"] s at the new offset (the
    target glides there at sh["v"] m/s, then the fish settles): on in the same direction while the effort
    falls, else back to the best offset and a new direction; the best effort is forgotten slowly (sh["forget"]
    per move)"""
    if f.sh_next is None:
        f.sh_next = t + sh.get("wait", 10.0)
        return
    if t < f.sh_next - sh.get("measure", sh["every"]):
        f.acc_f = 0.0; f.acc_nf = 0                # settling after the last move: not measured
        return
    if t < f.sh_next or f.acc_nf == 0:
        return
    E = f.acc_f / f.acc_nf
    f.acc_f = 0.0; f.acc_nf = 0
    f.Ebest *= 1.0 + sh.get("forget", 0.02)
    if E < f.Ebest * (1.0 - sh.get("gain", 0.0)):
        f.Ebest, f.best = E, list(f.goal)
        if f.dir is None:
            a = rnd.uniform(0.0, 2.0 * math.pi); f.dir = [math.cos(a), math.sin(a)]
        g = f.goal
    else:
        g = f.best
        a = rnd.uniform(0.0, 2.0 * math.pi); f.dir = [math.cos(a), math.sin(a)]
    g = [g[0] + sh["step"] * f.dir[0], g[1] + sh["step"] * f.dir[1]]
    r = math.hypot(*g)
    if r > sh["R"]:
        g = [g[0] * sh["R"] / r, g[1] * sh["R"] / r]
    move = math.hypot(g[0] - f.off[0], g[1] - f.off[1])
    f.goal = g
    f.sh_next = t + move / sh.get("v", 0.05) + sh["every"]


def shelter_move(f, sh, dt):
    """the target glides towards its new offset"""
    dx, dz = f.goal[0] - f.off[0], f.goal[1] - f.off[1]
    d = math.hypot(dx, dz); st = sh.get("v", 0.05) * dt
    if d <= st:
        f.off = list(f.goal)
    else:
        f.off = [f.off[0] + st * dx / d, f.off[1] + st * dz / d]


def run(case):
    rnd = random.Random(case.get("seed", 1))
    body = dict(BODY)
    if "body_file" in case:
        # a body fitted to resolved runs (tools/fish_body/fit_body.py, plan 2 E): the model of body2d.py
        body.update(json.load(open(case["body_file"]))["body"]); body["model"] = 2
    body.update(case.get("body", {}))
    m2 = body.get("model", 1) == 2
    if m2:
        body = dict(bd.DEFAULT, **body)
    brain = dict({"U_des": 0.5, "b_max": 1.0, "D": 1.5}, **case.get("brain", {}))
    L, f0 = body["L"], body["f0"]
    T, dt, out_dt = case.get("T", 20.0), case.get("dt", 0.01), case.get("out_dt", 0.1)
    box = case.get("box", [0, 8, 0, 6])
    walls = case.get("walls", [1, 1, 1, 1])                           # seen: x0, x1, z0, z1 (0 for inflow, outflow)
    cyl = np.array(case.get("cylinders", []), float).reshape(-1, 3)
    blk = [list(b) for b in case.get("blocks", [])]
    fl = case.get("flow", {"type": "uniform", "u": [0.0, 0.0]})
    sn = case.get("scent")
    vt = dict(VERT, **case["vertical"]) if "vertical" in case else None    # the fish search in the depth too
    if vt and fl["type"] != "reef3d":
        raise SystemExit("\"vertical\" needs the flow of a 3D REEF3D run")
    flow = Reef3dVolume(fl["run"], fl.get("t0"), fl.get("t1"), sn is not None) if vt else UniformFlow(fl["u"]) if fl["type"] == "uniform" else Reef3dFlow(fl["run"], fl.get("t0"), fl.get("t1"), sn is not None and "plume" not in sn, fl.get("depth"))
    scent = None if sn is None or vt else (Plume(sn["plume"], fl["u"]) if "plume" in sn else flow.scent)
    nosed = sn is not None
    contact = case.get("contact", 1 if nosed else 0)                  # a fish held by a wall is turned along it (along_wall)
    bh = [b[4:6] if len(b) > 4 else [-math.inf, math.inf] for b in blk]
    blk = [b[:4] for b in blk]
    if vt:
        hb = (float(flow.ax[2][0]) + vt["gap"], float(flow.ax[2][-1]) - vt["gap"])

    def solid(y):                                                     # the blocks at the height y
        return blk if not vt else [b for b, h in zip(blk, bh) if h[0] - 0.05 < y < h[1] + 0.05]

    def reach(f):                                                     # the heights that a fish can reach from where it is
        lo, hi = hb
        for b, h in zip(blk, bh):
            if b[0] - 0.05 < f.x < b[1] + 0.05 and b[2] - 0.05 < f.z < b[3] + 0.05:
                if h[0] >= f.y:
                    hi = min(hi, h[0] - 0.1)
                elif h[1] <= f.y:
                    lo = max(lo, h[1] + 0.1)
        return lo, max(lo, hi)
    gl = case.get("goal_line")
    t_start = case.get("t_start", max(1.0, 0.5 / f0))                # the brain starts at the end of the ramp (1 s)
    sh = case.get("shelter")                                          # {"R": 1.5, "step": 0.3, "every": 5, "wait": 10}
    rsh = random.Random(case.get("seed", 1) + 7)

    fish = []
    spec = case["fish"]
    if isinstance(spec, dict):
        x0, x1, z0, z1 = spec["region"]
        h0, h1 = spec.get("h", [0.0, 0.0])
        for i in range(spec["n"]):
            for _ in range(1000):
                x, z = rnd.uniform(x0, x1), rnd.uniform(z0, z1)
                if all(math.hypot(x - c[0], z - c[1]) > c[2] + body["r_fish"] for c in cyl) and \
                        out_of_blocks(x, z, blk) == (x, z) and \
                        all(math.hypot(x - f.x, z - f.z) > 2 * body["r_fish"] for f in fish):
                    break
            tg = spec.get("target", "start" if sn is None else None)
            if tg is None:
                tgt = None
            elif tg == "start":
                tgt = (x, z)
            else:
                sp = spec.get("spread", 0.0)
                tgt = (tg[0] + rnd.uniform(-sp, sp), tg[1] + rnd.uniform(-sp, sp))
            fish.append(Fish(i, x, z, math.radians(rnd.uniform(h0, h1)), tgt, body, brain, t_start + rnd.uniform(0, 0.5 / f0)))
    else:
        for i, s in enumerate(spec):
            fish.append(Fish(i, s["x"], s["z"], math.radians(s.get("h", 0.0)), tuple(s["target"]) if s.get("target") else None, body, brain, t_start))
    if sn is not None:
        for f in fish:
            f.pr["c_th"] = sn["c_th"]

    if vt:
        rv = random.Random(case.get("seed", 1) + 13)
        for f in fish:
            f.y = rv.uniform(*(vt["z"] or hb)); f.vd = rv.choice((-1.0, 1.0))
    rows = []
    t, t_out = 0.0, 0.0
    n = len(fish)
    tgts = np.array(case["targets"], float) if "targets" in case else None
    while t < T - 1e-9:
        if tgts is not None:
            # a target moving linearly between the points (as X 192), for every fish
            tt = (float(np.interp(t, tgts[:, 0], tgts[:, 1])), float(np.interp(t, tgts[:, 0], tgts[:, 2])))
            for f in fish:
                f.target = tt
        X = np.array([f.x for f in fish]); Z = np.array([f.z for f in fish])
        if vt:
            q = flow.at(t, X, Z, np.array([f.y for f in fish])); uf, wf = q[:, 0], q[:, 1]
            for k, f in enumerate(fish):
                if not vt["hold"]:
                    lo, hi = reach(f)
                    f.y = min(max(f.y + dt * (min(max(f.vd * vt["w"] - q[k, 2], -vt["w_max"]), vt["w_max"]) + q[k, 2]), lo), hi)
        else:
            uf, wf = flow(t, X, Z)
        for k, f in enumerate(fish):
            # the gait: critically damped towards the targets
            for key in "fab":
                v, r, tg, ts = f.g[key]
                lam = 4.744 / ts
                r += dt * (lam * lam * (tg - v) - 2 * lam * r); v += dt * r
                f.g[key] = [v, r, tg, ts]
            if f.second and t >= f.second[0]:
                for key, v in zip("fab", f.second[1:4]):
                    f.g[key][2] = v; f.g[key][3] = f.second[4]
                f.second = None
            fg, ag, bg = f.g["f"][0], f.g["a"][0], f.g["b"][0]
            if m2:
                # body2d: f.Ug is the speed through the water, the turn rate omega, the slip across the axis
                U2, om, vsl = bd.step(f.Ug, fg, ag, bg, t, dt, body)
                f.Ug, kt = U2, 0.0
            else:
                f.Ug, kt = body_step(f.Ug, fg, ag, bg, t, dt, body)
            if sh and sh.get("metric", "effort") == "current":
                kx = f.st.get("kx", [0.0, 0.0, 0.0])
                f.acc_f += math.hypot(kx[1], kx[2])
            else:
                f.acc_f += fg * (1.0 if ag > 0.5 else 0.0)
            f.acc_nf += 1
            if sh:
                shelter_move(f, sh, dt)
            if m2:
                Uw = f.Ug
                f.h += dt * om
                ex, ez = math.cos(f.h), math.sin(f.h)
                nx, nz = f.x + dt * (Uw * ex - vsl * ez + uf[k]), f.z + dt * (Uw * ez + vsl * ex + wf[k])
            else:
                Uw = body["s"] * f.Ug
                f.h += dt * kt * bg * Uw / L
                ex, ez = math.cos(f.h), math.sin(f.h)
                nx, nz = f.x + dt * (Uw * ex + uf[k]), f.z + dt * (Uw * ez + wf[k])
            # held at the box and outside the solids
            wx, wz = nx, nz
            nx = min(max(nx, box[0] + 0.05), box[1] - 0.05); nz = min(max(nz, box[2] + 0.05), box[3] - 0.05)
            if gl is not None and f.t_goal is None and crosses(f.x, f.z, nx, nz, gl):
                f.t_goal = t
            for c in cyl:
                dd = math.hypot(nx - c[0], nz - c[1])
                if dd < c[2] + 0.02:
                    s_ = (c[2] + 0.02) / max(dd, 1e-9)
                    nx, nz = c[0] + (nx - c[0]) * s_, c[1] + (nz - c[1]) * s_
            if blk:
                nx, nz = out_of_blocks(nx, nz, solid(f.y))
            if contact and (nx != wx or nz != wz):
                along_wall(f, nx - wx, nz - wz, dt)
            f.acc_U += ((nx - f.x) * ex + (nz - f.z) * ez) / dt; f.acc_n += 1
            f.acc_W += Uw
            f.effort += dt * (fg * ag) ** 3
            f.x, f.z = nx, nz
        # the nostrils: 0.52 L ahead of the middle of the body, 0.06 L to both sides
        if nosed:
            hx = np.array([f.x + 0.52 * L * math.cos(f.h) for f in fish]); hz = np.array([f.z + 0.52 * L * math.sin(f.h) for f in fish])
            lx = np.array([-0.06 * L * math.sin(f.h) for f in fish]); lz = np.array([0.06 * L * math.cos(f.h) for f in fish])
            if vt:
                hy = np.array([f.y for f in fish])
                cp, cm = flow.at(t, hx + lx, hz + lz, hy)[:, 3], flow.at(t, hx - lx, hz - lz, hy)[:, 3]
            else:
                cp, cm = scent(t, hx + lx, hz + lz), scent(t, hx - lx, hz - lz)
            for k, f in enumerate(fish):
                f.nose[0] += float(cp[k]); f.nose[1] += float(cm[k]); f.nose[2] += 1
        # the bodies do not overlap: pairs closer than 2 r_fish are pushed apart (no brain involved)
        if n > 1 and body["r_fish"] > 0.0:
            P = np.array([[f.x, f.z] for f in fish])
            dx = P[:, None, 0] - P[None, :, 0]; dz = P[:, None, 1] - P[None, :, 1]
            dd = np.hypot(dx, dz); np.fill_diagonal(dd, np.inf)
            ov = np.clip(2 * body["r_fish"] - dd, 0.0, None)
            if ov.any():
                w = 0.5 * ov / np.maximum(dd, 1e-9)
                P[:, 0] += (w * dx).sum(axis=1); P[:, 1] += (w * dz).sum(axis=1)
                for k, f in enumerate(fish):
                    f.x, f.z = P[k, 0], P[k, 1]
        t += dt
        # decisions
        for k, f in enumerate(fish):
            if t < f.next:
                continue
            if sh:
                shelter(f, sh, t, rsh)
            ex, ez = math.cos(f.h), math.sin(f.h)
            hx, hz = f.x + 0.5 * L * ex, f.z + 0.5 * L * ez
            # the other fish are seen only within D_fish of the head (a school keeps its spacing, it does not
            # flee from it)
            others = np.array([[g.x, g.z, body["r_fish"]] for g in fish if g is not f
                               and math.hypot(g.x - hx, g.z - hz) < body["D_fish"] + body["r_fish"]]).reshape(-1, 3)
            circles = np.vstack([cyl, others]) if len(others) else cyl
            rays = [ray_lengths(hx, hz, math.cos(f.h + an), math.sin(f.h + an), box, circles, walls) for an in ANG]
            if blk:
                bl = solid(f.y)
                rays = [min(q, ray_blocks(hx, hz, math.cos(f.h + an), math.sin(f.h + an), bl)) for q, an in zip(rays, ANG)]
            sv = {"t": t, "f": f.g["f"][0], "a": f.g["a"][0], "b": f.g["b"][0], "pos": [f.x, 0.0, f.z],
                  "axis": [ex, 0.0, ez], "lat": [-ez, 0.0, ex], "U": f.acc_U / max(1, f.acc_n),
                  "stride": f.st.get("kx", [0.5])[0],
                  "rays": rays, "ray_angles": ANG}
            if f.target is not None:
                sv["target"] = [f.aim()[0], 0.0, f.aim()[1]]
            if nosed:
                sv["c_p"], sv["c_m"] = (max(0.0, f.nose[q] / max(1, f.nose[2])) for q in (0, 1))
                f.nose = [0.0, 0.0, 0]
            if vt and not vt["hold"]:
                search_depth(f, vt, 0.5 * (sv["c_p"] + sv["c_m"]) if nosed else 0.0, sn["c_th"] if nosed else 1.0, *reach(f))
            if body.get("probes", 0.0) > 0.0:
                # a lateral line with a probe at the head on both sides (B1): the flow along the axis relative to the
                # body there is kappa times its speed through the water (the mean over the interval)
                uw = f.acc_W / max(1, f.acc_n)
                sv.update({"ll_s": [0.05, 0.05], "ll_side": [1, -1], "ll_p": [0.0, 0.0],
                           "ll_ua": [-body["probes"] * uw, -body["probes"] * uw]})
            d = bs.rules(sv, f.st, f.pr)
            ts = d.get("ts", 0.0) or 0.5 / max(f.g["f"][0], 0.1)
            for key in "fab":
                f.g[key][2] = d[key]; f.g[key][3] = ts
            f.second = (d["t2"], d["f2"], d["a2"], d["b2"], d["ts2"]) if "t2" in d else None
            f.next = t + d.get("next", min(0.5 / d["f"], 0.5 / f.pr["f0"]))
            f.mode = d.get("mode", 0)
            f.acc_U = 0.0; f.acc_n = 0; f.acc_W = 0.0
        if t >= t_out - 1e-9:
            for f in fish:
                rows.append((t, f.i, f.x, f.z, math.degrees(f.h), (f.Ug if m2 else body["s"] * f.Ug), f.g["f"][0], f.g["a"][0], f.g["b"][0], f.mode,
                             f.aim()[0] if f.target is not None else math.nan, f.aim()[1] if f.target is not None else math.nan) + ((f.y,) if vt else ()))
            t_out += out_dt
    return fish, rows


def crosses(ax, az, bx, bz, gl):
    """the segment a-b crosses the goal line"""
    def side(px, pz, qx, qz, rx, rz):
        return (qx - px) * (rz - pz) - (qz - pz) * (rx - px)
    x0, z0, x1, z1 = gl
    return side(x0, z0, x1, z1, ax, az) * side(x0, z0, x1, z1, bx, bz) < 0.0 and side(ax, az, bx, bz, x0, z0) * side(ax, az, bx, bz, x1, z1) < 0.0


def summarise(fish, rows, t0):
    out = []
    if any(f.target is None for f in fish):
        return [{"id": f.i, "t_goal": f.t_goal, "effort": f.effort, "mean": None, "within_0.5": None} for f in fish]
    R = np.array(rows)
    for f in fish:
        m = (R[:, 1] == f.i) & (R[:, 0] > t0)
        d = np.hypot(R[m, 2] - f.target[0], R[m, 3] - f.target[1])
        out.append({"id": f.i, "mean": float(d.mean()) if len(d) else None, "max": float(d.max()) if len(d) else None,
                    "within_0.5": float((d < 0.5).mean()) if len(d) else None, "target": list(f.target)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--out", default="tracks.csv")
    ap.add_argument("--summary", default="")
    ap.add_argument("--after", type=float, default=12.0, help="the summary over t > after")
    a = ap.parse_args()
    case = json.load(open(a.case))
    fish, rows = run(case)
    with open(a.out, "w") as fo:
        fo.write("t id x z heading U f a b mode target_x target_z" + (" height" if "vertical" in case else "") + "\n")
        for r in rows:
            fo.write("%.3f %d %.5f %.5f %.3f %.5f %.4f %.4f %.4f %d %.4f %.4f" % r[:12] + (" %.4f" % r[12] if len(r) > 12 else "") + "\n")
    s = summarise(fish, rows, a.after)
    if a.summary:
        json.dump(s, open(a.summary, "w"), indent=1)
    md = [x["mean"] for x in s if x["mean"] is not None]
    wi = [x["within_0.5"] for x in s if x["within_0.5"] is not None]
    if not md:
        tg = [f.t_goal for f in fish if f.t_goal is not None]
        print("%d fish, %.1f s: %d crossed the goal line%s" % (len(fish), case.get("T", 20.0), len(tg), ", after %.0f s on average" % np.mean(tg) if tg else ""))
        return
    print("%d fish, %.1f s: mean distance to the target after %.0f s %.2f m, within 0.5 m %.0f %%" %
          (len(fish), case.get("T", 20.0), a.after, float(np.mean(md)), 100 * float(np.mean(wi))))


if __name__ == "__main__":
    main()
