#!/usr/bin/env python3
# The net of a sea cage that deforms, for the agent fish (fish_agents3d.py, "net_series"): its surface as triangles that
# move in time, from the nodes of a net of REEF3D::CORAL (cage_shape.py) or a rigid cage as a control.
#
# The file (npz): t[n], X[n, k, 3] the nodes [m] in the frame of the flow, linear in time and held beyond the ends;
# tri[m, 3] the triangles of the net, counterclockwise seen from outside, and lid[l, 3] those that close it at the
# surface (the fish neither see the lid nor touch it, the box holds them there).
#
# What the fish need of it:
#   distance(P)   the distance to the net, > 0 inside, and the direction from the net to the inside at its nearest point
#   hold(P, gap)  the points held at least gap inside, and which of them the net has moved
#   rays(p, e)    the distance along horizontal rays to the net
#   volume(), sections(): the water in the cage; the area and the centre of its horizontal cuts
#   room()        the largest distance from the net that the cage still has
# Inside or outside by the solid angle of the closed surface, so also for a net that is folded.
#
# Architect: Hans Bihs
import math
import numpy as np


def ring_mesh(nc, nz, nr):
    """the triangles of a circular cage whose nodes come ring by ring from the top (nc each): nz + 1 rings on the side, nr - 1
    on the bottom and, with nr > 0, the node at its centre (net 'circular' of coral.txt); the net and its lid"""
    rows = nz + 1 + max(0, nr - 1)
    tri = []
    for j in range(rows - 1):
        for i in range(nc):
            k = (i + 1) % nc
            a, b, c, d = j * nc + i, j * nc + k, (j + 1) * nc + k, (j + 1) * nc + i
            tri += [(d, c, b), (d, b, a)]
    if nr > 0:
        for i in range(nc):
            tri.append(((rows - 1) * nc + (i + 1) % nc, (rows - 1) * nc + i, rows * nc))
    lid = [(0, i, i + 1) for i in range(1, nc - 1)]
    return np.array(tri), np.array(lid)


def ring_nodes(c, R, z_top, depth, nc, nz, nr):
    """the nodes of that cage at rest, with a flat bottom"""
    a = 2.0 * np.pi * np.arange(nc) / nc
    ring = lambda r, z: np.stack([c[0] + r * np.cos(a), c[1] + r * np.sin(a), np.full(nc, z)], axis=1)
    X = [ring(R, z_top - depth * j / nz) for j in range(nz + 1)] + [ring(R * (1.0 - j / nr), z_top - depth) for j in range(1, nr)]
    if nr > 0:
        X.append(np.array([[c[0], c[1], z_top - depth]]))
    return np.vstack(X)


def nearest_on_triangles(P, A, B, C):
    """the nearest point of each triangle (A, B, C: m x 3) to each point (P: n x 3), n x m x 3 (Ericson 2005, 5.1.5)"""
    ab, ac = B - A, C - A
    ap = P[:, None, :] - A[None]
    d1, d2 = (ap * ab).sum(-1), (ap * ac).sum(-1)
    bp = P[:, None, :] - B[None]
    d3, d4 = (bp * ab).sum(-1), (bp * ac).sum(-1)
    cp = P[:, None, :] - C[None]
    d5, d6 = (cp * ab).sum(-1), (cp * ac).sum(-1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    den = va + vb + vc
    den = np.where(np.abs(den) < 1.0e-30, 1.0, den)
    v, w = vb / den, vc / den                                       # in the face
    div = lambda a, b: a / np.where(np.abs(b) < 1.0e-30, 1.0, b)
    m = (va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0)                 # the edge bc
    s = div(d4 - d3, (d4 - d3) + (d5 - d6)); v, w = np.where(m, 1.0 - s, v), np.where(m, s, w)
    m = (vb <= 0) & (d2 >= 0) & (d6 <= 0)                           # ac
    s = div(d2, d2 - d6); v, w = np.where(m, 0.0, v), np.where(m, s, w)
    m = (vc <= 0) & (d1 >= 0) & (d3 <= 0)                           # ab
    s = div(d1, d1 - d3); v, w = np.where(m, s, v), np.where(m, 0.0, w)
    m = (d6 >= 0) & (d5 <= d6); v, w = np.where(m, 0.0, v), np.where(m, 1.0, w)     # the corners c, b, a
    m = (d3 >= 0) & (d4 <= d3); v, w = np.where(m, 1.0, v), np.where(m, 0.0, w)
    m = (d1 <= 0) & (d2 <= 0); v, w = np.where(m, 0.0, v), np.where(m, 0.0, w)
    return A[None] + v[..., None] * ab[None] + w[..., None] * ac[None]


class MovingNet:
    def __init__(self, path):
        d = np.load(path) if isinstance(path, str) else path
        self.t, self.X = np.asarray(d["t"], float), np.asarray(d["X"], float)
        self.tri, self.lid = np.asarray(d["tri"], int), np.asarray(d["lid"], int)
        self.closed = np.vstack([self.tri, self.lid])
        self.now = None
        # the fastest a node moves between two outputs: how long a point far from the net needs no look at it
        self.vmax = float((np.linalg.norm(np.diff(self.X, axis=0), axis=2).max(axis=1) / np.maximum(np.diff(self.t), 1e-9)).max()) if len(self.t) > 1 else 0.0
        self.set_time(float(self.t[0]))

    def set_time(self, t):
        if t == self.now:
            return
        self.now = t
        if len(self.t) == 1:
            self.x = self.X[0]
        else:
            k = int(np.clip(np.searchsorted(self.t, t) - 1, 0, len(self.t) - 2))
            w = float(np.clip((t - self.t[k]) / (self.t[k + 1] - self.t[k]), 0.0, 1.0))
            self.x = (1.0 - w) * self.X[k] + w * self.X[k + 1]
        self.A, self.B, self.C = (self.x[self.tri[:, i]] for i in range(3))

    def inside(self, P):
        """inside the closed surface: its solid angle at the point over 4 pi above 1/2 (van Oosterom and Strackee 1983)"""
        P = np.atleast_2d(P)
        a, b, c = (self.x[self.closed[:, i]][None] - P[:, None, :] for i in range(3))
        la, lb, lc = (np.linalg.norm(q, axis=-1) for q in (a, b, c))
        num = (a * np.cross(b, c)).sum(-1)
        den = la * lb * lc + (a * b).sum(-1) * lc + (b * c).sum(-1) * la + (c * a).sum(-1) * lb
        return np.arctan2(num, den).sum(axis=1) / (2.0 * np.pi) > 0.5

    def distance(self, P):
        P = np.atleast_2d(P)
        Q = nearest_on_triangles(P, self.A, self.B, self.C)
        D = P[:, None, :] - Q
        d2 = (D * D).sum(-1)
        k = d2.argmin(axis=1); i = np.arange(len(P))
        d = np.sqrt(d2[i, k]); s = np.where(self.inside(P), 1.0, -1.0)
        n = s[:, None] * D[i, k]
        small = d < 1.0e-9                                          # on the net: the normal of the triangle, inwards
        if small.any():
            nt = np.cross(self.B[k] - self.A[k], self.C[k] - self.A[k])
            n[small] = -nt[small]
        n /= np.maximum(np.linalg.norm(n, axis=1), 1.0e-300)[:, None]
        return s * d, n

    def hold(self, P, gap):
        """the points at least gap inside the net (a few steps along the direction to the inside: next to a fold or a corner
        the nearest triangle changes); where the cage is thinner than that, as far inside as it lets them"""
        P = np.array(np.atleast_2d(P), float)
        moved = np.zeros(len(P), bool)
        best, dbest = P.copy(), np.full(len(P), -np.inf)
        todo = np.arange(len(P))
        for it in range(12):
            d, n = self.distance(P[todo])
            better = d > dbest[todo]
            best[todo[better]], dbest[todo[better]] = P[todo[better]], d[better]
            low = d < gap - 1.0e-6
            if it == 0:
                moved[todo[low]] = True
            todo = todo[low]
            if not len(todo):
                break
            P[todo] += ((gap - d[low]) * (1.0 if it < 4 else 0.5))[:, None] * n[low]
        return best, moved

    def rays(self, p, e):
        """the distance from p along each of the rays e (k x 3) to the net, inf without a hit (Moeller and Trumbore 1997)"""
        e1, e2 = self.B - self.A, self.C - self.A
        s = np.asarray(p, float) - self.A
        q = np.cross(s, e1)
        h = np.cross(np.asarray(e, float)[:, None, :], e2[None])
        a = (h * e1).sum(-1)
        ok = np.abs(a) > 1.0e-14
        f = 1.0 / np.where(ok, a, 1.0)
        u = f * (h * s).sum(-1)
        v = f * (np.asarray(e, float)[:, None, :] * q).sum(-1)
        t = f * (e2 * q).sum(-1)
        ok &= (u >= 0.0) & (v >= 0.0) & (u + v <= 1.0) & (t > 0.0)
        return np.where(ok, t, np.inf).min(axis=1)

    def volume(self):
        a, b, c = (self.x[self.closed[:, i]] for i in range(3))
        return float((a * np.cross(b, c)).sum() / 6.0)

    def sections(self, zs):
        """for each depth z the area of the horizontal cut and its centre (Green's theorem on the cut's edges)"""
        out = []
        T = self.x[self.closed]
        n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        for z in np.atleast_1d(zs):
            up = T[:, :, 2] > z
            m = up.any(axis=1) & ~up.all(axis=1)
            A = cx = cy = 0.0
            if m.any():
                P = []
                for i, j in ((0, 1), (1, 2), (2, 0)):
                    a, b = T[m, i], T[m, j]
                    cut = up[m, i] != up[m, j]
                    w = np.where(cut, (z - a[:, 2]) / np.where(cut, b[:, 2] - a[:, 2], 1.0), np.nan)
                    P.append(a[:, :2] + w[:, None] * (b[:, :2] - a[:, :2]))
                P = np.stack(P, axis=1)
                p = np.array([q[~np.isnan(q[:, 0])][:2] for q in P])
                # counterclockwise round the water: the outward normal on the right of the edge
                e = p[:, 1] - p[:, 0]
                flip = e[:, 1] * n[m, 0] - e[:, 0] * n[m, 1] < 0.0
                p[flip] = p[flip][:, ::-1]
                w = p[:, 0, 0] * p[:, 1, 1] - p[:, 1, 0] * p[:, 0, 1]
                A = 0.5 * w.sum()
                if A > 1.0e-9:
                    cx = ((p[:, 0, 0] + p[:, 1, 0]) * w).sum() / (6.0 * A)
                    cy = ((p[:, 0, 1] + p[:, 1, 1]) * w).sum() / (6.0 * A)
            out.append((max(0.0, A), cx, cy))
        return np.array(out)

    def z_range(self):
        return float(self.x[:, 2].min()), float(self.x[:, 2].max())

    def room(self, n=14):
        """the largest distance from the net inside the cage (on a grid of points), and where"""
        lo, hi = self.x.min(axis=0), self.x.max(axis=0)
        g = [lo[k] + (np.arange(m) + 0.5) / m * (hi[k] - lo[k]) for k, m in enumerate((n, n, 8))]
        P = np.stack(np.meshgrid(*g, indexing="ij"), axis=-1).reshape(-1, 3)
        d, _ = self.distance(P)
        k = int(d.argmax())
        return float(d[k]), P[k]


def rigid(c, R, z_top, depth, nc=24, nz=6, nr=4):
    tri, lid = ring_mesh(nc, nz, nr)
    return {"t": np.array([0.0]), "X": ring_nodes(c, R, z_top, depth, nc, nz, nr)[None], "tri": tri, "lid": lid}
