#!/usr/bin/env python3
# Architect: Hans Bihs
"""
Wave transfer function from REEF3D::FNPF for the diffraction of REEF3D::SEASTATE (A 718 3).

One linear FNPF run (A 314 1) over a box around the island, breakwater or harbour. Every pair of a
frequency band n and a direction m has its own frequency on the raster 1/Tw,

    f(n,m) = f0 + (n M + m) / Tw ,   n = 0..N-1, m = 0..M-1

so that a window of the length Tw separates all components in every cell:

    eta(x,y,t) = Re sum_nm a exp(-i e_nm) K_nm(x,y) exp(-i omega_nm t)

  waves     waverecon.dat of the FNPF run (B 92 51 with directions) and components.npz
  analyse   the state files of the run -> seastate-transfer.r3k for SEASTATE (A 718 3)
  info      what a seastate-transfer.r3k holds

FNPF run: A 310 4 (RK4), A 314 1, A 320 2, B 92 51, B 98 2 and the beaches as usual; no breaking or
run-up. State files: P 40 1, P 44 3, P 45 2, P 41 for about 1.5 s or less, P 46 around the window.
The shore: with the coast band (A 342, in metres) it takes nearly all of the wave, as a shore on which the waves break does.
Without it (A 341 0 and no A 342) it reflects all of it: cliffs, and long waves on a steep slope, which do not break. For the
solitary wave of H/d 0.045 at the conical island of Briggs et al. (1995), slope 1:4, only the reflecting shore gives the
measured heights around and behind the island. A 418 Hs Tp (with A 342) chooses between the two: every part of the shore reflects
0.1 xi^2 of the height (Battjes 1974), xi = slope/sqrt(Hs/L0), from the bed of the run, Hs and Tp of the sea in the scale of the
FNPF run. The log gives the mean over the shore. K then holds for seas about as high and as long: another sea, another run.
The time step (N 48 0, N 49): RK4 takes height from the shortest waves; about 1/16 of the shortest period or less, also on coarse
grids. analyse warns when they lose more than 5 % of their height over the length of the box.
With A 320 2 over a steep bed (slope about 1:4) add the Picard passes, A 324 3 and A 325 1e-2: without
them waves of two cells grow slowly in a run of several hundred wave periods.
Laboratory scale: --amp 1e-5 (the wet-dry limits of FNPF are absolute, 1 mm waves are not small there),
and --dmin, --taper, --dx and --refstep of analyse in the size of the basin.

Cells: at vertical walls (breakwater, quay) the run can be coarse. For the laboratory breakwater of Briggs et al. (1995) 3 cells
per shortest wave length, 2 layers and directions every 15 deg give the measured heights as well as 8 cells, 8 layers and 7.5 deg,
in 23 s instead of 93 min. A sloping shore needs more: 6 cells per shortest wave length (depth of the generation zone).
The shore of a linear run absorbs the waves over at least four cells (A 342 or more), on plane slopes it sends back about
15 % of their height on any grid. Around a conical island (slope 1:6) K of a run with 4 to 5 cells was no better than no K just
behind the island, with 6.5 cells it was better around the island as a whole. analyse warns.
What counts is where the energy is: for Haja with Hs 7.4 m, Tp 14.6 s cells of 25 m (4 per shortest wave length, 13 per wave
length of the peak) give the heights nearly as well as 10 m, in 17 min instead of 2 h; 40 m do not. In deep water (there 10
times the inverse wave number of the shortest waves) 6 layers, 3 are too few.

Water levels (tide, surge): one FNPF run per level (F 60), analysed with the same --box and --dx. The files as
seastate-transfer.r3k, seastate-transfer-2.r3k, -3 ... in the case folder of SEASTATE, which interpolates between them.

The FNPF run needs only the island, the breakwater or the harbour with about a wave length of water behind it: SEASTATE
carries the waves on from there. At the sides it must reach past the edge of the shadow with the full weight (half a wave
length or more beside the structure, plus --taper): the energy that leaves the edge of the shadow for the lee is taken there.
--box is all of the FNPF grid between the generation zones and the beaches, not a part of it:
the waves come into the box from the offshore edge and the sides as in the generation zone, and a box cut from a larger run
gets waves at its sides that the bed or a structure outside of it has turned or bundled (analyse then warns). --use limits the
correction to a part of the box.

Frames: x of the FNPF grid along the waves (direction 0), the SEASTATE model frame is
    X = X0 + cos(r) x - sin(r) y ,  Y = Y0 + sin(r) x + cos(r) y     (--origin X0 Y0, --rotation r [deg])
Without both the two frames are the same.

Examples
  python3 fnpf_transfer.py waves --band 0.048 0.126 --bands 9 --dirs -30 30 5
  python3 fnpf_transfer.py analyse run --t0 900 --box 21700 26900 24900 30100 --taper 200 --dx 20
  python3 fnpf_transfer.py info seastate-transfer.r3k
"""
import argparse
import os
import struct
import sys

import numpy as np

G = 9.81
SHORE = 6.0             # cells per shortest wave length below which analyse warns at a sloping shore
LOSS = 0.05             # share of the height that the shortest waves may lose to the time step before analyse warns
EXTRA = 0.03            # share of the energy flux through the sides of the box from which on analyse warns


def wavenumber(om, d):
    k = om*om/G/np.sqrt(np.tanh(om*om*d/G))
    for _ in range(30):
        t = np.tanh(np.minimum(k*d, 50.0))
        k = k - (G*k*t - om*om)/(G*t + G*k*d*(1.0 - t*t))
    return k


# ------------------------------------------------------------------ the components
def cmd_waves(a):
    lo, hi, st = a.dirs
    dirs = np.arange(lo, hi + 1.0e-6*st, st)
    M, N = len(dirs), a.bands
    width = (a.band[1] - a.band[0])/N
    nm = N*M
    Tw = a.tw if a.tw > 0 else float(np.ceil(M/width/10.0)*10.0)
    df = M/Tw
    if abs(df - width) > 0.02*width:
        print("note: %d directions on 1/%g s give bands of %.4f Hz, not %.4f: the band ends at %.4f Hz" % (M, Tw, df, width, a.band[0] + N*df))
    f0 = a.band[0] + 0.5/Tw                                          # the first component
    perm = np.random.default_rng(a.seed).permutation(M)              # neighbours in frequency: not neighbours in direction
    n, m = np.meshgrid(np.arange(N), np.arange(M), indexing="ij")
    f = f0 + (n*M + perm[m])/Tw
    e = np.random.default_rng(a.seed + 1).uniform(0.0, 2.0*np.pi, f.shape)
    th = np.broadcast_to(dirs, f.shape)
    with open("waverecon.dat", "w") as o:
        for i in np.argsort(f, axis=None):
            q = np.unravel_index(i, f.shape)
            o.write("%.10g %.12g %.10g %.10g\n" % (a.amp, 2.0*np.pi*f[q], e[q], th[q]))
    np.savez("components.npz", f=f, e=e, a=np.full(f.shape, a.amp), fband=f0 + (np.arange(N)*M + 0.5*(M - 1))/Tw, dfband=df, dirs=dirs, Tw=Tw)
    print("waverecon.dat: %d components, %d bands %.4f to %.4f Hz, %d directions %g to %g deg; window Tw = %g s" % (nm, N, a.band[0], a.band[0] + N*df, M, dirs[0], dirs[-1], Tw))
    print("the run: until the shortest waves have crossed the box, then Tw (P 46: first and last step of the window, N 41 a little later)")


# ------------------------------------------------------------------ the state files of FNPF
class State:
    """eta of the FNPF state files (P 40 1, P 44 3, P 45 2)"""
    def __init__(s, run):
        d = os.path.join(run, "REEF3D_FNPF_STATE")
        b = open(os.path.join(d, "REEF3D-FNPF_State_Mainheader.r3d"), "rb").read()
        nr, _, NX, NY, _, _, typ, conti = struct.unpack_from("8i", b, 0)
        if typ != 3 or conti != 2:
            sys.exit("the state files need P 44 3 and P 45 2")
        flags = struct.unpack_from("%di" % nr, b, 56)
        s.x, s.y, s.bed = np.zeros(NX), np.zeros(NY), np.zeros((NX, NY))
        s.part, s.t = [], None
        for r in range(nr):
            if not flags[r]:
                continue
            h = open(os.path.join(d, "REEF3D-FNPF-State-Header-%06d.r3d" % (r + 1)), "rb").read()
            oi, oj, _ = struct.unpack_from("3i", h, 0)
            nx, ny, nz = struct.unpack_from("3i", h, 36)
            p = 64
            s.x[oi:oi+nx] = np.frombuffer(h, "<f8", nx, p)
            s.y[oj:oj+ny] = np.frombuffer(h, "<f8", ny, p + 8*nx)
            s.bed[oi:oi+nx, oj:oj+ny] = np.frombuffer(h, "<f8", nx*ny, p + 8*(nx + ny + nz)).reshape(nx, ny)
            dt = np.dtype([("i", "<i4", 3), ("d", "<f8", 6), ("eta", "<f4", (nx, ny)), ("fi", "<f4", (nx, ny))])
            fn = os.path.join(d, "REEF3D_FNPF-State-%06d.r3d" % (r + 1))
            mm = np.memmap(fn, dt, "r", shape=(os.path.getsize(fn)//dt.itemsize,))    # the last record can be incomplete
            s.part.append((oi, oj, nx, ny, mm))
            t = np.array(mm["d"][:, 0])
            s.t = t if s.t is None or len(t) < len(s.t) else s.t


def analyse(run, t0, box):
    """K [n,m,x,y] in the box and the share of the elevation the components do not explain"""
    z = np.load(os.path.join(run, "components.npz"))
    s = State(run)
    Tw = float(z["Tw"])
    w = np.where((s.t >= t0 - 1.0e-3) & (s.t < t0 + Tw - 1.0e-3))[0]
    if len(w) < 2*z["f"].size + 1 or s.t[w[-1]] - s.t[w[0]] < 0.98*Tw:
        sys.exit("the state files hold %g to %g s, the window %g to %g s is not in them (%d records, %d needed)"
                 % (s.t[0], s.t[-1], t0, t0 + Tw, len(w), 2*z["f"].size + 1))
    ii = np.where((s.x >= box[0]) & (s.x <= box[1]))[0]
    jj = np.where((s.y >= box[2]) & (s.y <= box[3]))[0]
    if len(ii) < 3 or len(jj) < 3:
        sys.exit("the box holds no cells of the run: x %g to %g, y %g to %g" % (s.x[0], s.x[-1], s.y[0], s.y[-1]))
    om = 2.0*np.pi*z["f"].ravel()
    A = np.concatenate([np.ones((len(w), 1)), np.cos(np.outer(s.t[w], om)), np.sin(np.outer(s.t[w], om))], 1)
    P = np.linalg.pinv(A).astype("f4")
    A = A.astype("f4")
    inc = (z["a"]*np.exp(-1j*z["e"])).ravel()
    n = om.size
    K = np.zeros((n, len(ii), len(jj)), "c8")
    r2 = q2 = 0.0
    h2 = np.zeros(4)                                                # what is not explained per quarter of the window
    for oi, oj, nx, ny, mm in s.part:
        a0, a1, b0, b1 = max(oi, ii[0]), min(oi + nx, ii[-1] + 1), max(oj, jj[0]), min(oj + ny, jj[-1] + 1)
        if a0 >= a1 or b0 >= b1:
            continue
        for b in range(a0, a1, 32):                                 # 32 rows at a time
            e = min(b + 32, a1)
            q = np.stack([mm["eta"][k, b-oi:e-oi, b0-oj:b1-oj] for k in w]).reshape(len(w), -1)
            c = P @ q
            q2 += float((q**2).sum())
            r = ((q - A @ c)**2).sum(1)
            r2 += float(r.sum())
            h2 += [float(v.mean()) for v in np.array_split(r, 4)]
            K[:, b-ii[0]:e-ii[0], b0-jj[0]:b1-jj[0]] = ((c[1:1+n] + 1j*c[1+n:])/inc[:, None]).reshape(n, e - b, b1 - b0)
    return z, s.x[ii], s.y[jj], s.bed[np.ix_(ii, jj)], float(np.median(s.bed[0])), K, np.sqrt(r2/max(q2, 1.0e-300)), np.sqrt(h2/max(q2/len(w), 1.0e-300))


def step_loss(run, f, length, d):
    """share of the height that a wave of frequency f loses to the time step of RK4 over the length; 0 if N 49 does not set the step"""
    k = {}
    for l in open(os.path.join(run, "ctrl.txt")):
        q = l.split()
        if len(q) > 2:
            k[q[0] + q[1]] = q[2]
    if k.get("A310") != "4" or k.get("N48") != "0" or "N49" not in k:
        return 0.0, 0.0
    dt, om = float(k["N49"]), 2.0*np.pi*f
    z = -1j*om*dt
    q = wavenumber(om, d)
    cg = 0.5*om/q*(1.0 + 2.0*q*d/np.sinh(min(2.0*q*d, 500.0)))
    return 1.0 - min(abs(1.0 + z + z*z/2 + z**3/6 + z**4/24), 1.0)**(length/cg/dt), dt


def still_water(run):
    for l in open(os.path.join(run, "ctrl.txt")):
        q = l.split()
        if q[:2] == ["F", "60"]:
            return float(q[2])
    sys.exit("no F 60 in the ctrl.txt of the run")


def write(name, x0, y0, dx, dy, alpha, f0, df, th0, dth, h0, nd, ref, w, K2, th, jy=None, depth=None, zlev=0.0, hsmax=0.0):
    """w [x,y], K2 [c,x,y] (c = n*nd + m, n slowest); version 1: th the local direction [rad]; version 2 (with depth [x,y]):
    th and jy the energy flux over that of one wave of the same energy, zlev the still water level, hsmax the largest Hs"""
    nc, nx, ny = K2.shape
    v2 = depth is not None
    with open(name, "wb") as o:
        o.write(b"R3KT" + struct.pack("<6i", 2 if v2 else 1, nx, ny, nc//nd, nd, len(ref)))
        o.write(struct.pack("<10d", x0, y0, dx, dy, alpha, f0, df, th0, dth, h0))
        if v2:
            o.write(struct.pack("<2d", zlev, hsmax))
        o.write(np.asarray(ref, "<f8").tobytes())
        np.concatenate([w[None], depth[None], K2, th, jy] if v2 else [w[None], K2, th]).transpose(1, 2, 0).astype("<f4").tofile(o)


def valid_height(d, wet, A, lam, dx):
    """the largest incoming Hs for which a linear K is taken as valid [m], 0: no limit. A shoal in open water that focuses
    the waves: behind it K overestimates the focus once they break over it. Measured (SEASTATE validation 90, 91): good with
    6 Hs of water over the top, no gain with 2.2 Hs; taken: 3 Hs. A: the propagating amplitude per point (rms, from the energy flux)"""
    n = max(int(np.ceil(lam/dx)), 1)
    def grow(m, k):
        for _ in range(k):
            q = m.copy()
            q[1:] |= m[:-1]; q[:-1] |= m[1:]; q[:, 1:] |= m[:, :-1]; q[:, :-1] |= m[:, 1:]
            m = q
        return m
    sea = wet & ~grow(~wet, n)                                      # more than a wave length from land
    focus = sea & (A > 1.3)
    if focus.sum()*dx*dx < 0.05*lam*lam:
        return 0.0
    # the shoal: at the focus or in front of it (the waves come from x-), within three wave lengths; not the beach behind it
    near = focus.copy()
    for _ in range(3*n):
        q = near.copy()
        q[:-1] |= near[1:]; q[:, 1:] |= near[:, :-1]; q[:, :-1] |= near[:, 1:]
        near = q
    near &= sea
    top = float(d[near].min())
    return top/3.0 if top < 0.7*float(np.median(d[sea])) else 0.0


def cmd_analyse(a):
    box = a.box if a.box else [-1e30, 1e30, -1e30, 1e30]
    z, x, y, bed, bed0, K, res, parts = analyse(a.run, a.t0, box)
    N, M = z["f"].shape
    dx, dy = x[1] - x[0], y[1] - y[0]
    if np.ptp(np.diff(x)) > 1.0e-6*dx or np.ptp(np.diff(y)) > 1.0e-6*dy:
        sys.exit("the FNPF grid must be uniform in x and y")
    wd = still_water(a.run)
    d = wd - bed
    h0 = a.h0 if a.h0 is not None else wd - bed0
    wet = d > a.dmin
    f = z["f"].ravel()

    # |K|^2 and the energy flux of every component, Cg/k Im(K* grad K), over Cg |K|^2: 1 is one wave
    K2 = np.abs(K)**2
    K2[:, ~wet] = 0.0
    K[:, ~wet] = 0.0
    cx, cy = np.zeros(K.shape, "f4"), np.zeros(K.shape, "f4")
    cx[:, 1:-1] = np.imag(np.conj(K[:, 1:-1])*(K[:, 2:] - K[:, :-2]))/(2*dx)
    cx[:, 0] = np.imag(np.conj(K[:, 0])*K[:, 1])/dx
    cx[:, -1] = np.imag(np.conj(K[:, -2])*K[:, -1])/dx
    cy[:, :, 1:-1] = np.imag(np.conj(K[:, :, 1:-1])*(K[:, :, 2:] - K[:, :, :-2]))/(2*dy)
    cy[:, :, 0] = np.imag(np.conj(K[:, :, 0])*K[:, :, 1])/dy
    cy[:, :, -1] = np.imag(np.conj(K[:, :, -2])*K[:, :, -1])/dy

    dk = np.stack([wavenumber(2.0*np.pi*q, np.maximum(d, a.dmin)) for q in f]).astype("f4")
    s = np.minimum(dk*max(dx, dy), 0.5*np.pi)
    dk *= np.sin(s)/s                                                # the central differences of a wave of k give sin(k dx)/dx
    cx /= dk
    cy /= dk
    del dk, s

    # 0 at the edge of the box, 1 from --taper on; the offshore edge has none: K is 1 there
    X, Y = np.meshgrid(x, y, indexing="ij")
    e = np.minimum(np.minimum(x[-1] - X, Y - y[0]), y[-1] - Y)
    if a.use:
        e = np.minimum(e, np.minimum(np.minimum(X - a.use[0], a.use[1] - X), np.minimum(Y - a.use[2], a.use[3] - Y)))
    w = np.clip(e/a.taper, 0.0, 1.0) if a.taper > 0 else (e >= 0.0).astype(float)
    w = np.where(wet, np.maximum(w*w*(3.0 - 2.0*w), 1.0e-4), 0.0)        # not 0 on water: K at the edge feeds the companion solution

    # the energy that comes in through the sides beyond that of the incident waves, over the incident energy; not where
    # waves are reflected (net flux along x below half the energy): SEASTATE does not bring those in
    ds = np.sin(np.radians(z["dirs"]))[None, :].repeat(N, 0).ravel()[:, None]
    side = [np.where(cx[:, :, j] > 0.5*K2[:, :, j], np.maximum(q*cy[:, :, j] - np.maximum(q*ds, 0.0), 0.0), 0.0)[:, wet[:, j]]
            for j, q in ((1, 1.0), (-2, -1.0))]
    side = np.concatenate(side, 1)
    extra = float(side.sum()/side.size) if side.size else 0.0

    # blocks of nb x nb cells: means over their wet cells
    nb = max(int(round(a.dx/dx)), 1) if a.dx > 0 else 1
    nx, ny = len(x)//nb, len(y)//nb
    bl = lambda q: q[..., :nx*nb, :ny*nb].reshape(q.shape[:-2] + (nx, nb, ny, nb)).sum((-3, -1))
    nw = np.maximum(bl(wet.astype("f4")), 1.0)
    # the propagating amplitude, from the energy flux: standing waves in front of a wall are high, but do not focus
    amp = np.sqrt(np.sqrt(cx*cx + cy*cy).mean(0))
    lam0 = 2.0*np.pi/wavenumber(2.0*np.pi*float(np.median(f)), max(float(np.median(d[wet])), 0.1))
    hv = a.hsmax if a.hsmax is not None else valid_height(d, wet, amp, lam0, dx)
    K2, cx, cy, w, db = bl(K2)/nw, bl(cx)/nw, bl(cy)/nw, bl(w)/nw, bl(np.where(wet, d, 0.0))/nw
    e = np.maximum(np.maximum(K2, np.hypot(cx, cy)), 1.0e-12)
    cx, cy = cx/e, cy/e
    # a block with fewer wet cells than half is left to SEASTATE
    w = np.where(bl(wet.astype("f4")) >= 0.5*nb*nb, w, 0.0)

    r = np.radians(a.rotation)
    ca, sa = np.cos(r), np.sin(r)
    ox, oy = a.origin
    frame = lambda p, q: (ox + ca*p - sa*q, oy + sa*p + ca*q)
    cx, cy = ca*cx - sa*cy, sa*cx + ca*cy

    # reference points: along the offshore edge of the box (or --ref x), where the bed is below water
    xr = a.ref if a.ref is not None else x[0] + 0.5*dx
    ir = int(np.argmin(abs(x - xr)))
    q = [frame(x[ir], y[j]) for j in range(0, len(y), max(int(round(a.refstep/dy)), 1))
         if wet[ir, j] and (a.refy is None or a.refy[0] <= y[j] <= a.refy[1])]
    if not q:
        sys.exit("no wet reference point at x = %g" % xr)

    fb, df, dirs = z["fband"], float(z["dfband"]), np.radians(z["dirs"])
    x0, y0 = frame(x[0] + 0.5*(nb - 1)*dx, y[0] + 0.5*(nb - 1)*dy)
    write(a.out, x0, y0, nb*dx, nb*dy, r, fb[0], df, dirs[0] + r, dirs[1] - dirs[0] if M > 1 else np.radians(5.0), h0, M, q, w, K2, cx, cy, db,
          wd if a.level is None else a.level, hv)

    m2 = (K2.reshape(N, M, nx, ny)[:, :, min(max(int((xr - x[0])/(nb*dx)), 0), nx-1)]).mean((1, 2))
    print("%s: %d x %d points of %g m, %d bands x %d directions, %d reference points; %.1f MB" % (a.out, nx, ny, nb*dx, N, M, len(q), os.path.getsize(a.out)/1048576.0))
    print("depth of the generation zone %.1f m" % h0)
    print("water level %.2f m" % (wd if a.level is None else a.level) + (", valid up to Hs %.2f m at the reference points (a focusing shoal; --hsmax)" % hv if hv > 0 else ""))
    print("not explained by the components: %.2f %% of the elevation (rms), per quarter of the window %s %%" % (100.0*res, " ".join("%.2f" % (100.0*v) for v in parts)))
    if res > 0.05 or parts[-1] > max(2.0*parts[0], 0.01):
        print("!!! more than the components: the window starts before the shortest waves have filled the box (then the first quarter is the largest),")
        print("!!! or waves of two cells grow (the last quarter; A 324 3, A 325 1e-2, --amp), or a component is not in the run")
    print("mean |K|^2 along the reference line per band (1: the incident wave alone): " + " ".join("%.2f" % v for v in m2))
    if abs(m2.mean() - 1.0) > 0.1:
        print("!!! |K|^2 at the reference points is not 1: waves reflected to the edge of the box, or an FNPF grid too coarse for the short waves")
    print("energy flux in through the sides beyond that of the incident waves: %.1f %% of theirs" % (100.0*extra))
    if extra > EXTRA:
        print("!!! the sides of the box get waves turned or bundled outside of it, which SEASTATE brings in a second time: --box up to")
        print("!!! the beaches or generation zones of the FNPF run, --use for the part that is to be corrected")
    lam = 2.0*np.pi/wavenumber(2.0*np.pi*f.max(), max(float(np.median(d[wet])), 0.1))
    print("the shortest waves: %.0f m, %.1f cells" % (lam, lam/dx))
    loss, dt = step_loss(a.run, float(f.max()), x[-1] - x[0], max(float(np.median(d[wet])), 0.1))
    if loss > LOSS:
        print("!!! the time step of %g s (N 49) takes %.0f %% of the height of the shortest waves (period %.1f s) over the length of the box:" % (dt, 100.0*loss, 1.0/f.max()))
        print("!!! a shorter one, about %.2g s" % (dt*(LOSS/3.0/-np.log(max(1.0 - loss, 1.0e-9)))**0.2))
    if lam/dx < SHORE and h0 > 0.0:
        # a sloping shore: wet points of less than half the depth of the generation zone next to dry ones
        v = np.isfinite(d) & wet
        shallow = v & (d < 0.5*h0)
        dry = ~wet
        near = np.zeros(dry.shape, bool)
        near[1:] |= dry[:-1]
        near[:-1] |= dry[1:]
        near[:, 1:] |= dry[:, :-1]
        near[:, :-1] |= dry[:, 1:]
        if (shallow & near).sum() > 2:
            print("!!! a sloping shore in the box and only %.1f cells per shortest wave length: too coarse for the waves close to the shore and" % (lam/dx))
            print("!!! behind an island; at least %.0f cells (not needed at vertical walls)" % SHORE)


def cmd_info(a):
    with open(a.file, "rb") as o:
        if o.read(4) != b"R3KT":
            sys.exit("not a transfer function file")
        v, nx, ny, nf, nd, nref = struct.unpack("<6i", o.read(24))
        x0, y0, dx, dy, al, f0, df, th0, dth, h0 = struct.unpack("<10d", o.read(80))
        zlev, hsmax = struct.unpack("<2d", o.read(16)) if v > 1 else (0.0, 0.0)
        ref = np.frombuffer(o.read(16*nref), "<f8").reshape(-1, 2)
        q = np.fromfile(o, "<f4").reshape(nx, ny, -1)
    print("version %d, %d x %d points of %g x %g m from (%g, %g), turned by %g deg" % (v, nx, ny, dx, dy, x0, y0, np.degrees(al)))
    print("%d bands %.4f to %.4f Hz, %d directions %g to %g deg (model frame)" % (nf, f0 - df/2, f0 + (nf - .5)*df, nd, np.degrees(th0), np.degrees(th0 + (nd - 1)*dth)))
    print("incident waves at a depth of %g m" % h0)
    print("%d reference points from (%g, %g) to (%g, %g)" % (nref, *ref[0], *ref[-1]))
    if v > 1:
        print("still water level %g m, valid for Hs up to %s" % (zlev, "%g m" % hsmax if hsmax > 0 else "any height (no focusing shoal found)"))
    k = q[..., v:v + nf*nd][q[..., 0] > 0]
    print("points in use %.1f %%, |K| mean %.2f, largest %.2f" % (100.0*np.mean(q[..., 0] > 0), np.sqrt(k.mean()), np.sqrt(k.max())))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="cmd", required=True)
    q = s.add_parser("waves")
    q.add_argument("--band", type=float, nargs=2, required=True, metavar=("F0", "F1"), help="frequency band [Hz]")
    q.add_argument("--bands", type=int, required=True, help="number of frequency bands")
    q.add_argument("--dirs", type=float, nargs=3, required=True, metavar=("D0", "D1", "STEP"), help="directions in the FNPF frame [deg]")
    q.add_argument("--tw", type=float, default=0.0, help="window [s], default from the band")
    q.add_argument("--amp", type=float, default=0.001, help="amplitude of a component [m] (linear run: any small value)")
    q.add_argument("--seed", type=int, default=1)
    q.set_defaults(func=cmd_waves)
    q = s.add_parser("analyse")
    q.add_argument("run", help="folder of the FNPF run, with components.npz")
    q.add_argument("--t0", type=float, required=True, help="start of the window [s]")
    q.add_argument("--box", type=float, nargs=4, metavar=("X0", "X1", "Y0", "Y1"), help="the part without generation zones and beaches, FNPF frame [m]")
    q.add_argument("--use", type=float, nargs=4, default=None, metavar=("X0", "X1", "Y0", "Y1"), help="the part of the box in which SEASTATE is corrected, FNPF frame [m], default all of it")
    q.add_argument("--taper", type=float, default=200.0, help="width of the transition to SEASTATE at the edges of the box [m]")
    q.add_argument("--dx", type=float, default=0.0, help="spacing of the file [m], default that of the run; the cells of SEASTATE are enough")
    q.add_argument("--ref", type=float, default=None, help="x of the reference points, FNPF frame, default the offshore edge of the box")
    q.add_argument("--refy", type=float, nargs=2, default=None, metavar=("Y0", "Y1"), help="part of that line with open water in front, default all of it")
    q.add_argument("--refstep", type=float, default=100.0, help="distance between the reference points [m]")
    q.add_argument("--h0", type=float, default=None, help="depth of the generation zone [m], default that of the first cells of the run; 0: a zone over an uneven bed, the same waves at every depth")
    q.add_argument("--origin", type=float, nargs=2, default=[0.0, 0.0], metavar=("X0", "Y0"), help="origin of the FNPF frame in the model frame of SEASTATE")
    q.add_argument("--rotation", type=float, default=0.0, help="direction of the FNPF x axis in the model frame [deg, ccw]")
    q.add_argument("--level", type=float, default=None, help="still water level in the vertical datum of SEASTATE [m], default F 60 of the run")
    q.add_argument("--hsmax", type=float, default=None, help="largest Hs at the reference points for which K is taken as valid, 0: any; default from the shoals in the box")
    q.add_argument("--dmin", type=float, default=0.5, help="smaller depths are dry [m]")
    q.add_argument("-o", "--out", default="seastate-transfer.r3k")
    q.set_defaults(func=cmd_analyse)
    q = s.add_parser("info")
    q.add_argument("file")
    q.set_defaults(func=cmd_info)
    a = p.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
