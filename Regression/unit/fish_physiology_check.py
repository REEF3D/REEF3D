#!/usr/bin/env python3
# The physiology of the agent fish (tools/fish_physiology/physiology.py) and the cage stages of fish_agents3d.py, no
# REEF3D run needed:
#   * U_crit(W, T): the fit of Hvas et al. (2021) at the fish of Athammer et al. (2024), held beyond its maximum in W
#   * below the aerobic limit no debt; at rest the oxygen uptake is SMR
#   * at a constant speed above it the fish is exhausted after C/(m - 1); a debt is paid back as the model says
#   * the U_crit test on the model gives back U_crit (the calibration); the fluctuating currents of Athammer et al.:
#     at 80 and 100 % U_crit most fish endure 4 h, at 140 % none does
#   * fish_agents3d.py with "physiology" and "stages": in a weak current the school circles, in a current above every
#     fish's preferred speed every fish stands on it facing upstream, and exhausted fish end on the downstream net
#   * the glide by a drag law (C_glide); in 0.9 m/s the fish burst and glide, at a lower cost than steady swimming, and
#     hold their station; a fish pressed against the net escapes (patch 0044)
#   * the forces of the fish on the water (fish_forces.dat for X 340): they cancel for fish standing on the current, and
#     the fish held by the net are a sink (patch 0045); the oxygen they take (fish_oxygen.dat for C 30, patch 0046)
#   * hypoxia: the scope left below o2_lim, the debt; the oxygen of a REEF3D field at each fish; the school moving to
#     the better water (patch 0047); a series of REEF3D fields in time (patch 0049); the oxygen in time blocks (patch 0053);
#     a series that grows while the fish swim, for the coupled run (patch 0054); the level of the oxygen uptake by size and
#     temperature (patch 0057); the oxygen limits by temperature, the uptake in a cage and the oxygen of saturated sea
#     water, and the oxygen in a cage by the current (cage_oxygen.py; patch 0067); U_crit of big salmon from the push-cage of
#     Hvas et al. (2017b) and the uptake that reaches MMR at U_crit (patch 0068; the cage stages here run with the fish
#     of before, U_crit 0.99 m/s)
#   python3 fish_physiology_check.py        exit 1 on a failure
# Architect: Hans Bihs
import math, os, sys
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "fish_physiology"))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "fish_agents"))
import physiology as ph       # noqa: E402

nfail = npass = 0


def check(ok, what):
    global nfail, npass
    print(("  ok    " if ok else "  FAIL  ") + what)
    if ok:
        npass += 1
    else:
        nfail += 1


# 1. U_crit(W, T)
u = float(ph.ucrit_cm(837.0, 9.0))
check(abs(u - 90.9) < 0.2, "U_crit fit at 837 g, 9 C: %.1f cm/s (90.9 by hand; Athammer et al. measured 94.5)" % u)
check(abs(float(ph.ucrit_cm(5000.0, 12.0, big=False)) - float(ph.ucrit_cm(1640.0, 12.0))) < 0.05
      and abs(float(ph.ucrit_cm(3400.0, 13.0)) - 138.0) < 1e-9 and float(ph.ucrit_cm(5000.0, 13.0)) == float(ph.ucrit_cm(3400.0, 13.0))
      and np.all(np.diff(ph.ucrit_cm(np.linspace(100.0, 3400.0, 200), 12.0)) > -1e-12),
      "U_crit beyond the fit: %.1f cm/s at 1640 g, %.1f at 2.5 kg, 138 at 3.4 kg and 13 C, held beyond"
      % (float(ph.ucrit_cm(1640.0, 12.0)), float(ph.ucrit_cm(2500.0, 12.0))))

# 2. below the aerobic limit; at rest
P = ph.Physiology(3, 1.0, vary=False)
for _ in range(3600):
    st = P.step(np.array([0.0, 0.5, 0.97 * P.p["u_a"]]), 1.0)
check(np.all(P.D == 0.0) and abs(st["MO2"][0] - P.p["r_s"] * P.p["MMR"]) < 1e-9 and abs(st["m"][2] - 1.0) < 0.1,
      "below the aerobic limit no debt in 1 h; at rest MO2 = SMR (%.0f mg/kg/h); demand at 0.97 U_a %.2f MMR"
      % (st["MO2"][0], st["m"][2]))

# 3. exhausted at a constant speed after C/(m - 1); the recovery
P = ph.Physiology(1, 1.0, vary=False)
U = np.array([1.2])
m = float(P.demand(U)[0])
t = 0.0
while not P.exhausted[0]:
    P.step(U, 0.1); t += 0.1
te = P.C[0] / (m - 1.0)
check(abs(t - te) < 0.11, "exhausted at 1.2 U_crit after %.1f s (C/(m - 1) = %.1f s)" % (t, te))
check(np.all(P.u_max() == P.u_aerobic()), "the exhausted fish swims no faster than U_a (%.3f m/s)" % P.u_aerobic()[0])
D0 = P.D[0]
tr = P.p["tau_r"]
for _ in range(600):
    P.step(np.array([0.0]), 1.0)
# at rest: all the spare scope 1 - r_s while D > tau_r, then first order
sp = 1.0 - P.p["r_s"]
t1 = max(0.0, (D0 - tr) / sp)
De = (D0 - sp * 600.0) if 600.0 <= t1 else min(D0, tr) * math.exp(-sp * (600.0 - t1) / tr)
check(abs(P.D[0] - De) < 1e-3 * D0, "the debt after 10 min at rest: %.1f s at MMR (the model: %.1f)" % (P.D[0], De))
check(not P.exhausted[0] if P.D[0] <= P.p["f_resume"] * P.C[0] else P.exhausted[0],
      "exhausted until the debt is back to f_resume C (debt %.0f of %.0f)" % (P.D[0], P.C[0]))

# 4. the calibration: the U_crit test on the model, the fluctuating currents
uc, _ = ph.brett(n=300, ucrit=ph.ATHAMMER_UCRIT, dt=2.0, seed=3)
check(abs(uc.mean() / ph.ATHAMMER_UCRIT - 1.0) < 0.03, "the U_crit test on the model: %.3f m/s (the fish: %.3f)" % (uc.mean(), ph.ATHAMMER_UCRIT))
end = []
for k in (0, 1, 3):
    g = ph.ATHAMMER[k]
    te, _ = ph.fluctuating(g["peak"], g["min"], g["mean"], g["period"], n=300, dt=1.0, seed=3)
    end.append(float(np.isnan(te).mean()))
check(end[0] > 0.95 and end[1] > 0.7 and end[2] < 0.05,
      "fluctuating currents: endured 4 h at 80 %% %.2f, 100 %% %.2f, 140 %% %.2f (observed 1, 1, 0)" % tuple(end))

# 5. the cage stages
import fish_agents3d as f3     # noqa: E402
base = {"T": 120.0, "dt": 0.02, "out_dt": 1.0, "seed": 4,
        "body": {"L": 0.6, "f0": 1.6, "s": 0.55, "n_up": 3.0, "n_down": 4.3, "tau_coast": 9.0, "C_brake": 3.5, "r_fish": 0.1, "at_rest": 1},
        "brain": {"U_des": 0.25, "b_max": 1.0, "D": 1.5, "s0": 0.55, "n_u": 3.0, "n_d": 4.3, "s_sd": 0.1, "tau_c": 9.0},
        "box": [0, 20, 0, 16, 0, 7], "walls": [0, 0, 1, 1], "nets": [[10.0, 8.0, 4.0, 1.0, 6.0]],
        "physiology": {"W": 2500, "T": 12, "ucrit_model": "hvas2021"}, "stages": {"U_pref": [0.30, 0.03], "h": 0.1, "lead": 1.0},
        "fish": {"n": 20, "school": {"c": [10.0, 8.0], "r": [1.5, 3.3], "z": [2.0, 5.0], "U": 0.25, "dir": 1,
                 "d_sep": 0.5, "d_ali": 1.5, "d_coh": 2.0, "lead": 1.0, "leash": 1.8}}}
res = {}
for name, u, extra in (("weak", 0.05, {}), ("strong", 0.6, {}), ("exhaust", 0.95, {"C": 2.0, "cv_C": 0.0, "f_resume": 0.0})):
    c = dict(base, flow={"type": "uniform", "u": [u, 0.0, 0.0]}, physiology=dict(base["physiology"], **extra))
    fish, rows = f3.run(c)
    R = np.array(rows); R = R[R[:, 0] > 90.0]
    res[name] = R
Rw, Rs, Re = res["weak"], res["strong"], res["exhaust"]
check(np.all(Rw[:, 11] == 0), "cage, 0.05 m/s: every fish circles (stage 0 in %.0f %% of the samples)" % (100 * np.mean(Rw[:, 11] == 0)))
hs = np.radians(Rs[:, 5]); up = np.mean(np.cos(hs) < -0.9)
check(np.all(Rs[:, 11] >= 1) and up > 0.9, "cage, 0.6 m/s: every fish stands on the current (stage 1-2), %.0f %% facing upstream" % (100 * up))
xr = (Re[:, 2] - 10.0) / 4.0
check(np.all(Re[:, 11] == 3) and np.mean(xr > 0.7) > 0.9,
      "cage, 0.95 m/s, little capacity: every fish exhausted, %.0f %% on the downstream net (x > 0.7 r)" % (100 * np.mean(xr > 0.7)))


# 6. the burst and glide, the glide by a drag law, the escape from the net (patch 0044)
Ug, t, C, L_ = 1.0 / 0.55, 0.0, 0.13, 0.6
bd = dict(base["body"], C_glide=C, k=1.3, k_brake=1.77)
for _ in range(100):
    Ug, _k = f3.body_step3(Ug, 1.6, 0.0, 0.0, 1.0, 0.01, bd); t += 0.01
Ue = 1.0 / (1.0 + C * 1.0 * t / L_)
check(abs(0.55 * Ug - Ue) < 2e-3, "the glide by the drag law C_glide 0.13: %.4f m/s after 1 s (U0/(1 + C U0 t/L) = %.4f)" % (0.55 * Ug, Ue))
out = {}
for name, bg, cg in (("steady", 0, 0.0), ("bg", 1, 0.13)):
    c = dict(base, flow={"type": "uniform", "u": [0.9, 0.0, 0.0]}, body=dict(base["body"], C_glide=cg),
             stages=dict(base["stages"], burst_glide=bg))
    fish, rows = f3.run(c)
    R = np.array(rows); out[name] = R[R[:, 0] > 60.0]
Rst, Rbg = out["steady"], out["bg"]
gl = np.mean(Rbg[:, 8] < 0.5)
check(np.all(Rbg[:, 11] == 2) and 0.2 < gl < 0.8, "cage, 0.9 m/s: every fish bursts and glides (stage 2), gliding in %.0f %% of the samples" % (100 * gl))
check(Rbg[:, 13].mean() < 0.85 * Rst[:, 13].mean() and np.mean((Rbg[:, 2] - 10.0) / 4.0) < 0.4,
      "cage, 0.9 m/s: the burst and glide costs less (MO2 %.0f against %.0f steady) and holds the station (mean x/r %.2f)"
      % (Rbg[:, 13].mean(), Rst[:, 13].mean(), np.mean((Rbg[:, 2] - 10.0) / 4.0)))
f = f3.Fish3(0, 13.85, 8.0, 3.0, 0.0, None, dict(base["body"]), base["brain"], 0.0)     # on the downstream net, facing downstream
f.stage, f.station, f.goal, f.pin = 1, [11.0, 8.0, 3.0], [10.4, 8.0, 3.0], 2.5
st = {"net_escape": 1, "t_pin": 2.0, "net": [10.0, 8.0, 4.0, 1.0, 6.0]}
f3.gait_override(f, 0, 100.0, st, (np.array([0.5]), np.array([0.0])), dict(base["body"]), 0.6)
check(f.escape is not None and f.g["f"][2] == 3.2 and f.g["a"][2] == 1.0 and abs(f.g["b"][2]) == 1.0,
      "the escape: a fish pressed against the net for 2.5 s turns hard (b %.1f) at its fastest gait (%.1f Hz)" % (f.g["b"][2], f.g["f"][2]))


# 7. the forces of the fish on the water for REEF3D (X 340, patch 0045): standing in 0.6 m/s the drag and the thrust
# of the fish cancel; exhausted on the downstream net in 0.95 m/s they are a sink against the current
import tempfile                # noqa: E402
fres = {}
with tempfile.TemporaryDirectory() as d:
    for name, u, extra in (("strong", 0.6, {}), ("exhaust", 0.95, {"C": 2.0, "cv_C": 0.0, "f_resume": 0.0})):
        fp = os.path.join(d, name + ".dat")
        c = dict(base, flow={"type": "uniform", "u": [u, 0.0, 0.0]}, physiology=dict(base["physiology"], **extra),
                 forces={"file": fp, "t0": 90.0, "t1": 120.0, "rep": 10.0, "every": 5})
        f3.run(c)
        hdr = [l for l in open(fp) if l.startswith("# the mean per sample")][0].split()
        Fm = np.loadtxt(fp, comments="#")
        fres[name] = (Fm[:, 3].sum(), Fm[:, 4].sum(), 10.0 * float(hdr[hdr.index("drag") + 1]), 10.0 * float(hdr[hdr.index("held") + 4]))
Fs, Fe = fres["strong"], fres["exhaust"]
check(abs(Fs[0]) < 0.05 * Fs[2], "the forces on the water, 0.6 m/s standing: the sum %.2f N against a drag of %.1f N (they cancel)" % (Fs[0], Fs[2]))
check(Fe[0] < -0.5 * Fe[3] and Fe[3] > 0.0, "... exhausted on the net in 0.95 m/s: a sink of %.1f N against the current (held %.1f N)" % (Fe[0], Fe[3]))

# 8. the oxygen the fish take, for REEF3D (C 30, fish_oxygen.dat, patch 0046): the file holds MO2 times the mass, times
# the fish per agent
with tempfile.TemporaryDirectory() as d:
    fp, fo = os.path.join(d, "f.dat"), os.path.join(d, "o.dat")
    c = dict(base, T=60.0, flow={"type": "uniform", "u": [0.1, 0.0, 0.0]},
             forces={"file": fp, "oxygen": fo, "t0": 30.0, "t1": 60.0, "rep": 10.0, "every": 5})
    fish, rows = f3.run(c)
    Ro = np.array(rows); Ro = Ro[(Ro[:, 0] > 30.0) & (Ro[:, 0] <= 60.0)]
    mo = np.loadtxt(fo, comments="#")[:, 3].sum()
    me = Ro[:, 13].mean() * 2.5 * len(fish) * 10.0 * 1.0e-6 / 3600.0
check(abs(mo / me - 1.0) < 0.03, "the oxygen of the fish for REEF3D: %.4g kg/s in the file, %.4g from MO2 x 2.5 kg x 20 x 10 fish" % (mo, me))

# 9. hypoxia (patch 0047): the scope the fish has left below o2_lim (o2_cap), its fatigue; the oxygen of a REEF3D field
# (an npz with C) read at each fish; the school moves to the better water
P = ph.Physiology(4, 1.0, vary=False)
cap = P.o2_cap(np.array([0.9, 0.55, 0.35, 0.2]))
rs = P.p["r_s"]
check(np.allclose(cap, [1.0, rs + 0.5 * (1.0 - rs), rs, rs * 0.2 / 0.35]),
      "the scope in hypoxia: %.3f / %.3f / %.3f / %.3f of MMR at 90 / 55 / 35 / 20 %% saturation" % tuple(cap))
P = ph.Physiology(2, 1.0, vary=False)
Uh = np.array([1.0, 1.0]) * float(P.u_aerobic()[0]) * 0.8
for _ in range(600):
    sth = P.step(Uh, 1.0, np.array([1.0, 0.45]))
check(P.D[0] == 0.0 and P.D[1] > 0.0 and sth["MO2"][1] < sth["MO2"][0],
      "at 0.8 U_a: no debt at 100 %%, a debt at 45 %% (F %.2f; MO2 %.0f against %.0f mg/kg/h)" % (sth["F"][1], sth["MO2"][1], sth["MO2"][0]))
with tempfile.TemporaryDirectory() as d:
    xs, ys, zs = np.linspace(0, 20, 41), np.linspace(0, 16, 33), np.linspace(0, 7, 15)
    Zg = np.meshgrid(zs, ys, xs, indexing="ij")[0]
    Ug = np.zeros(Zg.shape + (3,), np.float32); Ug[..., 0] = 0.05
    np.savez(os.path.join(d, "f.npz"), xs=xs, ys=ys, zs=zs, U=Ug, C=(0.2 + 0.1 * Zg).astype(np.float32))
    o2 = {}
    for av in (0.0, 2.0):
        c = dict(base, T=180.0, flow={"type": "npz", "file": os.path.join(d, "f.npz")}, hypoxia={"avoid": av})
        fish, rows = f3.run(c)
        Rh = np.array(rows)
        o2[av] = Rh[Rh[:, 0] > 90.0][:, 16].mean()
    err = np.abs(Rh[:, 16] - (0.2 + 0.1 * Rh[:, 4])).max()
    wm = f3.welfare_metrics(rows)
check(err < 2e-3 and "below60" in wm, "the oxygen at the fish from the npz field: within %.1e of 0.2 + 0.1 z; time below 60 %%: %.2f"
      % (err, wm["below60"]))
check(o2[2.0] > o2[0.0] + 0.1, "the school moves to the better water: %.0f %% at the fish against %.0f %% without avoiding"
      % (100 * o2[2.0], 100 * o2[0.0]))

# 10. a series of REEF3D fields for the agents (patch 0049): the velocity and the oxygen linear in time between the
# outputs and held beyond them, t0 the time of the series at the agents' t = 0
with tempfile.TemporaryDirectory() as d:
    xs, ys, zs = np.linspace(0, 20, 11), np.linspace(0, 16, 9), np.linspace(0, 7, 8)
    nn = (len(zs), len(ys), len(xs))
    Us = np.zeros((3,) + nn + (3,), np.float32); Us[0, ..., 0] = 0.1; Us[1, ..., 0] = 0.3; Us[2, ..., 0] = -0.1
    Cs = np.stack([np.full(nn, 1.0), np.full(nn, 0.5), np.full(nn, 0.9)]).astype(np.float32)
    np.savez(os.path.join(d, "s.npz"), xs=xs, ys=ys, zs=zs, U=Us, C=Cs, t=np.array([100.0, 200.0, 300.0]))
    fl = f3.NpzFlow3(os.path.join(d, "s.npz"), 1.0, 100.0)
    got = []
    for tq in (0.0, 50.0, 150.0, 400.0):
        fl.set_time(tq)
        got.append((float(fl(tq, np.array([5.0]), np.array([5.0]), np.array([3.0]))[0][0]), float(fl.oxygen(5.0, 5.0, 3.0)[0])))
check(np.allclose(got, [(0.1, 1.0), (0.2, 0.75), (0.1, 0.7), (-0.1, 0.9)], atol=1e-6),
      "a series of fields: u and O2 at t 0 / 50 / 150 / 400 s: %s (linear between the outputs, a reversal held)" %
      " / ".join("%.2f, %.2f" % g for g in got))

# 11. the oxygen of moving fish in time blocks (patch 0053, "oxygen_every"): a block per window at its middle, the time
# of the REEF3D run (the flow's t0 added); the blocks' mean the uptake over the windows; "copies" doubles each block
with tempfile.TemporaryDirectory() as d:
    fp, fo = os.path.join(d, "f.dat"), os.path.join(d, "o.dat")
    c = dict(base, T=60.0, flow={"type": "uniform", "u": [0.1, 0.0, 0.0]},
             forces={"file": fp, "oxygen": fo, "t0": 0.0, "t1": 60.0, "rep": 10.0, "every": 5, "oxygen_every": 20.0,
                     "copies": [[0.0, 18.0]]})
    fish, rows = f3.run(c)
    Ro = np.array(rows)
    tb, mb = [], []
    for line in open(fo):
        if line.startswith("time"):
            tb.append(float(line.split()[1])); mb.append(0.0)
        elif line.strip() and not line.startswith("#"):
            mb[-1] += float(line.split()[3])
    me = [Ro[(Ro[:, 0] > w * 20.0) & (Ro[:, 0] <= (w + 1) * 20.0), 13].mean() * 2.5 * len(fish) * 10.0 * 2 * 1.0e-6 / 3600.0 for w in range(3)]
check(tb == [10.0, 30.0, 50.0] and all(abs(a / b - 1.0) < 0.05 for a, b in zip(mb, me)),
      "the oxygen in time blocks: at %s s, %s kg/s against %s from MO2 (twice: one copy)" %
      (tb, " / ".join("%.4g" % v for v in mb), " / ".join("%.4g" % v for v in me)))

# 12. a series that grows while the fish swim (patch 0054, the flow's "live", for coupled_tide.py): past its last
# output the fish wait until the file reaches their time; their tracks are those with the whole series from the start,
# and "tracks_live" writes them as they are made
import threading, time       # noqa: E402
with tempfile.TemporaryDirectory() as d:
    xs, ys, zs = np.linspace(0, 20, 11), np.linspace(0, 16, 9), np.linspace(0, 7, 8)
    nn = (len(zs), len(ys), len(xs))
    ts = np.array([0.0, 20.0, 40.0, 60.0])
    Us = np.zeros((4,) + nn + (3,), np.float32); Us[..., 0] = np.array([0.05, 0.2, -0.1, 0.1])[:, None, None, None]
    Cs = (np.array([0.9, 0.5, 0.4, 0.8])[:, None, None, None] * np.ones(nn)).astype(np.float32)
    full, part = os.path.join(d, "full.npz"), os.path.join(d, "live.npz")
    np.savez(full, xs=xs, ys=ys, zs=zs, U=Us, C=Cs, t=ts)
    np.savez(part, xs=xs, ys=ys, zs=zs, U=Us[:2], C=Cs[:2], t=ts[:2])
    c = dict(base, T=60.0, hypoxia={"avoid": 2.0})
    _, rows_a = f3.run(dict(c, flow={"type": "npz", "file": full}))

    def grow():
        time.sleep(1.5)
        tmp = os.path.join(d, "tmp.npz")
        np.savez(tmp, xs=xs, ys=ys, zs=zs, U=Us, C=Cs, t=ts)
        os.utime(tmp, (time.time() + 5, time.time() + 5))        # a new modification time whatever the clock's resolution
        os.replace(tmp, part)
    th = threading.Thread(target=grow); th.start()
    tl = os.path.join(d, "live.csv")
    w0 = time.time()
    _, rows_b = f3.run(dict(c, flow={"type": "npz", "file": part, "live": {"poll": 0.1}}, tracks_live=tl))
    waited = time.time() - w0
    th.join()
    lines = open(tl).read().splitlines() if os.path.exists(tl) else ["(no live tracks)"]
check(rows_a == rows_b and lines[0] == f3.track_header(rows_a[0]).strip() and lines[1:] == [f3.track_line(r).strip() for r in rows_a],
      "a series that grows while the fish swim: the same %d tracks as with the whole series (waited %.1f s), written live" %
      (len(rows_b), waited))

# 13. the level of the oxygen uptake by size and temperature (patch 0057, physiology.mmr, "mmr_model"): "size" through the
# measurements of post-smolts (511 at 0.3 kg, 13 C) and big salmon (404 at 4 kg, 9 C), held beyond them; "gs" the
# SMR of Groettum & Sigholt (1998) over r_s; "fixed" 520. The agents with W and T take MO2 in proportion to MMR, and
# their fatigue (in units of MMR) does not change
mm = {m: float(ph.mmr(2500, 12, m)) for m in ("size", "gs", "fixed")}
anchors = (float(ph.mmr(300, 13)), float(ph.mmr(4000, 9)), float(ph.mmr(100, 13)), float(ph.mmr(8000, 9)))
gs0 = 61.6 * 2.5 ** -0.33 * 1.03 ** 12 / 0.25
runs = {}
for m in ("fixed", "size", "gs"):
    c = dict(base, T=60.0, flow={"type": "uniform", "u": [0.05, 0.0, 0.0]}, physiology={"W": 2500, "T": 12, "mmr_model": m})
    _, rows = f3.run(c)
    Rm = np.array(rows)
    runs[m] = (Rm[:, 13].mean(), Rm[:, 12].max())
check(abs(anchors[0] - 511.0) < 1e-9 and abs(anchors[1] - 404.0) < 1e-9 and anchors[2] == anchors[0] and anchors[3] == anchors[1]
      and abs(mm["gs"] - gs0) < 1e-9 and mm["fixed"] == 520.0 and 380.0 < mm["size"] < 450.0
      and all(abs(runs[m][0] / runs["fixed"][0] - mm[m] / 520.0) < 1e-9 for m in mm) and all(runs[m][1] == runs["fixed"][1] for m in mm),
      "MMR by size: %.0f / %.0f at the anchors, 2.5 kg at 12 C size %.0f, gs %.0f, fixed %.0f; the agents' MO2 %s, fatigue the same"
      % (anchors[0], anchors[1], mm["size"], mm["gs"], mm["fixed"], " / ".join("%.0f" % runs[m][0] for m in ("size", "gs", "fixed"))))

# 14. by temperature (patch 0067): the limits of the oxygen (Remen et al. 2016), the uptake of a swimming salmon (Morin et
# al. 2026), saturated sea water (Garcia & Gordon 1992: 6.315 ml/l at 10 C and S 35), and the agents with "o2_limits"
lims = [ph.o2_limits(T) for T in (2, 7, 11, 15, 19, 25)]
c = dict(base, T=20.0, flow={"type": "uniform", "u": [0.05, 0.0, 0.0]})
seen = {}
keep = ph.Physiology.__init__


def spy(self, *a, **k):
    keep(self, *a, **k)
    seen["p"] = dict(self.p)


f3.phy.Physiology.__init__ = spy
f3.run(dict(c, physiology={"W": 2500, "T": 11, "o2_limits": "T"})); by_T = dict(seen["p"])
f3.run(dict(c, physiology={"W": 2500, "T": 11})); plain = dict(seen["p"])
f3.phy.Physiology.__init__ = keep
check([round(float(l[1]), 6) for l in lims] == [0.42, 0.42, 0.53, 0.66, 0.76, 0.76] and lims[1][0] == 0.24 and lims[4][0] == 0.40
      and all(lo < hi for lo, hi in lims) and abs(float(ph.o2_sat(10.0, 35.0)) / 1.42903 - 6.315) < 5e-4
      and abs(float(ph.mo2_cage(1000.0, 0.0, 0.0)) - 79.7) < 1e-9 and abs(float(ph.mo2_cage(4000.0, 9.0, 0.0)) - 94.6) < 3.4
      and by_T["o2_lim"] == 0.53 and abs(by_T["o2_crit"] - (0.24 + 0.16 / 3)) < 1e-12 and (plain["o2_lim"], plain["o2_crit"]) == (0.75, 0.35),
      "by temperature: feed intake falls below %.0f %% at 7 C, %.0f %% at 19 C; saturated sea water %.3f ml/l at 10 C, S 35; a "
      "resting 4 kg salmon at 9 C %.0f mg/kg/h (measured 94.6 +- 3.4); the agents take the limits of their temperature"
      % (100 * lims[1][1], 100 * lims[4][1], float(ph.o2_sat(10.0, 35.0)) / 1.42903, float(ph.mo2_cage(4000.0, 9.0, 0.0))))

# 15. the oxygen in a cage (cage_oxygen.py): at the slowest current it gives, the mean of the cage is at the limit; the slowest
# current goes with density, uptake and diameter; each row is poorer than the one upstream of it, up to the fourth
import cage_oxygen as co       # noqa: E402
cs = float(ph.o2_sat(14.0, 33.0)); ok = True
for row in range(1, len(co.G) + 1):
    u0 = co.u_min(0.6, 0.9, 15.0, 170.0, 50.0, cs, row)
    ok = ok and abs(co.oxygen(0.9, co.severity(15.0, 170.0, 50.0, u0, cs), row)[0] - 0.6) < 1e-12
    ok = ok and abs(co.u_min(0.6, 0.9, 30.0, 170.0, 25.0, cs, row) - u0) < 1e-15
    m = np.mean(co.G[row - 1][1]) / co.G[row - 1][0]
    ok = ok and abs(m - 1.0) < 0.02 and np.all(np.diff(co.G[row - 1][1]) > 0.0)
gm = [g[0] for g in co.G]
u1 = co.u_min(0.6, 0.9, 15.0, 170.0, 50.0, cs, 1)
check(ok and all(b > a for a, b in zip(gm[:4], gm[1:4])) and co.u_min(0.6, 0.55, 15.0, 170.0, 50.0, cs) == float("inf"),
      "the oxygen in a cage: 15 kg/m3 in 50 m at 14 C, inflow 90 %%: the mean stays over 60 %% above %.1f cm/s in the first "
      "row, %.1f in the fourth" % (100 * u1, 100 * co.u_min(0.6, 0.9, 15.0, 170.0, 50.0, cs, 4)))

# 16. big salmon and the uptake below U_crit (patch 0068): the push-cage of Hvas et al. (2017b), 3.4 kg, the current raised by
# 15 cm/s every 17 min up to 125 cm/s: 1-2 % fatigued; the uptake against swim-tunnel measurements (60.1 and 81.4 % of
# MMR at 60 and 80 % U_crit, Hvas & Oppedal 2017; the fit of Morin et al. 2026 at a cage's speeds); the settings of before
def push(uc, n=2000):
    P = ph.Physiology(n, uc, seed=1); ex = np.zeros(n, bool)
    for u in (0.2, 0.35, 0.5, 0.65, 0.8, 0.95, 1.1, 1.25):
        for _ in range(510):
            ex |= P.step(np.full(n, u), 2.0)["exhausted"]
    return float(ex.mean())


pn, po = push(float(ph.ucrit(3400, 13))), push(float(ph.ucrit(3400, 13, big=False)))
P = ph.Physiology(1, 1.0, vary=False); e = [float(P.uptake(np.array([u]))[0]) for u in (0.0, 0.6, 0.8, 1.0, 1.3)]
rel = []
for W, L_, T in ((2500, 0.60, 12), (3400, 0.635, 13), (4000, 0.67, 15)):
    P = ph.Physiology(1, float(ph.ucrit(W, T)), vary=False)
    rel += [float(ph.mmr(W, T)) * float(P.uptake(np.array([b * L_]))[0]) / float(ph.mo2_cage(W, T, b)) for b in (0.3, 0.5, 0.8)]
P = ph.Physiology(5, 1.0, vary=False, u_mmr=ph.DEFAULT["u_a"]); Us = np.array([0.0, 0.3, 0.6, 0.9, 1.2]); same = True
for k in range(400):
    D0 = P.D.copy(); m = P.demand(Us); st = P.step(Us, 1.0)
    old = np.where(m > 1.0, 1.0, m + np.clip(1.0 - m, 0.0, None) * np.minimum(D0 / P.p["tau_r"], 1.0)) * P.p["MMR"]
    same = same and np.allclose(st["MO2"], old, rtol=1e-12)
check(0.005 < pn < 0.04 and po > 0.8, "the push-cage: %.1f %% of the 3.4 kg salmon exhausted at 125 cm/s (observed 1-2 %%), %.0f %% with the "
      "U_crit of before" % (100 * pn, 100 * po))
check(e[0] == 0.25 and abs(e[1] - 0.601) < 0.06 and abs(e[2] - 0.814) < 0.06 and e[3] == 1.0 and e[4] == 1.0 and max(abs(r - 1.0) for r in rel) < 0.15
      and same, "the uptake: %.2f and %.2f of MMR at 60 and 80 %% U_crit (measured 0.60, 0.81); big salmon at 0.3-0.8 body lengths/s "
      "%.2f-%.2f of the fit of Morin et al.; with u_mmr = u_a that of before" % (e[1], e[2], min(rel), max(rel)))

print("%d passed, %d failed" % (npass, nfail))
sys.exit(1 if nfail else 0)
