#!/usr/bin/env python3
# External brain for a deforming 6DOF body of REEF3D::CFD (X 191 id port, with X 193 and X 192).
#
#   python3 brain_server.py --port 5555 [--policy rules|own|file.py] [--log brain_log.csv]
#
# REEF3D (rank 0) connects to 127.0.0.1:port and sends one line of JSON per decision (once per half
# tail beat); the server answers with one line of JSON:
#
#   hello  {"hello":1,"body":0,"L":..,"f0":..,"rho":..,"U_des":..,"b_max":..,"D":..,"th_esc":..,"t_start":..,"twoD":1,"s0":..,"k_turn":..,"tau_u":..,"tau_d":..,"n_u":..,"n_d":..,"s_sd":..,"tau_c":..,"kappa":..,"C_d":..,"c_th":..,"flee_lo":..,"flee_hi":..}
#          -> {"ok":1,"policy":"rules"}
#   senses {"t":..,"f":..,"a":..,"b":..,            the time of the decision, the gait now
#           "pos":[x,y,z],"axis":[..],"lat":[..],   the CoG, the mean body axis and lateral axis in the plane
#                                                   of the undulation (unit vectors, since the last decision)
#           "U":..,"stride":..,                     the mean speed along the axis over the ground [m/s], the stride s of the own brain [L]
#           "target":[x,y,z],                       the target (X 192), if any
#           "rays":[..],"ray_angles":[..],          vision: distances [m] at the angles to the axis [rad]
#           "ll_p":[..],"ll_s":[..],"ll_side":[..], lateral line: mean pressure, s/L, side of each probe
#           "ll_ua":[..],                           ... the mean flow along the axis relative to the hull at each probe (B1)
#           "c_p":..,"c_m":..,                      the nostrils (X 212): the scent on both sides (+: the lateral axis)
#           "a_lo":..,"a_hi":..,"sound_dir":[..],   the ear (W 60): the largest particle acceleration [m/s2] below 20 Hz
#                                                   and in 20-380 Hz since the last decision, the direction of the sound
#           "own":{"f","a","b","ts","mode","second","t2","f2","a2","b2","ts2"}}   the decision of the own brain
#          -> {"f":..,"a":..,"b":..,"ts":..}       the gait targets from now: frequency [Hz], amplitude
#                                                   factor, curvature bias, settling time [s] (0: half a beat)
#             optional "t2","f2","a2","b2","ts2":  a second target at time t2 (e.g. the end of a C-start)
#             optional "next":                     seconds to the next decision (default min(0.5/f, 0.5/f0))
#   bye    {"bye":1}
#
# Policies: "own" answers the decision of the own brain (a test of the link: the run is the run of X 193);
# "rules" is the rule brain of REEF3D (6DOF_brain.cpp) in Python, to start from (the same decisions; the escape is a
# reflex of REEF3D every time step, patch 0036, and never comes here); a file defines
# decide(senses, state, params) -> dict (state: a dict kept between the decisions of the body).
#
# Architect: Hans Bihs
import argparse, json, math, socketserver, sys, threading, importlib.util

LOCK = threading.Lock()


# the constants of the rule brain (6DOF_brain.cpp); times in tail beats T = 1/f0, speeds in L f0 (patch 0035)
TAU, KTURN, SLOW, ARRIVE, FRONT = 1.5, 1.3, 1.5, 0.25, 0.35
TAUU, S0, TFLOOR, PSIFLOOR, REAFF, BURST, TAUC0 = 0.8, 0.5, 2.5, 1.0, 0.5, 0.5, 2.0
CKNOWN, CDRIFT, BRAKE, NKNOWN = 0.2, 0.1, 2.5, 3
UESC = 0.3                     # an escape: the pressures in units of q at this speed at least [L f0]
C0, NOISE, CWALK, SWALK = 0.3, 0.07, 2.5e-3, 1.0e-4   # the filter: prior spread, noise [L f0], random walks
TDEC, TT, REFR = 0.5, 1.0, 2.0                          # decisions at most TDEC apart, target velocity over TT, escape refractory [T]
CSTART = (0.08, 0.15, 0.2, 0.4)                         # the C-start: bend in, held, release, next decision [T]
# B1 (patch 0039): the speed through the water from the head probes (s/L < SNOUT) of the lateral line: their noise, the
# noise across the axis (the slip), the error of the model of the speed for the stride, the slip's prior and random walk
SNOUT, PNOISE, SLIP, SMODEL, BETA0, BWALK = 0.1, 0.03, 0.06, 0.1, 0.2, 1.0e-3
FLEE = (1.5, 4.0)                                        # the flight from a sound: its speed [f0 s L], on after the last sound for [T]
SCENT = (5.0, 1.0472, 0.05)                              # smell: the turn towards the stronger nostril [rad], at most [rad]; a current it reads as one [L f0]
CAST = (1.0, 0.75, 0.3, 2.0)                             # the cast: starts after [T], its width and growth [L], the fall back [U_des], no turn at an obstacle within [T] of the last


def glide_speed(u0, dt, g, drag, L):
    """the glide: exponential with the coasting time g, or the drag law dU/dt = -g U|U|/L (X 209, patch 0041)"""
    return u0 / (1.0 + g * u0 * dt / L) if drag else u0 * math.exp(-dt / g)


def glide_learn(u0, u1, dt, drag, L, tf, g0):
    """the g that takes u0 to u1 in dt: the coasting time within 0.5-30 T, the drag coefficient within 0.1-10 g0"""
    if not drag:
        return min(30.0 * tf, max(0.5 * tf, dt / math.log(u0 / u1)))
    return min(10.0 * g0, max(0.1 * g0, L * (1.0 / u1 - 1.0 / u0) / dt))


def glide_dist(u0, u1, g, drag, L):
    """the distance of the glide from u0 to u1"""
    if u0 <= u1:
        return 0.0
    return L / g * math.log(u0 / u1) if drag else (u0 - u1) * g


def glide_reach(u0, umin, g, L):
    """the coasting distance with the drag law: to rest, the drag turning linear below umin"""
    return L / g * math.log(1.0 + u0 / umin) if u0 > 0.0 else 0.0


def _kf_walk(st, dt):
    """The random walks over an interval with the probes (B1: also the slip; sixdof_brain::kf_walk)."""
    P = st["kP"]
    ssd, f0, uf = st.get("ssd", 0.0), st["f0"], st["uf"]
    P[0][0] += SWALK * f0 * dt * ssd * ssd / 0.09 if ssd > 0.0 else SWALK * f0 * dt
    P[1][1] += CWALK * uf * uf * f0 * dt
    P[2][2] += CWALK * uf * uf * f0 * dt
    P[3][3] += BWALK * f0 * dt


def _kf_row(st, H, y, R):
    """One scalar measurement of [s, c_p0, c_p1, beta] (sixdof_brain::kf_row)."""
    x, P = st["kx"], st["kP"]
    Ph = [P[i][0] * H[0] + P[i][1] * H[1] + P[i][2] * H[2] + P[i][3] * H[3] for i in range(4)]
    S = H[0] * Ph[0] + H[1] * Ph[1] + H[2] * Ph[2] + H[3] * Ph[3] + R
    K = [Ph[i] / S for i in range(4)]
    e = y - (H[0] * x[0] + H[1] * x[1] + H[2] * x[2] + H[3] * x[3])
    for i in range(4):
        x[i] += K[i] * e
    for i in range(4):
        for j in range(4):
            P[i][j] -= K[i] * Ph[j]


def _kf_update(st, H, y, R, dt):
    """The Kalman filter on [s, c_p0, c_p1] (sixdof_brain::kf_update)."""
    x, P = st["kx"], st["kP"]
    ssd, f0, uf = st.get("ssd", 0.0), st["f0"], st["uf"]
    P[0][0] += SWALK * f0 * dt * ssd * ssd / 0.09 if ssd > 0.0 else SWALK * f0 * dt
    P[1][1] += CWALK * uf * uf * f0 * dt
    P[2][2] += CWALK * uf * uf * f0 * dt
    for m in range(2):
        Ph = [P[i][0] * H[m][0] + P[i][1] * H[m][1] + P[i][2] * H[m][2] for i in range(3)]
        S = H[m][0] * Ph[0] + H[m][1] * Ph[1] + H[m][2] * Ph[2] + R
        K = [Ph[i] / S for i in range(3)]
        e = y[m] - (H[m][0] * x[0] + H[m][1] * x[1] + H[m][2] * x[2])
        for i in range(3):
            x[i] += K[i] * e
        for i in range(3):
            for j in range(3):
                P[i][j] -= K[i] * Ph[j]
    x[0] = min(1.6 * st["s0"], max(0.5 * st["s0"], x[0]))


def scent_goal(sv, st, pr, t, s, ex, el, cur, p0, p1, has_t, cp, cm):
    """Up the scent and casting for it (sixdof_brain::scent_goal, X 212): the wanted velocity over the ground and the
    mode, 8 or 9; -1: not smelled yet, the target goes on."""
    L, f0 = pr["L"], pr["f0"]
    tf, uf, c = 1.0 / f0, L * f0, sv["pos"]
    cth = pr["c_th"]
    U = pr["U_des"] if pr["U_des"] > 0.0 else f0 * s * L
    ca = math.sqrt(cur[p0] ** 2 + cur[p1] ** 2)
    flows = ca > SCENT[2] * uf
    u, n = [0.0] * 3, [0.0] * 3
    u[p0] = -cur[p0] / ca if flows else ex[p0]
    u[p1] = -cur[p1] / ca if flows else ex[p1]
    sg = 1.0 if ex[p0] * el[p1] - ex[p1] * el[p0] >= 0.0 else -1.0
    n[p0], n[p1] = -sg * u[p1], sg * u[p0]
    sm = st.setdefault("smell", {"t": -1.0e30, "side": 1.0, "cside": 0.0, "tflip": -1.0e30, "n": 0, "lost": [0.0] * 3, "v": [0.0] * 3})
    if 0.5 * (cp + cm) > cth:
        d = (cp - cm) / (cp + cm) * (el[p0] * n[p0] + el[p1] * n[p1])
        th = max(-SCENT[1], min(SCENT[1], SCENT[0] * d))
        if abs(d) > 0.01:
            sm["side"] = 1.0 if d > 0.0 else -1.0
        vw = [U * (math.cos(th) * u[k] + math.sin(th) * n[k]) for k in range(3)]
        sm["v"], sm["t"], sm["n"], sm["lost"] = vw, t, 0, list(c)
        return vw, 8
    never = sm["t"] < -1.0e29
    if never and has_t:
        return None, -1
    if not never and t < sm["t"] + CAST[0] * tf:
        return sm["v"], 8
    if sm["n"] == 0:
        sm["n"], sm["cside"], sm["lost"], sm["tflip"] = 1, sm["side"], list(c), t
    y = (c[p0] - sm["lost"][p0]) * n[p0] + (c[p1] - sm["lost"][p1]) * n[p1]
    if sm["cside"] * y > CAST[1] * sm["n"] * L or (st.get("thr", 0.0) > 0.2 and t > sm["tflip"] + CAST[3] * tf
                                                   and sm["cside"] * (ex[p0] * n[p0] + ex[p1] * n[p1]) > 0.0):
        sm["cside"], sm["n"], sm["tflip"] = -sm["cside"], sm["n"] + 1, t
    vw = [U * sm["cside"] * n[k] for k in range(3)]
    if sm["n"] >= 3 and not never:
        vw = [vw[k] - CAST[2] * U * u[k] for k in range(3)]
    return vw, 9


def rules(sv, st, pr):
    """The rule brain of REEF3D (sixdof_brain::decide after the senses), with its own state: the estimate of
    the stride and the current from the gait and the track, the velocity through the water for the target."""
    L, f0, rho = pr["L"], pr["f0"], pr["rho"]
    tf, uf = 1.0 / f0, L * f0                   # the units of the constants: T = 1/f0, L f0
    cdg = max(0.0, pr.get("C_d", 0.0) or 0.0)     # the drag law of the glide (X 209, patch 0041; 0: exponential)
    Udes, bmax, Dvis, the = pr["U_des"], (pr["b_max"] if pr["b_max"] > 0 else 1.0), pr["D"], pr["th_esc"]
    s0 = pr.get("s0", 0.0) or S0                 # X 200: the prior of the stride and the turn rate of the bias
    kturn = pr.get("k_turn", 0.0) or KTURN
    tauu = pr.get("tau_u", 0.0) or TAUU / f0    # X 201: how fast the speed follows a faster and a slower gait
    taud = pr.get("tau_d", 0.0) or TAUU / f0
    nu = max(0.0, pr.get("n_u", 0.0) or 0.0)     # X 202: the speed follows the gait in tail beats (replaces X 201)
    nd = (pr.get("n_d", 0.0) or 0.0) or nu
    ssd = max(0.0, pr.get("s_sd", 0.0) or 0.0)    # X 203: the spread of the stride about s0 (0: 0.3)
    t, f, a, b = sv["t"], sv["f"], sv["a"], sv["b"]
    ex, el, c = sv["axis"], sv["lat"], sv["pos"]
    nrm = 1 if pr["twoD"] else 2
    p0, p1 = 0, (2 if nrm == 1 else 1)
    fmx = 2.0 * f0

    # 1. the speed of the gait since the last decision; the estimate of the stride and the current
    if "kx" not in st:
        st["kx"], st["s0"] = [s0, 0.0, 0.0, 0.0], s0
        st["kP"] = [[(ssd * ssd * s0 * s0 if ssd > 0.0 else 0.09 * s0 * s0), 0.0, 0.0, 0.0], [0.0, (C0 * uf) * (C0 * uf), 0.0, 0.0],
                    [0.0, 0.0, (C0 * uf) * (C0 * uf), 0.0], [0.0, 0.0, 0.0, 0.0]]
        st["ssd"], st["f0"], st["uf"] = ssd, f0, uf
        st["ug"], st["tdec"], st["pdec"], st["bdec"], st["Tprev"], st["vT"] = -1.0, t, list(c), b, None, [0.0, 0.0, 0.0]
        st["adec"] = a
        st["tauc"] = pr.get("tau_c", 0.0) or TAUC0 / f0     # X 204: the prior of the coasting time
        st["tstart"] = st["tauc"]                           # ... and of the decay of the water passing at the start
        if cdg > 0.0:
            st["tauc"] = cdg                                # X 209: the constant of the glide is the drag coefficient
        st["refr"] = max(st.get("refr", -1.0), t + 1.0 / f0)   # no escape in the first tail beat (the start-up)
        st["E0"] = 0.0
        tstart = st["tstart"] if cdg > 0.0 else st["tauc"]
        if nu > 0.0:
            # X 202: the body at rest over the ground at t = 0; the speed of the gait from rest over the ramp, the
            # water that passed the body at rest decaying with the coasting time (sixdof_brain::decide)
            n = max(1, int(math.ceil(t / (0.01 * tf)))); h = t / n; u = 0.0
            for i in range(n):
                u += h * f0 / nu * (f0 * L * min(1.0, (i + 0.5) * h / max(t, 1.0e-9)) - u)
            st["ug"], st["E0"] = u, math.exp(-t / tstart)
    # the decay time of the water that passed the body at the start: the coasting time, or with X 209 the prior of X 204
    tstart = st["tstart"] if cdg > 0.0 else st["tauc"]
    dt = t - st["tdec"]
    # B1: the speed through the water along the axis from the head probes (the flow along the axis relative to the hull,
    # the mean over the interval), kappa (X 208, 1; 0: not used); with it the slip beta as a fourth state
    kap = pr.get("kappa", 1.0)
    kap = 1.0 if kap is None else kap
    lua, lsl = sv.get("ll_ua", []), sv.get("ll_s", [])
    hw = [-lua[k] for k in range(len(lua)) if k < len(lsl) and lsl[k] < SNOUT] if (kap > 0.0 and lua and len(lua) == len(lsl)) else []
    hasw = len(hw) > 0
    wa = sum(hw) / (len(hw) * kap) if hasw else 0.0
    if hasw and not st.get("wset", False):
        st["kx"][3] = 0.0
        for i in range(4):
            st["kP"][i][3] = st["kP"][3][i] = 0.0
        st["kP"][3][3] = BETA0 * BETA0
        st["wset"] = True
    if dt > 0.0:
        y = [(c[p0] - st["pdec"][p0]) / dt, (c[p1] - st["pdec"][p1]) / dt]
        ya = y[0] * ex[p0] + y[1] * ex[p1]
        yl = y[0] * el[p0] + y[1] * el[p1]
        if st["ug"] < 0.0:
            # the first interval: the speed of the gait from the track (no current assumed), no update; with the probes
            # from them
            st["ug"] = min(f * a * L, max(0.0, wa if hasw else ya) / st["kx"][0])
        elif hasw and min(a, st["adec"]) < 0.95:
            # gliding with the probes: the speed of the gait from them; the current along the axis from the track less
            # the speed through the water while the body is straight
            E0 = st.get("E0", 0.0)
            st["E0"] = E0 * math.exp(-dt / tstart)
            u0 = st["ug"] * st["kx"][0]
            straight = max(abs(b), abs(st["bdec"])) < 0.05
            if straight:
                _kf_walk(st, dt)
                _kf_row(st, [0.0, ex[p0], ex[p1], 0.0], ya - wa, (NOISE * uf) ** 2 + (PNOISE * uf) ** 2)
            st["ug"] = max(0.0, wa) / st["kx"][0]
            cm = math.sqrt(st["kx"][1] ** 2 + st["kx"][2] ** 2)
            if max(a, st["adec"]) < 0.05 and straight and wa > 3.0 * cm + 0.05 * uf and wa < u0:
                tm = glide_learn(u0, wa, dt, True, L, tf, cdg) if cdg > 0.0 else min(30.0 * tf, max(0.5 * tf, dt / math.log(u0 / wa)))
                st["tauc"] = 0.7 * st["tauc"] + 0.3 * tm
        elif min(a, st["adec"]) < 0.95:
            # gliding: no update of the estimate, the speed of the gait from the track
            E0 = st.get("E0", 0.0)
            Em = E0 * tstart / dt * (1.0 - math.exp(-dt / tstart)) if E0 > 0.0 else 0.0
            st["E0"] = E0 * math.exp(-dt / tstart)
            uw = (y[0] - (1.0 - Em) * st["kx"][1]) * ex[p0] + (y[1] - (1.0 - Em) * st["kx"][2]) * ex[p1]
            u0 = st["ug"] * st["kx"][0]
            # a coasting body does not move backwards through the water: drifting back faster than the current
            # read allows (straight, no brake, the tail still), the current along the axis is at least that drift
            if uw < 0.0 and max(a, st["adec"]) < 0.05 and max(abs(b), abs(st["bdec"])) < 0.05:
                st["kx"][1] += uw * ex[p0]
                st["kx"][2] += uw * ex[p1]
                uw = 0.0
            st["ug"] = max(0.0, uw) / st["kx"][0]
            # the coasting time from the slowing down of the glide (both decisions gliding)
            cm = math.sqrt(st["kx"][1] ** 2 + st["kx"][2] ** 2)
            if max(a, st["adec"]) < 0.05 and max(abs(b), abs(st["bdec"])) < 0.05 and uw > 3.0 * cm + 0.05 * uf and uw < u0:
                tm = glide_learn(u0, uw, dt, True, L, tf, cdg) if cdg > 0.0 else min(30.0 * tf, max(0.5 * tf, dt / math.log(u0 / uw)))
                st["tauc"] = 0.7 * st["tauc"] + 0.3 * tm
        else:
            fal = f * a * L
            if nu > 0.0:                                           # n_u, n_d tail beats of the gait (X 202)
                tu = (nu if fal >= st["ug"] else nd) / max(f, 0.1 * f0)
            else:
                tu = tauu if fal >= st["ug"] else taud             # up with tau_u, down with tau_d (X 201)
            e = math.exp(-dt / tu)
            ug1 = fal + (st["ug"] - fal) * e
            ugm = fal + (st["ug"] - fal) * (tu / dt) * (1.0 - e)
            st["ug"] = ug1
            bm = 0.5 * (b + st["bdec"])
            R = (NOISE * uf) * (NOISE * uf) * (1.0 + 4.0 * bm * bm)
            E0 = st.get("E0", 0.0)                                 # the water that passed the body at the start
            Em = E0 * tstart / dt * (1.0 - math.exp(-dt / tstart)) if E0 > 0.0 else 0.0
            st["E0"] = E0 * math.exp(-dt / tstart)
            H = [[ugm * ex[p0], 1.0 - Em * ex[p0] * ex[p0], -Em * ex[p1] * ex[p0]],
                 [ugm * ex[p1], -Em * ex[p0] * ex[p1], 1.0 - Em * ex[p1] * ex[p1]]]
            if not hasw:
                _kf_update(st, H, y, R, dt)
            else:
                # the current along the axis from the track less w_a, across it c.el + beta w_a, the stride from w_a
                _kf_walk(st, dt)
                Rp = (PNOISE * uf) ** 2
                _kf_row(st, [0.0, ex[p0], ex[p1], 0.0], ya - wa, R + Rp)
                _kf_row(st, [0.0, el[p0], el[p1], wa], yl, R + (SLIP * uf) ** 2)
                _kf_row(st, [ugm, -Em * ex[p0], -Em * ex[p1], 0.0], wa, Rp + (SMODEL * wa) ** 2)
                st["kx"][0] = min(1.6 * st["s0"], max(0.5 * st["s0"], st["kx"][0]))
            st["nkf"] = st.get("nkf", 0) + 1
    s = st["kx"][0]
    cur = [0.0, 0.0, 0.0]
    cur[p0], cur[p1] = st["kx"][1], st["kx"][2]
    Uw = max(sv["U"] if st["ug"] < 0.0 else st["ug"] * s, 0.1 * uf)
    q = 0.5 * rho * Uw * Uw

    # 2. the target: the wanted velocity over the ground, the velocity through the water that gives it
    has_t = "target" in sv
    T = sv["target"] if has_t else c
    r = [T[k] - c[k] for k in range(3)]
    r[nrm] = 0.0
    dist = math.sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) if has_t else 0.0
    if has_t and st["Tprev"] is not None and dt > 0.0:
        al = min(1.0, dt / (TT * tf))
        st["vT"] = [(1.0 - al) * st["vT"][k] + al * (T[k] - st["Tprev"][k]) / dt for k in range(3)]
    st["Tprev"] = list(T) if has_t else None
    vw = [0.0, 0.0, 0.0]
    if has_t:
        sp = (Udes if Udes > 0.0 else f0 * s * L) * min(1.0, dist / (SLOW * L))
        if dist > SLOW * L:
            ca = (r[0] * ex[0] + r[1] * ex[1] + r[2] * ex[2]) / dist
            if ca > 0.0:
                sp = sp / max(ca, 0.5)
        vw = [st["vT"][k] + (sp * r[k] / dist if dist > 1.0e-9 else 0.0) for k in range(3)]
    # the goals that come before the target: the scent (with a nose, pr["c_th"] > 0, X 212: sv["c_p"], sv["c_m"]), the
    # flight from a sound (with an ear, pr["flee_lo"], pr["flee_hi"], W 60: sv["a_lo"], sv["a_hi"], sv["sound_dir"])
    goal, gmode = has_t, -1
    if pr.get("c_th", 0.0) > 0.0:
        v_, gmode = scent_goal(sv, st, pr, t, s, ex, el, cur, p0, p1, has_t, sv.get("c_p", 0.0), sv.get("c_m", 0.0))
        if gmode >= 0:
            vw, goal = v_, True
    if "a_lo" in sv:
        hd = list(sv.get("sound_dir", [0.0, 0.0, 0.0]))
        hd[nrm] = 0.0
        hn = math.sqrt(hd[0] ** 2 + hd[1] ** 2 + hd[2] ** 2)
        fl, fh = pr.get("flee_lo", 0.01), pr.get("flee_hi", 0.0)
        if ((fl > 0.0 and sv["a_lo"] > fl) or (fh > 0.0 and sv.get("a_hi", 0.0) > fh)) and hn > 0.0:
            st["fdir"], st["fend"] = [x / hn for x in hd], t + FLEE[1] * tf
        if t < st.get("fend", -1.0e30):
            sp = min(FLEE[0] * f0, fmx) * s * L
            vw, goal, gmode = [sp * x for x in st["fdir"]], True, 7
    w = [vw[k] - cur[k] for k in range(3)]
    w[nrm] = 0.0
    Ureq = math.sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2])
    psi = math.atan2(w[0] * el[0] + w[1] * el[1] + w[2] * el[2], w[0] * ex[0] + w[1] * ex[1] + w[2] * ex[2]) if Ureq > 0.02 * uf else 0.0

    # 3. the frequency from the speed through the water, at least what a turn-around needs; the bias
    ft, bt, mode = max(0.3 * f0, min(fmx, f)), 0.0, 0
    if goal:
        Uturn = min(abs(psi) / (TFLOOR * tf) * L / (abs(kturn) * bmax), fmx * s * L) if abs(psi) > PSIFLOOR else 0.0
        Ucmd = max(Ureq, Uturn)
        ft = max(0.3 * f0, min(fmx, Ucmd / (s * L)))
        bt = (psi / (TAU * tf)) * L / (kturn * Uw)
        mode = gmode if gmode >= 0 else (3 if dist < ARRIVE * L else 0)
    bt = max(-bmax, min(bmax, bt))

    # the lateral line at the head (s/L < 0.35), on q through the water, the signal of the own turn removed
    dpl = phd = 0.0
    lp, ls, lsd = sv.get("ll_p", []), sv.get("ll_s", []), sv.get("ll_side", [])
    if lp:
        dsum = hsum = asum = 0.0
        nd = nh = 0
        for k in range(len(lp)):
            asum += lp[k]
            if ls[k] < FRONT:
                dsum += lsd[k] * lp[k]
                hsum += lp[k]
                nh += 1
                if lsd[k] > 0:
                    nd += 1
        if nd > 0 and nh > 0:
            dpl = (dsum / nd) / q + REAFF * 0.5 * (b + st["bdec"])
            phd = (hsum / nh - asum / len(lp)) / q

    # vision: the closest ray, the side with the longer rays (kept while the threat lasts)
    threat = side = 0.0
    rays, ang = sv.get("rays", []), sv.get("ray_angles", [])
    if rays and Dvis > 0.0 and len(rays) == len(ang):
        D = Dvis * L
        fp = fm = 0.0
        for k in range(len(rays)):
            dk = min(rays[k], D)
            if gmode < 0 or math.cos(ang[k] - psi) > 0.0:     # (not what lies behind the wanted heading of a scent or a flight)
                threat = max(threat, (1.0 - dk / D) * (1.0 - dk / D))
            if ang[k] > 0.0:
                fp += dk
            if ang[k] < 0.0:
                fm += dk
        side = 1.0 if fp > fm else (-1.0 if fm > fp else (-1.0 if psi >= 0.0 else 1.0))
        if threat > 0.0 and st["side"] != 0.0:
            side = st["side"]
        st["side"] = side if threat > 0.0 else 0.0

    # glide (a = 0) in a slow current, nothing seen: early when the coast reaches the target ahead (the
    # current known), or at the target needing less than the slowest swimming speed; braking (mode 6)
    at = 1.0
    Umin = 0.3 * f0 * s * L
    # coasting: the distance it carries the fish (its speed through the water along the axis times the
    # coasting time; with the drag law of X 209, its coefficient learnt, the distance to rest with the drag turning
    # linear below the slowest swimming speed, and that over the speed as the time); the target ahead on the axis
    u0 = max(0.0, st["ug"]) * s
    dstop = glide_reach(u0, Umin, st["tauc"], L) if cdg > 0.0 else u0 * st["tauc"]
    tcoast = (dstop / u0 if u0 > 0.0 else 0.0) if cdg > 0.0 else st["tauc"]
    rx, ry = sum(r[k] * ex[k] for k in range(3)), sum(r[k] * el[k] for k in range(3))
    onaxis = has_t and rx > 0.0 and abs(math.atan2(ry, rx)) < 0.5236
    cm = math.sqrt(cur[p0] * cur[p0] + cur[p1] * cur[p1])
    calm = cm < Umin and math.sqrt(sum(v * v for v in st["vT"])) < Umin
    # an early glide needs the current known and its drift over the coasting time small
    # at the target: the current learnt over NKNOWN updates (a glide stops the estimate)
    cvar = st["kP"][1][1] + st["kP"][2][2] < (CKNOWN * uf) ** 2
    known = cvar and cm * tcoast < CDRIFT * L
    learnt = cvar and st.get("nkf", 0) >= NKNOWN
    if not has_t or gmode >= 0 or threat > 0.0 or not calm:
        st["glide"] = False
    elif st.get("glide", False):
        # beyond BURST when the coast no longer reaches the target ahead; with the target behind it keeps
        # braking (the bent body turns it towards the target) up to twice BURST
        st["glide"] = not (dist > BURST * L and (dist > 2.0 * BURST * L if rx <= 0.0 else dstop < dist - BURST * L))
        if not st["glide"]:
            st["tburst"] = t + 1.0 / f0          # a burst lasts at least one tail beat
    elif t >= st.get("tburst", -1.0):
        st["glide"] = (known and onaxis and dstop >= dist - ARRIVE * L) or (learnt and dist < ARRIVE * L and Ureq < Umin)
    if st["glide"]:
        # the tail still: the slowest frequency, so that the bend is released slowly; braking keeps the
        # frequency of the turn, so that the bend builds quickly
        fturn = ft
        ft, at, bt, mode = 0.3 * f0, 0.0, 0.0, 5
        # braking: the coast would carry the fish past the target, away from it, or past it to the side (the
        # target ahead but off the axis): the body bent, to the side chosen at the start of the braking
        # (bending to and fro would swim); the fish turns towards the target while it coasts
        if BRAKE > 0.0 and ((dstop > dist + ARRIVE * L or (not onaxis and dist > ARRIVE * L)) if rx > 0.0
                            else dist > ARRIVE * L):
            if st.get("bside", 0.0) == 0.0:
                st["bside"] = 1.0 if psi * kturn >= 0.0 else -1.0
            ft, bt, mode = fturn, st["bside"] * BRAKE, 6
        else:
            st["bside"] = 0.0
    else:
        st["bside"] = 0.0

    st["tdec"], st["pdec"], st["bdec"], st["adec"] = t, list(c), bt, at
    st["thr"] = threat
    st["est"] = (s, cur[0], cur[1], cur[2], Uw, st["tauc"])

    # 1. the escape is a reflex of REEF3D (sixdof_brain::reflex, every time step on the head signals of the last
    # 0.1 T, patch 0036): an external brain sees it as the mode 2 of the own brain; here the head signals of the
    # interval only for the log (dpl, phd)

    # 2. avoidance: a turn to the free side, slower; the bias with the sign of the turn rate k
    if threat > 0.0:
        wv = min(1.0, threat / 0.25)
        bt = (1.0 - wv) * bt + wv * side * (1.0 if kturn >= 0.0 else -1.0) * bmax   # the sign of k (0034)
        ft = max(0.3 * f0, ft * (1.0 - 0.3 * wv))
        st["bdec"] = bt
        if wv > 0.2:
            mode = 1

    return {"f": ft, "a": at, "b": bt, "ts": 0.0, "next": min(0.5 / ft, TDEC * tf), "mode": mode}


def own(sv, st, pr):
    """The decision of the own brain of REEF3D, unchanged."""
    o = sv["own"]
    d = {"f": o["f"], "a": o["a"], "b": o["b"], "ts": o["ts"]}
    if o["second"]:
        d.update({"t2": o["t2"], "f2": o["f2"], "a2": o["a2"], "b2": o["b2"], "ts2": o["ts2"]})
    d["next"] = CSTART[3] / pr["f0"] if o["mode"] == 2 else min(0.5 / o["f"], TDEC / pr["f0"])
    d["mode"] = o["mode"]
    return d


class Handler(socketserver.StreamRequestHandler):
    def handle(self):
        pr, st, log = None, {"side": 0.0, "refr": -1.0}, None
        policy = self.server.policy
        for line in self.rfile:
            m = json.loads(line)
            if "hello" in m:
                pr = m
                if self.server.logname:
                    log = open(self.server.logname.replace("{body}", str(m["body"])), "w")
                    log.write("t,x,z,dist,f,a,b,mode,own_f,own_b\n")
                out = {"ok": 1, "policy": self.server.policy_name}
            elif "bye" in m:
                break
            else:
                d = policy(m, st, pr)
                out = {k: v for k, v in d.items() if k != "mode"}
                if log:
                    T = m.get("target", m["pos"])
                    dist = math.hypot(T[0] - m["pos"][0], T[2 if pr["twoD"] else 1] - m["pos"][2 if pr["twoD"] else 1])
                    log.write("%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%.6f,%.6f\n" % (m["t"], m["pos"][0], m["pos"][2], dist, d["f"], d["a"], d["b"],
                                                                                   d.get("mode", -1), m["own"]["f"], m["own"]["b"]))
                    log.flush()
            self.wfile.write((json.dumps(out, allow_nan=False, separators=(",", ":"), default=float) + "\n").encode())
            self.wfile.flush()
        if log:
            log.close()


class Server(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True


class OneServer(socketserver.TCPServer):
    allow_reuse_address = True


def main():
    ap = argparse.ArgumentParser(description=__doc__ if __doc__ else "")
    ap.add_argument("--port", type=int, default=5555)
    ap.add_argument("--policy", default="rules", help="rules, own, or a .py file with decide(senses, state, params)")
    ap.add_argument("--log", default="", help="CSV of the decisions, {body} replaced by the body number")
    ap.add_argument("--once", action="store_true", help="stop after the first connection closes")
    a = ap.parse_args()
    if a.policy == "rules":
        pol = rules
    elif a.policy == "own":
        pol = own
    else:
        spec = importlib.util.spec_from_file_location("policy", a.policy)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        pol = mod.decide
    srv = (OneServer if a.once else Server)(("127.0.0.1", a.port), Handler)
    srv.policy, srv.policy_name, srv.logname = pol, a.policy, a.log
    print("fish brain on 127.0.0.1:%d, policy %s" % (a.port, a.policy), flush=True)
    if a.once:
        srv.handle_request()
    else:
        srv.serve_forever()


if __name__ == "__main__":
    main()
