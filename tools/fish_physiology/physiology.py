#!/usr/bin/env python3
# The swimming physiology of an Atlantic salmon for the agent fish: what a speed costs, the oxygen debt and the fatigue.
#
# The model (a fish's version of the critical-power / W' balance model of exercise physiology):
#  * The oxygen demand of swimming at U through the water, in units of the maximum metabolic rate MMR, rises
#    exponentially with the speed (the exponential regressions of MO2 against U, Hvas & Oppedal 2019):
#        m(U) = r_s exp(beta U/U_crit),   r_s = SMR/MMR (0.25: SMR 123-137, MMR 511-531 mg O2/kg/h, post-smolts),
#    with beta = ln(1/r_s)/u_a: the demand reaches MMR at the aerobic limit U_a = u_a U_crit.
#  * Above it (m > 1) the fish swims on anaerobic power and builds an oxygen debt D [s at MMR]:
#        dD/dt = m - 1.
#  * Below it the fish pays the debt back from its spare aerobic scope 1 - m: all of it while the debt is large, a
#    first-order recovery below tau_r:
#        dD/dt = -(1 - m) min(1, D/tau_r),
#    and its oxygen uptake is MO2 = MMR (e + (1 - e) min(1, D/tau_r)) (the excess post-exercise oxygen consumption), with
#        e(U) = r_s exp(ln(1/r_s) U/(u_mmr U_crit)),   u_mmr = 1:
#    without a debt the uptake reaches MMR at U_crit, not at U_a: 0.57 and 0.76 MMR at 60 and 80 % U_crit, measured 0.60 and
#    0.81 (Hvas & Oppedal 2017). The demand m, which sets the fatigue, is steeper (0.72 and 1.0). "u_mmr": u_a (0.785)
#    gives e = m, the uptake before patch 0068.
#  * The fish is exhausted when its debt reaches its anaerobic capacity C. It can then swim no faster than U_a until it
#    has paid the debt back to f_resume C (it falls back against the rear grid of a tunnel, the rear net of a cage).
#  * The fatigue F = D/C (0 rested, 1 exhausted).
# U_crit is the critical swimming speed as measured by the protocol of Brett (1964). By default from the fit of 390
# measurements in one tunnel (Hvas et al. 2021, Reviews in Aquaculture 13, Fig. 3; data of Remen et al. 2016a, Hvas &
# Oppedal 2017, Hvas et al. 2017a, c):
#        U_crit [cm/s] = 52.2020 + 0.0203 W + 4.0963 T - 6.1904e-6 W^2 - 0.1331 T^2   (W [g], T [C]),
# up to its maximum in W at 1640 g (the measurements go to 1.75 kg). Beyond it the fit says nothing, and held at its
# maximum (100 cm/s, before patch 0068) it is far too low: in the push-cage of Hvas et al. (2017b, Aquaculture 473,
# 423-429) 1500 salmon of 3.4 kg stood on currents raised by 10-20 cm/s every 15-20 min up to 125 cm/s, where 1-2 % were
# fatigued; a U_crit of 100 cm/s gives 82-98 % there. U_CRIT_BIG = 138 cm/s at 3.4 kg gives the 1-2 % (135-142 by the
# steps); it rises linearly with the length (W^1/3) from 1640 g to 3.4 kg and is held beyond, times the T of the fit
# (the push-cage's own T is taken as 13 C). ucrit(..., big=False): before patch 0068.
# The individual fish differ: their U_crit with a coefficient of variation cv_ucrit, their capacity C with cv_C (log-normal).
# The constants u_a, C, tau_r, cv_C and cv_ucrit are fitted (calibrate.py, validation 32) to the fluctuating currents
# of Athammer et al. (2024, Aquaculture Environment Interactions 16, 103-114), with the U_crit test of the same fish
# held to its measured value, and to a steady 80 % U_crit sustained for 4 h (Hvas & Oppedal 2017): u_a 0.785,
# C 1300 s (the debt of 22 min at MMR, about 190 mg O2/kg, on average), tau_r 450 s. The fish differ in their capacity
# (cv_C 0.70), not in their U_crit (cv_ucrit 0): the spread of the U_crit test (7 %; 9 % in the model) is that of
# the capacity.
# "gamma" > 0: the demand as SMR plus a power of the speed, m = r_s + (1 - r_s) (U/U_a)^gamma, instead of the
# exponential (fitted: gamma 2.7, a poorer fit).
#
# The level, MMR(W, T) (mmr(), "mmr_model"): the fatigue and the hypoxia are in units of MMR and do not depend on it;
# the oxygen the fish take, MO2, does. The default MMR 520 is that of post-smolts of 0.3 kg at 13 C (511 in the swim
# test, Hvas & Oppedal 2019, J. Fish Biol. 95, 893-902). mmr(W, T):
#  * "size" (the default of fish_agents3d.py with W and T): the measurements of one laboratory on one strain (Matre),
#    log-linear in the mass between post-smolts (0.3 kg: 511 at 13 C, Q10 1.57; Hvas et al. 2025, Fig. 7) and big salmon
#    (4 kg: 404 at 9 C, 397 at 19 C, Q10 about 1, the peak after confinement stress; factorial aerobic scope 4.36 at
#    9 C, so r_s 0.23; Hvas et al. 2025, J. Thermal Biol. 132, 104231), held beyond them: 2.5 kg at 12 C 416.
#  * "gs": SMR of Groettum & Sigholt (1998, Aquac. Eng. 17, 241-251) at rest, 61.6 W^-0.33 1.03^T (W [kg]), over r_s:
#    the oxygen model of the CFD studies of oxygen in sea cages (Alver et al. 2022-2024, Wen et al. 2025-2026; fitted to
#    fish of 1.1-2 kg): 2.5 kg at 12 C 260; post-smolts 539 (511 measured), big salmon at 9 C 204 (404 measured).
#  * "fixed": 520 at all sizes and temperatures (before Fish Swimming patch 0057).
#
# Hypoxia (step(U, dt, O2), O2 the oxygen at the fish over its saturation): the uptake the fish can reach falls
# linearly from MMR at o2_lim (0.75) to SMR at o2_crit (0.35), and to 0 below it; a demand above it builds the debt.
# o2_lim and o2_crit are of the order of the limiting oxygen saturation and the critical saturation measured for
# Atlantic salmon (e.g. Remen et al. 2016); they are set, not fitted. Without O2 nothing changes.
#
# By temperature (for the oxygen in a cage, cage_oxygen.py; the agents with "o2_limits": "T"):
#  * o2_limits(T): the oxygen saturation below which the feed intake falls (DOmaxFI: 0.42, 0.53, 0.66, 0.76 at 7, 11, 15,
#    19 C, post-smolts of 0.3-0.5 kg; Remen et al. 2016, Aquaculture 464, 582-592) and the limiting one of the routine
#    uptake (LOS: 0.24 to 0.40 from 7 to 19 C, the ends of the range they report, linear between them here); held
#    beyond 7-19 C. As o2_lim and o2_crit the defaults are those of 18.6 and 15.3 C.
#  * mo2_cage(W, T, U): what a swimming salmon takes [mg O2/kg/h], 79.7 W^-0.14 1.04^T 1.63^U (W [kg], U [body
#    lengths/s]; Morin et al. 2026, Sci. Rep. 16, 16299: 0.2-3.4 kg, 3-18 C, 0.3-2.8 BL/s, 80 % of the variation).
#  * o2_sat(T, S): the oxygen of saturated sea water [mg/l] (Garcia & Gordon 1992, the constants of Benson & Krause).
#
#   import physiology as ph
#   p = ph.Physiology(n=100, ucrit=ph.ucrit(W=800, T=9) , seed=1)   # or ucrit=[...] per fish
#   for each step:  st = p.step(U, dt)        # U: the speed through the water of each fish [m/s]
#                   st["F"], st["MO2"], st["exhausted"], p.u_max()   (the speed each fish can reach now)
#
# Architect: Hans Bihs
import math
import numpy as np

# the constants of calibrate.py (validation 32): fitted to Athammer et al. (2024)
DEFAULT = {"r_s": 0.25, "u_a": 0.785, "C": 1300.0, "tau_r": 450.0, "cv_ucrit": 0.0, "cv_C": 0.70, "f_resume": 0.5,
           "MMR": 520.0, "gamma": 0.0, "o2_crit": 0.35, "o2_lim": 0.75, "u_mmr": 1.0}
U_CRIT_BIG = (3400.0, 138.0, 13.0)         # W [g], U_crit [cm/s], T [C]: the push-cage of Hvas et al. (2017b)


def ucrit_cm(W, T, big=True):
    """the critical swimming speed [cm/s] of an Atlantic salmon of W grams at T C: the fit of Hvas et al. (2021, Fig. 3) up to
    1640 g, from there to the push-cage's 3.4 kg (see the header); big False: held at 1640 g (before patch 0068)"""
    W0 = 0.0203 / (2 * 6.1904e-6); T = np.asarray(T, float)
    f = lambda w, t: 52.2020 + 0.0203 * w + 4.0963 * t - 6.1904e-6 * w ** 2 - 0.1331 * t ** 2
    W = np.asarray(W, float); u = f(np.minimum(W, W0), T)
    if big:
        W1, u1, T1 = U_CRIT_BIG
        x = np.clip((np.cbrt(W) - W0 ** (1 / 3)) / (W1 ** (1 / 3) - W0 ** (1 / 3)), 0.0, 1.0)
        u = u * (1.0 + (u1 / f(W0, T1) - 1.0) * x)
    return u


def ucrit(W, T, big=True):
    """the same in m/s"""
    return ucrit_cm(W, T, big) / 100.0


# the anchors of mmr(): (mass [kg], MMR at T0, T0 [C], Q10)
MMR_SMALL = (0.3, 511.0, 13.0, 1.57)       # post-smolts in the swim test (Hvas & Oppedal 2019; Q10 Hvas et al. 2025)
MMR_BIG = (4.0, 404.0, 9.0, 0.98)          # big salmon (Hvas et al. 2025: 404 at 9 C, 397 at 19 C)


def mmr(W, T, model="size", r_s=None):
    """the maximum metabolic rate [mg O2/kg/h] of an Atlantic salmon of W grams at T C (see the header): "size",
    "gs" (Groettum & Sigholt 1998, SMR at rest over r_s) or "fixed" (520)"""
    W = np.asarray(W, float) / 1000.0
    T = np.asarray(T, float)
    if model == "fixed":
        return np.full(np.broadcast(W, T).shape, DEFAULT["MMR"])[()]
    if model == "gs":
        rs = DEFAULT["r_s"] if r_s is None else r_s
        return (61.6 * W ** -0.33 * 1.03 ** T / rs)[()]
    if model != "size":
        raise ValueError("mmr_model %s: size, gs or fixed" % model)
    (w0, m0, t0, q0), (w1, m1, t1, q1) = MMR_SMALL, MMR_BIG
    a = m0 * q0 ** ((T - t0) / 10.0)
    b = m1 * q1 ** ((T - t1) / 10.0)
    x = np.clip(np.log(W / w0) / math.log(w1 / w0), 0.0, 1.0)
    return (a * (b / a) ** x)[()]


# the feed intake falls below DOmaxFI, the routine uptake below LOS (Remen et al. 2016), over T [C]
DO_FEED = ([7.0, 11.0, 15.0, 19.0], [0.42, 0.53, 0.66, 0.76])
DO_LOS = ([7.0, 19.0], [0.24, 0.40])


def o2_limits(T):
    """(LOS, DOmaxFI) of a salmon at T C, the oxygen over its saturation (see the header)"""
    return np.interp(T, *DO_LOS)[()], np.interp(T, *DO_FEED)[()]


def mo2_cage(W, T, U=0.8):
    """the oxygen uptake [mg/kg/h] of a salmon of W grams swimming at U body lengths/s at T C (Morin et al. 2026)"""
    return (79.7 * (np.asarray(W, float) / 1000.0) ** -0.14 * 1.04 ** np.asarray(T, float) * 1.63 ** np.asarray(U, float))[()]


def o2_sat(T, S=33.0):
    """the oxygen [mg/l] of sea water of T C and the salinity S in equilibrium with the air (Garcia & Gordon 1992)"""
    T, S = np.asarray(T, float), np.asarray(S, float)
    x = np.log((298.15 - T) / (273.15 + T))
    a = (2.00907, 3.22014, 4.05010, 4.94457, -0.256847, 3.88767)
    b = (-6.24523e-3, -7.37614e-3, -1.03410e-2, -8.17083e-3)
    ln = sum(c * x ** i for i, c in enumerate(a)) + S * sum(c * x ** i for i, c in enumerate(b)) - 4.88682e-7 * S ** 2
    return (np.exp(ln) * 1.42903)[()]                      # ml/l to mg/l


class Physiology:
    """the oxygen debt and the fatigue of n fish (see the header)"""

    def __init__(self, n=1, ucrit=1.0, seed=None, vary=True, **kw):
        self.p = dict(DEFAULT, **kw)
        p = self.p
        rnd = np.random.default_rng(seed)
        uc = np.broadcast_to(np.asarray(ucrit, float), (n,)).copy()
        if vary and p["cv_ucrit"] > 0.0 and np.ndim(ucrit) == 0:
            uc *= np.clip(1.0 + p["cv_ucrit"] * rnd.standard_normal(n), 0.5, 1.5)
        self.ucrit = uc
        s = math.sqrt(math.log(1.0 + p["cv_C"] ** 2)) if (vary and p["cv_C"] > 0.0) else 0.0
        self.C = p["C"] * np.exp(s * rnd.standard_normal(n) - 0.5 * s * s)
        self.beta = math.log(1.0 / p["r_s"]) / p["u_a"]
        self.D = np.zeros(n)
        self.exhausted = np.zeros(n, bool)
        self.t_exhausted = np.full(n, np.nan)       # the first time each fish was exhausted
        self.t = 0.0

    def demand(self, U):
        """the oxygen demand of swimming at U [MMR]: exponential (gamma 0) or SMR plus a power of the speed"""
        u = np.abs(U) / self.ucrit
        if self.p.get("gamma", 0.0) > 0.0:
            return self.p["r_s"] + (1.0 - self.p["r_s"]) * (u / self.p["u_a"]) ** self.p["gamma"]
        return self.p["r_s"] * np.exp(self.beta * u)

    def uptake(self, U):
        """the oxygen a rested fish takes swimming at U [MMR]: the shape of the demand, up to MMR at u_mmr U_crit"""
        p = self.p; u = np.abs(U) / self.ucrit
        if p.get("gamma", 0.0) > 0.0:
            return np.minimum(p["r_s"] + (1.0 - p["r_s"]) * (u / p["u_mmr"]) ** p["gamma"], 1.0)
        return np.minimum(p["r_s"] * np.exp(math.log(1.0 / p["r_s"]) / p["u_mmr"] * u), 1.0)

    def u_aerobic(self):
        return self.p["u_a"] * self.ucrit

    def u_max(self):
        """the fastest each fish can swim now: U_a when exhausted, else no limit (inf)"""
        return np.where(self.exhausted, self.u_aerobic(), np.inf)

    def o2_cap(self, O2):
        """the oxygen uptake the fish can reach at the oxygen O2 (of saturation) [MMR]: MMR above o2_lim, falling
        linearly to SMR at o2_crit and to 0 below it"""
        p = self.p
        O2 = np.asarray(O2, float)
        a = np.clip((O2 - p["o2_crit"]) / (p["o2_lim"] - p["o2_crit"]), 0.0, 1.0)
        return np.where(O2 >= p["o2_crit"], p["r_s"] + (1.0 - p["r_s"]) * a, p["r_s"] * np.clip(O2 / p["o2_crit"], 0.0, 1.0))

    def step(self, U, dt, O2=None):
        p = self.p
        m = self.demand(U)
        if O2 is None:
            cap = 1.0
        else:                                  # hypoxia: the scope shrinks (o2_cap); above it the fish swims on a debt
            cap = self.o2_cap(O2)
        up = m > cap
        # above the aerobic limit the debt grows; below it is paid back at (1 - m) min(1, D/tau_r): all the spare scope
        # while D > tau_r, then first order (exact over dt)
        sp = np.clip(cap - m, 0.0, None)
        lin = self.D - sp * dt
        Dn = np.where(up, self.D + (m - cap) * dt,
                      np.where(lin >= p["tau_r"], lin, np.minimum(self.D, p["tau_r"]) * np.exp(-sp * dt / p["tau_r"])))
        e = np.minimum(self.uptake(U), cap)
        mo2 = e + (cap - e) * np.minimum(self.D / p["tau_r"], 1.0)
        self.D = Dn
        self.t += dt
        new = (~self.exhausted) & (self.D >= self.C)
        self.t_exhausted = np.where(new & np.isnan(self.t_exhausted), self.t, self.t_exhausted)
        self.exhausted = (self.exhausted | new) & ~(self.exhausted & (self.D <= p["f_resume"] * self.C))
        return {"m": m, "MO2": p["MMR"] * mo2, "F": np.clip(self.D / self.C, 0.0, None), "exhausted": self.exhausted.copy()}


# ---------------------------------------------------------------------------------------------------------------
# the tunnel protocols
def brett(n=1, ucrit=0.945, u0=0.15, du=0.15, dt_step=1800.0, dt=1.0, t_max=6 * 3600.0, seed=1, vary=True, **kw):
    """the U_crit test of Brett (1964) on the model: from u0 [m/s], du every dt_step [s] until each fish is
    exhausted; U_crit = U_f + du t_f/dt_step (U_f the last speed completed, t_f the time at the speed of fatigue)"""
    ph = Physiology(n, ucrit, seed=seed, vary=vary, **kw)
    t = 0.0
    while t < t_max and np.isnan(ph.t_exhausted).any():
        k = int(t // dt_step)
        ph.step(np.full(n, u0 + k * du), dt)
        t += dt
    te = np.where(np.isnan(ph.t_exhausted), t_max, ph.t_exhausted)
    k = np.floor(te / dt_step)
    return (u0 + (k - 1) * du) + du * (te - k * dt_step) / dt_step, ph


def steady(u, T=4 * 3600.0, ucrit=0.945, n=1000, dt=1.0, seed=1, vary=True, **kw):
    """a steady speed u [m/s] for T [s]: the time each fish was exhausted (nan: it endured)"""
    ph = Physiology(n, ucrit, seed=seed, vary=vary, **kw)
    for _ in range(int(round(T / dt))):
        ph.step(np.full(n, u), dt)
    return ph.t_exhausted.copy(), ph


def wave_exponent(mean_rel):
    """p such that the mean of s^p, s = (1 - cos 2 pi phi)/2, is mean_rel (0 < mean_rel <= 0.5)"""
    lo, hi = 1e-3, 50.0
    g = lambda p: math.exp(math.lgamma(p + 0.5) - math.lgamma(p + 1.0)) / math.sqrt(math.pi)
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if g(mid) > mean_rel:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def fluctuating(u_peak, u_min, u_mean, period, ucrit=0.945, n=1000, T=4 * 3600.0, dt=0.5, seed=1, vary=True, **kw):
    """fluctuating currents (Athammer et al. 2024): the speed u_min + (u_peak - u_min) s^p over each period, p set by
    the mean speed the fish met; the fish holds its station (swims at the current). Returns the time each fish was
    exhausted (nan: it endured T) and the model"""
    p_ = wave_exponent((u_mean - u_min) / (u_peak - u_min))
    ph = Physiology(n, ucrit, seed=seed, vary=vary, **kw)
    t = 0.0
    while t < T - 1e-9:
        s = 0.5 * (1.0 - math.cos(2.0 * math.pi * (t + 0.5 * dt) / period))
        ph.step(np.full(n, u_min + (u_peak - u_min) * s ** p_), dt)
        t += dt
    return ph.t_exhausted.copy(), ph


# the trials of Athammer et al. (2024), Table 1 (the speeds the fish met, m/s), the period [s], and the result:
# the share that endured 4 h, the mean time of fatigue of the others [min] (n = 18 per group)
ATHAMMER = [
    {"name": "80 %, 1 min", "peak": 0.79, "min": 0.23, "mean": 0.49, "period": 60.0, "endured": 1.0, "t_fat": None},
    {"name": "100 %, 1 min", "peak": 1.09, "min": 0.25, "mean": 0.63, "period": 60.0, "endured": 1.0, "t_fat": None},
    {"name": "120 %, 1 min", "peak": 1.20, "min": 0.24, "mean": 0.67, "period": 60.0, "endured": 4 / 18, "t_fat": 119.0},
    {"name": "140 %, 1 min", "peak": 1.41, "min": 0.23, "mean": 0.75, "period": 60.0, "endured": 0.0, "t_fat": 51.0},
    {"name": "120 %, 0.5 min", "peak": 1.25, "min": 0.23, "mean": 0.68, "period": 30.0, "endured": 3 / 18, "t_fat": 113.0},
    {"name": "120 %, 2 min", "peak": 1.24, "min": 0.19, "mean": 0.68, "period": 120.0, "endured": 2 / 18, "t_fat": 123.0},
]
# a steady speed: post-smolts sustained 80 % of their U_crit for 4 h (Hvas & Oppedal 2017; Hvas et al. 2021)
SUSTAINED = {"name": "80 % steady, 4 h", "u_rel": 0.80, "T": 4 * 3600.0, "endured": 1.0}
ATHAMMER_UCRIT = 0.945          # the U_crit test of the same fish (+0.15 m/s every 30 min from 0.15 m/s), SD 0.066
