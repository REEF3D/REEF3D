#!/usr/bin/env python3
# REEF3D and the fish agents run together (validation 47): REEF3D runs in segments of "seg" seconds, each restarted
# from the checkpoint of the one before (I 45 1); after each segment the oxygen and the velocity of its outputs are
# added to the series the agents swim in (fish_agents3d.py, an npz flow with "live"), the agents swim the segment,
# and the oxygen they take over its last "window" seconds (their MO2 at their positions) is the sink of the next
# segment (C 30, fish_oxygen.dat). Up to t0 + seg REEF3D takes the static uptake.
#   python3 coupled_tide.py <config.json>
# The config:
#   {"run": "<REEF3D case: ctrl.txt, control.txt, the grid, hydrograph.dat>", "reef3d": "<binary>",
#    "mpirun": "mpirun --allow-run-as-root -np 2",
#    "t0": 5400, "seg": 300, "t_end": 12600,          the agents' start, the segment, the end (multiples of P 30)
#    "agents": ["case_r1.json", ...],                   the agents' cases (fish_agents3d.py), one process each; their
#                                                       "flow" file, "live" and "tracks_live" are set here
#    "box": [x0, x1, y0, y1],                           the fields kept for the agents
#    "uptake": {"static": "<fish_oxygen.dat of the static uptake, with its factor and crit lines>",
#               "window": 60, "rep": 210, "W": 2.5, "dx": 0.25, "copies": [[0, -18], [0, 18]]},
#    "work": "<dir>"}                                   the fields, the tracks, the uptake of each segment
# The record: <work>/fish_oxygen_coupled.dat holds the uptake as it was taken (piecewise constant, "time" blocks),
# so a single run with it repeats the coupled one; <work>/segments.json the segments.
# A stopped run resumes: REEF3D from its last checkpoint, the agents again from t0 in the fields already computed
# (they are deterministic, so they retrace their tracks; the uptake already written is kept).
# Architect: Hans Bihs
import glob, json, os, re, subprocess, sys, time
import numpy as np

cfg = json.load(open(sys.argv[1]))
run, work = os.path.abspath(cfg["run"]), os.path.abspath(cfg["work"])
t0, seg, t_end = float(cfg["t0"]), float(cfg["seg"]), float(cfg["t_end"])
up = dict({"window": 60.0, "rep": 210.0, "W": 2.5, "dx": 0.25, "copies": []}, **cfg["uptake"])
os.makedirs(os.path.join(work, "fields"), exist_ok=True)
series = os.path.join(work, "fields_series.npz")
stop = os.path.join(work, "STOP")
log = open(os.path.join(work, "coupled.log"), "a")


def say(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(str(v) for v in a)
    print(s, flush=True); log.write(s + "\n"); log.flush()


# ---------------------------------------------------------------------------------------------------------------
# REEF3D
def set_ctrl(t1, restart):
    p = os.path.join(run, "ctrl.txt")
    L = [l for l in open(p) if not re.match(r"\s*(N 41|I 45)\s", l)]
    L.append("N 41 %.1f\n" % t1)
    if restart:
        L.append("I 45 1\n")
    open(p, "w").writelines(L)


def reef3d(t1, restart):
    set_ctrl(t1, restart)
    t_ = time.time()
    with open(os.path.join(run, "reef.log"), "a") as f:
        r = subprocess.run(cfg["mpirun"].split() + [cfg["reef3d"]], cwd=run, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit("REEF3D stopped (%d) before %.0f s, see %s/reef.log" % (r.returncode, t1, run))
    say("REEF3D to %.0f s (%s): %.0f s" % (t1, "restart" if restart else "start", time.time() - t_))


def read_vtu(path):
    raw = open(path, "rb").read()
    head, data = raw.split(b'<AppendedData encoding="raw">', 1)
    head = head.decode("latin-1"); data = data[data.index(b"_") + 1:]

    def block(off, dt):
        n = int(np.frombuffer(data[off:off + 4], dtype="<u4")[0])
        return np.frombuffer(data[off + 4:off + 4 + n], dtype=dt)
    t = float(re.search(r'Name="TimeValue"[^>]*>\s*([-0-9.eE+]+)', head).group(1))
    op = int(re.search(r'<Points>\s*<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="(\d+)"', head).group(1))
    ov = int(re.search(r'Name="velocity" NumberOfComponents="3" format="appended" offset="(\d+)"', head).group(1))
    oc = int(re.search(r'Name="C" format="appended" offset="(\d+)"', head).group(1))
    return t, block(op, "<f4").reshape(-1, 3), block(ov, "<f4").reshape(-1, 3), block(oc, "<f4")


def fields():
    """each output from t0 on, once, in the box; the series replaced whole (the agents read it while it grows)"""
    byk = {}
    for f in glob.glob(os.path.join(run, "REEF3D_CFD_VTU", "REEF3D-CFD-*-*.vtu")):
        byk.setdefault(int(re.search(r"REEF3D-CFD-(\d+)-\d+\.vtu$", f).group(1)), []).append(f)
    bx = cfg["box"]
    for k in sorted(byk):
        out = os.path.join(work, "fields", "f%08d.npz" % k)
        if os.path.exists(out):
            continue
        P, V, C = [], [], []
        for f in sorted(byk[k]):
            tk, p, v, c = read_vtu(f)
            P.append(p); V.append(v); C.append(c)
        if tk < t0 - 1e-3:
            np.savez(out, t=tk, skip=1)
            continue
        P = np.vstack(P); V = np.vstack(V); C = np.concatenate(C)
        ax = [np.unique(np.round(P[:, d], 6)) for d in range(3)]
        idx = [np.searchsorted(ax[d], np.round(P[:, d], 6)) for d in range(3)]
        G = np.zeros((len(ax[2]), len(ax[1]), len(ax[0]), 3), np.float32); G[idx[2], idx[1], idx[0]] = V
        H = np.zeros((len(ax[2]), len(ax[1]), len(ax[0])), np.float32); H[idx[2], idx[1], idx[0]] = C
        ix = (ax[0] >= bx[0]) & (ax[0] <= bx[1]); iy = (ax[1] >= bx[2]) & (ax[1] <= bx[3])
        np.savez(out, t=tk, xs=ax[0][ix], ys=ax[1][iy], zs=ax[2], U=G[:, iy][:, :, ix], C=H[:, iy][:, :, ix])
    S = [np.load(f) for f in sorted(glob.glob(os.path.join(work, "fields", "f*.npz")))]
    S = sorted([d for d in S if "skip" not in d.files], key=lambda d: float(d["t"]))
    S = [d for i, d in enumerate(S) if i == 0 or float(d["t"]) > float(S[i - 1]["t"]) + 1e-3]
    tmp = series[:-4] + ".tmp.npz"
    np.savez(tmp, xs=S[0]["xs"], ys=S[0]["ys"], zs=S[0]["zs"], t=np.array([float(d["t"]) for d in S]),
             U=np.array([d["U"] for d in S]), C=np.array([d["C"] for d in S]))
    os.replace(tmp, series)
    return float(S[-1]["t"])


# ---------------------------------------------------------------------------------------------------------------
# the uptake
head, pts = [], []
for line in open(up["static"]):
    s = line.split()
    if not s or line.startswith("#"):
        continue
    (head if s[0] in ("factor", "crit") else pts).append(line.rstrip())


def write_sink(path, points, note):
    with open(path, "w") as f:
        f.write("# %s\n" % note)
        for h in head:
            f.write(h + "\n")
        for p in points:
            f.write(p + "\n")


def uptake(t1):
    """the agents' oxygen over the window before t1 (the run's time), on a grid of dx, with the copies [kg/s]"""
    acc = {}
    for i in range(len(cfg["agents"])):
        R = read_tracks(i)
        m = (R[:, 0] + t0 > t1 - up["window"] - 1e-6) & (R[:, 0] + t0 <= t1 + 1e-6)
        Q = R[m]
        nt = len(np.unique(Q[:, 0]))
        mo = Q[:, 13] * up["W"] * up["rep"] * 1.0e-6 / 3600.0 / max(nt, 1)
        for x, y, z, v in zip(Q[:, 2], Q[:, 3], Q[:, 4], mo):
            for cx, cy in [[0.0, 0.0]] + up["copies"]:
                k = (round((x + cx) / up["dx"]), round((y + cy) / up["dx"]), round(z / up["dx"]))
                acc[k] = acc.get(k, 0.0) + v
    return ["%.3f %.3f %.3f %.6g" % (i * up["dx"], j * up["dx"], k * up["dx"], v) for (i, j, k), v in sorted(acc.items())]


# ---------------------------------------------------------------------------------------------------------------
# the agents
def tracks_path(i):
    return os.path.join(work, "tracks_live_%d.csv" % (i + 1))


def read_tracks(i):
    L = open(tracks_path(i)).read().split("\n")[1:]
    L = [l for l in L[:-1] if l.strip()]                    # the last line may be incomplete
    return np.array([[float(v) for v in l.split()] for l in L]) if L else np.zeros((0, 17))


def agent_time(i):
    try:
        with open(tracks_path(i), "rb") as f:
            f.seek(0, 2); n = f.tell(); f.seek(max(0, n - 4096))
            L = f.read().decode().split("\n")
        L = [l for l in L[:-1] if l.strip() and not l.startswith("t ")]
        return float(L[-1].split()[0]) if L else -1.0
    except (OSError, ValueError, IndexError):
        return -1.0


def start_agents():
    here = os.path.dirname(os.path.abspath(__file__))
    procs = []
    for i, c in enumerate(cfg["agents"]):
        case = json.load(open(c))
        case["T"] = t_end - t0
        case["flow"] = dict(case["flow"], file=series, t0=t0, live={"poll": 2.0, "stop": stop})
        case["tracks_live"] = tracks_path(i)
        if os.path.exists(tracks_path(i)):                   # (else the old tracks would pass for the new ones)
            os.remove(tracks_path(i))
        cp = os.path.join(work, "agents_%d.json" % (i + 1))
        json.dump(case, open(cp, "w"), indent=1)
        lg = open(os.path.join(work, "agents_%d.log" % (i + 1)), "w")
        procs.append(subprocess.Popen([sys.executable, os.path.join(here, "fish_agents3d.py"), cp, "--out",
                                       os.path.join(work, "tracks_%d.csv" % (i + 1)), "--summary",
                                       os.path.join(work, "summary_%d.json" % (i + 1))], stdout=lg, stderr=subprocess.STDOUT))
    return procs


def wait_agents(procs, ta):
    while min(agent_time(i) for i in range(len(procs))) < ta - 1e-3:
        for p in procs:
            if p.poll() is not None and p.returncode != 0:
                raise SystemExit("an agent run stopped, see %s/agents_*.log" % work)
        time.sleep(2.0)


# ---------------------------------------------------------------------------------------------------------------
segf = os.path.join(work, "segments.json")
segs = json.load(open(segf)) if os.path.exists(segf) else []
record = os.path.join(work, "fish_oxygen_coupled.dat")
n = int(round((t_end - t0) / seg))
if os.path.exists(stop):
    os.remove(stop)
if not segs:
    write_sink(os.path.join(run, "fish_oxygen.dat"), pts, "coupled_tide.py: the static uptake to %g s" % (t0 + seg))
    reef3d(t0 + seg, False)
    t_run = fields()                                         # the end of the run: the step past t0 + seg
    with open(record, "w") as f:
        f.write("# coupled_tide.py: the oxygen the fish took in the coupled run [kg/s], piecewise constant: the static\n"
                "# uptake to %g s, then in each segment of %g s that of the agents over the last %g s before it, from the\n"
                "# time the segment started (the step past its nominal start)\n" % (t_run, seg, up["window"]))
        for h in head:
            f.write(h + "\n")
        for tt in (0.0, t_run - 0.01):
            f.write("time %g\n" % tt)
            for p in pts:
                f.write(p + "\n")
    segs.append({"t1": t0 + seg, "t_run": t_run, "points": len(pts), "kgs": sum(float(p.split()[3]) for p in pts)})
    json.dump(segs, open(segf, "w"), indent=1)
else:
    say("resuming after %d segments (%.0f s)" % (len(segs), segs[-1]["t1"]))
    fields()
procs = start_agents()
try:
    for j in range(len(segs), n):
        ta = segs[-1]["t1"]                                  # the agents swim to the end of the last segment
        wait_agents(procs, ta - t0)
        P = uptake(ta)
        kgs = sum(float(p.split()[3]) for p in P)
        write_sink(os.path.join(run, "fish_oxygen.dat"), P, "coupled_tide.py: the agents' uptake from %g s" % ta)
        say("segment %d: the agents' uptake at %.0f s %.4g kg/s, %d points" % (j, ta, kgs, len(P)))
        reef3d(ta + seg, True)
        t_run = fields()
        say("fields to %.0f s" % t_run)
        with open(record, "a") as f:
            for tt in (segs[-1]["t_run"], t_run - 0.01):
                f.write("time %g\n" % tt)
                for p in P:
                    f.write(p + "\n")
        segs.append({"t1": ta + seg, "t_run": t_run, "points": len(P), "kgs": kgs})
        json.dump(segs, open(segf, "w"), indent=1)
    for p in procs:
        p.wait()
    say("done: %d segments to %.0f s" % (len(segs), segs[-1]["t1"]))
finally:
    open(stop, "w").close()
    for p in procs:
        if p.poll() is None:
            p.wait(timeout=60)
