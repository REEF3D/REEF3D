#!/usr/bin/env python3
# Architect: Hans Bihs
"""NetCDF output (P 17) of a run on a device (N 60) against the CPU run, field by field and time by time: the fields must
come back from the device before the file is written.
    python3 netcdf_device_check.py --reef3d REEF3D --divemesh DiveMESH [--device 3 | 1] [--tol 1e-6]
Cases: sflow_1d_si_steady_jump (SFLOW). Needs numpy and scipy."""
import argparse, os, subprocess, sys, tempfile
import numpy as np
from scipy.io import netcdf_file
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import regression as R

a = argparse.ArgumentParser()
a.add_argument('--reef3d', required=True); a.add_argument('--divemesh', required=True)
a.add_argument('--device', type=int, default=3); a.add_argument('--tol', type=float, default=1e-6)
a = a.parse_args()
bad = 0
for case, solver in (('sflow_1d_si_steady_jump', 'SFLOW'),):
    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        for dev in (0, a.device):
            c = R.load_case(case)
            c['ctrl_lines'] = R.apply_overrides(c['ctrl_lines'], {'P 17': '2.0', 'N 60': str(dev)}, [])
            # not regression.run_case: its state dump brings the fields to the host at every step
            d = os.path.join(tmp, str(dev))
            R.write_inputs(c, d)
            for cmd in ([os.path.abspath(a.divemesh)], os.environ.get('REEF3D_MPIRUN', 'mpirun').split() + ['-np', '1', os.path.abspath(a.reef3d)]):
                r = subprocess.run(cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                if r.returncode: sys.exit('%s N 60 %d: %s' % (case, dev, r.stdout[-600:]))
            with netcdf_file(os.path.join(d, 'REEF3D_%s.nc' % solver), 'r', mmap=False) as f:
                out[dev] = {k: np.array(v[:], float) for k, v in f.variables.items() if v.dimensions[:1] == ('time',)}
    A, B = out[0], out[a.device]
    n = min(len(A['time']), len(B['time']))
    for k in A:
        x, y = A[k][:n], B[k][:n]
        ok = np.isfinite(x) & np.isfinite(y) & (abs(x) < 1e30)
        d, s = abs(x-y)[ok].max(initial=0), abs(x[ok]).max(initial=0)
        fail = d > a.tol*max(s, 1.0)
        bad += fail
        print('%s %-16s %d times, largest difference %.1e of %.1e %s' % (case, k, n, d, s, 'FAILED' if fail else 'ok'))
sys.exit(1 if bad else 0)
