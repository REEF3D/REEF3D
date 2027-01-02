#!/usr/bin/env python3
# The source hull (NHF_SRC, src/nhflow_srchull.h) where one of its source terms is missing: on a curvilinear grid (G 50, no
# term in the sigma velocity) and with RK3 (A 510 3, no term in the water level) the run has to stop at the start with a
# message (nhflow_srchull::check).  The regression suite counts a run that stops as failed, so these are checked here, with
# short runs of two cases of the suite:
#   stop   nhflow_2d_srchull_heave with A 510 3, on 1 and on 2 ranks
#   stop   nhflow_3d_curv_6dof_float_rot30 with the NHF_* options of nhflow_2d_srchull_heave
#   runs   nhflow_2d_srchull_heave as it is (A 510 2)
#   runs   nhflow_2d_srchull_heave with A 510 3 and without the source hull
#   runs   nhflow_3d_curv_6dof_float_rot30 as it is
#   python3 srchull_stop_check.py --reef3d <bin/REEF3D> --divemesh <bin/DiveMESH> [--mpirun "mpirun --oversubscribe"] [--out dir]
# Exit 1 if one of them does not do what it should.
# Architect: Ahmet Soydan
import argparse, os, shlex, shutil, subprocess, sys, tempfile

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import regression as R

CURV = 'not available on a curvilinear grid (G 50)'
RK3 = 'not available with RK3 (A 510 3)'
STEPS = 2


def run(a, out, label, case, np, env, a510, want):
    c = R.load_case(case)
    c['np'] = np
    c['env'] = env
    if a510:
        c['ctrl_lines'] = R.apply_overrides(c['ctrl_lines'], {'A 510': a510}, [])
    d = os.path.join(out, label)
    R.write_inputs(c, d, STEPS)
    e = {k: v for k, v in os.environ.items() if not k.startswith('NHF_')}
    e.update(c['env'])
    e['REEF3D_REGRESSION_DIR'] = R.DUMP_DIR
    e['REEF3D_REGRESSION_EVERY'] = '0'
    e.setdefault('OMP_NUM_THREADS', '1')
    with open(os.path.join(d, 'divemesh.log'), 'w') as log:
        if subprocess.run([a.divemesh], cwd=d, stdout=log, stderr=subprocess.STDOUT, timeout=a.timeout).returncode:
            return 'FAILED', 'divemesh failed'
    with open(os.path.join(d, 'reef3d.log'), 'w') as log:
        code = subprocess.run(shlex.split(a.mpirun) + ['-np', str(np), a.reef3d], cwd=d, stdout=log, stderr=subprocess.STDOUT,
                              timeout=a.timeout, env=e).returncode
    text = open(os.path.join(d, 'reef3d.log'), errors='replace').read()
    said = [m for m in (CURV, RK3) if m in text]
    # the time steps made, from the record of the steps
    made = len((R.read_steps(d) or {}).get(0) or [])
    if want:
        ok = code != 0 and said == [want] and text.count(want) == 1 and made == 0
    else:
        ok = code == 0 and not said and made == STEPS
    return ('ok' if ok else 'FAILED'), 'exit %d, %s, %s' % (code, 'message: ' + '; '.join(said) if said else 'no message',
                                                          '%d time steps' % made)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--reef3d', required=True)
    p.add_argument('--divemesh', required=True)
    p.add_argument('--mpirun', default=os.environ.get('REEF3D_MPIRUN', 'mpirun'))
    p.add_argument('--out', help='folder of the runs, kept (default: a temporary one, removed)')
    p.add_argument('--timeout', type=int, default=300)
    a = p.parse_args()
    a.reef3d, a.divemesh = os.path.abspath(a.reef3d), os.path.abspath(a.divemesh)
    out = os.path.abspath(a.out) if a.out else tempfile.mkdtemp(prefix='srchull_stop_')
    box, curv = 'nhflow_2d_srchull_heave', 'nhflow_3d_curv_6dof_float_rot30'
    hull = R.load_case(box)['env']
    bad = 0
    for t in (('rk3_hull', box, 1, hull, '3', RK3), ('rk3_hull_np2', box, 2, hull, '3', RK3), ('curv_hull', curv, 1, hull, None, CURV),
              ('rk2_hull', box, 1, hull, None, None), ('rk3_no_hull', box, 1, {}, '3', None), ('curv_no_hull', curv, 1, {}, None, None)):
        s, note = run(a, out, *t)
        bad += s != 'ok'
        print('%-6s %-14s %s (%s)' % (s, t[0], 'has to stop' if t[5] else 'has to run', note), flush=True)
    if not a.out:
        shutil.rmtree(out, ignore_errors=True)
    print('srchull_stop_check: %s' % ('%d FAILED' % bad if bad else 'all passed'))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
