#!/usr/bin/env python3
# Reference of check 10 of hydro_sewer_test.cpp: the network hydro_sewer_test.inp in EPA SWMM 5.2 (dynamic wave).
#   pip install swmm-toolkit
#   python3 hydro_sewer_swmm.py [net.inp] > hydro_sewer_test_swmm.txt
# Columns: time [s], depth of the junctions and basins [m], discharge of the links [m3/s], every 2 min. Metric flow units CMS.
# Architect: Hans Bihs
import os, sys, tempfile
from swmm.toolkit import solver, shared_enum as E

inp = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hydro_sewer_test.inp')
every = 120.0
with tempfile.TemporaryDirectory() as d:
    solver.swmm_open(inp, os.path.join(d, 'a.rpt'), os.path.join(d, 'a.out'))
    nn = solver.project_get_count(E.ObjectType.NODE)
    nl = solver.project_get_count(E.ObjectType.LINK)
    nodes = [k for k in range(nn) if solver.node_get_type(k) != E.NodeType.OUTFALL]
    v = solver.swmm_version_info()
    print('# EPA SWMM', '.'.join(str(k) for k in v) if not isinstance(v, str) else v, 'dynamic wave,', os.path.basename(inp))
    print('t', *[solver.project_get_id(E.ObjectType.NODE, k) for k in nodes],
          *[solver.project_get_id(E.ObjectType.LINK, k) for k in range(nl)])
    solver.swmm_start(0)
    nxt = every
    while True:
        t = solver.swmm_step() * 86400.0
        if t <= 0.0:
            break
        if t >= nxt - 1.0e-3:
            nxt += every
            print('%.1f' % t, *['%.5f' % solver.node_get_result(k, E.NodeResult.DEPTH) for k in nodes],
                  *['%.5f' % solver.link_get_result(k, E.LinkResult.FLOW) for k in range(nl)])
    solver.swmm_end()
    solver.swmm_report()
    e = solver.swmm_get_mass_balance()
    solver.swmm_close()
    rpt = open(os.path.join(d, 'a.rpt')).read()
    if os.environ.get('RPT'):
        sys.stderr.write(rpt)
    print('# routing continuity error of SWMM [%]:', e[1])
