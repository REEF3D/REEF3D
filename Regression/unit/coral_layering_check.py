#!/usr/bin/env python3
# Layering of REEF3D::CORAL (src/coral/): checks the include rules of src/coral/README.md, no build needed.
#   * a folder includes only from itself and the folders it may use (table ALLOWED below = README "Layers")
#   * quoted includes outside src/coral/reef3d/ start with "coral/" (no REEF3D headers there; rock/: dem_core.h)
#   * <mpi.h> only in src/coral/reef3d/
#   * file names are unique across the folders
#   python3 coral_layering_check.py     exit 1 with the violations
# Architect: Hans Bihs
import os, re, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.normpath(os.path.join(here, '..', '..', 'src', 'coral'))

PHYSICS = ['core', 'structure', 'linear', 'wind', 'aero', 'control', 'hydro', 'panel',
           'mooring', 'pto', 'soil', 'ice', 'aqua', 'heli', 'sail', 'solid', 'rock', 'acoustic', 'prop']
ALLOWED = {
    'core':      ['core'],
    'structure': ['core'],
    'solid':     ['core', 'hydro'],
    'wind':      ['core'],
    'control':   ['core'],
    'hydro':     ['core'],
    'acoustic':  ['core'],
    'prop':      ['core'],
    'linear':    ['core', 'structure'],
    'mooring':   ['core', 'structure', 'hydro'],
    'pto':       ['core', 'structure'],
    'soil':      ['core', 'structure'],
    'ice':       ['core', 'structure'],
    'rock':      ['core', 'hydro', 'mooring'],
    'aqua':      ['core', 'structure', 'hydro', 'mooring', 'wind'],
    'aero':      ['core', 'structure', 'wind'],
    'heli':      ['core', 'structure', 'wind'],
    'sail':      ['core', 'structure', 'wind', 'aero', 'hydro', 'mooring', 'aqua'],
    'panel':     ['core', 'hydro'],
    'io':        PHYSICS + ['io'],
    'loadcase':  PHYSICS + ['io', 'post', 'loadcase'],
    'post':      PHYSICS + ['io', 'post'],
    'app':       PHYSICS + ['io', 'loadcase', 'post', 'app'],
    'reef3d':    PHYSICS + ['io', 'loadcase', 'post', 'reef3d'],
}

inc = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]')

def strip_comments(text):
    text = re.sub(r'/\*.*?\*/', lambda m: '\n'*m.group(0).count('\n'), text, flags=re.S)
    return re.sub(r'//[^\n]*', '', text)

errors = []
names = {}
nfiles = 0
if not os.path.isdir(root):
    print('no src/coral')
    sys.exit(1)
for d in sorted(os.listdir(root)):
    path = os.path.join(root, d)
    if not os.path.isdir(path):
        continue
    if d not in ALLOWED:
        errors.append('folder %s/ is not in the layer table (add it to ALLOWED and to src/coral/README.md)' % d)
        continue
    for dirpath, _, files in os.walk(path):
        for fn in sorted(files):
            if not fn.endswith(('.h', '.hpp', '.cpp')):
                continue
            nfiles += 1
            rel = os.path.relpath(os.path.join(dirpath, fn), root)
            if fn in names:
                errors.append('%s: file name also used in %s' % (rel, names[fn]))
            names[fn] = rel
            for line in strip_comments(open(os.path.join(dirpath, fn), errors='replace').read()).split('\n'):
                m = inc.match(line)
                if not m:
                    continue
                kind, target = m.group(1), m.group(2).strip()
                if kind == '<':
                    if target.startswith('mpi') and d != 'reef3d':
                        errors.append('%s: <%s> outside reef3d/' % (rel, target))
                    continue
                if target.startswith('coral/'):
                    parts = target.split('/')
                    if len(parts) < 3 or parts[1] not in ALLOWED:
                        errors.append('%s: "%s" is not a CORAL folder' % (rel, target))
                    elif parts[1] != d and parts[1] not in ALLOWED[d]:
                        errors.append('%s: %s/ may not include from %s/ ("%s")' % (rel, d, parts[1], target))
                elif d == 'rock' and target == 'dem_core.h':
                    pass        # the core of REEF3D::DEM: no flow solver, no MPI
                elif d != 'reef3d':
                    errors.append('%s: "%s" (REEF3D headers only in reef3d/; CORAL includes start with "coral/")' % (rel, target))

for e in errors:
    print('FAIL  ' + e)
print('%d files in %d folders, %d violations' % (nfiles, len(ALLOWED), len(errors)))
sys.exit(1 if errors else 0)
