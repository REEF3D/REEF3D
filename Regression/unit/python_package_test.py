#!/usr/bin/env python3
# Architect: Hans Bihs
"""tools/python/reef3d: rasters, input files and the NetCDF reader (against scipy); no REEF3D binary needed
  python3 python_package_test.py"""
import os
import sys
import tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'python'))
from reef3d import Raster, Case, Results, NetCDF

bad = 0


def check(name, ok):
    global bad
    bad += not ok
    print('%-66s %s' % (name, 'ok' if ok else 'FAILED'))


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    plane = lambda x, y: 3.0+0.02*x-0.05*y
    r = Raster.function(plane, 100, 160, 20, 60, 2.0)
    check('extent and size', (r.x1, r.x2, r.y1, r.y2) == (100, 160, 20, 60) and r.z.shape == (20, 30))
    check('bilinear value is exact on a plane', abs(r(123.3, 41.7)-plane(123.3, 41.7)) < 1e-12)
    check('outside: the nearest value', abs(r(0, 41.0)-plane(101, 41)) < 1e-12)
    r.z[3, 4] = np.nan
    r.write('a.asc', 15)
    q = Raster.read('a.asc')
    check('ESRI ASCII there and back', np.array_equal(np.isnan(q.z), np.isnan(r.z)) and np.nanmax(abs(q.z-r.z)) < 1e-12 and (q.x1, q.y1, q.dx) == (100, 20, 2))
    c = q.crop(110, 130, 30, 50)
    check('crop', (c.x1, c.x2, c.y1, c.y2) == (110, 130, 30, 50) and abs(c(121, 41)-plane(121, 41)) < 1e-12)
    m = Raster.function(plane, 100, 160, 20, 60, 2.0).resample(4.0)
    check('mean of the cells keeps the volume', abs(m.z.mean()-Raster.function(plane, 100, 160, 20, 60, 2.0).z.mean()) < 1e-12 and m.dx == 4)

    try:
        from PIL import Image, TiffImagePlugin
        t = TiffImagePlugin.ImageFileDirectory_v2()
        t[33550], t[33922] = (2.0, 2.0, 0.0), (0.0, 0.0, 0.0, 100.0, 60.0, 0.0)
        t.tagtype[33550] = t.tagtype[33922] = 12
        Image.fromarray(Raster.function(plane, 100, 160, 20, 60, 2.0).z[::-1].astype('f4')).save('a.tif', tiffinfo=t)
        g = Raster.read('a.tif')
        check('GeoTIFF', (g.x1, g.x2, g.y1, g.y2) == (100, 160, 20, 60) and abs(g(123, 41)-plane(123, 41)) < 1e-5)
    except ImportError: print('GeoTIFF: neither rasterio nor Pillow, not tested')

    try:
        from scipy.io import netcdf_file
        rng = np.random.default_rng(1)
        h = rng.random((5, 4, 6)).astype('f4')
        h[2, 1, 3] = -999
        b = rng.random((4, 6))
        for ver in (1, 2):
            for one in (False, True):           # a single record variable has no padding
                with netcdf_file('b.nc', 'w', version=ver) as f:
                    for n, s in (('time', None), ('y', 4), ('x', 6)): f.createDimension(n, s)
                    if not one:
                        v = f.createVariable('time', 'f8', ('time',)); v[:] = np.arange(5)*10.0
                        v = f.createVariable('flag', 'i2', ('time', 'x')); v[:] = np.arange(30).reshape(5, 6)
                    v = f.createVariable('x', 'f8', ('x',)); v[:] = 5+10.0*np.arange(6)
                    v = f.createVariable('y', 'f8', ('y',)); v[:] = 5+10.0*np.arange(4)
                    v = f.createVariable('bed_level', 'f8', ('y', 'x')); v[:] = b
                    v = f.createVariable('water_depth', 'f4', ('time', 'y', 'x')); v._FillValue = np.float32(-999); v.units = 'm'; v[:] = h
                d = NetCDF('b.nc')
                e = np.where(h == -999, np.nan, h)
                ok = d.records == 5 and np.array_equal(d.read('water_depth'), e, equal_nan=True) and np.array_equal(d.read('bed_level'), b) and d.variables['water_depth'].attributes['units'] == 'm'
                ok = ok and np.array_equal(d.read('water_depth', 2), e[2], equal_nan=True) and np.array_equal(d.series('water_depth', (1, 3)), e[:, 1, 3], equal_nan=True)
                if not one: ok = ok and np.array_equal(d.read('flag'), np.arange(30).reshape(5, 6))
                check('NetCDF reader against scipy, version %d%s' % (ver, ', one record variable' if one else ''), ok)
                if not one:
                    s = Results('b.nc')
                    t, z = s.at(36, 14, 'water_depth')
                    check('series of a point', np.array_equal(z, e[:, 1, 3], equal_nan=True) and t[-1] == 40)
                    check('maximum over the time', np.array_equal(s.maximum('water_depth').z, np.nanmax(e, 0).astype(float)))
                    a = s.arrival(0.5).z
                    w = np.where((e >= 0.5).any(0), (e >= 0.5).argmax(0)*10.0, np.nan)
                    check('arrival time', np.array_equal(a, w, equal_nan=True))
        x = Raster.read('b.nc', 'bed_level')
        check('raster from NetCDF', x.dx == 10 and x.x1 == 0 and np.array_equal(x.z, b))
    except ImportError: print('NetCDF: no scipy, not tested')

    k = Case('case', ranks=2).grid(0, 60, 0, 40, 4.0).bed(Raster.function(plane, -10, 70, -10, 50, 2.0), subgrid=True).manning(0.03).discharge([0, 10, 20], [1, 5, 1]).gauge(10, 10).gauge(20, 10)
    k.level(Raster.function(lambda x, y: 0*x+4, 0, 60, 0, 40, 20.0)).netcdf(60).write()
    c, q = open('case/control.txt').read(), open('case/ctrl.txt').read()
    check('control.txt', 'B 2 15 10 1\n' in c and 'C 11 1\n' in c and 'G 10 1\n' in c and 'M 10 2\n' in c)
    check('ctrl.txt', all(s in q for s in ('A 10 2\n', 'A 237 1\n', 'P 17 60\n', 'P 51 10 10\nP 51 20 10\n', 'B 60 2\n', 'F 73 1\n', 'A 218 1\n')) and abs((float(q.split('B 50 ')[1].split()[0])**(1/6)/20)-0.03) < 1e-9)
    g = np.loadtxt('case/geo.dat')
    check('geo.dat', len(g) == 19*14 and np.abs(g[:, 2]-Raster.function(plane, -10, 70, -10, 50, 2.0)(g[:, 0], g[:, 1])).max() < 1e-5)
    l = open('case/sflow-level.dat').read().split()
    check('sflow-level.dat', l[:6] == ['3', '2', '10', '10', '20', '20'] and len(l) == 12)

print('python package: '+('FAILED (%d)' % bad if bad else 'ok'))
sys.exit(bad > 0)
