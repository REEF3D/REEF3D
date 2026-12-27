#!/usr/bin/env python3
# Architect: Hans Bihs
# Reads the file of netcdf_file_test.cpp with scipy: the writer of REEF3D against an independent reader (needs numpy, scipy)
import sys
import numpy as np
from scipy.io import netcdf_file

f = netcdf_file(sys.argv[1] if len(sys.argv) > 1 else "netcdf_file_test.nc", "r", mmap=False)
v = f.variables
ok = (f.Conventions == b"CF-1.8" and f.version_byte == 2
      and v["water_level"].shape == (5, 3, 5) and v["water_level"].units == b"m"
      and np.array_equal(v["time"][:], [0., 60., 121., 181., 241.])
      and np.array_equal(v["x"][:], [0.5, 1.5, 2.5, 3.5, 600000.123456789])
      and np.array_equal(v["water_level"][1].ravel(), 100 + np.arange(15))
      and np.array_equal(v["water_level"][4].ravel(), 4000 + np.arange(15))
      and np.allclose(v["odd"][1], -1 - 0.1*np.arange(5)) and np.array_equal(v["odd"][3], [3]*5))
print("all ok" if ok else "FAILED")
sys.exit(0 if ok else 1)
