#!/usr/bin/env python
"""Print the Python environment AMCLIM runs in (for the v1.1 plan).

Run it with the same Python/module setup you use for AMCLIM jobs on EULER, e.g.
    python env_report.py > env_report.txt
and send me the output. It only reads version numbers; it changes nothing.
"""
import importlib
import os
import platform
import sys

print("python      ", sys.version.replace("\n", " "))
print("executable  ", sys.executable)
print("platform    ", platform.platform())
print("cpus        ", os.cpu_count())
for env in ("SLURM_CPUS_ON_NODE", "SLURM_NTASKS", "LMOD_SYSTEM_NAME"):
    if os.environ.get(env):
        print("{:<12}".format(env), os.environ[env])

for name in ("numpy", "xarray", "netCDF4", "h5netcdf", "pandas", "scipy", "dask",
             "mpi4py", "numba", "yaml", "matplotlib"):
    try:
        mod = importlib.import_module(name)
        print("{:<12}".format(name), getattr(mod, "__version__", "installed"))
    except Exception as exc:
        print("{:<12}".format(name), "NOT AVAILABLE ({})".format(type(exc).__name__))

try:
    from mpi4py import MPI
    print("MPI library ", MPI.Get_library_version().splitlines()[0])
except Exception:
    pass

try:
    import numpy as np
    np.float(1.0)  # noqa: removed in NumPy 1.24; AMCLIM v1.0 still uses it
    print("np.float     still works")
except Exception:
    print("np.float     FAILS here (AMCLIM v1.0 uses it; fixed in v1.1 Phase 1)")
