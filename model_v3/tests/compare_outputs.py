#!/usr/bin/env python
"""Compare two AMCLIM test-box runs (Phase 0 regression test of the v1.1 plan).

Compares every netCDF file in the reference directory with the file of the same name
in the new directory, variable by variable. NaNs must sit in the same places.

    python tests/compare_outputs.py <reference_dir> <new_dir> [--rtol 1e-10] [--atol 0]

Exit code 0 if every variable agrees within tolerance (|new - ref| <= atol + rtol*|ref|),
1 otherwise. Prints a table with the largest absolute and relative difference per variable.
For a physics change, run it with --report-only to get the table without failing.
"""
import argparse
import glob
import os
import sys

import numpy as np
import xarray as xr


def compare(ref, new, rtol, atol):
    """Return (ok, max_abs, max_rel, note) for two arrays."""
    if ref.shape != new.shape:
        return False, np.nan, np.nan, "shape {} vs {}".format(ref.shape, new.shape)
    if ref.dtype.kind not in "fiu":
        same = np.array_equal(ref, new)
        return same, np.nan, np.nan, "" if same else "non-numeric values differ"
    r, n = ref.astype("f8"), new.astype("f8")
    nan_r, nan_n = np.isnan(r), np.isnan(n)
    if not np.array_equal(nan_r, nan_n):
        return False, np.nan, np.nan, "NaNs differ in {} places".format(int((nan_r != nan_n).sum()))
    m = ~nan_r
    if not m.any():
        return True, 0.0, 0.0, "all NaN"
    d = np.abs(n[m] - r[m])
    scale = np.abs(r[m])
    max_abs = float(d.max())
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(scale > 0, d / scale, np.where(d > 0, np.inf, 0.0))
    ok = bool(np.all(d <= atol + rtol * scale))
    return ok, max_abs, float(rel.max()), ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reference_dir")
    ap.add_argument("new_dir")
    ap.add_argument("--rtol", type=float, default=1e-10)
    ap.add_argument("--atol", type=float, default=0.0)
    ap.add_argument("--report-only", action="store_true", help="print the table, always exit 0")
    args = ap.parse_args()

    ref_files = sorted(glob.glob(os.path.join(args.reference_dir, "*.nc")))
    if not ref_files:
        sys.exit("no .nc files in " + args.reference_dir)
    all_ok = True
    print("{:<60} {:<28} {:>4} {:>12} {:>12}  {}".format("file", "variable", "ok", "max_abs", "max_rel", "note"))
    for rf in ref_files:
        name = os.path.basename(rf)
        nf = os.path.join(args.new_dir, name)
        if not os.path.exists(nf):
            print("{:<60} {:<28} {:>4}".format(name, "(file missing in new run)", "NO"))
            all_ok = False
            continue
        with xr.open_dataset(rf, decode_times=False) as R, xr.open_dataset(nf, decode_times=False) as N:
            names = sorted(set(R.variables) | set(N.variables))
            for v in names:
                if v not in R.variables or v not in N.variables:
                    where = "reference" if v not in R.variables else "new run"
                    print("{:<60} {:<28} {:>4} {:>12} {:>12}  missing in {}".format(name, v, "NO", "", "", where))
                    all_ok = False
                    continue
                ok, ma, mr, note = compare(R[v].values, N[v].values, args.rtol, args.atol)
                all_ok &= ok
                print("{:<60} {:<28} {:>4} {:>12.3g} {:>12.3g}  {}".format(name, v, "ok" if ok else "NO", ma, mr, note))
    for nf in sorted(glob.glob(os.path.join(args.new_dir, "*.nc"))):
        if not os.path.exists(os.path.join(args.reference_dir, os.path.basename(nf))):
            print("{:<60} (only in new run)".format(os.path.basename(nf)))
    print("\nPASS: all outputs agree within rtol={} atol={}".format(args.rtol, args.atol) if all_ok
          else "\nFAIL: some outputs differ (see the rows marked NO)")
    return 0 if (all_ok or args.report_only) else 1


if __name__ == "__main__":
    sys.exit(main())
