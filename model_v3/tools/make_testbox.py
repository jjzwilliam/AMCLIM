#!/usr/bin/env python
"""Cut AMCLIM input files down to small test boxes (Phase 0 of the v1.1 plan).

Walks the AMCLIM input directory, and for every netCDF file with a lat/lon grid
writes the same file restricted to each test box, keeping variable names,
attributes and all other dimensions (time, year, level, ...). Files for other
years are skipped. Files without a lat/lon grid are copied as they are.

Usage (on EULER, from anywhere):

    python make_testbox.py --input-dir /path/to/AMCLIM/input_files \
                           --output-dir /path/to/testbox_inputs \
                           --year 2018

    # only one box, or a box of your own (lat_min lat_max lon_min lon_max):
    python make_testbox.py ... --box igp
    python make_testbox.py ... --custom mybox 40 45 -95 -85

Output: <output-dir>/<box>/<same sub-folders and file names as the input>,
plus <output-dir>/report_<box>.csv listing, for every file, the grid index
range that was cut. All gridded files should show the same index range; the
script warns if they do not (that would mean the input files are not all on
the same grid, which the model assumes).

Boxes are defined by cell centres: a 0.5-degree cell is kept if its centre
lies inside [lat_min, lat_max] x [lon_min, lon_max]. Longitudes may be given
as -180..180; files stored as 0..360 are handled.
"""
import argparse
import csv
import os
import re
import shutil
import sys

import numpy as np
import xarray as xr

BOXES = {
    # name: (lat_min, lat_max, lon_min, lon_max)
    "igp": (28.0, 33.0, 70.0, 76.0),       # NW Indo-Gangetic Plain: urea, irrigation, heat
    "nweurope": (51.0, 55.0, -10.0, -2.0),  # NW Europe: grazing, manure, housing, storage
}

LAT_NAMES = ("lat", "latitude", "lats", "nlat", "y")
LON_NAMES = ("lon", "longitude", "lons", "nlon", "x")
YEAR_RE = re.compile(r"(?<!\d)(19[5-9]\d|20[0-9]\d)(?!\d)")


def find_dim(ds, names):
    for name in ds.dims:
        if name.lower() in names:
            return name
    return None


def other_year_in_name(fname, year):
    """True if the file name holds a year and none of them is the requested year."""
    years = YEAR_RE.findall(fname)
    return bool(years) and str(year) not in years


def grid_index(ds, latdim, londim, box):
    """Index arrays of the cells whose centres fall in the box."""
    lat_min, lat_max, lon_min, lon_max = box
    nlat, nlon = ds.sizes[latdim], ds.sizes[londim]
    note = ""
    if latdim in ds.coords:
        lat = np.asarray(ds[latdim].values, dtype=float)
    else:
        # no coordinate values: assume a global grid, north to south, cell centres
        dlat = 180.0 / nlat
        lat = 90.0 - dlat * (np.arange(nlat) + 0.5)
        note += "lat assumed global N->S; "
    if londim in ds.coords:
        lon = np.asarray(ds[londim].values, dtype=float)
    else:
        dlon = 360.0 / nlon
        lon = -180.0 + dlon * (np.arange(nlon) + 0.5)
        note += "lon assumed global from -180; "

    # if the coordinates are cell edges (e.g. 90, 89.5, ...), shift them to centres
    if nlat > 1 and np.isclose(np.abs(lat).max(), 90.0):
        lat = lat + 0.5 * (lat[1] - lat[0])
        note += "lat given as cell edges; "
    if nlon > 1 and (np.isclose(lon.min(), -180.0) or np.isclose(lon.min(), 0.0)):
        lon = lon + 0.5 * (lon[1] - lon[0])
        note += "lon given as cell edges; "

    lo0, lo1 = lon_min, lon_max
    if lon.max() > 180.0:  # file stored as 0..360
        lo0, lo1 = lo0 % 360.0, lo1 % 360.0
        note += "lon stored 0..360; "
    ilat = np.where((lat >= lat_min) & (lat <= lat_max))[0]
    if lo0 <= lo1:
        ilon = np.where((lon >= lo0) & (lon <= lo1))[0]
    else:  # box crosses the 0/360 seam
        ilon = np.concatenate([np.where(lon >= lo0)[0], np.where(lon <= lo1)[0]])
    return ilat, ilon, note.strip()


def cut_file(src, dst, box, writer, rel):
    with xr.open_dataset(src, decode_times=False, mask_and_scale=False) as ds:
        latdim, londim = find_dim(ds, LAT_NAMES), find_dim(ds, LON_NAMES)
        if latdim is None or londim is None:
            ds.close()
            shutil.copy2(src, dst)
            writer.writerow([rel, "copied (no lat/lon grid)", "", "", "", ""])
            return None
        ilat, ilon, note = grid_index(ds, latdim, londim, box)
        if len(ilat) == 0 or len(ilon) == 0:
            writer.writerow([rel, "SKIPPED: box outside grid", "", "", "", note])
            return None
        sub = ds.isel({latdim: ilat, londim: ilon}).load()
    enc = {}
    for v in sub.data_vars:
        e = {k: sub[v].encoding[k] for k in ("dtype", "_FillValue", "scale_factor", "add_offset")
             if k in sub[v].encoding}
        if sub[v].dtype.kind in "fiu":
            e.update(zlib=True, complevel=4)
        enc[v] = e
    sub.to_netcdf(dst, encoding=enc)
    key = (sub.sizes[latdim], sub.sizes[londim], int(ilat[0]), int(ilon[0]))
    writer.writerow([rel, "cut", "{}-{}".format(ilat[0], ilat[-1]), "{}-{}".format(ilon[0], ilon[-1]),
                     "{} x {}".format(len(ilat), len(ilon)), note])
    return key


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input-dir", required=True, help="AMCLIM input_files directory (CONFIG infile_path)")
    ap.add_argument("--output-dir", required=True, help="where the cut-outs are written")
    ap.add_argument("--year", type=int, default=2018, help="simulation year; files of other years are skipped")
    ap.add_argument("--box", choices=sorted(BOXES), action="append",
                    help="box to cut (repeatable); default: all predefined boxes")
    ap.add_argument("--custom", nargs=5, metavar=("NAME", "LAT_MIN", "LAT_MAX", "LON_MIN", "LON_MAX"),
                    help="an extra box of your own")
    ap.add_argument("--max-copy-mb", type=float, default=50.0,
                    help="files without a lat/lon grid larger than this are listed but not copied")
    ap.add_argument("--dry-run", action="store_true", help="list what would be done, write nothing")
    args = ap.parse_args()

    boxes = {b: BOXES[b] for b in (args.box or sorted(BOXES))}
    if args.custom:
        boxes[args.custom[0]] = tuple(float(x) for x in args.custom[1:])

    files = []
    for root, _, names in os.walk(args.input_dir):
        for n in sorted(names):
            if n.endswith((".nc", ".nc4", ".netcdf")):
                files.append(os.path.join(root, n))
    print("{} netCDF files under {}".format(len(files), args.input_dir))

    ok = True
    for bname, box in boxes.items():
        print("\n=== box {}: lat {}..{}, lon {}..{}".format(bname, *box))
        outroot = os.path.join(args.output_dir, bname)
        report = os.path.join(args.output_dir, "report_{}.csv".format(bname))
        keys = {}
        if not args.dry_run:
            os.makedirs(outroot, exist_ok=True)
        with open(os.devnull if args.dry_run else report, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "action", "lat_index", "lon_index", "cells", "note"])
            for src in files:
                rel = os.path.relpath(src, args.input_dir)
                if other_year_in_name(os.path.basename(src), args.year):
                    w.writerow([rel, "skipped (other year)", "", "", "", ""])
                    continue
                if args.dry_run:
                    print("  would cut " + rel)
                    continue
                dst = os.path.join(outroot, rel)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                try:
                    with xr.open_dataset(src, decode_times=False) as probe:
                        gridded = find_dim(probe, LAT_NAMES) and find_dim(probe, LON_NAMES)
                    if not gridded and os.path.getsize(src) > args.max_copy_mb * 1e6:
                        w.writerow([rel, "NOT copied (no grid, large)", "", "", "", ""])
                        print("  not copied (no grid, {:.0f} MB): {}".format(os.path.getsize(src) / 1e6, rel))
                        continue
                    key = cut_file(src, dst, box, w, rel)
                    print("  done " + rel)
                    if key is not None:
                        keys.setdefault(key, []).append(rel)
                except Exception as exc:  # keep going, report at the end
                    ok = False
                    w.writerow([rel, "ERROR: {}".format(exc), "", "", "", ""])
                    print("  ERROR {}: {}".format(rel, exc))
        if len(keys) > 1:
            ok = False
            print("\nWARNING: gridded files were cut at different index ranges "
                  "(cells_lat, cells_lon, first_lat_index, first_lon_index).\n"
                  "AMCLIM reads all inputs by array index, so files on different grids or longitude\n"
                  "conventions (-180..180 vs 0..360, see the note column of the report) would be\n"
                  "misaligned in the model itself. Please check these before running the boxes:")
            for k, v in keys.items():
                print("  {}: {} files, e.g. {}".format(k, len(v), v[0]))
        if not args.dry_run:
            size = sum(os.path.getsize(os.path.join(r, n)) for r, _, ns in os.walk(outroot) for n in ns)
            print("box {}: {:.1f} MB written, report in {}".format(bname, size / 1e6, report))

    print("\nAll files consistent." if ok else "\nFinished with warnings or errors: see the messages and reports above.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
