#!/usr/bin/env python
"""Run AMCLIM on a test box (Phase 0 regression test of the v1.1 plan).

Runs the model modules on a small cut-out of the inputs (made with tools/make_testbox.py)
without MPI, in one process, and writes every daily output array of each case to
<output-dir>/<case>.nc. Two runs (old code, new code) are then compared with
tests/compare_outputs.py.

Usage (from anywhere):

    python tests/run_testbox.py --input-dir <testbox>/igp --output-dir <runs>/igp_ref --year 2010
    python tests/run_testbox.py ... --cases chemfert:wheat:urea:surf grazing:BEEF_CATTLE:mixed

Cases (default: the set for the box, see DEFAULT_CASES):
    chemfert:<crop>:<ammonium|urea|nitrate>:<surf|disk|injection>
    housing:<livestock key of amclim_run.py housing, e.g. PIG1, POULTRY1, DAIRY_CATTLE>
    manure:<livestock>:<prodsyst>:<mms_cat>:<liquid|solid>:<surf|disk|injection>
        (needs the housing case of that livestock first, in the same output directory)
    grazing:<livestock>:<grassland|mixed>

--bands N runs each LAND case as N latitude bands (as N MPI ranks would) and joins the outputs;
--balance sizes the bands by active cells, as amclim_run.py does.
Gap-filled met values use the mean of the band, so compare a banded run with a banded run.

The model reads its paths, year and grid size from environment variables set here
(see CONFIG/config.py), so this script must set them before the model is imported.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np

MODEL_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DEFAULT_CASES = {
    "igp": ["chemfert:wheat:urea:surf", "chemfert:wheat:urea:disk", "chemfert:rice:urea:surf",
            "chemfert:wheat:ammonium:surf"],
    "nweurope": ["housing:PIG1", "housing:DAIRY_CATTLE",
                 "manure:DAIRY_CATTLE:mixed:MMS_indoor:liquid:surf",
                 "grazing:BEEF_CATTLE:mixed", "grazing:SHEEP:grassland"],
}

TECHS = {"surf", "disk", "injection"}


def grid_of_box(input_dir):
    """Size and first row/column labels of the box, from one of its soil files."""
    import xarray as xr
    f = sorted(glob.glob(os.path.join(input_dir, "soil_data", "*.nc")))[0]
    with xr.open_dataset(f) as ds:
        lat = [d for d in ds.dims if d.lower().startswith("lat")][0]
        lon = [d for d in ds.dims if d.lower().startswith("lon")][0]
        return ds.sizes[lat], ds.sizes[lon], float(ds[lat][0]), float(ds[lon][0])


def save_outputs(obj, path, extra=None):
    """Write every o_* array of a model object (and any extra arrays) to one netCDF file."""
    import xarray as xr
    data = {}
    for name, val in sorted(vars(obj).items()):
        if name.startswith("o_") and isinstance(val, np.ndarray) and val.ndim >= 1:
            data[name] = (["d{}_{}".format(i, n) for i, n in enumerate(val.shape)], np.asarray(val, dtype="f8"))
    for name, val in (extra or {}).items():
        val = np.asarray(val, dtype="f8")
        data[name] = (["d{}_{}".format(i, n) for i, n in enumerate(val.shape)], val)
    xr.Dataset(data).to_netcdf(path)
    return len(data)


def land_inputs(CONFIG, psize=None):
    # input arrays of one rank: its latitude band only, as in amclim_run.py
    shape = (CONFIG.Days * 2, psize or CONFIG.CONFIG_lats, CONFIG.CONFIG_lons)
    z = lambda: np.zeros(shape)
    return dict(manure_added=z(), urea_added=z(), UA_added=z(), avail_N_added=z(), resist_N_added=z(),
                unavail_N_added=z(), TAN_added=z(), NO3_added=z(), water_added=z())


class _Stitched:
    """o_* arrays of several latitude-band runs joined along the latitude axis (axis 1)."""
    def __init__(self, sims):
        def rows(sim): return sim.plat2 - sim.plat1
        for name in vars(sims[0]):
            val = getattr(sims[0], name)
            if name.startswith("o_") and isinstance(val, np.ndarray) and val.ndim >= 2 and val.shape[1] == rows(sims[0]):
                setattr(self, name, np.concatenate([getattr(s, name) for s in sims], axis=1))


def run_case(case, outdir, bands=1, balance=False):
    import CONFIG.config as CONFIG
    import MODULES.LAND as LAND
    from MODULES.BANDS import even_bands, balanced_bands
    kind, *a = case.split(":")
    out = os.path.join(outdir, case.replace(":", ".") + ".nc")
    nlat = CONFIG.CONFIG_lats

    def banded(run_one, active=None):
        # one run per latitude band, as the MPI ranks do; joined for the comparison
        rows = balanced_bands(active, bands) if balance and active is not None else even_bands(nlat, bands)
        if bands > 1:
            print("Rows of the bands:", rows)
        sims = [run_one(prank, rr) for prank, rr in enumerate(rows)]
        return sims[0] if bands == 1 else _Stitched(sims)

    if kind == "chemfert":
        crop, fert, tech = a
        assert tech in TECHS, tech
        def one(prank, rows):
            psize = rows[1] - rows[0]
            sim = LAND.LAND_module(prank=prank, psize=psize, rows=rows, fert_type="mineral", pH_value=7.0,
                                   **land_inputs(CONFIG, psize))
            sim.main(tech, crop, fert, 0, CONFIG.Days * 2, sim_type="base", output_stat=True, quality_check=True)
            return sim
        return save_outputs(banded(one, LAND.chemfert_active_map(crop)), out)
    if kind == "manure":
        livestock, prodsyst, mmscat, phase, tech = a
        manure_types = {"liquid": "slurry", "solid": "solid manure"}
        def one(prank, rows):
            psize = rows[1] - rows[0]
            sim = LAND.LAND_module(prank=prank, psize=psize, rows=rows, fert_type="manure",
                                   pH_value=LAND.pH_info[livestock], **land_inputs(CONFIG, psize))
            sim.main(tech, None, None, 0, CONFIG.Days * 2, manure_types[phase], livestock, prodsyst, mmscat, phase,
                     sim_type="base", output_stat=True, quality_check=True)
            return sim
        return save_outputs(banded(one, LAND.manure_active_map(livestock, prodsyst, mmscat, phase)), out)
    if kind == "grazing":
        livestock, prodsyst = a
        def one(prank, rows):
            psize = rows[1] - rows[0]
            sim = LAND.LAND_module(prank=prank, psize=psize, rows=rows, fert_type="manure", pH_value=7.0,
                                   grazing=True, **land_inputs(CONFIG, psize))
            sim.grazing_main(livestock_name=livestock, production_system=prodsyst,
                             start_day_idx=0, end_day_idx=CONFIG.Days, stat=True)
            return sim
        return save_outputs(banded(one, LAND.grazing_active_map(livestock, prodsyst)), out)
    if kind == "housing":
        # run housing + storage as amclim_run.py does; it writes its own files to output_path
        (livestock,) = a
        import amclim_run
        amclim_run.run_housing(livestock)
        return -1
    raise ValueError("unknown case " + case)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input-dir", required=True, help="one box of the cut-outs, e.g. testbox/igp")
    ap.add_argument("--output-dir", required=True, help="where this run's outputs go (created)")
    ap.add_argument("--year", type=int, default=2010)
    ap.add_argument("--cases", nargs="+", help="cases to run (default: the box's DEFAULT_CASES)")
    ap.add_argument("--bands", type=int, default=1,
                    help="run each LAND case as this many latitude bands, as the MPI ranks do, and join them")
    ap.add_argument("--balance", action="store_true",
                    help="with --bands: bands with about the same number of active cells (MODULES/BANDS.py)")
    args = ap.parse_args()

    box = os.path.basename(os.path.normpath(args.input_dir))
    cases = args.cases or DEFAULT_CASES.get(box)
    if not cases:
        sys.exit("no default cases for box '{}': give --cases".format(box))
    os.makedirs(args.output_dir, exist_ok=True)

    nlat, nlon, lat0, lon0 = grid_of_box(args.input_dir)
    # outputs written by the model's own writers (housing, storage) exactly as computed, so that runs
    # can be compared bit for bit; set AMCLIM_OUTPUT_DTYPE=float32 to check the production setting
    os.environ.setdefault("AMCLIM_OUTPUT_DTYPE", "float64")
    os.environ.update(AMCLIM_INPUT_PATH=os.path.abspath(args.input_dir),
                      AMCLIM_OUTPUT_PATH=os.path.abspath(args.output_dir),
                      AMCLIM_YEAR=str(args.year), AMCLIM_NLAT=str(nlat), AMCLIM_NLON=str(nlon),
                      AMCLIM_LAT_NORTH=str(lat0), AMCLIM_LON_WEST=str(lon0))
    sys.path.insert(0, MODEL_DIR)
    os.chdir(MODEL_DIR)
    print("box {}: {} x {} cells, first row {}, first column {}, year {}".format(box, nlat, nlon, lat0, lon0, args.year))

    failed = []
    for case in cases:
        t0 = time.time()
        print("\n##### " + case, flush=True)
        try:
            n = run_case(case, args.output_dir, args.bands, args.balance)
            print("##### {} done in {:.1f} min ({} arrays)".format(case, (time.time() - t0) / 60, n), flush=True)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            failed.append(case)
            print("##### {} FAILED: {}".format(case, exc), flush=True)
    if failed:
        sys.exit("failed cases: " + ", ".join(failed))


if __name__ == "__main__":
    main()
