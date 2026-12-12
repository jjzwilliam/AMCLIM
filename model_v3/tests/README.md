# Regression test on small test boxes (AMCLIM v1.1, Phase 0)

The regression test checks that a code change that should not change results really doesn't.
It runs the model on two small cut-outs of the inputs and compares every daily output with a
reference run made with the unchanged code.

AMCLIM's grid cells don't exchange anything sideways, so a box of cells behaves like the same
cells in a global run. The one exception is `FUNC.field_var_fill`, which fills missing met
values with the mean over the domain. In a box that is the box mean, so the reference for a
box always comes from a box run, never from a global run.

## Boxes

| Box | Area | Cells | Default cases |
| --- | --- | --- | --- |
| `igp` | 28–33°N, 70–76°E | 10 × 12 | chemical fertiliser: wheat urea surf and disk, rice urea surf, wheat ammonium surf |
| `nweurope` | 51–55°N, 10°W–2°W | 8 × 16 | housing and storage for PIG1 and DAIRY_CATTLE; dairy slurry spreading; grazing for beef (mixed) and sheep (grassland) |

## Steps

1. Cut the inputs once (on EULER):

   ```
   python tools/make_testbox.py --input-dir <infile_path> --output-dir <scratch>/testbox --year 2010
   ```

2. Make the reference with the code before the change:

   ```
   git checkout <reference commit>
   python tests/run_testbox.py --input-dir <scratch>/testbox/igp --output-dir <runs>/igp_ref
   python tests/run_testbox.py --input-dir <scratch>/testbox/nweurope --output-dir <runs>/nweurope_ref
   ```

3. Run the changed code the same way into `<runs>/igp_new` and `<runs>/nweurope_new`, then compare:

   ```
   python tests/compare_outputs.py <runs>/igp_ref <runs>/igp_new
   python tests/compare_outputs.py <runs>/nweurope_ref <runs>/nweurope_new
   ```

   A refactor must print `PASS` (default tolerance: relative 1e-10). For a physics change or bug
   fix, add `--report-only` and put the table in the pull request.

`run_testbox.py` sets the model's paths, year and grid size through environment variables
(`AMCLIM_INPUT_PATH`, `AMCLIM_OUTPUT_PATH`, `AMCLIM_YEAR`, `AMCLIM_NLAT`, `AMCLIM_NLON`,
`AMCLIM_LAT_NORTH`, `AMCLIM_LON_WEST`; see `CONFIG/config.py`). When they are not set, the
model runs globally exactly as before. It needs no MPI.

`--bands N` runs each LAND case as N latitude bands, one after the other, as N MPI ranks would,
and joins the outputs. With `--balance`, the bands are sized to hold about the same number of
active cells, as `amclim_run.py` does by default (`MODULES/BANDS.py`); without it, they are equal
(the last band takes any rows left over). Cells are independent, so a banded run gives the same
outputs as a one-band run: use it to check that a change keeps that, for example
`--bands 3 --balance` on either box.

`tools/env_report.py` prints the Python environment (versions of NumPy, xarray, and so on).

## Running a main script on a box

The main scripts need MPI. To run one on a box in a single process, put the stand-in
`tests/mpi_stub` on the Python path and set the same variables as `run_testbox.py`, for example:

```
cd model_v3
AMCLIM_INPUT_PATH=<testbox>/igp AMCLIM_OUTPUT_PATH=<runs>/main_igp AMCLIM_YEAR=2010 \
AMCLIM_NLAT=10 AMCLIM_NLON=12 AMCLIM_LAT_NORTH=33.0 AMCLIM_LON_WEST=70.0 \
PYTHONPATH=tests/mpi_stub python amclim_run.py chemfert --crops wheat
```

## Urease scheme

The urease scheme (v1.1, `CONFIG_urease` in `CONFIG/config.py`, off by default) can be switched on
for a run without editing the config by setting `AMCLIM_UREASE=1`, for example:

```
AMCLIM_UREASE=1 python tests/run_testbox.py --input-dir <scratch>/testbox/igp --output-dir <runs>/igp_urease
```

With the scheme on, chemical urea cases also save `o_ureaseM`, the daily mean urease factor M in the
0–2 cm layer. With it off, the outputs must be identical to the run before the scheme was added.
