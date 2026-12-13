# Changelog

Changes to AMCLIM, newest first. Each entry links to the pull request with the details and the
before/after checks. v1.0 is kept as the tag and release
[`AMCLIM_v1.0`](https://github.com/jjzwilliam/AMCLIM/releases/tag/AMCLIM_v1.0).

## v1.1.0 (in development, branch `develop_hr`)

v1.1 starts from `develop_hr`: v1.0 plus the 2023 runoff/evaporation correction (ERA5 runoff and
evaporation read as hourly values) and the EULER set-up.

### Added

- **Run monitoring in the job log** (Phase 4e, [#16](https://github.com/jjzwilliam/AMCLIM/pull/16);
  no change in results). `MODULES/MONITOR.py` writes timestamped lines:
  - at the start, the module, the year, the number of ranks, the host, the Slurm job and the
    `AMCLIM_*` settings;
  - every 30 simulated days, a progress line from rank 0 with the minutes so far, the time spent
    reading met files and the current and peak memory (`CONFIG_progress_days`,
    `AMCLIM_PROGRESS_DAYS`; 0 switches it off);
  - at the end of each case (a crop, fertiliser and method; a storage category; a house), a summary
    with the slowest rank's met-read, write and other time, and the peak memory of the largest rank
    and of all ranks.

  Met files are now read when a day is asked for rather than lazily, so that the read time can be
  counted. A large share of time on met reads means the run is waiting on the file system.
- **Urease scheme** ([#4](https://github.com/jjzwilliam/AMCLIM/pull/4)). The urease factor M
  (`MODULES/UREASE.py`) limits the hydrolysis of chemical urea fertiliser in LAND. It is off by
  default: switch it on with `CONFIG_urease = True` in `CONFIG/config.py`, or `AMCLIM_UREASE=1`
  for a single run. With the scheme on, the chemfert main script writes the daily mean M of the
  0–2 cm layer (`ureaseM`) and names its files `urease.<crop>...`.
- **Regression test** ([#1](https://github.com/jjzwilliam/AMCLIM/pull/1)). `tools/make_testbox.py`
  cuts the inputs to small test boxes (NW Indo-Gangetic Plain, NW Europe), `tests/run_testbox.py`
  runs the modules on a box without MPI, and `tests/compare_outputs.py` compares two runs. See
  `model_v3/tests/README.md`.
- **Domain and path settings from environment variables** ([#1](https://github.com/jjzwilliam/AMCLIM/pull/1)):
  `AMCLIM_INPUT_PATH`, `AMCLIM_OUTPUT_PATH`, `AMCLIM_YEAR`, `AMCLIM_NLAT`, `AMCLIM_NLON`,
  `AMCLIM_LAT_NORTH`, `AMCLIM_LON_WEST`. When they are not set, the model runs globally as before.
- **Machine settings without editing the config** ([#5](https://github.com/jjzwilliam/AMCLIM/pull/5)): `AMCLIM_MACHINE` chooses the machine,
  and `CONFIG/machines.yaml` (see `CONFIG/machines.example.yaml`) adds or overrides machine paths.
- **Version string** ([#2](https://github.com/jjzwilliam/AMCLIM/pull/2)): `AMCLIM_VERSION` in
  `CONFIG/config.py`, written as `model_version` into every output file.
- **Single-process MPI stand-in** for running the main scripts on a test box
  ([#2](https://github.com/jjzwilliam/AMCLIM/pull/2)): `tests/mpi_stub`.

### Fixed (results change)

- **Grazing spots start clean** (Phase 4 fix). The grazing scheme simulates each day's urine and dung
  deposit as its own spot for 60 days. Three things leaked from one spot into the next: the FYM manure
  mass (never reset, so it grew with every spot), the manure water pools, and the urine-patch soil
  moisture. They are now reset on the deposit day (urine-patch moisture to that day's soil moisture).
  Within a spot, dung now builds up in its own pool (it was added to a pool grazing never fills), and
  the manure water carries over from one hour to the next across midnight (it restarted at 0 each
  day). On the NW Europe test box, grazing NH3 falls by 15% (beef cattle) and 10% (sheep): NH3 from
  FYM falls by about 80%, NH3 from dung pats more than doubles, and urine-patch NH3 is unchanged.
- **Dry-soil corrections in the subsoil** ([#9](https://github.com/jjzwilliam/AMCLIM/pull/9)). When a soil layer is too dry, LAND limits
  diffusion of TAN, NH3 gas and urea between layers. These limits used the moisture of the ERA5 level
  (`theta[llidx]`), so the 0–2 and 2–7 cm layers shared one value; they now use the layer's own
  moisture `theta[ll]`, like the transport they correct. Upward TAN and NH3 diffusion out of the
  2–7 cm layer is now limited too (before, only the 7–14 cm layer was). On the test boxes, domain NH3
  changes by less than 0.002% and NH3 per cell by at most 0.04%.
- **Urea hydrolysis moisture** ([#3](https://github.com/jjzwilliam/AMCLIM/pull/3)). Hydrolysis in the
  2–7 cm and 7–14 cm layers used the moisture of the layer above. It now uses the layer's own
  moisture `theta[ll]`, like nitrification. On the IGP test box, NH3 from urea changes by +1.3%
  (broadcast) and +13% (disk incorporation).
- **Open manure storage weather** ([#3](https://github.com/jjzwilliam/AMCLIM/pull/3)). Open storage
  and lagoons read the hourly met files by day index, so every day took one hour from early
  January, and evaporation and rain were divided by 24. They now read the 24 hourly values of each
  day. On the NW Europe test box, NH3 from open liquid storage rises by about 65%.

### Changed

- **Met files read once per run** (Phase 4e). LAND keeps the hourly met values of the active cells in
  memory (`MetCache`, up to `CONFIG_met_cache_mb` = 4000 MB per rank, `AMCLIM_MET_CACHE_MB`), so the six
  cases of a chemfert crop (two fertilisers × three methods), the storage categories of a manure run and
  the second simulated year no longer read the files again. On the test boxes the met reads drop from
  32,120 to 4,015 for a dairy manure run and by the same factor of 8 for a crop. Grazing in one pass reads
  each day once anyway and keeps nothing. Outputs are identical. On EULER the runs were waiting on the
  shared filesystem for about three quarters of their time, so this mainly shortens that wait.
- **Lighter output files** (Phase 4d; results rounded). The daily output fields are written as
  float32 at zlib level 4 instead of float64 at level 9 (`CONFIG_output_dtype`,
  `CONFIG_output_complevel`, or `AMCLIM_OUTPUT_DTYPE` and `AMCLIM_OUTPUT_COMPLEVEL`). Values keep about
  7 significant digits (largest relative change on the test boxes 6e-8). For one global daily field,
  writing takes about 6 s instead of 125 s and the file is about half the size. Files that LAND reads
  back as input (`*.manureapp.nc`, `chemfertinfo.*.nc`) stay float64, so LAND results do not change.
  `tests/run_testbox.py` writes float64 unless `AMCLIM_OUTPUT_DTYPE` is set, so test runs still
  compare bit for bit.
- **Only cells with N input, and balanced MPI bands** (Phase 4c). LAND now computes only the cells
  of a rank's band where N is applied (fertiliser, manure or grazing excreta), not every land and
  ocean cell of the band, and each rank gets a band with about the same number of such cells instead
  of an equal number of rows (`MODULES/BANDS.py`). Outputs are identical, except that the urease
  factor M is now NaN in cells with no N applied. `AMCLIM_ACTIVE_CELLS=0` and
  `AMCLIM_BALANCE_BANDS=0` switch these off. The number of ranks no longer has to divide the number
  of rows. The test boxes are almost fully cropped, so they barely gain; in a global run most cells of
  a band are ocean or carry no crop, and the slowest rank no longer has a band full of cropland.
- **Grazing spots simulated together** (Phase 4b). The 60 spots that are alive on a day (one per
  deposit day) are one extra array dimension, so a grazing run goes through the days and hours once
  instead of once per spot. Results are the same as before to round-off (relative difference below
  1e-10). On the NW Europe test box a beef cattle run takes 66 s instead of 843 s; peak memory goes
  from 254 MB to 379 MB, about 1 MB more per grid cell. `CONFIG_grazing_spots_per_pass` (environment
  variable `AMCLIM_GRAZING_SPOTS_PER_PASS`) runs the spots in passes of that many to use less memory;
  0, the default, runs all of them together.
- **Less memory and time per rank** ([#10](https://github.com/jjzwilliam/AMCLIM/pull/10)). LAND builds the fertiliser timing, soil pH and
  grazing-temperature arrays for the rank's latitude band only, not for the whole globe (in a global
  run each was a 730 × 360 × 720 array of 1.5 GB in every rank); the soil pH after application is six
  shifted assignments instead of a loop over all days; the flux limiter and other hourly helpers skip
  `np.nan_to_num`'s per-call overhead. `tests/run_testbox.py --bands N` runs LAND cases as N latitude
  bands. `field_var_fill` (gap filling of met fields) works on NumPy arrays. No change in results; on the
  test boxes a chemical fertiliser run takes 29 s instead of 50 s and dairy housing and storage 46 s
  instead of 89 s.
- **One run script** ([#8](https://github.com/jjzwilliam/AMCLIM/pull/8)): `amclim_run.py chemfert|manure|grazing|housing ...` runs every
  module; `MODULES/OUTPUT.py` (`write_output`) gathers and writes the daily fields for all LAND runs,
  replacing the copied gather/write blocks; housing and storage cases are a table instead of 14
  copied branches. The old main scripts call `amclim_run.py`, so job scripts keep working. Output
  files are the same (only the extra spaces in the `description` attribute are gone).
- **Shared transport in LAND** ([#7](https://github.com/jjzwilliam/AMCLIM/pull/7)): one
  `solute_transport` step for urea and NO3 in the three soil layers and one `TAN_subsoil_step` for
  TAN in the 2–7 and 7–14 cm layers replace eight copied blocks in `land_sim`. No change in results.
- **One input layer** ([#6](https://github.com/jjzwilliam/AMCLIM/pull/6)): `MetReader` in
  `INPUT/input.py` gives the hourly met data of a day to LAND, MMS and HOUSING; static input files
  are read once per run (`open_static`); the 10-day minimum temperature for grazing is computed once.
  No change in results.
- **PARAMETERS split by topic** ([#5](https://github.com/jjzwilliam/AMCLIM/pull/5)): `params_physics.py` (shared physics and chemistry),
  `params_land.py` (soils and crops) and `params_livestock.py` (excretion, housing, storage).
  `MODULES/PARAMETERS.py` imports all three, so every name is still available from it.
- Grid sizes and coordinates in the main scripts and modules come from `CONFIG` instead of
  hard-coded 360/720 and 365/730 ([#2](https://github.com/jjzwilliam/AMCLIM/pull/2)).

### Removed

- The STREAM daily-data path; met data must be hourly ([#2](https://github.com/jjzwilliam/AMCLIM/pull/2)).
- Unused scripts (`AMCLIM-mpi-main.py`, `AMCLIM-LAND-manurefert-main2.py`,
  `AMCLIM-LAND-grazing-main-backup.py`, `MODULES/test.py`), commented-out code and debug prints
  ([#2](https://github.com/jjzwilliam/AMCLIM/pull/2)).

### Not changed

Pull requests marked "no change in results" reproduce the previous outputs exactly on both test
boxes (maximum difference 0).
