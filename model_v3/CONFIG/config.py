import numpy as np
import sys
import os
from pathlib import Path

## model version, written into every output file
AMCLIM_VERSION = "1.1.0-dev"

## machine (input and output paths): JASMIN, ARCHER, EULER, or one added in a machines file (see below);
## set by the environment variable AMCLIM_MACHINE, otherwise the default here (met data must be hourly)
CONFIG_machine = os.environ.get("AMCLIM_MACHINE", 'EULER')

CONFIG_inputpathdict = {
        "JASMIN": '/gws/nopw/j04/macaque/JJz/jjz_virtual_env/working_directory/new_AMCLIM/AMCLIM/input_files/',
        "ARCHER": '/work/n02/n02/jjz/working_dir/AMCLIM/input_files/',
        "EULER": '/cluster/work/winkel/JJz/PhD/AMCLIM/input_files/',
}

CONFIG_outputpathdict = {
        "JASMIN": '/gws/nopw/j04/macaque/JJz/jjz_virtual_env/working_directory/new_AMCLIM/AMCLIM/outputs/output_ncfiles/',
        "ARCHER": '/work/n02/n02/jjz/working_dir/AMCLIM/outputs/output_ncfiles/',
        "EULER": '/cluster/work/winkel/JJz/PhD/AMCLIM/outputs/output_ncfiles/'
}

## optional machines file (YAML) that adds or overrides machines without editing this file:
## CONFIG/machines.yaml, or the file named by AMCLIM_MACHINES_FILE (see CONFIG/machines.example.yaml)
def _read_machines_file(path):
    if not os.path.isfile(path):
        return
    import yaml
    with open(path) as fyaml:
        machines = yaml.safe_load(fyaml) or {}
    for machine, paths in machines.items():
        CONFIG_inputpathdict[machine] = paths["input"]
        CONFIG_outputpathdict[machine] = paths["output"]

_read_machines_file(os.environ.get("AMCLIM_MACHINES_FILE",
                    os.path.join(os.path.dirname(os.path.abspath(__file__)), "machines.yaml")))
if CONFIG_machine not in CONFIG_inputpathdict:
    raise ValueError("Unknown machine '"+str(CONFIG_machine)+"': set AMCLIM_MACHINE to one of "+
                     str(sorted(CONFIG_inputpathdict))+" or add it to CONFIG/machines.yaml")

infile_path = CONFIG_inputpathdict[CONFIG_machine]
output_path = CONFIG_outputpathdict[CONFIG_machine]

sim_year = 2010

## optional overrides from environment variables (used by the regression tests in tests/);
## when they are not set, nothing changes
infile_path = os.path.join(os.environ.get("AMCLIM_INPUT_PATH", infile_path), "")
output_path = os.path.join(os.environ.get("AMCLIM_OUTPUT_PATH", output_path), "")
sim_year = int(os.environ.get("AMCLIM_YEAR", sim_year))

## urease scheme (v1.1): the urease factor M limits the hydrolysis of chemical urea fertiliser
## in LAND (see MODULES/UREASE.py). False: hydrolysis as in v1.0.
## Can also be switched on with the environment variable AMCLIM_UREASE=1.
CONFIG_urease = False
CONFIG_urease = os.environ.get("AMCLIM_UREASE", str(CONFIG_urease)).strip().lower() in ("1", "true", "yes", "on")
## LAND: compute only the cells of a rank's band where N is applied (fertiliser, manure or grazing
## excreta). Outputs are the same as a run over every cell, except the urease factor M, which is NaN
## in cells with no N applied. False: every cell of the band, as before. Environment variable
## AMCLIM_ACTIVE_CELLS=0 switches it off.
CONFIG_active_cells = os.environ.get("AMCLIM_ACTIVE_CELLS", "1").strip().lower() in ("1", "true", "yes", "on")
## MPI: give each rank a band of rows with about the same number of active cells (MODULES/BANDS.py),
## instead of bands of equal size. Needs CONFIG_active_cells. Results are the same either way.
## Environment variable AMCLIM_BALANCE_BANDS=0 switches it off.
CONFIG_balance_bands = os.environ.get("AMCLIM_BALANCE_BANDS", "1").strip().lower() in ("1", "true", "yes", "on")
## LAND: memory per rank (MB) for keeping the hourly met values of the active cells, so that the cases
## of one run (fertiliser types and methods, storage categories) and the second simulated year read the
## met files once instead of once per case and year. About 0.4 MB per active cell for a year; when the
## limit is reached, the rest is read from the files as before. 0 switches it off. Results are the same.
## Environment variable AMCLIM_MET_CACHE_MB overrides it.
CONFIG_met_cache_mb = int(os.environ.get("AMCLIM_MET_CACHE_MB", "4000"))
## Output files: data type and zlib level of the daily fields (MODULES/OUTPUT.output_encoding). float32
## keeps about 7 significant digits; "float64" writes them exactly as computed (v1.0 wrote float64 at
## level 9). Files that LAND reads back as input (manureapp, chemfertinfo) stay float64.
## Environment variables AMCLIM_OUTPUT_DTYPE and AMCLIM_OUTPUT_COMPLEVEL override them.
CONFIG_output_dtype = os.environ.get("AMCLIM_OUTPUT_DTYPE", "float32")
CONFIG_output_complevel = int(os.environ.get("AMCLIM_OUTPUT_COMPLEVEL", "4"))
## grazing: deposit days (spots) simulated together in one pass over the days. 0 means all of them,
## which reads the met data least often; memory for the spot arrays grows with min(this, 60), about
## 1 MB per grid cell at 60, so a smaller value (e.g. 15) lowers memory per rank for a few more reads
CONFIG_grazing_spots_per_pass = int(os.environ.get("AMCLIM_GRAZING_SPOTS_PER_PASS", "0"))
## a progress line in the log every this many simulated days (MODULES/MONITOR.py); 0 switches it off.
## Environment variable AMCLIM_PROGRESS_DAYS overrides it.
CONFIG_progress_days = int(os.environ.get("AMCLIM_PROGRESS_DAYS", "30"))
## daily simulation or hourly simulation
nhours = 24
## currently not consider leap year
Days = 365
Hours = nhours * Days
CONFIG_time = Days
timestep = 1

## resolution; e.g. 0.5 degree
CONFIG_dlat = 0.5
CONFIG_dlon = 0.5

## lat/lon dimensions; global by default, or a sub-domain (e.g. a test box) set by
## AMCLIM_NLAT/AMCLIM_NLON and the labels of its first row/column, AMCLIM_LAT_NORTH/AMCLIM_LON_WEST
CONFIG_lats = int(os.environ.get("AMCLIM_NLAT", int(180.0/CONFIG_dlat)))
CONFIG_lons = int(os.environ.get("AMCLIM_NLON", int(360.0/CONFIG_dlon)))
CONFIG_lat_north = float(os.environ.get("AMCLIM_LAT_NORTH", 90.0))
CONFIG_lon_west = float(os.environ.get("AMCLIM_LON_WEST", -180.0))

## array dimensions;
CONFIG_mtrx = (CONFIG_time,CONFIG_lats,CONFIG_lons)
CONFIG_mtrx2 = (CONFIG_time*2,CONFIG_lats,CONFIG_lons)

## define months info
Months_name = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul',
        'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
Months_days = [31,28,31,30,31,30,31,31,30,31,30,31]
Months_idx = [0,31,59,90,120,151,181,212,243,273,304,334,365]

## specify livestock type and production sytem
## livestock_list = ['BEEF_CATTLE','DAIRY_CATTLE','OTHER_CATTLE','PIG','MARKET_SWINE','BREEDING_SWINE','SHEEP','GOAT','POULTRY','BUFFALO']

## level index: 
## PIG: industrial-0; intermediate-1, backyard-2
## BEEF: grassland-0; mixed-1
## DAIRY: grassland-0; mixed-1
## OTHER CATTLE: grassland-0; mixed-1
## SHEEP: grassland-0; mixed-1
## POULTRY: broiler-0, layer-1, backyard-2
CONFIG_production_system_dict = {
        'PIG':['industrial','intermediate','backyard'],
        'BEEF_CATTLE':['grassland','mixed',None],
        'DAIRY_CATTLE':['grassland','mixed',None],
        'OTHER_CATTLE':['grassland','mixed',None],
        'FEEDLOT_CATTLE':['feedlot',None,None],
        'BUFFALO_BEEF':['grassland','mixed',None],
        'BUFFALO_DAIRY':['grassland','mixed',None],
        'SHEEP':['grassland','mixed',None],
        'GOAT':['grassland','mixed',None],
        'POULTRY':['broiler','layer','backyard']
        }
## manure N to land production systems
CONFIG_livestock_prodsyst_Nappland_lict = {
        'PIG':['industrial','intermediate','backyard'],
        'BEEF_CATTLE':['mixed'],
        'DAIRY_CATTLE':['mixed'],
        'OTHER_CATTLE':['mixed'],
        'FEEDLOT_CATTLE':['feedlot'],
        'BUFFALO_BEEF':['mixed'],
        'BUFFALO_DAIRY':['mixed'],
        'SHEEP':['mixed'],
        'GOAT':['mixed'],
        'POULTRY':['broiler','layer','backyard']
        }
## housing_system: 1. enclosed building with pit (or without pit) 2. open/naturally ventilated barn 3. poultry houses
## housing_system_list = ['slat/pit house','barn','poultry_house','bck_poultry']
CONFIG_housing_system_dict = {
        'PIG':['enclosed','naturally ventilated','naturally ventilated'],
        'BEEF_CATTLE':[None,'naturally ventilated',None],
        'DAIRY_CATTLE':[None,'naturally ventilated',None],
        'OTHER_CATTLE':[None,'naturally ventilated',None],
        'FEEDLOT_CATTLE':['enclosed',None,None],
        'BUFFALO_BEEF':[None,'naturally ventilated',None],
        'BUFFALO_DAIRY':[None,'naturally ventilated',None],
        'SHEEP':[None,'naturally ventilated',None],
        'GOAT':[None,'naturally ventilated',None],
        'POULTRY':['enclosed','enclosed','naturally ventilated']
        }

CONFIG_animal_file_dict = {
        'PIG':'piginfo_faogleam.nc',
        'BEEF_CATTLE':'beefinfo_faogleam.nc',
        'DAIRY_CATTLE':'dairyinfo_faogleam.nc',
        'OTHER_CATTLE':'otherdairyinfo_faogleam.nc',
        'FEEDLOT_CATTLE':'feedlotcattleinfo_faogleam.nc',
        'BUFFALO_BEEF':'buffalo_beefinfo_faogleam.nc',
        'BUFFALO_DAIRY':'buffalo_dairyinfo_faogleam.nc',
        'SHEEP':'sheepinfo_faogleam.nc',
        'GOAT':'goatsinfo_faogleam.nc',
        'POULTRY':'chickeninfo_faogleam.nc'
        }
CONFIG_livestockNfactorfile = 'livestockN_factor_updated.nc'

CONFIG_MMS_file_dict = {
        'PIG':'pigmms_faogleam.nc',
        'BEEF_CATTLE':'beefmms_faogleam.nc',
        'DAIRY_CATTLE':'dairymms_faogleam.nc',
        'OTHER_CATTLE':'otherdairymms_faogleam.nc',
        'FEEDLOT_CATTLE':'feedlotcattlemms_faogleam.nc',
        'BUFFALO_BEEF':'buffalo_beefmms_faogleam.nc',
        'BUFFALO_DAIRY':'buffalo_dairymms_faogleam.nc',
        'SHEEP':'sheepmms_faogleam.nc',
        'GOAT':'goatsmms_faogleam.nc',
        'POULTRY':'chickenmms_faogleam.nc'
        }
