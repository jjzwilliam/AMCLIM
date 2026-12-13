## import python packages
import xarray as xr
import netCDF4
import h5py
import h5netcdf
from pathlib import Path


####################################
## import essential AMCLIM modules
####################################
from CONFIG.config import *        ## animal data file names specified in CONFIG.config.py
from MODULES.FUNC import *
import MODULES.MONITOR as _monitor

## directing input file directory
animal_data_path = 'animal_data/'
met_data_path = 'met_data/'
crop_data_path = 'crop_data/'
soil_data_path ='soil_data/'

## open meteorology/parameter/variable files
## meteorological data in 2018: 
##  1) 2m air temperature (K), 
##  2) relative humidity (%), 
##  3) 10m wind speed (m/s), 
##  4) evaporation from soil (m; accumulated), 
##  5-6) soil temperature data (2 levels, K), 
##  7-8) soil moisture data (2 levels, m3/m3),
##  9) rainfall (kg/m^2), 
##  10) surface runoff (m; accumulated) ,
##  11) subsurface runoff (m; accumulated), 
##  12) aerogynamic and boundary layer resistance (s/m)
temp_file = xr.open_dataset(infile_path+met_data_path+'ERA5-temp2m-'+str(sim_year)+'h-05.nc')
rhum_file = xr.open_dataset(infile_path+met_data_path+'ERA5-rhum2m-'+str(sim_year)+'h-05.nc')
wind_file = xr.open_dataset(infile_path+met_data_path+'ERA5-wind10m-'+str(sim_year)+'h-05.nc')
evap_file = xr.open_dataset(infile_path+met_data_path+'ERA5-evapfromsoil-'+str(sim_year)+'h-05.nc')
groundtemp_filelvl1 = xr.open_dataset(infile_path+met_data_path+'ERA5-soillvl1temp-'+str(sim_year)+'h-05.nc')
groundtemp_filelvl2 = xr.open_dataset(infile_path+met_data_path+'ERA5-soillvl2temp-'+str(sim_year)+'h-05.nc')
soilmoist_filelvl1 = xr.open_dataset(infile_path+met_data_path+'ERA5-soillvl1moist-'+str(sim_year)+'h-05.nc')
soilmoist_filelvl2 = xr.open_dataset(infile_path+met_data_path+'ERA5-soillvl2moist-'+str(sim_year)+'h-05.nc')
rain_file = xr.open_dataset(infile_path+met_data_path+'ERA5-totalcolumn_rainwater-'+str(sim_year)+'h-05.nc')
runoff_file = xr.open_dataset(infile_path+met_data_path+'ERA5-surfrunoff-'+str(sim_year)+'h-05.nc')
subrunoff_file = xr.open_dataset(infile_path+met_data_path+'ERA5-subrunoff-'+str(sim_year)+'h-05.nc')
ratm_file = xr.open_dataset(infile_path+met_data_path+'I2000clm50-RATM-'+str(sim_year)+'h-05.nc')

#################################
## crop and fertilizer data
#################################
fertfilename = 'IFA_fert_info_21st_century.nc'
cropfileformat = '_21st_cropping_info.nc'
crop_filledcalendar = 'ALL_CROPS_netCDF_0.5deg_filled_dir/'
crop_unfilledcalendar = 'ALL_CROPS_netCDF_0.5deg_unfilled_dir/'
crop_GGCMI_p3_calendar = "GGCMI_p3/"
crop_filledcalendarformat = '.crop.calendar.fill.nc'
crop_unfilledcalendarformat = '.crop.calendar.nc'
crop_GGCMI_p3_calendarformat = '_GGCMI_p3_crop_calendar.nc'
croplandtypefile = 'croplands_classification.nc'
manure_appcalendar ='manure_app_calendar.nc'

##################################
## soil data
##################################
soilpHfile = 'topsoil_pH_H2O.nc'
soilCECfile = 'topsoil_CEC_clay.nc'
soilclayfile = 'topsoil_clay.nc'
soilsandfile = 'topsoil_sand.nc'
soilsiltfile = 'topsoil_silt.nc'
soilorgCfile = 'topsoil_OC.nc'
soilbdfile = 'topsoil_BD.nc'

##################################
## one input layer (v1.1)
##################################
from functools import lru_cache as _lru_cache

## static input files (soil, crop calendars, land use, ...) are read from disk once per run;
## every call returns an independent copy, so callers can change it freely
@_lru_cache(maxsize=None)
def _read_static(filename):
    return open_ds(filename)

def open_static(filename):
    return _read_static(filename).copy(deep=True)

## day of the simulated year for a day index of a multi-year run (the met data cover one year)
def day_of_year(dayidx):
    if dayidx >= Days:
        dayidx = int(dayidx - np.floor(dayidx/Days)*Days)
    return dayidx

## hourly met inputs: MetReader(plat1,plat2).hourly(name,dayidx) gives the 24 hourly values of a day
## for the rows plat1:plat2 (all rows if not given), as read from the hourly met files
class MetReader:
    FIELDS = {
        "t2m": (temp_file, "t2m"),                  ## 2m air temperature (K)
        "rhum2m": (rhum_file, "rhum2m"),            ## relative humidity (%)
        "wind10m": (wind_file, "wind10m"),          ## 10m wind speed (m/s)
        "evabs": (evap_file, "evabs"),              ## evaporation from bare soil (m per hour)
        "stl1": (groundtemp_filelvl1, "stl1"),      ## soil temperature, 0-7 cm (K)
        "stl2": (groundtemp_filelvl2, "stl2"),      ## soil temperature, 7-28 cm (K)
        "swvl1": (soilmoist_filelvl1, "swvl1"),     ## soil moisture, 0-7 cm (m3/m3)
        "swvl2": (soilmoist_filelvl2, "swvl2"),     ## soil moisture, 7-28 cm (m3/m3)
        "tcrw": (rain_file, "tcrw"),                ## rain water (kg/m2)
        "sro": (runoff_file, "sro"),                ## surface runoff (m per hour)
        "ssro": (subrunoff_file, "ssro"),           ## sub-surface runoff (m per hour)
        "RAM1": (ratm_file, "RAM1"),                ## aerodynamic resistance (s/m)
        "RB1": (ratm_file, "RB1"),                  ## boundary layer resistance (s/m)
    }

    def __init__(self,plat1=None,plat2=None):
        self.plat1 = plat1
        self.plat2 = plat2

    ## read now (not lazily), so that the time spent reading is counted (MODULES/MONITOR.py)
    def hourly(self,name,dayidx):
        hhidx = day_of_year(dayidx)*24
        ds, var = self.FIELDS[name]
        with _monitor.timed("met"):
            if self.plat1 is None and self.plat2 is None:
                return ds[var][hhidx:hhidx+24].load()
            return ds[var][hhidx:hhidx+24,self.plat1:self.plat2,:].load()

    ## the same as a NumPy array (arithmetic on it skips xarray's overhead)
    def hourly_values(self,name,dayidx):
        return self.hourly(name,dayidx).values

## 10-day running mean of the daily minimum 2m air temperature (K); the first 10 days (NaN after
## the rolling mean) are interpolated between the last day and day 10. All rows, or only the rows
## plat1:plat2 of one rank's latitude band (each cell is computed on its own, so the values match)
@_lru_cache(maxsize=None)
def _tempmin10d_running(plat1=None,plat2=None):
    t2m = temp_file.t2m
    if plat1 is not None or plat2 is not None:
        t2m = t2m[:,plat1:plat2,:]
    with _monitor.timed("met"):
        t2m = t2m.copy(deep=False).load()
    tempmin = t2m.resample(time="D").min()
    tempmin10d = tempmin.rolling(time=10).mean().values
    for dd in np.arange(0,10):
        tempmin10d[dd] = tempmin10d[-1] + dd*(tempmin10d[10] - tempmin10d[-1])/10
    return tempmin10d

def tempmin10d_running(plat1=None,plat2=None):
    return np.copy(_tempmin10d_running(plat1,plat2))
