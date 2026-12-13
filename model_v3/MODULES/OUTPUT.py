####################################
## AMCLIM output (v1.1): gather the daily fields of all MPI ranks and write one netCDF file
####################################
import numpy as np
import xarray as xr
import pandas as pd

import CONFIG.config as CONFIG
import MODULES.MONITOR as _monitor

## one output variable: name in the file, the [Days, band, lon] array of this rank, unit and long name
class OutputField:
    def __init__(self,name,data,unit='gN/day',long_name=''):
        self.name = name
        self.data = data
        self.unit = unit
        self.long_name = long_name

## gather one [Days, band, lon] field of every rank on rank 0 (None on the other ranks); the bands are
## contiguous rows in rank order (MODULES/BANDS.py) and may differ in size
def gather_field(comm,data,nan_to_num=False):
    ND = CONFIG.Days
    NLAT = CONFIG.CONFIG_lats
    NLON = CONFIG.CONFIG_lons
    band = data.shape[1]
    newshape = int(ND*NLON)
    send = np.ascontiguousarray(np.transpose(data,(1,0,2)).reshape((band,newshape)),dtype=np.float64)
    if nan_to_num:
        send = np.nan_to_num(send)
    counts = [int(bb)*newshape for bb in comm.allgather(band)]
    recv = None
    if comm.Get_rank() == 0:
        assert sum(counts) == NLAT*newshape, "the bands of the ranks do not cover the grid"
        recv = np.zeros((NLAT,newshape),dtype=np.float64)
    comm.Gatherv(send,[recv,counts] if recv is not None else None,root=0)
    if comm.Get_rank() == 0:
        return np.transpose(recv.reshape((NLAT,ND,NLON)),(1,0,2))
    return None

## netCDF encoding of the data variables of an output dataset: zlib at CONFIG_output_complevel and, for
## floating-point variables, CONFIG_output_dtype; keep_float64=True for files read back as model input
def output_encoding(ds,keep_float64=False,complevel=None):
    level = CONFIG.CONFIG_output_complevel if complevel is None else complevel
    encoding = {}
    for var in ds.data_vars:
        enc = dict(zlib=True,complevel=level)
        if not keep_float64 and np.issubdtype(ds[var].dtype,np.floating):
            enc["dtype"] = CONFIG.CONFIG_output_dtype
        encoding[var] = enc
    return encoding

## gather the fields of all ranks and write them on rank 0 to <output_path><filename>;
## attrs: global attributes after model_version (e.g. description, info), units="gN per grid" is added
def write_output(comm,fields,filename,attrs,nan_to_num=False,complevel=None):
    with _monitor.timed("write"):
        gathered = [(ff,gather_field(comm,ff.data,nan_to_num=nan_to_num)) for ff in fields]
    if comm.Get_rank() != 0:
        return None
    lats = CONFIG.CONFIG_lat_north - CONFIG.CONFIG_dlat*np.arange(CONFIG.CONFIG_lats)
    lons = CONFIG.CONFIG_lon_west + CONFIG.CONFIG_dlon*np.arange(CONFIG.CONFIG_lons)
    times = pd.date_range(str(CONFIG.sim_year)+'-01-01',periods=CONFIG.Days)
    global_attrs = dict(model_version=CONFIG.AMCLIM_VERSION)
    global_attrs.update(attrs)
    global_attrs.setdefault("units","gN per grid")
    outds = xr.Dataset(
        data_vars={ff.name: (['time','lat','lon'],arr) for ff,arr in gathered},
        coords=dict(time=(["time"],times),lon=(["lon"],lons),lat=(["lat"],lats)),
        attrs=global_attrs,
    )
    for ff,arr in gathered:
        outds[ff.name].attrs["unit"] = ff.unit
        outds[ff.name].attrs["long name"] = ff.long_name
    encoding = output_encoding(outds,complevel=complevel)
    full_path = CONFIG.output_path+filename
    _monitor.to_netcdf(outds,path=str(full_path),mode="w",encoding=encoding)
    print("ncfile saved:",full_path)
    outds.close()
    return full_path
