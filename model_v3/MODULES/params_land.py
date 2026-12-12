## AMCLIM parameters: soils and crops (LAND module)
####################################
## import python packages
####################################
import numpy as np
from numpy.lib.function_base import piecewise
import xarray as xr
import pandas as pd
from collections import defaultdict
from pathlib import Path
import scipy.stats
import os
import sys

###################################
## import essential AMCLIM modules
###################################
file_path = os.getcwd()
module_path = str(Path(file_path).parent)
if module_path not in sys.path:
    sys.path.append(module_path)

from CONFIG.config import *
from INPUT.input import *
from MODULES.FUNC import *
from MODULES.params_physics import *
## EMPIRICAL - rate: nitrification rate in soils
## ref: Stange&Neue, 2009; Riddick at al, FANv1, 2016BG; Vira et al., FANv2, 2020GMD
## ground temp in degC; theta in m3/m3, theta_sat in m3/m3
def nitrification_rate_soil(ground_temp,theta,theta_sat,pH,fer_type):
    ## convert degC to K
    ground_temp = ground_temp + 273.15
    ## maximum  temp for microbial activity
    tmax = 313   
    if fer_type == "manure":
        ## optimum temp for microbial activity
        topt = 301
        ## empirical factor in this parameterization
        asigma = 2.4
        ## critical water content of soil (g/g)
        ## sharp paramter of moisture response function
        ##b = 2
    elif fer_type == "mineral":
        ## optimum temp for microbial activity
        topt = 303
        ## empirical factor in this parameterization
        asigma = 1.8
        ## critical water content of soil (g/g)
        ## sharp paramter of moisture response function
    ## temperature responce funtion
    func_tg = ((tmax-ground_temp)/(tmax-topt))**asigma*np.exp(asigma*(ground_temp-topt)/(tmax-topt))
    func_tg = np.minimum(func_tg,1.0)
    ## water in soil
    ## moisture response function
    ## soil WFPS
    WFPS = theta/theta_sat
    ## WFPS response function; 
    a = 0.55
    b = 1.7
    c = -0.007
    d = 3.22
    func_wfps = (((WFPS-b)/(a-b))**(d*(b-a)/(a-c)))*(((WFPS-c)/(a-c))**d)
    func_wfps = np.minimum(func_wfps,1.0)
    ## soil pH responce function
    func_pH = 0.56+(np.arctan(np.pi*0.45*(-5+pH))/np.pi)
    func_pH = np.minimum(func_pH,1.0)
    ## maximum rate of nitrification; s^-1
    rmax = 1.16e-6
    ## nitrification rate; per second
    nitrif_rate = rmax*func_tg*func_wfps*func_pH
    return nitrif_rate
## calculate chemical transformation: nitrification (g/m2/s)
def TAN_nitrif(tan_pool,temp,theta,theta_sat,pH,fert_type,frac_nh4):
    nitrif_rate = nitrification_rate_soil(temp,theta,theta_sat,pH,fert_type)
    nitrif_rate = np.minimum(nitrif_rate,0.1)
    ## correction for WPFS response
    nitrif_rate = np.maximum(nitrif_rate,0.0)
    tan_nitrif = tan_pool*nitrif_rate*frac_nh4
    tan_nitrif = nan_to_num_fast(tan_nitrif)
    return tan_nitrif
## calculate plant N uptake rate (to be removed from PARAMETER.py and to be put in LAND.py)
## Ammonium and Nitrate N in g/m2; soil C in gC
## root activity weighting of plant N uptake from the crop stage index (1-6). It changes once a day,
## so the last result is kept and reused while the crop stage array is unchanged
_root_activity_last = [None,None]
def root_activity_coeff(crop_stageidx,shape):
    key = None
    if isinstance(crop_stageidx,np.ndarray):
        key = (shape,crop_stageidx.shape,crop_stageidx.dtype.str,crop_stageidx.tobytes())
        if _root_activity_last[0] == key:
            return _root_activity_last[1]
    ## root activity weighting parameters field
    v1 = np.zeros(shape)
    v2 = np.zeros(shape)
    v3 = np.zeros(shape)
    v4 = np.zeros(shape)

    ## root activity weighting parameters lists
    v1list = [0.1,1.0,1.0,0.5,0.25,0.1] 
    v2list = [0.1,0.5,1.0,1.0,0.5,0.25]
    v3list = [0.1,0.25,0.5,1.0,1.0,1.0]
    v4list = [0.1,0.1,0.25,0.5,1.0,1.0]
    Wr1,Wr2,Wr3,Wr4 = 20,40,60,80
    ## iterate crop stage idx from 1 to 6
    ## 1 is the starting date for planting
    ## 6 is the 1 stage before harvesting
    for idx in np.arange(1,len(v1list)+1):
        if idx<6:
            con_idx = (np.floor(crop_stageidx)==idx)
            v1[con_idx] = v1list[idx-1] + \
                        (crop_stageidx[con_idx]-np.floor(crop_stageidx[con_idx]))*(v1list[idx]-v1list[idx-1])
            v2[con_idx] = v2list[idx-1] + \
                        (crop_stageidx[con_idx]-np.floor(crop_stageidx[con_idx]))*(v2list[idx]-v2list[idx-1])
            v3[con_idx] = v3list[idx-1] + \
                        (crop_stageidx[con_idx]-np.floor(crop_stageidx[con_idx]))*(v3list[idx]-v3list[idx-1])
            v4[con_idx] = v4list[idx-1] + \
                        (crop_stageidx[con_idx]-np.floor(crop_stageidx[con_idx]))*(v4list[idx]-v4list[idx-1])
        else:
            con_idx = (np.floor(crop_stageidx)==idx)
            v1[con_idx] = v1list[idx-1] 
            v2[con_idx] = v2list[idx-1]
            v3[con_idx] = v3list[idx-1] 
            v4[con_idx] = v4list[idx-1] 

    vcoeff = v1*Wr1+v2*Wr2+v3*Wr3+v4*Wr4
    if key is not None:
        _root_activity_last[0] = key
        _root_activity_last[1] = vcoeff
    return vcoeff

def plant_N_uptake(mNH4,mNO3,temp,uptake,crop_stageidx,substrateC=0.04,substrateN=0.004):

    ## 290 - 410
    ## 290, 310, 330, 350, 370, 390, 410
    ## 1,   2,   3,   4,   5,   6,   (7)

    ## root activity paramter; gN/(g root day)
    sigmaN20 = 0.05
    ## root activity parameters; [C], [N], gN/m2
    K_C, J_N, K_Neff = 0.05, 0.005, 5
    ## temperature response
    func_temp = 0.25*np.exp(0.0693*temp)
    func_temp = np.minimum(func_temp,1.0)
    ## soil mineral concentration; 
    Neff = mNH4 + func_temp*mNO3
    ## non-linear relationship between N uptake and effective soil mineral concentration
    NC_factor = 1/(1+K_C/substrateC*(1+substrateN/J_N))

    vcoeff = root_activity_coeff(crop_stageidx,mNH4.shape)
    ## gN/m2/s
    if uptake == 'nh4':
        uptake = (sigmaN20*func_temp*vcoeff*(mNH4/(Neff+K_Neff))*NC_factor)/(24*3600)
    elif uptake == 'no3':
        uptake = (sigmaN20*func_temp*vcoeff*(func_temp*mNO3/(Neff+K_Neff))*NC_factor)/(24*3600)
    

    return uptake
## calculate resistance for diffusion of aq,gas TAN
## for NO3-, a correction must be applied (after calling this function)
def diff_resistance(distance,phase,theta_sat,theta,temp):
    f_soil = soil_tortuosity(theta_sat,theta,phase)
    diff_val = diffusivity_NH4(temp,phase)
    rdiff = distance/(f_soil*diff_val)
    return rdiff

#######################################
## Soil properties/characteristics
#######################################
## soil characteristics: saturated hydraulic conductivity; ref: Li et al., STOTEN,2019
## fsilt - % of silt; fclay - % of clay; fsom - % of soil organic matter; BD - bulk density
def soil_hydraulic_conductivity(fsilt,fclay,fsom,BD):
    x = 7.755+0.0352*fsilt-0.967*(BD**2)-0.000484*(fclay**2)-\
                0.000322*(fsilt**2)+0.001/fsilt-0.748/fsom-0.643*np.log(fsilt)-\
                0.01398*BD*fsilt-0.1673*BD*fsom
    Ks = 2.2e-7*np.exp(x)
    return Ks
## soil characteristics: field capacity; ref: Li et al., STOTEN,2019
def soil_field_capacity(BD):
    fc = 0.45-0.06*(BD**2)
    return fc
## soil characteristics: wilting point; ref: Li et al., STOTEN,2019
def soil_wilting_point(fsand,fclay):
    a = np.exp(-4.396-7.15e-2*fclay-4.88e-4*fsand**2-4.285e-5*fsand**2*fclay)
    b = -3.14-2.22e-3*fclay**2-3.483e-5*fsand**2*fclay
    wp = (150/a)**(1.0/b)
    return wp
## soil characteristics: tortuosity for diffusion
## theta is the volumetric soil water content, and theta_sat is the volumetric soil water content at saturation (equivalent as porosity)
## theta in m3/m3
def soil_tortuosity(theta_sat,theta,phase):
    ## soil tuotorsity in aqueous phase and gaeous phase (Millington and Quirk, 1961)
    ## implementing parameter tuning 
    F_correct = 0.85
    if phase == 'aqueous':
        soil_tor = (((theta)**(10/3))/(theta_sat**2))**F_correct
    elif phase == 'gaseous':
        soil_tor = (((theta_sat-theta)**(10/3))/(theta_sat**2))*F_correct
    return soil_tor
## soil water drainage (note the difference between infiltration and drainage)
## span time is set to 24 hrs by default (field capacity is normally reached after 1 day)
def water_drainage(theta,theta_sat,Ksat,fc,layerthickness,spantime=24):
    ## hydraulic conductivity: approximated by a linear relationship
    ks = Ksat*(theta/theta_sat)
    ## water drainage: excessive water which is over the field capacity
    drainpotential = np.maximum(0,(theta - fc)*layerthickness/(spantime*3600))
    ## determine the water drainage
    drainage = np.minimum(ks,drainpotential)
    return drainage
## crop water uptake: an empirical method; ref: Dardenelli et al., 2004, Field Crops Research
def crop_water_uptake(theta,theta_WP,Kcrit=0.096):
    ## svw_water is change of the soil volumetric water content which is uptaken by crops
    ## convert critical constant Kcrit (per day to per s)
    svw_uptake = (theta-theta_WP)*Kcrit/(24*3600)
    ## when soil water content is smaller than the wilting point sw, water uptake is zero
    ## wilting point is the lower limit for crop water uptake 
    svw_uptake = np.maximum(svw_uptake,0.0)
    return svw_uptake
## soil characteristics: infiltration rate (m/s) - empirical method 
## this is an empirically-derived expression for vertical/percolation/infiltration/subsurface leaching/ of animal slurry
## data source: Patle et al., Geo.Eco.Landscale 2019
## loamy sand and sandy loam in 14 sites (quality control; remove bad quality data)
## multilinear regression: R^2 = 0.75; 
## soil para: sand (%), clay (%), bulk density (g/cm^3), particle density (g/cm^3)
## percentage of saturation soil moisture 
def infiltration_rate_empirical(soilmoist_percent,sand_percent,clay_percent,bulk_density,particle_density):
    ## soil parameters matrix
    soil_para = 0.62*sand_percent - 0.17*clay_percent - 26.42*bulk_density + 3.14*particle_density - 10.58
    ## soil moisture dependence
    infil_func = soil_para + 6.31*(soilmoist_percent/100)
    ## Ks is the permeability coefficient at saturation for loamy sand, Ks=0.714cm/h (0.0119cm/min;171.36mm/day) ref: Hu et al., 2017 J.Arid.Land
    Ks = 0.714
    ## infiltration rate Ki m/s
    Ki = (infil_func/Ks)/(100*3600)
    return Ki
## soil characteristics: infiltration rate (m/s) - conceptual method
## In Sommer&Jacobsen 1999, 3kg/m2 slurry was applied to loamdy sand (9.5%clay;11%silt;77%sand;BD~1.5g/cm3)
## and infiltrate within 24h, which is equivalent to 3mm/24h;
## dailyevap in m/day
def infiltration_rate_method(dailyinfil,theta_sat,theta):
    ## 10 mm of water/slurry; ref 5mm for 12h infiltration in Vira et al., FANv2 2020 GMD
    ## infiltration to a depth of 4mm; ref: source layer thickness used in Moring et al., GAG model, 2016 BG
    z_layer = 0.004
    ## infiltration rate; m/s
    Ki = (dailyinfil - z_layer*(theta_sat-theta))/(24*3600)
    return Ki
## slurry infiltration rate; ref: Hutchings & Sommer, 1996
## DM content in fraction
def infil_rate_slurry(frac_DM):
    ## daily infiltration rate determined by slurry (kg m2/day or mm/day)
    daily_infil_rate = np.exp(6.95-31.9*frac_DM)
    ## convert to m/s
    infil_rate = daily_infil_rate/(1000*3600*24)
    return infil_rate
## slurry initial infiltration: percent of volume of slurry that infiltrates into the soil within 1hr after application
## ref: Misselbrook, 2005
def initial_infil(frac_DM):
    ## percent of dry matter content of slurry
    per_DM = frac_DM*100
    ## percent of volume of initial infiltration into the soil
    init_infil = 110*np.exp(-0.357*per_DM)
    init_infil = np.minimum(init_infil,100.0)
    return init_infil/100
## EMPIRICAL - soil characteristics: soil pH after manure/fertilizer application
## soil pH will increase due to application of urea, peak within 24-48 h, then decrease
## urea decomposition consumes H+ ion, which leads to pH increase
## [app_timing_app] is an indexing map that remarks the timing of fertilizer application with  a shape of [time,lat,lon]
def soil_pH_postapp(base_pH,app_timing_map,fert_pH=8.5):
    ## pH is fert_pH on days 1-2 after an application and returns to the base pH over days 3-6.
    ## Same values as a loop over application days tt (later days overwrite earlier ones): the
    ## shifts are applied from day 6 down to day 1, so the most recent application wins.
    pH_postapp = np.zeros(base_pH.shape)
    nt = base_pH.shape[0]-6
    app = (app_timing_map[:nt]==1)
    base = base_pH[:nt]
    for kk in (6,5,4,3,2,1):
        if kk <= 2:
            pH_postapp[kk:nt+kk][app] = fert_pH
        else:
            pH_postapp[kk:nt+kk][app] = fert_pH - ((kk-2)/5)*(fert_pH - base[app])
    pH_postapp[pH_postapp<base_pH] = base_pH[pH_postapp<base_pH]
    return pH_postapp
## H+ concentration of the urine patch of each grazing spot on one day: the soil pH after a deposit
## (soil_pH_postapp) looked up by the age of the spot in days. base_pH is [lat,lon]; spot_age and
## spot_marked are per spot (age -1: no spot in the slot); the raised pH applies in the first year
## of the run only, as with the [time,lat,lon] map indexed by day of year
def urine_patch_ccH(base_pH,spot_age,spot_marked,first_year,fert_pH=8.5):
    ## days without a raised pH: base pH where it is above 0, else 0 (as soil_pH_postapp gives)
    pH = np.zeros((len(spot_age),)+base_pH.shape)
    pH[:] = np.where(0.0<base_pH,base_pH,0.0)
    if first_year:
        for ss in range(len(spot_age)):
            age = spot_age[ss]
            if spot_marked[ss] and 1 <= age <= 6:
                if age <= 2:
                    raised = np.full(base_pH.shape,fert_pH)
                else:
                    raised = fert_pH - ((age-2)/5)*(fert_pH - base_pH)
                raised[raised<base_pH] = base_pH[raised<base_pH]
                pH[ss] = raised
    return 10**(-pH)
## EMPIRICAL - soil characteristics: adsorption coefficient of NH4+ on soil particles
## clay_content in %
def ammonium_adsorption(clay_content):
    clay = clay_content/100
    kd = 0.5*(7.2733*clay**3-11.22*clay**2) + 5.7198*clay + 0.0263
    return kd


## techniques used in countries with different income level: high income, upper middle, lower middle, low income
## techniques are: broadcasting, incorporation, deep placement
tech_algorithim = [[0.70,0.20,0.10],
                  [0.8,0.15,0.05],
                  [0.95,0.05,0.0],
                  [1.0,0.0,0.0]]
