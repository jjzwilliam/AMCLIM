## AMCLIM parameters: livestock excretion, housing and manure storage (HOUSING, MMS)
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

###################################
## define parameter functions
###################################


###################
## ENV/Management
###################
## EMPIRICAL - housing indoor conditions, e.g. temperature, ventilation, humidity as functions of natural environment
## ref: Gyldenkærne et al., 2005 for general livestock housing env; Jiang et al, 2021 for poultry
def housing_env(temp,rhum,livestock_type,production_system_type):
    temp = np.array(temp)
    rhum_in = np.zeros(temp.shape)
    u_in = np.zeros(temp.shape)
    if livestock_type == 'BEEF_CATTLE':
        t_in = 12.5 + (temp - 12.5) * 0.9
        t_in = np.maximum(12.5,temp)
        ## maximum ventilation is 0.38; minimum is 0.2
        u_in = 0.2+temp*(0.18/12.5)
        u_in = np.maximum(u_in,0.2)
        u_in = np.minimum(u_in,0.38)
        rhum_in = rhum
    if livestock_type == 'FEEDLOT_CATTLE':
        t_in = 12.5 + (temp - 12.5) * 0.9
        t_in = np.maximum(12.5,temp)
        ## maximum ventilation is 0.38; minimum is 0.2
        u_in = 0.2+temp*(0.18/12.5)
        u_in = np.maximum(u_in,0.2)
        u_in = np.minimum(u_in,0.38)
        rhum_in = rhum
    if livestock_type == 'DAIRY_CATTLE':
        t_in = 12.5 + (temp - 12.5) * 0.9
        t_in = np.maximum(12.5,temp)
        u_in = 0.2+temp*(0.18/12.5)
        u_in = np.maximum(u_in,0.2)
        u_in = np.minimum(u_in,0.38)
        rhum_in = rhum
    if livestock_type == 'OTHER_CATTLE':
        t_in = 12.5 + (temp - 12.5) * 0.9
        t_in = np.maximum(12.5,temp)
        u_in = 0.2+temp*(0.18/12.5)
        u_in = np.maximum(u_in,0.2)
        u_in = np.minimum(u_in,0.38)
        rhum_in = rhum
    elif livestock_type == 'PIG':
        t_in = np.zeros(temp.shape)
        t_in[temp<0] = 20+0.25*temp[temp<0]
        t_in[(temp>0)&(temp<12.5)] = 20
        t_in[temp>=12.5] = 20+(temp[temp>=12.5]-12.5)
        u_in = 0.2+temp*(0.18/12.5)
        u_in = np.maximum(u_in,0.2)
        u_in = np.minimum(u_in,0.38)
        rhum_in = rhum - 10
    elif livestock_type == 'POULTRY':
        if production_system_type == 'broiler':
            t_in = 0.00020*temp**3 + 0.0010*temp**2 + 0.024*temp + 22.1        ## Jiang et a., 2021
            u_in = 0.2+temp*(0.23/12.5)
            u_in = np.maximum(u_in,0.2)
            u_in = np.minimum(u_in,0.43)
            rhum_in = rhum - 10.0
        elif production_system_type == 'layer':
            t_in = 0.00014*temp**3 + 0.0023*temp**2 + 0.011*temp + 23.8        ## Jiang et a., 2021
            u_in = 0.2+temp*(0.23/12.5)
            u_in = np.maximum(u_in,0.2)
            u_in = np.minimum(u_in,0.43)
            rhum_in = rhum
    return t_in, u_in, rhum_in
## EMPIRICAL - barn conditions, including open barns for livestock; ref: Gyldenkærne et al., 2005
## barn temperature is distinct to natural temperature
def barn_env(temp,wind):
    temp = np.array(temp)
    wind = np.array(wind)
    t_barn = np.zeros(temp.shape)
    t_gnd = np.zeros(temp.shape)
    u_barn = np.zeros(wind.shape)
    
    Gnd_temp = 4.0
    tempdiff = 4.0
    temp_idx = Gnd_temp - tempdiff  
    t_gnd = temp + tempdiff
    t_gnd = np.maximum(t_gnd,Gnd_temp)
    t_barn = temp + 3.0
    t_gnd = temp + 0.4*(20-temp)
    
    blocking_factor1 = 0.2
    blocking_factor2 = 0.8
    u_barn[temp<=temp_idx] = (1-blocking_factor1)*wind[temp<=temp_idx]
    u_barn[temp>temp_idx] = (1-blocking_factor2)*wind[temp>temp_idx]
    return t_barn, t_gnd, u_barn

####################
## Reaction rates
####################
## EMPIRICAL - rate: uric acid hydrolysis to TAN; temp in degC, rhum in per cent
def ua_hydrolysis_rate(temp,rhum,ph,delta_t):
    ## maximum daily hydrolysis rate is 20%
    dmax_rate = 0.2/24
    ft = np.array(np.exp(0.165*(temp-10) + 1.8)/np.exp(0.165*(35-10) + 1.8))
    ft = np.minimum(ft,1.0)
    erh = np.array((-np.log(1.01 - (rhum/100))/(0.0000534*(temp+273.15)))**(1/1.41))
    frh = np.array(np.round(0.0025*np.exp(0.1676*erh),3))
    frh = np.minimum(frh,1.0)
    fph = (1.34*ph - 7.2)/(1.34*9 - 7.2)
    fph = np.maximum(fph,0.01)
    ## conversion rate
    fenv = ft*frh*fph
    fenv = np.minimum(fenv,1.0)
    drate = (dmax_rate*delta_t)*fenv
    return drate
## EMPIRICAL - rate: TAN production from the decompostion of N_avail and N_resist; temp in degC
## ref: Vigil and Kissel (1995)
## other ref: CLM_FANv1 (Riddick et al., 2016) and FAN_v2 (Julius et al., 2020?)
def N_pools_decomp_rate(temp,delta_t):    
    ## temp coefficient and dependence
    t_r1 = 0.0106
    t_r2 = 0.12979
    f_T = t_r1*np.exp(t_r2*temp)    
    ## coefficients
    ## unit: hr^-1
    B_a = 8.94 * 1e-7 * 3600
    B_r = 6.38 * 1e-8 * 3600    
    ka = B_a * f_T 
    kr = B_r * f_T 
    k_a = 1 - np.exp(-ka*delta_t) 
    k_r = 1 - np.exp(-kr*delta_t) 
    return k_a, k_r 
## EMPIRICAL - rate: nitrification rate of manure (analogy to nitrification rate in soils)
## ref: Stange&Neue, 2009; Riddick at al, FANv1, 2016BG; Vira et al., FANv2, 2020GMD
## manure temp in degC; WFPS in fraction
def nitrification_rate_manure(manure_temp,WFPS,pH):
    ## convert degC to K
    manure_temp = manure_temp + 273.15
    ## maximum and optimum temp for microbial activity
    tmax = 313   
    topt = 301
    ## empirical factor in this parameterization
    asigma = 2.4
    ## temperature response funtion
    func_tg = ((tmax-manure_temp)/(tmax-topt))**asigma*np.exp(asigma*(manure_temp-topt)/(tmax-topt))
    func_tg = np.minimum(func_tg,1.0)
    ## WFPS response function; a 4th order polynomial regression
    a = 0.55
    b = 1.7
    c = -0.007
    d = 3.22
    func_wfps = (((WFPS-b)/(a-b))**(d*(b-a)/(a-c)))*(((WFPS-c)/(a-c))**d)
    func_wfps = np.minimum(func_wfps,1.0)
    func_pH = 0.56+(np.arctan(np.pi*0.45*(-5+pH))/np.pi)
    func_pH = np.minimum(func_pH,1.0)
    ## maximum rate of nitrification; s^-1
    rmax = 1.16e-6
    ## nitrification rate; per second
    nitrif_rate = rmax*func_tg*func_wfps*func_pH
    return nitrif_rate

#######################
## Fluxes/Pathways
#######################
## NH3 release from the slat
def NH3_volslat(slat_conc,conc_in,Rslat):
    NH3flux = (slat_conc-conc_in)/Rslat
    return NH3flux
## NH3 release from the pit
def NH3_volpit(pit_tanconc,conc_in,Rpit):
    NH3flux = (pit_tanconc-conc_in)/Rpit
    return NH3flux
## physical variables: water evaporation in houses; temp in degC, rhum in per cent, Rn in J/m^2/s, u in m/s
## aerodynamic method: similar to Penman's method based on the site simulation
def water_evap_a(temp,rhum,u,zo):
    ## pressure in the atmoshpere in pa
    Pressure = 101.3 * 1e3
    ## saturated water vapor pressure, use a different method compare to function (humidity_measures)
    es = 0.6108*np.exp(17.27*temp/(temp+237.3))      # temp in degC
    ## water vapor pressure
    ea = es*rhum/100
    Z = 2                     ## reference height 2m
    k = 0.41                  ## van Karman constant
    B = (rho_air/rho_water)*(0.622*k**2*u)/(Pressure*(np.log(Z/zo))**2)
    evap = B*(es-ea)*1000
    return evap
## resistance: resistance for water-air exchange; temp in degC, rhum in per cent; evap flux in m/s
def resistance_water_air(temp,rhum,evap_flux):
    T = temp + 273.15
    ## to avoid dividing zero
    rhum = rhum-0.00001
    ## evap flux in m/s (1000 kg/m^2/s; m/s)
    Q_sat, Q_atm, e_sat, e_vp = humidity_measures(temp, rhum)
    ## molecular weight of air (28.96 g/mol), NH3 (17 g/mol) and water (18 g/mol).
    M_air = 28.96
    M_NH3 = 17
    M_H2O = 18
    ## sigma_v is the value of atomic diffusion volume in [lagoon system] (from Liley et al., 1984;
    ## Physical and chemical data)
    sigma_v_air = 20.1
    sigma_v_NH3 = 14.9
    sigma_v_H2O = 12.7
    ## pressure in the atmoshpere in pa
    Pressure = 101.3 * 1e3
    Rc = (rho_air/rho_water)*((Q_sat-Q_atm)/evap_flux)
    return Rc

####################################################
## Livestock waste properties/characteristics
####################################################
## manure characteristics: manure 1) volumetric water content 2) porosity 3) water-filled pore space (WFPS)
## solid mass in g/m2; water mass in g/m2; rho_manure in g/cm3
def manure_properties(solidmass,watermass):
    ## total volume of manure; m3/m2
    vtotal = solidmass/(manure_BD*1e3)
    ## gravimetric water content of manure
    theta_g = watermass/solidmass
    theta_g = nan_to_num_fast(theta_g)
    ## volumetric water content
    theta_v = theta_g*manure_BD/rho_water
    ## WFPS: volumetric water content/porosity
    WFPS = theta_v/manure_porosity
    return vtotal,theta_v,WFPS
## manure DM content
def manure_DM(solidmass,watermass):
    frac_DM = solidmass/(solidmass+watermass)
    frac_DM = nan_to_num_fast(frac_DM)
    return frac_DM
## manure minimum moisture
def min_manurewc(temp,rhum):
    mois_coeff = (-np.log(1.01-(rhum/100))/(0.0000534*(temp+273)))**(1/1.41)
    return mois_coeff/100
## aniaml info: waste N should be consistent to livestock_N
## unit in kg N per head per year; returning daily values
## two scheme: 1) fixed urinary N concentration, 2) fixed urination
def livestock_waste_info(livestock_type, waste_N, number_density=None):
    
    if number_density is None:
        ## daily N excretion from urine and feces
        dN = 1000*waste_N/(Days*(24/timestep))
        N_durine = dN * frac_N[livestock_type]['urine_N']
        N_durea = N_durine * frac_urea[livestock_type]
        N_ddung = dN * frac_N[livestock_type]['dung_N']
        ## daily urination and excretion
        durine = N_durine/conc_N[livestock_type]['conc_N_urine'] * 1000
        ddung = m_DM[livestock_type] * N_ddung/conc_N[livestock_type]['conc_N_dung']
        dmanure_water = (1000-m_DM[livestock_type])* N_ddung/conc_N[livestock_type]['conc_N_dung']
        pH = pH_info[livestock_type]
    else:
        dN = 1000*waste_N/(Days*(24/timestep))
        N_durine = dN * frac_N[livestock_type]['urine_N']
        N_durea = N_durine * frac_urea[livestock_type]
        N_ddung = dN * frac_N[livestock_type]['dung_N']
        ## daily urination and excretion
        durine = number_density * urine_vol[livestock_type]/(24/timestep) * 1000
        ddung = number_density * m_DM[livestock_type] * dung_mass[livestock_type]/(24/timestep)
        dmanure_water = number_density * (1000-m_DM[livestock_type])*dung_mass[livestock_type]/(24/timestep)
        pH = pH_info[livestock_type]
    
    return N_durine, N_durea, N_ddung, durine, ddung, dmanure_water, pH

############################################
## livestock waste info database
############################################
stocking_desity = defaultdict(dict)
urine_vol = defaultdict(dict)
dung_mass = defaultdict(dict)
frac_N = defaultdict(dict)
conc_N = defaultdict(dict)
frac_urea = defaultdict(dict)
m_DM = defaultdict(dict)
solid_m_DM = defaultdict(dict)
rho_m = defaultdict(dict)
pH_info = defaultdict(dict)
name = ['BEEF_CATTLE','DAIRY_CATTLE','OTHER_CATTLE','FEEDLOT_CATTLE','PIG','SHEEP','GOAT','POULTRY','BUFFALO_BEEF','BUFFALO_DAIRY']
## regions include: 1)North America, 2)Western Europe, 3) Eastern Europe, 4)Oceania, 5)Latin America, 6)Africa
##                  7) Middle East, 8)Asia, 9) India
region = ['NA','WE','EE','OC','LA','AF','ME','AS','IN']
N_type = ['urine_N','dung_N']
conc_type = ['conc_N_urine','conc_N_dung']
## livestock stocking density in animal houses (needs to be updated)
den_stock = [[2500,100.0], [2500,80.0], [2500,80.0], [150.0], [120.0,80.0,60.0], [400,50.0], [400,50.0], 
            [30.0,15.0,4.0], [2500,100.0], [2500,80.0]]
## fraction of urine N and dung N; proportion
## for poultry: fraction of uric acid N and org N; proportion
f_N = [[3.0/5, 2.0/5], [8.8/13.8, 5/13.8], [8.8/13.8, 5/13.8], [3.0/5, 2.0/5], [2.0/3, 1.0/3],
       [2.0/3, 1.0/3], [1.0/2, 1.0/2], [0.6/1.0, 0.4/1.0],[3.0/5, 2.0/5], [8.8/13.8, 5/13.8]]
## N concentration in urine and dung; g N per L urine,  g N per kg SM
## for poultry, "urine N" (1st value) represents the UA concentration of excretion water (moisture)
## for poultry, "dung N" (2nd value) represents the orgN concentration of excretion
c_N = [[7.2, 4.85], [6.9, 4.85], [6.9, 4.85], [7.2, 4.85], [6.4, 11.90],
       [8.7, 6.40], [12.0, 6.40], [70.42, 20.00], [7.2, 4.85], [6.9, 4.85]]
## daily urination and defecation of livestock (L urine; kg dung)
urination = [12.0, 21.0, 21.0, 12.0, 3.8, 2.4, 2.4, 0.0, 12.0, 21.0]
defecation = [20.9, 27.5, 27.5, 20.9, 1.2, 1.2, 1.2, 30.0e-3 ,20.9, 27.5]
## fraction of dry matter in solid manure; g DM per kg SM
## ref: 1. Sommer and Hutchings, Ammonia emission from field applied manure and its reduction -- invited paper,
##      Europ. J. Agronomy 15 (2001) 1-15; (for cattle, pig and poultry)
##      2. Zhao et al., Nitrogen utilization efficiency and prediction of nitrogen excretion in sheep
##      offered fresh perennial ryegrass, J. of. Animal Science, 2016; (for sheep/goat)
f_DM = [181.5, 181.5, 181.5, 181.5, 222.0, 155.0, 155.0, 574.0, 181.5, 181.5]
## the dry matter (DM) content of solid manure (assumed to be equivalent to manure fertilizer)； ref (Boyd, CAB reviews, 2018)
f_solid_DM = [31.4, 24.1, 31.4, 31.4, 30.8, 32.2, 32.2, 60.6, 31.4, 24.1]
## assuming the density of manure; 1t/m^3 or 1g/cm^3 for cattle, pigs etc, 0.4 for poultry
rho_manure = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.4, 1.0, 1.0]
## fraction of urinal N in the form of urea
f_urea = [0.75, 0.75, 0.75, 0.75, 0.75, 0.80, 0.80, 0, 0.75, 0.75]
## pH value of livestock slurry
## ref: 1. Sommer and Hutchings, Ammonia emission from field applied manure and its reduction -- invited paper,
##      Europ. J. Agronomy 15 (2001) 1-15; (for cattle, pig and poultry)
pH_val = [7.8, 7.8, 7.8, 7.8, 7.7, 8.0, 8.0, 8.5, 7.8, 7.8]
for ii in np.arange(10):
    urine_vol[name[ii]] = urination[ii]
    dung_mass[name[ii]] = defecation[ii]
    stocking_desity[name[ii]] = den_stock[ii]
for ii in np.arange(10):
    for jj in np.arange(2):
        frac_N[name[ii]][N_type[jj]] = f_N[ii][jj]
        conc_N[name[ii]][conc_type[jj]] = c_N[ii][jj]
        frac_urea[name[ii]] = f_urea[ii]
        m_DM[name[ii]] = f_DM[ii]
        solid_m_DM[name[ii]] = f_solid_DM[ii]
        rho_m[name[ii]] = rho_manure[ii]
        pH_info[name[ii]] = pH_val[ii]


##############################
## Manure Management Systems
##############################
## provisional MMS categories
## loss (untraceable): fishpond, discahrge, public sewage
loss_list = ['fishpond','discharge','publsewage','dumping']
## sold (untraceable): sold
sold_list = ['sold']
## Cat I.D: no significant emission; used as fuel: biogas(digester,liquid), burned (solid)
MMS_fuel_list = ['mmsbiogas','mmsburned']
## Cat I.C.1: N mostly preserved for further use (as solid): thermal drying 
MMS_preserve_solid_list = ['mmsthermal']
## Cat I.C.2: N mostly preserved for further use (as liquid), e.g., manure stored in liquid phase with emission mitigation measures: lagoon (typically with cover), liquid crust
MMS_preserve_liquid_list = ['mmsliqcrust']
## Cat I.A.1: manure stored in barns (as solid): composting, deep litter, litter (poultry), no litter (poultry), pit (layer),solid storage (inc. ot)
MMS_indoor_solid_list = ['mmscompost','mmssolid','mmsolidot','mmsnolitt']
##  Cat I.A.2: manure stored in barns (as liquid): aerobic processing, liquid, pit1, pit2
MMS_indoor_liquid_list = ['mmslagoon']
## Cat I.B.1: manure in open/outdoor environment; left on land (as solid): aerobic processing, daily spreading, dry lot, pasture, pasture+paddock
MMS_outdoor_solid_list = ['mmsconfin','mmsdrylot','mmspasture','mmspastpad','mmsdaily']
## Cat I.B.1.x: manure from ruminants while grazing, these N should not be simulated in HOUSING and MMS Module
##              but should be simulated by Grazing module to avoid double counting
MMS_ruminants_grazing_list = ['mmspasture','mmspastpad']
## Cat I.B.2: manure in open/ooutdoor environment (as liquid): aerobic lagoon, liquid
MMS_outdoor_liquid_list = ['mmsaerproc','mmsliquid','mmsliqoth']
## Cat I.B.3: manure in open environment (as liquid): aerobic lagoon, liquid
MMS_outdoor_lagoon_list = ['mmsaerobic']

## MMS for housing module (in-situ storage of manure in animal houses)
## Cat II.A.1: in-situ storage of manure (as solid)
MMS_house_storage_solid_list = ['mmsdeeplitt','mmslitter'] 
## Cat II.A.2: in-situ storgate of manure (as liquid)
MMS_house_storage_liquid_list = ['mmspit1','mmspit2']
