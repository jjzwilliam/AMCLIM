## AMCLIM parameters: shared physics and chemistry (rates, concentrations, fluxes, resistances, constants)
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
## EMPIRICAL - rate: urea hydrolysis to TAN; temp in degC, delta_t is the time step, i.e 1 hour, daily res: delta_t=24
def urea_hydrolysis_rate(temp,WFPS,delta_t,k_h=0.23): 
    ## DEFAULT:k_h equals 0.23 per hour at 20 degC for livestock urine; Goh and Sherlock, 1985; Muck, 1981;
    ##         k_h equals 0.03 per hour for urea degradation (chemical fertilizer); 
    ##                                                                  Bolado et al., 2005; Cortus et al., 2008; Dutta et al., 2016
    ## Ah_t is a temeprature scaling factor for k_h; temperature dependence Q10 is ~2. 
    Ah_t = 0.25 * np.exp(0.0693*temp)
    WFPS = np.nan_to_num(WFPS)
    hydrolysis_rate = (1 - np.exp((-k_h*WFPS*delta_t)*Ah_t))
    hydrolysis_rate = np.nan_to_num(hydrolysis_rate)
    return hydrolysis_rate

#####################
## Concentration
#####################
## calculate TAN contentration
def TAN_concentration(mtan,zlayer,theta_sat,theta,knh3,kd):
    cnc = mtan/(zlayer*(theta+knh3*(theta_sat-theta)+(1-theta_sat)*kd))
    cnc[theta==0] = 0.0
    return cnc
## calculate NH3 concentration
def NH3_concentration(tan_cnc,knh3,theta_sat,theta):
    cnc = tan_cnc * knh3
    cnc[theta==theta_sat] = 0.0
    return cnc
## calculate N species concentration; urea, NO3-
def N_concentration(mN,zlayer,theta):
    cnc = mN/(zlayer*theta)
    cnc[theta==0.0] = 0.0
    return cnc
## calculate surface compensation point for TAN
def surf_TAN_cnc(tan_cnc,rliq,rgas,knh3,ratm,qrunoff):
    TAN_surf_cnc = (tan_cnc*(1/rliq+knh3/rgas)/(qrunoff+knh3*(1/ratm+1/rgas)+1/rliq))
    return TAN_surf_cnc
## calculate surface compensation point for N species, i.e., urea, NO3-
def surf_Ncnc(N_cnc,rliq,qrunoff):
    N_surf_cnc = N_cnc/(rliq*qrunoff+1)
    return N_surf_cnc

######################################
## physical/chemical coefficients
######################################
## calculate dissociation constant of NH4+, kNH4 (to be put in PARAMETERS.py)
## temp in degC
def NH4_dissoc_coeff(temp):
    knh4 = 5.67e-10*np.exp(-6286*(1/(temp + 273.15)-1/298.15))
    return knh4 
## calculated NH3 partitioning coefficient, KNH3 (to be put in PARAMETERS.py)
## temp in degC; H+ ions concentration
def NH3_par_coeff(temp,cncH):
    ## dimensonessHenry's Law number
    henry_constant = (161500/(temp + 273.15)) * np.exp(-10380/(temp + 273.15))
    ## dissociation constant of NH4+
    k_NH4 = NH4_dissoc_coeff(temp)
    knh3 = henry_constant/(cncH + k_NH4)
    return knh3
## calculate NH4+ fraction
def frac_NH4(theta,theta_sat,temp,cncH,kd):
    k_NH4 = NH4_dissoc_coeff(temp)
    knh3 = NH3_par_coeff(temp,cncH)
    f_NH4 = theta/(theta+knh3*(theta_sat-theta)+(1-theta_sat)*kd)*(cncH/(cncH+k_NH4))
    return f_NH4
## calculate molecular diffusivity of NH4+ in water (inc. urea); D_aq_nh4, m^2/s 
## ref : Van Der Molen et al.,1990; Vira et al., GMD2020
## temp in degC
def diffusivity_NH4(temp,phase):
    if phase == 'aqueous':
        d_nh4 = 9.8e-10*1.03**temp
    elif phase == 'gaseous':
        temp = temp + 273.15
        d_nh4 = (1e-7*(temp)**1.75*(1/M_air+1/M_NH3)**
                 0.5)/(1.0*(sigma_v_air**(1/3)+sigma_v_NH3**(1/3))**2)
    return d_nh4
## calculate flux: NH3 volatilization (g/m2/s)
## tan_surfcnc in g/m3, ratm in s/m
def NH3_vol(nh3_surfcnc,ratm,nh3_atmcnc=0.0):
    nh3vol = (nh3_surfcnc-nh3_atmcnc)/ratm
    return nh3vol
## calculate flux: surface runoffs (g/m2/s)
## N_surfcnc in g/m3, qrunoff in m/s
def surf_runoff(N_surfcnc,qrunoff):
    surfrunoff = N_surfcnc*qrunoff
    return surfrunoff
## calculate flux: infiltrtion/leaching (g/m2/s)
## N_cnc in g/m3, qsubrunoff in m/s
def subsurf_leaching(N_cnc,qsubrunoff):
    subsrfleaching = N_cnc*qsubrunoff
    return subsrfleaching
## calculate flux: TAN aq diffusion (g/m2/s)
## cnc in g/m3, resist in s/m  
def N_diffusion(cnc1,cnc2,resist):
    diffusion = (cnc1-cnc2)/resist
    diffusion = np.maximum(diffusion,0.0)
    return diffusion

## flux1: [NH3 volatalization] or [NH3 upwards diffusion]
## flux2: [TAN washoff] or [TAN upwards diffusion]
## flux3: [TAN infiltration/leaching]
## flux4: [TAN downwards diffusion]
## flux5: [NH3 downwards diffusion]
## flux6: [ammonium uptake]
def TAN_pathways(mN,flux1=False,flux2=False,flux3=False,flux4=False,flux5=False,flux6=False):
    if flux1 is not False:
        flux1 = np.nan_to_num(flux1,posinf=0.0, neginf=0.0)
    if flux2 is not False:
        flux2 = np.nan_to_num(flux2,posinf=0.0, neginf=0.0)
    if flux3 is not False:
        flux3 = np.nan_to_num(flux3,posinf=0.0, neginf=0.0)
    if flux4 is not False:
        flux4 = np.nan_to_num(flux4,posinf=0.0, neginf=0.0)
    if flux5 is not False:
        flux5 = np.nan_to_num(flux5,posinf=0.0, neginf=0.0)
    if flux6 is not False:
        flux6 = np.nan_to_num(flux6,posinf=0.0, neginf=0.0)
    
    totalidx = flux1+flux2+flux3+flux4+flux5+flux6
    massidx = mN-totalidx
    if flux1 is not False:
        flux1[massidx<0] = (flux1[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux2 is not False:
        flux2[massidx<0] = (flux2[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux3 is not False:
        flux3[massidx<0] = (flux3[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux4 is not False:
        flux4[massidx<0] = (flux4[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux5 is not False:
        flux5[massidx<0] = (flux5[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux6 is not False:
        flux6[massidx<0] = (flux6[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    return flux1,flux2,flux3,flux4,flux5,flux6

## flux1: [urea/NO3 washoff] or [NO3 uptake]
## flux2: [urea/NO3 upwards diffusion]
## flux3: [urea/NO3 infiltration/leaching]
## flux4: [urea/NO3 downwards diffusion]
def N_pathways(mN,flux1=False,flux2=False,flux3=False,flux4=False):
    if flux1 is not False:
        flux1 = np.nan_to_num(flux1,posinf=0.0, neginf=0.0)
    if flux2 is not False:
        flux2 = np.nan_to_num(flux2,posinf=0.0, neginf=0.0)
    if flux3 is not False:
        flux3 = np.nan_to_num(flux3,posinf=0.0, neginf=0.0)
    if flux4 is not False:
        flux4 = np.nan_to_num(flux4,posinf=0.0, neginf=0.0)

    totalidx = flux1+flux2+flux3+flux4
    massidx = mN-totalidx
    if flux1 is not False:
        flux1[massidx<0] = (flux1[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux2 is not False:
        flux2[massidx<0] = (flux2[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux3 is not False:
        flux3[massidx<0] = (flux3[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    if flux4 is not False:
        flux4[massidx<0] = (flux4[massidx<0]/totalidx[massidx<0])*mN[massidx<0]
    return flux1,flux2,flux3,flux4

############################
## Other physical/chemical 
############################
## physical variables: specific humidity; temp in degC, rhum in per cent
def humidity_measures(temp, rhum):
    M_w = 18.0                ## 18.0 g/mol, molar mass of water vapor;
    R_w = 461.52              ## 461.52 j/(kg K), specifica gas constant for water vapor; R_w = 1000R/M_w;
    ## e_sat, saturation vapor pressure METHOD Two
    T = temp + 273.15
    ## saturated water vapor pressure, use a different method compare to function (humidity_measures)
    e_sat = 0.6108*np.exp(17.27*temp/(temp+237.3))      # T is K, e_sat in kPa
    e_sat = e_sat * 1000
    ## water vapor pressure
    e_vp = e_sat*rhum/100          # vapor pressure = RH x saturation vapor pressure; RH is in percentage
    ## specific humidity
    p = 101325                ## 101,325 Pa, standard atmospheric pressure;
    M_d = 28.96               ## 28.96 g/mol, molar mass of dry air;
    q_atm = ((M_w/M_d)*e_vp)/(p-(1-(M_w/M_d))*e_vp)
    q_sat = ((M_w/M_d)*e_sat)/(p-(1-(M_w/M_d))*e_sat)
    return q_sat, q_atm, e_sat, e_vp
## EMPIRICAL - mass tranfer coefficient for NH4 in liquid boundary layer
## temp in deg C
def k_aq_NH4(temp):
    temp = temp + 273.15
    kl = 1.417*1e-12*(temp**4)
    return kl
## EMPIRICAL - mass transfer coefficient for NH3 in gas boudnary layer
def k_gas_NH3(temp,u,Z,zo):
    k = 0.41
    Sc = Sc_num(temp)
    ustar = k*u/(np.log(Z/zo))
    kg = 0.001+0.0462*ustar*(Sc**(-0.67))
    return kg
## resistance: resistance for aerodynamic and boundary layer resistance; 
## temp in degC; rhum in %; u in m/s; H is sensible heat flux in J/(m^2 s); Z is reference height in m; zo is surface roughness in m 
def resistance_aero_boundary(temp,rhum,u,H,Z,zo):
    temp = np.array(temp)
    rhum = np.array(rhum)
    u = np.array(u)
    H = np.array(H)
    ## temp in K
    T = temp + 273.15
    ## latent heat of vaporization; MJ per kg
    lambda_v = 2.45
    ## atmospheric pressuure; Pa
    p = 101325
    ## saturated water vapor pressure, use a different method compare to function (humidity_measures)
    es = 0.6108*np.exp(17.27*temp/(temp+237.3))      # T is K, es in kPa here
    es = es * 1000
    ## water vapor pressure
    ea = es*rhum/100                           # RH is in percentage
    ## water vapor deficit
   
    ## specific humidity
    q = (0.622*ea)/(p-0.378*ea)
    ## virtual temperature
    T_v = T/(1+0.608*q)
    ## specific gas constant of dry air: 287 J/kg/K
    R = 287.0
    ## acceleration of gravity
    g = 9.81
    ## Karman constant
    k = 0.41
    ## heat capcity of air: 1005 J/kg/K
    cpair = 1005.0
    ## density of air
    rho_air = p/(R*T_v)
    ## friction velocity
    ustar = k*u/(np.log(Z/zo))
    ## Monin-Obukhov length
    L = -T*(ustar**3)*rho_air*cpair/(k*g*H)
    ## stability correction function: psi
    psi = np.zeros(u.shape)
    ## stable condition
    psi[H<=0] = -5*Z/L[H<=0]  
    ## unstable condition
    X = np.zeros(u.shape)
    X[H>0] = (1-16*Z/L[H>0])**0.25
    psi[H>0] = np.log(((1+X[H>0])/2)**2)+np.log((1+X[H>0]**2)/2)-2*np.arctan(X[H>0])+np.pi/2
    ## aerodynamic resistance
    Ra = (np.log(Z/zo)-psi)**2/(k**2*u)
    
    B = 5
    Rb = 1/(B*ustar)
    return Ra+Rb
## physical: wind profile
## calculating mean wind speed at a specific height by knowing the wind speed at a reference height
## uref in m/s; height_ref and height_out in m; zo in m
def wind_profile(uref,height_ref,height_out,zo):
    uout = uref*(np.log(height_out/zo)/np.log(height_ref/zo))
    return uout   
## Reynold's number
def Re_num(temp,u,Z,zo):
    k=0.41
    ## friction velocity m/s
    ustar = k*u/(np.log(Z/zo))
    ## kinematic viscosity of air; m2/s
    v = 1.56e-5*((temp+273.15)/298.15)**(3/2)
    Re = ustar*zo/v
    return Re
## Schmidt number
def Sc_num(temp):
    ## diffusivity of NH3 in the air
    DNH3 = diffusivity_NH4(temp,phase="gaseous")
    ## kinematic viscosity of air; m2/s
    v = 1.56e-5*((temp+273.15)/298.15)**(3/2)
    Sc = v/DNH3
    return Sc

##############################
## model variables/parameters
##############################
## wind speed at 10m
wind_data_height = 10
## reference height is 2m
ref_height = 2
## density of air: 1.2754 kg/m3
rho_air = 1.2754
## density of water: 997 kg/m3
rho_water = 997
## density of soil particle: 2660 kg/m3; 2.66 g/cm3
rho_soil = 2660
## density of manure solids: 1460 kg/m3; 1.46g/cm3
manure_PD = 1460
## manure porosity; ref: Khater et al, 2015 cattle manure porosity
manure_porosity = 0.42
## manure bulk density
manure_BD = manure_PD*(1-manure_porosity)
## adsorption constant for manure; m3/m3
Kd_manure = 1.0
## NO3- diffusivity scaling factor
f_DNO3 = 1.3e-8/9.8e-10
## molar mass of air
M_air = 28.96
## molar mass of NH3
M_NH3 = 17
## moloar mass of H2O
M_H2O = 18
## sigma_v is the value of atomic diffusion volume in [lagoon system] (from Liley et al., 1984;
## Physical and chemical data)
sigma_v_air = 20.1
sigma_v_NH3 = 14.9
sigma_v_H2O = 12.7

## assuming the water holding capacity of manure is 3.0 g water/ g manure
absorb_factor = 3.0

## fraction of N_avail, N_resist and N_unavail; 50, 45, 5 per cent
## ref: CLM_FANv1 (Riddick et al., 2016)
f_avail = 0.5
f_resist = 0.45
f_unavail = 0.05

## temperature threshold for ruminants grazing, i.e., when Tmin>10, grazing
grazing_tempthreshold = 10.0
## fraction of ruminants manure N excreted while grazing; ref: FANv2
f_grz = 0.65
