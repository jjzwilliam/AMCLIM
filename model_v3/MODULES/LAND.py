from INPUT.input import *
import MODULES.MONITOR as _monitor
from CONFIG.config import *
from MODULES.PARAMETERS import *
from MODULES.FUNC import *
from MODULES.OUTPUT import output_encoding
import MODULES.UREASE as UREASE
import sys

###################################
## Crop info
###################################
## major crops
crop_list = ['barley',
            'cassava',
            'cotton',
            'groundnut',
            'maize',
            'millet',
            'oilpalm',
            'potato',
            'rapeseed',
            'rice',
            'rye',
            'sorghum',
            'soybean',
            'sugarbeet',
            'sugarcane',
            'sunflower',
            'wheat']
crop_idx = {}

###################################
## LAND parameters
###################################
## thickness of the topsoil layer: 7cm; mid point 3.5cm
z_topsoil = 0.07
p_topsoil = 0.035
## thickness of the 2nd soil layer (under topsoil); mid point 17.5cm
z_2ndsoil = 0.21
p_2ndsoil = 0.175
## assuming infiltration of manure water to the soil is 10mm/day (1cm/day; 10 000 g/m^2/day) ref: Vira et al.,2020 GMD (2x d0)
dailymaxinfil = 0.003 ## test: 3mm /day
## assuming the water holding capacity of manure is 3.0 g water/ g manure
absorb_factor = 3.0
## washoff coefficients: 0.1%/mm water for N species, and 0.05%/mm water for non N species (manure)
f_washoff_nonN = 0.0005
f_washoff_N = 0.001
## potential irrigation: 50 mm
irrig_water = 50*1e3
## days for seeds to germinate
day_germinate = 7.0

## thichkness of vertical layer 1, 2, 3, 4: 2cm(1), 5cm(2), 7cm(3), 14cm(4)
zlayers = [0.02, 0.05, 0.07, 0.14]
## midpoints of each layer
pmids = [0.01, 0.045, 0.105, 0.21]

## grazing 
## patch area; 0.25 m2
patch_area = 0.25
## grazing density; 2500 m2/head
grazing_density = {"BEEF_CATTLE":2500,"DAIRY_CATTLE":2500,"BUFFALO_BEEF":2500,"BUFFALO_DAIRY":2500,
                    "OTHER_CATTLE":2500,"SHEEP":400,"GOAT":400} 
## fraction of N_avail, N_resist and N_unavail; 50, 45, 5 per cent
## ref: CLM_FANv1 (Riddick et al., 2016)
f_avail = 0.5
f_resist = 0.45
f_unavail = 0.05
## source layer for NH3 emissions of grazing soils; 4mm (Moring et al., BG 2016)
z_source = 0.004
## fraction of effective source area for NH3 emission; annual urine coverage 17 %, dung coverage 4 %  
f_urine_patch = 0.17
f_dung_pat = 0.04
## fraction of FYM of dung pats
frac_FYM = 0.5
## grazing span days
grazing_span = 60

## Hourly met values of the active cells of this rank, kept in memory across the LAND runs of this process
## (CONFIG_met_cache_mb). The values are the ones read from the files, so results do not change; the cases
## of a run and the second simulated year then read each day of the met files once.
class MetCache:
    def __init__(self):
        self.cells_hint = None
        self.reset(None,None)

    def reset(self,rows,cells):
        self.rows = rows           ## (plat1, plat2) of the band
        self.cells = cells         ## [lat, lon] of the band: the cells whose values are kept
        self.values = {}           ## (field, day of year) -> [24, ncell] array
        self.nbytes = 0

    ## the cells to keep for a run over rows with active cells `mask`: the hint (e.g. the union over the
    ## storage categories of a livestock) when it covers them, otherwise the run's own cells
    def prepare(self,rows,mask):
        if self.rows == rows and self.cells is not None and not np.any(mask & ~self.cells):
            return
        cells = mask
        if self.cells_hint is not None:
            hint = np.asarray(self.cells_hint,dtype=bool)[rows[0]:rows[1],:]
            if not np.any(mask & ~hint):
                cells = hint
        self.reset(rows,cells.copy())

    ## positions of the run's active cells among the kept cells (None when they are the same)
    def positions(self,mask):
        if np.array_equal(mask,self.cells):
            return None
        return np.flatnonzero(mask[self.cells])

    def get(self,met,name,dayidx,positions):
        key = (name,day_of_year(dayidx))
        vals = self.values.get(key)
        if vals is None:
            vals = np.ascontiguousarray(met.hourly_values(name,dayidx)[...,self.cells])
            if self.nbytes + vals.nbytes <= CONFIG_met_cache_mb*1e6:
                vals.flags.writeable = False
                self.values[key] = vals
                self.nbytes += vals.nbytes
        if positions is not None:
            vals = vals[...,positions]
        return vals[...,np.newaxis,:]

MET_CACHE = MetCache()

## keep the met values of these cells ([lat, lon] of the whole grid) for the next LAND runs, e.g. the
## union of the cells of several runs that follow; None: the cells of each run
def set_met_cache_cells(cells):
    MET_CACHE.cells_hint = None if cells is None else np.asarray(cells,dtype=bool)

## Where N is applied, over the whole grid [lat,lon]: used to give the MPI ranks bands with about the same
## number of active cells (MODULES/BANDS.py). Only the band edges depend on these maps, not the results.
def chemfert_active_map(crop):
    fertds = open_static(infile_path+crop_data_path+crop+cropfileformat)
    return np.nan_to_num(fertds.TotalN.sel(year=sim_year).values) > 0

def manure_active_map(livestock_name,production_system,mms_cat,phase):
    manureds = open_ds(output_path+livestock_name+'.'+production_system+'.'+mms_cat+'.'+phase+\
                            '.'+str(sim_year)+'.manureapp.nc')
    total = sum(np.nan_to_num(manureds[var].values) for var in manureds.data_vars if not var.endswith('_water'))
    return total > 0

def grazing_active_map(livestock_name,production_system):
    livestockds = open_static(infile_path+animal_data_path+CONFIG_animal_file_dict[livestock_name])
    ## lvl idx 1 is the [Mixed] production system, 0 grassland (as in grazing_sim)
    lvl = 1 if production_system == "mixed" else 0
    return np.nan_to_num(livestockds['Excreted_N'][lvl].values) > 0

class LAND_module:
    ## rows=(first, last+1): the latitude rows of this rank (MODULES/BANDS.py); without it, the band of
    ## psize rows number prank, as before
    def __init__(self,prank,psize,fert_type,manure_added,urea_added,UA_added,avail_N_added,resist_N_added,unavail_N_added,\
    TAN_added,NO3_added,water_added,pH_value,grazing=False,rows=None):
        
        print('LAND Module - current fertilizer application is: '+str(fert_type))

        ## lat idx for parallelization
        if rows is not None:
            self.plat1,self.plat2 = rows
            psize = self.plat2-self.plat1
        else:
            self.plat1 = prank*psize
            self.plat2 = (prank+1)*psize

        
        ## array shape [lats,lons]
        field_shape = (psize,CONFIG_lons)
        ## the rank's band; restrict_to_cells() can reduce the arrays to the active cells of the band
        self.band_shape = field_shape
        self.cell_mask = None
        ## include the time dimension
        array_shape = (25,) + field_shape
        ## output shape
        outarray_shape = (Days,) + field_shape

        ## shape of 2 levels fields
        dlvl = (2,) + array_shape
        ## shape of 3 levels fields
        tlvl = (3,) + array_shape

        if fert_type == 'manure':
            ## feces input from MMS/HOUSING
            self.manure_added = manure_added
            self.manure = np.zeros(array_shape)
            ## feces pool
            self.manure_pool = np.zeros(array_shape)
            ## washoff flux of manure
            self.manure_washoff = np.zeros(array_shape)
            ## min amount of water in manure (function of T, RH)
            ## equilibrium moisture content, water content cannot be lower than this threshold under "natural" processes,
            ## i.e., without drying processes
            ## input of UA from poultry HOUSING/MMS
            self.UA_added = UA_added
            self.UA = np.zeros(array_shape)
            self.UA_pool = np.zeros(array_shape)
            self.UAwashoff = np.zeros(array_shape)
            ## input of available N component from MMS/HOUSING
            self.avail_N_added = avail_N_added
            self.avail_N = np.zeros(array_shape)
            ## Nitrogen pool that is available (easily) to form TAN
            self.avail_N_pool = np.zeros(array_shape)
            ## washoff flux of available org N 
            self.avail_N_washoff = np.zeros(array_shape)
            ## input of resistant N component from MMS/HOUSING
            self.resist_N_added = resist_N_added
            self.resist_N = np.zeros(array_shape)
            ## Nitrogen pool that is resistant (slowly) to form TAN
            self.resist_N_pool = np.zeros(array_shape)
            ## washoff flux of resistant org N 
            self.resist_N_washoff = np.zeros(array_shape)
            ## input of unavailable N component from MMS/HOUSING
            self.unavail_N_added = unavail_N_added
            self.unavail_N = np.zeros(array_shape)
            ## Nitrogen pool that is unavailable (cannot) to form TAN
            self.unavail_N_pool = np.zeros(array_shape)
            ## washoff flux of unavailable org N 
            self.unavail_N_washoff = np.zeros(array_shape)
            ## uric acid hydrolysis
            self.uahydrolysis = np.zeros(tlvl)
            ## decomposition of org N; 
            self.orgN_decomp = np.zeros(tlvl)
            ## water added from MMS/HOUSING
            self.water_added = water_added
            self.water = np.zeros(array_shape)
            ## total water pool of the system (soil water; manure water+soil water)
            ## TAN pool of the surface slurry
            self.slurry_TAN_pool = np.zeros(array_shape)
            ## TAN concentration of the surface slurry
            self.slurry_TAN_amount = np.zeros(array_shape)
            ## gas concentration of the surface slurry
            self.slurry_NH3_gas = np.zeros(array_shape)
            ## water pool of the surface slurry
            self.slurry_water_pool = np.zeros(array_shape)
            ## TAN infiltration from the surface slurry to the topsoil
            self.slurry_TANinfil = np.zeros(array_shape)
            ## TAN diffusion from the surface slurry to the topsoil
            self.slurry_TANdiffusiondown = np.zeros(array_shape)
            ## slurry pH
            self.slurry_pH = pH_value
            self.slurry_ccH = float(10**(-pH_value))
            ## NH3 emissions from grazing FYM
            self.NH3flux_FYM = np.zeros(array_shape)
            ## cropland area
            self.croplandarea = np.zeros(array_shape[1:])
            ## pasture/grassland area
            self.grasslandarea = np.zeros(array_shape[1:])
            ## area with manure/slurry application
            self.manureapparea = np.zeros(array_shape[1:])

            ## N pools buried in soils
            self.soil_TAN = np.zeros((2,)+field_shape)
            self.soil_NO3 = np.zeros((2,)+field_shape)
            self.soil_UAN = np.zeros((2,)+field_shape)
            self.soil_availN = np.zeros((2,)+field_shape)
            self.soil_resistN = np.zeros((2,)+field_shape)
            self.soil_unavailN = np.zeros((2,)+field_shape)

        else:
            ## cropping area for nitrate N fertilizer
            self.nitN_area = np.zeros(array_shape[1:])
            ## cropping area for ammonium N fertilizer
            self.ammN_area = np.zeros(array_shape[1:])
            ## cropping area for urea N fertilizer
            self.ureaN_area = np.zeros(array_shape[1:])
            ## potential irrigation water
            self.water_added = water_added
            self.water = np.zeros(array_shape)


        ############################
        ## fields with 1 level
        ############################
        #### inputs from fertilizers: urea, ammonium (TAN)
        ## urea input
        self.urea_added = urea_added
        self.urea = np.zeros(array_shape)
        ## TAN added from MMS/HOUSING
        self.TAN_added = TAN_added
        self.TAN = np.zeros(array_shape)
        ## NO3 from manure/mineral fertilizer
        self.NO3 = np.zeros(array_shape)
        ## NO3 from manure/mineral fertilizer
        self.NO3_added = NO3_added
        #### washoff fluxes: urea, TAN, NO3
        ## urea washoff
        self.ureawashoff = np.zeros(array_shape)
        ## TAN washoff 
        self.TANwashoff = np.zeros(array_shape)
        ## NO3 washoff
        self.NO3washoff = np.zeros(array_shape)
        #### volatilization flux: NH3
        ## final NH3 emission
        self.NH3flux = np.zeros(array_shape)

        #### met and soil fields:
        ## atmospheric resistances: 1) aerodynamic resistance, 2) boundary layer resistance
        self.R_atm = np.zeros(array_shape)
        ## evaporation
        self.evap = np.zeros(array_shape)
        ## rain fall (Note the unit)
        self.rainfall = np.zeros(array_shape)
        ## surface runoff rate (m/s)
        self.surfrunoffrate = np.zeros(array_shape)
        ## subsurface runoff rate (m/s)
        self.subrunoffrate = np.zeros(array_shape)
        ## relative humidity (%)
        self.rhum = np.zeros(array_shape)
        ## soil pH
        self.soil_pH = np.zeros((Days,) + field_shape)
        self.soil_ccH = np.zeros((Days,) + field_shape)

        ##############################
        ## fields with 2 levels
        ##############################
        #### soil properties: temperature, moisture
        ## soil temperature 0-7cm (surface, topsoil), 7-28cm (midsoil, deepsoil)
        self.soil_temp = np.zeros(dlvl)
        ## soil moisture 0-7cm (surface, topsoil), 7-28cm (midsoil, deepsoil)
        self.soil_moist = np.zeros(dlvl)
        ## soil porosity (moiture at saturation) 0-7cm (surface, topsoil), 7-28cm (midsoil, deepsoil)
        self.soil_satmoist = np.zeros(dlvl)
        #### N uptake: NH4+, NO3-
        ## uptake of NH4+ by plants (topsoil, midsoil)
        self.ammNuptake = np.zeros(dlvl)
        ## uptake of NO3- by plants (topsoil, midsoil)
        self.nitNuptake = np.zeros(dlvl)
        ## water uptake by plants
        self.wateruptake = np.zeros(dlvl)
        #### upwards fluxes: diffusion
        ## urea diffusion (aq) (topsoil->surface; midsoil->topsoil)
        self.ureadiffusionup = np.zeros(tlvl)
        ## TAN diffusion (aq) (topsoil->surface; midsoil->topsoil)
        self.TANdiffusionup = np.zeros(tlvl)
        ## NH3 diffusion (gas) (topsoil->surface; midsoil->topsoil)
        self.NH3diffusionup = np.zeros(tlvl)
        ## NO3 diffusion (aq) (topsoil->surface; midsoil->topsoil)
        self.NO3diffusionup = np.zeros(tlvl)

        ##############################
        ## fields with 3 levels
        ##############################
        #### variables affected by management
        ## soil water content (after irrigation/watering)
        self.theta = np.zeros(tlvl)
        ## soil water drainage (m/s) (Note the difference between infiltration and drainage)
        self.drainagerate = np.zeros(tlvl)
        #### N pools and concentrations: urea, TAN (NH4 + NH3), NO3
        ## urea pools (surface, topsoil, midsoil)
        self.urea_pool = np.zeros(tlvl)
        ## urea concentrations (surface, topsoil, midsoil)
        self.urea_amount = np.zeros(tlvl)
        ## TAN pools (surface, topsoil, midsoil)
        self.TAN_pool = np.zeros(tlvl)
        ## TAN concentrations (surface, topsoil, midsoil)
        self.TAN_amount = np.zeros(tlvl)
        ## NH3 gaseous concentrations (surface, topsoil, midsoil)
        self.NH3_gas = np.zeros(tlvl)
        ## NO3- pools (surface, topsoil, midsoil)
        self.NO3_pool = np.zeros(tlvl)
        ## NO3- concentrations (surface, topsoil, midsoil)
        self.NO3_amount = np.zeros(tlvl)

        #### downwards fluxes: diffusion, infiltration (leaching)
        ## urea diffusion (aq) (surface->topsoil, topsoil->midsoil, midsoil->deep soil)
        self.ureadiffusiondown = np.zeros(tlvl)
        ## TAN diffusion (aq) (surface->topsoil, topsoil->midsoil, midsoil->deep soil)
        self.TANdiffusiondown = np.zeros(tlvl)
        ## NH3 diffusion (gas) (surface->topsoil, topsoil->midsoil, midsoil->deep soil)
        self.NH3diffusiondown = np.zeros(tlvl)
        ## NO3 diffusion (aq) (surface->topsoil, topsoil->midsoil, midsoil->deep soil)
        self.NO3diffusiondown = np.zeros(tlvl)
        ## urea infiltration/leaching
        self.ureainfil = np.zeros(tlvl)
        ## TAN infiltration/leaching
        self.TANinfil = np.zeros(tlvl)
        ## NO3 infiltration/leaching 
        self.NO3infil = np.zeros(tlvl)

        #### chemical transformations: urea hydrolysis, nitrification
        ## urea hydrolysis
        self.ureahydrolysis = np.zeros(tlvl)
        ## nitrification
        self.NH4nitrif = np.zeros(tlvl)

        #### variables: resistances
        ## resistances
        self.Rdiffaq = np.zeros(tlvl)
        self.Rdiffgas = np.zeros(tlvl)
        
        
        ## pH and H+ ions concentration
        self.pH = pH_value
        self.cc_H = float(10**(-pH_value))

        ## adsorption 
        self.Kd = np.zeros(array_shape[1:])

        ## irrigation idx
        self.irrigation_idx = np.zeros(array_shape[1:])

        ## output fields
        self.o_NH3flux = np.zeros(outarray_shape)
        self.o_washoff = np.zeros(outarray_shape)
        self.o_nitrif = np.zeros(outarray_shape)
        self.o_NH4leaching = np.zeros(outarray_shape)
        self.o_diffaq = np.zeros(outarray_shape)
        self.o_diffgas = np.zeros(outarray_shape)
        self.o_ammNuptake = np.zeros(outarray_shape)
        self.o_nitNuptake = np.zeros(outarray_shape)
        self.o_NO3washoff = np.zeros(outarray_shape)
        self.o_NO3leaching = np.zeros(outarray_shape)
        self.o_NO3diff = np.zeros(outarray_shape)
        ## urease scheme (CONFIG_urease): hourly urease factor M per soil layer and
        ## its daily mean in the 0-2 cm layer (output, dimensionless)
        self.urease_on = False
        if CONFIG_urease is True:
            self.urease_M = np.ones(tlvl)
            self.o_ureaseM = np.full(outarray_shape,np.nan)


        if grazing is True:
            self.pastarea = np.zeros(field_shape)
            self.dailysourcearea = np.zeros(field_shape)
            self.tempmin10d_avg = np.zeros(outarray_shape)
            self.grazing_dailyidx = np.zeros(outarray_shape)
            self.grazing_days = np.zeros(field_shape)
            self.grazing_periods = np.zeros(field_shape)
            self.f_ruminants_grazing = np.zeros(field_shape)
            ##
            self.urine_N = np.zeros(array_shape)
            self.manure_N = np.zeros(array_shape)
            self.urine = np.zeros(array_shape)
            self.manure_water = np.zeros(array_shape)
            ## manure pools of FYM and dung
            self.manure_pool_FYM = np.zeros(array_shape)
            self.manure_pool_dung = np.zeros(array_shape)
            ## manure washoff
            self.manure_washoff_FYM = np.zeros(array_shape)
            self.manure_washoff_dung = np.zeros(array_shape)
            ## water pools of FYM and dung
            self.Total_water_pool_FYM = np.zeros(array_shape)
            self.Total_water_pool_dung = np.zeros(array_shape)
            ## org N pools of FYM and dung
            self.avail_N_pool_FYM = np.zeros(array_shape)
            self.resist_N_pool_FYM = np.zeros(array_shape)
            self.unavail_N_pool_FYM = np.zeros(array_shape)
            self.avail_N_pool_dung = np.zeros(array_shape)
            self.resist_N_pool_dung = np.zeros(array_shape)
            self.unavail_N_pool_dung = np.zeros(array_shape)
            ## org N washoff from FYM and dung
            self.avail_N_washoff_FYM = np.zeros(array_shape)
            self.resist_N_washoff_FYM = np.zeros(array_shape)
            self.unavail_N_washoff_FYM = np.zeros(array_shape)
            self.avail_N_washoff_dung = np.zeros(array_shape)
            self.resist_N_washoff_dung = np.zeros(array_shape)
            self.unavail_N_washoff_dung = np.zeros(array_shape)
            ## NH3 emissions from grazing FYM and dung
            self.NH3flux_FYM = np.zeros(array_shape)
            self.ureawashoff_FYM = np.zeros(array_shape)
            self.TANwashoff_FYM = np.zeros(array_shape)
            self.NH3flux_dung = np.zeros(array_shape)
            self.TANwashoff_dung = np.zeros(array_shape)
            self.o_NH3flux_FYM = np.zeros(outarray_shape)
            self.o_washoff_FYM = np.zeros(outarray_shape)
            self.o_nitrif_FYM = np.zeros(outarray_shape)
            self.o_NH4leaching_FYM = np.zeros(outarray_shape)
            self.o_diffaq_FYM = np.zeros(outarray_shape)
            self.o_diffgas_FYM = np.zeros(outarray_shape)
            self.o_NH3flux_dung = np.zeros(outarray_shape)
            self.o_washoff_dung = np.zeros(outarray_shape)
            self.o_nitrif_dung = np.zeros(outarray_shape)
            self.o_NH4leaching_dung = np.zeros(outarray_shape)
            self.o_diffaq_dung = np.zeros(outarray_shape)
            self.o_diffgas_dung = np.zeros(outarray_shape)
            ## manure orgN and TAN (incl. urea) enter soils
            self.o_soil_orgN_FYM = np.zeros(outarray_shape)
            self.o_soil_TAN_FYM = np.zeros(outarray_shape)
            self.o_soil_orgN_dung = np.zeros(outarray_shape)
            self.o_soil_TAN_dung = np.zeros(outarray_shape)
            self.o_soil_orgN = np.zeros(outarray_shape)
            self.o_soil_TAN = np.zeros(outarray_shape)
        
    def sim_env(self,dayidx):
        _monitor.day(dayidx)
        #### environmental conditions: hourly met data of the day for this rank's rows
        met = MetReader(self.plat1,self.plat2)
        if self.cell_mask is not None and CONFIG_met_cache_mb > 0 and not getattr(self,"_met_read_once",False):
            if getattr(self,"_met_positions",False) is False:
                MET_CACHE.prepare((self.plat1,self.plat2),self.cell_mask)
                self._met_positions = MET_CACHE.positions(self.cell_mask)
            positions = self._met_positions
            met_values = lambda name: MET_CACHE.get(met,name,dayidx,positions)
        else:
            met_values = lambda name: self.compress(met.hourly_values(name,dayidx))
        ## soil temperature; K to degC
        self.soil_temp[0,1:] = met_values("stl1") - 273.15
        self.soil_temp[1,1:] = met_values("stl2") - 273.15
        ## soil moisture; m3/m3
        self.soil_moist[0,1:] = met_values("swvl1")
        self.soil_moist[1,1:] = met_values("swvl2")
        self.soil_moist = np.maximum(self.soil_moist,0.0)

        ## relative humidity 
        self.rhum[1:] = met_values("rhum2m")
        ## evaporation from bare soil; m to g/m2/s
        self.evap[1:] = met_values("evabs")*(-1e6)/(timestep*3600)
        ## rainfall; kg/m2 to g/m2/s
        self.rainfall[1:] = met_values("tcrw")*1e3/(timestep*3600)
        ## surface runoff; m to m/s
        self.surfrunoffrate[1:] = met_values("sro")/(timestep*3600)
        ## sub-surface runoff; m to m/s
        self.subrunoffrate[1:] = met_values("ssro")/(timestep*3600)
        ## atmospheric resistances; s/m
        self.R_atm[1:] = met_values("RAM1")+met_values("RB1")

        ## soil porosity from bulk density (kg/dm3); static, so computed on the first day only
        if getattr(self,"_soilporosity",None) is None:
            soilbd_ds = open_static(infile_path+soil_data_path+soilbdfile)
            soilbd = self.band(soilbd_ds.T_BULK_DEN.values)
            self._soilporosity = 1 - (soilbd/(rho_soil/1000))
        self.soil_satmoist[:] = self._soilporosity
        self.soil_satmoist = np.minimum(self.soil_satmoist,0.99)
        self.soil_moist = np.maximum(self.soil_moist,0.0)
           
    
    def met_input_interp(self,template):
        ##################################
        ## fill land input data
        ##################################
        self.soil_temp[0] = field_var_fill(sd_template=template,
                                            input_field=self.soil_temp[0])  ## degC
        self.soil_temp[1] = field_var_fill(sd_template=template,
                                            input_field=self.soil_temp[1]) ## degC
        self.evap = field_var_fill(sd_template=template,
                                            input_field=self.evap) ## g/day
        self.soil_moist[0]= field_var_fill(sd_template=template,
                                            input_field=self.soil_moist[0])  ## m3/m3
        self.soil_moist[1] = field_var_fill(sd_template=template,
                                            input_field=self.soil_moist[1])  ## m3/m3
        self.soil_satmoist[0] = field_var_fill(sd_template=template,
                                            input_field=self.soil_satmoist[0]) ## m3/m3
        self.soil_satmoist[1] = field_var_fill(sd_template=template,
                                            input_field=self.soil_satmoist[1]) ## m3/m3
        self.R_atm = field_var_fill(sd_template=template,
                                            input_field=self.R_atm)  ## s/m
        self.surfrunoffrate = field_var_fill(sd_template=template,
                                            input_field=self.surfrunoffrate)  ## m/day
        self.subrunoffrate = field_var_fill(sd_template=template,
                                            input_field=self.subrunoffrate)  ## m/day
        self.soil_moist[self.soil_moist>self.soil_satmoist] = self.soil_satmoist[self.soil_moist>self.soil_satmoist]
        return


    ## a 2-D input field for this rank: its latitude band (rows plat1:plat2), reduced to the active cells
    ## when restrict_to_cells() was called
    def band(self,field2d):
        return self.compress(field2d[self.plat1:self.plat2,:])

    ## reduce the last two (lat, lon) dimensions of a band array to the active cells, kept as (1, ncell)
    def compress(self,arr):
        if self.cell_mask is None:
            return arr
        return self._compressed(np.asarray(arr),self.cell_mask)

    ## (boolean indexing of the last two axes gives a transposed array; keep it C-ordered for speed)
    @staticmethod
    def _compressed(arr,mask):
        return np.ascontiguousarray(arr[...,mask][...,np.newaxis,:])

    ## Compute only the cells of the band where something is applied (mask: [lat,lon] of the band).
    ## Every array of the object over the band is reduced to those cells; cells are independent, so
    ## their values are the same as in a run over the whole band. expand_outputs() puts the daily
    ## outputs back on the band grid.
    def restrict_to_cells(self,mask):
        mask = np.asarray(mask,dtype=bool)
        assert mask.shape == self.band_shape and self.cell_mask is None
        print("Active cells: "+str(int(mask.sum()))+" of "+str(mask.size))
        for name,val in list(vars(self).items()):
            if isinstance(val,np.ndarray) and val.ndim >= 2 and val.shape[-2:] == self.band_shape:
                setattr(self,name,self._compressed(val,mask))
        self.cell_mask = mask
        return

    ## daily outputs back on the band grid; cells that were not computed get 0, or NaN for urease M.
    ## nan_cells(name), if given, returns the band cells of output `name` that get NaN instead,
    ## as a run over the whole band gives there.
    def expand_outputs(self,nan_cells=None):
        if self.cell_mask is None:
            return
        ncell = int(self.cell_mask.sum())
        for name,val in list(vars(self).items()):
            if name.startswith("o_") and isinstance(val,np.ndarray) and val.ndim >= 2 and val.shape[-2:] == (1,ncell):
                fill = np.nan if name == "o_ureaseM" else 0.0
                full = np.full(val.shape[:-2]+self.band_shape,fill)
                if nan_cells is not None:
                    full[...,nan_cells(name)] = np.nan
                full[...,self.cell_mask] = val[...,0,:]
                setattr(self,name,full)
        return

    ## a static 2-D field repeated for every day of the run, for this rank's latitude band only
    def band_daily_field(self,field2d):
        field = np.zeros((CONFIG_mtrx2[0],)+self.band(field2d).shape)
        field[:] = self.band(field2d)
        return field

    def spreading_time(self,fert_type='mineral',
                        crop_type=None,N_input=None,plant_calendar=None,harvest_calendar=None,
                        fert_freq=None,soil_pH=None):
        ## arrays cover this rank's latitude band only
        plant_calendar = self.band(plant_calendar)
        harvest_calendar = self.band(harvest_calendar)
        N_input = self.band(N_input)
        band_shape = (CONFIG_mtrx2[0],)+plant_calendar.shape
        N_app = np.zeros(band_shape)
        water_app = np.zeros(band_shape)
        ## mark all application day
        N_app_mark = np.zeros(band_shape)

        for dd in np.arange(CONFIG_mtrx2[0]):
            N_app[dd][dd==plant_calendar] = N_input[dd==plant_calendar]/2
            water_app[dd][dd==plant_calendar+1] = irrig_water
            N_app[dd][dd==np.floor((plant_calendar+harvest_calendar)/2)] = N_input[dd==np.floor((plant_calendar+harvest_calendar)/2)]/2

        N_app_mark[N_app!=0] = 1
           
        ## determine soil pH after urea application
        if soil_pH is not None:
            self.soil_pH = soil_pH_postapp(base_pH=soil_pH,app_timing_map=N_app_mark,fert_pH=8.5)
            self.soil_ccH = 10**(-self.soil_pH)
        return N_app,water_app

    def chem_fert_type(self):
        ## country level chemical fertilizer use: 1) ammonium N, 2) nitrate N, 3) urea N
        fertds = open_static(infile_path+crop_data_path+fertfilename)
        nitN = fertds.nitrate_fert.sel(year=sim_year).values
        ammN = fertds.ammonium_fert.sel(year=sim_year).values
        ureaN = fertds.urea_fert.sel(year=sim_year).values
        totalN = nitN + ammN + ureaN
        fnitN = nitN/totalN
        fnitNmean = np.nansum(nitN)/np.nansum(totalN)
        fammN = ammN/totalN
        fammNmean = np.nansum(ammN)/np.nansum(totalN)
        fureaN = ureaN/totalN
        fureaNmean = np.nansum(ureaN)/np.nansum(totalN)
        return fnitN, fammN, fureaN, fnitNmean, fammNmean, fureaNmean
    
    def crop_calendar(self,filepath):
        ## crop calendar dataset
        cropcalds = open_ds(filepath)
        ## read planting and harvesting dates

        ## new GGCMI crop calendar with ir,rf classification
        plantdate = cropcalds.planting_day.values
        harvestdate = cropcalds.harvesting_day.values
        harvestdate[harvestdate<plantdate] = harvestdate[harvestdate<plantdate]+Days
        return plantdate,harvestdate

    def chem_fert_input(self,crop):
        ## read N application rates dataset for crops
        fertds = open_static(infile_path+crop_data_path+crop+cropfileformat)
        ## crop calendar dataset
        ## new GGCMI crop calendar
        cropcalspath = infile_path+crop_data_path+crop_GGCMI_p3_calendar+crop+crop_GGCMI_p3_calendarformat
        ## base soil pH dataset
        soilpHds = open_static(infile_path+soil_data_path+soilpHfile)

        totalN = fertds.TotalN.sel(year=sim_year).values*1e3
        print("Total N: ",np.nansum(self.band(totalN)/1e9))
        ## N application rate is interpolated;
        rateN = fertds.Nrate.sel(year=sim_year).values*1e3/1e4

        ################################
        ## remove negative rates/totals  
        ## (negative values should be removed in preprocessing, just in case)        
        ################################
        rateN = np.maximum(rateN,0)
        totalN = np.maximum(totalN,0)

        croparea = fertds.croparea.values*1e4
        croparea[totalN!=0] = totalN[totalN!=0]/rateN[totalN!=0]
        croparea = np.nan_to_num(croparea)
        ## at least, there will be two applications
        ## 1st: at the start of planting, 2nd: between planting and harvesting
        app_freq = totalN/(rateN*croparea)
        ## the maximum application frequency in a year is 6

        ## read planting and harvesting dates
        plantidx, harvestidx = self.crop_calendar(filepath = cropcalspath)

        soilph = self.band_daily_field(soilpHds.T_PH_H2O.values)
        self.pH = soilph
        self.cc_H = 10**(-self.pH)

        chem_N_tocrop,water_to_crop = self.spreading_time(fert_type='mineral',
                        crop_type=crop,N_input=rateN,plant_calendar=plantidx,harvest_calendar=harvestidx,
                        fert_freq=app_freq,soil_pH = soilph)
        fnitN, fammN, fureaN, nitmean, ammmean, ureamean = self.chem_fert_type()
        ## when there is no country-level information for fertilizer type, use global mean value
        fnitN[(np.isnan(fnitN))&(totalN!=0)] = nitmean
        fammN[(np.isnan(fammN))&(totalN!=0)] = ammmean
        fureaN[(np.isnan(fureaN))&(totalN!=0)] = ureamean
        ## N rate of three types of fertilizer;
        ## the fraction of usage is represented by the 
        ## fractional cropping area that uses the corresponding N fertilizer
        self.NO3_added = chem_N_tocrop
        self.nitN_area = self.band(fnitN)  * self.band(croparea) 
        self.TAN_added = chem_N_tocrop
        self.ammN_area = self.band(fammN)  * self.band(croparea) 
        self.urea_added = chem_N_tocrop
        self.ureaN_area = self.band(fureaN)  * self.band(croparea) 
        self.water_added = water_to_crop
        print("NO3 N:",np.nansum(np.nansum(self.NO3_added,axis=0)*self.nitN_area)/1e9)
        print("TAN N:",np.nansum(np.nansum(self.TAN_added,axis=0)*self.ammN_area)/1e9)
        print("urea N:",np.nansum(np.nansum(self.urea_added,axis=0)*self.ureaN_area)/1e9)
        ## met data interpolation
        self.met_input_interp(self.band(totalN))
        return

    def pp_chem_fert_input(self,crop,yearofsim,ncfile_o=False):
        ## read N application rates dataset for crops
        fertds = open_static(infile_path+crop_data_path+crop+cropfileformat)

        totalN = fertds.TotalN.sel(year=yearofsim).values*1e3
        print("Total N: ",np.nansum(totalN/1e9)," GgN")
        ## N application rate is interpolated;
        rateN = fertds.Nrate.sel(year=yearofsim).values*1e3/1e4

        ################################
        ## remove negative rates/totals  
        ## (negative values should be removed in preprocessing, just in case)        
        ################################
        rateN = np.maximum(rateN,0)
        totalN = np.maximum(totalN,0)
        
        croparea = fertds.croparea.values*1e4
        croparea[totalN!=0] = totalN[totalN!=0]/rateN[totalN!=0]
        croparea = np.nan_to_num(croparea)
        ## at least, there will be two applications
        ## 1st: at the start of planting, 2nd: between planting and harvesting
        
        fnitN, fammN, fureaN, nitmean, ammmean, ureamean = self.chem_fert_type()
        ## when there is no country-level information for fertilizer type, use global mean value
        fnitN[(np.isnan(fnitN))&(totalN!=0)] = nitmean
        fammN[(np.isnan(fammN))&(totalN!=0)] = ammmean
        fureaN[(np.isnan(fureaN))&(totalN!=0)] = ureamean
        ## N rate of three types of fertilizer;
        ## the fraction of usage is represented by the 
        ## fractional cropping area that uses the corresponding N fertilizer
        self.nitN_area = fnitN * croparea
        self.ammN_area = fammN* croparea
        self.ureaN_area = fureaN  * croparea

        nitN = np.nansum(rateN*self.nitN_area)
        ammN = np.nansum(rateN*self.ammN_area)
        ureaN = np.nansum(rateN*self.ureaN_area)
        diffN = (np.nansum(totalN) - nitN - ammN - ureaN)

        print("check diff: ",(diffN), "gN")


        ## output crop fert info
        if ncfile_o is True:
            ## define output dims
            nlat = CONFIG_lats
            nlon = CONFIG_lons
            lats = CONFIG_lat_north - CONFIG_dlat*np.arange(nlat)
            lons = CONFIG_lon_west + CONFIG_dlon*np.arange(nlon)

            outds = xr.Dataset(
                data_vars=dict(
                    Nrate=(['lat','lon'],rateN),
                    ammN_area=(['lat','lon'],self.ammN_area),
                    ureaN_area=(['lat','lon'],self.ureaN_area),
                    nitN_area=(['lat','lon'],self.nitN_area),
                            ),
                coords = dict(
                    lon=(["lon"], lons),
                    lat=(["lat"], lats),
                            ),
                attrs=dict(
                    model_version=AMCLIM_VERSION,
                    description="AMCLIM-Land_chem_fert:"+\
                        " N application rates and corresponding areas of three types of fertilizer in " +\
                            str(yearofsim),
                    info ="Ammonium, urea, nitrate fertilizing area (m^2) for: "+str(crop),
                ),
            )

            outds.Nrate.attrs["unit"] = 'gN/m^2'
            outds.Nrate.attrs["long name"] = 'N application rate'
            outds.ammN_area["unit"] = 'm^2'
            outds.ammN_area["long name"] = 'Ammonium fertilizer area'
            outds.ureaN_area["unit"] = 'm^2'
            outds.ureaN_area["long_name"] = 'Urea fertilizer area'
            outds.nitN_area["unit"] = 'm^2'
            outds.nitN_area["long name"] = 'Nitrate fertilizer area'

            ## read back as model input: kept float64
            encoding = output_encoding(outds,keep_float64=True)

            _monitor.to_netcdf(outds,output_path+'chemfertinfo.'+str(crop)+'.'+str(yearofsim)+'.nc',encoding=encoding)
            print("ncfile saved.")
        return

    def manure_fert_input(self,livestock_name,production_system,mms_cat,phase,crop=None):
        print("Livestock: ",livestock_name,"Production system: ",production_system)
        print("MMS category: ",mms_cat,"Phase: ",phase)
        ## read N application rates dataset for crops
        manureds = open_ds(output_path+livestock_name+'.'+production_system+'.'+mms_cat+'.'+phase+\
                                '.'+str(sim_year)+'.manureapp.nc')
        ## crop calendar dataset
        calds = open_static(infile_path+crop_data_path+manure_appcalendar)

        soilpHds = open_static(infile_path+soil_data_path+soilpHfile)
        self.pH = self.band_daily_field(soilpHds.T_PH_H2O.values)
        self.pH[:] = pH_info[livestock_name]
        self.cc_H = 10**(-self.pH)

        tan = np.zeros(CONFIG_mtrx[1:])
        manure = np.zeros(CONFIG_mtrx[1:])
        water = np.zeros(CONFIG_mtrx[1:])
        uan = np.zeros(CONFIG_mtrx[1:])
        availN = np.zeros(CONFIG_mtrx[1:])
        resistN = np.zeros(CONFIG_mtrx[1:])
        unavailN = np.zeros(CONFIG_mtrx[1:])

        spring_TAN = manureds.spring_TAN.values
        spring_UAN = manureds.spring_UAN.values
        spring_manure = manureds.spring_manure.values
        spring_water = manureds.spring_water.values
        spring_avail_N = manureds.spring_availN.values
        spring_resist_N = manureds.spring_resistN.values
        spring_unavail_N = manureds.spring_unavailN.values

        winter_TAN = manureds.winter_TAN.values
        winter_UAN = manureds.winter_UAN.values
        winter_manure = manureds.winter_manure.values
        winter_water = manureds.winter_water.values
        winter_avail_N = manureds.winter_availN.values
        winter_resist_N = manureds.winter_resistN.values
        winter_unavail_N = manureds.winter_unavailN.values

        spring_plantdate = calds.spring_plant_mean.values
        winter_plantdate = calds.winter_plant_mean.values

        ## areas of manure application
        ## slurry: 3mm (3kg/m2 or 30 tons/hectare)
        ## solid manure: 1kg/m2 or 10 tons/hectare
        if phase == "liquid":
            croparea = spring_water/3e3
        elif phase == "solid":
            croparea = (spring_manure+spring_water)/1e3
        self.manureapparea = self.band(croparea)
        self.manureapparea = np.nan_to_num(self.manureapparea)

        for dd in np.arange(Days):

            tan[spring_plantdate==dd] = spring_TAN[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            uan[spring_plantdate==dd] = spring_UAN[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            manure[spring_plantdate==dd] = spring_manure[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            water[spring_plantdate==dd] = spring_water[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            availN[spring_plantdate==dd] = spring_avail_N[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            resistN[spring_plantdate==dd] = spring_resist_N[spring_plantdate==dd]/croparea[spring_plantdate==dd]
            unavailN[spring_plantdate==dd] = spring_unavail_N[spring_plantdate==dd]/croparea[spring_plantdate==dd]

            self.TAN_added[dd] = self.band(tan)
            self.UA_added[dd] = self.band(uan)
            self.manure_added[dd] = self.band(manure)
            self.water_added[dd] = self.band(water)
            self.avail_N_added[dd] = self.band(availN)
            self.resist_N_added[dd] = self.band(resistN)
            self.unavail_N_added[dd] = self.band(unavailN)

            tan[:] = 0.0
            uan[:] = 0.0
            manure[:]  = 0.0
            water[:]  = 0.0
            availN[:] = 0.0
            resistN[:]  = 0.0
            unavailN[:]  = 0.0
        
            tan[winter_plantdate==dd] = winter_TAN[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            uan[winter_plantdate==dd] = winter_UAN[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            manure[winter_plantdate==dd] = winter_manure[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            water[winter_plantdate==dd] = winter_water[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            availN[winter_plantdate==dd] = winter_avail_N[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            resistN[winter_plantdate==dd] = winter_resist_N[winter_plantdate==dd]/croparea[winter_plantdate==dd]
            unavailN[winter_plantdate==dd] = winter_unavail_N[winter_plantdate==dd]/croparea[winter_plantdate==dd]

        return 


    ## N pools buried in soils after certain amount of time 
    ## this is to prevent N pools accumulating in soils for too long (<360 days)
    def soil_buried_N(self,dayidx,springplantidx,winterplantidx):

        spanday = 360
        self.soil_TAN[0][springplantidx+spanday==dayidx] = np.nansum(self.TAN_pool[:,-1],axis=0)[springplantidx+spanday==dayidx]
        self.soil_NO3[0][springplantidx+spanday==dayidx] = np.nansum(self.NO3_pool[:,-1],axis=0)[springplantidx+spanday==dayidx]
        self.soil_UAN[0][springplantidx+spanday==dayidx] = self.UA_pool[-1][springplantidx+spanday==dayidx]
        self.soil_availN[0][springplantidx+spanday==dayidx] = self.avail_N_pool[-1][springplantidx+spanday==dayidx]
        self.soil_resistN[0][springplantidx+spanday==dayidx] = self.resist_N_pool[-1][springplantidx+spanday==dayidx]
        self.soil_unavailN[0][springplantidx+spanday==dayidx] = self.unavail_N_pool[-1][springplantidx+spanday==dayidx]

        self.TAN_pool[:,:,springplantidx+spanday==dayidx] = 0.0
        self.NO3_pool[:,:,springplantidx+spanday==dayidx] = 0.0
        self.UA_pool[:,springplantidx+spanday==dayidx] = 0.0
        self.avail_N_pool[:,springplantidx+spanday==dayidx]  = 0.0
        self.resist_N_pool[:,springplantidx+spanday==dayidx]  = 0.0
        self.unavail_N_pool[:,springplantidx+spanday==dayidx]  = 0.0

        self.soil_TAN[1][winterplantidx+spanday==dayidx] = np.nansum(self.TAN_pool[:,-1],axis=0)[winterplantidx+spanday==dayidx]
        self.soil_NO3[1][winterplantidx+spanday==dayidx] = np.nansum(self.NO3_pool[:,-1],axis=0)[winterplantidx+spanday==dayidx]
        self.soil_UAN[1][winterplantidx+spanday==dayidx] = self.UA_pool[-1][winterplantidx+spanday==dayidx]
        self.soil_availN[1][winterplantidx+spanday==dayidx] = self.avail_N_pool[-1][winterplantidx+spanday==dayidx]
        self.soil_resistN[1][winterplantidx+spanday==dayidx] = self.resist_N_pool[-1][winterplantidx+spanday==dayidx]
        self.soil_unavailN[1][winterplantidx+spanday==dayidx] = self.unavail_N_pool[-1][winterplantidx+spanday==dayidx]

        self.TAN_pool[:,:,winterplantidx+spanday==dayidx] = 0.0
        self.NO3_pool[:,:,winterplantidx+spanday==dayidx] = 0.0
        self.UA_pool[:,winterplantidx+spanday==dayidx] = 0.0
        self.avail_N_pool[:,winterplantidx+spanday==dayidx] = 0.0
        self.resist_N_pool[:,winterplantidx+spanday==dayidx] = 0.0
        self.unavail_N_pool[:,winterplantidx+spanday==dayidx] = 0.0

    ## irrigation of the land
    def irrigation_event(self,dayidx,plant_calendar,harvest_calendar,irrigation_map,theta_WP,theta_FC):
        if dayidx >= Days:
            dayidx = int(dayidx - np.floor(dayidx/Days)*Days)
        ## justify if the soil water content is lower than the wilting point
        soil_water_deficit = (self.theta[1,0] + self.theta[2,0])/2 - theta_WP
        ## only for the periods of growing season
        soil_water_deficit[dayidx<=plant_calendar] = 1.0
        soil_water_deficit[dayidx>=harvest_calendar] = 1.0
        ## only for irrigated croplands (idx=2), excluding rainfed croplands
        ## Note that irrigated cropland index is 2 (rainfed cropland index is 1)
        soil_water_deficit[irrigation_map!=2] = 1.0
        ## update irrigation idx field: if soil water is insufficient, area plus 1.0
        self.irrigation_idx[soil_water_deficit<=0] = self.irrigation_idx[soil_water_deficit<=0] + 1.0

        ## water is added when irrigation idx is 1.0 (soil water content is lower than wilting point)
        ## water is added til the soil moisture of the top three layer (0-14cm) is equivalent to the field capacity
        ## m3/m3 change to g/m2
        self.water_added[dayidx][self.irrigation_idx==1.0] = theta_FC[self.irrigation_idx==1.0]*(zlayers[0]+zlayers[1]+zlayers[2])*1e6
        self.water_added[dayidx][irrigation_map!=2] = 0.0
        self.water[7] = self.water_added[dayidx]
        ## reset irrigation idx
        self.irrigation_idx[:] = 0.0


    ## soil water content of each layer after irrigation
    ## techs: 1. irrigated - irrigation water, also including surface application of slurry
    ##        2. disk - slurry being incorporated 
    ##        3. injection - slurry being injected
    def post_soil_moist(self,theta1,theta2,theta3,theta_sat,water_added,tech='irrigated'):
        z_added = water_added/1e6
        delta_z1 = (theta_sat-theta1)*zlayers[0]
        delta_z2 = (theta_sat-theta2)*zlayers[1]
        
        ## water is added from the surface, i.e., irrigation, surface application of slurry 
        if tech == "irrigated":
            post_theta1 = (theta1*zlayers[0]+z_added)/zlayers[0]
            post_theta1 = np.minimum(post_theta1,theta_sat)
            water_left = z_added - delta_z1
            water_left = np.maximum(water_left,0.0)
            post_theta2 = (theta2*zlayers[1]+water_left)/zlayers[1]
            post_theta2 = np.minimum(post_theta2,theta_sat)
            water_left = water_left - delta_z2
            water_left = np.maximum(water_left,0.0)
            post_theta3 = (theta3*zlayers[2]+water_left)/zlayers[2]
            post_theta3 = np.minimum(post_theta3,theta_sat)
        ## water is considered to be well mixed at the top two layers by incoporation
        elif tech == 'disk':
            post_theta1 = (theta1*zlayers[0]+theta2*zlayers[1]+z_added)/(zlayers[0]+zlayers[1])
            post_theta1 = np.minimum(post_theta1,theta_sat)
            post_theta2 = post_theta1
            water_left = z_added - delta_z1 - delta_z2
            water_left = np.maximum(water_left,0.0)
            post_theta3 = (theta3*zlayers[2]+water_left)/zlayers[2]
            post_theta3 = np.minimum(post_theta3,theta_sat)
        ## water is directly injected to the third soil layer
        ## the soil moisture of the top two layers remains unchanged
        elif tech == 'injection':
            post_theta1 = theta1
            post_theta2 = theta2
            post_theta3 = (theta3*zlayers[2]+z_added)/zlayers[2]
            post_theta3 = np.minimum(post_theta3,theta_sat)
        return post_theta1, post_theta2, post_theta3
    
    ## initial infiltration following irrigation events
    def irr_infil(self,theta1,theta2,theta3,theta_sat,water_added,delta_t=24.0):
        z_added = water_added/1e6
        infilrate1 = (z_added-zlayers[0]*(theta_sat-theta1))/(3600*delta_t)
        infilrate1 = np.maximum(infilrate1,0.0)
        infilrate2 = (z_added-zlayers[0]*(theta_sat-theta1)-zlayers[1]*(theta_sat-theta2))/(3600*delta_t)
        infilrate2 = np.maximum(infilrate2,0.0)
        infilrate3 = (z_added-zlayers[0]*(theta_sat-theta1)-zlayers[1]*(theta_sat-theta2)-\
                        zlayers[2]*(theta_sat-theta3))/(3600*delta_t)
        infilrate3 = np.maximum(infilrate3,0.0)
        return infilrate1, infilrate2, infilrate3

    ## crop life cycle stage
    def crop_lifecycle_stage(self,dayidx,plant_calendar,harvest_calendar,stages=6):
        ## growing length: from planting to harvesting
        growing_length = harvest_calendar - plant_calendar
        ## stage index component 1
        stage_idx_res1 = np.round((dayidx - plant_calendar)/(growing_length/stages),decimals=2)+1
        stage_idx_res1[stage_idx_res1<0] = 0
        stage_idx_res1[dayidx>harvest_calendar] = 0
        ## reset day idx for 2nd year and later
        if dayidx >= Days:
            dayidx = int(dayidx - np.floor(dayidx/Days)*Days)
        stage_idx_res2 = np.round((dayidx - plant_calendar)/(growing_length/stages),decimals=2)+1
        stage_idx_res2[stage_idx_res2<0] = 0
        stage_idx_res2[dayidx>harvest_calendar] = 0
        stage_idx_res = np.maximum(stage_idx_res1,stage_idx_res2)
        return stage_idx_res

    ## layer 0: surface source layer 2cm
    ## layer 1: topsoil layer 5cm
    ## layer 2: intermediate soil layer 7cm
    ## layer 3; deep soil layer 14cm
    ## determine the order for updating pools and fluxes
    def source_layer(self,tech):
        if tech == "surf":
            sourcelayer = 0
        elif tech == "disk":
            sourcelayer = 1
        elif tech == "injection":
            sourcelayer = 2
        return sourcelayer

    ## determining seasonal grazing for ruminants: beef cattle, dairy cattle, sheep etc.
    ## note that production system should be [mixed]
    ## grazing: state and flux arrays of one spot get a spot axis before (lat, lon), so that all
    ## active spots are simulated together; met fields keep their shape and broadcast over spots
    GRAZING_SPOT_ARRAYS = (
        'manure','urine','urea','urine_N','manure_N','manure_water',
        'manure_pool_FYM','manure_pool_dung','manure_washoff_FYM','manure_washoff_dung',
        'Total_water_pool_FYM','Total_water_pool_dung',
        'avail_N','resist_N','unavail_N','avail_N_pool','resist_N_pool','unavail_N_pool',
        'avail_N_pool_FYM','resist_N_pool_FYM','unavail_N_pool_FYM',
        'avail_N_pool_dung','resist_N_pool_dung','unavail_N_pool_dung',
        'avail_N_washoff','resist_N_washoff','unavail_N_washoff',
        'avail_N_washoff_FYM','resist_N_washoff_FYM','unavail_N_washoff_FYM',
        'avail_N_washoff_dung','resist_N_washoff_dung','unavail_N_washoff_dung',
        'NH3flux','NH3flux_FYM','NH3flux_dung','TANwashoff','TANwashoff_FYM','TANwashoff_dung',
        'ureawashoff','ureawashoff_FYM',
        'urea_pool','urea_amount','ureahydrolysis','ureainfil','ureadiffusiondown',
        'TAN_pool','TAN_amount','NH3_gas','NH4nitrif','TANinfil','TANdiffusiondown','NH3diffusiondown',
        'Rdiffaq','Rdiffgas','drainagerate','theta',
    )

    def grazing_spot_arrays(self,nspot):
        ## shapes without the spot axis, kept from the first call (later passes reallocate)
        if not hasattr(self,"_spot_base_shapes"):
            self._spot_base_shapes = {name:getattr(self,name).shape for name in self.GRAZING_SPOT_ARRAYS}
        for name,shape in self._spot_base_shapes.items():
            setattr(self,name,np.zeros(shape[:-2]+(nspot,)+shape[-2:]))

    ## clear one spot slot (all its hours) for a new deposit
    def clear_spot(self,slot):
        for name in self.GRAZING_SPOT_ARRAYS:
            arr = getattr(self,name)
            arr[(slice(None),)*(arr.ndim-3)+(slot,)] = 0.0

    def grazing_indicator(self,dayidx):
        if dayidx >= Days:
            dayidx = int(dayidx - np.floor(dayidx/Days)*Days)

        ## this rank's latitude band
        grazing_IDX = np.zeros(self.f_ruminants_grazing.shape)
        ## year-round grazing
        condition1 = (self.grazing_periods < self.f_ruminants_grazing)
        grazing_IDX[condition1] = self.f_ruminants_grazing[condition1]
        ## seasonal grazing
        condition2 = (self.grazing_periods >= self.f_ruminants_grazing)&(self.grazing_dailyidx[dayidx]!=0)
        grazing_IDX[condition2] = (self.f_ruminants_grazing/self.grazing_periods)[condition2]
        return grazing_IDX
    
    ## 
    def daily_init(self,manure=False,grazing=False):
        ## N pools
        self.TAN_pool[:,0] = self.TAN_pool[:,-1]
        self.urea_pool[:,0] = self.urea_pool[:,-1]
        self.NO3_pool[:,0] = self.NO3_pool[:,-1]
        ## concentrations
        self.TAN_amount[:,0] = self.TAN_amount[:,-1]
        self.NH3_gas[:,0] = self.NH3_gas[:,-1]
        self.urea_amount[:,0] = self.urea_amount[:,-1]
        self.NO3_amount[:,0] = self.NO3_amount[:,-1]
        ## upward diffusions
        self.TANdiffusionup[:,0] = self.TANdiffusionup[:,-1]
        self.NH3diffusionup[:,0] = self.NH3diffusionup[:,-1]
        self.ureadiffusionup[:,0] = self.ureadiffusionup[:,-1]
        self.NO3diffusionup[:,0] = self.NO3diffusionup[:,-1]
        ## soil water content
        self.theta[:,0] = self.theta[:,-1]
        ## 
        self.soil_moist[:,0] = self.soil_moist[:,-1]
        if manure is True:
            self.UA_pool[0] = self.UA_pool[-1]
            self.avail_N_pool[0] = self.avail_N_pool[-1]
            self.resist_N_pool[0] = self.resist_N_pool[-1]
            self.unavail_N_pool[0] = self.unavail_N_pool[-1]
        if grazing is True:
            self.avail_N_pool[0] = self.avail_N_pool[-1]
            self.resist_N_pool[0] = self.resist_N_pool[-1]
            self.unavail_N_pool[0] = self.unavail_N_pool[-1]
            self.manure_pool_FYM[0] = self.manure_pool_FYM[-1]
            self.avail_N_pool_FYM[0] = self.avail_N_pool_FYM[-1]
            self.resist_N_pool_FYM[0] = self.resist_N_pool_FYM[-1]
            self.unavail_N_pool_FYM[0] = self.unavail_N_pool_FYM[-1]
            self.manure_pool_dung[0] = self.manure_pool_dung[-1]
            self.Total_water_pool_FYM[0] = self.Total_water_pool_FYM[-1]
            self.Total_water_pool_dung[0] = self.Total_water_pool_dung[-1]
            self.avail_N_pool_dung[0] = self.avail_N_pool_dung[-1]
            self.resist_N_pool_dung[0] = self.resist_N_pool_dung[-1]
            self.unavail_N_pool_dung[0] = self.unavail_N_pool_dung[-1]
        return

    ##
    def daily_output(self,dayidx,grazing=False,fert="chem"):
        if dayidx >= Days:
            dayidx = int(dayidx - np.floor(dayidx/Days)*Days)

        if grazing is True:
            ## sum over the hours (and the spots, when grazing spots are simulated together)
            hours_axes = tuple(range(self.NH3flux.ndim-2))
            ## FYM; lvl_idx=0
            self.o_NH3flux_FYM[dayidx] = np.nansum(self.NH3flux_FYM[1:],axis=hours_axes) + self.o_NH3flux_FYM[dayidx]
            self.o_washoff_FYM[dayidx] = np.nansum(self.TANwashoff_FYM[1:]+self.ureawashoff_FYM[1:]+\
                                            self.avail_N_washoff_FYM[1:]+self.resist_N_washoff_FYM[1:]+self.unavail_N_washoff_FYM[1:],axis=hours_axes) + \
                                            self.o_washoff_FYM[dayidx]
            self.o_nitrif_FYM[dayidx] = np.nansum(self.NH4nitrif[0,1:],axis=hours_axes) + self.o_nitrif_FYM[dayidx]
            self.o_NH4leaching_FYM[dayidx] = np.nansum(self.TANinfil[0,1:]+self.ureainfil[0,1:],axis=hours_axes) + self.o_NH4leaching_FYM[dayidx]
            self.o_diffaq_FYM[dayidx] = np.nansum(self.TANdiffusiondown[0,1:]+self.ureadiffusiondown[0,1:],axis=hours_axes) + self.o_diffaq_FYM[dayidx]
            self.o_diffgas_FYM[dayidx] = np.nansum(self.NH3diffusiondown[0,1:],axis=hours_axes) + self.o_diffgas_FYM[dayidx]
            ## dung; lvl_idx=1
            self.o_NH3flux_dung[dayidx] = np.nansum(self.NH3flux_dung[1:],axis=hours_axes) + self.o_NH3flux_dung[dayidx]
            self.o_washoff_dung[dayidx] = np.nansum(self.TANwashoff_dung[1:]+\
                                            self.avail_N_washoff_dung[1:]+self.resist_N_washoff_dung[1:]+self.unavail_N_washoff_dung[1:],axis=hours_axes) + \
                                            self.o_washoff_dung[dayidx]
            self.o_nitrif_dung[dayidx] = np.nansum(self.NH4nitrif[1,1:],axis=hours_axes) + self.o_nitrif_dung[dayidx]
            self.o_NH4leaching_dung[dayidx] = np.nansum(self.TANinfil[1,1:],axis=hours_axes) + self.o_NH4leaching_dung[dayidx]
            self.o_diffaq_dung[dayidx] = np.nansum(self.TANdiffusiondown[1,1:],axis=hours_axes) + self.o_diffaq_dung[dayidx]
            self.o_diffgas_dung[dayidx] = np.nansum(self.NH3diffusiondown[1,1:],axis=hours_axes) + self.o_diffgas_dung[dayidx]
            ## urine patch; lvl_idx=2
            self.o_NH3flux[dayidx] = np.nansum(self.NH3flux[1:],axis=hours_axes) + self.o_NH3flux[dayidx]
            self.o_washoff[dayidx] = np.nansum(self.TANwashoff[1:]+self.ureawashoff[1:]+\
                                            self.avail_N_washoff[1:]+self.resist_N_washoff[1:]+self.unavail_N_washoff[1:],axis=hours_axes) + \
                                            self.o_washoff[dayidx]
            self.o_nitrif[dayidx] = np.nansum(self.NH4nitrif[2,1:],axis=hours_axes) + self.o_nitrif[dayidx]
            self.o_NH4leaching[dayidx] = np.nansum(self.TANinfil[2,1:]+self.ureainfil[2,1:],axis=hours_axes) + self.o_NH4leaching[dayidx]
            self.o_diffaq[dayidx] = np.nansum(self.TANdiffusiondown[2,1:]+self.ureadiffusiondown[2,1:],axis=hours_axes) + self.o_diffaq[dayidx]
            self.o_diffgas[dayidx] = np.nansum(self.NH3diffusiondown[2,1:],axis=hours_axes) + self.o_diffgas[dayidx]

        else:
            self.o_NH3flux[dayidx] = np.nansum(self.NH3flux[1:],axis=0)
            self.o_washoff[dayidx] = np.nansum(self.TANwashoff[1:]+self.ureawashoff[1:],axis=0)
            if fert == "manure":
                self.o_washoff[dayidx] = np.nansum(self.TANwashoff[1:]+self.UAwashoff[1:]+self.avail_N_washoff[1:]+\
                                                self.resist_N_washoff[1:]+self.unavail_N_washoff[1:],axis=0)
            self.o_nitrif[dayidx] = np.nansum(self.NH4nitrif[:,1:],axis=(0,1))
            self.o_NH4leaching[dayidx] = np.nansum(self.TANinfil[-1,1:]+self.ureainfil[-1,1:],axis=0)
            self.o_diffaq[dayidx] = np.nansum(self.TANdiffusiondown[-1,1:]+self.ureadiffusiondown[-1,1:],axis=0)
            self.o_diffgas[dayidx] = np.nansum(self.NH3diffusiondown[-1,1:],axis=0)
            self.o_ammNuptake[dayidx] = np.nansum(self.ammNuptake[:,1:],axis=(0,1))
            self.o_nitNuptake[dayidx] = np.nansum(self.nitNuptake[:,1:],axis=(0,1))
            self.o_NO3washoff[dayidx] = np.nansum(self.NO3washoff[1:],axis=0)
            self.o_NO3leaching[dayidx] = np.nansum(self.NO3infil[-1,1:],axis=0)
            self.o_NO3diff[dayidx] = np.nansum(self.NO3diffusiondown[-1,1:],axis=0)
            if self.urease_on:
                self.o_ureaseM[dayidx] = np.mean(self.urease_M[0,1:],axis=0)
        return

    ## sensitivity tests
    def sensitivity_test(self,var,test):
        
        ####################
        ## SOIL TEMPERATURE
        ####################
        if var == 'temp':
            if test == '-':
                ## soil temperature decrease by 2 degC
                self.soil_temp = self.soil_temp - 2.0
                print('Sensitivity tests for soil temp -2 degC')
            elif test == '+':
                ## soil temperature increase by 2 degC
                self.soil_temp = self.soil_temp + 2.0
                print('Sensitivity tests for soil temp +2 degC')
            elif test == '+3':
                ## soil temperature decrease by 3 degC
                self.soil_temp = self.soil_temp + 3.0
                print('Sensitivity tests for soil temp +3 degC')
            elif test == '+5':
                ## soil temperature decrease by 5 degC
                self.soil_temp = self.soil_temp + 5.0
                print('Sensitivity tests for soil temp +5 degC')

        ####################
        ## SOIL MOISTURE
        ####################
        if var == 'sw':
            if test == '-':
                ## soil moisture decrease by 10 per cent
                self.soil_moist = self.soil_moist * 0.9
                print('Sensitivity tests for soil moisture -10 %')
            else:
                ## soil moisture increase by 10 per cent
                self.soil_moist = self.soil_moist * 1.1
                self.soil_moist[self.soil_moist>self.soil_satmoist] = self.soil_satmoist[self.soil_moist>self.soil_satmoist]
                print('Sensitivity tests for soil moisture +10 %')

        #####################
        ## SURFACE RUNOFF
        #####################
        if var == 'srf':
            if test == '-':
                ## surface runoff decrease by 10 per cent
                self.surfrunoffrate = self.surfrunoffrate * 0.9
                print('Sensitivity tests for surface runoff rate -10 %')
            else:
                ## surface runoff increase by 10 per cent
                self.surfrunoffrate = self.surfrunoffrate * 1.1
                print('Sensitivity tests for surface runoff rate +10 %')

        #####################
        ## SUBSURFACE RUNOFF
        #####################
        if var == 'sub':
            if test == '-':
                ## sub-surface runoff decrease by 10 per cent
                self.subrunoffrate = self.subrunoffrate * 0.9
                print('Sensitivity tests for sub-surface runoff rate -10 %')
            else:
                ## sub-surface runoff increase by 10 per cent
                self.subrunoffrate = self.subrunoffrate * 1.1
                print('Sensitivity tests for sub-surface runoff rate +10 %')

        #####################
        ## N APPLICATION RATE
        #####################
        if var == 'Napp':
            if test == '-':
                ## N application rate decrease by 10 per cent
                self.TAN = self.TAN * 0.9
                self.urea = self.urea * 0.9
                print('Sensitivity tests for N application rate -10 %')
            else:
                ## N application rate increase by 10 per cent
                self.TAN = self.TAN * 1.1
                self.urea = self.urea * 1.1
                print('Sensitivity tests for N application rate +10 %')

        ###########
        ## SOIL PH
        ###########
        if var == 'ph':
            if test == 'down':
                ## soil pH decrease by 1.0
                self.pH[:] = self.pH[:] - 1.0
                self.pH = np.maximum(0.0,self.pH)
                self.cc_H = 10**(-self.pH)
                self.soil_pH[:] = self.soil_pH[:] - 1.0
                self.soil_pH = np.maximum(0.0,self.soil_pH)
                self.cc_H = 10**(-self.pH)
                print('Sensitivity tests for soil pH -1.0')
            elif test == 'up':
                ## soil pH increase by 1.0
                self.pH[:] = self.pH[:] + 1.0
                self.pH = np.minimum(13.0,self.pH)
                self.cc_H = 10**(-self.pH)
                self.soil_pH[:] = self.soil_pH[:] + 1.0
                self.soil_pH = np.minimum(13.0,self.soil_pH)
                self.cc_H = 10**(-self.soil_pH)
                print('Sensitivity tests for soil pH +1.0')
            elif test == 'fixed':
                self.pH[:] = 7.0
                self.cc_H[:] = 10**(-self.pH)
                self.soil_pH[:] = 7.0
                self.soil_ccH[:] = 10**(-self.soil_pH)
                print('Sensitivity tests for a fixed pH of 7.0')
            elif test == 'fixed6':
                self.pH[:] = 6.0
                self.cc_H[:] = 10**(-self.pH)
                self.soil_pH[:] = 6.0
                self.soil_ccH[:] = 10**(-self.soil_pH)
                print('Sensitivity tests for a fixed pH of 6.0')

        return
    
    ## main sim function of fertilizer application
    ## st: sensitivity test; stvar: sensitivity test value
    ## Transport of a dissolved N species (sp = 'urea' or 'NO3') in soil layer ll over one time step:
    ## concentration; potential washoff (surface layer only), leaching, downward diffusion and,
    ## below the surface layer, upward diffusion (and crop uptake for NO3); scaling when the
    ## potentials exceed the pool; update of the pool. The pool [ll,hh+1] must already hold the
    ## inputs and transformations of this step. correction: zero where the soil has no water.
    ## resist_div: divisor of the aqueous resistances (f_DNO3 for NO3). The orders in which the
    ## fluxes are summed and subtracted are those of v1.0 for each species, so results are unchanged.
    def solute_transport(self,sp,ll,hh,correction,Rdiffsrfaq=None,surfrunoffrate=None,resist_div=None,uptake=None):
        pool = getattr(self,sp+'_pool')
        amount = getattr(self,sp+'_amount')
        infil = getattr(self,sp+'infil')
        diffdown = getattr(self,sp+'diffusiondown')
        diffup = getattr(self,sp+'diffusionup')
        ## concentration
        amount[ll,hh+1] = N_concentration(mN=pool[ll,hh+1],zlayer=zlayers[ll],theta=self.theta[ll,hh+1])
        ## potential fluxes
        if ll == 0:
            rliq = Rdiffsrfaq if resist_div is None else Rdiffsrfaq/resist_div
            surfamount = surf_Ncnc(N_cnc=amount[ll,hh+1],rliq=rliq,qrunoff=surfrunoffrate)
            washoffidx = surf_runoff(N_surfcnc=surfamount,qrunoff=surfrunoffrate)*timestep*3600
        infilidx = subsurf_leaching(N_cnc=amount[ll,hh+1],qsubrunoff=self.drainagerate[ll,hh+1])*timestep*3600
        cnc_below = amount[ll+1,hh] if ll < 2 else 0.0
        resist_down = self.Rdiffaq[ll,hh+1] if resist_div is None else self.Rdiffaq[ll,hh+1]/resist_div
        diffdownidx = N_diffusion(cnc1=amount[ll,hh+1],cnc2=cnc_below,resist=resist_down)*timestep*3600
        diffdownidx = diffdownidx*correction
        if ll > 0:
            resist_up = self.Rdiffaq[ll-1,hh+1] if resist_div is None else self.Rdiffaq[ll-1,hh+1]/resist_div
            diffupidx = N_diffusion(cnc1=amount[ll,hh],cnc2=amount[ll-1,hh+1],resist=resist_up)*timestep*3600
            diffupidx = diffupidx*correction
        ## scale the fluxes to the pool, store them and update the pool
        if ll == 0:
            washoff = getattr(self,sp+'washoff')
            washoff[hh+1],infil[ll,hh+1],diffdown[ll,hh+1],dummy = N_pathways(mN=pool[ll,hh+1],
                                    flux1=washoffidx,flux2=infilidx,flux3=diffdownidx,flux4=False)
            pool[ll,hh+1] = pool[ll,hh+1]-washoff[hh+1]-infil[ll,hh+1]-diffdown[ll,hh+1]
        elif sp == 'urea':
            dummy,infil[ll,hh+1],diffdown[ll,hh+1],diffup[ll-1,hh+1] = N_pathways(mN=pool[ll,hh+1],
                                    flux1=False,flux2=infilidx,flux3=diffdownidx,flux4=diffupidx)
            pool[ll,hh+1] = pool[ll,hh+1]-diffup[ll-1,hh+1]-infil[ll,hh+1]-diffdown[ll,hh+1]
        else:
            infil[ll,hh+1],diffdown[ll,hh+1],diffup[ll-1,hh+1],self.nitNuptake[ll-1,hh+1] = N_pathways(mN=pool[ll,hh+1],
                                    flux1=infilidx,flux2=diffdownidx,flux3=diffupidx,flux4=uptake)
            pool[ll,hh+1] = pool[ll,hh+1]-infil[ll,hh+1]-diffup[ll-1,hh+1]-diffdown[ll,hh+1]-self.nitNuptake[ll-1,hh+1]
        ## get rid of rounding error
        pool[ll,hh+1] = np.maximum(pool[ll,hh+1],0.0)

    ## TAN in soil layer ll = 1 or 2 over one time step: pool inputs, nitrification, TAN and NH3
    ## concentrations, leaching, aqueous and gaseous diffusion down and up, NH4 uptake by crops,
    ## scaling to the pool and pool update. Returns the aqueous NH4 fraction and the dry-soil
    ## correction for aqueous diffusion, which the NO3 step uses. The dry-soil corrections use the
    ## layer's own moisture and apply to the downward and upward fluxes in both layers.
    def TAN_subsoil_step(self,ll,hh,llidx,TANprod,sim_pH,sim_ccH,Kd,crop_stage):
        ########################
        ## TAN sim
        ########################
        ## TAN pool
        TAN_pool_new = self.TAN_pool[ll,hh]
        if ll < 2:
            TAN_pool_new = TAN_pool_new+self.TANdiffusionup[ll,hh]+self.NH3diffusionup[ll,hh]
        self.TAN_pool[ll,hh+1] = TAN_pool_new+TANprod+\
                                self.TANinfil[ll-1,hh+1]+self.TANdiffusiondown[ll-1,hh+1]+self.NH3diffusiondown[ll-1,hh+1]
        ## fraction of aqueous NH4
        fNH4 = frac_NH4(theta=self.theta[ll,hh+1],theta_sat=self.soil_satmoist[llidx,hh+1],
                        temp=self.soil_temp[llidx,hh+1],cncH=sim_ccH,kd=Kd)
        self.NH4nitrif[ll,hh+1] = TAN_nitrif(tan_pool=self.TAN_pool[ll,hh+1],temp=self.soil_temp[llidx,hh+1],
                                    theta=self.theta[ll,hh+1],theta_sat=self.soil_satmoist[llidx,hh+1],
                                    pH=sim_pH,fert_type='mineral',frac_nh4=fNH4)*timestep*3600
        ## subtracting chemical transformation
        self.TAN_pool[ll,hh+1] = self.TAN_pool[ll,hh+1]-self.NH4nitrif[ll,hh+1]
        ## TAN and NH3 concentration
        KNH3 = NH3_par_coeff(temp=self.soil_temp[llidx,hh+1],cncH=sim_ccH)
        self.TAN_amount[ll,hh+1] = TAN_concentration(mtan=self.TAN_pool[ll,hh+1],zlayer=zlayers[ll],
                                    theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1],
                                    knh3=KNH3,kd=Kd)
        self.NH3_gas[ll,hh+1] = NH3_concentration(tan_cnc=self.TAN_amount[ll,hh+1],knh3=KNH3,
                                theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1])
        ## determining the potential of each flux
        TANinfilidx = subsurf_leaching(N_cnc=self.TAN_amount[ll,hh+1],
                                            qsubrunoff=self.drainagerate[ll,hh+1])*timestep*3600  ## TAN infiltration/leaching
        TANdiffaqdownidx = N_diffusion(cnc1=self.TAN_amount[ll,hh+1],cnc2=(self.TAN_amount[ll+1,hh] if ll < 2 else 0),
                            resist=self.Rdiffaq[ll,hh+1])*timestep*3600  ## TAN aqueous downwards diffusion
        correction_diffaq = finite_or_zero(self.theta[ll,hh+1]/self.theta[ll,hh+1])
        TANdiffaqdownidx = TANdiffaqdownidx * correction_diffaq
        NH3diffgasdownidx = N_diffusion(cnc1=self.NH3_gas[ll,hh+1],cnc2=(self.NH3_gas[ll+1,hh] if ll < 2 else 0),
                            resist=self.Rdiffgas[ll,hh+1])*timestep*3600  ## NH3 gaseous downwards diffusion
        correction_diffgas = finite_or_zero((self.soil_satmoist[llidx,hh+1]-self.theta[ll,hh+1])/\
                                                    (self.soil_satmoist[llidx,hh+1]-self.theta[ll,hh+1]))
        NH3diffgasdownidx = NH3diffgasdownidx*correction_diffgas
        NH3diffgasupidx = N_diffusion(cnc1=self.NH3_gas[ll,hh],cnc2=self.NH3_gas[ll-1,hh+1],
                            resist=self.Rdiffgas[ll-1,hh+1])*timestep*3600  ## NH3 gaseous upwards diffusion
        NH3diffgasupidx = NH3diffgasupidx * correction_diffgas
        TANdiffaqupidx = N_diffusion(cnc1=self.TAN_amount[ll,hh],cnc2=self.TAN_amount[ll-1,hh+1],
                            resist=self.Rdiffaq[ll-1,hh+1])*timestep*3600  ## TAN aqueous diffusion
        TANdiffaqupidx = TANdiffaqupidx * correction_diffaq
        TANuptakeidx = plant_N_uptake(mNH4=self.TAN_pool[ll,hh+1]*fNH4,mNO3=self.NO3_pool[ll,hh],
                        temp=self.soil_temp[llidx,hh+1],uptake='nh4',crop_stageidx=crop_stage)*timestep*3600  ## N uptake
        subsrfleachingidx,diffaqdownidx,diffgasdownidx,diffaqupidx,diffgasupidx,uptakeidx = TAN_pathways(mN=self.TAN_pool[ll,hh+1],
                flux1=TANinfilidx,flux2=TANdiffaqdownidx,flux3=NH3diffgasdownidx,flux4=TANdiffaqupidx,
                flux5=NH3diffgasupidx,flux6=TANuptakeidx)
        self.TANinfil[ll,hh+1] = subsrfleachingidx
        self.TANdiffusiondown[ll,hh+1] = diffaqdownidx
        self.NH3diffusiondown[ll,hh+1] = diffgasdownidx
        self.TANdiffusionup[ll-1,hh+1] = diffaqupidx
        self.NH3diffusionup[ll-1,hh+1] = diffgasupidx
        self.ammNuptake[ll-1,hh+1] = uptakeidx
        ## update TAN pool: subtracting all losses
        self.TAN_pool[ll,hh+1] = self.TAN_pool[ll,hh+1]-self.TANdiffusionup[ll-1,hh+1]-self.NH3diffusionup[ll-1,hh+1]-\
            self.TANinfil[ll,hh+1]-self.TANdiffusiondown[ll,hh+1]-self.NH3diffusiondown[ll,hh+1]-self.ammNuptake[ll-1,hh+1]
        ## get rid of rounding error
        self.TAN_pool[ll,hh+1] = np.maximum(self.TAN_pool[ll,hh+1],0.0)
        return fNH4, correction_diffaq

    def land_sim(self,start_day_idx,end_day_idx,chem_fert_type,tech,manure_fert=False,manure_type=None,
                    crop=None,sim='base',stvar=False,st=False):
        ## soil clay, sand, silt fraction
        soilclayds = open_static(infile_path+soil_data_path+soilclayfile)
        soilclay = soilclayds.T_CLAY.values
        soilsandds = open_static(infile_path+soil_data_path+soilsandfile)
        soilsand = soilsandds.T_SAND.values
        soilsiltds = open_static(infile_path+soil_data_path+soilsiltfile)
        soilsilt = soilsiltds.T_SILT.values
        ## soil organic carbon
        soilocds = open_static(infile_path+soil_data_path+soilorgCfile)
        soiloc = soilocds.T_OC.values
        ## soil bulk density
        soilbd_ds = open_static(infile_path+soil_data_path+soilbdfile)
        soilbd = soilbd_ds.T_BULK_DEN.values
        ## adsorption constant
        Kd = self.band(ammonium_adsorption(clay_content=soilclay))
        ## soil hydraulic conductivity
        Ks_sat = self.band(soil_hydraulic_conductivity(fsilt=soilsilt,fclay=soilclay,fsom=soiloc,BD=soilbd))
        ## field capacity
        theta_fc = self.band(soil_field_capacity(BD=soilbd))
        ## wilting point
        theta_wp = self.band(soil_wilting_point(fsand=soilsand,fclay=soilclay))
        ## irrigated croplands index
        irrigatedcroplandds = open_static(infile_path+crop_data_path+croplandtypefile)
        ## Note that irrigated cropland index is 2 (rainfed cropland index is 1)
        irrigated_croplandidx = self.band(irrigatedcroplandds.croplandsidx.values)
        ## crop calendar that detenmines the N uptake by crops
        if crop is not None:
            ## new GGCMI crop calendar
            cropcalspath = infile_path+crop_data_path+crop_GGCMI_p3_calendar+crop+crop_GGCMI_p3_calendarformat
            plantidx, harvestidx = self.crop_calendar(filepath = cropcalspath)
            plantidx = self.band(plantidx)
            harvestidx = self.band(harvestidx)
        else:
            ## crop calendar dataset
            calds = open_static(infile_path+crop_data_path+manure_appcalendar)
            spring_plantdate = self.band(calds.spring_plant_mean.values)
            ## test
            spring_harvestdate = spring_plantdate + 120
            winter_plantdate = self.band(calds.winter_plant_mean.values)
            ## test
            winter_harvestdate = winter_plantdate + 120
        sourcelayer = self.source_layer(tech)

        ## urease scheme: the urease factor M limits the hydrolysis of chemical urea (CONFIG_urease);
        ## state (E, Ba, Bd, SN) per soil layer, starting from the reference state (E = 1);
        ## the first simulated year serves as spin-up
        self.urease_on = (CONFIG_urease is True) and (manure_fert is False) and (chem_fert_type == 'urea')
        if self.urease_on:
            self.urease_state = [UREASE.init_state(theta_fc.shape) for ul in np.arange(3)]
            ## paddy rice is flooded while the crop grows: urease makers fully active (s = 1)
            urease_paddy = (crop == 'rice')
        kh_urea = [0.03, 0.03, 0.03]
        
        ###################################
        ## chemical fertilizer application
        ###################################
        if manure_fert is False:
            print('current simulation is for: '+str(chem_fert_type))
            print('technique used is: '+str(tech))

        if manure_fert is True:
            print('current simulation is for: manure application-'+str(manure_type))
            print('technique used is: '+str(tech))

        for dd in np.arange(start_day_idx,end_day_idx):
            if manure_fert is False:
                ## read in environmental variables
                self.sim_env(dd)
                ## irrigation events
                self.irrigation_event(dayidx=dd,plant_calendar=plantidx,harvest_calendar=harvestidx,
                                irrigation_map=irrigated_croplandidx,theta_WP=theta_wp,theta_FC=theta_fc)
                ## crop growing stage
                crop_stage = self.crop_lifecycle_stage(dayidx=dd,plant_calendar=plantidx,harvest_calendar=harvestidx)
                
                if dd < Days:
                    infilrate1, infilrate2, infilrate3 = self.irr_infil(theta1=self.theta[0,0],
                                        theta2=self.theta[0,0],theta3=self.theta[1,0],
                                        theta_sat=self.soil_satmoist[0,0],
                                        water_added=np.maximum(self.water_added[dd-Days],self.water_added[dd]))   
                    ## chem fert type
                    if chem_fert_type == 'nitrate':
                        self.NO3[5] = self.NO3_added[dd]
                        sim_pH = self.pH[dd]
                        sim_ccH = self.cc_H[dd]
                    elif chem_fert_type == 'ammonium':
                        self.TAN[5] = self.TAN_added[dd]
                        sim_pH = self.pH[dd]
                        sim_ccH = self.cc_H[dd]
                    elif chem_fert_type == 'urea':
                        self.urea[5] = self.urea_added[dd]
                        sim_pH = self.soil_pH[dd]
                        sim_ccH = self.soil_ccH[dd]
                else:
                    infilrate1, infilrate2, infilrate3 = self.irr_infil(theta1=self.theta[0,0],
                                        theta2=self.theta[0,0],theta3=self.theta[1,0],
                                        theta_sat=self.soil_satmoist[0,0],
                                        water_added=np.maximum(self.water_added[dd-Days],self.water_added[dd]))

                    ## Note that the np.maximum function is to prevent application on the second year being overwritten
                    ## by day index dd-Days
                    if chem_fert_type == 'nitrate':
                        self.NO3[5] = np.maximum(self.NO3_added[dd-Days],self.NO3_added[dd])
                        sim_pH = np.maximum(self.pH[dd-Days],self.pH[dd])
                        sim_ccH = np.maximum(self.cc_H[dd-Days],self.cc_H[dd])
                    elif chem_fert_type == 'ammonium':
                        self.TAN[5] = np.maximum(self.TAN_added[dd-Days],self.TAN_added[dd])
                        sim_pH = np.maximum(self.pH[dd-Days],self.pH[dd])
                        sim_ccH = np.maximum(self.cc_H[dd-Days],self.cc_H[dd])
                    elif chem_fert_type == 'urea':
                        self.urea[5] = np.maximum(self.urea_added[dd-Days],self.urea_added[dd])
                        sim_pH = np.maximum(self.soil_pH[dd-Days],self.soil_pH[dd])
                        sim_ccH = np.maximum(self.soil_ccH[dd-Days],self.soil_ccH[dd])

            elif manure_fert is True:
                if crop is None:
                    spring_crop_stage = self.crop_lifecycle_stage(dayidx=dd,plant_calendar=spring_plantdate,harvest_calendar=spring_harvestdate)
                    winter_crop_stage = self.crop_lifecycle_stage(dayidx=dd,plant_calendar=winter_plantdate,harvest_calendar=winter_harvestdate)
                    crop_stage = np.maximum(spring_crop_stage,winter_crop_stage)
                elif crop == "grass":
                    crop_stage = np.zeros(theta_fc.shape)
                    crop_stage[:] = 2.0

                ## environmental conditions
                self.sim_env(dd)
                ## irrigation events
                self.irrigation_event(dayidx=dd,plant_calendar=spring_plantdate,harvest_calendar=winter_harvestdate,
                                irrigation_map=irrigated_croplandidx,theta_WP=theta_wp,theta_FC=theta_fc)
                if dd < Days:
                    
                    infilrate1, infilrate2, infilrate3 = self.irr_infil(theta1=self.theta[0,0],
                                        theta2=self.theta[0,0],theta3=self.theta[1,0],
                                        theta_sat=self.soil_satmoist[0,0],water_added=self.water_added[dd])
                    self.TAN[5] = self.TAN_added[dd]
                    self.UA[5] = self.UA_added[dd]
                    self.avail_N[5] = self.avail_N_added[dd]
                    self.resist_N[5] = self.resist_N_added[dd]
                    self.unavail_N[5] = self.unavail_N_added[dd]
                    self.water[5] = self.water_added[dd]
                    self.manure[5] = self.manure_added[dd]
                    sim_pH = self.pH[dd]
                    sim_ccH = self.cc_H[dd]
                else:
                    infilrate1, infilrate2, infilrate3 = self.irr_infil(theta1=self.theta[0,0],
                                        theta2=self.theta[0,0],theta3=self.theta[1,0],
                                        theta_sat=self.soil_satmoist[0,0],water_added=self.water_added[dd])

                    self.TAN[5] = self.TAN_added[dd-Days]
                    self.UA[5] = self.UA_added[dd-Days]
                    self.avail_N[5] = self.avail_N_added[dd-Days]
                    self.resist_N[5] = self.resist_N_added[dd-Days]
                    self.unavail_N[5] = self.unavail_N_added[dd-Days]
                    self.water[5] = self.water_added[dd-Days]
                    self.manure[5] = self.manure_added[dd-Days]
                    sim_pH = self.pH[dd-Days]
                    sim_ccH = self.cc_H[dd-Days]

            if sim != 'base':
                if stvar != "ph":
                    self.sensitivity_test(var=stvar,test=st)

            self.theta[0,1:] = np.copy(self.soil_moist[0,1:])
            self.theta[1,1:] = np.copy(self.soil_moist[0,1:])
            self.theta[2,1:] = np.copy(self.soil_moist[1,1:])

            for hh in np.arange(0,24):
                surfrunoffrate = self.surfrunoffrate[hh+1]
                subrunoffrate = self.subrunoffrate[hh+1] 
                evap = self.evap[hh+1]

                delta_sw1 = self.soil_moist[0,hh+1] - self.soil_moist[0,hh]
                delta_sw2 = self.soil_moist[1,hh+1] - self.soil_moist[1,hh]

                self.theta[0,hh+1] = self.theta[0,hh] + delta_sw1
                self.theta[1,hh+1] = self.theta[1,hh] + delta_sw1
                self.theta[2,hh+1] = self.theta[2,hh] + delta_sw2

                self.theta[0,hh+1] = np.maximum(self.theta[0,hh+1],0.01)
                self.theta[1,hh+1] = np.maximum(self.theta[1,hh+1],0.01)
                self.theta[2,hh+1] = np.maximum(self.theta[2,hh+1],0.01)

                self.theta[0,hh+1],self.theta[1,hh+1], self.theta[2,hh+1] = self.post_soil_moist(theta1=self.theta[0,hh+1],
                                    theta2=self.theta[1,hh+1],theta3=self.theta[2,hh+1],
                                    theta_sat=self.soil_satmoist[0,hh+1],water_added=self.water[hh+1])

                self.drainagerate[0,hh+1] = np.maximum(infilrate1,water_drainage(theta=self.theta[0,hh+1],
                                            theta_sat=self.soil_satmoist[0,hh+1],Ksat=Ks_sat,fc=theta_fc,layerthickness=zlayers[0]))
                self.drainagerate[1,hh+1] = np.maximum(infilrate2,water_drainage(theta=self.theta[1,hh+1],
                                            theta_sat=self.soil_satmoist[0,hh+1],Ksat=Ks_sat,fc=theta_fc,layerthickness=zlayers[1]))
                self.drainagerate[2,hh+1] = np.maximum(infilrate3,water_drainage(theta=self.theta[2,hh+1],
                                            theta_sat=self.soil_satmoist[1,hh+1],Ksat=Ks_sat,fc=theta_fc,layerthickness=zlayers[2]))

                ## resistance for upward diffusion in the surface layer
                Rdiffsrfaq = diff_resistance(distance=pmids[0],phase='aqueous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[0,hh+1],temp=self.soil_temp[0,hh+1])
                Rdiffsrfgas = diff_resistance(distance=pmids[0],phase='gaseous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[0,hh+1],temp=self.soil_temp[0,hh+1])

                ## urease scheme: advance the urease state of each soil layer by one time step and
                ## scale the hydrolysis rate constant of urea (k_h = 0.03 per hour) by M
                if self.urease_on:
                    crop_on = (crop_stage > 0).astype(float)
                    flooded = (crop_on > 0) if urease_paddy else None
                    for ul in np.arange(3):
                        ulidx = int(np.floor(ul/2))
                        UREASE.add_fertiliser(self.urease_state[ul],np.nan_to_num(self.urea[hh+1]))
                        WFPS_ul = np.clip(self.theta[ul,hh+1]/self.soil_satmoist[ulidx,hh+1],0.0,1.0)
                        self.urease_M[ul,hh+1] = UREASE.step(self.urease_state[ul],self.soil_temp[ulidx,hh+1],
                                                    WFPS_ul,crop_on,dt=timestep,flooded=flooded)
                        kh_urea[ul] = 0.03*self.urease_M[ul,hh+1]
                
                for ll in np.arange(3):
                    ## lldix: index for soil temp, moisture
                    llidx = int(np.floor(ll/2))
                    self.drainagerate[ll,hh+1] = np.maximum(self.drainagerate[ll,hh+1],subrunoffrate)
                    ## resistance for diffusion between surface layer (idx0) and topsoil layer (idx1)
                    self.Rdiffaq[ll,hh+1] = diff_resistance(distance=pmids[ll+1]-pmids[ll],phase='aqueous',
                            theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1],temp=self.soil_temp[llidx,hh+1])
                    self.Rdiffgas[ll,hh+1] = diff_resistance(distance=pmids[ll+1]-pmids[ll],phase='gaseous',
                            theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1],temp=self.soil_temp[llidx,hh+1])

                    if manure_fert is False:
                        ## input includes N from fertilizer application
                        if ll == sourcelayer:
                            if sourcelayer == 1:
                                self.urea_pool[0,hh+1] = self.urea_pool[0,hh+1] + (zlayers[0]/(zlayers[0]+zlayers[1]))*self.urea[hh+1]
                                self.urea_pool[1,hh] = self.urea_pool[1,hh] + (zlayers[1]/(zlayers[0]+zlayers[1]))*self.urea[hh+1]
                                self.TAN_pool[0,hh+1] = self.TAN_pool[0,hh+1] + (zlayers[0]/(zlayers[0]+zlayers[1]))*self.TAN[hh+1]
                                self.TAN_pool[1,hh] = self.TAN_pool[1,hh] + (zlayers[1]/(zlayers[0]+zlayers[1]))*self.TAN[hh+1]
                                self.NO3_pool[0,hh+1] = self.NO3_pool[0,hh+1] + (zlayers[0]/(zlayers[0]+zlayers[1]))*self.NO3[hh+1]
                                self.NO3_pool[1,hh] = self.NO3_pool[1,hh] + (zlayers[1]/(zlayers[0]+zlayers[1]))*self.NO3[hh+1]
                            else:
                                self.urea_pool[ll,hh] = self.urea_pool[ll,hh]+self.urea[hh+1]
                                self.TAN_pool[ll,hh] = self.TAN_pool[ll,hh]+self.TAN[hh+1]
                                self.NO3_pool[ll,hh] = self.NO3_pool[ll,hh]+self.NO3[hh+1]

                        ## urea scheme
                        if chem_fert_type == 'urea':
                            ## urea pool: previous step, upward diffusion from the layer below,
                            ## downward diffusion and leaching from the layer above
                            urea_pool_new = self.urea_pool[ll,hh]
                            if ll < 2:
                                urea_pool_new = urea_pool_new+self.ureadiffusionup[ll,hh]
                            if ll > 0:
                                urea_pool_new = urea_pool_new+self.ureadiffusiondown[ll-1,hh+1]+self.ureainfil[ll-1,hh+1]
                            self.urea_pool[ll,hh+1] = urea_pool_new
                            ## urea hydrolysis
                            self.ureahydrolysis[ll,hh+1] = self.urea_pool[ll,hh+1]*urea_hydrolysis_rate(temp=self.soil_temp[llidx,hh+1],
                                                                WFPS=(self.theta[ll,hh+1]/self.soil_satmoist[llidx,hh+1]),
                                                                delta_t=timestep,k_h=kh_urea[ll])
                            ## subtracting chemical losses
                            self.urea_pool[ll,hh+1] = self.urea_pool[ll,hh+1]-self.ureahydrolysis[ll,hh+1]
                            ## washoff (surface layer), leaching and diffusion of urea
                            correction_ureadiff = finite_or_zero(self.theta[ll,hh+1]/self.theta[ll,hh+1])
                            self.solute_transport('urea',ll,hh,correction_ureadiff,Rdiffsrfaq=Rdiffsrfaq,surfrunoffrate=surfrunoffrate)

                    elif manure_fert is True:
                        if ll == sourcelayer:
                            self.UA_pool[hh+1] = self.UA_pool[hh] + self.UA[hh+1]
                            self.avail_N_pool[hh+1] = self.avail_N_pool[hh]+self.avail_N[hh+1]
                            self.resist_N_pool[hh+1] = self.resist_N_pool[hh]+self.resist_N[hh+1]
                            self.unavail_N_pool[hh+1] = self.unavail_N_pool[hh]+self.unavail_N[hh+1]
                            ## UA hydrolysis rate and org N decomposition rates
                            ua_conv_factor = ua_hydrolysis_rate(temp=self.soil_temp[llidx,hh+1],rhum=self.rhum[hh+1],ph=sim_pH,
                                    delta_t=timestep)
                            Na_decomp_rate, Nr_decomp_rate = N_pools_decomp_rate(temp=self.soil_temp[llidx,hh+1],delta_t=timestep)
                            ## UA hydrolysis and org N decomposition contributes to TAN pool at a specific soil layer
                            self.uahydrolysis[ll,hh+1] = self.UA_pool[hh+1]*ua_conv_factor
                            self.orgN_decomp[ll,hh+1] = self.avail_N_pool[hh+1]*Na_decomp_rate + \
                                                        self.resist_N_pool[hh+1]*Nr_decomp_rate
                            if ll == 0:
                                N_washoff_rate = f_washoff_N*surfrunoffrate*3600*timestep*1e3
                                self.UAwashoff[hh+1] = N_washoff_rate*self.UA_pool[hh+1]
                                self.avail_N_washoff[hh+1] = N_washoff_rate*self.avail_N_pool[hh+1]
                                self.resist_N_washoff[hh+1] = N_washoff_rate*self.resist_N_pool[hh+1]
                                self.unavail_N_washoff[hh+1] = N_washoff_rate*self.unavail_N_pool[hh+1]
                            self.UA_pool[hh+1] = self.UA_pool[hh+1]-self.uahydrolysis[ll,hh+1]-self.UAwashoff[hh+1]
                            self.avail_N_pool[hh+1] = self.avail_N_pool[hh+1]-(self.avail_N_pool[hh+1]*Na_decomp_rate)-\
                                                        self.avail_N_washoff[hh+1]
                            self.resist_N_pool[hh+1] = self.resist_N_pool[hh+1]-(self.resist_N_pool[hh+1]*Nr_decomp_rate)-\
                                                        self.resist_N_washoff[hh+1]
                            self.unavail_N_pool[hh+1] = self.unavail_N_pool[hh+1] - self.unavail_N_washoff[hh+1]

                            if sourcelayer == 1:
                                self.TAN_pool[0,hh+1] = self.TAN_pool[0,hh+1] + (zlayers[0]/(zlayers[0]+zlayers[1]))*self.TAN[hh+1]
                                self.TAN_pool[1,hh] = self.TAN_pool[1,hh] + (zlayers[1]/(zlayers[0]+zlayers[1]))*self.TAN[hh+1]
                                self.theta[0,hh+1],self.theta[1,hh+1],self.theta[2,hh+1] = self.post_soil_moist(theta1=self.theta[0,hh+1],
                                                theta2=self.theta[1,hh+1],theta3=self.theta[2,hh+1],
                                                theta_sat=self.soil_satmoist[0,hh+1],water_added=self.water[hh+1],tech="disk")
                            else:
                                if sourcelayer == 0:
                                    theta1_post, theta2_post, theta3_post = self.post_soil_moist(theta1=self.theta[0,hh+1],
                                                theta2=self.theta[1,hh+1],theta3=self.theta[2,hh+1],
                                                theta_sat=self.soil_satmoist[0,hh+1],water_added=self.water[hh+1])
                                    ## soil moisture change due to the manure water addition at the top 2 soil layers
                                    self.TAN_pool[0,hh] = self.TAN_pool[0,hh]+self.TAN[hh+1]                          
                                    self.theta[0,hh+1] = theta1_post
                                    self.theta[1,hh+1] = theta2_post
                                    self.theta[2,hh+1] = theta3_post
                                elif sourcelayer == 2:
                                    self.TAN_pool[ll,hh] = self.TAN_pool[ll,hh]+self.TAN[hh+1]
                                    self.theta[0,hh+1],self.theta[1,hh+1],self.theta[2,hh+1] = self.post_soil_moist(theta1=self.theta[0,hh+1],
                                                theta2=self.theta[1,hh+1],theta3=self.theta[2,hh+1],
                                                theta_sat=self.soil_satmoist[0,hh+1],water_added=self.water[hh+1],tech="injection")

                    ## TAN production
                    if manure_fert is False:
                        TANprod = self.ureahydrolysis[ll,hh+1]
                    elif manure_fert is True:
                        TANprod = self.ureahydrolysis[ll,hh+1]+self.orgN_decomp[ll,hh+1]+self.uahydrolysis[ll,hh+1]

                    if ll == 0:
                        ########################
                        ## TAN sim
                        ########################
                        ## TAN pool
                        self.TAN_pool[ll,hh+1] = self.TAN_pool[ll,hh]+self.TANdiffusionup[ll,hh]+self.NH3diffusionup[ll,hh]+TANprod
                        ## fraction of aqueous NH4
                        fNH4 = frac_NH4(theta=self.theta[ll,hh+1],theta_sat=self.soil_satmoist[llidx,hh+1],
                                        temp=self.soil_temp[llidx,hh+1],cncH=sim_ccH,kd=Kd)
                        self.NH4nitrif[ll,hh+1] = TAN_nitrif(tan_pool=self.TAN_pool[ll,hh+1],temp=self.soil_temp[llidx,hh+1],
                                                    theta=self.theta[ll,hh+1],theta_sat=self.soil_satmoist[llidx,hh+1],
                                                    pH=sim_pH,fert_type='mineral',frac_nh4=fNH4)*timestep*3600
                        ## subtracting chemical transformation
                        self.TAN_pool[ll,hh+1] = self.TAN_pool[ll,hh+1]-self.NH4nitrif[ll,hh+1]
                        ## TAN and NH3 concentration
                        KNH3 = NH3_par_coeff(temp=self.soil_temp[llidx,hh+1],cncH=sim_ccH)
                        self.TAN_amount[ll,hh+1] = TAN_concentration(mtan=self.TAN_pool[ll,hh+1],zlayer=zlayers[ll],
                                                    theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1],
                                                    knh3=KNH3,kd=Kd)
                        self.NH3_gas[ll,hh+1] = NH3_concentration(tan_cnc=self.TAN_amount[ll,hh+1],knh3=KNH3,
                                                theta_sat=self.soil_satmoist[llidx,hh+1],theta=self.theta[ll,hh+1])
                        ## TAN concentration at the compensation surface
                        TANsurfamount = surf_TAN_cnc(tan_cnc=self.TAN_amount[ll,hh+1],rliq=Rdiffsrfaq,rgas=Rdiffsrfgas,
                                            knh3=KNH3,ratm=self.R_atm[hh+1],qrunoff=surfrunoffrate)
                        NH3surfamount = TANsurfamount*KNH3
                        ## determining the potential of each flux
                        emissidx = NH3_vol(nh3_surfcnc=NH3surfamount,ratm=self.R_atm[hh+1])*timestep*3600  ## NH3 volatlization
                        TANwashoffidx = surf_runoff(N_surfcnc=TANsurfamount,
                                                    qrunoff=surfrunoffrate)*timestep*3600  ## TAN washoff
                        TANinfilidx = subsurf_leaching(N_cnc=self.TAN_amount[ll,hh+1],
                                                        qsubrunoff=self.drainagerate[ll,hh+1])*timestep*3600  ## TAN infiltration/leaching
                        TANdiffaqdownidx = N_diffusion(cnc1=self.TAN_amount[ll,hh+1],cnc2=self.TAN_amount[ll+1,hh],
                                            resist=self.Rdiffaq[ll,hh+1])*timestep*3600  ## TAN aqueous downwards diffusion
                        correction_diffaq = finite_or_zero(self.theta[ll,hh+1]/self.theta[ll,hh+1])
                        TANdiffaqdownidx = TANdiffaqdownidx * correction_diffaq
                        NH3diffgasdownidx = N_diffusion(cnc1=self.NH3_gas[ll,hh+1],cnc2=self.NH3_gas[ll+1,hh],
                                            resist=self.Rdiffgas[ll,hh+1])*timestep*3600  ## NH3 gaseous downwards diffusion
                        correction_NH3diffgasdown = finite_or_zero((self.soil_satmoist[llidx,hh+1]-self.theta[ll,hh+1])/\
                                                                    (self.soil_satmoist[llidx,hh+1]-self.theta[ll,hh+1]))
                        NH3diffgasdownidx = NH3diffgasdownidx*correction_NH3diffgasdown
                        TANuptakeidx = False  ## N uptake
                        nh3volidx,srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffgasdownidx,uptakeidx = TAN_pathways(mN=self.TAN_pool[ll,hh+1],
                                flux1=emissidx,flux2=TANwashoffidx,flux3=TANinfilidx,flux4=TANdiffaqdownidx,
                                flux5=NH3diffgasdownidx,flux6=TANuptakeidx)
                        self.NH3flux[hh+1] = nh3volidx
                        self.TANwashoff[hh+1] = srfrunoffidx
                        self.TANinfil[ll,hh+1] = subsrfleachingidx
                        self.TANdiffusiondown[ll,hh+1] = diffaqdownidx
                        self.NH3diffusiondown[ll,hh+1] = diffgasdownidx
                        ## update TAN pool: subtracting all losses
                        self.TAN_pool[ll,hh+1] = self.TAN_pool[ll,hh+1]-self.NH3flux[hh+1]-self.TANwashoff[hh+1]-\
                                        self.TANinfil[ll,hh+1]-self.TANdiffusiondown[ll,hh+1]-self.NH3diffusiondown[ll,hh+1]
                        ## get rid of rounding error
                        self.TAN_pool[ll,hh+1] = np.maximum(self.TAN_pool[ll,hh+1],0.0)
                        ########################
                        ## NO3- sim
                        ########################
                        ## NO3 pool: previous step, nitrification, upward diffusion from the layer below,
                        ## downward diffusion and leaching from the layer above
                        NO3_pool_new = self.NO3_pool[ll,hh]+self.NH4nitrif[ll,hh+1]
                        if ll < 2:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusionup[ll,hh]
                        if ll > 0:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusiondown[ll-1,hh+1]+self.NO3infil[ll-1,hh+1]
                        self.NO3_pool[ll,hh+1] = NO3_pool_new
                        ## washoff, leaching and diffusion of NO3
                        self.solute_transport('NO3',ll,hh,correction_diffaq,Rdiffsrfaq=Rdiffsrfaq,surfrunoffrate=surfrunoffrate,resist_div=f_DNO3)
                        ########################
                        ## soil water sim
                        ########################
                        ## update soil moisture 
                        update_sw = self.theta[ll,hh+1]*zlayers[0] - self.drainagerate[ll,hh+1]*timestep*3600
                        ## exclude initial inifltration
                        update_sw[self.drainagerate[ll,hh+1]==infilrate1] = self.theta[ll,hh+1][self.drainagerate[ll,hh+1]==infilrate1]*zlayers[0]
                        self.theta[ll,hh+1][self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]] = (update_sw[self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]]-\
                                                                    evap[self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]]*timestep*3600/1e6)/zlayers[0]
                        self.theta[ll,hh+1] = np.maximum(self.soil_moist[llidx,hh+1],self.theta[ll,hh+1])

                    elif ll == 1:
                        ########################
                        ## TAN sim (layers 1 and 2)
                        ########################
                        fNH4, correction_diffaq = self.TAN_subsoil_step(ll,hh,llidx,TANprod,sim_pH,sim_ccH,Kd,crop_stage)
                        ########################
                        ## NO3- sim
                        ########################
                        ## NO3 pool: previous step, nitrification, upward diffusion from the layer below,
                        ## downward diffusion and leaching from the layer above
                        NO3_pool_new = self.NO3_pool[ll,hh]+self.NH4nitrif[ll,hh+1]
                        if ll < 2:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusionup[ll,hh]
                        if ll > 0:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusiondown[ll-1,hh+1]+self.NO3infil[ll-1,hh+1]
                        self.NO3_pool[ll,hh+1] = NO3_pool_new
                        ## potential NO3 uptake by crops
                        NO3uptakeidx = plant_N_uptake(mNH4=self.TAN_pool[ll,hh+1]*fNH4,mNO3=self.NO3_pool[ll,hh],
                                        temp=self.soil_temp[llidx,hh+1],uptake='no3',crop_stageidx=crop_stage)*timestep*3600  ## N uptake
                        ## leaching, diffusion and uptake of NO3
                        self.solute_transport('NO3',ll,hh,correction_diffaq,resist_div=f_DNO3,uptake=NO3uptakeidx)
                        ########################
                        ## soil water sim
                        ########################
                        ## soil water uptaken by crops; soil volumetric water content change, m3/m3
                        self.wateruptake[ll-1,hh+1] = crop_water_uptake(theta=self.theta[ll,hh+1],theta_WP=theta_wp)*timestep*3600
                        ## water uptake only takes place between plant date plus seedling periods and harvest date
                        if manure_fert is False:
                            self.wateruptake[ll-1,hh+1][dd<=plantidx+day_germinate] = 0.0
                            self.wateruptake[ll-1,hh+1][dd>=harvestidx] = 0.0
                        elif manure_fert is True:
                            self.wateruptake[ll-1,hh+1][np.maximum(spring_crop_stage,winter_crop_stage)==0] = 0.0
                        self.theta[ll,hh+1] = self.theta[ll,hh+1] - self.wateruptake[ll-1,hh+1]
                        ## update soil moisture 
                        update_sw = self.theta[ll,hh+1]*zlayers[1] - (self.drainagerate[ll,hh+1]-self.drainagerate[ll-1,hh+1])*timestep*3600
                        update_sw[self.drainagerate[ll,hh+1]==infilrate2] = self.theta[ll,hh+1][self.drainagerate[ll,hh+1]==infilrate2]*zlayers[1]
                        self.theta[ll,hh+1][self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]] = (update_sw[self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]])/zlayers[1]

                    elif ll == 2:
                        ########################
                        ## TAN sim (layers 1 and 2)
                        ########################
                        fNH4, correction_diffaq = self.TAN_subsoil_step(ll,hh,llidx,TANprod,sim_pH,sim_ccH,Kd,crop_stage)
                        ########################
                        ## NO3 sim
                        ########################
                        ## NO3 pool: previous step, nitrification, upward diffusion from the layer below,
                        ## downward diffusion and leaching from the layer above
                        NO3_pool_new = self.NO3_pool[ll,hh]+self.NH4nitrif[ll,hh+1]
                        if ll < 2:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusionup[ll,hh]
                        if ll > 0:
                            NO3_pool_new = NO3_pool_new+self.NO3diffusiondown[ll-1,hh+1]+self.NO3infil[ll-1,hh+1]
                        self.NO3_pool[ll,hh+1] = NO3_pool_new
                        ## potential NO3 uptake by crops
                        NO3uptakeidx = plant_N_uptake(mNH4=self.TAN_pool[ll,hh+1]*fNH4,mNO3=self.NO3_pool[ll,hh],
                                        temp=self.soil_temp[llidx,hh+1],uptake='no3',crop_stageidx=crop_stage)*timestep*3600  ## N uptake
                        ## leaching, diffusion and uptake of NO3
                        self.solute_transport('NO3',ll,hh,correction_diffaq,resist_div=f_DNO3,uptake=NO3uptakeidx)
                        ########################
                        ## soil water sim
                        ########################
                        ## soil water uptaken by crops; soil volumetric water content change, m3/m3
                        self.wateruptake[ll-1,hh+1] = crop_water_uptake(theta=self.theta[ll,hh+1],theta_WP=theta_wp)*timestep*3600
                        ## water uptake only takes place between plant date plus seedling periods and harvest date
                        if manure_fert is False:
                            self.wateruptake[ll-1,hh+1][dd<=plantidx+day_germinate] = 0.0
                            self.wateruptake[ll-1,hh+1][dd>=harvestidx] = 0.0
                        elif manure_fert is True:
                            self.wateruptake[ll-1,hh+1][np.maximum(spring_crop_stage,winter_crop_stage)==0] = 0.0
                        self.theta[ll,hh+1] = self.theta[ll,hh+1] - self.wateruptake[ll-1,hh+1]
                        ## update soil moisture 
                        update_sw = self.theta[ll,hh+1]*zlayers[2] - (self.drainagerate[ll,hh+1]-self.drainagerate[ll-1,hh+1])*timestep*3600 
                        update_sw[self.drainagerate[ll,hh+1]==infilrate3] = self.theta[ll,hh+1][self.drainagerate[ll,hh+1]==infilrate3]*zlayers[2]
                        self.theta[ll,hh+1][self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]] = (update_sw[self.theta[ll,hh+1]!=self.soil_moist[llidx,hh+1]])/zlayers[2]
            
            ######################
            ## INTEGRITY TEST
            ######################
            #######################################
            if manure_fert is False:
                self.daily_output(dd)
                self.daily_init()  
            elif manure_fert is True:
                self.daily_output(dd,fert="manure")
                self.daily_init(manure=True)
                self.soil_buried_N(dd,spring_plantdate,winter_plantdate)
        return

    ## main sim function for grazing
    def grazing_sim(self,livestock_name,production_system,start_day_idx,end_day_idx,span_day=grazing_span,sim='base',stvar=False,st=False):
        print('current simulation is for: '+str(livestock_name)+" grazing")
        soilclayds = open_static(infile_path+soil_data_path+soilclayfile)
        soilclay = soilclayds.T_CLAY.values
        soilsiltds = open_static(infile_path+soil_data_path+soilsiltfile)
        soilsilt = soilsiltds.T_SILT.values
        soilocds = open_static(infile_path+soil_data_path+soilorgCfile)
        soiloc = soilocds.T_OC.values
        soilbd_ds = open_static(infile_path+soil_data_path+soilbdfile)
        soilbd = soilbd_ds.T_BULK_DEN.values
        soilpHds = open_static(infile_path+soil_data_path+soilpHfile)
        soilph = self.band_daily_field(soilpHds.T_PH_H2O.values)
        Kd = self.band(ammonium_adsorption(clay_content=soilclay))
        Kd_manure = 1.0
        Ks_sat = self.band(soil_hydraulic_conductivity(fsilt=soilsilt,fclay=soilclay,fsom=soiloc,BD=soilbd))
        theta_FC = self.band(soil_field_capacity(BD=soilbd))

        if production_system == "mixed":
            print('seasonal grazing of mixed production system '+str(livestock_name))
            animal_file_name = CONFIG_animal_file_dict[livestock_name]
            MMS_file_name = CONFIG_MMS_file_dict[livestock_name]
            livestockNfactords = open_static(infile_path+animal_data_path+CONFIG_livestockNfactorfile)
            livestockds = open_static(infile_path+animal_data_path+animal_file_name)
            mmsds = open_static(infile_path+animal_data_path+MMS_file_name)
            ## lvl idx 1 is the [Mixed] production system; see config.py
            yearly_factor = livestockNfactords.yearly_factor.sel(year=sim_year)
            excretN_info = self.band(livestockds['Excreted_N'][1])*self.band(yearly_factor)
            print("Total excreted N from mixed production system "+str(livestock_name)+" is: "+str(np.round(np.nansum(excretN_info*1e3/1e9),decimals=2))+" Gg.")
            animal_head = self.band(livestockds['Animal_head'][1])*self.band(yearly_factor)
            ## fraction of manure/N from ruminants while grazing
            for mms in MMS_ruminants_grazing_list:
                try:
                    f_mms = mmsds[mms][1].values
                    f_mms = np.nan_to_num(f_mms)
                    self.f_ruminants_grazing = self.f_ruminants_grazing + self.band(f_mms)
                except:pass
            ## 10d running average of daily minimum temperature
            ## 10-day running mean of daily minimum 2m temperature (K)
            tempmin10d = tempmin10d_running(self.plat1,self.plat2)
            ## IMPORTANT: kelvin to degC
            self.tempmin10d_avg[:] = tempmin10d - 273.15
            self.grazing_dailyidx[self.tempmin10d_avg>10.0] = 1.0
            ## grazing days
            self.grazing_days = np.nansum(self.grazing_dailyidx,axis=0)
            ## fraction of total grazing days in a year
            self.grazing_periods = self.grazing_days/Days
        else:
            print('year-round grazing of grassland production system '+str(livestock_name))
            animal_file_name = CONFIG_animal_file_dict[livestock_name]
            livestockNfactords = open_static(infile_path+animal_data_path+CONFIG_livestockNfactorfile)
            livestockds = open_static(infile_path+animal_data_path+animal_file_name)
            ## lvl idx 0 is the [Grassland] production system; see config.py
            yearly_factor = livestockNfactords.yearly_factor.sel(year=sim_year)
            excretN_info = self.band(livestockds['Excreted_N'][0])*self.band(yearly_factor)
            print("Total excreted N from "+str(livestock_name)+" grazing (year-round) is: "+str(np.round(np.nansum(excretN_info*1e3/1e9),decimals=2))+" Gg.")
            animal_head = self.band(livestockds['Animal_head'][0])*self.band(yearly_factor)

        field_area = animal_head * grazing_density[livestock_name]
        ## average annual coverage of urine and dung
        source_area = field_area * (f_urine_patch+f_dung_pat)
        self.pastarea = source_area
        self.dailysourcearea = source_area/Days
        excret_N = excretN_info/(source_area/Days)
        excret_N = xr_to_np(excret_N)
        ## compute only the cells with excreted N (see restrict_to_cells)
        if CONFIG_active_cells is True:
            self.restrict_to_cells(np.isfinite(excret_N)&(excret_N>0))
            ## in a run over the whole band, the cells left out have zero fluxes and soil pools, except
            ## NaN where the source area is not finite, and NaN soil pools where the excretion is not
            ## finite; outputs are then weighted by area (grazing_para_out)
            nan_area = ~np.isfinite(xr_to_np(source_area))
            self.grazing_nan_cells = (nan_area, nan_area|~np.isfinite(excret_N))
            excret_N = self.compress(excret_N)
            Kd = self.compress(Kd)
            Ks_sat = self.compress(Ks_sat)
            theta_FC = self.compress(theta_FC)
            soilph = self.compress(soilph)
            animal_head = self.compress(animal_head)
            source_area = self.compress(source_area)
            self.pastarea = self.compress(self.pastarea)
            self.dailysourcearea = self.compress(self.dailysourcearea)
        if production_system == "grassland":
            durine_N, durea, dmanure_N, durine, dmanure, manure_wc,sim_pH = livestock_waste_info(livestock_type=livestock_name, 
                            waste_N=excret_N)
            print(production_system,livestock_name,"fixed urinary N content scheme")
        elif production_system == "mixed":
            durine_N, durea, dmanure_N, durine, dmanure, manure_wc,sim_pH = livestock_waste_info(livestock_type=livestock_name, 
                            waste_N=excret_N,number_density=xr_to_np(animal_head/(source_area/Days)))
            print(production_system,livestock_name,"fixed elimination (urination+defecation) scheme")
        
        self.urea_added[:] = (24/timestep)*durea
        self.avail_N_added[:] = (24/timestep)*((durine_N - durea) + dmanure_N)*f_avail
        self.resist_N_added[:] = (24/timestep)*((durine_N - durea) + dmanure_N)*f_resist
        self.unavail_N_added[:] = (24/timestep)*((durine_N - durea) + dmanure_N)*f_unavail
        
        # input of manure N pool at each timestep, manure N only falls on dung pats
        durine_N = durine_N/((f_urine_patch+f_dung_pat*frac_FYM)/(f_urine_patch+f_dung_pat))
        durea = durea/((f_urine_patch+f_dung_pat*frac_FYM)/(f_urine_patch+f_dung_pat))
        dmanure_N = dmanure_N/(f_dung_pat/(f_urine_patch+f_dung_pat))
        durine = durine/((f_urine_patch+f_dung_pat*frac_FYM)/(f_urine_patch+f_dung_pat))
        dmanure = dmanure/(f_dung_pat/f_urine_patch+f_dung_pat)
        manure_wc = manure_wc/(f_dung_pat/f_urine_patch+f_dung_pat)
        ## pH and H+ ions concentration
        sim_ccH = float(10**(-sim_pH))

        print("Grazing sim span period is: ",span_day," days.")

        ## Spots (one per deposit day) are independent, so the spots that are active on a day are
        ## simulated together: the spot arrays get a spot axis before (lat, lon). Deposit days are taken
        ## in passes of CONFIG_grazing_spots_per_pass (0: all in one pass); within a pass spot k (deposit
        ## day k) uses slot k % nspot, which is cleared on its deposit day and when the spot ends.
        base_pH = soilph[0]
        per_pass = CONFIG_grazing_spots_per_pass if CONFIG_grazing_spots_per_pass > 0 else end_day_idx-start_day_idx
        ## one pass reads each day of the met files once, so the met values are not kept (MetCache)
        self._met_read_once = (per_pass >= end_day_idx-start_day_idx)
        for pass_start in range(start_day_idx,end_day_idx,per_pass):
            pass_end = min(pass_start+per_pass,end_day_idx)
            nspot = min(span_day,pass_end-pass_start)
            self.grazing_spot_arrays(nspot)
            spot_dep = np.full(nspot,-1)              ## deposit day of the spot in each slot (-1: none)
            spot_marked = np.zeros(nspot,dtype=bool)  ## urine N deposited: soil pH raised after deposit
            self.grazing_days_pass(pass_start,pass_end,span_day,nspot,spot_dep,spot_marked,base_pH,
                                   production_system,dmanure,durine,durea,durine_N,dmanure_N,manure_wc,
                                   Kd,Kd_manure,Ks_sat,theta_FC,sim_pH,sim_ccH)

        return

    ## one pass of grazing_sim over the days: spots deposited on days pass_start..pass_end-1, each
    ## simulated for span_day days, all active spots together
    def grazing_days_pass(self,pass_start,pass_end,span_day,nspot,spot_dep,spot_marked,base_pH,
                          production_system,dmanure,durine,durea,durine_N,dmanure_N,manure_wc,
                          Kd,Kd_manure,Ks_sat,theta_FC,sim_pH,sim_ccH):
        for dd_span in np.arange(pass_start,pass_end+span_day-1):

            ## environmental conditions
            self.sim_env(dd_span)

            ## no deposits except on the new spot's deposit day
            self.manure[:] = 0.0
            self.urine[:] = 0.0
            self.urea[:] = 0.0
            self.urine_N[:] = 0.0
            self.manure_N[:] = 0.0
            self.manure_water[:] = 0.0

            if dd_span < pass_end:
                ## a new spot: its slot starts clean (no manure, water or N left from earlier spots)
                ## and its urine-patch moisture starts at the day's soil moisture
                slot = dd_span % nspot
                self.clear_spot(slot)
                self.theta[2,0,slot] = self.soil_moist[0,1]
                self.theta[2,1:,slot] = self.soil_moist[0,1:]
                spot_dep[slot] = dd_span

                app_mark_idx = day_of_year(dd_span)
                if production_system == "mixed":
                    ## mark the day when excretion deposited
                    grazing_idx = self.grazing_indicator(app_mark_idx)

                    self.manure[:,slot] = dmanure*grazing_idx
                    self.urine[:,slot] = durine*grazing_idx
                    self.urea[:,slot] = durea*grazing_idx
                    self.urine_N[:,slot] = durine_N*grazing_idx
                    self.manure_N[:,slot] = dmanure_N*grazing_idx
                    self.manure_water[:,slot] = manure_wc*grazing_idx

                    self.urea_added[app_mark_idx] = self.urea_added[app_mark_idx]*grazing_idx
                    self.avail_N_added[app_mark_idx] = self.avail_N_added[app_mark_idx]*grazing_idx
                    self.resist_N_added[app_mark_idx] = self.resist_N_added[app_mark_idx]*grazing_idx
                    self.unavail_N_added[app_mark_idx] = self.unavail_N_added[app_mark_idx]*grazing_idx

                    spot_marked[slot] = (np.nansum(self.urine_N[:,slot])!=0)
                else:
                    self.manure[:,slot] = dmanure
                    self.urine[:,slot] = durine
                    self.urea[:,slot] = durea
                    self.urine_N[:,slot] = durine_N
                    self.manure_N[:,slot] = dmanure_N
                    self.manure_water[:,slot] = manure_wc
                    ## mark the day when urine deposited
                    spot_marked[slot] = True

            ## soil moisture under the FYM and dung schemes (after a new spot's slot was cleared)
            self.theta[0,1:] = self.soil_moist[0,1:,np.newaxis]
            self.theta[1,1:] = self.soil_moist[0,1:,np.newaxis]

            ## H+ concentration of the urine patch of each spot on this day (soil pH after deposit)
            spot_age = dd_span - spot_dep
            spot_age[spot_dep<0] = -1
            spot_ccH = urine_patch_ccH(base_pH,spot_age,spot_marked,dd_span<Days,fert_pH=8.5)

            for hh in np.arange(0,24):
                surfrunoffrate = self.surfrunoffrate[hh+1]
                subrunoffrate = self.subrunoffrate[hh+1] 
                evap = self.evap[hh+1] 
                ## surface washoff rate of N pools/non N pool
                nonN_washoff_rate = f_washoff_nonN*surfrunoffrate*3600*timestep*1e3
                N_washoff_rate = f_washoff_N*surfrunoffrate*3600*timestep*1e3
                ## urea hydrolysis rate
                urea_hydro_rate = urea_hydrolysis_rate(temp=self.soil_temp[0,hh+1],WFPS=1.0,delta_t=timestep)
                ## org N decomposition rate
                Na_decomp_rate, Nr_decomp_rate = N_pools_decomp_rate(temp=self.soil_temp[0,hh+1],delta_t=timestep)
                ## NH3 partition coefficient
                KNH3 = NH3_par_coeff(temp=self.soil_temp[0,hh+1],cncH=sim_ccH)
                ################################################################
                ## dung pat scheme; level index=[0,1] 0-FYM; 1-dung
                ################################################################
                ## FYM: urine+feces
                llidx = 0
                ## manure fully deposited
                self.manure_pool_FYM[hh+1] = self.manure_pool_FYM[hh] + self.manure[hh+1]
                ## a fraction of urine deposited, partially infiltrated to the underlying soil, and partially absorbed by feces
                init_infil = (self.urine[hh+1]+self.manure_water[hh+1]) - self.manure[hh+1]*absorb_factor
                init_infil = np.maximum(init_infil,0)
                init_water = (self.urine[hh+1]+self.manure_water[hh+1]) - init_infil
                frac_init_infil = init_infil/(durine+manure_wc)
                self.Total_water_pool_FYM[hh+1] = self.Total_water_pool_FYM[hh] + init_water + (self.rainfall[hh+1]-evap)*timestep*3600
                mois_coeff = min_manurewc(temp=self.soil_temp[0,hh+1],rhum=self.rhum[hh+1])
                manure_minwc = self.manure_pool_FYM[hh+1] * mois_coeff
                self.Total_water_pool_FYM[hh+1] = np.maximum(self.Total_water_pool_FYM[hh+1],manure_minwc)
                ## thichness of the manure layer
                z_manure = (self.manure_pool_FYM[hh+1]+self.Total_water_pool_FYM[hh+1])/1e6
                ## infiltration rate
                self.drainagerate[llidx,hh+1] = (self.Total_water_pool_FYM[hh+1] - self.manure_pool_FYM[hh+1]*absorb_factor)/(1e6*timestep*3600)
                self.drainagerate[llidx,hh+1] = np.maximum(self.drainagerate[llidx,hh+1],0)
                self.Rdiffaq[llidx,hh+1] = ((z_manure+z_source)/2)/diffusivity_NH4(temp=self.soil_temp[0,hh+1],phase="aqueous")
                ## urea pools of manure
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh] + self.urea[hh+1]*(1-frac_init_infil)
                ## org N pools
                avail_N_FYM = (self.manure_N[hh+1] + (self.urine_N[hh+1]-self.urea[hh+1]))*f_avail
                resist_N_FYM = (self.manure_N[hh+1] + (self.urine_N[hh+1]-self.urea[hh+1]))*f_resist
                unavail_N_FYM = (self.manure_N[hh+1] + (self.urine_N[hh+1]-self.urea[hh+1]))*f_unavail
                self.avail_N_pool_FYM[hh+1] = self.avail_N_pool_FYM[hh] + avail_N_FYM
                self.resist_N_pool_FYM[hh+1] = self.resist_N_pool_FYM[hh] + resist_N_FYM
                self.unavail_N_pool_FYM[hh+1] = self.unavail_N_pool_FYM[hh] + unavail_N_FYM
                ## surface washoff of manure pool and org N pools
                self.manure_washoff_FYM[hh+1] = nonN_washoff_rate*self.manure_pool_FYM[hh+1]
                self.avail_N_washoff_FYM[hh+1] = N_washoff_rate*self.avail_N_pool_FYM[hh+1]
                self.resist_N_washoff_FYM[hh+1] = N_washoff_rate*self.resist_N_pool_FYM[hh+1]
                self.unavail_N_washoff_FYM[hh+1] = N_washoff_rate*self.unavail_N_pool_FYM[hh+1]

                TANprod_FYM = urea_hydro_rate*self.urea_pool[llidx,hh+1]+ \
                                            Na_decomp_rate*self.avail_N_pool_FYM[hh+1] + \
                                            Nr_decomp_rate*self.resist_N_pool_FYM[hh+1]
                ## update manure pool and org N pools
                self.manure_pool_FYM[hh+1] = self.manure_pool_FYM[hh+1] - self.manure_washoff_FYM[hh+1]
                self.avail_N_pool_FYM[hh+1] = self.avail_N_pool_FYM[hh+1]*(1-Na_decomp_rate) - \
                                                    self.avail_N_washoff_FYM[hh+1]
                self.resist_N_pool_FYM[hh+1] = self.resist_N_pool_FYM[hh+1]*(1-Nr_decomp_rate) - \
                                                    self.resist_N_washoff_FYM[hh+1]
                self.unavail_N_pool_FYM[hh+1] = self.unavail_N_pool_FYM[hh+1] - self.unavail_N_washoff_FYM[hh+1]
                ## update urea and org N pools
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh+1]*(1 - urea_hydro_rate)
                ## urea concentration
                self.urea_amount[llidx,hh+1] = self.urea_pool[llidx,hh+1]/(self.Total_water_pool_FYM[hh+1]+self.manure_pool_FYM[hh+1]*Kd_manure/(manure_PD/1e3))
                self.urea_amount[llidx,hh+1] = self.urea_amount[llidx,hh+1] * 1e6
                ## urea concentration at the compensation point; set equivalent to the bulk concentration
                ureasurfamount = self.urea_amount[llidx,hh+1]
                ## determine the potential of each flux
                ureawashoffidx = surf_runoff(N_surfcnc=ureasurfamount,
                                                qrunoff=surfrunoffrate)*timestep*3600
                ureainfilidx = subsurf_leaching(N_cnc=self.urea_amount[llidx,hh+1],
                                                qsubrunoff=self.drainagerate[llidx,hh+1])*timestep*3600
                ureadiffdownidx = N_diffusion(cnc1=self.urea_amount[llidx,hh+1],cnc2=0,
                                                resist=self.Rdiffaq[llidx,hh+1])*timestep*3600
                ureadiffupidx = False
                srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffaqupidx = N_pathways(mN=self.urea_pool[llidx,hh+1],
                            flux1=ureawashoffidx,flux2=ureainfilidx,flux3=ureadiffdownidx,flux4=ureadiffupidx)
                self.ureawashoff_FYM[hh+1] = srfrunoffidx
                self.ureainfil[llidx,hh+1] = subsrfleachingidx
                self.ureadiffusiondown[llidx,hh+1] = diffaqdownidx  
                ## update urea pool
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh+1]-self.ureawashoff_FYM[hh+1]-\
                                        self.ureainfil[llidx,hh+1]-self.ureadiffusiondown[llidx,hh+1]
                ## include initial infiltration
                self.ureainfil[llidx,hh+1] = self.ureainfil[llidx,hh+1] + self.urea[hh+1] * frac_init_infil
                ## TAN pool
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh] + TANprod_FYM 

                ## water content of the manure
                vtotal,manurewc,manure_WFPS = manure_properties(solidmass=self.manure_pool_FYM[hh+1],
                                                        watermass=self.Total_water_pool_FYM[hh+1])
                manurewc = np.minimum(manurewc,manure_porosity)
                manure_WFPS = np.minimum(manure_WFPS,1.0)
                ## fraction of [NH4+(aq)]
                fNH4 = frac_NH4(theta=manurewc,theta_sat=manure_porosity,
                                        temp=self.soil_temp[0,hh+1],cncH=sim_ccH,kd=Kd_manure)
                ## nitrification
                self.NH4nitrif[llidx,hh+1] = (self.TAN_pool[llidx,hh+1]*fNH4)*nitrification_rate_manure(manure_temp=self.soil_temp[0,hh+1],
                                                                    WFPS=manure_WFPS,pH=sim_pH)*timestep*3600
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1] - self.NH4nitrif[llidx,hh+1]
                ## TAN concentration
                self.TAN_amount[llidx,hh+1] = self.TAN_pool[llidx,hh+1]/(self.Total_water_pool_FYM[hh+1]+self.manure_pool_FYM[hh+1]*Kd_manure/(manure_PD/1e3))
                self.TAN_amount[llidx,hh+1] = self.TAN_amount[llidx,hh+1]*1e6
                ## NH3 gas concentration
                self.NH3_gas[llidx,hh+1] = KNH3*self.TAN_amount[llidx,hh+1]
                ## TAN concentration at the compensation surface
                TANsurfamount = self.TAN_amount[llidx,hh+1]
                NH3surfamount = TANsurfamount*KNH3

                ## determining the potential of each flux
                emissidx = NH3_vol(nh3_surfcnc=NH3surfamount,ratm=self.R_atm[hh+1])*timestep*3600  ## NH3 volatlization
                TANwashoffidx = surf_runoff(N_surfcnc=TANsurfamount,
                                            qrunoff=surfrunoffrate)*timestep*3600  ## TAN washoff
                TANinfilidx = subsurf_leaching(N_cnc=self.TAN_amount[llidx,hh+1],
                                                qsubrunoff=self.drainagerate[llidx,hh+1])*timestep*3600  ## TAN infiltration/leaching
                TANdiffaqdownidx = N_diffusion(cnc1=self.TAN_amount[llidx,hh+1],cnc2=0,
                                    resist=self.Rdiffaq[llidx,hh+1])*timestep*3600  ## TAN aqueous downwards diffusion
                TANdiffaqdownidx[self.theta[llidx+1,hh+1]==0]=0.0
                NH3diffgasdownidx = False
                TANuptakeidx = False  ## N uptake
                nh3volidx,srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffgasdownidx,uptakeidx = TAN_pathways(mN=self.TAN_pool[llidx,hh+1],
                        flux1=emissidx,flux2=TANwashoffidx,flux3=TANinfilidx,flux4=TANdiffaqdownidx,
                        flux5=NH3diffgasdownidx,flux6=TANuptakeidx)
                self.NH3flux_FYM[hh+1] = nh3volidx
                self.TANwashoff_FYM[hh+1] = srfrunoffidx
                self.TANinfil[llidx,hh+1] = subsrfleachingidx
                self.TANdiffusiondown[llidx,hh+1] = diffaqdownidx
                self.NH3diffusiondown[llidx,hh+1] = diffgasdownidx
                ## update TAN pool: subtracting all losses
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1]-self.NH3flux_FYM[hh+1]-self.TANwashoff_FYM[hh+1]-\
                                self.TANinfil[llidx,hh+1]-self.TANdiffusiondown[llidx,hh+1]-self.NH3diffusiondown[llidx,hh+1]
                ## get rid of rounding error
                self.TAN_pool[llidx,hh+1] = np.maximum(self.TAN_pool[llidx,hh+1],0.0)
                ## updating manure water pool
                self.Total_water_pool_FYM[hh+1] = self.Total_water_pool_FYM[hh+1] - self.drainagerate[llidx,hh+1]*timestep*3600*1e6
                ## dung: feces only, no urine
                llidx = 1
                ## manure pool
                self.manure_pool_dung[hh+1] = self.manure_pool_dung[hh] + self.manure[hh+1]
                init_infil = self.manure_water[hh+1] - self.manure[hh+1]*absorb_factor
                init_infil = np.maximum(init_infil,0)
                init_water = self.manure_water[hh+1] - init_infil
                frac_init_infil = init_infil/manure_wc
                self.Total_water_pool_dung[hh+1] = self.Total_water_pool_dung[hh] + init_water + (self.rainfall[hh+1]-evap)*timestep*3600
                manure_minwc = self.manure_pool_dung[hh+1] * mois_coeff
                self.Total_water_pool_dung[hh+1] = np.maximum(self.Total_water_pool_dung[hh+1],manure_minwc)
                ## thichness of the manure layer
                z_manure = (self.manure_pool_dung[hh+1]+self.Total_water_pool_dung[hh+1])/1e6
                ## infiltration rate
                self.drainagerate[llidx,hh+1] = (self.Total_water_pool_dung[hh+1] - self.manure_pool_dung[hh+1]*absorb_factor)/(1e6*timestep*3600)
                self.drainagerate[llidx,hh+1] = np.maximum(self.drainagerate[llidx,hh+1],0)
                ## resistances
                self.Rdiffaq[llidx,hh+1] = ((z_manure+z_source)/2)/diffusivity_NH4(temp=self.soil_temp[0,hh+1],phase="aqueous")
                avail_N_dung = self.manure_N[hh+1] *f_avail
                resist_N_dung = self.manure_N[hh+1] *f_resist
                unavail_N_dung = self.manure_N[hh+1] *f_unavail
                self.avail_N_pool_dung[hh+1] = self.avail_N_pool_dung[hh] + avail_N_dung
                self.resist_N_pool_dung[hh+1] = self.resist_N_pool_dung[hh] + resist_N_dung
                self.unavail_N_pool_dung[hh+1] = self.unavail_N_pool_dung[hh] + unavail_N_dung
                ## surface washoff of manure pool and org N pools
                self.manure_washoff_dung[hh+1] = nonN_washoff_rate*self.manure_pool_dung[hh+1]
                self.avail_N_washoff_dung[hh+1] = N_washoff_rate*self.avail_N_pool_dung[hh+1]
                self.resist_N_washoff_dung[hh+1] = N_washoff_rate*self.resist_N_pool_dung[hh+1]
                self.unavail_N_washoff_dung[hh+1] = N_washoff_rate*self.unavail_N_pool_dung[hh+1]  
                TANprod_dung = Na_decomp_rate*self.avail_N_pool_dung[hh+1] + Nr_decomp_rate*self.resist_N_pool_dung[hh+1]
                ## update manure pool and org N pools
                self.manure_pool_dung[hh+1] = self.manure_pool_dung[hh+1] - self.manure_washoff_dung[hh+1]
                self.avail_N_pool_dung[hh+1] = self.avail_N_pool_dung[hh+1]*(1-Na_decomp_rate) - \
                                                    self.avail_N_washoff_dung[hh+1]
                self.resist_N_pool_dung[hh+1] = self.resist_N_pool_dung[hh+1]*(1-Nr_decomp_rate) - \
                                                    self.resist_N_washoff_dung[hh+1]
                self.unavail_N_pool_dung[hh+1] = self.unavail_N_pool_dung[hh+1] - self.unavail_N_washoff_dung[hh+1]
                
                ## TAN pool of soil
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh]+TANprod_dung

                ## water content of the manure
                vtotal,manurewc,manure_WFPS = manure_properties(solidmass=self.manure_pool_dung[hh+1],
                                                        watermass=self.Total_water_pool_dung[hh+1])
                manurewc = np.minimum(manurewc,manure_porosity)
                manure_WFPS = np.minimum(manure_WFPS,1.0)
                ## fraction of [NH4+(aq)]
                fNH4 = frac_NH4(theta=manurewc,theta_sat=manure_porosity,
                                        temp=self.soil_temp[0,hh+1],cncH=sim_ccH,kd=Kd_manure)
                ## nitrification
                self.NH4nitrif[llidx,hh+1] = (self.TAN_pool[llidx,hh+1]*fNH4)*nitrification_rate_manure(manure_temp=self.soil_temp[0,hh+1],
                                                                    WFPS=manure_WFPS,pH=sim_pH)*timestep*3600
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1] - self.NH4nitrif[llidx,hh+1]

                ## TAN and NH3 concentration
                KNH3 = NH3_par_coeff(temp=self.soil_temp[0,hh+1],cncH=sim_ccH)
                self.TAN_amount[llidx,hh+1] = self.TAN_pool[llidx,hh+1]/(self.Total_water_pool_dung[hh+1]+self.manure_pool_dung[hh+1]*Kd_manure/(manure_PD/1e3))
                self.TAN_amount[llidx,hh+1] = self.TAN_amount[llidx,hh+1]*1e6
                self.NH3_gas[llidx,hh+1] = self.TAN_amount[llidx,hh+1]*KNH3
                TANsurfamount = self.TAN_amount[llidx,hh+1]
                NH3surfamount = TANsurfamount*KNH3
                ## determining the potential of each flux
                emissidx = NH3_vol(nh3_surfcnc=NH3surfamount,ratm=self.R_atm[hh+1])*timestep*3600
                TANwashoffidx = surf_runoff(N_surfcnc=TANsurfamount,
                                            qrunoff=surfrunoffrate)*timestep*3600  ## TAN washoff
                TANinfilidx = subsurf_leaching(N_cnc=self.TAN_amount[llidx,hh+1],
                                                qsubrunoff=self.drainagerate[llidx,hh+1])*timestep*3600  ## TAN infiltration/leaching
                TANdiffaqdownidx = N_diffusion(cnc1=self.TAN_amount[llidx,hh+1],cnc2=0,
                                    resist=self.Rdiffaq[llidx,hh+1])*timestep*3600  ## TAN aqueous downwards diffusion
                TANdiffaqdownidx[self.theta[llidx+1,hh+1]==0]=0.0
                NH3diffgasdownidx = False
                TANuptakeidx = False  ## N uptake
                nh3volidx,srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffgasdownidx,uptakeidx = TAN_pathways(mN=self.TAN_pool[llidx,hh+1],
                        flux1=emissidx,flux2=TANwashoffidx,flux3=TANinfilidx,flux4=TANdiffaqdownidx,
                        flux5=NH3diffgasdownidx,flux6=TANuptakeidx)
                self.NH3flux_dung[hh+1] = nh3volidx
                self.TANwashoff_dung[hh+1] = srfrunoffidx
                self.TANinfil[llidx,hh+1] = subsrfleachingidx
                self.TANdiffusiondown[llidx,hh+1] = diffaqdownidx
                self.NH3diffusiondown[llidx,hh+1] = diffgasdownidx
                ## update TAN pool: subtracting all losses
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1]-self.NH3flux_dung[hh+1]-self.TANwashoff_dung[hh+1]-\
                                self.TANinfil[llidx,hh+1]-self.TANdiffusiondown[llidx,hh+1]-self.NH3diffusiondown[llidx,hh+1]
                ## get rid of rounding error
                self.TAN_pool[llidx,hh+1] = np.maximum(self.TAN_pool[llidx,hh+1],0.0)
                ## updating manure water pool
                self.Total_water_pool_dung[hh+1] = self.Total_water_pool_dung[hh+1] - self.drainagerate[llidx,hh+1]*timestep*3600*1e6

                ##########################################
                ## "urine patch" scheme; level index = 2
                ##########################################
                ## urine only, no feces
                llidx = 2
                urinepatch_ccH = spot_ccH
                KNH3 = NH3_par_coeff(temp=self.soil_temp[0,hh+1],cncH=urinepatch_ccH)
                self.theta[llidx,hh+1] = (self.theta[llidx,hh]*z_source + self.urine[hh+1]/1e6)/z_source
                self.theta[llidx,hh+1] = np.where(self.theta[llidx,hh+1]>self.soil_satmoist[0,hh+1],
                                                  self.soil_satmoist[0,hh+1],self.theta[llidx,hh+1])
                self.drainagerate[llidx,hh+1] = np.maximum(subrunoffrate,water_drainage(theta=self.theta[llidx,hh+1],theta_sat=self.soil_satmoist[0,hh+1],
                                                    Ksat=Ks_sat,fc=theta_FC,layerthickness=z_source))


                Rdiffsrfaq = diff_resistance(distance=z_source/2,phase='aqueous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1],temp=self.soil_temp[0,hh+1])
                Rdiffsrfgas = diff_resistance(distance=z_source/2,phase='gaseous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1],temp=self.soil_temp[0,hh+1])
                self.Rdiffaq[llidx,hh+1] = diff_resistance(distance=pmids[0]-z_source/2,phase='aqueous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1],temp=self.soil_temp[0,hh+1])
                self.Rdiffgas[llidx,hh+1] = diff_resistance(distance=pmids[0]-z_source/2,phase='gaseous',
                            theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1],temp=self.soil_temp[0,hh+1])
                ## urea pool
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh] + self.urea[hh+1]
                ## org N pools (no fecal N)
                self.avail_N[hh+1] = (self.urine_N[hh+1]-self.urea[hh+1])*f_avail
                self.resist_N[hh+1] = (self.urine_N[hh+1]-self.urea[hh+1])*f_resist
                self.unavail_N[hh+1] = (self.urine_N[hh+1]-self.urea[hh+1])*f_unavail
                self.avail_N_pool[hh+1] = self.avail_N_pool[hh] + self.avail_N[hh+1]
                self.resist_N_pool[hh+1] = self.resist_N_pool[hh] + self.resist_N[hh+1]
                self.unavail_N_pool[hh+1] = self.unavail_N_pool[hh] + self.unavail_N[hh+1]
                ## surface washoff of org N pools
                self.avail_N_washoff[hh+1] = N_washoff_rate*self.avail_N_pool[hh+1]
                self.resist_N_washoff[hh+1] = N_washoff_rate*self.resist_N_pool[hh+1]
                self.unavail_N_washoff[hh+1] = N_washoff_rate*self.unavail_N_pool[hh+1]
                ## urea hydrolysis
                self.ureahydrolysis[llidx,hh+1] = self.urea_pool[llidx,hh+1]*urea_hydrolysis_rate(temp=self.soil_temp[0,hh+1],
                                                                                            WFPS=1.0,
                                                                                            delta_t=timestep)
                ## subtracting chemical losses
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh+1]-self.ureahydrolysis[llidx,hh+1]
                ## urea concentration
                self.urea_amount[llidx,hh+1] = N_concentration(mN=self.urea_pool[llidx,hh+1],zlayer=z_source,
                                                            theta=self.theta[llidx,hh+1])
                ## urea concentration at the compensation point
                ureasurfamount = surf_Ncnc(N_cnc=self.urea_amount[llidx,hh+1],rliq=Rdiffsrfaq,
                                                qrunoff=surfrunoffrate)
                ## determine the potential of each flux
                ureawashoffidx = surf_runoff(N_surfcnc=ureasurfamount,
                                                qrunoff=surfrunoffrate)*timestep*3600
                ureainfilidx = subsurf_leaching(N_cnc=self.urea_amount[llidx,hh+1],
                                                qsubrunoff=self.drainagerate[llidx,hh+1])*timestep*3600
                ureadiffdownidx = N_diffusion(cnc1=self.urea_amount[llidx,hh+1],cnc2=0,
                                                resist=self.Rdiffaq[llidx,hh+1])*timestep*3600
                ureadiffupidx = False
                srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffaqupidx = N_pathways(mN=self.urea_pool[llidx,hh+1],
                            flux1=ureawashoffidx,flux2=ureainfilidx,flux3=ureadiffdownidx,flux4=ureadiffupidx)
                self.ureawashoff[hh+1] = srfrunoffidx
                self.ureainfil[llidx,hh+1] = subsrfleachingidx
                self.ureadiffusiondown[llidx,hh+1] = diffaqdownidx  
                ## update urea pool
                self.urea_pool[llidx,hh+1] = self.urea_pool[llidx,hh+1]-self.ureawashoff[hh+1]-\
                                        self.ureainfil[llidx,hh+1]-self.ureadiffusiondown[llidx,hh+1]
                ## get rid of rounding error
                self.urea_pool[llidx,hh+1][self.urea_pool[llidx,hh+1]<0] = 0.0
                TANprod_soil = self.ureahydrolysis[llidx,hh+1] + \
                                            Na_decomp_rate*self.avail_N_pool[hh+1] + \
                                            Nr_decomp_rate*self.resist_N_pool[hh+1] 
                ## update org N pools
                self.avail_N_pool[hh+1] = self.avail_N_pool[hh+1]*(1-Na_decomp_rate)-\
                                                    self.avail_N_washoff[hh+1]
                self.resist_N_pool[hh+1] = self.resist_N_pool[hh+1]*(1-Nr_decomp_rate)-\
                                            self.resist_N_washoff[hh+1]
                self.unavail_N_pool[hh+1] = self.unavail_N_pool[hh+1] - self.unavail_N_washoff[hh+1]
                ## TAN pool
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh] + TANprod_soil
                fNH4 = frac_NH4(theta=self.theta[llidx,hh+1],theta_sat=self.soil_satmoist[0,hh+1],
                                        temp=self.soil_temp[0,hh+1],cncH=urinepatch_ccH,kd=Kd)
                self.NH4nitrif[llidx,hh+1] = TAN_nitrif(tan_pool=self.TAN_pool[llidx,hh+1],temp=self.soil_temp[0,hh+1],
                                            theta=self.theta[llidx,hh+1],theta_sat=self.soil_satmoist[0,hh+1],
                                            pH=sim_pH,fert_type='manure',frac_nh4=fNH4)*timestep*3600
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1] - self.NH4nitrif[llidx,hh+1]
                self.TAN_amount[llidx,hh+1] = TAN_concentration(mtan=self.TAN_pool[llidx,hh+1],zlayer=z_source,
                                                    theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1],
                                                    knh3=KNH3,kd=Kd)
                self.NH3_gas[llidx,hh+1] = NH3_concentration(tan_cnc=self.TAN_amount[llidx,hh+1],knh3=KNH3,
                                                theta_sat=self.soil_satmoist[0,hh+1],theta=self.theta[llidx,hh+1])
                ## TAN concentration at the compensation surface
                TANsurfamount = surf_TAN_cnc(tan_cnc=self.TAN_amount[llidx,hh+1],rliq=Rdiffsrfaq,rgas=Rdiffsrfgas,
                                    knh3=KNH3,ratm=self.R_atm[hh+1],qrunoff=self.drainagerate[llidx,hh+1])
                NH3surfamount = TANsurfamount*KNH3
                ## determining the potential of each flux
                emissidx = NH3_vol(nh3_surfcnc=NH3surfamount,ratm=self.R_atm[hh+1])*timestep*3600  ## NH3 volatlization
                ## NH3 from soil layer is zero when slurry TAN pool is not empty
                emissidx = NH3_vol(nh3_surfcnc=NH3surfamount,ratm=self.R_atm[hh+1])*timestep*3600  ## NH3 volatlization
                TANwashoffidx = surf_runoff(N_surfcnc=TANsurfamount,
                                            qrunoff=surfrunoffrate)*timestep*3600  ## TAN washoff
                TANinfilidx = subsurf_leaching(N_cnc=self.TAN_amount[llidx,hh+1],
                                                qsubrunoff=self.drainagerate[llidx,hh+1])*timestep*3600  ## TAN infiltration/leaching
                TANdiffaqdownidx = N_diffusion(cnc1=self.TAN_amount[llidx,hh+1],cnc2=0,
                                    resist=self.Rdiffaq[llidx,hh+1])*timestep*3600  ## TAN aqueous downwards diffusion
                TANdiffaqdownidx[self.theta[llidx,hh+1]==0]=0.0
                NH3diffgasdownidx = N_diffusion(cnc1=self.NH3_gas[llidx,hh+1],cnc2=0,
                                    resist=self.Rdiffgas[llidx,hh+1])*timestep*3600  ## NH3 gaseous downwards diffusion
                NH3diffgasdownidx[self.theta[llidx,hh+1]==self.soil_satmoist[0,hh+1]]=0.0
                TANuptakeidx = False  ## N uptake
                nh3volidx,srfrunoffidx,subsrfleachingidx,diffaqdownidx,diffgasdownidx,uptakeidx = TAN_pathways(mN=self.TAN_pool[llidx,hh+1],
                        flux1=emissidx,flux2=TANwashoffidx,flux3=TANinfilidx,flux4=TANdiffaqdownidx,
                        flux5=NH3diffgasdownidx,flux6=TANuptakeidx)
                self.NH3flux[hh+1] = nh3volidx
                self.TANwashoff[hh+1] = srfrunoffidx
                self.TANinfil[llidx,hh+1] = subsrfleachingidx
                self.TANdiffusiondown[llidx,hh+1] = diffaqdownidx
                self.NH3diffusiondown[llidx,hh+1] = diffgasdownidx
                ## update TAN pool: subtracting all losses
                self.TAN_pool[llidx,hh+1] = self.TAN_pool[llidx,hh+1]-self.NH3flux[hh+1]-self.TANwashoff[hh+1]-\
                                self.TANinfil[llidx,hh+1]-self.TANdiffusiondown[llidx,hh+1]-self.NH3diffusiondown[llidx,hh+1]
                ## get rid of rounding error
                self.TAN_pool[llidx,hh+1] = np.maximum(self.TAN_pool[llidx,hh+1],0.0)
                
                ## update soil moisture 
                update_sw = (self.theta[llidx,hh+1]*z_source - self.drainagerate[llidx,hh+1]*timestep*3600-evap)/z_source
                self.theta[llidx,hh+1] = np.maximum(update_sw,self.soil_moist[0,hh+1])


            self.daily_output(dd_span,grazing=True)
            self.daily_init(grazing=True)
            ## the spot deposited span_day-1 days ago ends today: its manure org N and TAN (incl. urea)
            ## left in each scheme enter the soil
            dd_end = dd_span-span_day+1
            if dd_end >= pass_start:
                slot = dd_end % nspot
                dd_spanidx = day_of_year(dd_span)
                self.o_soil_orgN_FYM[dd_spanidx] = self.avail_N_pool_FYM[-1,slot]+self.resist_N_pool_FYM[-1,slot]+self.unavail_N_pool_FYM[-1,slot]
                self.o_soil_TAN_FYM[dd_spanidx] = self.TAN_pool[0,-1,slot]+self.urea_pool[0,-1,slot]
                self.o_soil_orgN_dung[dd_spanidx] = self.avail_N_pool_dung[-1,slot]+self.resist_N_pool_dung[-1,slot]+self.unavail_N_pool_dung[-1,slot]
                self.o_soil_TAN_dung[dd_spanidx] = self.TAN_pool[1,-1,slot]
                self.o_soil_orgN[dd_spanidx] = self.avail_N_pool[-1,slot]+self.resist_N_pool[-1,slot]+self.unavail_N_pool[-1,slot]
                self.o_soil_TAN[dd_spanidx] = self.TAN_pool[2,-1,slot]+self.urea_pool[2,-1,slot]
                spot_dep[slot] = -1
                spot_marked[slot] = False
                self.clear_spot(slot)

        return

    def land_sim_reshape(self,sim_result):
        shape = sim_result.shape
        dim1 = int((shape[0]/2))
        output = np.zeros([dim1,shape[1],shape[2]])
        print(dim1,output.shape)
        output = sim_result[:dim1]+sim_result[dim1:]
        return output

    def para_out(self,chem_fert_type,manure_type=None,output_stat=False,quality_check=False):

        if manure_type is None:
            if chem_fert_type == 'ammonium':
                sim_area = self.ammN_area
                chemfert_Ntotal = self.land_sim_reshape(self.TAN_added)*sim_area
            elif chem_fert_type == 'urea':
                sim_area = self.ureaN_area
                chemfert_Ntotal = self.land_sim_reshape(self.urea_added)*sim_area
            elif chem_fert_type == 'nitrate':
                sim_area = self.nitN_area
                chemfert_Ntotal = self.land_sim_reshape(self.NO3_added)*sim_area
            else:
                print("Not chem fert sim")
        else:
            sim_area = self.manureapparea 
            manurefert_Ntotal = self.land_sim_reshape(self.TAN_added+self.UA_added+self.avail_N_added+\
                                                    self.resist_N_added+self.unavail_N_added)*sim_area

        self.o_NH3flux = self.o_NH3flux*sim_area
        self.o_washoff = self.o_washoff*sim_area
        self.o_nitrif = self.o_nitrif*sim_area
        self.o_NH4leaching = self.o_NH4leaching*sim_area
        self.o_diffaq = self.o_diffaq*sim_area
        self.o_diffgas = self.o_diffgas*sim_area
        self.o_ammNuptake = self.o_ammNuptake*sim_area
        self.o_nitNuptake = self.o_nitNuptake*sim_area
        self.o_NO3washoff = self.o_NO3washoff*sim_area
        self.o_NO3leaching = self.o_NO3leaching*sim_area
        self.o_NO3diff = self.o_NO3diff*sim_area

        self.o_NH3flux = np.nan_to_num(self.o_NH3flux)
        self.o_washoff = np.nan_to_num(self.o_washoff)
        self.o_nitrif = np.nan_to_num(self.o_nitrif)
        self.o_NH4leaching = np.nan_to_num(self.o_NH4leaching)
        self.o_diffaq = np.nan_to_num(self.o_diffaq)
        self.o_diffgas = np.nan_to_num(self.o_diffgas)
        self.o_ammNuptake = np.nan_to_num(self.o_ammNuptake)
        self.o_nitNuptake = np.nan_to_num(self.o_nitNuptake)
        self.o_NO3washoff = np.nan_to_num(self.o_NO3washoff)
        self.o_NO3leaching = np.nan_to_num(self.o_NO3leaching)
        self.o_NO3diff = np.nan_to_num(self.o_NO3diff)

        if output_stat is True:
            if manure_type is None:
                print('Total N applied: '+str(sum_totalGg(chemfert_Ntotal))+' Gg')
            else:
                print('Total N applied: '+str(sum_totalGg(manurefert_Ntotal))+' Gg')
            print('NH3 emission: '+str(sum_totalGg(self.o_NH3flux))+' Gg')
            print('TAN washoff: '+str(sum_totalGg(self.o_washoff))+' Gg')
            print('NH4 nitrification: '+str(sum_totalGg(self.o_nitrif))+' Gg')
            print('NH4 leaching: '+str(sum_totalGg(self.o_NH4leaching))+' Gg')
            print('TAN diffusion (aq) to deeper soil: '+ str(sum_totalGg(self.o_diffaq))+' Gg')
            print('NH3 diffusion (gas) to deeper soil: '+ str(sum_totalGg(self.o_diffgas))+' Gg')
            print('NH4 uptake by plants: '+ str(sum_totalGg(self.o_ammNuptake))+' Gg')
            print('NO3 uptake by plants: '+ str(sum_totalGg(self.o_nitNuptake))+' Gg')
            print('NO3 washoff: '+str(sum_totalGg(self.o_NO3washoff))+' Gg')
            print('NO3 leaching: '+ str(sum_totalGg(self.o_NO3leaching))+' Gg')
            print('NO3 diffusion to deeper soil: '+ str(sum_totalGg(self.o_NO3diff))+' Gg')


        if quality_check is True:
            if manure_type is None:
                check = np.nansum(chemfert_Ntotal-self.o_NH3flux-self.o_washoff-self.o_nitrif-self.o_NH4leaching-\
                        self.o_diffaq-self.o_diffgas-self.o_ammNuptake,axis=0)
                result = np.round(sum_totalGg(check)/sum_totalGg(chemfert_Ntotal)*100,decimals=3)
            else:
                TAN_soil = np.nansum(self.TAN_pool[:,-1],axis=0)*sim_area
                UA_soil = self.UA_pool[-1]*sim_area
                availN_soil = self.avail_N_pool[-1]*sim_area
                resistN_soil = self.resist_N_pool[-1]*sim_area
                unavailN_soil = self.unavail_N_pool[-1]*sim_area
                print('TAN in soil: '+ str(sum_totalGg(TAN_soil))+' Gg')
                print('UA in soil: '+ str(sum_totalGg(UA_soil))+' Gg')
                print('Avail N in soil: '+ str(sum_totalGg(availN_soil))+' Gg')
                print('Resist N in soil: '+ str(sum_totalGg(resistN_soil))+' Gg')
                print('Unavail in soil: '+ str(sum_totalGg(unavailN_soil))+' Gg')
                check = np.nansum(manurefert_Ntotal-self.o_NH3flux-self.o_washoff-self.o_nitrif-self.o_NH4leaching-\
                        self.o_diffaq-self.o_diffgas-self.o_ammNuptake,axis=0)-TAN_soil-UA_soil-availN_soil-resistN_soil-unavailN_soil
                result = np.round(sum_totalGg(check)/sum_totalGg(manurefert_Ntotal)*100,decimals=3)
            print("Integrity check result: "+str(result)+' %')

    def grazing_para_out(self,output_stat=False,quality_check=False):
        f_urinepatch = f_urine_patch/(f_urine_patch+f_dung_pat)
        f_dungpat = f_dung_pat*(1.0-frac_FYM)/(f_urine_patch+f_dung_pat)
        f_FYM = f_dung_pat*frac_FYM/(f_urine_patch+f_dung_pat)

        sim_urinepatch_area = (xr_to_np(self.pastarea)/Days) * f_urinepatch
        sim_dungpat_area = (xr_to_np(self.pastarea)/Days) * f_dungpat
        sim_FYM_area = (xr_to_np(self.pastarea)/Days) * f_FYM

        grazing_total_N = (self.urea_added[0:Days] + self.avail_N_added[0:Days] + self.resist_N_added[0:Days] + \
                            self.unavail_N_added[0:Days]) * (xr_to_np(self.pastarea)/Days)

        ## FYM; lvl_idx=0
        self.o_NH3flux_FYM = self.o_NH3flux_FYM*sim_FYM_area
        self.o_washoff_FYM = self.o_washoff_FYM*sim_FYM_area
        self.o_nitrif_FYM = self.o_nitrif_FYM*sim_FYM_area
        self.o_NH4leaching_FYM = self.o_NH4leaching_FYM*sim_FYM_area
        self.o_diffaq_FYM = self.o_diffaq_FYM*sim_FYM_area
        self.o_diffgas_FYM = self.o_diffgas_FYM*sim_FYM_area
        self.o_soil_TAN_FYM = self.o_soil_TAN_FYM*sim_FYM_area
        self.o_soil_orgN_FYM = self.o_soil_orgN_FYM*sim_FYM_area
        ## dung; lvl_idx=1
        self.o_NH3flux_dung = self.o_NH3flux_dung*sim_dungpat_area
        self.o_washoff_dung = self.o_washoff_dung*sim_dungpat_area
        self.o_nitrif_dung = self.o_nitrif_dung*sim_dungpat_area
        self.o_NH4leaching_dung = self.o_NH4leaching_dung*sim_dungpat_area
        self.o_diffaq_dung = self.o_diffaq_dung*sim_dungpat_area
        self.o_diffgas_dung = self.o_diffgas_dung*sim_dungpat_area
        self.o_soil_TAN_dung = self.o_soil_TAN_dung*sim_dungpat_area
        self.o_soil_orgN_dung = self.o_soil_orgN_dung*sim_dungpat_area
        ## urine patch; lvl_idx=2
        self.o_NH3flux = self.o_NH3flux*sim_urinepatch_area
        self.o_washoff = self.o_washoff*sim_urinepatch_area
        self.o_nitrif = self.o_nitrif*sim_urinepatch_area
        self.o_NH4leaching = self.o_NH4leaching*sim_urinepatch_area
        self.o_diffaq = self.o_diffaq*sim_urinepatch_area
        self.o_diffgas = self.o_diffgas*sim_urinepatch_area
        self.o_soil_TAN = self.o_soil_TAN*sim_urinepatch_area
        self.o_soil_orgN = self.o_soil_orgN*sim_urinepatch_area

        if output_stat is True:
            print("=================================================")
            print("urine patch NH3 emission ",np.round(np.nansum(self.o_NH3flux)/1e9,decimals=2)," GgN")
            print("urine patch N washoff ",np.round(np.nansum(self.o_washoff)/1e9,decimals=2)," GgN")
            print("urine patch nitrif ",np.round(np.nansum(self.o_nitrif)/1e9,decimals=2)," GgN")
            print("urine patch leaching ",np.round(np.nansum(self.o_NH4leaching)/1e9,decimals=2)," GgN")
            print("urine patch diffaq ",np.round(np.nansum(self.o_diffaq)/1e9,decimals=2)," GgN")
            print("urine patch diffgas ",np.round(np.nansum(self.o_diffgas)/1e9,decimals=2)," GgN")
            print("urine patch TAN to soil ",np.round(np.nansum(self.o_soil_TAN)/1e9,decimals=2)," GgN")
            print("urine patch orgN to soil ",np.round(np.nansum(self.o_soil_orgN)/1e9,decimals=2)," GgN")
            print("=================================================")
            print("dung pat NH3 emission ",np.round(np.nansum(self.o_NH3flux_dung)/1e9,decimals=2)," GgN")
            print("dung pat N washoff ",np.round(np.nansum(self.o_washoff_dung)/1e9,decimals=2)," GgN")
            print("dung pat nitrif ",np.round(np.nansum(self.o_nitrif_dung)/1e9,decimals=2)," GgN")
            print("dung pat leaching ",np.round(np.nansum(self.o_NH4leaching_dung)/1e9,decimals=2)," GgN")
            print("dung pat diffaq ",np.round(np.nansum(self.o_diffaq_dung)/1e9,decimals=2)," GgN")
            print("dung pat TAN to soil ",np.round(np.nansum(self.o_soil_TAN_dung)/1e9,decimals=2)," GgN")
            print("dung pat orgN to soil ",np.round(np.nansum(self.o_soil_orgN_dung)/1e9,decimals=2)," GgN")
            print("=================================================")
            print("urine+dung pat NH3 emission ",np.round(np.nansum(self.o_NH3flux_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat N washoff ",np.round(np.nansum(self.o_washoff_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat nitrif ",np.round(np.nansum(self.o_nitrif_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat leaching ",np.round(np.nansum(self.o_NH4leaching_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat diffaq ",np.round(np.nansum(self.o_diffaq_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat TAN to soil ",np.round(np.nansum(self.o_soil_TAN_FYM)/1e9,decimals=2)," GgN")
            print("urine+dung pat orgN to soil ",np.round(np.nansum(self.o_soil_orgN_FYM)/1e9,decimals=2)," GgN")
            print("=================================================")
            print("Grazing N ",np.round(np.nansum(grazing_total_N)/1e9,decimals=2)," GgN")

    
    def main(self,fert_method,crop_item,chem_fert_type,start_day_idx,end_day_idx,
                manure=None,livestock_name=None,production_system=None,mms_cat=None,phase=None,
                sim_type='base',senstest_var=False,senstest=False,output_stat=False,quality_check=False):
        ##################
        ## chem fert sim
        ##################
        if manure is None:
            self.chem_fert_input(crop=crop_item)
            ## compute only the cells where this fertiliser is applied (see restrict_to_cells)
            ## (the N input arrays are the same for the three fertiliser types)
            if CONFIG_active_cells is True and sim_type == 'base':
                self.restrict_to_cells(np.nansum(self.urea_added,axis=0)>0)
            if sim_type != 'base':
                if senstest_var == "ph":
                    self.sensitivity_test(var="ph",test=senstest)
            self.land_sim(start_day_idx,end_day_idx,chem_fert_type,tech=fert_method,crop=crop_item,
                            sim=sim_type,stvar=senstest_var,st=senstest)
            self.para_out(chem_fert_type,None,output_stat,quality_check)
        else:
            self.manure_fert_input(livestock_name,production_system,mms_cat,phase)
            ## compute only the cells where manure is applied (see restrict_to_cells)
            if CONFIG_active_cells is True and sim_type == 'base':
                manure_N = np.nansum(self.TAN_added+self.UA_added+self.avail_N_added+self.resist_N_added+
                                     self.unavail_N_added,axis=0)
                self.restrict_to_cells(manure_N>0)
            self.land_sim(start_day_idx,end_day_idx,chem_fert_type,tech=fert_method,manure_fert=True,manure_type=manure,
                    crop=None,sim=sim_type,stvar=senstest_var,st=senstest)
            self.para_out("none",manure,output_stat,quality_check)
        self.expand_outputs()


    def grazing_main(self,livestock_name,production_system,start_day_idx,end_day_idx,
                        span_day=grazing_span,sim='base',stvar=False,st=False,stat=False):         
        self.grazing_sim(livestock_name,production_system,start_day_idx,end_day_idx,
                        span_day,sim,stvar,st)
        self.grazing_para_out(output_stat=stat)
        if self.cell_mask is not None:
            nan_flux, nan_soil = self.grazing_nan_cells
            no_nan = np.zeros_like(nan_flux)
            ## the outputs weighted by area in grazing_para_out
            weighted = ("o_NH3flux","o_washoff","o_nitrif","o_NH4leaching","o_diffaq","o_diffgas","o_soil_TAN","o_soil_orgN")
            def nan_cells(name):
                base = name.removesuffix("_FYM").removesuffix("_dung")
                if base not in weighted:
                    return no_nan
                return nan_soil if base.startswith("o_soil_") else nan_flux
            self.expand_outputs(nan_cells=nan_cells)

