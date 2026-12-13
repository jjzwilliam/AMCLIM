"""AMCLIM run script (v1.1): one entry point for all modules.

    python amclim_run.py chemfert --crops wheat [rice ...] [--ferts ammonium urea] [--methods surf disk injection]
    python amclim_run.py manure   --livestock DAIRY_CATTLE [--methods surf]
    python amclim_run.py grazing  --livestock BEEF_CATTLE [--prodsysts grassland mixed]
    python amclim_run.py housing  --livestock PIG1

chemfert, manure and grazing run with MPI (mpirun/srun -n <ranks> python amclim_run.py ...), split by
latitude bands as before; housing (HOUSING and MMS) runs in one process. Year, machine, paths and the
urease switch come from CONFIG/config.py and the AMCLIM_* environment variables. Output file names and
contents are the same as from the old main scripts (AMCLIM-*-main.py), which now call this script.
"""
import argparse
import sys
import time

import numpy as np

import CONFIG.config as CONFIG
import MODULES.MONITOR as MONITOR

TECHS = {"surf": "broadcasting-surf", "disk": "incorporating-disk", "injection": "deep injection"}

## livestock keys with a production system index (PIG1-3, POULTRY1-3); other keys use the first system
def livestock_prodsyst(key):
    for name in ("PIG", "POULTRY"):
        if key.startswith(name) and key[len(name):].isdigit():
            idx = int(key[len(name):]) - 1
            return name, idx
    return key, None


def _mpi():
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    MONITOR.set_rank(comm.Get_rank())
    return comm


## the latitude rows (first, last+1) of this rank; balanced by the active map when it is given and the
## CONFIG switches allow it (MODULES/BANDS.py)
def _rank_rows(comm, active=None):
    from MODULES.BANDS import rank_bands
    bands = rank_bands(comm.Get_size(), active)
    if comm.Get_rank() == 0:
        print("Rows of the ranks:", bands)
    return bands[comm.Get_rank()]


def _land_module(band, fert_type, pH_value, grazing=False):
    import MODULES.LAND as LAND
    arr = (2*CONFIG.Days, band, CONFIG.CONFIG_lons)
    kw = dict(fert_type=fert_type, manure_added=np.zeros(arr), urea_added=np.zeros(arr), UA_added=np.zeros(arr),
              avail_N_added=np.zeros(arr), resist_N_added=np.zeros(arr), unavail_N_added=np.zeros(arr),
              TAN_added=np.zeros(arr), NO3_added=np.zeros(arr), water_added=np.zeros(arr), pH_value=pH_value)
    if grazing:
        kw["grazing"] = True
    return kw


## the 11 daily N pathways written by the chemical-fertiliser and manure runs
def land_pathway_fields(sim, source):
    from MODULES.OUTPUT import OutputField as F
    return [
        F("NH3emiss", sim.o_NH3flux, long_name='NH3 emission from '+source+' application'),
        F("TANwashoff", sim.o_washoff, long_name='TAN washoff from '+source+' application'),
        F("TANleaching", sim.o_NH4leaching, long_name='TAN leaching from '+source+' application'),
        F("TANdiffaq", sim.o_diffaq, long_name='TAN diffusion to deep soil from '+source+' application'),
        F("NH3diffgas", sim.o_diffgas, long_name='NH3 diffusion to deep soil from '+source+' application'),
        F("NH4nitrif", sim.o_nitrif, long_name='Nitrification'),
        F("NH4uptake", sim.o_ammNuptake, long_name='Uptake of NH4+ by crops'),
        F("NO3uptake", sim.o_nitNuptake, long_name='Uptake of NO3- by crops'),
        F("NO3washoff", sim.o_NO3washoff, long_name='Nitrate washoff from '+source+' application'),
        F("NO3leaching", sim.o_NO3leaching, long_name='Nitrate leaching from '+source+' application'),
        F("NO3diff", sim.o_NO3diff, long_name='Nitrate diffusion to deep soil from '+source+' application'),
    ]


def run_chemfert(crops, ferts, methods):
    import MODULES.LAND as LAND
    from MODULES.OUTPUT import OutputField, write_output
    comm = _mpi()
    sim = 'urease' if CONFIG.CONFIG_urease else 'base'
    start = time.time()
    print("Year of study:", CONFIG.sim_year)
    for fert in ferts:
        for crop in crops:
            rows = _rank_rows(comm, LAND.chemfert_active_map(crop))
            band = rows[1]-rows[0]
            for tech in methods:
                MONITOR.start_case(" ".join([crop, fert, tech]))
                model = LAND.LAND_module(prank=comm.Get_rank(), psize=band, rows=rows,
                                         **_land_module(band, 'mineral', 7.0))
                model.main(tech, crop, fert, 0, CONFIG.Days*2, sim_type='base', output_stat=True, quality_check=True)
                print("=======================================================")
                print(crop, "Rank:", comm.Get_rank(), "sim time:", np.round((time.time()-start)/60, decimals=2), "mins")
                fields = land_pathway_fields(model, 'fertilizer')
                if model.urease_on:
                    fields.append(OutputField("ureaseM", model.o_ureaseM, unit='1',
                                              long_name='Urease factor M (daily mean, 0-2 cm soil layer)'))
                write_output(comm, fields,
                             sim+'.'+str(crop)+'.'+str(fert)+'.'+str(tech)+'.'+str(CONFIG.sim_year)+'.nc',
                             attrs=dict(description="AMCLIM-Land_chem_fert: N pathways of chemical fertilizer application in "+str(CONFIG.sim_year),
                                        info=TECHS[tech]+" of "+fert+" for: "+str(crop),
                                        urease_scheme="on" if CONFIG.CONFIG_urease else "off"))
                MONITOR.end_case(comm)
    print(np.round((time.time()-start)/60, decimals=1), ' mins')


## storage categories whose manure is spread, by livestock
def manure_mms_cats(livestock):
    if livestock in ("BUFFALO_BEEF", "BUFFALO_DAIRY"):
        return {"liquid": ["MMS_indoor", "MMS_open"], "solid": ["MMS_indoor"]}
    return {"liquid": ["MMS_indoor", "MMS_open", "MMS_cover"], "solid": ["MMS_indoor"]}


def run_manure(livestock_key, methods):
    import MODULES.LAND as LAND
    from MODULES.OUTPUT import write_output
    livestock, idx = livestock_prodsyst(livestock_key)
    prodsyst = CONFIG.CONFIG_livestock_prodsyst_Nappland_lict[livestock][idx or 0]
    print(livestock, prodsyst)
    manure_types = {"liquid": "slurry", "solid": "solid manure"}
    comm = _mpi()
    start = time.time()
    print("Year of study:", CONFIG.sim_year)
    comm.Barrier()
    mmscats = manure_mms_cats(livestock)
    ## keep the met values of every cell that gets manure from any storage category, so that the
    ## categories read the met files once (LAND.MetCache)
    LAND.set_met_cache_cells(np.any([LAND.manure_active_map(livestock, prodsyst, mmscat, phase)
                                     for phase in ["liquid", "solid"] for mmscat in mmscats[phase]], axis=0))
    for phase in ["liquid", "solid"]:
        for mmscat in mmscats[phase]:
            rows = _rank_rows(comm, LAND.manure_active_map(livestock, prodsyst, mmscat, phase))
            band = rows[1]-rows[0]
            for tech in methods:
                MONITOR.start_case(" ".join([livestock, prodsyst, mmscat, phase, tech]))
                model = LAND.LAND_module(prank=comm.Get_rank(), psize=band, rows=rows,
                                         **_land_module(band, 'manure', LAND.pH_info[livestock]))
                model.main(tech, None, None, 0, 2*CONFIG.Days, manure_types[phase], livestock, prodsyst,
                           mmscat, phase, sim_type='base', output_stat=True, quality_check=True)
                print("Rank:", comm.Get_rank(), "sim time:", np.round((time.time()-start)/60, decimals=2), "mins")
                comm.Barrier()
                write_output(comm, land_pathway_fields(model, 'manure'),
                             'base.'+str(prodsyst)+'.'+str(livestock)+'.'+str(mmscat)+'.'+str(phase)+'.'+str(tech)+'.'+str(CONFIG.sim_year)+'.nc',
                             attrs=dict(description="AMCLIM-Land_manure_fert: N pathways of manure fertilizer application in "+str(CONFIG.sim_year)))
                comm.Barrier()
                MONITOR.end_case(comm)
    LAND.set_met_cache_cells(None)
    print(np.round((time.time()-start)/60, decimals=1), ' mins')


def run_grazing(livestock, prodsysts):
    import MODULES.LAND as LAND
    from MODULES.OUTPUT import OutputField as F, write_output
    comm = _mpi()
    start = time.time()
    print("Year of study:", CONFIG.sim_year)
    comm.Barrier()
    for prodsyst in prodsysts:
        print(prodsyst)
        MONITOR.start_case(livestock+" "+prodsyst+" grazing")
        rows = _rank_rows(comm, LAND.grazing_active_map(livestock, prodsyst))
        band = rows[1]-rows[0]
        model = LAND.LAND_module(prank=comm.Get_rank(), psize=band, rows=rows,
                                 **_land_module(band, 'manure', 7.0, grazing=True))
        model.grazing_main(livestock_name=livestock, production_system=prodsyst,
                           start_day_idx=0, end_day_idx=CONFIG.Days, stat=True)
        comm.Barrier()
        print(livestock, prodsyst, "sim time:", np.round((time.time()-start)/60, decimals=2), "mins")
        fields = []
        for tag, sfx, gas in (("urinepatch", "", True), ("dungpat", "_dung", False), ("mixed", "_FYM", False)):
            fields += [F("NH3emiss_"+tag, getattr(model, "o_NH3flux"+sfx), long_name='NH3 emission from fertilizer application'),
                       F("TANwashoff_"+tag, getattr(model, "o_washoff"+sfx), long_name='TAN washoff from fertilizer application'),
                       F("NH4nitrif_"+tag, getattr(model, "o_nitrif"+sfx), long_name='Nitrification'),
                       F("TANleaching_"+tag, getattr(model, "o_NH4leaching"+sfx), long_name='TAN leaching from fertilizer application'),
                       F("TANdiffaq_"+tag, getattr(model, "o_diffaq"+sfx), long_name='TAN diffusion to deep soil from fertilizer application')]
            if gas:
                fields.append(F("NH3diffgas_"+tag, getattr(model, "o_diffgas"+sfx),
                                long_name='NH3 diffusion to deep soil from fertilizer application'))
            fields += [F("TANtosoil_"+tag, getattr(model, "o_soil_TAN"+sfx), long_name='TAN incorporated in soil'),
                       F("orgNtosoil_"+tag, getattr(model, "o_soil_orgN"+sfx), long_name='OrgN incorporated in soil')]
        write_output(comm, fields, 'base.'+str(prodsyst)+'.'+str(livestock)+'.grazing.'+str(CONFIG.sim_year)+'.nc',
                     attrs=dict(description="AMCLIM-Land_grazing: N pathways in "+str(CONFIG.sim_year)),
                     nan_to_num=True)
        comm.Barrier()
        MONITOR.end_case(comm)
    print(np.round((time.time()-start)/60, decimals=1), ' mins')


## HOUSING and MMS: which house each livestock key uses and which storage categories follow it
HOUSING_CASES = {
    ## key: (livestock, production system (name or index), house, liquid storage categories)
    "BEEF_CATTLE": ("BEEF_CATTLE", "mixed", "barn", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "BUFFALO_BEEF": ("BUFFALO_BEEF", "mixed", "barn", ["MMS_indoor", "MMS_open"]),
    "DAIRY_CATTLE": ("DAIRY_CATTLE", "mixed", "barn", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "BUFFALO_DAIRY": ("BUFFALO_DAIRY", "mixed", "barn", ["MMS_indoor", "MMS_open"]),
    "OTHER_CATTLE": ("OTHER_CATTLE", "mixed", "barn", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "FEEDLOT_CATTLE": ("FEEDLOT_CATTLE", "feedlot", "barn", ["MMS_indoor", "MMS_open", "MMS_cover"]),
    "SHEEP": ("SHEEP", "mixed", "barn", ["MMS_indoor", "MMS_open", "MMS_cover"]),
    "GOAT": ("GOAT", "mixed", "barn", ["MMS_indoor", "MMS_open", "MMS_cover"]),
    "PIG1": ("PIG", 0, "slat-pit_house", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "PIG2": ("PIG", 1, "barn", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "PIG3": ("PIG", 2, "barn", ["MMS_indoor", "MMS_open", "MMS_cover", "MMS_lagoon"]),
    "POULTRY1": ("POULTRY", 0, "poultry_house", ["MMS_indoor", "MMS_open", "MMS_cover"]),
    "POULTRY2": ("POULTRY", 1, "poultry_house", ["MMS_indoor", "MMS_open", "MMS_cover"]),
    "POULTRY3": ("POULTRY", 2, "poultry_house_backyard", None),
}


def _mms(MMS, livestock, prodsyst_idx, mmscat, phase, house, poultry):
    zeros = np.zeros(CONFIG.CONFIG_mtrx)
    return MMS.MMS_module(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx,
                          mms_cat=mmscat, phase=phase, manure_added=house.manure_pool_to_storage,
                          urea_added=zeros if poultry else house.urea_pool_to_storage,
                          UA_added=house.UA_pool_to_storage if poultry else zeros,
                          avail_N_added=house.avail_N_pool_to_storage,
                          resist_N_added=house.resist_N_pool_to_storage,
                          unavail_N_added=house.unavail_N_pool_to_storage,
                          TAN_added=house.TAN_pool_to_storage,
                          water_added=house.Total_water_pool_to_storage, area_housing=house.floor_area)


def run_housing(key):
    import MODULES.HOUSING as HOUSING
    import MODULES.MMS as MMS
    print("Year of study:", CONFIG.sim_year)
    print(key)
    livestock, prodsyst, house_type, liquid_cats = HOUSING_CASES[key]
    if isinstance(prodsyst, str):
        prodsyst_idx = CONFIG.CONFIG_production_system_dict[livestock].index(prodsyst)
    else:
        prodsyst_idx = prodsyst
    poultry = (livestock == "POULTRY")
    two_years = CONFIG.Days*2
    print("=============================================")
    if house_type == "barn":
        MONITOR.start_case(key+" housing barn")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type="barn")
        house.barn_sim_main(housing_type="barn", start_idx=0, end_idx=CONFIG.Days,
                            cleaning_frequency=HOUSING.cleaning_freq["barn"], ncfile_o=True)
    elif house_type == "slat-pit_house":
        ## in-situ storage in the pit first, its manure stored outside (solid), then the house with slurry removal
        MONITOR.start_case(key+" housing slat-pit_house_insitu")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type=house_type)
        house.slat_pit_sim_main(housing_type=house_type, start_idx=0, end_idx=two_years,
                                cleaning_frequency=HOUSING.cleaning_freq["slat-pit_house_insitu"], ncfile_o=True)
        print("=============================================")
        MONITOR.start_case(key+" MMS_open solid (from house)")
        mms = _mms(MMS, livestock, prodsyst_idx, "MMS_open", "solid", house, poultry)
        mms.MMS_sim_main(mms_cat="MMS_open", phase="solid", start_day_idx=0, end_day_idx=two_years, from_insitu=True, stat=True)
        print("=============================================")
        MONITOR.start_case(key+" housing slat-pit_house")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type=house_type)
        house.slat_pit_sim_main(housing_type=house_type, start_idx=0, end_idx=two_years,
                                cleaning_frequency=HOUSING.cleaning_freq["slat-pit_house"], ncfile_o=True)
    elif house_type == "poultry_house":
        ## house with litter first, its manure stored outside (solid), then the house without litter
        MONITOR.start_case(key+" housing poultry_house_with_litter")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type="poultry_house")
        house.poultry_house_sim_main(housing_type="poultry_house", start_idx=0, end_idx=two_years,
                                     cleaning_frequency=HOUSING.cleaning_freq["poultry_house_with_litter"], litter=True)
        print("=============================================")
        MONITOR.start_case(key+" MMS_open solid (from house)")
        mms = _mms(MMS, livestock, prodsyst_idx, "MMS_open", "solid", house, poultry)
        mms.MMS_sim_main(mms_cat="MMS_open", phase="solid", start_day_idx=0, end_day_idx=two_years, from_insitu=True, stat=True)
        print("=============================================")
        MONITOR.start_case(key+" housing poultry_house")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type="poultry_house")
        house.poultry_house_sim_main(housing_type="poultry_house", start_idx=0, end_idx=two_years,
                                     cleaning_frequency=HOUSING.cleaning_freq["poultry_house"], litter=False)
    elif house_type == "poultry_house_backyard":
        ## backyard poultry: house without litter; manure stored outside (solid) only. from_insitu=True is
        ## not truly in-situ but sets the area of the field on which the manure is applied
        MONITOR.start_case(key+" housing poultry_house")
        house = HOUSING.HOUSING_MODULE(livestock_name=livestock, production_system_lvl_idx=prodsyst_idx, housing_type="poultry_house")
        house.poultry_house_sim_main(housing_type="poultry_house", start_idx=0, end_idx=two_years,
                                     cleaning_frequency=HOUSING.cleaning_freq["poultry_house"], litter=False)
        print("=============================================")
        MONITOR.start_case(key+" MMS_open solid (from house)")
        mms = _mms(MMS, livestock, prodsyst_idx, "MMS_open", "solid", house, poultry)
        mms.MMS_sim_main(mms_cat="MMS_open", phase="solid", start_day_idx=0, end_day_idx=two_years, from_insitu=True, stat=True)
        mms.output_MMS_pathway(output_stat=True)
        MONITOR.end_case()
        return
    print("=============================================")
    for phase in ["liquid", "solid"]:
        mmscats = liquid_cats if phase == "liquid" else ["MMS_indoor", "MMS_open"]
        for mmscat in mmscats:
            MONITOR.start_case(key+" "+mmscat+" "+phase)
            mms = _mms(MMS, livestock, prodsyst_idx, mmscat, phase, house, poultry)
            mms.MMS_sim_main(mms_cat=mmscat, phase=phase, start_day_idx=0, end_day_idx=two_years, stat=True)
            if phase == "solid" and mmscat == "MMS_open":
                mms.output_MMS_pathway(output_stat=True)
            print("=============================================")
    MONITOR.end_case()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="module", required=True)
    p = sub.add_parser("chemfert", help="chemical fertiliser (LAND, MPI)")
    p.add_argument("--crops", nargs="+", required=True)
    p.add_argument("--ferts", nargs="+", default=["ammonium", "urea"], choices=["ammonium", "urea", "nitrate"])
    p.add_argument("--methods", nargs="+", default=["surf", "disk", "injection"], choices=list(TECHS))
    p = sub.add_parser("manure", help="manure spreading (LAND, MPI); needs the MMS outputs of the livestock")
    p.add_argument("--livestock", required=True)
    p.add_argument("--methods", nargs="+", default=["surf"], choices=list(TECHS))
    p = sub.add_parser("grazing", help="grazing (LAND, MPI)")
    p.add_argument("--livestock", required=True)
    p.add_argument("--prodsysts", nargs="+", default=["grassland", "mixed"])
    p = sub.add_parser("housing", help="housing and manure storage (HOUSING, MMS; one process)")
    p.add_argument("--livestock", required=True, choices=list(HOUSING_CASES))
    args = ap.parse_args(argv)
    nranks = 1
    if args.module != "housing":
        nranks = _mpi().Get_size()
    MONITOR.job_start(args.module, nranks)
    if args.module == "chemfert":
        run_chemfert(args.crops, args.ferts, args.methods)
    elif args.module == "manure":
        run_manure(args.livestock, args.methods)
    elif args.module == "grazing":
        run_grazing(args.livestock, args.prodsysts)
    elif args.module == "housing":
        run_housing(args.livestock)


if __name__ == "__main__":
    main()
