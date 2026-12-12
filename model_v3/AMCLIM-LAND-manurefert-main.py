## AMCLIM v1.1: kept so that existing job scripts keep working; the model is run by amclim_run.py.
## Runs manure spreading for one livestock key: python AMCLIM-LAND-manurefert-main.py <livestock>
## (same as: python amclim_run.py manure --livestock <...>)
import sys
import amclim_run

amclim_run.main(["manure", "--livestock", sys.argv[1]])
