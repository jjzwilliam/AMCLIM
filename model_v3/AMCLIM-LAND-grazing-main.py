## AMCLIM v1.1: kept so that existing job scripts keep working; the model is run by amclim_run.py.
## Runs grazing for one livestock: python AMCLIM-LAND-grazing-main.py <livestock>
## (same as: python amclim_run.py grazing --livestock <...>)
import sys
import amclim_run

amclim_run.main(["grazing", "--livestock", sys.argv[1]])
