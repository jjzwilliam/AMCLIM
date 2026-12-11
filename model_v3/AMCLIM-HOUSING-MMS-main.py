## AMCLIM v1.1: kept so that existing job scripts keep working; the model is run by amclim_run.py.
## Runs housing and storage for one livestock key: python AMCLIM-HOUSING-MMS-main.py <livestock>
## (same as: python amclim_run.py housing --livestock <...>)
import sys
import amclim_run

amclim_run.main(["housing", "--livestock", sys.argv[1]])
