## AMCLIM v1.1: kept so that existing job scripts keep working; the model is run by amclim_run.py.
## Runs chemical fertiliser for one crop: python AMCLIM-LAND-chemfert-main.py <crop>
## (same as: python amclim_run.py chemfert --crops <...>)
import sys
import amclim_run

amclim_run.main(["chemfert", "--crops", sys.argv[1]])
