####################################
## AMCLIM MPI bands (v1.1): which latitude rows of the grid each rank simulates
####################################
## Each rank simulates one contiguous band of rows; OUTPUT.write_output gathers the bands in rank order.
## Cells are independent, so the split does not change results, only how long the slowest rank takes.
import numpy as np

import CONFIG.config as CONFIG

## Work of one row, besides its active cells: reading and filling the met data of the whole row, as a
## fraction of the row's cells (a rough figure; it only shifts the band edges a little).
ROW_COST = 0.05


## equal bands of nlat//nranks rows; the last rank also takes the rows left over
def even_bands(nlat,nranks):
    psize = nlat//nranks
    assert psize >= 1, "more ranks ({}) than rows ({})".format(nranks,nlat)
    edges = [rank*psize for rank in range(nranks)]+[nlat]
    return [(edges[rr],edges[rr+1]) for rr in range(nranks)]


## contiguous bands with about the same work each, from active[lat,lon] (True where N is applied);
## every band has at least one row
def balanced_bands(active,nranks,row_cost=ROW_COST):
    active = np.asarray(active,dtype=bool)
    nlat,nlon = active.shape
    assert nranks <= nlat, "more ranks ({}) than rows ({})".format(nranks,nlat)
    work = active.sum(axis=1)+row_cost*nlon
    cum = np.concatenate([[0.0],np.cumsum(work)])
    edges = [0]
    for rr in range(1,nranks):
        target = cum[-1]*rr/nranks
        edge = int(np.searchsorted(cum,target))
        if edge > 0 and abs(cum[edge-1]-target) <= abs(cum[edge]-target):
            edge -= 1
        ## at least one row for this band and for each band after it
        edge = min(max(edge,edges[-1]+1),nlat-(nranks-rr))
        edges.append(edge)
    edges.append(nlat)
    return [(edges[rr],edges[rr+1]) for rr in range(nranks)]


## the bands of all ranks: balanced by active cells when CONFIG_balance_bands and CONFIG_active_cells
## are on and the active map is given, equal otherwise
def rank_bands(nranks,active=None):
    nlat = CONFIG.CONFIG_lats
    if active is not None and CONFIG.CONFIG_balance_bands and CONFIG.CONFIG_active_cells:
        return balanced_bands(active,nranks)
    return even_bands(nlat,nranks)
