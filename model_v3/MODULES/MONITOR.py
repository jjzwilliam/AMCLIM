####################################
## AMCLIM run monitoring (v1.1): timestamped progress and per-case summaries in the job log
####################################
## Each rank keeps the wall time spent reading the met files (INPUT/input.py MetReader) and writing
## output files, and its peak memory. amclim_run.py starts a case (one crop and method, one storage
## category, ...) with start_case and ends it with end_case, which prints one line on rank 0 with the
## slowest rank's times and the memory of all ranks. sim_env of LAND, HOUSING and MMS calls day(), which
## prints a progress line on rank 0 every CONFIG_progress_days simulated days. Nothing here changes
## the results.
import os
import resource
import sys
import time
from contextlib import contextmanager
from datetime import datetime

import CONFIG.config as CONFIG

_state = dict(rank=0, label="", t0=None, days=0, met=0.0, write=0.0, job_t0=time.time())


def set_rank(rank):
    _state["rank"] = int(rank)


def _stamp():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _mins(sec):
    return "%.1f min" % (sec/60.0)


## peak resident memory of this process so far (GB); ru_maxrss is in kB on Linux
def peak_mem_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0**2


## resident memory of this process now (GB), None where /proc is not available
def mem_gb():
    try:
        with open("/proc/self/statm") as ff:
            return int(ff.read().split()[1])*os.sysconf("SC_PAGE_SIZE")/1024.0**3
    except (OSError, ValueError, IndexError):
        return None


## add the wall time of the block to the "met" or "write" total of the current case
@contextmanager
def timed(kind):
    t0 = time.time()
    try:
        yield
    finally:
        _state[kind] += time.time()-t0


## one write per line, so that lines of other ranks do not break into it
def log(*args):
    sys.stdout.write(" ".join(["["+_stamp()+"]"]+[str(aa) for aa in args])+"\n")
    sys.stdout.flush()


## the settings of the run, once at the start of the job (rank 0)
def job_start(module, nranks=1):
    if _state["rank"] != 0:
        return
    env = {kk: vv for kk, vv in sorted(os.environ.items()) if kk.startswith("AMCLIM_")}
    log("AMCLIM", CONFIG.AMCLIM_VERSION, module, "| year", CONFIG.sim_year, "| ranks", nranks,
        "| host", os.uname().nodename, "| job", os.environ.get("SLURM_JOB_ID", "-"),
        "| array task", os.environ.get("SLURM_ARRAY_TASK_ID", "-"))
    log("settings:", " ".join(kk+"="+vv for kk, vv in env.items()) or "defaults")


## a case still open (one process: housing) is ended first
def start_case(label):
    if _state["t0"] is not None:
        end_case(None)
    _state.update(label=label, t0=time.time(), days=0, met=0.0, write=0.0)
    if _state["rank"] == 0:
        log("start:", label)


## one simulated day of the current case (called by sim_env); a progress line every N days on rank 0
def day(dayidx):
    _state["days"] += 1
    every = CONFIG.CONFIG_progress_days
    if every <= 0 or _state["rank"] != 0 or _state["days"] % every != 0 or _state["t0"] is None:
        return
    el = time.time()-_state["t0"]
    now = mem_gb()
    log(_state["label"], "| day", int(dayidx)+1, "("+str(_state["days"])+" simulated)", "|", _mins(el),
        "| met read", _mins(_state["met"]), "(%d%%)" % (100*_state["met"]/max(el, 1e-9)),
        "| memory", ("%.1f GB" % now) if now is not None else "-", "(peak %.1f GB)" % peak_mem_gb())


## the summary of the current case: the slowest rank's elapsed, met-read and write times, and the
## peak memory of the largest rank and of all ranks together (comm None: one process)
def end_case(comm=None):
    if _state["t0"] is None:
        return
    mine = (time.time()-_state["t0"], _state["met"], _state["write"], peak_mem_gb())
    allr = comm.allgather(mine) if comm is not None else [mine]
    if _state["rank"] == 0:
        el = max(rr[0] for rr in allr)
        slow = max(range(len(allr)), key=lambda ii: allr[ii][1])
        compute = max(rr[0]-rr[1]-rr[2] for rr in allr)
        log("done:", _state["label"], "|", _mins(el),
            "| met read", _mins(allr[slow][1]), "(max, rank "+str(slow)+")",
            "| write", _mins(max(rr[2] for rr in allr)),
            "| compute+wait", _mins(compute), "(max)",
            "| peak memory %.1f GB (max rank), %.1f GB (all ranks)" % (max(rr[3] for rr in allr),
                                                                         sum(rr[3] for rr in allr)),
            "| job", _mins(time.time()-_state["job_t0"]))
    _state["t0"] = None


## ds.to_netcdf(*args, **kw), with its time added to the "write" total
def to_netcdf(ds, *args, **kw):
    with timed("write"):
        return ds.to_netcdf(*args, **kw)


## start_case(label) ... end_case(comm) around a block
@contextmanager
def case(label, comm=None):
    start_case(label)
    yield
    end_case(comm)
