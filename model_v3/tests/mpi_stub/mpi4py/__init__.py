"""Single-process stand-in for mpi4py, only for testing the main scripts on a test box."""
import numpy as np
class _Comm:
    def Get_size(self): return 1
    def Get_rank(self): return 0
    def Barrier(self): pass
    def Gather(self, send, recv, root=0):
        if recv is not None:
            np.copyto(recv, send)
class MPI:
    COMM_WORLD = _Comm()
