"""Single-process stand-in for mpi4py, only for testing the main scripts on a test box."""
import numpy as np
class _Comm:
    def Get_size(self): return 1
    def Get_rank(self): return 0
    def Barrier(self): pass
    def Gather(self, send, recv, root=0):
        if recv is not None:
            np.copyto(recv, send)
    def Gatherv(self, send, recv, root=0):
        if recv is not None:
            buf = recv[0] if isinstance(recv, (list, tuple)) else recv
            np.copyto(buf, np.reshape(send, buf.shape))
    def allgather(self, obj): return [obj]
    def bcast(self, obj, root=0): return obj
class MPI:
    COMM_WORLD = _Comm()
