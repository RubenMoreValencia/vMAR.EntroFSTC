"""Native EntroFSTC API. Set ENTROFSTC_LIBRARY to shared library."""
import ctypes as C
import os
class Report(C.Structure):
    _fields_=[(n,C.c_double) for n in ("mean","normalized_mean","normalized_final","normalized_min")]
def trajectory(times, rows, library=None):
    lib=C.CDLL(library or os.environ["ENTROFSTC_LIBRARY"])
    n=len(times);m=len(rows[0]) if rows else 0
    if len(rows)!=n or not m or any(len(r)!=m for r in rows): raise ValueError("Forma inválida")
    t=(C.c_double*n)(*times)
    x=(C.c_double*(n*m))(*(v for r in rows for v in r))
    fn=lib.ef_trajectory
    fn.argtypes=[C.POINTER(C.c_double),C.c_size_t,C.POINTER(C.c_double),C.c_size_t,C.c_size_t,C.POINTER(Report)]
    fn.restype=C.c_int
    out=Report();status=fn(t,n,x,n*m,m,C.byref(out))
    if status: raise ValueError(f"EntroFSTC status {status}")
    return {k:getattr(out,k) for k,_ in out._fields_}
def kl(z,q,library=None):
    if len(z)!=len(q): raise ValueError("Longitudes distintas")
    lib=C.CDLL(library or os.environ["ENTROFSTC_LIBRARY"])
    n=len(z);a=(C.c_double*n)(*z);b=(C.c_double*n)(*q)
    fn=lib.ef_kl;fn.argtypes=[C.POINTER(C.c_double),C.POINTER(C.c_double),C.c_size_t,C.POINTER(C.c_double)]
    fn.restype=C.c_int
    out=C.c_double();status=fn(a,b,n,C.byref(out))
    if status not in (0,4): raise ValueError(f"EntroFSTC status {status}")
    return out.value
