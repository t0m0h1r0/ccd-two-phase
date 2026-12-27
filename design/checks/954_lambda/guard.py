"""Thread pin. pin() before numpy is imported; verify() after. Any doubt stops the process (SystemExit)."""
import os, sys
VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")

def pin():
    early = [m for m in ("numpy", "scipy") if m in sys.modules]
    if early: raise SystemExit(f"STOP(threads): {early} loaded before the thread pin")
    for v in VARS: os.environ[v] = "1"

def blas():
    """[(library file, get function, set function)] of every OpenBLAS mapped into this process."""
    import ctypes
    out = []
    for p in sorted({l.split()[-1] for l in open("/proc/self/maps") if "openblas" in l and "/" in l}):
        lib = ctypes.CDLL(p)
        for pre, suf in (("scipy_", "64_"), ("scipy_", ""), ("", "64_"), ("", "")):
            g = getattr(lib, f"{pre}openblas_get_num_threads{suf}", None)
            if g is not None: out.append((os.path.basename(p), g, getattr(lib, f"{pre}openblas_set_num_threads{suf}"))); break
        else: raise SystemExit(f"STOP(threads): cannot ask {os.path.basename(p)} for its thread number")
    return out

def verify():
    import numpy, scipy.linalg
    a = numpy.eye(300) + 1e-3; scipy.linalg.eigh(a @ a)
    n = {name: int(g()) for name, g, _ in blas()}; tasks = len(os.listdir("/proc/self/task"))
    if not n or any(v != 1 for v in n.values()) or tasks != 1: raise SystemExit(f"STOP(threads): blas {n}, threads of the process {tasks}")
    return dict(blas=n, tasks=tasks)
