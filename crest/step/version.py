"""Which build of the one step is used. All of them solve the same discrete equations with the same diagnostics at every step; the scheme scripts are not edited, functions are replaced after loading.
  sparse  points in blocks, node matrices and solves sparse (SciPy only): to be chosen by name
  blocks  points in blocks, dense linear algebra (fastB)
  dense   the improved Python of #729 (fastA): the build of the runs   -- the default
  old     the research scripts as they are
CREST_STEP chooses; load(name) overrides. CREST_STOP = tau_h4 (the default: stop lines proportional to tau h^4, stop_lines.py) | fixed (the lines of the runs up to 2026-12-24). One build per process. `python version.py` runs series T from the start (environment: env.sh)."""
import os, sys, types
BUILDS = ("sparse", "blocks", "dense", "old"); DEFAULT = "dense"; STOPS = ("tau_h4", "fixed"); used = None
def _keep_resid():
    """the sparse solve leaves the column `resid` empty (nan); readers use it as a gate at every step. Same definition as r3o2.solve_rec: |d Z^T res(y)|_inf / |d Z^T res(0)|_inf with the dense kernel basis Z (made at every step for the diagnostics anyway) and d = diag(Z^T G Z)^(-1/2)."""
    import numpy as np, r3g as G, r3o2 as D
    inner = G.solve
    def solve(Gm, Z, res, y, n=4):
        y1, h = inner(Gm, Z, res, y, n); Q = Z.dense(); d = 1/np.sqrt(np.einsum("ij,ij->j", Q, Gm.G @ Q)); f = lambda v: float(np.abs(d*(Q.T @ res(v))).max()); D.RESID[-1] = f(y1)/max(f(np.zeros_like(y1)), 1e-300); return y1, h
    G.solve = solve
def load(name=None, stop=None):
    """load the scripts in the chosen build; returns the module r3t."""
    global used
    name = name or os.environ.get("CREST_STEP") or DEFAULT
    stop = stop or os.environ.get("CREST_STOP") or STOPS[0]
    if stop not in STOPS: raise ValueError(f"unknown stop lines {stop!r}: one of {STOPS}")
    if name not in BUILDS: raise ValueError(f"unknown build {name!r}: one of {BUILDS}")
    if used not in (None, name) or (used is None and "r3r_d" in sys.modules): raise RuntimeError(f"build {name!r} asked for, but the scripts are already loaded ({used or 'directly'}): one build per process")
    here = os.path.dirname(os.path.abspath(__file__)); here in sys.path or sys.path.insert(0, here); used = name
    if name == "sparse":
        if os.environ.setdefault("DIAG", "full") != "full": raise ValueError("this entry keeps every diagnostic at every step: DIAG must be 'full' or unset")      # taking fewer diagnostics is a separate decision (#757)
        import saddle_lu; p = types.ModuleType("crest_proto"); p.saddle = saddle_lu; sys.modules["crest_proto"], sys.modules["crest_proto.saddle"] = p, saddle_lu      # the name under which patch_sparse.py asks for its solver
        import a4, r3t; a4.install(); _keep_resid()
    elif name == "blocks": import fastB, r3t
    elif name == "dense": import fastA, r3t
    else: import r3t
    if stop == "tau_h4": import stop_lines; stop_lines.install()
    return sys.modules["r3t"]
if __name__ == "__main__": import version; version.load().D.main()
