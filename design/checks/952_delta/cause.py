"""#952: is delta of the first synthetic field at the rounding floor because its point velocity is small? Only the field's own size and ratios are printed.
python -B -I cause.py NAME."""
import os, sys, shutil, tempfile, importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("split952", os.path.join(os.path.dirname(os.path.abspath(__file__)), "split.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
S.limit(); N = 36; d = tempfile.mkdtemp(prefix="t952_")
try:
    q, _ = S.load_quad(N, d, d); old, new = d + "/old", d + "/new"; os.mkdir(old); os.mkdir(new); S.synthetic(q, N, old)
    G, RM, g = q["G"], q["RM"], q["g"]; rms = []
    for name, key, c in (("s_000.npz", "y1", "c1"), ("st_001.npz", "ym", "cm"), ("s_001.npz", "y1", "c1")):
        z = dict(np.load(old + "/" + name)); sp = RM.space(z[c])["S"]; r = S.point_rms(G, sp, z[key]); rms.append(r); z[key] = z[key]/r; np.savez(new + "/" + name, **z)
    shutil.copy(old + "/gate.jsonl", new + "/gate.jsonl")
    print("point rms velocity of the first field (y0, ym, y1; 1 is the target): %.1e %.1e %.1e" % tuple(rms))
    eta = []
    for dd in (old, new):
        g["D_"] = dd; q["SEQ"].clear(); _, L = g["one"](1); dv = {p: L["V0"][p] - L["Vm"][p] for p in "LH"}
        a = q["cloads"](q["rule"](L["cp"], 4), L["S0"], L["y0"], L["Sm"], L["ym"])[0] - L["q"].load(L["Bm"], dv); eta.append(q["dual"](L, L["Z"].T @ a))
    print("eta(delta), 4 parts: new / first = %.1e ; first below 1e-13: %s ; new below 1e-13: %s" % (eta[1]/eta[0], eta[0] < 1e-13, eta[1] < 1e-13))
finally:
    shutil.rmtree(d)
