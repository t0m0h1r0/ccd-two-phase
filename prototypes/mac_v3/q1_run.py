"""Q1 runner (#640). cwd = research worktree root. Modes:
  --tools-geom            known-answer rows for the window estimators (no flow)
  --geom OUT              static rows (#459 initial fraction + exact circles), no flow
  --flow EST ADV OUT      one drop_run (EST in E1 E2 E3a E3b E4 exact; ADV 1/0)
"""
import json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prototypes.mac_v3 import q1_curvature as Q

ESTS = ("E1", "E2", "E3a", "E3b", "E4")
R0 = 0.2


def grid32(n):
    from prototypes.mac_v3.grid3 import Grid3
    from cases.r0_shear import RHO
    return Grid3(n, True, True, rho=RHO)


def static_row(n, f, est, gf=None):
    gf = gf or grid32(n)
    Q._STATS.update(cells=0, fallback=0, mask=None)
    k = Q.est_kappa(gf, f, 1.0, est)
    m = np.isfinite(k)
    fbm = Q._STATS["mask"] if Q._STATS["mask"] is not None else np.zeros(k.shape, bool)
    e = (k[m] - 1.0 / R0) * R0
    ew = (k[m & ~fbm] - 1.0 / R0) * R0
    Fu, Fv = Q.face_force(gf, f, k, est)
    # face curvature scatter: (kappa_f - 1/R) R on faces with a jump
    sf = []
    for ax, F in ((0, Fu), (1, Fv)):
        ff = f if ax == 0 else f.T
        dc = (ff - np.roll(ff, 1, 0))
        FF = F if ax == 0 else F.T
        mm = dc != 0
        sf.append(FF[mm] * gf.h / dc[mm])
    sf = (np.concatenate(sf) - 1.0 / R0) * R0
    res = [float(abs(F.sum()) / np.abs(F).sum()) for F in (Fu, Fv)]
    return {"n": n, "est": est, "L2": float(np.sqrt(np.mean(e * e))), "Linf": float(np.abs(e).max()),
            "Linf_window": float(np.abs(ew).max()) if ew.size else None, "L2_window": float(np.sqrt(np.mean(ew * ew))) if ew.size else None,
            "cells": int(m.sum()), "fallback": Q._STATS["fallback"], "Sf": float(sf.std()), "force_rel": res}


def floor_probe(n, f, est, rng):
    gf = grid32(n)
    k0 = Q.est_kappa(gf, f, 1.0, est)
    d = 0.0
    for _ in range(3):
        fp = np.where((f > 0) & (f < 1), f * (1 + 2.2e-16 * rng.standard_normal(f.shape)), f)
        d = max(d, float(np.nanmax(np.abs(Q.est_kappa(gf, fp, 1.0, est) - k0))) * R0)
    return d


def tools_geom():
    rows = []
    D1, D2, R = Q.window_ops(1.0 / 32)
    x = (np.arange(-Q.W, Q.W + 1)) / 32
    for a2 in (0.3, 2.0):
        Y = 0.1 + 0.4 * x + a2 * x * x
        ex = 2 * a2 / (1 + 0.16) ** 1.5
        rows.append(("QT1 E3a window on a quadratic: rel err a2=%g" % a2, abs(Q.graph_kappa(Y, (D1, D2, R), "E3a") - ex) / ex, 1e-10))
    rows.append(("QT2 window R: R @ quadratic = 0 on interior rows (rel)", float(np.abs((R @ (x * x))[1:-1]).max() / np.abs(R).max()), 1e-12))
    eps = 1e-6
    Y = eps * np.sin(5 * x + 0.7)   # centre value of Y'' must not vanish (first form sin(5x) had Y''(0) = 0)
    rows.append(("QT3 E4 window -> D1(D1 Y) - R(R Y) at the centre, eps=1e-6 (rel)",
                 abs(Q.graph_kappa(Y, (D1, D2, R), "E4") - (D1 @ (D1 @ Y) - R @ (R @ Y))[Q.W]) / abs((D1 @ (D1 @ Y))[Q.W] + 1e-300), 1e-8))
    import q0_curvature as Z
    for est in ("E1", "E3a", "E3b", "E4"):
        f = Z.circle_fractions(128, R0, 0.5, 0.5)
        r = static_row(128, f, est)
        rows.append(("QT4 exact circle n=128 %s: Linf all; fallback %d/%d" % (est, r["fallback"], r["cells"]), r["Linf"], 0.05))
        if r["Linf_window"] is not None and est != "E1":
            rows.append(("QT4 exact circle n=128 %s: Linf window cells only" % est, r["Linf_window"], 0.05))
    return rows


def geom(out):
    from prototypes.mac_v3.y0 import initial_fraction
    import q0_curvature as Z
    rng = np.random.default_rng(20261218)
    res = {"initial": [], "exact": [], "floor": {}}
    for n0 in (32, 64):          # the line (7877993197) names n = 32 and 64; the first form had 32 only
        f = initial_fraction(n0, "drop")
        for est in ESTS:
            res["initial"].append(static_row(n0, f, est))
    for n in (32, 64, 128):
        offs = rng.random((20, 2)) / n
        for ox, oy in offs:
            f = Z.circle_fractions(n, R0, 0.5 + ox, 0.5 + oy)
            for est in ESTS:
                r = static_row(n, f, est)
                r["off"] = [float(ox), float(oy)]
                res["exact"].append(r)
        f = Z.circle_fractions(n, R0, 0.5 + offs[0][0], 0.5 + offs[0][1])
        res["floor"][str(n)] = {est: floor_probe(n, f, est, rng) for est in ESTS}
    json.dump(res, open(out, "w"), indent=1)


def flow(est, adv, out):
    Q.install()
    from prototypes.mac_v3.stage1 import drop_run
    mode = "exact" if est == "exact" else "q1:" + est
    Q._STATS.update(cells=0, fallback=0)
    rec, _ = drop_run(n=32, curvature=mode, advect=bool(int(adv)))
    keep = {k: rec.get(k) for k in ("status", "blew", "steps", "steps_planned", "dt", "parasitic_all", "parasitic",
                                     "parasitic_t1", "drift_all", "div_max", "seconds", "rho")}
    keep.update(est=est, advect=bool(int(adv)), window_cells=Q._STATS["cells"], window_fallback=Q._STATS["fallback"])
    json.dump(keep, open(out, "w"), indent=1)
    print(json.dumps(keep))


if __name__ == "__main__":
    if sys.argv[1] == "--tools-geom":
        for name, v, line in tools_geom():
            print("%-80s %.4e %s" % (name, v, "ok" if v <= line else "OUT (line %.0e)" % line))
    elif sys.argv[1] == "--geom":
        geom(sys.argv[2])
    else:
        flow(sys.argv[2], sys.argv[3], sys.argv[4])
