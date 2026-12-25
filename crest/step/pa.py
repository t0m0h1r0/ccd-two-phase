"""Pillar A (user's decision #145 8058785632; form T_e, D1 8058951544 and 8058990509, C 8058968308): two constraints on the total momentum, laid over the present step. Load last:  import fastA (or r3t), then the stop lines if used, then  import pa; pa.install()
After the end projection, the field y1 is read at two sets of points: '-' = the points of the step (old weights, carried positions) and '+' = the points of the NEXT step, G.points(c1). d = l+ - l- is the total momentum lost at the seam; one small constant velocity a = d/M+ is taken off everywhere: y1c = y1 - a_x E_x - a_z E_z. Nothing else of the step is touched: every column made inside the step (E_step, o_n, o_dev, q_end, ...) is made from y1 BEFORE the correction.
PA=0 (default)  the present step: install() replaces nothing.      PA=rec  the quantities are recorded, y1 is not changed.      PA=1  the correction is made.
PAINJ=k,kx,kz   control: in step k (from 1) k_x E_x + k_z E_z is added between the two readings.
Dense builds only (fastA, r3t as it is). Not for the sparse build of #757: two changes are not mixed in one comparison."""
import os, numpy as np, scipy.linalg as sl
MODE = os.environ.get("PA", "0"); INJ = os.environ.get("PAINJ", ""); HEAD = dict(PA=MODE, PAINJ=INJ, PA_note="columns made inside the step are of the field before the correction"); PH = ("L", "H"); LINE = 1e-12
def ell(rho, w, V): return np.array([sum(rho[p]*float(w[p] @ V[p][j*len(w[p]):(j + 1)*len(w[p])]) for p in PH) for j in (0, 1)])
def mass(rho, w): return {p: rho[p]*float(w[p].sum()) for p in PH}
def constants(G, q, B1, H1, Z1, n):
    """coefficients of the constant fields (1,0), (0,1) in the constrained space: the end projection (same matrix H1, same points) of the constants. The formula of r3g.solve is written out, so that the records of the step (REC, RESID, stop lines) are not touched."""
    d = 1/np.sqrt(np.diag(H1)); lu = sl.lu_factor(d[:, None]*H1*d[None, :]); o = []
    for j in (0, 1):
        t = {p: np.r_[np.full(len(q.w[p])//2, 1. - j), np.full(len(q.w[p])//2, float(j))] for p in PH}; y = np.zeros(n)
        for _ in range(5): y = y + Z1 @ (d*sl.lu_solve(lu, d*(Z1.T @ q.load(B1, {p: t[p] - B1[p] @ y for p in PH}))))
        o.append(y)
    return np.stack(o, 1)
def correct(G, rho, S1, Z1, H1, q, XZ, new, y1, mode, inj=None):
    """q: points object of the step (p, w); XZ: carried positions per phase; new: points of the next step {phase: (x, z, w)}; returns the field to hand on and the record."""
    wm = {p: q.p[p][2] for p in PH}; wp = {p: new[p][2] for p in PH}; bad = [0., 0.]; Bm, Bp = {}, {}
    for p in PH:
        Bm[p], b = G.bmat(S1, p, *XZ[p]); bad[0] += float(wm[p][b].sum()); Bp[p], b = G.bmat(S1, p, *new[p][:2]); bad[1] += float(wp[p][b].sum())
    E = constants(G, q, Bm, H1, Z1, S1.ndof); one = lambda p, w, B: float(max(np.abs((B[p] @ E[:, j]).reshape(2, -1) - np.eye(2)[j][:, None]).max() for j in (0, 1)))
    const = max(max(one(p, wm, Bm), one(p, wp, Bp)) for p in PH); mm, mp = mass(rho, wm), mass(rho, wp); Mm, Mp = sum(mm.values()), sum(mp.values())
    sq = lambda w, V: sum(rho[p]*float(np.tile(w[p], 2) @ V[p]**2) for p in PH); Vm = {p: Bm[p] @ y1 for p in PH}; lm = ell(rho, wm, Vm); y = y1 if inj is None else y1 + E @ np.asarray(inj, float)
    Vp = {p: Bp[p] @ y for p in PH}; lp = ell(rho, wp, Vp); d = lp - lm; a = d/Mp; fix = mode == "1" and const <= LINE; yc = y - E @ a if fix else y; Vc = {p: Bp[p] @ yc for p in PH} if fix else Vp; lc = ell(rho, wp, Vc); e = [sq(wm, Vm)/2, sq(wp, Vp)/2, sq(wp, Vc)/2]
    out = ["K1"]*(abs(Mp/Mm - 1) > LINE) + ["K2"]*(const > LINE) + ["momentum"]*(mode == "1" and not np.abs(lc - lm).max() <= LINE*Mp*np.sqrt(2*e[0]/Mm)) + ["bad"]*(max(bad) > 0)
    return yc, dict(pa_lm=lm.tolist(), pa_lp=lp.tolist(), pa_d=d.tolist(), pa_a=a.tolist(), pa_lp1=lc.tolist(), pa_M=[Mm, Mp, *(m[p] for m in (mm, mp) for p in PH)], pa_const=const, pa_f2=[2*e[0] - float(lm @ (lm/Mm)), 2*e[1] - float(lp @ (lp/Mp))], pa_E=e, pa_bad=bad, pa_done=bool(fix), pa_out=out)
def impulse(G, rho, Pm, load, st, tau):
    """momentum given to the constant fields in the stage equation of one step (definition: E, qa/685-pillar-a cf664488): pa_I = tau E^T load (load = FORCE(Pm, mid time): body force and the load on the interface, with the signs of the stage equation), pa_Ist = 2 E^T st (surface tension of the scheme: a closed curve, round-off). E = the constants in the stage space, from the space's own points (a constant is the same coefficients whatever the inner product)."""
    S, Z = Pm["S"], Pm["Z"]; q = G.Pts.__new__(G.Pts); q.p = {p: S.pts[p][:3] for p in PH}; q.w = {p: np.tile(q.p[p][2], 2) for p in PH}; q.bad = 0.; B = {p: G.bmat(S, p, *q.p[p][:2])[0] for p in PH}
    E = constants(G, q, B, Z.T @ q.gram(B).toarray() @ Z, Z, S.ndof); c = float(max(np.abs((B[p] @ E[:, j]).reshape(2, -1) - np.eye(2)[j][:, None]).max() for p in PH for j in (0, 1))); return dict(pa_I=(tau*(E.T @ load)).tolist(), pa_Ist=(2*(E.T @ st)).tolist(), pa_const_m=c)
def install(mode=None, inj=None):
    """replace T3.step (the outermost one) by step + correction. With PA=0 nothing is replaced and nothing is computed."""
    mode = MODE if mode is None else mode
    if mode not in ("0", "rec", "1"): raise ValueError(f"PA = {mode!r}: one of 0, rec, 1")
    s = INJ if inj is None else inj; J = [float(v) for v in s.split(",")] if s else None
    if mode == "0":
        if J: raise ValueError("PAINJ needs PA=rec or PA=1")
        return
    import r3t as T; T3, G = T.T3, T.G; inner, solve, points = T3.step, G.solve, G.points; last, memo, calls, loads = {}, {}, [], []
    if getattr(inner, "pa", None): raise RuntimeError("pa is already installed")
    def solve_(Gm, Z, *a, **k): last.update(H=Gm, Z=Z); calls.append((Z, a[0])); return solve(Gm, Z, *a, **k)
    def points_(c, shifts, *a):      # the points of the next step are made here once and handed to it: same arguments, same arrays
        key = (np.asarray(c).tobytes(), repr(shifts), a)
        if memo.get("key") != key: memo.update(key=key, p=points(c, shifts, *a))
        return memo["p"]
    def step(P0, y0, A0, tn):
        old = points_(P0["c"], [(0, 0)], T3.NGQ); f0 = T3.FORCE; calls.clear(); loads.clear(); T3.FORCE = f0 and (lambda Pm, t: (loads.append((Pm, f0(Pm, t))), loads[-1][1])[1])      # the load is noted as the step asks for it
        try: P1, y1, inf = inner(P0, y0, A0, tn)
        finally: T3.FORCE = f0
        H1 = last["H"]
        if last["Z"] is not P1["Z"] or not isinstance(H1, np.ndarray): raise RuntimeError("the last solve of the step is not the dense end projection")
        q = G.Pts.__new__(G.Pts); q.p = old; q.w = {p: np.tile(old[p][2], 2) for p in old}; q.bad = 0.; k = round(tn/T.D.TAU) + 1
        y, rec = correct(G, T3.rho, P1["S"], P1["Z"], H1, q, T3.CARRIED, points_(P1["c"], [(0, 0)], T3.NGQ), y1, mode, J[1:] if J and k == int(J[0]) else None); inf.update(rec)
        if loads:
            Pm, load = loads[0]; res = [r for Z, r in calls if Z is Pm["Z"]]; o = np.zeros(Pm["S"].ndof); st = res[1](o) - res[0](o) if len(res) > 1 else o      # the two residuals of the stage differ by the surface tension term only
            inf.update(impulse(G, T3.rho, Pm, load, st, T3.TAU))
        calls.clear(); loads.clear(); last.clear(); return P1, y, inf
    step.pa = mode; G.solve, G.points, T3.step = solve_, points_, step
