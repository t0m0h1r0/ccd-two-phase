"""C's independent reader for the space-order table (qa/685-space 32aa6134), written from the table text only.
  tspace.py measure RUNDIR SHIFT OUT.json   (inside crest/step after `source env.sh theoremA N`; reads s_KKK.npz at T/3, 2T/3, T)
  tspace.py fake pL pH SHIFT OUT.json        (fabricated states: exact field + 100 N^-p w per phase)
  tspace.py read OUT36.json OUT48.json OUT60.json ...   (one or more placements)"""
import sys, json, os, numpy as np
R = .26; C0 = (.5473, .5119); TE = .075; DELTA = 1/16; MSTEP = {36: 54, 48: 96, 60: 150}; TS = [("T/3", 1, 3), ("2T/3", 2, 3), ("T", 1, 1)]
def setup(shift):
    import fastA, r3t as T, r2space as R2
    D, RM, G = T.D, T.RM, T.G
    ctr = np.array(C0) + shift/D.N; D.a = D.a_ = R; D.CTR = ctr; D.T = TE; D.TAU = TE/MSTEP[D.N]
    z0 = ctr[0] + 1j*ctr[1] + R*np.exp(2j*np.pi*np.arange(4096)/4096)
    return D, RM, G, R2, ctr, z0
def dist(x, y, z):
    from scipy.spatial import cKDTree
    tree = cKDTree(np.c_[z.real % 1, z.imag % 1], boxsize=1.0); return tree.query(np.c_[x % 1, y % 1])[0]
def regions(S, N, ph, x, yy, zt):
    d = dist(x, yy, zt); cut = set((int(a), int(b)) for a, b in S.cut); inc = np.array([(int(np.floor(a*N)) % N, int(np.floor(b*N)) % N) in cut for a, b in zip(x, yy)])
    return {"interior": d > DELTA, "near": (d <= DELTA) | inc, "all": np.ones(len(x), bool)}
def norms(data):
    """data: {phase: (w, |e|^2, {region: mask})} -> {"phase|region|norm": value}; 'both' pools the two phases"""
    out = {}
    for reg in ("interior", "near", "all"):
        for who in ("L", "H", "both"):
            phs = ("L", "H") if who == "both" else (who,)
            w = np.concatenate([data[p][0][data[p][2][reg]] for p in phs]); e2 = np.concatenate([data[p][1][data[p][2][reg]] for p in phs])
            if len(w) == 0 or w.sum() == 0: out["%s|%s|L2" % (who, reg)] = out["%s|%s|Linf" % (who, reg)] = None; continue
            out["%s|%s|L2" % (who, reg)] = float(np.sqrt(np.sum(w*e2)/w.sum())); out["%s|%s|Linf" % (who, reg)] = float(np.sqrt(e2.max()))
    return out
def one(D, RM, R2, S, y, t, zt, N):
    data = {}
    for ph in ("L", "H"):
        x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy); a, b = D.uref(x, yy, t); data[ph] = (w, ((u*y[cols]).sum(1) - a)**2 + ((v*y[cols]).sum(1) - b)**2, regions(S, N, ph, x, yy, zt))
    return norms(data), data
def measure(rundir, shift, out):
    D, RM, G, R2, ctr, z0 = setup(shift); N = D.N; res = {"N": N, "shift": shift, "v": {}}
    head = json.loads(open(rundir + "/log").readline())["head"]; assert head["N"] == N and head["M"] == MSTEP[N] and abs(head["shift"] - shift) < 1e-12, head
    for nm, p, q in TS:
        k = MSTEP[N]*p//q; t = TE*p/q; z = np.load("%s/s_%03d.npz" % (rundir, k)); S = RM.space(z["c1"])["S"]
        res["v"][nm] = one(D, RM, R2, S, z["y1"], t, D.trace(z0, 0., t), N)[0]
    json.dump(res, open(out, "w"))
def fake(pL, pH, shift, out):
    import scipy.sparse as sps, scipy.sparse.linalg as spl
    D, RM, G, R2, ctr, z0 = setup(shift); N, NC = D.N, D.NC; K = 2*np.pi; res = {"N": N, "shift": shift, "v": {}, "known": {}}
    A = np.stack([G.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1)
    for nm, p, q in TS:
        t = TE*p/q; zt = D.trace(z0, 0., t); c = np.linalg.solve(A, zt[::4096//NC] if 4096 % NC == 0 else D.trace(ctr[0] + 1j*ctr[1] + R*np.exp(2j*np.pi*np.arange(NC)/NC), 0., t))
        S = RM.space(c)["S"]; y = np.zeros(S.ndof); add = {}
        for ph, pw in (("L", pL), ("H", pH)):
            x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy); a, b = D.uref(x, yy, t); dl = 100.0*N**(-pw)
            wx = np.sin(2*K*x)*np.cos(2*K*yy); wy = -np.cos(2*K*x)*np.sin(2*K*yy); tx, ty = a + dl*wx, b + dl*wy; add[ph] = dl**2*(wx**2 + wy**2)
            sw = np.sqrt(w); rows = np.repeat(np.arange(len(x)), 38)
            Bu = sps.csr_matrix(((u*sw[:, None]).ravel(), (rows, cols.ravel())), (len(x), S.ndof)); Bv = sps.csr_matrix(((v*sw[:, None]).ravel(), (rows, cols.ravel())), (len(x), S.ndof))
            B = sps.vstack([Bu, Bv]).tocsc(); used = np.flatnonzero(np.asarray(abs(B).sum(0)).ravel() > 0); Bm = B[:, used]; rhs = np.r_[tx*sw, ty*sw]
            H = (Bm.T @ Bm).tocsc(); d = 1/np.sqrt(H.diagonal() + 1e-300); lu = spl.splu((sps.diags(d) @ H @ sps.diags(d) + 1e-11*sps.identity(len(used))).tocsc()); sol = d*lu.solve(d*(Bm.T @ rhs))
            for it in range(5): sol += d*lu.solve(d*(Bm.T @ (rhs - Bm @ sol)))
            y[used] += sol
        v, data = one(D, RM, R2, S, y, t, zt, N); res["v"][nm] = v
        res["known"][nm] = norms({ph: (data[ph][0], add[ph], data[ph][2]) for ph in data})
        print("N", N, nm, "max rel diff read/known %.1e" % max(abs(v[k]/res["known"][nm][k] - 1) for k in v), flush=True)
    json.dump(res, open(out, "w"))
def read(files):
    runs = {}
    for f in files:
        r = json.load(open(f)); runs.setdefault(r["shift"], {})[r["N"]] = r["v"]
    m1, m2 = [], []; unread = False
    for sh, by in sorted(runs.items()):
        assert set(by) == {36, 48, 60}, "placement %s has N %s" % (sh, sorted(by))
        for nm, _, _ in TS:
            for key in by[36][nm]:
                who, reg, nr = key.split("|"); e = [by[N][nm][key] for N in (36, 48, 60)]
                if reg == "interior" and who == "both": continue        # M1: recorded only
                if any(x is None or not x > 0 for x in e): unread = True; continue
                p = (float(np.log(e[0]/e[1])/np.log(48/36)), float(np.log(e[1]/e[2])/np.log(60/48)))
                (m1 if reg == "interior" else m2).append((sh, nm, key, p))
    for name, rows, line in (("(M1)", m1, 3.8), ("(M2)", m2, 1.8)):
        per = len(rows)/max(len(runs), 1); bad = [r for r in rows if min(r[3]) < line]
        print(name, "columns per placement", per, "placements", sorted(runs), "->", "unreadable" if unread else ("passes" if not bad else "does not pass"), "; min slope %.3f" % min(min(r[3]) for r in rows))
        for r in bad[:8]: print("    fails: shift %s %s %s slopes %.3f %.3f" % (r[0], r[1], r[2], r[3][0], r[3][1]))
    if len(runs) != 3: print("NOTE: the table needs 3 placements; gates of section C row 0 (run finished, lost points, local ratio, R) are not checked here")
    else: print("NOTE: gates of section C row 0 are not checked here")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "measure": measure(a[1], float(a[2]), a[3])
    elif a[0] == "fake": fake(float(a[1]), float(a[2]), float(a[3]), a[4])
    else: read(a[1:])
