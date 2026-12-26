"""#757: `sat` and `max_coef` of r2space.kernel_ext without the dense kernel basis Z (paper: 757_sat_maxcoef.md, section 3, route "otsu").
Usage: 757_sat_maxcoef.py tools    hand examples, random sparse constraint matrices, controls
       757_sat_maxcoef.py space    one space of grid 24 (series T, start circle; PYTHONPATH=crest/step)
NumPy only (space: also what r2space imports). The dense side is the code of r2space.kernel_ext line by line (dense_ref); `space` also calls that function."""
import sys, os, json, time, resource, tracemalloc
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"      # one core
import numpy as np
EPS = np.finfo(float).eps

class Rows:
    """sparse matrix as padded rows (row numbers, column numbers, values); padding: column 0, value 0"""
    def __init__(s, rows, cols, vals, shape): s.rows, s.cols, s.vals, s.shape = rows, cols, vals, shape
    @classmethod
    def of(c, A):
        k = (A != 0).sum(1); r = np.nonzero(k)[0]; w = int(k.max()) if len(k) else 0; J = np.zeros((len(r), w), int); V = np.zeros((len(r), w))
        for t, i in enumerate(r): j = np.nonzero(A[i])[0]; J[t, :len(j)] = j; V[t, :len(j)] = A[i, j]
        return c(r, J, V, A.shape)
    def times(s, X):
        """the nonzero rows of (matrix @ X)"""
        o = np.zeros((len(s.rows), X.shape[1]))
        for t in range(s.cols.shape[1]): o += s.vals[:, t, None]*X[s.cols[:, t]]
        return o

def reflectors(At):
    """LAPACK Householder QR of At (p x m) as (V, T, tau): Q = I - V T V^T; nothing of size p x p is made."""
    h, tau = np.linalg.qr(At, mode="raw"); m = At.shape[1]; V = np.tril(h.T, -1)[:, :m]; V[np.arange(m), np.arange(m)] = 1.0; T = np.zeros((m, m)); W = V.T @ V
    for j in range(m): T[j, j] = tau[j]; T[:j, j] = -tau[j]*(T[:j, :j] @ W[:j, j])
    return V, T, tau

def light(C, drop, E, idx, D, blk=64, G=None, r=None, skip=None):
    """C, E: Rows (all constraint rows; the tie matrix), drop: the row left out of the QR (or None), idx: kept columns in order, D: their scale.
    Z = E[:, idx] D Q2 is never formed; memory: p x m, m x (columns of C) and p x blk. G, r (small tests only): also max |Z^T r|/sqrt(diag Z^T G Z). skip (control): a column wrongly taken as untouched."""
    n = len(idx); pos = -np.ones(E.shape[1], int); pos[idx] = np.arange(n); Ec = pos[E.cols]; Ev = np.where(Ec >= 0, E.vals, 0.0); rowof = -np.ones(E.shape[0], int); rowof[E.rows] = np.arange(len(E.rows))
    keep = [i for i in range(C.shape[0]) if i != drop]; m = len(keep); dofs = np.unique(C.cols[C.vals != 0]); er = rowof[dofs]; dofs, er = dofs[er >= 0], er[er >= 0]
    mark = np.zeros(n, bool); q = Ec[er][Ev[er] != 0]; mark[q] = True; mark[:m] = True                        # columns the constraint rows reach through E, and the first m
    if skip is not None: mark[skip] = False
    P = np.nonzero(mark)[0]; p = len(P); loc = -np.ones(n, int); loc[P] = np.arange(p); L = np.where((Ec >= 0), loc[np.maximum(Ec, 0)], -1); In = np.where(L >= 0, Ev, 0.0); Out = np.where(L < 0, Ev, 0.0); L = np.maximum(L, 0)
    Cd = np.zeros((C.shape[0], len(dofs)))                         # the constraint rows on the unknowns they touch
    at = -np.ones(C.shape[1], int); at[dofs] = np.arange(len(dofs))
    for t, i in enumerate(C.rows): j = C.vals[t] != 0; Cd[i, at[C.cols[t][j]]] = C.vals[t][j]
    A = np.zeros((C.shape[0], p))
    for t in range(L.shape[1]): np.add.at(A.T, L[er, t], (Cd*In[er, t]).T)
    A = A[keep]*D[P]; A /= np.linalg.norm(A, axis=1, keepdims=True); sv = np.linalg.svd(A, compute_uv=False); V, T, tau = reflectors(A.T)
    hit = np.nonzero((In != 0).any(1))[0]; EP = Rows(hit, L[hit], In[hit], (E.shape[0], p)); where = -np.ones(len(E.rows), int); where[hit] = np.arange(len(hit)); ce = where[er]; Cd, ce = Cd[:, ce >= 0], ce[ce >= 0]
    mx = cz = 0.0; rn = np.zeros(E.shape[0]); dg, zr = [], []
    for a in range(m, p, blk):                                    # the columns of Z that belong to P
        k = np.arange(a, min(a + blk, p)); X = -V @ (T @ V[k].T); X[k, np.arange(len(k))] += 1.0; Zb = EP.times(D[P][:, None]*X)
        mx = max(mx, np.abs(Zb).max()); cz = max(cz, np.abs(Cd @ Zb[ce]).max()); rn[E.rows[hit]] += (Zb**2).sum(1)
        if G is not None: g = E.rows[hit]; dg.append(np.einsum("ij,ij->j", Zb, G[np.ix_(g, g)] @ Zb)); zr.append(Zb.T @ r[g])
    W = np.abs(Out)*D[np.maximum(Ec, 0)]; mo = float(W.max()); rn[E.rows] += (W**2).sum(1)                    # the other columns of Z are the columns of E D; C times them is zero by the choice of P
    if G is not None or skip is not None:
        F = np.zeros((E.shape[0], n)); np.add.at(F, (np.repeat(E.rows, Out.shape[1]), np.maximum(Ec, 0).ravel()), Out.ravel()); F = F[:, ~mark]*D[~mark]; Cf = np.zeros(C.shape); np.add.at(Cf, (np.repeat(C.rows, C.cols.shape[1]), C.cols.ravel()), C.vals.ravel())
        cz = max(cz, np.abs(Cf @ F).max()); G is not None and (dg.append(np.einsum("ij,ij->j", F, G @ F)), zr.append(F.T @ r))
    o = dict(max_coef=float(max(mx, mo)), sat=float(cz/np.abs(C.vals).max()), max_in_P=float(mx), max_outside_P=mo, n=n, m=m, p=p, smin_rel=float(sv[-1]/sv[0]), rownorm=float(np.sqrt(rn.max())))
    if G is not None: o["resid"] = float(np.abs(np.concatenate(zr)/np.sqrt(np.concatenate(dg))).max())
    return o

def dense_ref(C, drop, E, idx, D):
    """the lines of kernel_ext"""
    Ck = C if drop is None else np.delete(C, drop, axis=0); A_ = (Ck @ E)[:, idx]*D[None, :]; A_ = A_/np.linalg.norm(A_, axis=1, keepdims=True)
    Q, _ = np.linalg.qr(A_.T, mode="complete"); sv = np.linalg.svd(A_, compute_uv=False); Zr = np.zeros((E.shape[1], len(idx) - A_.shape[0])); Zr[idx] = D[:, None]*Q[:, A_.shape[0]:]; Z = E @ Zr
    return Z, Q, A_, dict(sat=float(np.abs(C @ Z).max()/np.abs(C).max()), max_coef=float(np.abs(Z).max()), smin_rel=float(sv[-1]/sv[0]), rownorm=float(np.linalg.norm(Z, axis=1).max()))

def sat_spread(C, E, Z, idx, D, Q, m):
    """the dense `sat` with the same matrices and other orders of the sums"""
    cm = np.abs(C).max(); o = {};  Zr = np.zeros((E.shape[1], len(idx) - m)); Zr[idx] = D[:, None]*Q[:, m:]
    o["as the tool"] = np.abs(C @ Z).max()/cm; o["row by row"] = max(np.abs(c @ Z).max() for c in C)/cm; o["reversed sum"] = np.abs(C[:, ::-1] @ Z[::-1]).max()/cm
    Rc, Re = Rows.of(C), Rows.of(E); Y = np.zeros(Z.shape); Y[Re.rows] = Re.times(Zr); o["sparse E, C"] = np.abs(Rc.times(Y)).max()/cm; o["(C E) Zr"] = np.abs((C @ E) @ Zr).max()/cm; o["C Z in long double"] = float(np.abs(C.astype(np.longdouble) @ Z.astype(np.longdouble)).max()/cm) if Z.size < 2e6 else float("nan")
    return {k: float(v) for k, v in o.items()}

def compare(C, drop, E, idx, D, G=None):
    Z, Q, A_, d = dense_ref(C, drop, E, idx, D); r = np.random.default_rng(1).standard_normal(C.shape[1]); l = light(Rows.of(C), drop, Rows.of(E), idx, D, G=G, r=r); m = l["m"]
    line = 1000*EPS/d["smin_rel"]; rel = abs(l["max_coef"]/d["max_coef"] - 1); sp = sat_spread(C, E, Z, idx, D, Q, m)
    zero = np.nonzero(~np.any(A_ != 0, axis=0))[0]; zero = zero[zero >= m]; I = np.eye(len(idx))
    i, k = np.unravel_index(np.abs(Z).argmax(), Z.shape); s = np.sort(np.abs(Z).ravel())
    # pivots: alpha/length before each reflection = 1/tau-form: tau = 1 + |alpha|/length  =>  |alpha|/length = tau - 1
    V, T_, tau = reflectors(A_.T); piv = np.abs(tau - 1)
    o = dict(dense=d, light=l, rel_max_coef=rel, line=line, same=bool(rel <= line), rel_smin=abs(l["smin_rel"]/d["smin_rel"] - 1), rel_rownorm=abs(l["rownorm"]/d["rownorm"] - 1), sat_ratio=l["sat"]/d["sat"] if d["sat"] else float("nan"), sat_dense_orders=sp,
             lemma_defect=float(max(np.abs(Q[zero] - I[zero]).max(), np.abs(Q[:, zero] - I[:, zero]).max())) if len(zero) else 0.0, untouched=len(zero), max_at_column=int(k), max_column_in_P=bool(np.isin(k + m, zero, invert=True)), pivots_exactly_zero=int((piv == 0).sum()), pivot_min_nonzero=float(piv[piv > 0].min()) if (piv > 0).any() else None, max_coef_upper_ok=bool(d["max_coef"] <= d["rownorm"]*(1 + 1e-12)))
    if G is not None: q = np.abs((Z.T @ r)/np.sqrt(np.einsum("ij,ij->j", Z, G @ Z))).max(); o["rel_resid_number"] = float(abs(l["resid"]/q - 1))
    return o, Z

def rand_case(rng, n, m, w, ties, ill):
    """n unknowns; each constraint row touches w unknowns of a narrow set; `ties` extra rows of E with integer entries; last normal row = -(sum of a few)."""
    nd = n + ties; B = np.sort(rng.choice(n, min(n, 4*m + 3*w), replace=False)); Cr = np.zeros((m, nd))
    for i in range(m): j = (np.arange(w) + int(i*(len(B))/m)) % len(B); Cr[i, B[j]] = rng.standard_normal(w)
    if ill: Cr[1] = Cr[0] + ill*Cr[1]
    for t in range(ties): Cr[t % m, n + t] = rng.standard_normal()
    E = np.zeros((nd, n)); E[:n] = np.eye(n)
    for t in range(ties): E[n + t, rng.choice(B, 9, replace=False)] = rng.integers(-63, 64, 9)
    C = np.insert(Cr, m//2, -Cr[:max(2, m//2)].sum(0), axis=0); D = 10**rng.uniform(-1, 1, n); return C, m//2, E, np.arange(n), D

def tools():
    out = []
    def row(name, ok, **k): out.append(bool(ok)); print(("ok  " if ok else "NG  ") + name, json.dumps(k), flush=True)
    sl = lambda C, d, E, i, D, **k: light(Rows.of(C), d, Rows.of(E), i, D, **k)
    I3 = np.eye(3); one = np.ones(3); ix = np.arange(3); s2 = np.sqrt(.5)
    Z, *_, d = dense_ref(np.array([[3., 4, 0]]), None, I3, ix, one); l = sl(np.array([[3., 4, 0]]), None, I3, ix, one); row("hand (3,4,0): 1", abs(d["max_coef"] - 1) < 1e-15 and abs(l["max_coef"] - 1) < 1e-15, dense=d["max_coef"], light=l["max_coef"])
    V = np.array([[s2, -s2], [s2, s2]]); row("hand: same space, basis turned by 45 degrees: 0.7071", abs(np.abs(Z @ V).max() - s2) < 1e-15, value=float(np.abs(Z @ V).max()))
    Z, *_, d = dense_ref(np.array([[0., 3, 4]]), None, I3, ix, one); l = sl(np.array([[0., 3, 4]]), None, I3, ix, one); row("hand (0,3,4), renumbered: 0.8", abs(d["max_coef"] - .8) < 1e-15 and abs(l["max_coef"] - .8) < 1e-15, dense=d["max_coef"], light=l["max_coef"])
    a = np.random.default_rng(5).standard_normal((2, 5)); v = []
    for s in (1e-17, -1e-17): a[0, 0] = s; v.append(dense_ref(a, None, np.eye(5), np.arange(5), np.ones(5))[3]["max_coef"])
    row("jump: first pivot +1e-17 / -1e-17 gives two values (dense code)", abs(v[0] - v[1]) > 1e-6, values=v)
    rng = np.random.default_rng(0); worst = 0; ratio = []; bad = 0; lem = 0; spread = []
    for t in range(60):
        n, m, w = int(rng.integers(80, 400)), int(rng.integers(3, 20)), int(rng.integers(3, 9)); c = rand_case(rng, n, m, w, int(rng.integers(0, 40)), [0, 1e-3, 1e-6][t % 3]); o, _ = compare(*c)
        bad += not o["same"]; worst = max(worst, o["rel_max_coef"]/o["line"]); lem = max(lem, o["lemma_defect"]); ratio.append(o["sat_ratio"]); q = list(o["sat_dense_orders"].values()); spread.append(max(q)/min(q)); assert o["untouched"] > 0 and o["max_coef_upper_ok"] and o["rel_rownorm"] < 1e-9
    row("60 random cases: max_coef inside the line", bad == 0, outside=bad, largest_part_of_line=worst); row("lemma: rows and columns outside P are unit, exactly", lem == 0, defect=lem)
    row("60 random cases: sat, light/dense within 10", max(ratio) < 10 and min(ratio) > .1, smallest=min(ratio), largest=max(ratio), dense_orders_spread_median=float(np.median(spread)), dense_orders_spread_max=max(spread))
    c = rand_case(np.random.default_rng(3), 300, 12, 6, 20, 0); d = dense_ref(*c)[3]; p = np.arange(300)[::-1]; e = dense_ref(c[0], c[1], c[2], c[3][p], c[4][p])[3]; row("control: numbering reversed, the dense max_coef changes", abs(e["max_coef"]/d["max_coef"] - 1) > 1e-6, before=d["max_coef"], after=e["max_coef"], rownorm_before=d["rownorm"], rownorm_after=e["rownorm"])
    k = int(np.nonzero(np.any((c[0] @ c[2]) != 0, axis=0))[0][-1]); l = sl(*c, skip=k); row("control: one touched column left out of P, sat breaks", l["sat"] > 1e-6, sat=l["sat"])
    mem = []
    for n in (1000, 2000, 4000):                                  # same p and m, n grows
        C, dr, E, ix, D = rand_case(np.random.default_rng(1), n, 20, 8, 40, 0); C, E = Rows.of(C), Rows.of(E); tracemalloc.start(); t0 = time.process_time(); l = light(C, dr, E, ix, D); t1 = time.process_time() - t0; mem.append((n, l["p"], round(tracemalloc.get_traced_memory()[1]/2**20, 2), round(t1, 3), round((n + 40)*(n - 20)*8/2**20, 1))); tracemalloc.stop()
    row("memory grows at most like n, not n^2 (n, p, peak MB of light, cpu s, MB of Z alone)", mem[-1][2] <= 4*mem[0][2], rows=mem)      # the first line written here was "< 2 times": wrong, the sparse E itself has n rows
    print("tools: %d rows, %d not ok" % (len(out), out.count(False))); return all(out)

def pivots(At):
    """unblocked Householder: alpha/length at every pivot (tau - 1 cannot tell an exact 0 from 1e-17)"""
    B = At.copy(); o = []
    for j in range(B.shape[1]):
        x = B[j:, j].copy(); L = np.linalg.norm(x); o.append(x[0]/L); x[0] += np.copysign(L, x[0]); x /= np.linalg.norm(x); B[j:, j:] -= 2*np.outer(x, x @ B[j:, j:])
    return np.array(o)

def space():
    os.environ["R2DROPN"] = "1"; import r2space as R; from t4 import make_c
    N, Nc = 24, 16; R.Space.PAD = 1; c0 = make_c(Nc, (0.10*N, 0.05*N), N); t = time.process_time(); S = R.Space(c0, N, {"L": 1.0, "H": 1.0}); E, info = R.build_ext(S, 1); Zt, k = R.kernel_ext(S, E)      # r2move.space with the settings of series T (env.sh)
    print(json.dumps(dict(N=N, Nc=Nc, ndof=S.ndof, tool={q: k[q] for q in ("sat", "max_coef", "smin_rel", "condMz")}, cpu_s=round(time.process_time() - t, 1))), flush=True)
    C, M, dr = S.C, S.M, Nc - 1; dg = np.diag(E.T @ M @ E); keep = np.ones(E.shape[1], bool); tie = {}; ids_ = {}
    for ph in ("L", "H"):
        ids = np.array([v for q, v in S.ext_rows[ph][0].items() if q[0] != "const"]); o = np.argsort(-dg[ids], kind="stable"); ids_[ph] = ids[o]; keep[ids[int(np.argmax(dg[ids]))]] = False; tie[ph] = dict(column=int(ids[o[0]]), second=int(ids[o[1]]), gap=float(1 - dg[ids[o[1]]]/dg[ids[o[0]]]), within_1e12=int((dg[ids] > dg[ids[o[0]]]*(1 - 1e-12)).sum()))
    idx = np.nonzero(keep)[0]; D = 1/np.sqrt(dg[idx]); o, Z = compare(C, dr, E, idx, D, G=M); print("dense_ref gives the tool's Z to the last bit:", bool(np.array_equal(Z, Zt)), "; largest difference", float(np.abs(Z - Zt).max()))
    o["dropped"] = tie; print(json.dumps(o, indent=1), flush=True); Rc, Re = Rows.of(C), Rows.of(E); rel = lambda v: v/k["max_coef"] - 1
    X = np.zeros(E.shape[1])                                       # diag(E^T M E) from the rows of E only
    for i, a in zip(range(E.shape[1]), E.T): j = np.nonzero(a)[0]; X[i] = a[j] @ M[np.ix_(j, j)] @ a[j]
    print("dropped columns when the diagonal is summed over the nonzeros only:", {ph: int(np.sort(ids_[ph])[np.argmax(X[np.sort(ids_[ph])])]) for ph in ids_}, "; max_coef with that diagonal, relative to the tool:", rel(light(Rc, dr, Re, idx, 1/np.sqrt(X[idx]))["max_coef"]))
    for ph in ("L", "H"):                                         # what the choice of the dropped column does
        k2 = keep.copy(); k2[ids_[ph][0]] = True; k2[ids_[ph][1]] = False; i2 = np.nonzero(k2)[0]; z = light(Rc, dr, Re, i2, 1/np.sqrt(dg[i2])); print("second-heaviest column dropped in", ph, ": max_coef", z["max_coef"], "relative to the tool", rel(z["max_coef"]), "; rownorm", z["rownorm"])
    r = idx[::-1]; z = dense_ref(C, dr, E, r, 1/np.sqrt(dg[r]))[3]; print("numbering reversed (dense): max_coef", z["max_coef"], "relative", rel(z["max_coef"]), "sat", z["sat"], "rownorm", z["rownorm"])
    A_ = (np.delete(C, dr, axis=0) @ E)[:, idx]*D; A_ /= np.linalg.norm(A_, axis=1, keepdims=True); pv = pivots(A_.T); small = np.nonzero(np.abs(pv) < 1e-6)[0]; print("pivots with |alpha|/length < 1e-6:", {int(j): (float(pv[j]), "row of A^T has %d nonzeros" % (A_[:, j] != 0).sum()) for j in small})
    rng = np.random.default_rng(7); v = []                         # the dense tool's lines on inputs moved by one rounding (zeros stay zeros)
    for _ in range(8): Q = np.linalg.qr((A_*(1 + EPS*rng.uniform(-1, 1, A_.shape))).T, mode="complete")[0][:, Nc*2 - 1:]; v.append(rel(np.abs(E[:, idx] @ (D[:, None]*Q)).max()))
    print("dense max_coef, input moved by one rounding, 8 times, relative to the tool:", [float("%.1e" % q) for q in v]); i, j = np.unravel_index(np.abs(Zt).argmax(), Zt.shape); print("the largest entry sits in the row of", "an outer (tied) node" if (E[i] != 0).sum() > 1 else "an inner node", ", largest entry of E in that row", float(np.abs(E[i]).max()), ", largest entry of Z over the inner nodes", float(np.abs(Zt[(E != 0).sum(1) == 1]).max()))
    W = np.abs(C @ Zt).max(1)/np.abs(C).max(); gap = np.abs(C[:Nc].sum(0)); print("sat by rows: the dropped normal row", float(W[dr]), ", the largest of the rows used in the QR", float(np.delete(W, dr).max()), "; sum of the normal rows (0 in exact arithmetic), largest entry / largest entry of C", float(gap.max()/np.abs(C).max()), "; the same sum times Z", float(np.abs(C[:Nc].sum(0) @ Zt).max()/np.abs(C).max()))
    print("columns touched by the interface rows:", int(np.any((C @ E)[:, idx] != 0, axis=0).sum()), "of", len(idx)); tm = {}
    for f, nm in ((lambda: dense_ref(C, dr, E, idx, D), "dense lines (QR, svd, Z, sat, max_coef)"), (lambda: light(Rc, dr, Re, idx, D), "light (QR, svd, sat, max_coef, rownorm)")): t = time.process_time(); f(); tm[nm] = round(time.process_time() - t, 3)
    print("cpu s, one time each, one thread:", tm, "; peak memory of the whole process GB", round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, 2))

if __name__ == "__main__":
    if sys.argv[1] == "tools": sys.exit(0 if tools() else 1)
    space()
