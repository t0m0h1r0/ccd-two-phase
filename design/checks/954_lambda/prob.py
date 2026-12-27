"""#954: the matrices of the scheme at the start configuration of the kink set (1 interval 256 samples), and their eigen analysis.
No step is taken, no file of any run is read. Settings are copied from the TEXT of the run scripts (README, 'settings').
load(N) once per process (the step scripts read N at import)."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import guard
guard.pin()
STEP = os.path.abspath(os.path.join(HERE, "..", "..", "..", "crest", "step")); sys.path.insert(1, STEP)
CTR, RADIUS, TE = (.5473, .5119), .26, .075                       # tk.py / kink.py
MU_WANT, RHO_WANT = {"L": 1e-4, "H": .01}, {"L": 1e-3, "H": 1.0}  # TABLE_KINK.md
STEPS = (12, 24, 48, 96)
DROP = "OFF UDIR NG MUL SG NST NGQ NGCT TH SGM FQ LS FV CASE3 PLACE UPRIME CTRL DEEP CQ TAG QF Q0 SWAP FCURVE NONORMAL DIAG CREST_STEP CREST_STOP MODE SHIFT".split()

def load(N):
    assert 2*N % 3 == 0
    for v in DROP: os.environ.pop(v, None)
    NC = 2*N//3
    os.environ.update(N=str(N), NC=str(NC), M="96", RHO="1000", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0", THS_="256", NTH=str(256*NC))   # run_k.sh, queue5.py
    import numpy as np, scipy.linalg as sl
    import fastA, r3t as T, t4
    threads = guard.verify()
    D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3
    before = dict(MU=dict(RM.MU), rho=dict(G.rho), R0=t4.R0)          # module defaults, NOT the run's values
    t4.R0 = T3.a = D.a = RADIUS; D.CTR = np.array(CTR); D.T = TE; D.TAU = TE/96; D.setup()
    near = lambda a, b: all(abs(a[p] - b[p]) <= 1e-15*abs(b[p]) for p in b)
    assert near(RM.MU, MU_WANT) and near(T3.rho, RHO_WANT) and near(G.rho, RHO_WANT), (RM.MU, T3.rho, G.rho)
    assert (RM.N, RM.NC, RM.NGC, T3.NGQ, T3.R.Space.PAD) == (N, NC, 16, 12, 1) and G.points.__defaults__ == (6, 24)
    return dict(np=np, sl=sl, RM=RM, G=G, T3=T3, R=T3.R, t4=t4, N=N, NC=NC, threads=threads, before=before, after=dict(MU=dict(RM.MU), rho=dict(G.rho), R0=t4.R0))

def circle(E, ctr=CTR, radius=RADIUS):
    E["t4"].R0 = radius
    return E["np"].asarray(E["RM"].make_c(E["NC"], tuple((E["np"].array(ctr) - .5)*E["N"]), E["N"]))

def points(E, c):
    """the step's points (12x12 / 24x24) on curve c, as in r3r_d.step."""
    G = E["G"]; q = G.Pts.__new__(G.Pts); q.p = G.points(c, [(0, 0)], E["T3"].NGQ); q.w = {ph: E["np"].tile(q.p[ph][2], 2) for ph in q.p}; q.bad = 0.0
    return q

def mats(E, c):
    P = E["RM"].space(c); S, Z = P["S"], P["Z"]; q = points(E, c); B = {}
    for ph, (x, y, w) in q.p.items():
        B[ph], bad = E["G"].bmat(S, ph, x, y)
        assert not bad.any(), "points outside the dofs"
    return dict(P=P, S=S, Z=Z, q=q, B=B, A=S.A, M=q.gram(B).toarray(), ML=q.gram({"L": B["L"]}).toarray())

def eig(E, A, M, Z, ML=None):
    """all pairs of (Z^T A Z) x = lambda (Z^T M Z) x; light fraction per vector if ML is given."""
    np, sl = E["np"], E["sl"]; Az, Mz = Z.T @ A @ Z, Z.T @ M @ Z
    asym = max(float(np.abs(X - X.T).max()/np.abs(X).max()) for X in (Az, Mz)); Az, Mz = (Az + Az.T)/2, (Mz + Mz.T)/2
    d = 1/np.sqrt(np.diag(Mz)); Az, Mz = d[:, None]*Az*d, d[:, None]*Mz*d
    lam, V = sl.eigh(Az, Mz)
    o = dict(lam=lam, V=Z @ (d[:, None]*V), asym=asym, nz=len(lam))
    if ML is not None: Y = o["V"]; o["frac"] = (Y*(ML @ Y)).sum(0)/(Y*(M @ Y)).sum(0)
    def check(j):
        v = V[:, j]; r = Az @ v - lam[j]*(Mz @ v); L = np.longdouble
        vl = v.astype(L); rq = float((vl @ (Az.astype(L) @ vl))/(vl @ (Mz.astype(L) @ vl)))
        return dict(residual=float(np.linalg.norm(r)/(abs(lam[j])*np.linalg.norm(Mz @ v))), rayleigh_longdouble_rel=float(abs(rq/lam[j] - 1)))
    o["check"] = check
    return o

def where(E, m, y, rho=None):
    """share of y^T M y by cell class: cut cells / ring (not cut, touching a cut cell by side or corner) / away; per phase."""
    np, N = E["np"], E["N"]; rho = rho or E["G"].rho; cut = np.zeros((N, N), bool)
    for i, k in m["S"].cut: cut[i, k] = True
    ring = np.zeros_like(cut)
    for a in (-1, 0, 1):
        for b in (-1, 0, 1): ring |= np.roll(cut, (a, b), (0, 1))
    ring &= ~cut; cls = np.where(cut, 0, np.where(ring, 1, 2)); o = {}; tot = 0.0
    for ph, (x, z, w) in m["q"].p.items():
        uv = m["B"][ph] @ y; n = len(x); e = rho[ph]*w*(uv[:n]**2 + uv[n:]**2)
        c = cls[np.floor(x*N).astype(int) % N, np.floor(z*N).astype(int) % N]
        for j, nm in enumerate(("cut", "ring", "away")): o[f"{nm}_{ph}"] = float(e[c == j].sum())
        tot += float(e.sum())
    o = {k: v/tot for k, v in o.items()}
    o.update(total_over_yMy=tot/float(y @ (m["M"] @ y)), cells=dict(cut=int(cut.sum()), ring=int(ring.sum()), away=int((cls == 2).sum())))
    return o

def phase_bound(E, m, ph):
    """top eigenvalue of phase ph alone BEFORE the jump constraint (ties kept, one psi column of the phase dropped, as in kernel_ext)."""
    np, S = E["np"], m["S"]; cidx, _ = S.ext_rows[ph]; psi = [v for k, v in cidx.items() if k[0] != "const"]
    heavy = psi[int(np.argmax(np.diag(S.E.T @ S.M @ S.E)[psi]))]; cols = sorted(v for v in cidx.values() if v != heavy)
    Mph = m["q"].gram({ph: m["B"][ph]}).toarray()
    return float(eig(E, S.A, Mph, S.E[:, cols])["lam"][-1])

def amp(lam, M, n):
    z = lam*TE/M
    return abs((1 - z/2)/(1 + z/2))**n

def table(lam):
    """|R(lam tau)|^n at T/3, 2T/3, T (n = M j/3, TABLE_KINK.md supplement 'U3') for 12..96 steps."""
    return {str(M): dict(z=lam*TE/M, **{f"{j}T/3": amp(lam, M, M*j//3) for j in (1, 2, 3)}) for M in STEPS}

SHIFTS = {"base": 0.0, "half": 0.5}        # #954: the placement as run, and the centre moved by (h/2, h/2), h = 1/N of that grid
def centre(N, shift, ctr=CTR):
    """the only setting that changes between the placements (the form of tk.py: CTR = [.5473, .5119] + SHIFT/N, both components)."""
    return (ctr[0] + shift/N, ctr[1] + shift/N)
