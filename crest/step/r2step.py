"""R2 body, minimal configuration: static circle (R2-a), one (N, Nc, r, offset), m steps of the (ii-M) step, density ratio 1, no transport.
Step (D 7888002392 row 3): <y_m - y0, v> + (tau/2) a(y_m, v) = -(tau/2) sigma (Pi^T gbar) . K* v for v in K (kernel Z, M-orthonormal);
c1 = c0 + tau K* y_m + lam d with A(c1) = A(c0) (scalar Newton in lam); y1 = 2 y_m - y0.
K* = Bbb^+ [C_n vbar; c_mean(vbar); 0] (Bbb: D 7888371795 (0, 1/2), the T4 operator), vbar = (v_L + v_H)/2 on the curve,
gbar = grad W(c0) (static: the configuration does not move beyond rounding; the space is built once at c0 and |c_k - c0| is recorded),
d = M_Gamma^-1 grad A, Pi = I - d n^T/(n.d), n = grad A(c0). All double precision (the static step needs no reduction beyond Z^T A Z).
Usage: r2step.py --tools | r2step.py"""
import sys, os, math, json, time, numpy as np
pass; pass
import r2space as R
from t4 import make_c, pphi, Op
from curve import area_quad, evalz
N = int(os.environ.get("N", 48)); NC = int(os.environ.get("NC", 16)); RV = float(os.environ.get("RV", 1.0))
OFF = tuple(float(v) for v in os.environ.get("OFF", "0.31,0.17").split(",")); M_ = int(os.environ.get("M", 8))
EXT = int(os.environ.get("EXT", 0))      # 1: extension (D 7909485984), tag 延長つき（(M3) は未判定）
def kern(S):
    if EXT: E, info = R.build_ext(S, 1); Z, k = R.kernel_ext(S, E); k["ext"] = info; return Z, k
    return S.kernel()
SIG = 1.0; MU = {"L": 1.0, "H": RV}; R0 = 0.25; T = 10*MU["L"]*R0/SIG

def curve_ops(S, op):
    """C_n (Nc x ndof) and c_mean (1 x ndof) on vbar at the Space's curve nodes; grad A, M_Gamma; K* = Bbb^+ [C_n; c_mean; 0]."""
    Nc = len(S.c); w = S.wsig
    vN = 0.5*(S.curve_vel_matrix("L", "N") + S.curve_vel_matrix("H", "N")); vT = 0.5*(S.curve_vel_matrix("L", "T") + S.curve_vel_matrix("H", "T"))
    Phi = np.stack([pphi(S.sig - m, Nc) for m in range(Nc)], 0)
    Cn = (Phi*w[None, :]) @ vN; Cm = (w[None, :]) @ vT
    rhs = np.vstack([Cn, Cm, np.zeros((Nc, S.ndof))])
    Kst, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
    gA = np.zeros(2*Nc); sp = np.hypot(*S.Xp.T); MG = np.zeros((2*Nc, 2*Nc))
    for dd in range(2): gA[dd::2] = (Phi*w[None, :]) @ S.Nv[:, dd]
    Mg = (Phi*(w*sp)[None, :]) @ Phi.T
    for dd in range(2): MG[dd::2, dd::2] = Mg
    d = np.linalg.solve(MG, gA)
    return Cn, Cm, Kst, gA, d, Phi

def cvec(c): return np.c_[c.real, c.imag].ravel()
def cfrom(v): return v[0::2] + 1j*v[1::2]
def length(op): return float((op.W*op.sp).sum())

def run():
    c0 = make_c(NC, OFF, N); t0 = time.time()
    S = R.Space(c0, N, MU); Z, kinfo = kern(S); op = Op(c0)
    Cn, Cm, Kst, gA, d, Phi = curve_ops(S, op); tau = T/M_
    gbar = op.gW; PiTg = gbar - gA*(d @ gbar)/(gA @ d)
    KZ = Kst @ Z                                                  # shape velocity per kernel basis vector
    f = -(tau/2)*SIG*(PiTg @ KZ)
    fac = (d @ gbar)/(gA @ d)                                     # terms of f before the cancellation (E OK 7909216568); 0/0 excluded
    terms = (tau/2)*SIG*(np.abs(gbar) @ np.abs(KZ) + abs(fac)*(np.abs(gA) @ np.abs(KZ)))
    Az = Z.T @ S.A @ Z; Mz = Z.T @ S.M @ Z; Asys = Mz + (tau/2)*Az            # (K1) form: Z is not M-orthonormal
    nrm = lambda y: float(np.sqrt(max(y @ Mz @ y, 0.0)))
    A0 = area_quad(c0); W0 = length(op); y0 = np.zeros(Z.shape[1]); c = c0.copy(); recs = []
    for k in range(M_):
        ym = np.linalg.solve(Asys, Mz @ y0 + f)                   # f fixed (gbar = grad W(c0), static)
        cv = cvec(c) + tau*(KZ @ ym); lam = 0.0
        for _ in range(8):                                        # A(c1) = A(c0): A is quadratic in c, Newton converges in 2
            cn = cfrom(cv + lam*d); g_ = area_quad(cn) - A0
            if g_ == 0: break
            o2 = Op(cn); gA2 = np.zeros(2*NC)
            for dd in range(2): gA2[dd::2] = (o2.P*o2.W[:, None]*o2.Nv[:, dd:dd+1]).sum(0)
            lam -= g_/(gA2 @ d)
        c = cfrom(cv + lam*d); y1 = 2*ym - y0; ok = Op(c)
        recs.append(dict(k=k, t1=(k + 1)*tau, ym=nrm(ym), y1=nrm(y1), lam=lam,
                         dA=abs(area_quad(c) - A0)/A0, dW=abs(length(ok) - W0)/W0, dc=float(np.abs(c - c0).max())/R0,
                         kapR_m1=float(ok.kap.mean()*R0 - 1), kap_spread=float((ok.kap.max() - ok.kap.min())/abs(ok.kap.mean()))))
        y0 = y1
    tz = terms > 0; bal = float(np.max(np.abs(f[tz])/terms[tz])); f_on_zero = float(np.abs(f[~tz]).max()) if (~tz).any() else 0.0
    return dict(N=N, Nc=NC, r=RV, off=OFF, m=M_, ext=EXT, balance_note="terms before cancellation, 0/0 excluded", f_on_terms_zero=f_on_zero, tau=tau, T=T, dim=int(Z.shape[1]), ndof=S.ndof, kinfo=kinfo, balance_max=bal,
                sig_kap_mean=float(SIG*op.kap.mean()), laplace=SIG/R0, secs=time.time() - t0, steps=recs)

def tools():
    c0 = make_c(NC, OFF, N); S = R.Space(c0, N, MU); out = {}
    A = area_quad(c0); wl, wh = S.pts["L"][2].sum(), S.pts["H"][2].sum()
    out["Q1_area"] = abs(wl - A)/A; out["Q1_box"] = abs(wl + wh - 1.0)
    xl, yl, w = S.pts["L"]; xc, yc = 0.5 + OFF[0]/N, 0.5 + OFF[1]/N
    out["Q2_centroid"] = max(abs((w*xl).sum() - xc*A)/(xc*A), abs((w*yl).sum() - yc*A)/(yc*A))
    S12 = R.Space(c0, N, MU, ng=12, ngc=24); out["Q3_mass_8v12"] = float(np.abs(S12.M - S.M).max()/np.abs(S.M).max()); out["Q3_visc_8v12"] = float(np.abs(S12.A - S.A).max()/np.abs(S.A).max())
    dv = 0.0
    for ph in ("L", "H"):
        x, y, _ = S.pts[ph]; u, v, ux, uy, vx, vy, cols = S.evalv(ph, x[:20000], y[:20000], grads=True)
        dv = max(dv, float(np.abs(ux + vy).max()/max(np.abs(ux).max(), np.abs(vy).max())))
    out["Q4_div"] = dv
    rng = np.random.default_rng(0); x = np.zeros(S.ndof)
    common = set(S.nodes["L"]) & set(S.nodes["H"]); val = {nd: rng.uniform(-1, 1) for nd in sorted(set(S.nodes["L"]) | set(S.nodes["H"]))}
    for ph in ("L", "H"):
        for nd, j in S.nodes[ph].items(): x[S.off[ph] + j] = val[nd]
    C = S.constraint_rows(); out["Q5_cont"] = float(np.abs(C @ x).max()/(np.abs(C)*np.abs(x)[None, :]).sum(1).max())
    Z, kinfo = kern(S); out["Q6_sat"] = kinfo["sat"]; out["kinfo"] = kinfo        # (K1) form: Z^T M Z = I does not hold by construction; its condition number is recorded
    try: Zc_, kc_ = S.kernel_chol(); out["negative_control_chol_Q6"] = kc_["sat"]
    except np.linalg.LinAlgError as e: out["negative_control_chol_Q6"] = "Cholesky failed: " + str(e)
    kern(S)
    op = Op(c0); Cn, Cm, Kst, gA, d, Phi = curve_ops(S, op)
    w = S.wsig; q7 = 0.0
    for e in ((1.0, 0.0), (0.0, 1.0)):
        vN = e[0]*S.Nv[:, 0] + e[1]*S.Nv[:, 1]; vT = e[0]*S.Xp[:, 0] + e[1]*S.Xp[:, 1]
        rhs = np.concatenate([(Phi*w[None, :]) @ vN, [w @ vT], np.zeros(NC)]); cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
        q7 = max(q7, float(np.abs(cd - np.tile(e, NC)).max()))
    out["Q7_translation"] = q7
    eps = 1e-3; fd = (area_quad(cfrom(cvec(c0) + eps*d)) - area_quad(cfrom(cvec(c0) - eps*d)))/(2*eps); out["Q8_gradA_d"] = abs(fd - gA @ d)/abs(gA @ d)
    lines = dict(Q1_area=1e-13, Q1_box=1e-14, Q2_centroid=1e-13, Q3_mass_8v12=1e-12, Q3_visc_8v12=1e-12, Q4_div=1e-12, Q5_cont=1e-13, Q6_sat=1e-12, Q7_translation=1e-13, Q8_gradA_d=1e-11)
    out["pass"] = {k: bool(out[k] <= v) for k, v in lines.items()}; out["all_pass"] = all(out["pass"].values())
    return out

if __name__ == "__main__":
    if "--tools" in sys.argv: print(json.dumps(tools()), flush=True)
    else: print(json.dumps(run()), flush=True)
