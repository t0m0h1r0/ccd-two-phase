"""#941 の小さい照らし（紙の式が、台本の部品の返す値と合うか）。1 歩も流さない。走りの記録は読まない。
使う物：設定 theoremA の始めの円（ta.py の頭だけを読む。gate と同じ読み方）と、crest/step の theta.one・theta.offset・r3g.solve をそのまま。

mode a：写しの中の標本の反復 ω′。one の返り値と、同じ陰の式を拡張倍精度で解いた答えの差。
mode b：途中の測り ε。offset の返り値と、同じ曲線・同じ標本を拡張倍精度で解いた隙間の差。Newton を 1・2・3 回で止めた残りと式 4 a2 h^2 (dt)^2 の比べ。
mode z：結びの外れ z。始めの射影 1 回（r3g.solve、5 回の直し）の後の y_j − Σ E_jk y_k。

【流す前の見込み（2026-12-27、流す前に commit）】合否の線は無い。
 a1  1 回で止めた残り |X_1 − X*| ≤ l |V(x)|/(1 − l)（l = 半分の最大の |DV|）。どの標本でも破れない。
 a2  one の返り値の外れは、隙間の大きさ（1e-4・1e-6・1e-8）に依らず、2 乗平均で 3e-16 以下（足し算 1 回の丸め）。
 b1  offset の外れは最大で 2e-15 以下。線 1e-13 の大きさではない。
 b2  J 回で止めた残りは 4 a2 h^2 (dt_J)^2 以下（a2 h^2 = 節点の番号で読んだ 2 階の最大）。
 z1  外れの大きさは sqrt(外の節点の数)・u・psi の最大・(結びの表の大きさ) の形で、N とともに N^(1/2) ほどで増え、N^(1/2) を外して読んだ倍率は N に依らない（3 倍の内）。
 z2  密度比 1e2 と 1e4 で、3 倍の内。
使い方：941_terashi.py a|b|z（環境は env.sh theoremA N 1）。"""
import os, sys, json, resource
resource.setrlimit(resource.RLIMIT_AS, (6*2**30,)*2)
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ST = os.path.join(HERE, "..", "..", "crest", "step", "setups"); mode = sys.argv[1]; sys.argv = ["ta.py", "--lib"]
src = open(os.path.join(ST, "ta.py")).read(); __file__ = os.path.abspath(os.path.join(ST, "ta.py")); exec(src[:src.index("def check():")])
import theta, ba; LD, CL = np.longdouble, np.clongdouble; U = 2.0**-53; PI2 = 2*LD("3.14159265358979323846264338327950288"); Wb = .08
class Ref:
    """V of theta.one in extended precision, direct sums"""
    def __init__(s, z, e=None):
        n = s.n = len(z); k = np.fft.fftfreq(n, 1/n).astype(int); s.k = k.copy(); s.k[n//2] = 0; s.p = np.arange(n)*PI2/n; s.D = np.exp(-1j*(np.outer(k, np.arange(n)) % n).astype(LD)*PI2/n); s.F = s.D @ z.astype(CL)/n; s.d1 = s.ev(s.p, (1,))[0]; s.cc = 1 if (np.conj(z)*s.d1).imag.sum() > 0 else -1
        if e is not None:
            ds = np.abs(s.d1); e = e.astype(LD); ep = (e - (e*ds).sum()/ds.sum())*ds; s.Fe = s.D @ ep.astype(CL)/n; s.FE = np.where(s.k != 0, s.Fe/np.where(s.k != 0, 1j*s.k.astype(CL), 1), 0)
    def ev(s, p, ds, F=None): F = s.F if F is None else F; B = np.exp(1j*np.outer(p, s.k.astype(LD))); return [B @ (F*(1j*s.k.astype(CL))**d) if d else B @ F for d in ds]
    def nrm(s, a): return -1j*s.cc*a/np.abs(a)
    def V(s, z, p):
        for _ in range(12):
            q, a, b = s.ev(p, (0, 1, 2)); q = q - z; dp = (np.conj(q)*a).real/(np.abs(a)**2 + (np.conj(q)*b).real); p = p - dp
            if np.abs(dp).max() < 1e-18: break
        q, a, b = s.ev(p, (0, 1, 2)); d = (np.conj(s.nrm(a))*(z - q)).real; kp = s.cc*(np.conj(a)*b).imag/np.abs(a)**3; t = 1 - np.minimum((d/LD(Wb))**2, 1); g = s.ev(p, (0,), s.Fe)[0].real*t**3/(np.abs(a)*(1 + kp*d)); E = s.ev(p, (0,), s.FE)[0].real*(-6*d/LD(Wb)**2*t**2)
        return s.nrm(a)*(s.cc*g - 1j*E), p              # the same formula as theta.one, line 35
def shape(a):
    s = np.arange(T3.NTH)*NC/T3.NTH; z, d = evalz(c0, s), evalz(c0, s, 1); n = -1j*d/np.abs(d); th = 2*np.pi*np.arange(T3.NTH)/T3.NTH; return z + a*(np.cos(5*th) + .3*np.cos(17*th))*n + .5*a*np.sin(9*th)*1j*n
rms = lambda f: float(np.sqrt(np.mean(np.abs(f)**2)))
def mode_a():
    out = []
    for a in (1e-4, 1e-6, 1e-8):
        G_ = theta.Curve(shape(a)); e = theta.offset(G_, c0); x = G_.z; X = theta.one(G_, e, Wb, x); R0 = Ref(x, e); xl = x.astype(CL)
        rg = np.random.default_rng(0); i = rg.integers(0, G_.n, 256); off = x[i] + (rg.random(256)*2 - 1)*.9*Wb*(-1j*G_.d1[i]/np.abs(G_.d1[i])); Y = theta.one(G_, e, Wb, off); V = R0.V
        yo = off.astype(CL); po = R0.p[i]
        for _ in range(8): v, po = V((off.astype(CL) + yo)/2, po); yo = off.astype(CL) + v
        Xk = xl.copy(); hist = [Xk]; p = R0.p.copy()
        for _ in range(12): v, p = V((xl + Xk)/2, p); Xk = xl + v; hist.append(Xk)
        ref = hist[-1]; h_ = LD(1e-6); z4 = [V(off.astype(CL) + q, R0.p[i])[0] for q in (h_, -h_, 1j*h_, -1j*h_)]; ux, uy = (z4[0] - z4[1])/(2*h_), (z4[2] - z4[3])/(2*h_); J = np.stack([np.stack([ux.real, uy.real], 1), np.stack([ux.imag, uy.imag], 1)], 1).astype(float); l = .5*float(np.linalg.norm(J, 2, axis=(1, 2)).max())
        zs = [V(xl + q, R0.p)[0] for q in (h_, -h_, 1j*h_, -1j*h_)]; ux, uy = (zs[0] - zs[1])/(2*h_), (zs[2] - zs[3])/(2*h_); J = np.stack([np.stack([ux.real, uy.real], 1), np.stack([ux.imag, uy.imag], 1)], 1).astype(float); l = max(l, .5*float(np.linalg.norm(J, 2, axis=(1, 2)).max()))
        v0 = np.abs(V(xl, R0.p)[0]); e1 = np.abs(hist[1] - ref); out.append(dict(a=a, M=G_.n, gap_max=float(np.abs(e).max()), l=l, off_curve_returned_max=float(np.abs(Y - yo).max()), one_step_over_bound=float((e1/(l*v0/(1 - l) + LD(1e-25))).max()), one_step_max=float(e1.max()), one_step_rms_over_gap_rms=rms(e1.astype(float))/rms(e), returned_max=float(np.abs(X - ref).max()), returned_rms=rms((X - ref).astype(complex)), ref_last_change=float(np.abs(hist[-1] - hist[-2]).max())))
    return out
def evl(c, t, d=0):
    j = np.floor(t).astype(int); xi = t - j; F = np.asarray(ba.F, float).astype(LD); P = np.zeros((len(t), 6), LD)
    for q in range(d, 6): P[:, q] = LD(np.prod(np.arange(q - d + 1, q + 1), dtype=float))*xi**(q - d)
    return ((P @ F)*c.astype(CL)[(j[:, None] + np.arange(-2, 4)[None, :]) % len(c)]).sum(1)
def mode_b():
    out = []
    for a in (1e-4, 1e-6, 1e-8):
        G_ = theta.Curve(shape(a)); z = G_.z.astype(CL); n = Ref(G_.z).nrm(Ref(G_.z).d1); e = theta.offset(G_, c0); sg = np.arange(0, NC, 1/64); zc = evalz(c0, sg); t = sg[np.concatenate([np.abs(zc[None, :] - G_.z[q:q + 1000, None]).argmin(1) for q in range(0, G_.n, 1000)])].astype(LD); es, dts = [], []; tg_ = 1j*n
        for _ in range(8): c_, c1_ = evl(c0, t), evl(c0, t, 1); f, f1 = (np.conj(tg_)*(c_ - z)).real, (np.conj(tg_)*c1_).real; dt = -f/f1; es.append((np.conj(n)*(c_ - z + c1_*dt)).real); dts.append(np.abs(dt)); t = t + dt
        ref = es[-1]; a2 = float(np.abs(evl(c0, np.arange(0, NC, 1/16).astype(LD), 2)).max()); out.append(dict(a=a, M=G_.n, returned_max=float(np.abs(e - ref).max()), returned_rms=rms((e - ref).astype(float)), a2h2=a2, a2=a2*N*N, stopped_after=[dict(J=J + 1, dt_max=float(dts[J].max()), left_max=float(np.abs(es[J] - ref).max()), bound=4*a2*float(dts[J].max())**2) for J in range(4)], ref_last_dt=float(dts[-1].max())))
    return out
def mode_z():
    out = []
    for r in ((1e2, 1e4) if N == 24 else (1e2,)):
        G.rho = T3.rho = {"L": 1/r, "H": 1.}; P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.)) for p in q.p}; y, h_ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); o = dict(r=r, N=N, ndof=S.ndof, last_correction=h_[-1])
        E, yl = S.E, y.astype(LD); near_ = {}
        for ph in "LH":
            x, yy, w = S.pts[ph]; i, k = np.floor(x*N).astype(int), np.floor(yy*N).astype(int); cells = set(zip(i % N, k % N)); act = {((ci + a - 2) % N, (ck + b - 2) % N) for ci, ck in cells for a in range(6) for b in range(6)}; cidx, ties = S.ext_rows[ph]; nd, of = S.nodes[ph], S.off[ph]; inn = {j: of + nd[j] for j in nd}
            for nm, sel in (("all", list(ties)), ("in_phase", [j for j in ties if j in act])):
                dl = np.array([yl[of + nd[j]] - sum(LD(c)*yl[inn[q_]] for q_, c in ties[j]) for j in sel]); lam = np.array([sum(abs(c) for _, c in ties[j]) for j in sel], float); l2 = np.array([np.sqrt(float(sum((LD(c)*yl[inn[q_]])**2 for q_, c in ties[j]))) for j in sel]); near_[ph, nm] = (dl, lam, l2)
        psi = float(max(np.abs(y[S.off[p]:S.off[p] + len(S.nodes[p])]).max() for p in "LH"))
        for nm in ("all", "in_phase"): dl, lam, l2 = (np.concatenate([near_[p, nm][q_] for p in "LH"]) for q_ in range(3)); zs = float(np.sqrt((dl**2).sum())); o[nm] = dict(n_out=len(dl), Lam_max=float(lam.max()), Lam_rms=rms(lam), z_star=zs, z_max=float(np.abs(dl).max()), mult=zs/(np.sqrt(len(dl))*U*psi), mult_over_Lam_rms=zs/(np.sqrt(len(dl))*U*psi*rms(lam)))
        o["psi_max"] = psi; out.append(o)
    return out
print(json.dumps(dict(mode=mode, N=N, Nc=NC, out=dict(a=mode_a, b=mode_b, z=mode_z)[mode]()), default=float))
