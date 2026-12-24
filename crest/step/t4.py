"""R2 tool row T4 (balance), definition #482 7896038773. All double precision.
Usage: t4.py --tools | t4.py"""
import sys, math, json, numpy as np
pass; pass
from ba import S1
from curve import evalz, phihat, area_quad
R0 = 0.25; NG = 25

def phi(t, d=0):
    """phi~^(d)(t) for an array t (support [-3, 3))."""
    t = np.asarray(t, float); j = np.floor(t).astype(int); a = 2 - j; ok = (a >= 0) & (a <= 5)
    V = S1(t - j, d); out = np.zeros(t.shape)
    out[ok] = V[np.nonzero(ok)[0], a[ok]]
    return out

def pphi(t, Nc, d=0):
    """periodic phi~ on [0, Nc)."""
    return sum(phi(t - p*Nc, d) for p in (-1, 0, 1))

def nodes(Nc, ng):
    g, w = np.polynomial.legendre.leggauss(ng); xi = (g + 1)/4; w = w/4      # half intervals
    sig = (np.arange(2*Nc)[:, None]/2 + xi[None, :]).ravel(); W = np.tile(w, 2*Nc)
    return sig, W

def make_c(Nc, off, N=48, ax=1.0, ay=1.0):
    th = 2*math.pi/Nc; p1 = phihat(th)[0].real; k = np.arange(Nc)
    return (0.5 + off[0]/N + ax*R0*np.cos(th*k)/p1) + 1j*(0.5 + off[1]/N + ay*R0*np.sin(th*k)/p1)

class Op:
    def __init__(s, c, ng=NG):
        Nc = len(c); s.Nc = Nc; s.sig, s.W = nodes(Nc, ng)
        z = evalz(c, s.sig); zp = evalz(c, s.sig, 1); s.X = np.c_[z.real, z.imag]; s.Xp = np.c_[zp.real, zp.imag]
        s.Nv = np.c_[s.Xp[:, 1], -s.Xp[:, 0]]; sp = np.hypot(*s.Xp.T); s.nhat = s.Nv/sp[:, None]; s.sp = sp
        m = np.arange(Nc)
        s.P = np.stack([pphi(s.sig - k, Nc) for k in m], 1)                       # (q, k)
        s.dP = np.stack([pphi(s.sig - k, Nc, 1) for k in m], 1)
        Ph = np.stack([pphi(s.sig - k - 0.5, Nc) for k in m], 1); s.Dh = Ph - np.roll(Ph, -1, axis=1)   # mu_m - mu_{m+1}
        W = s.W
        Rn = np.zeros((Nc, 2*Nc)); Rm = np.zeros(2*Nc); G = np.zeros((Nc, 2*Nc)); gW = np.zeros(2*Nc)
        for d in range(2):
            Rn[:, d::2] = (W[:, None]*s.P*s.Nv[:, d:d+1]).T @ s.P
            Rm[d::2] = (W[:, None]*s.P*s.Xp[:, d:d+1]).sum(0)
            G[:, d::2] = (W[:, None]*s.Dh*s.Xp[:, d:d+1]).T @ s.dP
            gW[d::2] = (W[:, None]*s.dP*(s.Xp[:, d:d+1]/sp[:, None])).sum(0)
        s.Rn, s.Rm, s.G, s.gW = Rn, Rm, G, gW
        s.B = np.vstack([Rn, Rm[None, :], G])
        z_, *_ = np.linalg.lstsq(s.B.T, gW, rcond=None); s.z = z_
        s.kap = z_[:Nc]; s.sbar = z_[Nc]; s.res = float(np.linalg.norm(s.B.T @ z_ - gW)/np.linalg.norm(gW))
    def force(s, vfun, weight="ds"):
        v = vfun(s.X[:, 0], s.X[:, 1]); W = s.W
        vn = (v*(s.Nv if weight == "ds" else s.nhat)).sum(1); vt = (v*s.Xp).sum(1)
        Cn = (W[:, None]*s.P*vn[:, None]).sum(0); cm = (W*vt).sum()
        F = -(s.kap @ Cn + s.sbar*cm)
        nrm = np.abs(s.kap) @ (W[:, None]*np.abs(s.P)*np.abs(vn)[:, None]).sum(0) + abs(s.sbar)*(W*np.abs(vt)).sum()
        return float(F), float(nrm)

def psis():
    rng = np.random.default_rng(0); out = []
    out.append(("psi1", lambda x, y: np.c_[np.ones_like(x), np.zeros_like(x)]))
    u = np.array([2.0, 1.0])/math.sqrt(5); out.append(("psi2", lambda x, y, u=u: np.c_[u[0]*np.ones_like(x), u[1]*np.ones_like(x)]))
    for i in range(3):
        A = rng.uniform(-1, 1, (7, 7)); A = np.array([[A[p, q] if p + q <= 6 else 0.0 for q in range(7)] for p in range(7)])
        def v(x, y, A=A):
            X, Y = x - 0.5, y - 0.5; vx = np.zeros_like(x); vy = np.zeros_like(x)
            for p in range(7):
                for q in range(7):
                    if A[p, q] == 0: continue
                    if q >= 1: vx += A[p, q]*q*X**p*Y**(q - 1)          # dpsi/dy
                    if p >= 1: vy -= A[p, q]*p*X**(p - 1)*Y**q          # -dpsi/dx
            return np.c_[vx, vy]
        out.append((f"psi{3 + i}", v))
    return out

OFFS = [(0.0, 0.0), (0.31, 0.17), (0.5, 0.5)]
if __name__ == "__main__" and "--tools" in sys.argv:
    ok = True; rows = []
    for Nc in (8, 16):
        for off in OFFS:
            c = make_c(Nc, off); o = Op(c)
            u1 = float(np.abs(o.P.sum(1) - 1).max())
            ex = np.tile([1.0, 0.0], Nc); ey = np.tile([0.0, 1.0], Nc)
            u2 = float(max(np.abs(o.G @ ex).max(), np.abs(o.G @ ey).max())/np.abs(o.G).sum(1).max())
            ar = float((o.W*o.X[:, 0]*o.Nv[:, 0]).sum()); aq = area_quad(c); u3 = abs(ar - aq)/aq
            u4 = o.res
            o30 = Op(c, 30); u5 = float(np.abs(o30.kap - o.kap).max()/np.abs(o.kap).max())
            p = dict(U1=u1 <= 1e-14, U2=u2 <= 1e-13, U3=u3 <= 1e-14, U4=u4 <= 1e-12, U5=u5 <= 1e-13)
            ok &= all(p.values())
            print(json.dumps(dict(Nc=Nc, off=off, U1=u1, U2=u2, U3=u3, U4=u4, U5=u5, passed=p)), flush=True)
    print("道具の行：", "全て合" if ok else "否あり")
elif __name__ == "__main__":
    for Nc in (8, 16):
        for off in OFFS:
            o = Op(make_c(Nc, off)); spread = float((o.kap.max() - o.kap.min())/abs(o.kap.mean()))
            for name, v in psis():
                F, n = o.force(v); Fs, ns = o.force(v, "dsigma")
                print(json.dumps(dict(kind="circle", Nc=Nc, off=off, psi=name, F=F, norm=n, rel=abs(F)/n, pass_1e13=bool(abs(F)/n <= 1e-13),
                                      kap_mean=float(o.kap.mean()), kap_spread=spread, sbar=float(o.sbar), rel_dsigma=abs(Fs)/ns)), flush=True)
        o = Op(make_c(Nc, (0.0, 0.0), ax=math.sqrt(1.5), ay=1/math.sqrt(1.5)))
        for name, v in psis()[2:]:
            F, n = o.force(v)
            print(json.dumps(dict(kind="ellipse", Nc=Nc, psi=name, F=F, norm=n, rel=abs(F)/n, kap_spread=float((o.kap.max() - o.kap.min())/abs(o.kap.mean())))), flush=True)
