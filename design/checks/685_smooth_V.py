"""#685 D 7997498990 の均す段：Φ を下げても V = Φ − L²/(2Nc) が増え得るか（曲線だけ）。φ̃ の閉曲線、窓は偏角の cos² の分割。
3 つの形：(a) D の形 argmin Φ+罰, 窓の面積, L≤L1  (b) (a)＋L≥L1  (c) 目的を V。usage: python 685_smooth_V.py"""
import numpy as np
from scipy.optimize import minimize, least_squares
P = [[1/90,-1/20,11/120,-31/360,1/24,-1/120],[2/9,-2/5,2/15,13/72,-1/6,1/24],[8/15,0,-9/20,-1/36,1/4,-1/12],
     [2/9,2/5,2/15,-5/36,-1/6,1/12],[1/90,1/20,11/120,5/72,1/24,-1/24],[0,0,0,1/360,0,1/120]]   # φ̃(x−a), a=−2..3
def basis(Nc, q=8):
    g, w = np.polynomial.legendre.leggauss(q); u = (g + 1)/2; B = np.zeros((Nc*q, Nc)); D = np.zeros_like(B)
    for j in range(Nc):
        for a in range(6):
            B[j*q:(j+1)*q, (j + a - 2) % Nc] += sum(P[a][k]*u**k for k in range(6))
            D[j*q:(j+1)*q, (j + a - 2) % Nc] += sum(k*P[a][k]*u**(k-1) for k in range(1, 6))
    return B, D, np.tile(w/2, Nc)
def run(Nc, M, amp, k, Lam, B_frac=0.0, local=False, forms=("D", "D+L>=L1", "obj V")):
    B, D, w = basis(Nc); n = Nc
    z = lambda c: c[:n] + 1j*c[n:]
    s = (np.arange(n)[:, None] + (np.polynomial.legendre.leggauss(8)[0] + 1)/2).ravel()
    th = np.linspace(0, 2*np.pi, 4001); env = lambda t: np.exp(-(np.angle(np.exp(1j*t))/0.7)**2) if local else 1.0; r = 1 + amp*env(th)*np.cos(k*th); pts = r*np.exp(1j*th)
    arc = np.r_[0, np.cumsum(np.abs(np.diff(pts)))]; t = np.interp(s/n*arc[-1], arc, th)      # 弧長で等間隔の点へ当てる
    f = (1 + amp*env(t)*np.cos(k*t))*np.exp(1j*t); c1c = np.linalg.lstsq(B*np.sqrt(w)[:, None], f*np.sqrt(w), rcond=None)[0]
    c1 = np.r_[c1c.real, c1c.imag]
    if local:                                            # 始めの偏りを小さくする（形は当てた点の近く：法線のずれを重く）
        X0 = B @ (c1[:n] + 1j*c1[n:]); nr = X0/np.abs(X0)
        fun = lambda c: np.r_[np.sqrt(w)*(np.abs(D @ (c[:n] + 1j*c[n:])) - (w @ np.abs(D @ (c[:n] + 1j*c[n:])))/n),
                              (0.003)*np.sqrt(w)*((B @ (c[:n] + 1j*c[n:]) - X0)*np.conj(nr)).real]
        c1 = least_squares(fun, c1, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
    X1 = B @ z(c1); tau = D @ z(c1); tau /= np.abs(tau)
    def geo(c):
        X = B @ z(c); Xp = D @ z(c); g = np.abs(Xp); return X, Xp, g
    L = lambda c: w @ geo(c)[2]
    Phi = lambda c: 0.5*(w @ geo(c)[2]**2)
    V = lambda c: 0.5*(w @ (geo(c)[2] - L(c)/n)**2)
    def areas(c):
        X, Xp, _ = geo(c); ang = np.angle(X); om = (X.real*Xp.imag - X.imag*Xp.real)/2
        out = []
        for m in range(M):
            d = np.angle(np.exp(1j*(ang - 2*np.pi*m/M))); Wm = np.where(np.abs(d) < 2*np.pi/M, np.cos(d*M/4)**2, 0); out.append(w @ (Wm*om))
        return np.array(out)
    pen = lambda c: 0.5/Lam*(w @ (((B @ z(c) - X1)*np.conj(tau)).real**2))
    L1, A1 = L(c1), areas(c1); res = {}
    for name, obj, two in (("D", Phi, False), ("D+L>=L1", Phi, True), ("obj V", V, False)):
        if name not in forms: continue
        cons = [{"type": "eq", "fun": lambda c: areas(c) - A1}, {"type": "ineq", "fun": lambda c: L1*(1 + B_frac) - L(c)}]
        if two: cons.append({"type": "ineq", "fun": lambda c: L(c) - L1})
        o = minimize(lambda c: 100*(obj(c) + pen(c)), c1, constraints=cons, method="SLSQP", options=dict(maxiter=500, ftol=1e-13))
        c = o.x; g = geo(c)[2]
        res[name] = dict(ok=o.success, dPhi=Phi(c) - Phi(c1), V0=V(c1), V1=V(c), dL=L(c) - L1, gmin=g.min()/(L(c)/n), area=np.abs(areas(c) - A1).max(), J=obj(c) + pen(c) - obj(c1))
    return res
if __name__ == "__main__":
    for Lam in (0.3, 20.0):                              # 始めが等間隔に近く（V≈1e-7）、波が局所の曲線
        print(f"local wiggle Nc=24 M=8 amp=0.06 k=9 Lam={Lam}")
        for name, r in run(24, 8, 0.06, 9, Lam, local=True, forms=("D", "obj V")).items():
            print("   %-8s ok=%s dPhi=%+.2e V %.2e -> %.2e dL=%+.2e min g/gbar=%.3f area=%.1e" % (name, r["ok"], r["dPhi"], r["V0"], r["V1"], r["dL"], r["gmin"], r["area"]), flush=True)
