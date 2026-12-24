"""series T (B #685 8006450696, 8006564596): r3o2 as it is + diagnostic columns per step, nothing of the computation is touched.
q_mid, q_end = |q| with |q|^2 = r^T (Z^T M Z)^-1 r, r = Z^T (residual after the last solve), M = rho-weighted mass of the space of that solve; th_H1 = L2 norm on the image curve of d/ds of the last normal gap e_n of Theta, per phase (th_max = its maximum);
ratio = [min, max] of |X'|/h (X' per node number, 64 points per node) of the curve c1; curve = its coefficients (real, imaginary); grad_L, grad_H = |grad(y_m - u)|^2 on the phase of the stage configuration at the
mid time (exact velocity continued); un_L, un_H = |u| on the phases of the end configuration (e_L*un_L is the absolute error)."""
from curve import evalz
import json, numpy as np, scipy.linalg as sl, theta, r3o2 as D
T3, RM, G = D.T3, D.RM, D.G; SP, REC, TH = {}, [], []
_space, _solve, _offset = RM.space, G.solve, theta.offset
def space(c, *a, **k): P = _space(c, *a, **k); SP[id(P["Z"])] = P; [SP.pop(q) for q in list(SP)[:-4]]; return P
def solve(Gm, Z, res, y, n=4):
    y1, h = _solve(Gm, Z, res, y, n); P = SP[id(Z)]; S = P["S"]
    if "Mr" not in P: w = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"]); P["Mr"] = sl.cho_factor(Z.T @ (w[:, None]*S.M) @ Z)
    r = Z.T @ res(y1); REC.append(float(np.sqrt(max(r @ sl.cho_solve(P["Mr"], r), 0.)))); return y1, h
def offset(Gc, c):
    e = _offset(Gc, c); k = Gc.k.copy(); k[Gc.n//2] = 0; sp = np.abs(Gc.d1); d = np.fft.ifft(1j*k*np.fft.fft(e)).real/sp; TH.append((float(np.sqrt((d**2*sp).sum()*2*np.pi/Gc.n)), float(np.abs(e).max()))); return e
RM.space, G.solve, theta.offset = space, solve, offset
_step, _fit = T3.step, theta.fit; FIN = []
def fit(*a, **k): o = _fit(*a, **k); FIN.append(TH[-1]); return o
theta.fit = fit
GR = {}
def gradm(Pm, ym):
    S = Pm["S"]; e = D.A*D.amp(D.STAGE["t"]); K = D.K
    for p in "LH": x, z, w = S.pts[p]; _, _, ux, uy, vx, vy, cols = S.evalv(p, x, z, grads=True); q = ym[cols]; f = lambda a: (a*q).sum(1); a, b = e*K*np.cos(K*x)*np.cos(K*z), e*K*np.sin(K*x)*np.sin(K*z); GR[p] = float(w @ ((f(ux) - a)**2 + (f(uy) + b)**2 + (f(vx) - b)**2 + (f(vy) + a)**2))
def leak(Pm, ym, c0, c1, tau): o = LEAK0(Pm, ym, c0, c1, tau); gradm(Pm, ym); return o
def extra(P1, t):
    c = np.asarray(P1["c"]); r = np.abs(evalz(c, np.arange(0, len(c), 1/64), 1))*D.N; o = dict(ratio=[float(r.min()), float(r.max())], curve=[c.real.tolist(), c.imag.tolist()])
    for p in "LH": x, z, w = P1["S"].pts[p]; u, v = D.uref(x, z, t); o["un_" + p] = float(np.sqrt(w @ (u*u + v*v)))
    return o
def step(P0, y0, A0, tn):
    REC.clear(); TH.clear(); FIN.clear(); P1, y1, inf = _step(P0, y0, A0, tn); inf.update(extra(P1, tn + D.TAU), grad_L=GR["L"], grad_H=GR["H"], q_mid=REC[-2], q_end=REC[-1], th_H1=[f[0] for f in FIN], th_max=[f[1] for f in FIN]); return P1, y1, inf
T3.step = step
_setup = D.setup
def setup():
    global LEAK0; _setup(); LEAK0 = T3.LEAK; T3.LEAK = leak
D.setup = setup
if __name__ == "__main__": D.main()
