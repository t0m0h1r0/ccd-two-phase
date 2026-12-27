"""#922: small model of candidate (a) of 922_tsugime.md. One phase, periodic box, no cut cells, no Theta, no pressure or interface solve: only the quadrature.
A steady stream function in the tensor space of the scheme (basis S1 of crest/step/ba.py) carries the 12 x 12 Gauss points of every cell one step by the implicit midpoint map.
The map preserves area and the rule is exact on the fresh points (degree 10), so  s = sum w |u(x)|^2/2 - sum w |u(X)|^2/2  is the quadrature error of the carried points alone.
Fields: A = Taylor-Green as in the runs; B = A + eps * (layer of half width sqrt(nu t) on the circle r = .26, angle dependence cos 2 theta).
s_unc = s without the cells that the circle crosses (there the run uses another rule): the 12 x 12 sums of those cells are replaced by 4 x 4 x (12 x 12) sums.
Usage: python 922_tsugime_model.py NAME   (NAME: name of the ledger reservation). Reads no run record."""
import sys, json, time, numpy as np
from ba import S1
K, NU, TE, R, CTR = 2*np.pi, .01, .075, .26, np.array([.5473, .5119]); g0, w0 = np.polynomial.legendre.leggauss(12); g0, w0 = (g0 + 1)/2, w0/2; OFF = np.arange(-2, 4)
def coef(f, N, sh):
    x = np.arange(N)/N; X, Y = np.meshgrid(x, x, indexing="ij"); sy = (S1(np.zeros(1))[0][:, None]*np.exp(-1j*np.outer(OFF, 2*np.pi*np.fft.fftfreq(N)))).sum(0)
    return np.fft.ifft2(np.fft.fft2(f(X - sh/N, Y - sh/N))/sy[:, None]/sy[None, :]).real     # nodal values of the spline = f
def vel(c, x, y):
    N = len(c); u, v = np.empty(len(x)), np.empty(len(x))
    for a in range(0, len(x), 200000):
        X, Y = x[a:a + 200000]*N, y[a:a + 200000]*N; i, k = np.floor(X).astype(int), np.floor(Y).astype(int); P, Q, P1, Q1 = S1(X - i), S1(Y - k), S1(X - i, 1)*N, S1(Y - k, 1)*N
        C = c[((i[:, None] + OFF) % N)[:, :, None], ((k[:, None] + OFF) % N)[:, None, :]]; u[a:a + 200000] = np.einsum("pa,pab,pb->p", P, C, Q1); v[a:a + 200000] = -np.einsum("pa,pab,pb->p", P1, C, Q)
    return u, v
def carry(c, x, y, tau):
    X, Y = x.copy(), y.copy()
    for _ in range(60):
        u, v = vel(c, (x + X)/2, (y + Y)/2); Xn, Yn = x + tau*u, y + tau*v; ch = max(np.abs(Xn - X).max(), np.abs(Yn - Y).max()); X, Y = Xn, Yn
        if ch < 8e-16: return X, Y
    raise RuntimeError("midpoint map did not settle")
def en(c, x, y, w): u, v = vel(c, x, y); return .5*(w*(u*u + v*v)).reshape(-1, 144).sum(1)      # per 12 x 12 block
def pts(ix, iy, N, m):
    o = np.arange(m)/m; gg = (o[:, None] + g0/m).ravel(); ww = np.tile(w0/m, m); a, b = [q.ravel() for q in np.meshgrid(np.arange(m), np.arange(m), indexing="ij")]; x, y, w = [], [], []
    A, B = np.meshgrid(np.arange(12), np.arange(12), indexing="ij"); A, B = A.ravel(), B.ravel(); X = (a[:, None]*12 + A).ravel(); Y = (b[:, None]*12 + B).ravel()
    return ((ix[:, None] + gg[X])/N).ravel(), ((iy[:, None] + gg[Y])/N).ravel(), np.tile(ww[X]*ww[Y]/N**2, len(ix))
def seam(c, N, tau, cut):
    I, J = [q.ravel() for q in np.meshgrid(np.arange(N), np.arange(N), indexing="ij")]; x, y, w = pts(I, J, N, 1); e0 = en(c, x, y, w); X, Y = carry(c, x, y, tau); e1 = en(c, X, Y, w); s = float((e0 - e1).sum())
    x, y, w = pts(I[cut], J[cut], N, 4); X, Y = carry(c, x, y, tau); f = en(c, X, Y, w).sum(); return s, s - float(f - e1[cut].sum())
def fields(t, eps):
    d = lambda X, Y: (X - CTR[0], Y - CTR[1]); am = np.exp(-2*NU*K*K*t); de = np.sqrt(NU*t)
    def f(X, Y):
        a, b = d(X, Y); r = np.hypot(a, b); th = np.arctan2(b, a); return am*np.sin(K*X)*np.sin(K*Y)/K + eps*de*np.cos(2*th)*np.exp(-(r - R)**2/(2*de*de))
    return f
def crossed(N, sh):
    I, J = [q.ravel() for q in np.meshgrid(np.arange(N), np.arange(N), indexing="ij")]; q = np.linspace(0, 1, 17); A, B = [z.ravel() for z in np.meshgrid(q, q, indexing="ij")]; r = np.hypot((I[:, None] + A - sh)/N - CTR[0], (J[:, None] + B - sh)/N - CTR[1]); return (r.min(1) < R) & (r.max(1) > R)
def tools():
    N = 12; rng = np.random.default_rng(922); c = coef(lambda X, Y: np.sin(K*X)*np.sin(K*Y)/K, N, 0); x, y = rng.random(50), rng.random(50); u, v = vel(c, x, y); e = max(np.abs(u - np.sin(K*x)*np.cos(K*y)).max(), np.abs(v + np.cos(K*x)*np.sin(K*y)).max())
    I, J = [q.ravel() for q in np.meshgrid(np.arange(N), np.arange(N), indexing="ij")]; E = [float(en(c, *pts(I, J, N, m)).sum()) for m in (1, 2)]; X, Y = carry(c, x, y, .0125); bx, by = carry(c, X, Y, -.0125)      # midpoint map is its own inverse with -tau
    a = [abs(seam(c, N, 0., crossed(N, 0))[0])]; print(json.dumps(dict(tool=dict(velocity_error_N12=e, fresh_rule_1_vs_4=abs(E[0] - E[1]), inverse_map=float(max(np.abs(bx - x).max(), np.abs(by - y).max())), zero_step=a[0])))); assert e < 2e-3 and abs(E[0] - E[1]) < 1e-14 and a[0] < 1e-15
if __name__ == "__main__":
    t0 = time.time(); tools()
    for N in (24, 36, 48, 60):
        M = N*N//24; tau = TE/M; ks = sorted({round((j + .5)*M/8) for j in range(8)} | {M})          # 8 steps spread over the run, and the last seam
        for sh in (0., .3, -.3):
            cut = crossed(N, sh)
            for eps in (0., .01, .1):
                r = [seam(coef(fields(k*tau, eps), N, sh), N, tau, cut) for k in ks]; print(json.dumps(dict(N=N, M=M, shift=sh, eps=eps, steps=ks, s=[float("%.3e" % q[0]) for q in r], s_unc=[float("%.3e" % q[1]) for q in r], secs=round(time.time() - t0))), flush=True)
