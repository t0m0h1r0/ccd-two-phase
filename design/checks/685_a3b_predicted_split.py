"""#685 / note 186 16.6-3: quadrature of a(x) v(x+d(x)), v in periodic C^1 quadratic splines (N cells, h=1/N), cells split at the
knots and at an APPROXIMATE preimage of the knots (map error delta). Reported: dual norm sup_v |Q-int|/||v||_L2 (worst v).
Tool rows first: delta=0 (split exact) and unsplit."""
import numpy as np
a = lambda x: np.cos(2*np.pi*x) + 0.3*np.sin(6*np.pi*x + 1)
d = lambda x, N: (0.37/N)*(1 + 0.4*np.sin(2*np.pi*x))
def B(N, y):                                    # periodic quadratic B-splines, knots j/N
    s = (y*N) % N; j = np.floor(s).astype(int); t = s - j; M = np.zeros((len(y), N)); r = np.arange(len(y))
    for k, val in enumerate(((1 - t)**2/2, 0.5 + t - t*t, t*t/2)): M[r, (j + k) % N] += val
    return M
def preim(N, delta):
    k = np.arange(N + 2)/N - 1/N; x = k.copy()
    r = np.random.default_rng(N).uniform(-1, 1, N)[(np.arange(N + 2) - 1) % N]     # independent error per knot (no smooth cancellation)
    for _ in range(60): x = k - d(x, N) - delta*r
    return x
def load(N, br, ng):
    g, w = np.polynomial.legendre.leggauss(ng); br = np.unique(np.clip(br, 0, 1)); L = np.diff(br)
    x = (br[:-1, None] + L[:, None]*(g + 1)/2).ravel(); W = (L[:, None]*w/2).ravel()
    return B(N, x + d(x, N)).T @ (W*a(x))
def err(N, delta, ng=8, split=True):
    knots = np.arange(N + 1)/N; ref = load(N, np.r_[knots, preim(N, 0.0)], 20)
    br = np.r_[knots, preim(N, delta)] if split else knots
    b = load(N, br, ng) - ref
    y = np.r_[[i/N + (np.polynomial.legendre.leggauss(4)[0] + 1)/(2*N) for i in range(N)]].ravel()
    W = np.tile(np.polynomial.legendre.leggauss(4)[1]/(2*N), N); Bm = B(N, y); Mass = Bm.T @ (W[:, None]*Bm)
    return float(np.sqrt(b @ np.linalg.solve(Mass, b)))
Ns = [8, 16, 32, 64, 128]
def row(name, f):
    e = [f(N) for N in Ns]; s = [np.log2(e[i]/e[i + 1]) for i in range(len(e) - 1)]
    print(f"{name:28s}", " ".join(f"{v:.2e}" for v in e), " slopes", " ".join(f"{v:.2f}" for v in s))
row("tool: split exact", lambda N: err(N, 0.0))
for n in (4, 8, 16): row(f"tool: unsplit n={n}", lambda N, n=n: err(N, 0.0, n, False))
for p in (2.0, 2.5, 3.0): row(f"delta = h^{p}", lambda N, p=p: err(N, N**-p))
print("N=16, delta = h*2^-k, ratio between successive k in log2 (bound: 3)")
e = [err(16, 2.0**-k/16) for k in range(7, 14)]; print(" ".join(f"{v:.2e}" for v in e), " slopes", " ".join(f"{np.log2(e[i]/e[i+1]):.2f}" for i in range(6))); print("err/(delta N)^3:", " ".join(f"{v*8.0**k:.3f}" for k, v in zip(range(7, 14), e)))
